// Long-read alignment: minimizer anchors, sparse collinear chaining, anchor-guided banded
// affine-gap alignment, Z-drop tail extension and chain-margin MAPQ.
#include "common.hpp"

#include <cmath>
#include <cstdlib>

namespace crestmap {
namespace {

constexpr int kQposBits = 27;          // oriented query position inside a packed anchor
constexpr size_t kMinAnchors = 10;     // fewer anchors than this relaxes the occurrence cap
constexpr size_t kMaxAnchors = 250000; // rarest minimizers first beyond this many
constexpr size_t kMaxChains = 32;
constexpr double kTieFraction = 0.85;  // chains scoring this share of the best one are its ties
constexpr uint8_t kAmbiguousMapq = 20; // reads below this report their ties
constexpr int64_t kMinAligned = 25;    // aligned bases required at a given locus
constexpr int64_t kMinMargin = 4000;   // reference searched on both sides of a given locus
constexpr int kMaxGapLen = 12000;      // longest inter-anchor gap given to the DP
constexpr int kLongGapLen = 4000;      // gaps beyond this get the narrower band
constexpr int kMaxGapDiff = 400;       // largest length difference given to the DP
constexpr int kMinBand = 24;
constexpr int kMaxBand = 256;
constexpr int kMaxLongGapBand = 96;
constexpr int kMaxDetour = 300;        // longest off-diagonal excursion re-aligned by the DP
constexpr uint8_t kForcedGapMapq = 10; // MAPQ limit when a gap was placed without the DP
constexpr int kNegInf = -(1 << 29);

// Trace byte: bits 0-1 source of H, bit 2 deletion extends, bit 3 insertion extends.
enum : uint8_t { kFromM = 0, kFromDel = 1, kFromIns = 2, kSourceMask = 3, kDelExt = 4, kInsExt = 8 };

// k-mer match: contig-local reference start and start in the oriented read.
struct Anchor {
    int32_t r;
    int32_t q;
};

struct Chain {
    int32_t score;
    int32_t cid;
    bool is_rev;
    int32_t q_beg; // query interval in original read orientation
    int32_t q_end;
    int32_t r_beg; // contig-local reference interval
    int32_t r_end;
};

// Occurrences of one read minimizer in the index.
struct Seed {
    uint64_t hash;
    uint32_t beg;
    uint32_t count;
    uint32_t pos;
    uint8_t is_rev;
};

// Global reference interval [beg, end) on one strand that anchors are restricted to.
struct Window {
    uint64_t beg;
    uint64_t end;
    bool is_rev;
};

struct Cell {
    int q = 0;
    int r = 0;
};

struct Work {
    std::vector<Seed> seeds;
    std::vector<uint64_t> keys; // strand (1 bit) | global position | oriented query position
    std::vector<Anchor> anchors;
    std::vector<uint32_t> run;  // first anchor on the same reference position
    std::vector<int32_t> score;
    std::vector<int32_t> pred;
    std::vector<uint32_t> order;
    std::vector<uint8_t> visited;
    std::vector<Chain> chains;  // the primary, then its rivals
    std::vector<Anchor> path;   // anchors of chains[0], ascending
    std::vector<int32_t> gap_penalty;
    int gap_penalty_k = -1;
    std::vector<int32_t> h;
    std::vector<int32_t> ins;
    std::vector<uint8_t> trace;
    std::vector<uint32_t> ops;  // CIGAR of the last DP, from its end to its start
    bool forced_gap = false;    // the alignment has a gap placed without the DP
    std::string q_rev;
    std::string r_rev;
};

Work& thread_work() {
    static thread_local Work work;
    return work;
}

uint64_t key_gpos(uint64_t key) noexcept { return (key << 1) >> (kQposBits + 1); }
bool key_is_rev(uint64_t key) noexcept { return (key >> 63) != 0; }

// ---------------------------------------------------------------- anchors and chaining

void collect_anchors(Work& work, const MinimizerIndex& idx, const std::vector<Minimizer>& mins,
                     int read_len, const MapConfig& cfg, const Window* window = nullptr) {
    size_t total = 0;
    for (const uint32_t cap : {cfg.max_occ, cfg.rescue_occ}) {
        work.seeds.clear();
        total = 0;
        for (const Minimizer& m : mins) {
            uint32_t beg = 0, end = 0;
            const uint32_t count = idx.lookup(m.hash, beg, end);
            if (count == 0 || count > cap) continue;
            work.seeds.push_back({m.hash, beg, count, m.pos, m.is_rev});
            total += count;
        }
        if (total >= kMinAnchors) break;
    }
    if (total > kMaxAnchors) {
        // Ties go by hash, so the k-mers kept from a repeat still occur in all of its units.
        std::sort(work.seeds.begin(), work.seeds.end(), [](const Seed& a, const Seed& b) {
            if (a.count != b.count) return a.count < b.count;
            return a.hash != b.hash ? a.hash < b.hash : a.pos < b.pos;
        });
        size_t kept = 0;
        for (total = 0; total + work.seeds[kept].count <= kMaxAnchors; ++kept) total += work.seeds[kept].count;
        work.seeds.resize(kept);
    }
    work.keys.clear();
    for (const Seed& s : work.seeds) {
        for (uint32_t i = s.beg; i < s.beg + s.count; ++i) {
            const uint64_t occ = idx.positions[i];
            const bool rev = occ_is_rev(occ) != (s.is_rev != 0);
            if (window != nullptr && (rev != window->is_rev || occ_gpos(occ) < window->beg ||
                                      occ_gpos(occ) >= window->end)) {
                continue;
            }
            const uint32_t q = rev ? static_cast<uint32_t>(read_len - idx.k) - s.pos : s.pos;
            work.keys.push_back((static_cast<uint64_t>(rev) << 63) | (occ_gpos(occ) << kQposBits) | q);
        }
    }
    // Contig offsets ascend, so key order is (strand, contig, reference, query).
    std::sort(work.keys.begin(), work.keys.end());
}

void prepare_gap_penalty(Work& work, int k, int max_gap) {
    if (work.gap_penalty_k == k && work.gap_penalty.size() > static_cast<size_t>(max_gap)) return;
    work.gap_penalty_k = k;
    work.gap_penalty.resize(static_cast<size_t>(max_gap) + 1);
    work.gap_penalty[0] = 0;
    for (int gap = 1; gap <= max_gap; ++gap) {
        work.gap_penalty[static_cast<size_t>(gap)] =
            static_cast<int32_t>(0.01 * k * gap + 0.5 * std::log2(1.0 + gap));
    }
}

// Best chain score ending at every anchor; chains stay within one strand of one contig.
// A tandem repeat puts one anchor per unit on every reference position, so the window counts
// positions, and only the anchors next to the current diagonal are tried on each. The best
// anchor so far is a candidate too and carries the chain across stretches without anchors.
void chain_anchors(Work& work, const Reference& ref, int k, const MapConfig& cfg) {
    const size_t n = work.keys.size();
    work.anchors.resize(n);
    work.run.resize(n);
    work.score.resize(n);
    work.pred.resize(n);
    prepare_gap_penalty(work, k, cfg.max_chain_skip);
    size_t group = 0; // first anchor on the current strand and contig
    size_t top = 0;   // best-scoring anchor in reach
    uint64_t offset = 0, contig_end = 0;
    for (size_t i = 0; i < n; ++i) {
        const uint64_t key = work.keys[i];
        const uint64_t gpos = key_gpos(key);
        if (i == 0 || key_is_rev(key) != key_is_rev(work.keys[i - 1]) || gpos >= contig_end) {
            const Contig& c = ref.contigs[static_cast<size_t>(ref.contig_of(gpos))];
            offset = c.offset;
            contig_end = c.offset + c.length;
            group = top = i;
        }
        const Anchor a{static_cast<int32_t>(gpos - offset),
                       static_cast<int32_t>(key & ((uint64_t{1} << kQposBits) - 1))};
        work.anchors[i] = a;
        work.run[i] = i > group && work.anchors[i - 1].r == a.r ? work.run[i - 1] : static_cast<uint32_t>(i);
        int32_t best = k, best_pred = -1;
        const auto extend = [&](size_t j) {
            const int dr = a.r - work.anchors[j].r;
            const int dq = a.q - work.anchors[j].q;
            if (dr <= 0 || dq <= 0 || dq > cfg.max_chain_skip) return;
            const int32_t s = work.score[j] + std::min({dr, dq, k}) -
                              work.gap_penalty[static_cast<size_t>(std::abs(dr - dq))];
            if (s > best) {
                best = s;
                best_pred = static_cast<int32_t>(j);
            }
        };
        const bool top_expired = a.r - work.anchors[top].r > cfg.max_chain_skip;
        if (top_expired) top = i;
        else extend(top);
        const auto visit = [&](size_t j) {
            extend(j);
            if (top_expired && (top == i || work.score[j] > work.score[top])) top = j;
        };
        size_t end = work.run[i];
        for (int positions = 0; end > group && positions < cfg.max_chain_iter; ++positions) {
            const size_t beg = work.run[end - 1];
            const int dr = a.r - work.anchors[beg].r;
            if (dr > cfg.max_chain_skip) break;
            size_t j = beg;
            if (end - beg > 1) {
                const auto first = work.anchors.begin();
                j = static_cast<size_t>(std::partition_point(first + static_cast<std::ptrdiff_t>(beg),
                                                             first + static_cast<std::ptrdiff_t>(end),
                                                             [&](const Anchor& x) { return x.q < a.q - dr; }) - first);
                if (j > beg) visit(j - 1);
            }
            if (j < end) visit(j);
            end = beg;
        }
        work.score[i] = best;
        work.pred[i] = best_pred;
        if (best >= work.score[top]) top = i;
    }
}

// Only chains that explain the same part of the read at another locus are alternative
// placements. A chain over another part (split read, large rearrangement) says nothing about
// this one, and a parallel chain at the primary locus is its shadow in a local repeat, unless it
// explains the read just as well: then the read lies inside a tandem array and could be either.
bool competes(const Chain& c, const Chain& primary) noexcept {
    if (c.score * 100 < primary.score * 99 && c.cid == primary.cid && c.is_rev == primary.is_rev) {
        const int r_ov = std::min(c.r_end, primary.r_end) - std::max(c.r_beg, primary.r_beg);
        const int r_min = std::min(c.r_end - c.r_beg, primary.r_end - primary.r_beg);
        if (2 * r_ov >= r_min) return false;
    }
    const int overlap = std::min(c.q_end, primary.q_end) - std::max(c.q_beg, primary.q_beg);
    return 2 * overlap >= std::min(c.q_end - c.q_beg, primary.q_end - primary.q_beg);
}

// Sort the possible chain ends by score, best first, and mark all anchors unused.
void order_chain_ends(Work& work, const MapConfig& cfg) {
    const size_t n = work.anchors.size();
    work.chains.clear();
    work.path.clear();
    work.order.clear();
    work.visited.assign(n, 0);
    for (size_t i = 0; i < n; ++i) {
        if (work.score[i] >= cfg.min_chain_score) work.order.push_back(static_cast<uint32_t>(i));
    }
    std::sort(work.order.begin(), work.order.end(), [&](uint32_t a, uint32_t b) {
        return work.score[a] != work.score[b] ? work.score[a] > work.score[b] : a < b;
    });
}

// Use up the unused anchors of the chain ending at `last`; they go to `path`, ascending, if given.
Chain take_chain(Work& work, const Reference& ref, int k, int read_len, uint32_t last,
                 std::vector<Anchor>* path) {
    int32_t first = static_cast<int32_t>(last), at = first;
    for (; at >= 0 && !work.visited[static_cast<size_t>(at)]; at = work.pred[static_cast<size_t>(at)]) {
        work.visited[static_cast<size_t>(at)] = 1;
        first = at;
        if (path != nullptr) path->push_back(work.anchors[static_cast<size_t>(at)]);
    }
    if (path != nullptr) std::reverse(path->begin(), path->end());
    const uint64_t key = work.keys[last];
    Chain c{work.score[last] - (at >= 0 ? work.score[static_cast<size_t>(at)] : 0),
            ref.contig_of(key_gpos(key)), key_is_rev(key),
            work.anchors[static_cast<size_t>(first)].q, work.anchors[last].q + k,
            work.anchors[static_cast<size_t>(first)].r, work.anchors[last].r + k};
    if (c.is_rev) {
        const int32_t q_beg = c.q_beg;
        c.q_beg = read_len - c.q_end;
        c.q_end = read_len - q_beg;
    }
    return c;
}

// Greedily take the best chain over unused anchors, then the best ones that compete with it;
// keeps the anchors of the first one.
void extract_chains(Work& work, const Reference& ref, int k, int read_len, const MapConfig& cfg) {
    order_chain_ends(work, cfg);
    for (const uint32_t last : work.order) {
        if (work.visited[last]) continue;
        const bool primary = work.chains.empty();
        const Chain c = take_chain(work, ref, k, read_len, last, primary ? &work.path : nullptr);
        if (c.score < cfg.min_chain_score) continue;
        if (!primary && !competes(c, work.chains.front())) continue;
        work.chains.push_back(c);
        if (work.chains.size() == kMaxChains) break;
    }
}

// Among the chains that tie with the best one, keep the one that starts closest to the
// contig-local position `pos`: neighboring copies of a tandem repeat share the search window.
void extract_chain_at(Work& work, const Reference& ref, int k, int read_len, int32_t pos,
                      const MapConfig& cfg) {
    order_chain_ends(work, cfg);
    if (work.order.empty()) return;
    const int min_score = static_cast<int>(kTieFraction * work.score[work.order.front()]);
    int64_t closest = std::numeric_limits<int64_t>::max();
    std::vector<Anchor> path;
    for (const uint32_t last : work.order) {
        if (work.score[last] < min_score || closest == 0) break;
        if (work.visited[last]) continue;
        path.clear();
        const Chain c = take_chain(work, ref, k, read_len, last, &path);
        const int64_t distance = std::abs(int64_t{c.r_beg} - pos);
        if (c.score < min_score || distance >= closest) continue;
        closest = distance;
        work.chains.assign(1, c);
        work.path.swap(path);
    }
}

// In tandem repeats a chain can hop to a neighboring repeat unit and back, which forces a
// deletion and an offsetting insertion. Drop such short excursions; the DP then aligns the
// stretch, and still finds the two gaps where they are real.
void drop_detours(std::vector<Anchor>& path) {
    const auto diag = [](const Anchor& a) { return a.r - a.q; };
    size_t kept = 0;
    for (size_t i = 0; i < path.size(); ++i) {
        const Anchor next = path[i];
        while (kept > 0 && diag(path[kept - 1]) != diag(next)) {
            size_t run = kept - 1; // start of the last run of kept anchors on one diagonal
            while (run > 0 && diag(path[run - 1]) == diag(path[kept - 1]) &&
                   next.r - path[run - 1].r <= kMaxDetour) {
                --run;
            }
            if (run == 0) break;
            const int out = diag(path[run]) - diag(path[run - 1]);
            const int back = diag(next) - diag(path[run]);
            const bool detour = (out > 0 && back < 0) || (out < 0 && back > 0);
            if (!detour || std::min(std::abs(out), std::abs(back)) > kMinBand ||
                next.r - path[run - 1].r > kMaxDetour) {
                break;
            }
            kept = run;
        }
        path[kept++] = next;
    }
    path.resize(kept);
}

// ---------------------------------------------------------------- base-level alignment

// Affine-gap DP of q[0, n) against r[0, m) over diagonals r - q in [lo, hi]; leaves the CIGAR
// in work.ops. Global mode ends at (n, m). Extension mode ends at the best cell, or at the
// read end when that costs at most the clip penalty, and stops once it falls z_drop behind.
template <bool kExtend>
Cell banded_dp(Work& work, const char* q, int n, const char* r, int m, int lo, int hi,
               const MapConfig& cfg) {
    const int width = hi - lo + 1;
    const int open = cfg.gap_open + cfg.gap_ext;
    std::vector<int32_t>& h = work.h;
    std::vector<int32_t>& ins = work.ins;
    h.assign(static_cast<size_t>(width) + 1, kNegInf);
    ins.assign(static_cast<size_t>(width) + 1, kNegInf);
    const auto trace_row = [&](int i) {
        const size_t beg = static_cast<size_t>(i) * static_cast<size_t>(width);
        if (work.trace.size() < beg + static_cast<size_t>(width)) {
            work.trace.resize(beg + static_cast<size_t>(width));
        }
        return work.trace.data() + beg;
    };
    uint8_t* row = trace_row(0);
    h[static_cast<size_t>(-lo)] = 0;
    for (int j = 1; j <= std::min(hi, m); ++j) {
        h[static_cast<size_t>(j - lo)] = -cfg.gap_open - cfg.gap_ext * j;
        row[j - lo] = static_cast<uint8_t>(kFromDel | (j > 1 ? kDelExt : 0));
    }
    int best = 0, best_at_end = kNegInf;
    Cell end = kExtend ? Cell{} : Cell{n, m};
    Cell read_end;
    for (int i = 1; i <= n; ++i) {
        row = trace_row(i);
        int c = std::max(0, -i - lo);
        const int last = std::min(width - 1, m - i - lo);
        int left = kNegInf, del = kNegInf, row_best = kNegInf;
        if (i + lo <= 0) { // reference position 0: only an insertion gets here
            left = -cfg.gap_open - cfg.gap_ext * i;
            h[static_cast<size_t>(c)] = ins[static_cast<size_t>(c)] = row_best = left;
            row[c] = static_cast<uint8_t>(kFromIns | (i > 1 ? kInsExt : 0));
            ++c;
        }
        const char base = q[i - 1];
        for (; c <= last; ++c) {
            const size_t at = static_cast<size_t>(c);
            const int j = i + lo + c;
            const int diag = h[at] + (base == r[j - 1] ? cfg.match : -cfg.mismatch);
            uint8_t t = kFromM;
            int ins_score = h[at + 1] - open;
            if (ins[at + 1] - cfg.gap_ext > ins_score) {
                ins_score = ins[at + 1] - cfg.gap_ext;
                t |= kInsExt;
            }
            del -= cfg.gap_ext;
            if (del > left - open) t |= kDelExt;
            else del = left - open;
            int score = diag;
            if (del > score) {
                score = del;
                t |= kFromDel;
            }
            if (ins_score > score) {
                score = ins_score;
                t = static_cast<uint8_t>((t & ~kSourceMask) | kFromIns);
            }
            h[at] = left = score;
            ins[at] = ins_score;
            row[c] = t;
            if constexpr (kExtend) {
                row_best = std::max(row_best, score);
                if (diag > best) {
                    best = diag;
                    end = {i, j};
                }
                if (i == n && diag > best_at_end) {
                    best_at_end = diag;
                    read_end = {i, j};
                }
            }
        }
        if constexpr (kExtend) {
            if (row_best < best - cfg.z_drop) break;
        }
    }
    if (kExtend && best_at_end + cfg.clip_penalty >= best) end = read_end;

    work.ops.clear();
    // Extension end cells are scored in the match state.
    bool in_gap = kExtend;
    uint8_t state = kFromM;
    for (int i = end.q, j = end.r; i > 0 || j > 0;) {
        const uint8_t t = work.trace[static_cast<size_t>(i) * static_cast<size_t>(width) +
                                     static_cast<size_t>(j - i - lo)];
        if (!in_gap) state = t & kSourceMask;
        if (state == kFromM) {
            append_cigar_op(work.ops, 1, CIGAR_M);
            in_gap = false;
            --i;
            --j;
        } else if (state == kFromDel) {
            append_cigar_op(work.ops, 1, CIGAR_D);
            in_gap = (t & kDelExt) != 0;
            --j;
        } else {
            append_cigar_op(work.ops, 1, CIGAR_I);
            in_gap = (t & kInsExt) != 0;
            --i;
        }
    }
    return end;
}

int count_mismatches(const char* a, const char* b, int n) noexcept {
    int mismatches = 0;
    for (int i = 0; i < n; ++i) mismatches += a[i] != b[i];
    return mismatches;
}

// Align q[0, dq) to r[0, dr) end to end and append the result to `cigar`.
void bridge(Work& work, const char* q, int dq, const char* r, int dr, const MapConfig& cfg,
            std::vector<uint32_t>& cigar) {
    if (dr == dq && count_mismatches(q, r, dr) <= std::max(2, dr / 12)) {
        append_cigar_op(cigar, static_cast<uint32_t>(dr), CIGAR_M);
        return;
    }
    const int diff = dr - dq;
    if (std::max(dr, dq) <= kMaxGapLen && std::abs(diff) <= kMaxGapDiff) {
        // The band is slack around both corner diagonals, so the end is always reachable.
        const int max_band = std::max(dr, dq) > kLongGapLen ? kMaxLongGapBand : kMaxBand;
        const int band = std::min(max_band, std::abs(diff) + kMinBand);
        banded_dp<false>(work, q, dq, r, dr, std::min(0, diff) - band, std::max(0, diff) + band, cfg);
        for (size_t i = work.ops.size(); i-- > 0;) {
            append_cigar_op(cigar, cigar_len(work.ops[i]), static_cast<CigarOp>(cigar_op(work.ops[i])));
        }
        return;
    }
    // Too large for the DP: one gap, placed where the flanks have the fewest mismatches.
    work.forced_gap = true;
    const int aligned = std::min(dr, dq);
    const char* q_tail = q + (dq - aligned);
    const char* r_tail = r + (dr - aligned);
    int mismatches = count_mismatches(q, r, aligned);
    int fewest = mismatches, split = aligned;
    for (int i = aligned; i-- > 0;) {
        mismatches += (q_tail[i] != r_tail[i]) - (q[i] != r[i]);
        if (mismatches < fewest) {
            fewest = mismatches;
            split = i;
        }
    }
    append_cigar_op(cigar, static_cast<uint32_t>(split), CIGAR_M);
    append_cigar_op(cigar, static_cast<uint32_t>(std::abs(diff)), diff > 0 ? CIGAR_D : CIGAR_I);
    append_cigar_op(cigar, static_cast<uint32_t>(aligned - split), CIGAR_M);
}

// Base-level alignment along work.path; fills out.pos_0based and out.cigar.
void align_path(Work& work, std::string_view contig, std::string_view seq, int k,
                const MapConfig& cfg, Alignment& out) {
    work.forced_gap = false;
    const Anchor first = work.path.front();
    const int band = cfg.band_width;
    const int head_r = std::min(first.r, first.q + band);
    work.q_rev.assign(seq.rend() - first.q, seq.rend());
    work.r_rev.assign(contig.rend() - first.r, contig.rend() - first.r + head_r);
    const Cell head = banded_dp<true>(work, work.q_rev.data(), first.q, work.r_rev.data(), head_r,
                                      -band, band, cfg);
    append_cigar_op(out.cigar, static_cast<uint32_t>(first.q - head.q), CIGAR_S);
    // The head was aligned right to left, so its traceback is already in read order.
    out.cigar.insert(out.cigar.end(), work.ops.begin(), work.ops.end());
    out.pos_0based = first.r - head.r;

    Anchor cur = first;
    for (const Anchor& next : work.path) {
        if (next.q == cur.q) continue; // the first anchor
        bridge(work, seq.data() + cur.q, next.q - cur.q, contig.data() + cur.r, next.r - cur.r, cfg,
               out.cigar);
        cur = next;
    }
    append_cigar_op(out.cigar, static_cast<uint32_t>(k), CIGAR_M);
    cur.q += k;
    cur.r += k;

    const int tail_q = static_cast<int>(seq.size()) - cur.q;
    const int tail_r = static_cast<int>(std::min<int64_t>(static_cast<int64_t>(contig.size()) - cur.r,
                                                          int64_t{tail_q} + band));
    const Cell tail = banded_dp<true>(work, seq.data() + cur.q, tail_q, contig.data() + cur.r,
                                      tail_r, -band, band, cfg);
    for (size_t i = work.ops.size(); i-- > 0;) {
        append_cigar_op(out.cigar, cigar_len(work.ops[i]), static_cast<CigarOp>(cigar_op(work.ops[i])));
    }
    append_cigar_op(out.cigar, static_cast<uint32_t>(tail_q - tail.q), CIGAR_S);
}

// Affine-gap score of a replayed alignment, from its edit distance and CIGAR.
int cigar_score(const Alignment& aln, int aligned, const MapConfig& cfg) noexcept {
    int gap_bases = 0, gap_cost = 0;
    for (const uint32_t c : aln.cigar) {
        const uint8_t op = cigar_op(c);
        if (op != CIGAR_I && op != CIGAR_D) continue;
        gap_bases += static_cast<int>(cigar_len(c));
        gap_cost += cfg.gap_open + cfg.gap_ext * static_cast<int>(cigar_len(c));
    }
    const int mismatches = aln.nm - gap_bases;
    return cfg.match * (aligned - mismatches) - cfg.mismatch * mismatches - gap_cost;
}

// Base-level alignment of `read` along the chain in work.path; leaves `out` unmapped when fewer
// than `min_aligned` bases align or the replay check fails.
void emit_chain(Work& work, const Reference& ref, const FastqRead& read, const Chain& chain, int k,
                int64_t min_aligned, const MapConfig& cfg, Alignment& out, ThreadScratch& scratch) {
    std::string_view seq = read.seq;
    if (chain.is_rev) {
        revcomp_into(read.seq, scratch.rc1);
        seq = scratch.rc1;
    }
    const std::string_view contig = ref.contig_view(chain.cid);
    drop_detours(work.path);
    align_path(work, contig, seq, k, cfg, out);
    int64_t aligned = 0;
    for (const uint32_t c : out.cigar) {
        if (cigar_op(c) == CIGAR_M) aligned += cigar_len(c);
    }
    if (aligned < min_aligned ||
        !replay_cigar_nm(contig, out.pos_0based, seq, out.cigar, out.ref_len, out.nm)) {
        out.reset();
        return;
    }
    out.contig_id = chain.cid;
    out.is_rev = chain.is_rev;
    out.is_mapped = true;
    out.score = cigar_score(out, static_cast<int>(aligned), cfg);
}

// ---------------------------------------------------------------- MAPQ

// The same relative margin means more on a longer chain, so it is weighted by the root of the
// chain length in k-mers. Chains of less than four k-mers lose MAPQ.
void set_mapq(const Work& work, int k, Alignment& out) noexcept {
    const std::vector<Chain>& chains = work.chains;
    const Chain& primary = chains.front();
    int second = 0, close = 0;
    for (size_t i = 1; i < chains.size(); ++i) second = std::max(second, chains[i].score);
    for (size_t i = 1; i < chains.size(); ++i) close += chains[i].score * 10 >= second * 9;
    const double s1 = primary.score;
    const double ratio = second / s1;
    // Reported on the scale of the alignment score, so equal chains give equal AS and XS.
    out.second_score = static_cast<int32_t>(std::lround(ratio * out.score));
    const double scale = std::min(1.0, s1 / (4.0 * k));
    const double q = 10.0 * (1.0 - ratio) * std::sqrt(s1 / k) * scale -
                     4.343 * std::log(static_cast<double>(std::max(1, close)));
    out.mapq = static_cast<uint8_t>(std::clamp<long>(std::lround(q), 0, 60));
    if (work.forced_gap) out.mapq = std::min(out.mapq, kForcedGapMapq);
}

bool usable_length(const FastqRead& read, int k) noexcept {
    return read.seq.size() >= static_cast<size_t>(k) && read.seq.size() < (size_t{1} << kQposBits);
}

}  // namespace

void align_long_read(const Reference& ref, const MinimizerIndex& idx, const FastqRead& read,
                     const MapConfig& cfg, Alignment& out, ThreadScratch& scratch,
                     std::vector<CandidateHit>* ties) {
    out.reset();
    if (ties != nullptr) ties->clear();
    if (!usable_length(read, idx.k)) return;
    const int len = static_cast<int>(read.seq.size());
    Work& work = thread_work();
    extract_minimizers(read.seq, idx.k, idx.w, scratch.mins1);
    collect_anchors(work, idx, scratch.mins1, len, cfg);
    chain_anchors(work, ref, idx.k, cfg);
    extract_chains(work, ref, idx.k, len, cfg);
    if (work.chains.empty()) return;
    emit_chain(work, ref, read, work.chains.front(), idx.k, (int64_t{len} + 1) / 2, cfg, out, scratch);
    if (!out.is_mapped) return;
    set_mapq(work, idx.k, out);

    if (ties == nullptr || out.mapq >= kAmbiguousMapq || work.chains.size() < 2) return;
    const int min_score = static_cast<int>(kTieFraction * work.chains.front().score);
    for (const Chain& c : work.chains) {
        // Chains that start at one reference position are the same locus to emit_long_read_at.
        const bool known = std::any_of(ties->begin(), ties->end(), [&](const CandidateHit& t) {
            return t.cid == c.cid && t.pos_0based == c.r_beg && t.is_rev == c.is_rev;
        });
        if (c.score >= min_score && !known) ties->push_back({c.cid, c.r_beg, c.score, c.is_rev, false});
    }
}

void emit_long_read_at(const Reference& ref, const MinimizerIndex& idx, const FastqRead& read,
                       const CandidateHit& chosen, const MapConfig& cfg, uint8_t resolved_mapq,
                       Alignment& out, ThreadScratch& scratch) {
    out.reset();
    if (chosen.cid < 0 || !usable_length(read, idx.k)) return;
    const int len = static_cast<int>(read.seq.size());
    const Contig& contig = ref.contigs[static_cast<size_t>(chosen.cid)];
    const int64_t margin = std::max<int64_t>(kMinMargin, len / 2);
    const int64_t beg = std::max<int64_t>(0, chosen.pos_0based - margin);
    const int64_t end = std::min<int64_t>(contig.length, int64_t{chosen.pos_0based} + len + margin + 1);
    if (beg >= end) return;
    const Window window{contig.offset + static_cast<uint64_t>(beg), contig.offset + static_cast<uint64_t>(end),
                        chosen.is_rev};
    Work& work = thread_work();
    extract_minimizers(read.seq, idx.k, idx.w, scratch.mins1);
    collect_anchors(work, idx, scratch.mins1, len, cfg, &window);
    chain_anchors(work, ref, idx.k, cfg);
    extract_chain_at(work, ref, idx.k, len, chosen.pos_0based, cfg);
    if (work.chains.empty()) return;
    emit_chain(work, ref, read, work.chains.front(), idx.k, (int64_t{len} + 1) / 2, cfg, out, scratch);
    if (out.is_mapped) out.mapq = work.forced_gap ? std::min(resolved_mapq, kForcedGapMapq) : resolved_mapq;
}

}  // namespace crestmap
