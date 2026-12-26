// Short-read alignment: rarest-first seeding, diagonal clustering, ungapped fast path,
// anti-diagonal SIMD banded affine-gap DP, joint pair scoring, mate rescue and MAPQ.
#include "common.hpp"

#include <bit>
#include <cmath>
#include <cstring>
#include <tuple>

// Vector values never cross a translation-unit boundary, so the ABI note is irrelevant.
#pragma GCC diagnostic ignored "-Wpsabi"

namespace crestmap {
namespace {

using VecI16 = int16_t __attribute__((vector_size(32)));
using VecU8 = uint8_t __attribute__((vector_size(16)));

constexpr int kLanes = 16;            // DP cells per anti-diagonal
constexpr int kBand = 2 * kLanes;     // diagonals in the band: [-16, +15] around the center
constexpr int kHalfBand = kLanes;
constexpr int kPad = 48;              // sentinel padding around DP inputs
constexpr int kMaxShortLen = 4000;    // keeps int16 DP scores and the packed seed keys in range
constexpr int16_t kNegInf = -16000;
constexpr int16_t kOutside = -8000;   // score of a cell outside the read or the contig
constexpr int kNoClip = 1000;         // clip penalty that forces an end-to-end alignment
constexpr uint8_t kQuerySentinel = 1;
constexpr uint8_t kRefSentinel = 2;

constexpr size_t kMaxHits = 3000;     // seed-hit budget per read, spent rarest seed first
constexpr size_t kMinSeedsUsed = 4;   // seeds always used before the hit budget applies
constexpr uint32_t kRepeatOcc = 1000; // occurrence cap tried between the normal and the rescue cap
constexpr size_t kMinSeeds = 10;      // fewer usable seeds than this relaxes the cap
constexpr size_t kMaxScreened = 128;  // clusters screened, ranked with mate support
constexpr size_t kMaxRepeatHits = 12000;   // both budgets for reads that need seeds above the
constexpr size_t kMaxRepeatScreened = 256; // normal occurrence cap
constexpr size_t kMaxSolo = 16;       // clusters always screened on their own coverage
constexpr size_t kMaxDp = 100;        // clusters per non-repetitive read given to the banded DP
constexpr int kDenseSpan = 12;        // three mismatches within this many bases suggest a gap
constexpr int kDpSlack = 40;          // skip DP that cannot come this close to the best score
constexpr int kClusterGap = 12;       // max diagonal step inside one cluster
constexpr int kClusterSpan = 24;      // max diagonal spread of one cluster
constexpr int64_t kSameLocus = 30;    // placements this close are one locus
constexpr int kUnpairedPenalty = 25;
constexpr int kMaxIsizePenalty = 20;
constexpr size_t kMaxAnchors = 8;     // rescue anchors per mate
constexpr size_t kMaxTiedAnchors = 32; // the same when many tie for best and no pair is concordant
constexpr int kRescueK = 10;
constexpr int kRescueSlots = 2048;    // power of two
constexpr int kNoScore = -(1 << 28);
constexpr uint8_t kAmbiguousMapq = 20; // pairs with a mate below this report their ties
constexpr size_t kMaxTies = 96;
constexpr size_t kMinTiesPerMate = 8;  // loci of either mate combined when the pair is not concordant
constexpr int kTieSlack = 18;          // ties score at most this far below the chosen pair

struct Seed {
    uint32_t occ;
    uint32_t beg;
    uint32_t qpos;
    uint8_t is_rev;
};

struct Cluster {
    int64_t gdiag;    // DP band center
    int64_t best_diag;
    int32_t cid;
    int32_t cov;
    int32_t mate_cov; // best coverage of a concordant cluster of the mate
    bool is_rev;
    bool single_diag;
};

struct Candidate {
    int64_t gdiag = 0;      // global coordinate of read base 0 on this diagonal
    int32_t cid = -1;
    int32_t score = kNoScore;
    int32_t pair_score = kNoScore; // best concordant pair score through this candidate
    int32_t mate = -1;             // partner index of that pair
    bool is_rev = false;
    bool ungapped = false;         // full-length {len}M is the final alignment
    int32_t potential = kNoScore;  // upper estimate of the gapped score
    int64_t dp_diag = 0;
    int32_t cov = 0;               // seed coverage of its cluster, 0 when rescued
};

struct DpEnd {
    int score = kNoScore;
    int step = 0;
    int lane = 0;
};

struct Mate {
    int len = 0;
    std::string_view fwd;
    std::string_view rc;
    std::array<std::vector<uint8_t>, 2> rev_padded; // reversed oriented read, padded
    std::vector<Seed> seeds;
    std::vector<Cluster> clusters;
    std::vector<Candidate> cands;
    int best = kNoScore;
    bool repetitive = false; // seeded above the normal occurrence cap
    // Repeats can hide equally good placements from the search; these bound what was missed.
    int unseen = kNoScore; // highest score possible at a locus none of the seed hits point to
    int dropped_cov = 0;   // best seed coverage among the clusters that were not scored
    int unrescued = kNoScore; // best score among the anchors around which rescue did not look
    // k-mer lookup used by mate rescue, one per orientation
    std::array<bool, 2> has_kmers{};
    std::array<std::array<uint16_t, kRescueSlots>, 2> slot{}; // qpos + 1
    std::array<std::vector<uint16_t>, 2> next;
    std::array<std::vector<uint32_t>, 2> code;

    std::string_view oriented(bool is_rev) const noexcept { return is_rev ? rc : fwd; }
};

struct Work {
    std::array<Mate, 2> mate;
    std::vector<uint64_t> hits;
    std::vector<uint64_t> hits_tmp;
    std::vector<uint32_t> order;
    std::vector<uint32_t> solo;
    std::vector<uint8_t> ref_padded;
    std::vector<int16_t> start_bonus;
    std::vector<int16_t> end_bonus;
    int bonus_len = -1;
    int bonus_clip = -1;
    std::vector<int16_t> trace;
    std::vector<uint16_t> diag_hist;
    std::vector<TiedPair> pairs; // near-tied pairs before duplicates are dropped
};

Work& thread_work() {
    static thread_local Work work;
    return work;
}

// ---------------------------------------------------------------- read setup

void prepare_mate(Mate& m, const FastqRead& read, std::string& rc_buf) {
    revcomp_into(read.seq, rc_buf);
    m.fwd = read.seq;
    m.rc = rc_buf;
    m.len = static_cast<int>(read.seq.size());
    m.cands.clear();
    m.seeds.clear();
    m.best = kNoScore;
    m.unseen = kNoScore;
    m.dropped_cov = 0;
    m.unrescued = kNoScore;
    m.has_kmers = {false, false};
    const size_t n = read.seq.size();
    for (size_t s = 0; s < 2; ++s) {
        std::vector<uint8_t>& buf = m.rev_padded[s];
        buf.assign(n + 2 * kPad, kQuerySentinel);
        const std::string_view o = m.oriented(s != 0);
        for (size_t i = 0; i < n; ++i) buf[kPad + i] = static_cast<uint8_t>(o[n - 1 - i]);
    }
}

// ---------------------------------------------------------------- banded DP

// Semi-global affine-gap DP over the 32 diagonals around `diag` (contig-local position of
// read base 0). Each anti-diagonal of the band is one 16-lane vector. Read ends may be
// soft-clipped for `clip` points each. With kTrace, per-cell decisions go to work.trace:
//   bits 0-1 source of H (0 = M, 1 = deletion, 2 = insertion), bit 2 alignment starts here,
//   bit 3 deletion extends, bit 4 insertion extends.
template <bool kTrace>
DpEnd banded_dp(Work& work, const Mate& m, bool is_rev, std::string_view contig, int64_t diag,
                int clip, const MapConfig& cfg) {
    const int len = m.len;
    const int window = len + kBand;
    std::vector<uint8_t>& rbuf = work.ref_padded;
    rbuf.assign(static_cast<size_t>(window + 2 * kPad), kRefSentinel);
    const int64_t win_start = diag - kHalfBand;
    const int64_t lo = std::max<int64_t>(0, win_start);
    const int64_t hi = std::min<int64_t>(static_cast<int64_t>(contig.size()), win_start + window);
    if (hi <= lo) return {};
    std::memcpy(rbuf.data() + kPad + (lo - win_start), contig.data() + lo,
                static_cast<size_t>(hi - lo));

    if (work.bonus_len != len || work.bonus_clip != clip) {
        const size_t n = static_cast<size_t>(len + 2 * kPad);
        work.start_bonus.assign(n, static_cast<int16_t>(-clip));
        work.end_bonus.assign(n, static_cast<int16_t>(-clip));
        work.start_bonus[static_cast<size_t>(kPad + len - 1)] = 0;
        work.end_bonus[kPad] = 0;
        work.bonus_len = len;
        work.bonus_clip = clip;
    }
    const int steps = 2 * (len - 1) + kBand;
    if constexpr (kTrace) work.trace.resize(static_cast<size_t>(steps) * kLanes);

    const uint8_t* q0 = m.rev_padded[is_rev ? 1 : 0].data() + kPad + len - 1;
    const uint8_t* r0 = rbuf.data() + kPad;
    const int16_t* sb0 = work.start_bonus.data() + kPad + len - 1;
    const int16_t* eb0 = work.end_bonus.data() + kPad + len - 1;
    const int16_t open = static_cast<int16_t>(cfg.gap_open + cfg.gap_ext);
    const int16_t ext = static_cast<int16_t>(cfg.gap_ext);
    const int16_t mismatch = static_cast<int16_t>(cfg.mismatch);
    const int16_t span = static_cast<int16_t>(cfg.match + cfg.mismatch);

    const VecI16 neg = VecI16{} + kNegInf;
    VecI16 h1 = neg, h2 = neg, e1 = neg, f1 = neg;
    VecI16 best = VecI16{} - int16_t{30000};
    VecI16 best_step{};
    for (int s = 0; s < steps; ++s) {
        const int p = s & 1;
        const int h = s >> 1;
        VecU8 qv, rv;
        VecI16 sbv, ebv;
        std::memcpy(&qv, q0 - h, sizeof qv);
        std::memcpy(&rv, r0 + h + p, sizeof rv);
        std::memcpy(&sbv, sb0 - h, sizeof sbv);
        std::memcpy(&ebv, eb0 - h, sizeof ebv);
        const VecI16 eq = __builtin_convertvector(qv == rv, VecI16);
        const VecI16 outside =
            __builtin_convertvector((qv == kQuerySentinel) | (rv == kRefSentinel), VecI16);
        const VecI16 sub = (eq & span) - mismatch + (outside & kOutside);
        const VecI16 starts = h2 < sbv;
        const VecI16 mv = sub + (starts ? sbv : h2);

        VecI16 eh, ee, fh, ff;
        if (p) {
            eh = h1;
            ee = e1;
            fh = __builtin_shufflevector(h1, neg, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
            ff = __builtin_shufflevector(f1, neg, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
        } else {
            eh = __builtin_shufflevector(h1, neg, 16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
            ee = __builtin_shufflevector(e1, neg, 16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
            fh = h1;
            ff = f1;
        }
        const VecI16 eo = eh - open, ex = ee - ext;
        const VecI16 fo = fh - open, fx = ff - ext;
        const VecI16 e_ext = ex > eo;
        const VecI16 f_ext = fx > fo;
        const VecI16 ev = e_ext ? ex : eo;
        const VecI16 fv = f_ext ? fx : fo;
        const VecI16 gap_is_ins = fv > ev;
        const VecI16 gap = gap_is_ins ? fv : ev;
        const VecI16 from_gap = gap > mv;
        const VecI16 hv = from_gap ? gap : mv;

        const VecI16 cand = mv + ebv;
        const VecI16 better = cand > best;
        best = better ? cand : best;
        best_step = better ? VecI16{} + static_cast<int16_t>(s) : best_step;
        if constexpr (kTrace) {
            const VecI16 flags = (from_gap & (int16_t{1} - gap_is_ins)) | (starts & int16_t{4}) |
                                 (e_ext & int16_t{8}) | (f_ext & int16_t{16});
            std::memcpy(work.trace.data() + static_cast<size_t>(s) * kLanes, &flags, sizeof flags);
        }
        h2 = h1;
        h1 = hv;
        e1 = ev;
        f1 = fv;
    }
    DpEnd end;
    for (int c = 0; c < kLanes; ++c) {
        if (best[c] > end.score) end = {best[c], best_step[c], c};
    }
    return end;
}

// Turn the trace of the last banded_dp<true> call into pos and CIGAR.
void trace_back(const Work& work, const DpEnd& end, int len, int64_t diag, Alignment& out) {
    int s = end.step, c = end.lane;
    const int last_i = (s >> 1) - c;
    append_cigar_op(out.cigar, static_cast<uint32_t>(len - 1 - last_i), CIGAR_S);
    enum { kM, kDel, kIns, kAny } state = kM;
    int first_i = last_i;
    int64_t first_r = 0;
    for (;;) {
        const int flags = work.trace[static_cast<size_t>(s) * kLanes + static_cast<size_t>(c)];
        const int p = s & 1;
        if (state == kAny) state = (flags & 3) == 0 ? kM : (flags & 3) == 1 ? kDel : kIns;
        if (state == kM) {
            append_cigar_op(out.cigar, 1, CIGAR_M);
            first_i = (s >> 1) - c;
            first_r = (s >> 1) + c + p;
            if (flags & 4) break;
            s -= 2;
            state = kAny;
        } else if (state == kDel) {
            append_cigar_op(out.cigar, 1, CIGAR_D);
            if (!(flags & 8)) state = kAny;
            c -= 1 - p;
            --s;
        } else {
            append_cigar_op(out.cigar, 1, CIGAR_I);
            if (!(flags & 16)) state = kAny;
            c += p;
            --s;
        }
    }
    append_cigar_op(out.cigar, static_cast<uint32_t>(first_i), CIGAR_S);
    std::reverse(out.cigar.begin(), out.cigar.end());
    out.pos_0based = static_cast<int32_t>(diag - kHalfBand + first_r);
}

// ---------------------------------------------------------------- ungapped comparison

struct Ungapped {
    int score = 0;
    int clipped = 0;        // bases outside the best segment
    int mismatches = 0;     // over the full read
    bool gap_likely = false; // mismatches pile up as they do past an indel or between two
};

// Marks the top bit of every non-zero byte.
uint64_t nonzero_bytes(uint64_t x) noexcept {
    constexpr uint64_t kLow = 0x7f7f7f7f7f7f7f7fULL;
    return (((x & kLow) + kLow) | x) & ~kLow;
}

// Best gap-free score of read `a` against reference `b`, either end clippable for a penalty.
Ungapped score_ungapped(const char* a, const char* b, int len, const MapConfig& cfg) noexcept {
    static_assert(std::endian::native == std::endian::little);
    constexpr int kTracked = 64;
    std::array<int, kTracked> at;
    Ungapped u;
    int run = 0, run_start = 0, prev = 0;
    int best = kNoScore, best_start = 0, best_end = 0;
    const auto mismatch_at = [&](int p) {
        run += cfg.match * (p - prev);
        if (run - cfg.clip_penalty > best) {
            best = run - cfg.clip_penalty;
            best_start = run_start;
            best_end = p;
        }
        run -= cfg.mismatch;
        if (run < -cfg.clip_penalty) {
            run = -cfg.clip_penalty;
            run_start = p + 1;
        }
        prev = p + 1;
        if (u.mismatches < kTracked) at[static_cast<size_t>(u.mismatches)] = p;
        ++u.mismatches;
    };
    int i = 0;
    for (; i + 8 <= len; i += 8) {
        uint64_t x, y;
        std::memcpy(&x, a + i, 8);
        std::memcpy(&y, b + i, 8);
        for (uint64_t d = nonzero_bytes(x ^ y); d != 0; d &= d - 1) {
            mismatch_at(i + (std::countr_zero(d) >> 3));
        }
    }
    for (; i < len; ++i) {
        if (a[i] != b[i]) mismatch_at(i);
    }
    run += cfg.match * (len - prev);
    if (run >= best) {
        best = run;
        best_start = run_start;
        best_end = len;
    }
    u.score = best;
    u.clipped = len - (best_end - best_start);
    if (u.mismatches > kTracked) {
        u.gap_likely = true;
        return u;
    }
    for (int n = 2; n <= u.mismatches; ++n) {
        const int head = at[static_cast<size_t>(n - 1)] + 1;
        const int tail = len - at[static_cast<size_t>(u.mismatches - n)];
        if (std::min(head, tail) <= 4 * n) u.gap_likely = true;
    }
    // Two offsetting indels cost less than three mismatches, and hide between them.
    for (int n = 2; n < u.mismatches; ++n) {
        if (at[static_cast<size_t>(n)] - at[static_cast<size_t>(n - 2)] < kDenseSpan) u.gap_likely = true;
    }
    return u;
}

// Gap-free evaluation of one diagonal, with an upper estimate of what the DP could add.
Candidate evaluate_diagonal(const Mate& m, const Reference& ref, int32_t cid, bool is_rev,
                            int64_t gdiag, int64_t dp_diag, bool single_diag,
                            const MapConfig& cfg) {
    Candidate c;
    c.cid = cid;
    c.is_rev = is_rev;
    c.gdiag = gdiag;
    c.dp_diag = dp_diag;
    const int perfect = m.len * cfg.match;
    const int gap_cost = cfg.gap_open + cfg.gap_ext;
    c.potential = perfect - gap_cost;
    const Contig& contig = ref.contigs[static_cast<size_t>(cid)];
    const int64_t lo = static_cast<int64_t>(contig.offset);
    if (gdiag < lo || gdiag + m.len > lo + contig.length) return c;
    const Ungapped u =
        score_ungapped(m.oriented(is_rev).data(), ref.concat.data() + gdiag, m.len, cfg);
    c.score = u.score;
    c.ungapped = u.clipped == 0 && (u.mismatches <= 1 || (single_diag && !u.gap_likely));
    const int gain = u.clipped > 0 ? u.clipped * cfg.match + 2 * cfg.clip_penalty - gap_cost
                                   : u.mismatches * (cfg.match + cfg.mismatch) - gap_cost;
    c.potential = c.ungapped ? c.score : std::min(c.potential, c.score + std::max(0, gain));
    return c;
}

void refine_with_dp(Work& work, const Mate& m, const Reference& ref, const MapConfig& cfg,
                    Candidate& c) {
    const int64_t lo = static_cast<int64_t>(ref.contigs[static_cast<size_t>(c.cid)].offset);
    const int score = banded_dp<false>(work, m, c.is_rev, ref.contig_view(c.cid), c.dp_diag - lo,
                                       cfg.clip_penalty, cfg).score;
    if (score > c.score) {
        c.score = score;
        c.gdiag = c.dp_diag;
    }
}

// ---------------------------------------------------------------- seeding and clustering

void find_seeds(Mate& m, const MinimizerIndex& idx, const std::vector<Minimizer>& mins) {
    for (const Minimizer& mz : mins) {
        uint32_t beg = 0, end = 0;
        const uint32_t occ = idx.lookup(mz.hash, beg, end);
        if (occ == 0) continue;
        m.seeds.push_back({occ, beg, mz.pos, mz.is_rev});
        __builtin_prefetch(idx.positions.data() + beg);
    }
    std::sort(m.seeds.begin(), m.seeds.end(), [](const Seed& a, const Seed& b) {
        return a.occ != b.occ ? a.occ < b.occ : a.qpos < b.qpos;
    });
}

void prefetch_slots(const MinimizerIndex& idx, const std::vector<Minimizer>& mins) noexcept {
    if (idx.table.empty()) return;
    for (const Minimizer& mz : mins) {
        __builtin_prefetch(&idx.table[static_cast<size_t>((mz.hash ^ (mz.hash >> 32)) & idx.table_mask)]);
    }
}

// Sorts packed hits; radix passes pay off only for repeat reads with many hits.
void sort_hits(std::vector<uint64_t>& v, std::vector<uint64_t>& tmp) {
    if (v.size() < 400) {
        std::sort(v.begin(), v.end());
        return;
    }
    uint64_t varying = 0;
    for (const uint64_t x : v) varying |= x ^ v[0];
    tmp.resize(v.size());
    for (int shift = 0; shift < 64; shift += 8) {
        if (((varying >> shift) & 0xff) == 0) continue;
        std::array<uint32_t, 257> start{};
        for (const uint64_t x : v) ++start[((x >> shift) & 0xff) + 1];
        for (size_t i = 1; i < start.size(); ++i) start[i] += start[i - 1];
        for (const uint64_t x : v) tmp[start[(x >> shift) & 0xff]++] = x;
        v.swap(tmp);
    }
}

// Hit key: strand (1 bit) | global diagonal + read length | oriented query position (12 bits).
constexpr int kQposBits = 12;

// Highest score of a placement that shares none of the seeds whose hits are all known: the
// first `complete` ones and those absent from the reference. A seed is missing only when a
// mismatch falls on it or on its minimizer window, so seeds apart from each other need one each.
int unseen_score(Work& work, const Mate& m, size_t complete, const std::vector<Minimizer>& mins,
                 const MapConfig& cfg) {
    std::vector<uint32_t>& hidden = work.order; // positions of the other seeds
    hidden.clear();
    for (size_t i = complete; i < m.seeds.size(); ++i) hidden.push_back(m.seeds[i].qpos);
    std::sort(hidden.begin(), hidden.end());
    int mismatches = 0, reach = 0;
    for (const Minimizer& mz : mins) { // ascending positions
        const int pos = static_cast<int>(mz.pos);
        if (pos - (cfg.w - 1) < reach || std::binary_search(hidden.begin(), hidden.end(), mz.pos)) continue;
        ++mismatches;
        reach = pos + cfg.k + cfg.w - 1;
    }
    return m.len * cfg.match - mismatches * (cfg.match + cfg.mismatch);
}

void collect_hits(Work& work, Mate& m, const MinimizerIndex& idx, const MapConfig& cfg,
                  const std::vector<Minimizer>& mins) {
    work.hits.clear();
    size_t usable = 0;
    const uint32_t sat_cap = cfg.rescue_occ == UINT32_MAX ? UINT32_MAX : cfg.rescue_occ + 1;
    for (const uint32_t cap : {cfg.max_occ, kRepeatOcc, cfg.rescue_occ, sat_cap}) {
        if (usable >= kMinSeeds) break;
        while (usable < m.seeds.size() && m.seeds[usable].occ <= cap) ++usable;
    }
    m.repetitive = usable > 0 && m.seeds[usable - 1].occ > cfg.max_occ;
    const size_t max_hits = m.repetitive ? kMaxRepeatHits : kMaxHits;
    const uint32_t len = static_cast<uint32_t>(m.len);
    const uint32_t k = static_cast<uint32_t>(idx.k);
    size_t complete = 0; // seeds used with all of their occurrences; the index caps the others
    for (size_t i = 0; i < usable; ++i) {
        const Seed& s = m.seeds[i];
        if (i >= kMinSeedsUsed && work.hits.size() + s.occ > max_hits) break;
        for (uint32_t j = 0; j < s.occ; ++j) {
            const uint64_t occ = idx.positions[s.beg + j];
            const bool rev = occ_is_rev(occ) != (s.is_rev != 0);
            const uint32_t q = rev ? len - k - s.qpos : s.qpos;
            work.hits.push_back((static_cast<uint64_t>(rev) << 63) |
                                ((occ_gpos(occ) + len - q) << kQposBits) | q);
        }
        if (s.occ <= cfg.rescue_occ) ++complete;
    }
    if (complete < m.seeds.size()) m.unseen = unseen_score(work, m, complete, mins, cfg);
    sort_hits(work.hits, work.hits_tmp);
}

void cluster_hits(const Work& work, Mate& m, const Reference& ref, int k) {
    const int len = m.len;
    m.clusters.clear();
    constexpr uint64_t kQposMask = (uint64_t{1} << kQposBits) - 1;
    constexpr uint64_t kDiagMask = (uint64_t{1} << (63 - kQposBits)) - 1;
    const std::vector<uint64_t>& hits = work.hits;
    int32_t cid = -1;
    int64_t contig_lo = 0, contig_hi = 0;
    size_t i = 0;
    while (i < hits.size()) {
        const uint64_t strand = hits[i] >> 63;
        const int64_t first = static_cast<int64_t>((hits[i] >> kQposBits) & kDiagMask) - len;
        const int64_t gpos = first + static_cast<int64_t>(hits[i] & kQposMask);
        if (gpos < contig_lo || gpos >= contig_hi) {
            cid = ref.contig_of(static_cast<uint64_t>(gpos));
            const Contig& c = ref.contigs[static_cast<size_t>(cid)];
            contig_lo = static_cast<int64_t>(c.offset);
            contig_hi = contig_lo + c.length;
        }
        Cluster cl{first, first, cid, 0, 0, strand != 0, true};
        int64_t run_diag = first, last_diag = first;
        int run_cov = 0, best_cov = 0, covered_to = 0;
        for (; i < hits.size(); ++i) {
            const int64_t d = static_cast<int64_t>((hits[i] >> kQposBits) & kDiagMask) - len;
            const int q = static_cast<int>(hits[i] & kQposMask);
            if ((hits[i] >> 63) != strand || d - last_diag > kClusterGap ||
                d - first > kClusterSpan || d + q < contig_lo || d + q >= contig_hi) {
                break;
            }
            if (d != run_diag) {
                run_diag = d;
                run_cov = 0;
                covered_to = 0;
            }
            const int gain = q + k - std::max(q, covered_to);
            covered_to = q + k;
            run_cov += gain;
            cl.cov += gain;
            if (run_cov > best_cov) {
                best_cov = run_cov;
                cl.best_diag = d;
            }
            last_diag = d;
        }
        cl.cov = std::min(cl.cov, len);
        cl.single_diag = last_diag == first;
        cl.gdiag = cl.single_diag ? first : first + (last_diag - first) / 2;
        m.clusters.push_back(cl);
    }
}

// Record for every cluster the best coverage among concordant clusters of the mate
// (forward clusters of `a` against reverse clusters of `b`).
void link_clusters(Mate& a, Mate& b, const InsertStats& st) {
    const auto first_rev = [](const Mate& m) {
        return static_cast<size_t>(std::partition_point(m.clusters.begin(), m.clusters.end(),
                                                        [](const Cluster& c) { return !c.is_rev; }) -
                                   m.clusters.begin());
    };
    const size_t fwd_end = first_rev(a);
    size_t lo = first_rev(b);
    for (size_t i = 0; i < fwd_end; ++i) {
        Cluster& ca = a.clusters[i];
        const int64_t start = ca.gdiag - b.len;
        while (lo < b.clusters.size() && b.clusters[lo].gdiag < start + st.min_isize) ++lo;
        for (size_t j = lo; j < b.clusters.size() && b.clusters[j].gdiag <= start + st.max_isize;
             ++j) {
            Cluster& cb = b.clusters[j];
            if (cb.cid != ca.cid) continue;
            ca.mate_cov = std::max(ca.mate_cov, cb.cov);
            cb.mate_cov = std::max(cb.mate_cov, ca.cov);
        }
    }
}

// Pick the clusters worth screening: most joint coverage with the mate, plus the best few
// on their own coverage.
void select_clusters(Work& work, const std::vector<Cluster>& cls, size_t max_screened) {
    std::vector<uint32_t>& order = work.order;
    order.resize(cls.size());
    for (uint32_t i = 0; i < order.size(); ++i) order[i] = i;
    if (order.size() <= max_screened) return;
    const auto keep_top = [&](std::vector<uint32_t>& v, size_t n, const auto& key) {
        std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(n), v.end(),
                         [&](uint32_t a, uint32_t b) {
                             const int ka = key(cls[a]), kb = key(cls[b]);
                             return ka != kb ? ka > kb : a < b;
                         });
        v.resize(n);
    };
    work.solo = order;
    keep_top(work.solo, kMaxSolo, [](const Cluster& c) { return c.cov; });
    keep_top(order, max_screened - kMaxSolo, [](const Cluster& c) { return c.cov + c.mate_cov; });
    order.insert(order.end(), work.solo.begin(), work.solo.end());
    std::sort(order.begin(), order.end());
    order.erase(std::unique(order.begin(), order.end()), order.end());
}

int min_report_score(int len, const MapConfig& cfg) noexcept {
    return std::max(25 * cfg.match, len * cfg.match / 4) - cfg.clip_penalty;
}

// Score the seed clusters of one read; fills m.cands in (strand, diagonal) order.
void score_candidates(Work& work, Mate& m, const Reference& ref, const MapConfig& cfg) {
    if (m.clusters.empty()) return;
    select_clusters(work, m.clusters, m.repetitive ? kMaxRepeatScreened : kMaxScreened);
    if (work.order.size() < m.clusters.size()) {
        size_t next = 0;
        for (uint32_t i = 0; i < m.clusters.size(); ++i) {
            if (next < work.order.size() && work.order[next] == i) ++next;
            else m.dropped_cov = std::max(m.dropped_cov, m.clusters[i].cov);
        }
    }
    for (const uint32_t i : work.order) {
        const char* p = ref.concat.data() + std::max<int64_t>(0, m.clusters[i].best_diag);
        for (int off = 0; off < m.len + 64; off += 64) __builtin_prefetch(p + off);
    }
    for (const uint32_t i : work.order) {
        const Cluster& cl = m.clusters[i];
        m.cands.push_back(evaluate_diagonal(m, ref, cl.cid, cl.is_rev, cl.best_diag, cl.gdiag,
                                            cl.single_diag, cfg));
        m.cands.back().cov = cl.cov;
        m.best = std::max(m.best, m.cands.back().score);
    }
    std::vector<uint32_t>& order = work.order;
    order.clear();
    for (uint32_t i = 0; i < m.cands.size(); ++i) {
        if (!m.cands[i].ungapped && m.cands[i].potential >= m.best - kDpSlack) order.push_back(i);
    }
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        const int pa = m.cands[a].potential, pb = m.cands[b].potential;
        return pa != pb ? pa > pb : a < b;
    });
    if (!m.repetitive && order.size() > kMaxDp) order.resize(kMaxDp);
    for (const uint32_t i : order) {
        Candidate& c = m.cands[i];
        if (c.potential < m.best - kDpSlack) break;
        refine_with_dp(work, m, ref, cfg, c);
        m.best = std::max(m.best, c.score);
    }
    const int min_score = min_report_score(m.len, cfg);
    std::erase_if(m.cands, [&](const Candidate& c) { return c.score < min_score; });
    if (m.cands.empty()) m.best = kNoScore;
    std::sort(m.cands.begin(), m.cands.end(), [](const Candidate& a, const Candidate& b) {
        if (a.is_rev != b.is_rev) return b.is_rev;
        return a.gdiag != b.gdiag ? a.gdiag < b.gdiag : a.score > b.score;
    });
}

void find_clusters(Work& work, Mate& m, const Reference& ref, const MinimizerIndex& idx,
                   const MapConfig& cfg, const std::vector<Minimizer>& mins) {
    find_seeds(m, idx, mins);
    collect_hits(work, m, idx, cfg, mins);
    cluster_hits(work, m, ref, idx.k);
}

// ---------------------------------------------------------------- pairing

int isize_penalty(double isize, const InsertStats& st) noexcept {
    const double z = std::abs(isize - st.mean) / std::max(1.0, st.sd);
    if (z <= 1.5) return 0;
    return static_cast<int>(std::min<double>(kMaxIsizePenalty, 0.5 * (z * z - 2.25)) + 0.5);
}

// Joint score of a candidate of `a` and one of `b`; kNoScore when they are not concordant.
int concordant_score(const Mate& a, const Mate& b, const Candidate& ca, const Candidate& cb,
                     const InsertStats& st) noexcept {
    if (ca.cid != cb.cid || ca.is_rev == cb.is_rev) return kNoScore;
    const int64_t isize = ca.is_rev ? ca.gdiag + a.len - cb.gdiag : cb.gdiag + b.len - ca.gdiag;
    if (isize < st.min_isize || isize > st.max_isize) return kNoScore;
    return ca.score + cb.score - isize_penalty(static_cast<double>(isize), st);
}

void link_pair(Mate& a, Mate& b, size_t ia, size_t ib, const InsertStats& st) {
    Candidate& ca = a.cands[ia];
    Candidate& cb = b.cands[ib];
    const int score = concordant_score(a, b, ca, cb, st);
    if (score > ca.pair_score) {
        ca.pair_score = score;
        ca.mate = static_cast<int32_t>(ib);
    }
    if (score > cb.pair_score) {
        cb.pair_score = score;
        cb.mate = static_cast<int32_t>(ia);
    }
}

// Link all concordant forward(a) x reverse(b) pairs with a sliding window.
void link_orientation(Mate& a, Mate& b, const InsertStats& st) {
    const auto first_rev = [](const Mate& m) {
        return static_cast<size_t>(std::find_if(m.cands.begin(), m.cands.end(),
                                                [](const Candidate& c) { return c.is_rev; }) -
                                   m.cands.begin());
    };
    const size_t fwd_end = first_rev(a);
    size_t lo = first_rev(b);
    for (size_t i = 0; i < fwd_end; ++i) {
        const int64_t start = a.cands[i].gdiag - b.len;
        while (lo < b.cands.size() && b.cands[lo].gdiag < start + st.min_isize) ++lo;
        for (size_t j = lo; j < b.cands.size() && b.cands[j].gdiag <= start + st.max_isize; ++j) {
            link_pair(a, b, i, j, st);
        }
    }
}

// ---------------------------------------------------------------- mate rescue

uint32_t rescue_slot(uint32_t code) noexcept {
    return (code * 2654435761u) >> (32 - std::countr_zero(unsigned{kRescueSlots}));
}

constexpr uint32_t kRescueMask = (1u << (2 * kRescueK)) - 1;

void build_rescue_kmers(Mate& m, bool is_rev) {
    const size_t s = is_rev ? 1 : 0;
    m.has_kmers[s] = true;
    m.slot[s].fill(0);
    m.next[s].assign(static_cast<size_t>(m.len), 0);
    m.code[s].assign(static_cast<size_t>(m.len), 0);
    const std::string_view o = m.oriented(is_rev);
    uint32_t code = 0;
    int valid = 0;
    for (int i = 0; i < m.len; ++i) {
        const uint8_t b = base_to_2bit(o[static_cast<size_t>(i)]);
        code = ((code << 2) | (b & 3u)) & kRescueMask;
        valid = b < 4 ? valid + 1 : 0;
        if (valid < kRescueK) continue;
        const size_t q = static_cast<size_t>(i + 1 - kRescueK);
        uint16_t& head = m.slot[s][rescue_slot(code)];
        m.code[s][q] = code;
        m.next[s][q] = head;
        head = static_cast<uint16_t>(q + 1);
    }
}

// Search the window where `m` must lie given its mate's `anchor`; returns the index of the
// new candidate or -1.
int rescue_mate(Work& work, Mate& m, const Candidate& anchor, int anchor_len, const Reference& ref,
                const InsertStats& st, const MapConfig& cfg) {
    const Contig& contig = ref.contigs[static_cast<size_t>(anchor.cid)];
    const int64_t clo = static_cast<int64_t>(contig.offset);
    const int64_t chi = clo + contig.length;
    const bool is_rev = !anchor.is_rev;
    const int64_t anchor_end = anchor.gdiag + anchor_len;
    int64_t lo = is_rev ? anchor.gdiag + st.min_isize - m.len : anchor_end - st.max_isize;
    int64_t hi = is_rev ? anchor.gdiag + st.max_isize : anchor_end - st.min_isize + m.len;
    lo = std::max(lo, clo);
    hi = std::min(hi, chi);
    if (m.len < 25 || hi - lo < 25) return -1;

    const size_t s = is_rev ? 1 : 0;
    if (!m.has_kmers[s]) build_rescue_kmers(m, is_rev);
    const size_t span = static_cast<size_t>(hi - lo);
    std::vector<uint16_t>& hist = work.diag_hist;
    hist.assign(span + static_cast<size_t>(m.len), 0);
    uint32_t code = 0;
    int valid = 0;
    for (size_t i = 0; i < span; ++i) {
        const uint8_t b = base_to_2bit(ref.concat[static_cast<size_t>(lo) + i]);
        code = ((code << 2) | (b & 3u)) & kRescueMask;
        valid = b < 4 ? valid + 1 : 0;
        if (valid < kRescueK) continue;
        for (uint16_t e = m.slot[s][rescue_slot(code)]; e != 0; e = m.next[s][e - 1u]) {
            const size_t q = e - 1u;
            if (m.code[s][q] == code) {
                ++hist[i + 1 - kRescueK + static_cast<size_t>(m.len) - q];
            }
        }
    }
    Candidate best;
    int64_t tried = -1;
    for (int round = 0; round < 2; ++round) {
        int64_t top = -1;
        uint16_t top_count = 1; // one shared k-mer is not evidence
        for (size_t d = 0; d < hist.size(); ++d) {
            if (hist[d] <= top_count) continue;
            if (tried >= 0 && std::abs(static_cast<int64_t>(d) - tried) <= kClusterGap) continue;
            top_count = hist[d];
            top = static_cast<int64_t>(d);
        }
        if (top < 0) break;
        tried = top;
        const int64_t gdiag = lo + top - m.len;
        Candidate cand = evaluate_diagonal(m, ref, anchor.cid, is_rev, gdiag, gdiag, true, cfg);
        if (!cand.ungapped) refine_with_dp(work, m, ref, cfg, cand);
        if (cand.score > best.score) best = cand;
        if (best.ungapped) break;
    }
    if (best.score < min_report_score(m.len, cfg)) return -1;
    m.best = std::max(m.best, best.score);
    m.cands.push_back(best);
    return static_cast<int>(m.cands.size()) - 1;
}

// Rescue partners for the best anchors of `a` that lack a good concordant partner but could
// still reach the current best pair score.
void rescue_partners(Work& work, Mate& a, Mate& b, const Reference& ref, const InsertStats& st,
                     const MapConfig& cfg, int best_pair) {
    const int perfect = b.len * cfg.match;
    std::vector<uint32_t>& anchors = work.order;
    anchors.clear();
    for (uint32_t i = 0; i < a.cands.size(); ++i) {
        const Candidate& c = a.cands[i];
        if (c.score + perfect < best_pair) continue;
        if (c.pair_score - c.score >= std::max(b.best, perfect * 3 / 4) - kUnpairedPenalty) continue;
        anchors.push_back(i);
    }
    if (anchors.size() > kMaxAnchors) {
        std::sort(anchors.begin(), anchors.end(), [&](uint32_t x, uint32_t y) {
            const int sx = a.cands[x].score, sy = a.cands[y].score;
            return sx != sy ? sx > sy : x < y;
        });
        size_t count = kMaxAnchors;
        if (best_pair == kNoScore) {
            const size_t limit = std::min(anchors.size(), kMaxTiedAnchors);
            while (count < limit && a.cands[anchors[count]].score >= a.best - kTieSlack) ++count;
        }
        if (count < anchors.size()) a.unrescued = a.cands[anchors[count]].score;
        anchors.resize(count);
    }
    for (const uint32_t i : anchors) {
        const int added = rescue_mate(work, b, a.cands[i], a.len, ref, st, cfg);
        if (added >= 0) link_pair(a, b, i, static_cast<size_t>(added), st);
    }
}

// ---------------------------------------------------------------- MAPQ and output

bool same_locus(const Candidate& a, const Candidate& b) noexcept {
    return a.is_rev == b.is_rev && a.cid == b.cid && std::abs(a.gdiag - b.gdiag) <= kSameLocus;
}

// MAPQ from the margin to the best alternative locus and the number of near-equal ones.
uint8_t margin_mapq(int margin, int rivals) noexcept {
    if (margin <= 0) return 0;
    const double q = 3.0 * margin - 4.343 * std::log(static_cast<double>(std::max(1, rivals)));
    return static_cast<uint8_t>(std::clamp(q + 0.5, 1.0, 60.0));
}

struct Choice {
    int value;    // score of the chosen placement
    int second;   // best score of any other locus
    int rivals;   // other loci within 10 points of `second`
};

template <typename Value>
Choice compare_loci(const Mate& m, size_t chosen, const Value& value) {
    Choice ch{value(m.cands[chosen]), 0, 0};
    for (const Candidate& c : m.cands) {
        if (!same_locus(c, m.cands[chosen])) ch.second = std::max(ch.second, value(c));
    }
    for (const Candidate& c : m.cands) {
        if (value(c) + 10 > ch.second && !same_locus(c, m.cands[chosen])) ++ch.rivals;
    }
    return ch;
}

// Highest score that a placement missed by the search could have; kNoScore when nothing
// comparable to `c` was missed. A mismatch costs a cluster at most `site` bases of coverage.
int hidden_score(const Mate& m, const Candidate& c, const MapConfig& cfg) noexcept {
    if (m.dropped_cov == 0 || 2 * m.dropped_cov < c.cov) return m.unseen;
    const int site = 2 * (cfg.k + cfg.w - 1) - 1;
    const int missing = std::max(0, c.cov - m.dropped_cov);
    return std::max(m.unseen, m.best - (missing + site - 1) / site * (cfg.match + cfg.mismatch));
}

// MAPQ against the visible loci and against the pool that may hide more of them. `lost` is what
// the reported alignment scores below the candidate.
uint8_t placement_mapq(const Choice& ch, int hidden, int lost) noexcept {
    const int value = ch.value - std::max(0, lost);
    return std::min(margin_mapq(value - ch.second, ch.rivals),
                    margin_mapq(value - hidden, static_cast<int>(kMaxScreened)));
}

// Write the base-level alignment of `cand`; leaves `out` unmapped when it fails the
// aligned-length rules, the minimum score or the replay check.
void emit(Work& work, const Mate& m, const Candidate& cand, const Reference& ref,
          const MapConfig& cfg, Alignment& out) {
    const std::string_view contig = ref.contig_view(cand.cid);
    const int64_t diag =
        cand.gdiag - static_cast<int64_t>(ref.contigs[static_cast<size_t>(cand.cid)].offset);
    const auto enough_aligned = [&] {
        int aligned = 0;
        for (const uint32_t c : out.cigar) {
            if (cigar_op(c) == CIGAR_M) aligned += static_cast<int>(cigar_len(c));
        }
        return aligned >= 25 && aligned * 2 >= m.len;
    };
    if (cand.ungapped) {
        out.cigar.push_back(make_cigar(static_cast<uint32_t>(m.len), CIGAR_M));
        out.pos_0based = static_cast<int32_t>(diag);
        out.score = cand.score;
    } else {
        for (const int clip : {cfg.clip_penalty, kNoClip}) {
            out.cigar.clear();
            const DpEnd end = banded_dp<true>(work, m, cand.is_rev, contig, diag, clip, cfg);
            if (end.score <= -kNoClip) return;
            trace_back(work, end, m.len, diag, out);
            out.score = end.score;
            if (enough_aligned()) break;
        }
    }
    // An alignment redone end to end can score far below the clipped one that was accepted.
    if (!enough_aligned() || out.score < min_report_score(m.len, cfg) ||
        !replay_cigar_nm(contig, out.pos_0based, m.oriented(cand.is_rev), out.cigar, out.ref_len,
                         out.nm)) {
        out.reset();
        return;
    }
    out.contig_id = cand.cid;
    out.is_rev = cand.is_rev;
    out.is_mapped = true;
}

size_t best_index(const Mate& m) {
    size_t best = 0;
    for (size_t i = 1; i < m.cands.size(); ++i) {
        if (m.cands[i].score > m.cands[best].score) best = i;
    }
    return best;
}

void emit_single(Work& work, const Mate& m, const Reference& ref, const MapConfig& cfg,
                 Alignment& out) {
    if (m.cands.empty()) return;
    const size_t best = best_index(m);
    const Candidate& c = m.cands[best];
    const Choice ch = compare_loci(m, best, [](const Candidate& x) { return x.score; });
    emit(work, m, c, ref, cfg, out);
    if (!out.is_mapped) return;
    out.second_score = ch.second;
    out.mapq = placement_mapq(ch, hidden_score(m, c, cfg), c.score - out.score);
}

// A placement hidden from `m` pairs either with one hidden from its partner or with none: mate
// rescue covers the surroundings of the partner's visible placements. Where it ran out of
// anchors, a mate that only rescue could place may fit just as well next to a skipped one.
void emit_paired(Work& work, const Mate& m, size_t chosen, const Mate& partner, size_t partner_chosen,
                 const Reference& ref, const MapConfig& cfg, Alignment& out) {
    const Candidate& c = m.cands[chosen];
    const int unpaired = partner.best - kUnpairedPenalty;
    const Choice ch = compare_loci(m, chosen, [&](const Candidate& x) {
        return std::max(x.pair_score, x.score + unpaired);
    });
    const Choice alone = compare_loci(m, chosen, [](const Candidate& x) { return x.score; });
    emit(work, m, c, ref, cfg, out);
    if (!out.is_mapped) return;
    out.second_score = alone.second;
    const Candidate& other = partner.cands[partner_chosen];
    int hidden = hidden_score(m, c, cfg) + std::max(hidden_score(partner, other, cfg), unpaired);
    if (other.cov == 0) hidden = std::max(hidden, m.unrescued + other.score);
    if (c.cov == 0) hidden = std::max(hidden, partner.unrescued + c.score);
    out.mapq = placement_mapq(ch, hidden, c.score - out.score);
}

// Forward mate first and insert size in range, judged on the final alignments: clipping and
// gaps move their ends away from the seed diagonals used for pairing.
bool is_concordant(const Alignment& a, const Alignment& b, const InsertStats& st) noexcept {
    if (!a.is_mapped || !b.is_mapped || a.contig_id != b.contig_id || a.is_rev == b.is_rev) return false;
    const Alignment& fwd = a.is_rev ? b : a;
    const Alignment& rev = a.is_rev ? a : b;
    const int64_t isize = int64_t{rev.pos_0based} + rev.ref_len - fwd.pos_0based;
    return fwd.pos_0based <= rev.pos_0based && isize >= st.min_isize && isize <= st.max_isize;
}

// ---------------------------------------------------------------- ties

bool same_locus(const CandidateHit& a, const CandidateHit& b) noexcept {
    return a.is_rev == b.is_rev && a.cid == b.cid &&
           std::abs(int64_t{a.pos_0based} - b.pos_0based) <= kSameLocus;
}

bool by_strand_and_diagonal(const Candidate* a, const Candidate* b) noexcept {
    return a->is_rev != b->is_rev ? b->is_rev : a->gdiag < b->gdiag;
}

// Fill `ties` with the chosen pair (ia, ib) and then the distinct pairs that score close to it,
// best first: concordant ones and, unless the chosen pair is `proper`, free combinations of the
// best loci of both mates. A mate without candidates takes part as an empty hit.
void collect_ties(Work& work, size_t ia, size_t ib, bool proper, const Reference& ref,
                  const InsertStats& st, std::vector<TiedPair>& ties) {
    static constexpr Candidate kAbsent{.score = 0};
    const Mate& a = work.mate[0];
    const Mate& b = work.mate[1];
    const auto to_hit = [&](const Candidate& c) {
        if (c.cid < 0) return CandidateHit{};
        const int64_t offset = static_cast<int64_t>(ref.contigs[static_cast<size_t>(c.cid)].offset);
        return CandidateHit{c.cid, static_cast<int32_t>(c.gdiag - offset), c.score, c.is_rev, c.ungapped};
    };
    const auto to_pair = [&](const Candidate& ca, const Candidate& cb) {
        const int joint = concordant_score(a, b, ca, cb, st);
        const bool concordant = joint != kNoScore;
        return TiedPair{to_hit(ca), to_hit(cb), concordant ? joint : ca.score + cb.score - kUnpairedPenalty,
                        concordant};
    };
    ties.push_back(to_pair(a.cands.empty() ? kAbsent : a.cands[ia], b.cands.empty() ? kAbsent : b.cands[ib]));
    const int min_score = ties[0].pair_score - kTieSlack;

    // Only candidates that can reach the minimum with the best partner.
    const auto shortlist = [&](const Mate& m, const Mate& partner) {
        std::vector<const Candidate*> list;
        const int partner_best = partner.cands.empty() ? 0 : partner.best;
        for (const Candidate& c : m.cands) {
            if (c.score + partner_best >= min_score) list.push_back(&c);
        }
        if (m.cands.empty()) list.push_back(&kAbsent);
        std::sort(list.begin(), list.end(), by_strand_and_diagonal);
        return list;
    };
    std::vector<const Candidate*> list_a = shortlist(a, b), list_b = shortlist(b, a);
    std::vector<TiedPair>& pairs = work.pairs;
    pairs.clear();
    for (const Candidate* ca : list_a) {
        Candidate from; // leftmost concordant partner
        from.is_rev = !ca->is_rev;
        from.gdiag = ca->is_rev ? ca->gdiag + a.len - st.max_isize : ca->gdiag + st.min_isize - b.len;
        const int64_t last = from.gdiag + st.max_isize - st.min_isize;
        for (auto it = std::lower_bound(list_b.begin(), list_b.end(), &from, by_strand_and_diagonal);
             it != list_b.end() && (*it)->is_rev == from.is_rev && (*it)->gdiag <= last; ++it) {
            const TiedPair p = to_pair(*ca, **it);
            if (p.proper && p.pair_score >= min_score) pairs.push_back(p);
        }
    }
    if (!proper) {
        const auto keep_best_loci = [](std::vector<const Candidate*>& list) {
            std::stable_sort(list.begin(), list.end(),
                             [](const Candidate* x, const Candidate* y) { return x->score > y->score; });
            size_t kept = 0;
            for (size_t i = 0; i < list.size() && kept < kMaxTies; ++i) {
                const auto end = list.begin() + static_cast<std::ptrdiff_t>(kept);
                if (std::none_of(list.begin(), end, [&](const Candidate* c) { return same_locus(*c, *list[i]); })) {
                    list[kept++] = list[i];
                }
            }
            list.resize(kept);
        };
        keep_best_loci(list_a);
        keep_best_loci(list_b);
        // Both mates get alternatives; one with few loci leaves its share to the other.
        size_t nb = std::min(list_b.size(), kMinTiesPerMate);
        const size_t na = std::min(list_a.size(), kMaxTies / std::max<size_t>(1, nb));
        nb = std::min(list_b.size(), kMaxTies / std::max<size_t>(1, na));
        for (size_t i = 0; i < na; ++i) {
            for (size_t j = 0; j < nb; ++j) {
                const TiedPair p = to_pair(*list_a[i], *list_b[j]);
                if (p.pair_score >= min_score) pairs.push_back(p);
            }
        }
    }
    std::sort(pairs.begin(), pairs.end(), [](const TiedPair& x, const TiedPair& y) {
        const auto key = [](const TiedPair& p) {
            return std::tuple(-p.pair_score, p.r1.cid, p.r1.pos_0based, p.r1.is_rev, p.r2.cid,
                              p.r2.pos_0based, p.r2.is_rev);
        };
        return key(x) < key(y);
    });
    for (const TiedPair& p : pairs) {
        if (ties.size() == kMaxTies) break;
        if (std::none_of(ties.begin(), ties.end(), [&](const TiedPair& t) {
                return same_locus(t.r1, p.r1) && same_locus(t.r2, p.r2);
            })) {
            ties.push_back(p);
        }
    }
}

}  // namespace

void align_short_single(const Reference& ref, const MinimizerIndex& idx, const FastqRead& read,
                        const MapConfig& cfg, Alignment& out, ThreadScratch& scratch) {
    out.reset();
    if (read.seq.empty() || read.seq.size() > kMaxShortLen) return;
    Work& work = thread_work();
    Mate& m = work.mate[0];
    prepare_mate(m, read, scratch.rc1);
    extract_minimizers(read.seq, idx.k, idx.w, scratch.mins1);
    prefetch_slots(idx, scratch.mins1);
    find_clusters(work, m, ref, idx, cfg, scratch.mins1);
    score_candidates(work, m, ref, cfg);
    emit_single(work, m, ref, cfg, out);
}

void align_short_pair(const Reference& ref, const MinimizerIndex& idx, const FastqRead& r1,
                      const FastqRead& r2, const InsertStats& isize, const MapConfig& cfg,
                      Alignment& out1, Alignment& out2, ThreadScratch& scratch,
                      std::vector<TiedPair>* ties) {
    if (ties != nullptr) ties->clear();
    if (r1.seq.empty() || r2.seq.empty() || r1.seq.size() > kMaxShortLen ||
        r2.seq.size() > kMaxShortLen) {
        align_short_single(ref, idx, r1, cfg, out1, scratch);
        align_short_single(ref, idx, r2, cfg, out2, scratch);
        return;
    }
    out1.reset();
    out2.reset();
    Work& work = thread_work();
    Mate& a = work.mate[0];
    Mate& b = work.mate[1];
    prepare_mate(a, r1, scratch.rc1);
    prepare_mate(b, r2, scratch.rc2);
    extract_minimizers(r1.seq, idx.k, idx.w, scratch.mins1);
    prefetch_slots(idx, scratch.mins1);
    extract_minimizers(r2.seq, idx.k, idx.w, scratch.mins2);
    prefetch_slots(idx, scratch.mins2);
    find_clusters(work, a, ref, idx, cfg, scratch.mins1);
    find_clusters(work, b, ref, idx, cfg, scratch.mins2);
    link_clusters(a, b, isize);
    link_clusters(b, a, isize);
    score_candidates(work, a, ref, cfg);
    score_candidates(work, b, ref, cfg);

    link_orientation(a, b, isize);
    link_orientation(b, a, isize);
    const auto best_pair_index = [&] {
        size_t best = 0;
        for (size_t i = 1; i < a.cands.size(); ++i) {
            if (a.cands[i].pair_score > a.cands[best].pair_score) best = i;
        }
        return best;
    };
    int best_pair = kNoScore;
    if (!a.cands.empty()) best_pair = a.cands[best_pair_index()].pair_score;
    const size_t seeded_a = a.cands.size();
    rescue_partners(work, a, b, ref, isize, cfg, best_pair);
    if (seeded_a != 0 || !b.cands.empty()) rescue_partners(work, b, a, ref, isize, cfg, best_pair);

    const auto report_ties = [&](size_t ia, size_t ib, bool proper) {
        if (ties == nullptr || (a.cands.empty() && b.cands.empty())) return;
        if (out1.mapq >= kAmbiguousMapq && out2.mapq >= kAmbiguousMapq) return;
        collect_ties(work, ia, ib, proper, ref, isize, *ties);
    };
    if (a.cands.empty() || b.cands.empty()) {
        emit_single(work, a, ref, cfg, out1);
        emit_single(work, b, ref, cfg, out2);
        report_ties(best_index(a), best_index(b), false);
        return;
    }
    size_t ia = best_pair_index();
    size_t ib = 0;
    const bool proper = a.cands[ia].pair_score > a.best + b.best - kUnpairedPenalty;
    if (proper) {
        ib = static_cast<size_t>(a.cands[ia].mate);
    } else {
        ia = best_index(a);
        ib = best_index(b);
    }
    emit_paired(work, a, ia, b, ib, ref, cfg, out1);
    emit_paired(work, b, ib, a, ia, ref, cfg, out2);
    out1.proper_pair = out2.proper_pair = proper && is_concordant(out1, out2, isize);
    report_ties(ia, ib, proper);
}

void align_short_locus(const Reference& ref, const FastqRead& read, const CandidateHit& hit,
                       const MapConfig& cfg, Alignment& out, ThreadScratch& scratch) {
    out.reset();
    if (hit.cid < 0 || read.seq.empty() || read.seq.size() > kMaxShortLen) return;
    Work& work = thread_work();
    Mate& m = work.mate[0];
    prepare_mate(m, read, scratch.rc1);
    const int64_t gdiag = static_cast<int64_t>(ref.contigs[static_cast<size_t>(hit.cid)].offset) + hit.pos_0based;
    // Rescoring the diagonal keeps the result independent of the score stored in the hit.
    Candidate c = evaluate_diagonal(m, ref, hit.cid, hit.is_rev, gdiag, gdiag, hit.ungapped, cfg);
    c.ungapped = c.ungapped && hit.ungapped;
    emit(work, m, c, ref, cfg, out);
}

void emit_short_pair_at(const Reference& ref, const FastqRead& r1, const FastqRead& r2,
                        const TiedPair& chosen, const InsertStats& isize, const MapConfig& cfg,
                        uint8_t resolved_mapq1, uint8_t resolved_mapq2, Alignment& out1,
                        Alignment& out2, ThreadScratch& scratch) {
    align_short_locus(ref, r1, chosen.r1, cfg, out1, scratch);
    align_short_locus(ref, r2, chosen.r2, cfg, out2, scratch);
    if (out1.is_mapped) out1.mapq = resolved_mapq1;
    if (out2.is_mapped) out2.mapq = resolved_mapq2;
    out1.proper_pair = out2.proper_pair = chosen.proper && is_concordant(out1, out2, isize);
}

}  // namespace crestmap
