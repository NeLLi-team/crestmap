#include "common.hpp"

#include <cstdlib>
#include <mutex>
#include <numeric>
#include <type_traits>
#include <utility>

namespace crestmap {
namespace {

// A nonzero length makes every indel key nonzero, even at the first base.
class IndelTable {
    std::vector<uint64_t> keys;
    std::vector<uint16_t> counts;
    size_t used = 0;

    size_t slot(uint64_t key) const {
        const size_t mask = keys.size() - 1;
        size_t i = hash64(key, UINT64_MAX) & mask;
        while (keys[i] && keys[i] != key) i = (i + 1) & mask;
        return i;
    }

public:
    explicit IndelTable(size_t n = 1024) : keys(n), counts(n) {}

    uint16_t lookup(uint64_t key) const { return counts[slot(key)]; }

    void increment(uint64_t key) {
        const size_t i = slot(key);
        if (keys[i]) {
            if (counts[i] < UINT16_MAX) ++counts[i];
            return;
        }
        keys[i] = key;
        counts[i] = 1;
        if (++used * 20 <= keys.size() * 13) return;
        IndelTable larger(keys.size() * 2);
        for (size_t j = 0; j < keys.size(); ++j) {
            if (!keys[j]) continue;
            const size_t dest = larger.slot(keys[j]);
            larger.keys[dest] = keys[j];
            larger.counts[dest] = counts[j];
        }
        larger.used = used;
        *this = std::move(larger);
    }
};

int lane(uint32_t packed, uint8_t base) {
    return (packed >> (8 * base)) & 255;
}

int depth(uint32_t packed) {
    const uint32_t halves = (packed & 0x00ff00ff) + ((packed >> 8) & 0x00ff00ff);
    return (halves & 0xffff) + (halves >> 16);
}

int max_count(uint32_t packed) {
    return std::max({lane(packed, 0), lane(packed, 1), lane(packed, 2), lane(packed, 3)});
}

// The same oriented query coordinate selects the nucleotide and its quality.
struct Query {
    const FastqRead& read;
    bool reverse;
    bool is_long;

    uint8_t base(size_t q, bool filter = true) const {
        const size_t i = reverse ? read.seq.size() - 1 - q : q;
        if (filter && !is_long && !read.qual.empty() && read.qual[i] < '5') return 4;
        const uint8_t b = base_to_2bit(read.seq[i]);
        return reverse && b < 4 ? 3 - b : b;
    }

    uint32_t insertion_hash(size_t q, uint32_t len) const {
        uint32_t h = 0;
        for (uint32_t i = 0; i < len; ++i) h = h * 5 + base(q + i, false) + 1;
        return h & 4095;
    }
};

constexpr uint64_t deletion = 1 << 19;
// Bit 18 is unused for indels of length 1..63. In profiles it marks a run
// with no observed nucleotide, such as a skip or a filtered query base.
constexpr uint64_t skipped = 1 << 18;
constexpr uint64_t payload_mask = (1 << 20) - 1;

bool located(const Reference& ref, const Alignment& a) {
    return a.is_mapped && a.contig_id >= 0 && size_t(a.contig_id) < ref.contigs.size() &&
           a.pos_0based >= 0 && a.ref_len > 0 && !a.cigar.empty() &&
           int64_t(a.pos_0based) + a.ref_len <= ref.contigs[a.contig_id].length;
}

// The aligners have already replayed the CIGAR against this read and contig.
void walk_cigar(const Query& query, uint64_t pos, const Alignment& a,
                auto aligned, auto indel, auto skip) {
    size_t q = 0;
    for (uint32_t op : a.cigar) {
        const uint32_t n = cigar_len(op);
        switch (cigar_op(op)) {
        case CIGAR_M:
        case CIGAR_EQ:
        case CIGAR_X:
            aligned(pos, q, n);
            q += n;
            pos += n;
            break;
        case CIGAR_I:
            if (n && n <= 63)
                indel((pos << 20) | (n << 12) | query.insertion_hash(q, n));
            q += n;
            break;
        case CIGAR_D:
            if (n && n <= 63) indel((pos << 20) | deletion | (n << 12));
            else skip(pos, n);
            pos += n;
            break;
        case CIGAR_N:
            skip(pos, n);
            pos += n;
            break;
        case CIGAR_S:
            q += n;
            break;
        }
    }
}

// All candidates of one record share an edit buffer. Each span ends at
// edits[end], exclusive. A zero length marks an unsuccessful alignment.
struct Profiles {
    struct Span {
        uint64_t start;
        uint32_t length;
        uint32_t end;
    };
    std::vector<Span> spans;
    std::vector<uint64_t> edits;

    void skip(uint64_t pos, uint32_t n) {
        while (n) {
            const uint32_t len = std::min(n, uint32_t(skipped - 1));
            edits.push_back((pos << 20) | skipped | len);
            pos += len;
            n -= len;
        }
    }

    void compare(const Query& query, size_t q, uint64_t start, std::string_view bases) {
        for (size_t i = 0; i < bases.size();) {
            const uint8_t b = query.base(q + i);
            if (b >= 4) {
                const size_t first = i++;
                while (i < bases.size() && query.base(q + i) >= 4) ++i;
                skip(start + first, uint32_t(i - first));
                continue;
            }
            if (b != base_to_2bit(bases[i])) edits.push_back(((start + i) << 20) | b);
            ++i;
        }
    }

    void append(const Reference& ref, const FastqRead& read, const Alignment& a, bool is_long) {
        if (!located(ref, a)) {
            spans.push_back({0, 0, uint32_t(edits.size())});
            return;
        }
        const uint64_t start = ref.contigs[a.contig_id].offset + a.pos_0based;
        const Query query{read, a.is_rev, is_long};
        walk_cigar(query, start, a,
            [&](uint64_t pos, size_t q, uint32_t n) {
                compare(query, q, pos, {ref.concat.data() + pos, n});
            },
            [&](uint64_t key) { edits.push_back(key); },
            [&](uint64_t pos, uint32_t n) { skip(pos, n); });
        spans.push_back({start, uint32_t(a.ref_len), uint32_t(edits.size())});
    }

    void append_short(const Reference& ref, const FastqRead& read, const CandidateHit& hit,
                      const MapConfig& cfg, Alignment& tmp, ThreadScratch& scratch) {
        if (hit.cid < 0 || size_t(hit.cid) >= ref.contigs.size()) {
            spans.push_back({0, 0, uint32_t(edits.size())});
            return;
        }
        const auto& c = ref.contigs[hit.cid];
        if (hit.ungapped && hit.pos_0based >= 0 && hit.pos_0based + read.seq.size() <= c.length) {
            const uint64_t start = c.offset + hit.pos_0based;
            compare({read, hit.is_rev, false}, 0, start,
                    ref.contig_view(hit.cid).substr(hit.pos_0based, read.seq.size()));
            spans.push_back({start, uint32_t(read.seq.size()), uint32_t(edits.size())});
        } else {
            tmp.reset();
            align_short_locus(ref, read, hit, cfg, tmp, scratch);
            append(ref, read, tmp, false);
        }
    }

    // Replay sparse edits and the intervening exact matches for both scoring
    // and feedback. Deletions never contribute reference-base observations.
    void visit(size_t j, auto matches, auto snp, auto indel) const {
        const auto& span = spans[j];
        uint64_t pos = span.start;
        for (uint32_t k = j ? spans[j - 1].end : 0; k < span.end; ++k) {
            const uint64_t key = edits[k];
            const uint64_t at = key >> 20;
            if (pos < at) matches(pos, at);
            pos = at;
            if (key & skipped) {
                pos += key & (skipped - 1);
            } else if ((key & payload_mask) < 4) {
                snp(pos, uint8_t(key & 3));
                ++pos;
            } else {
                indel(key);
                if (key & deletion) pos += (key >> 12) & 63;
            }
        }
        if (pos < span.start + span.length) matches(pos, span.start + span.length);
    }
};

bool distinct(const CandidateHit& a, const CandidateHit& b) {
    return a.cid != b.cid || a.is_rev != b.is_rev ||
           std::abs(int64_t(a.pos_0based) - b.pos_0based) > 30;
}

bool distinct(const TiedPair& a, const TiedPair& b) {
    return distinct(a.r1, b.r1) || distinct(a.r2, b.r2);
}

int raw_score(const CandidateHit& hit) { return hit.score; }
int raw_score(const TiedPair& pair) { return pair.pair_score; }

constexpr int singleton_snp = 12;

struct EvidenceScore {
    int32_t pos = 0;
    int32_t neg = 0;
    int32_t uncertain = 0;
    int32_t pos_hits = 0;
    int32_t strong_pos_hits = 0;
    int32_t cov_bases = 0;
    int32_t hom_neg = 0;  // Portion of neg due to a missing homozygous SNP.
    int32_t total() const noexcept { return pos + neg + uncertain; }

    // Sparse coverage can miss the second allele. Charge every miss to the
    // margin and MAPQ, but only count the excess over one SNP as a conflict.
    void sparse_miss(int penalty) {
        uncertain -= penalty;
        if (uncertain < -singleton_snp) {
            neg += uncertain + singleton_snp;
            uncertain = -singleton_snp;
        }
    }
};

constexpr int final_pass = 5;

int short_tier(const EvidenceScore& best, const EvidenceScore& second, const std::vector<TiedPair>& ties,
               int64_t margin, int64_t donor_diff) {
    const size_t count = ties.size();
    if (second.pos == 0) {
        if (best.pos_hits >= 2 && best.neg == 0 && best.pos >= 18 &&
            margin >= 16 && donor_diff >= 14) return 0;
        if (best.pos_hits >= 3 && best.neg >= -2 && best.pos >= 24 &&
            margin >= 18 && donor_diff >= 16) return 1;
        if (count <= 4 && best.pos_hits >= 1 && best.neg == 0 && best.pos >= 9 &&
            margin >= 9 && donor_diff >= 9) return 2;
        // A lone SNP cannot distinguish many equally scoring copies. Require
        // some alignment discrimination and repeated support in large families.
        if (count > 4 && best.pos_hits >= 1 && best.cov_bases >= 40 && best.neg == 0 &&
            margin >= 10 && donor_diff >= 10 && margin >= donor_diff &&
            (count <= 16 || best.strong_pos_hits >= 1) &&
            (best.pos_hits >= 2 || ties.front().pair_score > ties.back().pair_score)) return 3;
    }
    if (best.neg == 0 && best.cov_bases >= 50 && second.hom_neg <= -8 &&
        margin >= 8 && donor_diff >= 8) return 4;
    return final_pass;
}

uint8_t short_mapq(int margin, const EvidenceScore& best, const EvidenceScore& second, int count) {
    const bool clean = best.neg == 0 && best.uncertain == 0;
    // Single observations can be correlated through one earlier placement.
    if (count <= 4 && best.strong_pos_hits >= 2 && best.pos_hits >= 3 && clean &&
        margin >= 34 && second.pos == 0)
        return static_cast<uint8_t>(std::clamp(26 + margin / 3, 30, 50));
    if (best.pos_hits >= 2 && clean && margin >= 20 && second.total() <= 0)
        return static_cast<uint8_t>(std::clamp(18 + margin / 3, 20, 29));
    if (best.pos_hits >= 1 && margin >= 9)
        return static_cast<uint8_t>(std::clamp(10 + margin / 2, 12, 24));
    if (margin >= 4) return static_cast<uint8_t>(std::clamp(margin, 2, 10));
    return 0;
}

uint8_t long_mapq(int margin, int pos_hits, int best_neg, int second_donor) {
    if (pos_hits >= 4 && best_neg == 0 && margin >= 45 && second_donor <= 0)
        return static_cast<uint8_t>(std::clamp(26 + margin / 4, 30, 50));
    if (pos_hits >= 2 && margin >= 20)
        return static_cast<uint8_t>(std::clamp(15 + margin / 4, 15, 25));
    if (margin >= 8) return static_cast<uint8_t>(std::clamp(margin / 2, 3, 12));
    return 0;
}

}  // namespace

struct DonorEvidence::Impl {
    std::vector<uint32_t> base_counts;
    IndelTable indels;
    std::mutex writer;

    explicit Impl(uint64_t length) : base_counts(length) {}

    void increment(uint64_t pos, uint8_t b) {
        uint32_t& packed = base_counts[pos];
        if (lane(packed, b) != 255) packed += 1u << (8 * b);
    }

    void add_profile(const Reference& ref, const Profiles& profiles, size_t j,
                     uint64_t excl_lo = 0, uint64_t excl_hi = 0) {
        profiles.visit(j,
            [&](uint64_t pos, uint64_t end) {
                for (; pos < end; ++pos) {
                    if (pos < excl_lo || pos >= excl_hi) increment(pos, base_to_2bit(ref.concat[pos]));
                }
            },
            [&](uint64_t pos, uint8_t b) {
                if (pos < excl_lo || pos >= excl_hi) increment(pos, b);
            },
            [&](uint64_t key) {
                const uint64_t pos = key >> 20;
                if (pos < excl_lo || pos >= excl_hi) indels.increment(key);
            });
    }

    template<bool is_long>
    void score(const Reference& ref, const Profiles& profiles, size_t j, EvidenceScore& ev,
               uint64_t excl_lo = 0, uint64_t excl_hi = 0) const {
        profiles.visit(j,
            [&](uint64_t pos, uint64_t end) {
                // Reference coverage alone cannot distinguish copies.
                for (; pos < end; ++pos) {
                    if (pos >= excl_lo && pos < excl_hi) continue;
                    const uint32_t packed = base_counts[pos];
                    if (!packed) continue;
                    ++ev.cov_bases;
                    if (lane(packed, base_to_2bit(ref.concat[pos]))) continue;
                    const int d = depth(packed);
                    const int m = max_count(packed);
                    if constexpr (is_long) {
                        if (d >= 6 && m >= 5 && m * 4 >= d) ev.neg -= 6;
                    } else {
                        if (m >= 4 && m * 4 >= d) {
                            if (m >= 6) ev.hom_neg -= 8;
                            ev.neg -= 8;
                        } else if (m >= 2 && m * 4 >= d) ev.sparse_miss(6);
                    }
                }
            },
            [&](uint64_t pos, uint8_t b) {
                if (pos >= excl_lo && pos < excl_hi) return;
                const uint32_t packed = base_counts[pos];
                if (!packed) return;
                ++ev.cov_bases;
                const int d = depth(packed);
                const int alt = lane(packed, b);
                // At least 25% of the observations must support this allele.
                const bool valid_alt = is_long
                    ? (alt >= 2 && alt * 4 >= d)
                    : (alt >= 1 && alt * 4 >= d);
                if (valid_alt) {
                    // Several common alleles suggest collapsed copies at this site.
                    if (d >= 6) {
                        int common = 0;
                        for (uint8_t b2 = 0; b2 < 4; ++b2) {
                            const int n = lane(packed, b2);
                            common += n >= 2 && n * 4 >= d;
                        }
                        if (common >= 3) return;
                    }
                    if (alt >= 2) ev.pos += is_long ? 10 : 18;
                    else ev.pos += singleton_snp;
                    ++ev.pos_hits;
                    if (alt >= 2) ++ev.strong_pos_hits;
                } else if (!is_long) {
                    const uint8_t r = base_to_2bit(ref.concat[pos]);
                    const uint32_t others = r < 4 ? packed & ~(255u << (8 * r)) : packed;
                    const int omax = max_count(others);
                    if (omax >= 6 && omax * 4 >= d) ev.neg -= 10;
                    else if (alt == 0 && d >= 8) ev.neg -= 8;
                    else if (alt == 0 && omax > 0) ev.sparse_miss(3);
                    else if (alt == 0) ev.sparse_miss(d == 1 ? 1 : 4);
                } else if (alt == 0 && d >= 6) {
                    const uint8_t r = base_to_2bit(ref.concat[pos]);
                    const uint32_t others = r < 4 ? packed & ~(255u << (8 * r)) : packed;
                    if (max_count(others) >= 2 && max_count(others) * 4 >= d) ev.neg -= 6;
                }
            },
            [&](uint64_t key) {
                const uint64_t pos = key >> 20;
                if (pos >= excl_lo && pos < excl_hi) return;
                const int count = indels.lookup(key);
                const int d = pos < base_counts.size() ? depth(base_counts[pos]) : 0;
                const bool valid_indel = is_long
                    ? (count >= 2 && count * 5 >= d)
                    : (count >= 1 && count * 5 >= d);
                if (valid_indel) {
                    ev.pos += count >= 2 ? (is_long ? 12 : 24) : 18;
                    ev.pos_hits += 2;
                    if (count >= 2) ev.strong_pos_hits += 2;
                } else if (!is_long && count == 0 && d >= 6) {
                    ev.neg -= 6;
                }
            });
    }

    template<class Record>
    void wavefront(const Reference& ref, const std::vector<Record>& records,
                   const std::vector<Profiles>& profiles, int threads, auto emit) {
        constexpr bool is_long = std::is_same_v<Record, AmbigLongRecord>;
        constexpr int mates = is_long ? 1 : 2;
        constexpr int max_rounds = 400;
        const size_t n = records.size();
        struct Choice {
            int idx = -1;
            int tier = final_pass;
            uint8_t mapq = 0;
        };
        std::vector<Choice> choices(n);
        std::vector<size_t> active(n);
        std::iota(active.begin(), active.end(), 0);
        // Reuse a decision until feedback touches one of its candidate spans.
        // Include the right endpoint for insertions after the last base.
        constexpr size_t block = 256;
        std::vector<uint16_t> changed(base_counts.size() / block + 1);

        // Score each snapshot once. The minimum tier skips empty rounds and
        // gives the strictest available evidence priority after every write.
        for (int round = 0; !active.empty(); ++round) {
            int tier = final_pass;
            std::vector<EvidenceScore> evs;
            #pragma omp parallel for schedule(dynamic, 64) num_threads(threads) firstprivate(evs) reduction(min:tier)
            for (size_t a = 0; a < active.size(); ++a) {
                const size_t i = active[a];
                auto& choice = choices[i];
                const auto& p = profiles[i];
                if (round && std::none_of(p.spans.begin(), p.spans.end(), [&](const auto& s) {
                        for (auto k = s.start / block; k <= (s.start + s.length) / block; ++k)
                            if (changed[k] == round) return true;
                        return false;
                    })) {
                    tier = std::min(tier, choice.tier);
                    continue;
                }
                choice = {};
                const int count = int(p.spans.size() / mates);
                if (count < 2) continue;
                const auto& ties = records[i].ties;
                evs.resize(count);
                auto total = [&](int j) { return int64_t(raw_score(ties[j])) + evs[j].total(); };
                int best = -1, second = -1;
                for (int j = 0; j < count; ++j) {
                    const int k = j * mates;
                    if (!p.spans[k].length || (!is_long && !p.spans[k + 1].length)) {
                        evs[j].neg = INT32_MIN;
                        continue;
                    }
                    evs[j] = {};
                    score<is_long>(ref, p, k, evs[j]);
                    if constexpr (!is_long) {
                        const auto& s1 = p.spans[k];
                        score<false>(ref, p, k + 1, evs[j], s1.start, s1.start + s1.length);
                    }
                    if (best < 0 || total(j) > total(best)) best = j;
                }
                if (best < 0) continue;
                // Compare to the final winner. Nearness within 30 bp is not transitive.
                for (int j = 0; j < count; ++j) {
                    if (evs[j].neg == INT32_MIN || !distinct(ties[j], ties[best])) continue;
                    if (second < 0 || total(j) > total(second)) second = j;
                }
                if (second < 0) continue;
                const auto& win = evs[best];
                const auto& rival = evs[second];
                const int margin = int(std::min<int64_t>(total(best) - total(second), INT32_MAX));
                const int64_t donor_diff = int64_t(win.total()) - rival.total();
                if constexpr (is_long) {
                    if (margin < 8 || donor_diff < 6 || (!win.pos_hits && rival.neg > -12)) continue;
                    if (win.pos_hits >= 2 && win.neg == 0 && margin >= 24 && donor_diff >= 16)
                        choice.tier = 0;
                    else if (win.pos_hits >= 2 && win.total() > 0 && margin >= 14 && donor_diff >= 10)
                        choice.tier = 1;
                    choice.mapq = long_mapq(margin, win.pos_hits, win.neg, rival.total());
                } else {
                    // In repeats a coincident allele must not erase a clear
                    // alignment lead. Even a small deficit needs several hits.
                    const int64_t deficit = int64_t(ties.front().pair_score) - ties[best].pair_score;
                    if (count > 4 && deficit > 0 && (win.pos_hits < 3 || deficit >= 8)) continue;
                    if (margin < 4 || donor_diff < 4 || (!win.pos_hits && rival.neg > -5)) continue;
                    choice.tier = short_tier(win, rival, ties, margin, donor_diff);
                    choice.mapq = short_mapq(margin, win, rival, count);
                }
                choice.idx = best;
                tier = std::min(tier, choice.tier);
            }
            // At convergence or the safety cap, emit remaining choices read-only.
            if (tier == final_pass || round == max_rounds) break;

            // The parallel barrier precedes this single writer. Compact in
            // input order so the next round sees exactly one new snapshot.
            size_t remaining = 0;
            for (size_t i : active) {
                const auto& choice = choices[i];
                if (choice.tier != tier) {
                    active[remaining++] = i;
                    continue;
                }
                const size_t base_j = choice.idx * mates;
                for (int m = 0; m < mates; ++m) {
                    const size_t j = base_j + m;
                    const uint64_t elo = m ? profiles[i].spans[base_j].start : 0;
                    const uint64_t ehi = m ? elo + profiles[i].spans[base_j].length : 0;
                    add_profile(ref, profiles[i], j, elo, ehi);
                    const auto& s = profiles[i].spans[j];
                    for (auto k = s.start / block; k <= (s.start + s.length) / block; ++k)
                        changed[k] = round + 1;
                }
            }
            active.resize(remaining);
        }

        ThreadScratch scratch;
        #pragma omp parallel for schedule(dynamic, 64) num_threads(threads) firstprivate(scratch)
        for (size_t i = 0; i < n; ++i) {
            const auto& choice = choices[i];
            if (choice.idx >= 0) emit(i, choice.idx, choice.mapq, scratch);
        }
    }
};

DonorEvidence::DonorEvidence(uint64_t ref_len) : impl_(new Impl(ref_len)) {}
DonorEvidence::~DonorEvidence() { delete impl_; }

void DonorEvidence::add_alignment(const Reference& ref, const FastqRead& read,
                                  const Alignment& aln, bool is_long,
                                  uint64_t excl_lo, uint64_t excl_hi) {
    if (!located(ref, aln)) return;
    const std::lock_guard lock(impl_->writer);
    const Query query{read, aln.is_rev, is_long};
    walk_cigar(query, ref.contigs[aln.contig_id].offset + aln.pos_0based, aln,
        [&](uint64_t pos, size_t q, uint32_t n) {
            for (uint32_t i = 0; i < n; ++i) {
                if (pos + i >= excl_lo && pos + i < excl_hi) continue;
                const uint8_t b = query.base(q + i);
                if (b < 4) impl_->increment(pos + i, b);
            }
        },
        [&](uint64_t key) {
            const uint64_t pos = key >> 20;
            if (pos < excl_lo || pos >= excl_hi) impl_->indels.increment(key);
        },
        [](uint64_t, uint32_t) {});
}

void DonorEvidence::resolve_short_pairs(const Reference& ref, const InsertStats& isize,
                                       const MapConfig& cfg, std::vector<AmbigPairRecord>& ambig,
                                       int threads) {
    if (ambig.empty()) return;
    const std::lock_guard lock(impl_->writer);
    std::vector<Profiles> profiles(ambig.size());
    ThreadScratch scratch;
    Alignment tmp;
    #pragma omp parallel for schedule(dynamic, 64) num_threads(threads) firstprivate(scratch, tmp)
    for (size_t i = 0; i < ambig.size(); ++i) {
        const auto& rec = ambig[i];
        if (rec.ties.size() < 2) continue;
        auto& p = profiles[i];
        p.spans.reserve(2 * rec.ties.size());
        for (const auto& tie : rec.ties) {
            p.append_short(ref, rec.r1, tie.r1, cfg, tmp, scratch);
            p.append_short(ref, rec.r2, tie.r2, cfg, tmp, scratch);
        }
    }
    impl_->wavefront(ref, ambig, profiles, threads,
        [&](size_t i, int j, uint8_t mq, ThreadScratch& work) {
            auto& rec = ambig[i];
            Alignment a, b;
            emit_short_pair_at(ref, rec.r1, rec.r2, rec.ties[j], isize, cfg, mq, mq, a, b, work);
            if (located(ref, a) && located(ref, b)) {
                if (rec.init1.is_mapped && a.contig_id == rec.init1.contig_id &&
                    a.is_rev == rec.init1.is_rev &&
                    std::abs(int64_t(a.pos_0based) - rec.init1.pos_0based) <= 30)
                    a.mapq = std::max(a.mapq, rec.init1.mapq);
                if (rec.init2.is_mapped && b.contig_id == rec.init2.contig_id &&
                    b.is_rev == rec.init2.is_rev &&
                    std::abs(int64_t(b.pos_0based) - rec.init2.pos_0based) <= 30)
                    b.mapq = std::max(b.mapq, rec.init2.mapq);
                rec.init1 = std::move(a);
                rec.init2 = std::move(b);
            }
        });
}

void DonorEvidence::resolve_long_reads(const Reference& ref, const MinimizerIndex& idx,
                                      const MapConfig& cfg, std::vector<AmbigLongRecord>& ambig,
                                      int threads) {
    if (ambig.empty()) return;
    const std::lock_guard lock(impl_->writer);
    std::vector<Profiles> profiles(ambig.size());
    ThreadScratch scratch;
    Alignment tmp;
    #pragma omp parallel for schedule(dynamic, 64) num_threads(threads) firstprivate(scratch, tmp)
    for (size_t i = 0; i < ambig.size(); ++i) {
        const auto& rec = ambig[i];
        if (rec.ties.size() < 2) continue;
        auto& p = profiles[i];
        const size_t count = rec.ties.size();
        p.spans.reserve(count);
        for (size_t j = 0; j < count; ++j) {
            tmp.reset();
            emit_long_read_at(ref, idx, rec.read, rec.ties[j], cfg, 0, tmp, scratch);
            p.append(ref, rec.read, tmp, true);
        }
    }
    impl_->wavefront(ref, ambig, profiles, threads,
        [&](size_t i, int j, uint8_t mq, ThreadScratch& work) {
            auto& rec = ambig[i];
            Alignment out;
            emit_long_read_at(ref, idx, rec.read, rec.ties[j], cfg, mq, out, work);
            if (located(ref, out)) rec.init = std::move(out);
        });
}

}  // namespace crestmap
