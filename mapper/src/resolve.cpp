#include "common.hpp"

#include <cstdlib>
#include <mutex>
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
        if (filter && !is_long && !read.qual.empty() && read.qual[i] < '0') return 4;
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

uint8_t short_mapq(int margin, int second_donor) {
    if (margin >= 28 && second_donor <= 0) return std::clamp(25 + margin / 2, 30, 48);
    if (margin >= 14) return std::clamp(12 + margin / 2, 15, 25);
    if (margin >= 9) return 15;
    if (margin >= 2) return std::clamp(margin, 1, 10);
    return 0;
}

uint8_t long_mapq(int margin, int second_donor) {
    if (margin >= 40 && second_donor <= 0) return std::clamp(25 + margin / 4, 30, 50);
    if (margin >= 20) return std::clamp(15 + margin / 4, 15, 25);
    if (margin >= 8) return std::clamp(margin / 2, 3, 12);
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

    void add_profile(const Reference& ref, const Profiles& profiles, size_t j) {
        profiles.visit(j,
            [&](uint64_t pos, uint64_t end) {
                for (; pos < end; ++pos) increment(pos, base_to_2bit(ref.concat[pos]));
            },
            [&](uint64_t pos, uint8_t b) { increment(pos, b); },
            [&](uint64_t key) { indels.increment(key); });
    }

    template<bool is_long>
    int score(const Reference& ref, const Profiles& profiles, size_t j) const {
        int total = 0;
        profiles.visit(j,
            [&](uint64_t pos, uint64_t end) {
                // Only contradictions matter. Coverage alone must never win a tie.
                for (; pos < end; ++pos) {
                    const uint32_t packed = base_counts[pos];
                    if (!packed || lane(packed, base_to_2bit(ref.concat[pos]))) continue;
                    if (depth(packed) >= (is_long ? 6 : 4) && max_count(packed) >= (is_long ? 5 : 4))
                        total -= is_long ? 6 : 8;
                }
            },
            [&](uint64_t pos, uint8_t b) {
                const uint32_t packed = base_counts[pos];
                const int alt = lane(packed, b);
                if (alt >= 2) total += is_long ? 10 : 14;
                else if (alt == 1) total += is_long ? 3 : 9;
                else if (!is_long && packed) {
                    const uint8_t r = base_to_2bit(ref.concat[pos]);
                    const uint32_t others = r < 4 ? packed & ~(255u << (8 * r)) : packed;
                    if (max_count(others) >= 2) total -= 8;
                    else if (depth(packed) >= 8) total -= 6;
                    else if (depth(packed) >= 5) total -= 3;
                }
            },
            [&](uint64_t key) {
                const int count = indels.lookup(key);
                const uint64_t pos = key >> 20;
                if (count >= 2) total += is_long ? 12 : 24;
                else if (!is_long && count == 1) total += 18;
                else if (!is_long && pos < base_counts.size() && depth(base_counts[pos]) >= 6)
                    total -= 5;
            });
        return total;
    }

    template<class Record>
    void wavefront(const Reference& ref, const std::vector<Record>& records,
                   const std::vector<Profiles>& profiles, int threads, auto emit) {
        constexpr bool is_long = std::is_same_v<Record, AmbigLongRecord>;
        constexpr int mates = is_long ? 1 : 2;
        constexpr int relaxed = is_long ? 4 : 16;
        constexpr int rounds = is_long ? 6 : 24;
        const size_t n = records.size();
        std::vector<uint8_t> locked(n, 0);
        std::vector<int32_t> chosen_idx(n, -1), chosen_margin(n), chosen_second_donor(n);

        // The last pass decides remaining ties without feeding them back.
        for (int round = 0; round <= rounds; ++round) {
            const bool final = round == rounds;
            const bool strict = round < relaxed;
            const int min_margin = is_long ? (strict ? 24 : final ? 8 : 14)
                                           : (strict ? 9 : final ? 2 : 5);
            const int min_donor = is_long ? (strict ? 16 : final ? 6 : 10)
                                          : (strict ? 5 : final ? 2 : 3);
            std::vector<int32_t> donor;
            #pragma omp parallel for schedule(dynamic, 64) num_threads(threads) firstprivate(donor)
            for (size_t i = 0; i < n; ++i) {
                if (locked[i]) continue;
                const auto& p = profiles[i];
                const int count = int(p.spans.size() / mates);
                if (count < 2) continue;
                const auto& ties = records[i].ties;
                donor.resize(count);
                auto total = [&](int j) { return int64_t(raw_score(ties[j])) + donor[j]; };
                int best = -1, second = -1;
                for (int j = 0; j < count; ++j) {
                    const int k = j * mates;
                    if (!p.spans[k].length || (!is_long && !p.spans[k + 1].length)) {
                        donor[j] = INT32_MIN;
                        continue;
                    }
                    donor[j] = score<is_long>(ref, p, k);
                    if constexpr (!is_long) donor[j] += score<false>(ref, p, k + 1);
                    if (best < 0 || total(j) > total(best)) best = j;
                }
                if (best < 0) continue;
                // Compare to the final winner. Nearness within 30 bp is not transitive.
                for (int j = 0; j < count; ++j) {
                    if (donor[j] == INT32_MIN || !distinct(ties[j], ties[best])) continue;
                    if (second < 0 || total(j) > total(second)) second = j;
                }
                if (second < 0) continue;
                const int64_t margin = total(best) - total(second);
                if (margin >= min_margin && int64_t(donor[best]) - donor[second] >= min_donor) {
                    chosen_idx[i] = best;
                    chosen_margin[i] = int32_t(std::min<int64_t>(margin, INT32_MAX));
                    chosen_second_donor[i] = donor[second];
                }
            }
            if (final) break;

            // The parallel loop's barrier precedes this single writer. No read
            // can influence another decision until the next round starts.
            size_t newly_locked = 0;
            for (size_t i = 0; i < n; ++i) {
                if (locked[i] || chosen_idx[i] < 0) continue;
                locked[i] = 1;
                ++newly_locked;
                for (int m = 0; m < mates; ++m)
                    add_profile(ref, profiles[i], chosen_idx[i] * mates + m);
            }
            if (!newly_locked) round = (strict ? relaxed : rounds) - 1;
        }

        ThreadScratch scratch;
        #pragma omp parallel for schedule(dynamic, 64) num_threads(threads) firstprivate(scratch)
        for (size_t i = 0; i < n; ++i) {
            if (chosen_idx[i] < 0) continue;
            const uint8_t mq = is_long ? long_mapq(chosen_margin[i], chosen_second_donor[i])
                                       : short_mapq(chosen_margin[i], chosen_second_donor[i]);
            emit(i, chosen_idx[i], mq, scratch);
        }
    }
};

DonorEvidence::DonorEvidence(uint64_t ref_len) : impl_(new Impl(ref_len)) {}
DonorEvidence::~DonorEvidence() { delete impl_; }

void DonorEvidence::add_alignment(const Reference& ref, const FastqRead& read,
                                  const Alignment& aln, bool is_long) {
    if (!located(ref, aln)) return;
    const std::lock_guard lock(impl_->writer);
    const Query query{read, aln.is_rev, is_long};
    walk_cigar(query, ref.contigs[aln.contig_id].offset + aln.pos_0based, aln,
        [&](uint64_t pos, size_t q, uint32_t n) {
            for (uint32_t i = 0; i < n; ++i) {
                const uint8_t b = query.base(q + i);
                if (b < 4) impl_->increment(pos + i, b);
            }
        },
        [&](uint64_t key) { impl_->indels.increment(key); },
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
        const size_t count = std::min<size_t>(16, rec.ties.size());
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
