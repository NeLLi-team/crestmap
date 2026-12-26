// Part 2 tests: short-read pairs and long reads simulated with known origin and edit count.
#include "common.hpp"

#include <bit>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>

namespace {
using namespace crestmap;

int g_checks = 0;
int g_failures = 0;

void check(bool ok, const std::string& what) {
    ++g_checks;
    if (ok) return;
    if (++g_failures <= 4000) std::fprintf(stderr, "FAIL %s\n", what.c_str());
}

using Rng = std::mt19937_64;

int uniform(Rng& rng, int lo, int hi) { // inclusive
    return lo + static_cast<int>(rng() % static_cast<uint64_t>(hi - lo + 1));
}
bool chance(Rng& rng, double p) { return std::uniform_real_distribution<double>(0, 1)(rng) < p; }

std::string random_dna(Rng& rng, int n) {
    std::string s(static_cast<size_t>(n), 'A');
    for (char& c : s) c = "ACGT"[rng() & 3];
    return s;
}
char other_base(Rng& rng, char c) {
    char b = c;
    while (b == c) b = "ACGT"[rng() & 3];
    return b;
}
std::string revcomp(std::string_view s) {
    std::string out;
    revcomp_into(s, out);
    return out;
}

// ---------------------------------------------------------------- reference and index

Reference make_reference(const std::vector<std::string>& contigs) {
    Reference ref;
    for (const std::string& s : contigs) {
        if (!ref.concat.empty()) ref.concat += 'N';
        ref.contigs.push_back({"chr" + std::to_string(ref.contigs.size() + 1), ref.concat.size(),
                               static_cast<uint32_t>(s.size())});
        ref.concat += s;
    }
    return ref;
}

// Like the production index, keeps at most rescue_occ + 1 positions per key.
MinimizerIndex make_index(const Reference& ref, const MapConfig& cfg) {
    MinimizerIndex idx;
    idx.k = cfg.k;
    idx.w = cfg.w;
    idx.mask = (uint64_t{1} << (2 * cfg.k)) - 1;
    std::vector<Minimizer> mins;
    extract_minimizers(ref.concat, cfg.k, cfg.w, mins);
    std::vector<std::pair<uint64_t, uint64_t>> entries;
    for (const Minimizer& m : mins) entries.push_back({m.hash, pack_ref_occ(m.pos, m.is_rev != 0)});
    std::sort(entries.begin(), entries.end());
    idx.table.resize(std::bit_ceil(entries.size() * 2 + 2));
    idx.table_mask = idx.table.size() - 1;
    for (size_t i = 0; i < entries.size();) {
        const uint64_t key = entries[i].first;
        const uint32_t beg = static_cast<uint32_t>(idx.positions.size());
        for (uint32_t n = 0; i < entries.size() && entries[i].first == key; ++i, ++n) {
            if (n <= cfg.rescue_occ) idx.positions.push_back(entries[i].second);
        }
        uint64_t slot = (key ^ (key >> 32)) & idx.table_mask;
        while (idx.table[slot].count != 0) slot = (slot + 1) & idx.table_mask;
        idx.table[slot] = {key, beg, static_cast<uint32_t>(idx.positions.size()) - beg};
    }
    return idx;
}

constexpr int kShortRepeat = 600;   // one copy on chr1, one on chr2
constexpr int kShortA = 50000, kShortB = 20000;
constexpr int kPairRepeat = 3000;
constexpr int kPairA = 80000, kPairB = 40000;
constexpr int kLongRepeat = 40000;  // the chr2 copy is reverse-complemented
constexpr int kLongA = 120000, kLongB = 70000;
constexpr int kUniqueContig = 2;    // chr3 has no planted repeats

Reference repeat_reference() {
    Rng rng(20251);
    std::string a = random_dna(rng, 250000), b = random_dna(rng, 180000);
    const std::string c = random_dna(rng, 600000);
    b.replace(kShortB, kShortRepeat, a, kShortA, kShortRepeat);
    b.replace(kPairB, kPairRepeat, a, kPairA, kPairRepeat);
    b.replace(kLongB, kLongRepeat, revcomp(std::string_view(a).substr(kLongA, kLongRepeat)));
    return make_reference({a, b, c});
}

// One contig with a 60-250 bp tandem repeat of a 1-40 bp unit about every kilobase.
Reference tandem_reference() {
    Rng rng(20252);
    std::string s = random_dna(rng, 300000);
    for (size_t p = 300; p + 400 < s.size(); p += static_cast<size_t>(uniform(rng, 500, 1500))) {
        const std::string unit = random_dna(rng, uniform(rng, 1, 40));
        const size_t n = static_cast<size_t>(uniform(rng, 60, 250));
        for (size_t i = 0; i < n; ++i) s[p + i] = unit[i % unit.size()];
    }
    return make_reference({s});
}

// ---------------------------------------------------------------- simulated reads

struct Locus {
    int cid;
    int beg;
    int end;
    bool is_rev;
};

struct Sim {
    FastqRead read;
    Locus truth;
    int edits = 0; // simulated edits against the reference
    int score = 0; // score of the simulated alignment, which the aligner must reach
};

FastqRead make_read(std::string seq) {
    FastqRead r;
    r.name = "r";
    r.qual.assign(seq.size(), 'I');
    r.seq = std::move(seq);
    return r;
}

Sim make_sim(std::string fwd, const Locus& truth, int edits) {
    return {make_read(truth.is_rev ? revcomp(fwd) : std::move(fwd)), truth, edits};
}

std::string slice(const Reference& ref, const Locus& l) {
    return std::string(ref.contig_view(l.cid).substr(static_cast<size_t>(l.beg), static_cast<size_t>(l.end - l.beg)));
}

// Adds SNPs and 1-3 bp indels at the given rates, keeping both ends intact.
Sim mutate(const Reference& ref, const MapConfig& cfg, const Locus& l, double snp, double indel, Rng& rng) {
    const std::string s = slice(ref, l);
    std::string out;
    int edits = 0;
    int score = cfg.match * static_cast<int>(s.size());
    const size_t margin = 12;
    for (size_t i = 0; i < s.size(); ++i) {
        const bool inner = i >= margin && i + margin < s.size();
        if (inner && chance(rng, indel)) {
            const int n = uniform(rng, 1, 3);
            edits += n;
            score -= cfg.gap_open + cfg.gap_ext * n;
            if (rng() & 1) {
                out += random_dna(rng, n);
            } else {
                i += static_cast<size_t>(n - 1);
                score -= cfg.match * n;
                continue;
            }
        }
        const bool snp_here = inner && chance(rng, snp);
        edits += snp_here;
        if (snp_here) score -= cfg.match + cfg.mismatch;
        out += snp_here ? other_base(rng, s[i]) : s[i];
    }
    Sim sim = make_sim(out, l, edits);
    sim.score = score;
    return sim;
}

struct PairSim {
    Sim r1, r2;
};

// Fragment [beg, beg + isize) with a forward left read and a reverse right read; `edit`
// builds each read from its locus. `swap` makes read 1 the reverse one.
template <class Edit>
PairSim make_pair(int cid, int beg, int isize, int left_len, int right_len, bool swap, const Edit& edit) {
    Sim left = edit(Locus{cid, beg, beg + left_len, false});
    Sim right = edit(Locus{cid, beg + isize - right_len, beg + isize, true});
    return swap ? PairSim{std::move(right), std::move(left)} : PairSim{std::move(left), std::move(right)};
}

// ---------------------------------------------------------------- checks

double iou(const Alignment& a, const Locus& l) {
    if (a.contig_id != l.cid || a.is_rev != l.is_rev) return 0;
    const int a_end = a.pos_0based + a.ref_len;
    const int inter = std::min(a_end, l.end) - std::max(a.pos_0based, l.beg);
    return inter <= 0 ? 0 : double(inter) / (std::max(a_end, l.end) - std::min(a.pos_0based, l.beg));
}

// Checks required of every mapped record: replayable CIGAR, exact NM, merged operations,
// half of the read aligned, and IoU >= 0.90 with one of the `loci`.
void check_record(const Reference& ref, const FastqRead& read, const Alignment& a,
                  const std::vector<Locus>& loci, const std::string& label) {
    const std::string seq = a.is_rev ? revcomp(read.seq) : read.seq;
    int32_t ref_len = -1, nm = -1;
    check(a.contig_id >= 0 && replay_cigar_nm(ref.contig_view(a.contig_id), a.pos_0based, seq, a.cigar, ref_len, nm),
          label + ": CIGAR replays");
    check(nm == a.nm && ref_len == a.ref_len, label + ": NM and reference length match the replay");
    bool merged = true;
    size_t aligned = 0;
    for (size_t i = 0; i < a.cigar.size(); ++i) {
        if (i > 0 && cigar_op(a.cigar[i]) == cigar_op(a.cigar[i - 1])) merged = false;
        if (cigar_op(a.cigar[i]) == CIGAR_M) aligned += cigar_len(a.cigar[i]);
    }
    check(merged, label + ": no adjacent equal CIGAR operations");
    check(aligned * 2 >= read.seq.size(), label + ": half of the read aligned");
    check(a.mapq <= 60, label + ": MAPQ range");
    double best = 0;
    for (const Locus& l : loci) best = std::max(best, iou(a, l));
    check(best >= 0.90, label + ": IoU " + std::to_string(best));
}

bool has_op(const Alignment& a, CigarOp op, uint32_t len) {
    return std::find(a.cigar.begin(), a.cigar.end(), make_cigar(len, op)) != a.cigar.end();
}
int clip_at(const Alignment& a, bool left) {
    const uint32_t c = left ? a.cigar.front() : a.cigar.back();
    return cigar_op(c) == CIGAR_S ? static_cast<int>(cigar_len(c)) : 0;
}

struct Env {
    Reference ref;
    MapConfig cfg;
    MinimizerIndex idx;
    ThreadScratch scratch;

    Env(Reference r, Tech tech) : ref(std::move(r)), cfg(default_config(tech)), idx(make_index(ref, cfg)) {}
};

void align(Env& e, const PairSim& p, Alignment& a, Alignment& b) {
    align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, InsertStats{}, e.cfg, a, b, e.scratch);
}
Alignment align_long(Env& e, const FastqRead& r) {
    Alignment a;
    align_long_read(e.ref, e.idx, r, e.cfg, a, e.scratch);
    return a;
}

// Both mates mapped to the truth as a confident proper pair.
void check_unique_pair(Env& e, const PairSim& p, const Alignment& a, const Alignment& b, const std::string& label) {
    check(a.is_mapped && b.is_mapped, label + ": both mapped");
    if (!a.is_mapped || !b.is_mapped) return;
    check_record(e.ref, p.r1.read, a, {p.r1.truth}, label);
    check_record(e.ref, p.r2.read, b, {p.r2.truth}, label);
    check(a.proper_pair && b.proper_pair, label + ": proper pair");
    check(a.mapq >= 30 && b.mapq >= 30, label + ": MAPQ " + std::to_string(a.mapq) + "/" + std::to_string(b.mapq));
    check(a.score >= p.r1.score && b.score >= p.r2.score, label + ": score reaches the simulated alignment");
}

// ---------------------------------------------------------------- short reads

constexpr int kReadLen = 150;
constexpr int kReps = 100;

template <class Edit, class Extra>
void short_unique_case(Env& e, Rng& rng, const std::string& label, int extra_ref, const Edit& edit,
                       const Extra& extra) {
    for (int i = 0; i < kReps; ++i) {
        const int isize = uniform(rng, 320, 480);
        const int beg = uniform(rng, 0, 600000 - isize);
        const PairSim p = make_pair(kUniqueContig, beg, isize, kReadLen + extra_ref, kReadLen + extra_ref, i & 1, edit);
        Alignment a, b;
        align(e, p, a, b);
        check_unique_pair(e, p, a, b, label);
        if (!a.is_mapped || !b.is_mapped) continue;
        extra(p.r1, a);
        extra(p.r2, b);
    }
}

void test_short_unique(Env& e) {
    Rng rng(1);
    short_unique_case(e, rng, "PE exact", 0,
        [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); },
        [](const Sim&, const Alignment& a) {
            check(a.nm == 0 && a.cigar == std::vector{make_cigar(kReadLen, CIGAR_M)}, "PE exact: 150M, NM 0");
        });
    short_unique_case(e, rng, "PE 3 SNPs", 0,
        [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            for (const int p : {uniform(rng, 15, 45), uniform(rng, 60, 90), uniform(rng, 105, 134)}) {
                s[static_cast<size_t>(p)] = other_base(rng, s[static_cast<size_t>(p)]);
            }
            return make_sim(s, l, 3);
        },
        [](const Sim&, const Alignment& a) {
            check(a.nm == 3 && a.cigar == std::vector{make_cigar(kReadLen, CIGAR_M)}, "PE 3 SNPs: 150M, NM 3");
        });
    short_unique_case(e, rng, "PE 5 bp insertion", -5,
        [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            const size_t p = static_cast<size_t>(uniform(rng, 40, 100));
            // Differing end bases stop the insertion from sliding into a cheaper alignment.
            std::string ins = random_dna(rng, 5);
            ins.front() = other_base(rng, s[p]);
            ins.back() = other_base(rng, s[p - 1]);
            return make_sim(s.insert(p, ins), l, 5);
        },
        [](const Sim&, const Alignment& a) { check(a.nm == 5 && has_op(a, CIGAR_I, 5), "PE insertion: 5I, NM 5"); });
    short_unique_case(e, rng, "PE 5 bp deletion", 5,
        [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            return make_sim(s.erase(static_cast<size_t>(uniform(rng, 40, 105)), 5), l, 5);
        },
        [](const Sim&, const Alignment& a) { check(a.nm == 5 && has_op(a, CIGAR_D, 5), "PE deletion: 5D, NM 5"); });
}

// An insertion and a deletion close together restore the diagonal, so only a dense run of
// mismatches inside the read tells the ungapped alignment from the gapped one.
void test_short_offset_indels(Env& e) {
    Rng rng(10);
    short_unique_case(e, rng, "PE offsetting indels", 0,
        [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            const int p = uniform(rng, 30, 90), gap = uniform(rng, 8, 30);
            s.insert(static_cast<size_t>(p), 1, other_base(rng, s[static_cast<size_t>(p)]));
            s.erase(static_cast<size_t>(p + gap), 1);
            Sim sim = make_sim(s, l, 2);
            sim.score = e.cfg.match * (kReadLen - 1) - 2 * (e.cfg.gap_open + e.cfg.gap_ext);
            return sim;
        },
        [](const Sim&, const Alignment&) {});
}

void test_short_divergent(Env& e) {
    Rng rng(2);
    for (int i = 0; i < 300; ++i) {
        const int isize = uniform(rng, 320, 480);
        // 4.5% substitutions, one 2 bp deletion and one 1 bp insertion per read.
        const PairSim p = make_pair(kUniqueContig, uniform(rng, 0, 600000 - isize), isize, kReadLen + 1, kReadLen + 1,
                                    i & 1, [&](const Locus& l) {
            Sim s = mutate(e.ref, e.cfg, l, 0.045, 0, rng);
            std::string fwd = l.is_rev ? revcomp(s.read.seq) : s.read.seq;
            fwd.erase(static_cast<size_t>(uniform(rng, 35, 60)), 2);
            fwd.insert(static_cast<size_t>(uniform(rng, 90, 115)), 1, "ACGT"[rng() & 3]);
            return make_sim(fwd, l, s.edits + 3);
        });
        Alignment a, b;
        align(e, p, a, b);
        const std::string label = "PE 4.5% divergent + indels";
        check(a.is_mapped && b.is_mapped, label + ": both mapped");
        if (!a.is_mapped || !b.is_mapped) continue;
        check_record(e.ref, p.r1.read, a, {p.r1.truth}, label);
        check_record(e.ref, p.r2.read, b, {p.r2.truth}, label);
        check(a.proper_pair && b.proper_pair, label + ": proper pair");
        check(a.mapq >= 30 && b.mapq >= 30, label + ": MAPQ");
    }
}

void test_short_repeats(Env& e) {
    Rng rng(3);
    const auto exact = [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); };
    struct Copy { int cid, beg; };
    // Read inside a two-copy repeat, mate in the unique flank of either copy.
    for (int i = 0; i < kReps; ++i) {
        const Copy c = i & 1 ? Copy{0, kShortA} : Copy{1, kShortB};
        const int beg = c.beg + uniform(rng, 300, 450);
        const PairSim p = make_pair(c.cid, beg, uniform(rng, c.beg + kShortRepeat + kReadLen - beg, 480), kReadLen,
                                    kReadLen, i & 2, exact);
        Alignment a, b;
        align(e, p, a, b);
        check_unique_pair(e, p, a, b, "PE repeat with unique mate");
        const Sim& repeat_read = i & 2 ? p.r2 : p.r1;
        Alignment alone;
        align_short_single(e.ref, e.idx, repeat_read.read, e.cfg, alone, e.scratch);
        check(alone.is_mapped && alone.mapq == 0, "PE repeat with unique mate: ambiguous without its mate");
    }
    // Mate without a usable seed (a mismatch every 14 bp): only rescue can place it.
    for (int i = 0; i < kReps; ++i) {
        const int isize = uniform(rng, 320, 480);
        const bool swap = i & 1;
        const PairSim p = make_pair(kUniqueContig, uniform(rng, 0, 600000 - isize), isize, kReadLen, kReadLen, swap,
                                    [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            int edits = 0;
            for (size_t at = 13; l.is_rev && at < s.size() - 5; at += 14, ++edits) s[at] = other_base(rng, s[at]);
            return make_sim(s, l, edits);
        });
        const Sim& seedless = swap ? p.r1 : p.r2;
        Alignment alone, a, b;
        align_short_single(e.ref, e.idx, seedless.read, e.cfg, alone, e.scratch);
        check(!alone.is_mapped, "PE mate rescue: mate has no seed of its own");
        align(e, p, a, b);
        check_unique_pair(e, p, a, b, "PE mate rescue");
    }
    // Both mates inside an identical two-copy repeat.
    for (int i = 0; i < kReps; ++i) {
        const int isize = uniform(rng, 320, 480);
        const int off = uniform(rng, 0, kPairRepeat - isize);
        const PairSim p = make_pair(0, kPairA + off, isize, kReadLen, kReadLen, i & 1, exact);
        Alignment a, b;
        align(e, p, a, b);
        check(a.is_mapped && b.is_mapped, "PE identical repeat: mapped");
        if (!a.is_mapped || !b.is_mapped) continue;
        const auto copies = [](Locus l) {
            const Locus other{1, l.beg - kPairA + kPairB, l.end - kPairA + kPairB, l.is_rev};
            return std::vector{l, other};
        };
        check_record(e.ref, p.r1.read, a, copies(p.r1.truth), "PE identical repeat");
        check_record(e.ref, p.r2.read, b, copies(p.r2.truth), "PE identical repeat");
        check(a.mapq == 0 && b.mapq == 0, "PE identical repeat: MAPQ 0");
        check(a.contig_id == b.contig_id && a.proper_pair && b.proper_pair, "PE identical repeat: mates share a copy");
    }
}

// ---------------------------------------------------------------- short-read regressions

// A repeat family in which only the first and the last copy match the read; every other copy
// carries three close SNPs. `filler` is planted between the copies.
struct Family {
    Reference ref;
    std::vector<int> begs; // copy starts on chr1
    int length;
};

template <class Variant>
Family make_family(Rng& rng, int copies, const std::string& unit, const std::string& filler, const Variant& variant) {
    std::string s = random_dna(rng, 1000);
    Family f{{}, {}, static_cast<int>(unit.size())};
    for (int i = 0; i < copies; ++i) {
        f.begs.push_back(static_cast<int>(s.size()));
        s += i == 0 || i == copies - 1 ? unit : variant(unit);
        s += random_dna(rng, 100) + filler + random_dna(rng, 100);
    }
    s += random_dna(rng, 1000);
    f.ref = make_reference({s});
    return f;
}

std::string add_snps(Rng& rng, std::string s, int at) {
    for (const int off : {0, 3, 6}) s[static_cast<size_t>(at + off)] = other_base(rng, s[static_cast<size_t>(at + off)]);
    return s;
}

// Both mates lie inside the family, `off` bases into a copy: two placements are equally good,
// and the search cannot see all copies.
void check_family(const Family& f, int off, int isize, const std::string& label) {
    Env e(f.ref, Tech::Illumina);
    const auto exact = [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); };
    for (const size_t copy : {size_t{0}, f.begs.size() - 1}) {
        for (const bool swap : {false, true}) {
            const PairSim p = make_pair(0, f.begs[copy] + off, isize, kReadLen, kReadLen, swap, exact);
            Alignment a, b, alone;
            align(e, p, a, b);
            check(a.is_mapped && b.is_mapped, label + ": mapped");
            check(a.mapq <= 15 && b.mapq <= 15, label + ": pair MAPQ " + std::to_string(a.mapq) + "/" + std::to_string(b.mapq));
            align_short_single(e.ref, e.idx, p.r1.read, e.cfg, alone, e.scratch);
            check(alone.is_mapped && alone.mapq <= 15, label + ": single MAPQ " + std::to_string(alone.mapq));
        }
        // A mate in the unique flank still settles the placement.
        const int beg = f.begs[copy] + f.length - kReadLen;
        const PairSim p = make_pair(0, beg, kReadLen + 100, kReadLen, 90, false, exact);
        Alignment a, b;
        align(e, p, a, b);
        check_unique_pair(e, p, a, b, label + " with unique mate");
    }
}

void test_short_truncated() {
    Rng rng(20);
    // Cluster cap: the seeds left of the SNPs spend the hit budget, so all 130 copies tie on
    // coverage and two of them are never scored. The filler keeps the seeds over the SNPs common.
    const std::string unit = random_dna(rng, 900);
    check_family(make_family(rng, 130, unit, unit.substr(300, 50),
                             [&](const std::string& s) { return add_snps(rng, s, uniform(rng, 310, 335)); }),
                 200, 420, "PE 130 copies");
    // Index cap: positions beyond the first 501 copies are not in the index.
    const std::string many = random_dna(rng, 500);
    check_family(make_family(rng, 700, many, "",
                             [&](const std::string& s) {
                                 return add_snps(rng, add_snps(rng, s, uniform(rng, 60, 190)), uniform(rng, 290, 420));
                             }),
                 50, 400, "PE 700 copies");
}

// The clipped alignment covers less than half of the read, so it is redone end to end; the
// result has to stand on its own score.
void test_short_forced(Env& e) {
    Rng rng(21);
    constexpr int kLen = 100, kMinScore = 45;
    int unmapped = 0;
    for (int i = 0; i < kReps; ++i) {
        const int isize = uniform(rng, 320, 480);
        const bool swap = i & 1;
        const PairSim p = make_pair(kUniqueContig, uniform(rng, 0, 600000 - isize), isize, kLen, kLen, swap,
                                    [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            if (!l.is_rev) s.replace(45, 55, random_dna(rng, 55));
            return make_sim(s, l, 0);
        });
        Alignment a, b, alone;
        align(e, p, a, b);
        const Alignment& half = swap ? b : a;
        const Alignment& mate = swap ? a : b;
        align_short_single(e.ref, e.idx, (swap ? p.r2 : p.r1).read, e.cfg, alone, e.scratch);
        for (const Alignment& x : {half, alone}) {
            check(!x.is_mapped || x.score >= kMinScore, "PE 45 of 100 bases: score " + std::to_string(x.score) + " MAPQ " + std::to_string(x.mapq));
            unmapped += !x.is_mapped;
        }
        check(mate.is_mapped && mate.mapq >= 30 && mate.proper_pair == half.is_mapped, "PE 45 of 100 bases: mate");
    }
    check(unmapped >= kReps, "PE 45 of 100 bases: most are unmapped");
}

// The tail costs slightly more than a clip, so the end-to-end score is reportable but lower,
// and the margin to a second locus sharing the first 41 bases shrinks with it.
void test_short_forced_margin() {
    Rng rng(22);
    std::string s = random_dna(rng, 200000);
    std::vector<std::string> reads;
    for (size_t beg = 1000; beg + 10000 <= s.size(); beg += 10000) {
        std::string read = s.substr(beg, 100);
        for (const size_t start : {size_t{45}, size_t{47}}) {
            for (size_t at = start; at < 97; at += 5) read[at] = other_base(rng, read[at]);
        }
        s.replace(beg + 5000, 41, read, 0, 41);
        s[beg + 5041] = other_base(rng, read[41]);
        reads.push_back(std::move(read));
    }
    Env e(make_reference({s, random_dna(rng, 1000)}), Tech::Illumina);
    for (const std::string& read : reads) {
        Alignment a;
        align_short_single(e.ref, e.idx, make_read(read), e.cfg, a, e.scratch);
        check(a.is_mapped && a.score >= 45, "SE forced end to end: mapped");
        const int margin = a.score - a.second_score;
        check(a.mapq <= std::max(0, 3 * margin) + 1, "SE forced end to end: MAPQ " + std::to_string(a.mapq) + " at margin " + std::to_string(margin));
    }
}

// The pair looks concordant on its seed diagonals but not on its final alignments.
void test_short_geometry(Env& e) {
    Rng rng(23);
    for (int i = 0; i < 20; ++i) {
        const int beg = uniform(rng, 1000, 500000);
        const auto exact = [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); };
        // The reverse read starts left of the forward one.
        PairSim p = make_pair(kUniqueContig, beg, 130, kReadLen, kReadLen, i & 1, exact);
        Alignment a, b;
        align(e, p, a, b);
        check(a.is_mapped && b.is_mapped && !a.proper_pair && !b.proper_pair, "PE reads past each other: not proper");
        // Clipping 40 bases of the forward read takes the insert from 320 to 280, below the minimum.
        const InsertStats tight{375, 20, 300, 450, true};
        for (const bool clipped : {false, true}) {
            p = make_pair(kUniqueContig, beg, 320, kReadLen, kReadLen, i & 1, [&](const Locus& l) {
                std::string s = slice(e.ref, l);
                if (clipped && !l.is_rev) {
                    for (size_t at = 0; at < 40; ++at) s[at] = other_base(rng, s[at]);
                }
                return make_sim(s, l, 0);
            });
            align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, tight, e.cfg, a, b, e.scratch);
            check(a.is_mapped && b.is_mapped && a.proper_pair == !clipped && b.proper_pair == !clipped,
                  clipped ? "PE insert below minimum after clipping: not proper" : "PE insert in range: proper");
        }
    }
}

void test_degenerate(Env& e, bool is_long) {
    Rng rng(4);
    const std::string label = is_long ? "long" : "short";
    const int n = is_long ? 12000 : 150;
    for (const std::string& s : {std::string(), std::string("A"), random_dna(rng, e.idx.k - 1), std::string(static_cast<size_t>(n), 'N'),
                                 std::string(static_cast<size_t>(n), 'A'), random_dna(rng, n)}) {
        Alignment a, b;
        a.is_mapped = true; // stale output must be cleared
        if (is_long) {
            a = align_long(e, make_read(s));
        } else {
            align_short_pair(e.ref, e.idx, make_read(s), make_read(s), InsertStats{}, e.cfg, a, b, e.scratch);
        }
        check(!a.is_mapped && !b.is_mapped, label + " unmappable read of " + std::to_string(s.size()) + " bp");
    }
}

void bench_short(Env& e) {
    Rng rng(5);
    constexpr int kPairs = 5000;
    std::vector<PairSim> pairs;
    for (int i = 0; i < kPairs; ++i) {
        const int isize = uniform(rng, 250, 500);
        pairs.push_back(make_pair(kUniqueContig, uniform(rng, 0, 600000 - isize), isize, kReadLen, kReadLen, i & 1,
                                  [&](const Locus& l) { return mutate(e.ref, e.cfg, l, 0.01, 0.001, rng); }));
    }
    std::vector<std::array<Alignment, 2>> out(pairs.size());
    const auto start = std::chrono::steady_clock::now();
    for (size_t i = 0; i < pairs.size(); ++i) align(e, pairs[i], out[i][0], out[i][1]);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    for (size_t i = 0; i < pairs.size(); ++i) check_unique_pair(e, pairs[i], out[i][0], out[i][1], "PE benchmark");
    std::printf("  short throughput: %d PE150 pairs in %.3f s = %.0f pairs/s (1 thread)\n", kPairs, sec, kPairs / sec);
}

// ---------------------------------------------------------------- long reads

constexpr int kLongLen = 15000;

void test_long_unique(Env& e, const std::string& tech, double snp, double indel) {
    Rng rng(6);
    std::vector<Sim> sims;
    for (int i = 0; i < kReps; ++i) {
        const int beg = uniform(rng, 0, 600000 - kLongLen);
        sims.push_back(mutate(e.ref, e.cfg, {kUniqueContig, beg, beg + kLongLen, (i & 1) != 0}, snp, indel, rng));
    }
    std::vector<Alignment> out(sims.size());
    const auto start = std::chrono::steady_clock::now();
    for (size_t i = 0; i < sims.size(); ++i) out[i] = align_long(e, sims[i].read);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    int64_t nm = 0, edits = 0;
    int below = 0;
    for (size_t i = 0; i < sims.size(); ++i) {
        const Alignment& a = out[i];
        const std::string label = tech + " 15 kb " + (sims[i].truth.is_rev ? "reverse" : "forward");
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, sims[i].read, a, {sims[i].truth}, label);
        check(a.mapq >= 40, label + ": MAPQ " + std::to_string(a.mapq));
        check(a.pos_0based == sims[i].truth.beg && a.pos_0based + a.ref_len == sims[i].truth.end, label + ": exact ends");
        check(a.nm <= sims[i].edits * 1.05 + 3, label + ": NM " + std::to_string(a.nm) + " vs " + std::to_string(sims[i].edits) + " edits");
        below += a.score < sims[i].score;
        check(a.score >= sims[i].score * 0.999, label + ": score " + std::to_string(a.score) + " vs " + std::to_string(sims[i].score));
        nm += a.nm;
        edits += sims[i].edits;
    }
    std::printf("  %s throughput: %d reads of 15 kb in %.3f s = %.1f Mb/s (1 thread); NM/edits %.3f; %d below simulated score\n",
                tech.c_str(), kReps, sec, kReps * kLongLen / sec / 1e6, double(nm) / double(edits), below);
}

void test_long_clips(Env& e, const std::string& tech) {
    Rng rng(7);
    for (int i = 0; i < 40; ++i) {
        const bool rev = i & 1;
        const int beg = uniform(rng, 0, 600000 - kLongLen);
        const int left = uniform(rng, 200, 900), right = uniform(rng, 200, 900);
        const Locus l{kUniqueContig, beg, beg + kLongLen, rev};
        const Sim s = make_sim(random_dna(rng, left) + slice(e.ref, l) + random_dna(rng, right), l, 0);
        const Alignment a = align_long(e, s.read);
        const std::string label = tech + " random overhangs";
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, s.read, a, {l}, label);
        // Random sequence can extend the alignment by chance, but only at a gain in score.
        check(std::abs(clip_at(a, true) - left) <= 40 && std::abs(clip_at(a, false) - right) <= 40, label + ": clip lengths");
        check(a.score >= e.cfg.match * kLongLen, label + ": score");
        check(a.mapq >= 40, label + ": MAPQ");
    }
    // Reads running off either contig end, and reads flush with it.
    for (const int extra : {0, 1, 300}) {
        for (const bool rev : {false, true}) {
            const std::string label = tech + " contig edge +" + std::to_string(extra);
            const Locus head{kUniqueContig, 0, kLongLen, rev}, tail{kUniqueContig, 600000 - kLongLen, 600000, rev};
            const Sim h = make_sim(random_dna(rng, extra) + slice(e.ref, head), head, 0);
            const Sim t = make_sim(slice(e.ref, tail) + random_dna(rng, extra), tail, 0);
            const Alignment ha = align_long(e, h.read), ta = align_long(e, t.read);
            check(ha.is_mapped && ta.is_mapped, label + ": mapped");
            if (!ha.is_mapped || !ta.is_mapped) continue;
            check_record(e.ref, h.read, ha, {head}, label);
            check_record(e.ref, t.read, ta, {tail}, label);
            check(ha.pos_0based == 0 && clip_at(ha, true) == extra, label + ": head clip");
            check(ta.pos_0based + ta.ref_len == 600000 && clip_at(ta, false) == extra, label + ": tail clip");
        }
    }
}

void test_long_repeats(Env& e, const std::string& tech, double snp, double indel) {
    Rng rng(8);
    for (int i = 0; i < 40; ++i) {
        const bool rev = i & 1;
        const int off = uniform(rng, 0, kLongRepeat - kLongLen);
        const Locus l{0, kLongA + off, kLongA + off + kLongLen, rev};
        const Locus copy{1, kLongB + kLongRepeat - off - kLongLen, kLongB + kLongRepeat - off, !rev};
        const Sim s = mutate(e.ref, e.cfg, l, snp, indel, rng);
        const Alignment a = align_long(e, s.read);
        const std::string label = tech + " identical repeat";
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, s.read, a, {l, copy}, label);
        check(a.mapq == 0, label + ": MAPQ " + std::to_string(a.mapq));
        check(a.second_score >= a.score * 9 / 10, label + ": second score");
    }
    // 4 kb of unique flank pick the right copy.
    for (int i = 0; i < 40; ++i) {
        const Locus l = i & 1 ? Locus{0, kLongA - 4000, kLongA + kLongLen - 4000, (i & 2) != 0}
                              : Locus{1, kLongB - 4000, kLongB + kLongLen - 4000, (i & 2) != 0};
        const Sim s = mutate(e.ref, e.cfg, l, snp, indel, rng);
        const Alignment a = align_long(e, s.read);
        const std::string label = tech + " repeat with unique flank";
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, s.read, a, {l}, label);
        check(a.mapq >= 20, label + ": MAPQ " + std::to_string(a.mapq));
    }
}

// Tandem repeats crowd the chaining window and offer off-diagonal anchors; neither may cut
// the alignment short or cost more than 1% of the score.
void test_long_tandem(const Reference& ref, Tech tech, const std::string& name, double snp, double indel) {
    Env e(ref, tech);
    Rng rng(11);
    int64_t score = 0, expected = 0;
    for (int i = 0; i < kReps; ++i) {
        const int beg = uniform(rng, 0, 300000 - kLongLen);
        const Sim s = mutate(e.ref, e.cfg, {0, beg, beg + kLongLen, (i & 1) != 0}, snp, indel, rng);
        const Alignment a = align_long(e, s.read);
        const std::string label = name + " tandem repeats";
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, s.read, a, {s.truth}, label);
        check(clip_at(a, true) <= 300 && clip_at(a, false) <= 300, label + ": ends kept");
        check(a.mapq >= 30, label + ": MAPQ " + std::to_string(a.mapq));
        score += a.score;
        expected += s.score;
    }
    check(score >= expected * 0.99, name + " tandem repeats: total score " + std::to_string(score) + " vs " + std::to_string(expected));
}

void test_long_gaps(Env& e, const std::string& tech) {
    Rng rng(9);
    // Large indels on both sides of the DP limit of 400 bp.
    for (const int size : {30, 200, 390, 410, 800}) {
        for (int i = 0; i < 10; ++i) {
            const bool rev = i & 1;
            const int beg = uniform(rng, 0, 600000 - kLongLen);
            const Locus l{kUniqueContig, beg, beg + kLongLen, rev};
            std::string del = slice(e.ref, l), ins = del;
            del.erase(7000, static_cast<size_t>(size));
            ins.insert(7000, random_dna(rng, size));
            const std::string label = tech + " " + std::to_string(size) + " bp gap";
            for (const auto& [seq, op] : {std::pair{del, CIGAR_D}, {ins, CIGAR_I}}) {
                const Sim s = make_sim(seq, l, size);
                const Alignment a = align_long(e, s.read);
                check(a.is_mapped, label + ": mapped");
                if (!a.is_mapped) continue;
                check_record(e.ref, s.read, a, {l}, label);
                check(a.nm <= size && has_op(a, op, static_cast<uint32_t>(size)),
                      label + ": one gap, NM " + std::to_string(a.nm));
                check(size > 400 ? a.mapq <= 10 : a.mapq >= 40, label + ": MAPQ " + std::to_string(a.mapq));
            }
        }
    }
    // A replaced segment without anchors, below and above the 4 kb DP limit.
    for (const int size : {3000, 4500}) {
        for (const bool rev : {false, true}) {
            const Locus l{kUniqueContig, 100000, 100000 + kLongLen, rev};
            std::string seq = slice(e.ref, l);
            seq.replace(5000, static_cast<size_t>(size), random_dna(rng, size));
            const Sim s = make_sim(seq, l, size);
            const Alignment a = align_long(e, s.read);
            const std::string label = tech + " replaced " + std::to_string(size) + " bp";
            check(a.is_mapped, label + ": mapped");
            if (a.is_mapped) check_record(e.ref, s.read, a, {l}, label);
        }
    }
    // Ambiguous read bases, and a read whose best chain covers less than half of it.
    const Locus l{kUniqueContig, 200000, 200000 + kLongLen, false};
    std::string seq = slice(e.ref, l);
    for (size_t p = 500; p < seq.size(); p += 1000) seq[p] = 'N';
    const Sim with_n = make_sim(seq, l, 15);
    const Alignment a = align_long(e, with_n.read);
    check(a.is_mapped && a.nm == 15, tech + " read with N: NM 15");
    if (a.is_mapped) check_record(e.ref, with_n.read, a, {l}, tech + " read with N");
    const FastqRead partial = make_read(random_dna(rng, 4000) + slice(e.ref, {kUniqueContig, 300000, 305000, false}) +
                                        random_dna(rng, 4000));
    check(!align_long(e, partial).is_mapped, tech + " read aligned over less than half: unmapped");
}

// ---------------------------------------------------------------- long-read regressions

// 70 identical 230 bp units put 70 anchors on every reference position of the array.
void test_long_array(Tech tech, const std::string& name, double snp, double indel) {
    Rng rng(30);
    constexpr int kUnits = 70, kUnit = 230, kBeg = 100000, kArray = kUnits * kUnit;
    std::string s = random_dna(rng, 250000);
    const std::string unit = random_dna(rng, kUnit);
    for (int i = 0; i < kUnits; ++i) s.replace(static_cast<size_t>(kBeg + i * kUnit), kUnit, unit);
    Env e(make_reference({s}), tech);
    double slowest = 0;
    for (int i = 0; i < 12; ++i) {
        const bool rev = i & 1;
        const Locus l = i % 3 == 0   ? Locus{0, kBeg - 1000, kBeg + kArray + 1000, rev} // both flanks
                        : i % 3 == 1 ? Locus{0, kBeg - 1000, kBeg + 14000, rev}         // one flank
                                     : Locus{0, kBeg + 2100, kBeg + kArray + 1000, rev};
        const Sim sim = mutate(e.ref, e.cfg, l, snp, indel, rng);
        const auto start = std::chrono::steady_clock::now();
        const Alignment a = align_long(e, sim.read);
        slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
        const std::string label = name + " 70-unit array";
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, sim.read, a, {l}, label);
        check(a.pos_0based == l.beg && a.pos_0based + a.ref_len == l.end, label + ": exact ends");
        check(a.nm <= sim.edits * 1.05 + 5, label + ": NM " + std::to_string(a.nm) + " vs " + std::to_string(sim.edits) + " edits");
    }
    std::printf("  %s 70-unit array: slowest read %.3f s\n", name.c_str(), slowest);
}

void test_long_mapq(Tech tech, const std::string& name, double snp, double indel) {
    Rng rng(31);
    // A 6 kb transposon in five copies, an array of 14 identical 1 kb units, and on chr2 three
    // tandem copies of 12 kb.
    std::string s = random_dna(rng, 400000);
    const std::string transposon = random_dna(rng, 6000), unit = random_dna(rng, 1000);
    for (int i = 0; i < 5; ++i) s.replace(static_cast<size_t>(20000 + 40000 * i), 6000, transposon);
    for (int i = 0; i < 14; ++i) s.replace(static_cast<size_t>(300000 + 1000 * i), 1000, unit);
    std::string tandem = random_dna(rng, 60000);
    for (const size_t at : {size_t{24000}, size_t{36000}}) tandem.replace(at, 12000, tandem, 12000, 12000);
    Env e(make_reference({s, tandem}), tech);
    for (int i = 0; i < 40; ++i) {
        // Inside the first two 12 kb copies, a shift by +12 kb is a second identical 15 kb placement.
        const int in_copy = 12000 + uniform(rng, 0, 24000 - kLongLen);
        const Alignment tied = align_long(e, mutate(e.ref, e.cfg, {1, in_copy, in_copy + kLongLen, (i & 1) != 0}, snp, indel, rng).read);
        check(tied.is_mapped && tied.mapq <= 3, name + " inside tandem copies: MAPQ " + std::to_string(tied.mapq));
        const bool rev = i & 1;
        const int beg = 20000 + 40000 * (i % 5) - uniform(rng, 0, 9000);
        const Locus in_transposon{0, beg, beg + kLongLen, rev};
        // 500 bp of flank on both sides fix the register; one unit over is only a shadow.
        const Locus in_array{0, 299500, 299500 + kLongLen, rev};
        for (const auto& [l, what] : {std::pair{in_transposon, " 6 kb transposon"}, {in_array, " shadow chains"}}) {
            const Sim sim = mutate(e.ref, e.cfg, l, snp, indel, rng);
            const Alignment a = align_long(e, sim.read);
            check(a.is_mapped, name + what + ": mapped");
            if (!a.is_mapped) continue;
            check_record(e.ref, sim.read, a, {l}, name + what);
            check(a.mapq >= 40, name + what + ": MAPQ " + std::to_string(a.mapq));
        }
    }
}

// 4,700 bp with a SNP every 14 bp hold no seed; an insertion and an offsetting deletion shift
// the middle off the diagonal.
void test_long_seed_poor(Env& e, const std::string& tech) {
    Rng rng(32);
    constexpr int kSpan = 4700, kShift = 20;
    for (int i = 0; i < 6; ++i) {
        const int beg = uniform(rng, 0, 600000 - kLongLen);
        const Locus l{kUniqueContig, beg, beg + kLongLen, (i & 1) != 0};
        std::string s = slice(e.ref, l);
        int edits = 2 * kShift;
        for (size_t at = 5000; at < 5000 + kSpan; at += 14, ++edits) s[at] = other_base(rng, s[at]);
        s.erase(8700, kShift);
        s.insert(6000, random_dna(rng, kShift));
        const Sim sim = make_sim(s, l, edits);
        const Alignment a = align_long(e, sim.read);
        const std::string label = tech + " seed-poor 4,700 bp";
        check(a.is_mapped, label + ": mapped");
        if (!a.is_mapped) continue;
        check_record(e.ref, sim.read, a, {l}, label);
        check(a.nm <= edits * 1.05, label + ": NM " + std::to_string(a.nm) + " vs " + std::to_string(edits) + " edits");
        check(a.mapq >= 40, label + ": MAPQ " + std::to_string(a.mapq));
    }
}

template <class F>
void section(const std::string& name, const F& run) {
    const int checks = g_checks, failures = g_failures;
    run();
    std::printf("%-28s %7d checks %4d failures\n", name.c_str(), g_checks - checks, g_failures - failures);
}

}  // namespace

int main() {
    const Reference ref = repeat_reference(), tandem = tandem_reference();
    {
        Env e(ref, Tech::Illumina);
        section("short unique", [&] { test_short_unique(e); });
        section("short offsetting indels", [&] { test_short_offset_indels(e); });
        section("short divergent", [&] { test_short_divergent(e); });
        section("short repeats and rescue", [&] { test_short_repeats(e); });
        section("short truncated search", [&] { test_short_truncated(); });
        section("short forced end to end", [&] {
            test_short_forced(e);
            test_short_forced_margin();
        });
        section("short pair geometry", [&] { test_short_geometry(e); });
        section("short degenerate", [&] { test_degenerate(e, false); });
        section("short benchmark", [&] { bench_short(e); });
    }
    struct LongTech { Tech tech; std::string name; double snp, indel; };
    for (const LongTech& t : {LongTech{Tech::ONT, "ONT", 0.015, 0.005}, {Tech::HiFi, "HiFi", 0.002, 0.001}}) {
        Env e(ref, t.tech);
        section(t.name + " unique", [&] { test_long_unique(e, t.name, t.snp, t.indel); });
        section(t.name + " clips", [&] { test_long_clips(e, t.name); });
        section(t.name + " repeats", [&] { test_long_repeats(e, t.name, t.snp, t.indel); });
        section(t.name + " tandem repeats", [&] { test_long_tandem(tandem, t.tech, t.name, t.snp, t.indel); });
        section(t.name + " gaps", [&] { test_long_gaps(e, t.name); });
        section(t.name + " 70-unit array", [&] { test_long_array(t.tech, t.name, t.snp, t.indel); });
        section(t.name + " MAPQ", [&] { test_long_mapq(t.tech, t.name, t.snp, t.indel); });
        section(t.name + " seed-poor interval", [&] { test_long_seed_poor(e, t.name); });
        section(t.name + " degenerate", [&] { test_degenerate(e, true); });
    }
    std::printf("total: %d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
