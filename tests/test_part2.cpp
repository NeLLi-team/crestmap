// Part 2 tests: short-read pairs and long reads simulated with known origin and edit count.
#include "common.hpp"

#include <bit>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <tuple>

namespace {
using namespace crestmap;

int g_checks = 0;
int g_failures = 0;
std::string g_only; // run only the sections whose name starts with this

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

    Env(Reference r, const MapConfig& c) : ref(std::move(r)), cfg(c), idx(make_index(ref, cfg)) {}
    Env(Reference r, Tech tech) : Env(std::move(r), default_config(tech)) {}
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
void check_family(const Family& f, int off, int isize, const MapConfig& cfg, const std::string& label) {
    Env e(f.ref, cfg);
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
    MapConfig cfg = default_config(Tech::Illumina);
    // Cluster cap: the seeds left of the SNPs spend the hit budget, so all 130 copies tie on
    // coverage and two of them are never scored. The filler keeps the seeds over the SNPs common.
    const std::string unit = random_dna(rng, 900);
    check_family(make_family(rng, 130, unit, unit.substr(300, 50),
                             [&](const std::string& s) { return add_snps(rng, s, uniform(rng, 310, 335)); }),
                 200, 420, cfg, "PE 130 copies");
    const std::string many = random_dna(rng, 500);
    const auto two_snp_sites = [&](const std::string& s) {
        return add_snps(rng, add_snps(rng, s, uniform(rng, 60, 190)), uniform(rng, 290, 420));
    };
    const Family family = make_family(rng, 700, many, "", two_snp_sites);
    check_family(family, 50, 400, cfg, "PE 700 copies");
    // Index cap: positions beyond the first 501 copies are not in the index.
    cfg.rescue_occ = 500;
    check_family(family, 50, 400, cfg, "PE 700 copies, 501 indexed");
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

// ---------------------------------------------------------------- short-read ties

bool same_record(const Alignment& a, const Alignment& b) {
    return a.is_mapped == b.is_mapped && a.contig_id == b.contig_id && a.pos_0based == b.pos_0based &&
           a.is_rev == b.is_rev && a.cigar == b.cigar && a.nm == b.nm && a.ref_len == b.ref_len && a.score == b.score;
}
bool same_hit(const CandidateHit& a, const CandidateHit& b) {
    return a.cid == b.cid && a.pos_0based == b.pos_0based && a.score == b.score && a.is_rev == b.is_rev &&
           a.ungapped == b.ungapped;
}
bool same_tie(const TiedPair& a, const TiedPair& b) {
    return same_hit(a.r1, b.r1) && same_hit(a.r2, b.r2) && a.pair_score == b.pair_score && a.proper == b.proper;
}
// The hit is a placement of the read at `l`, give or take the indels of the test reads.
bool hits(const CandidateHit& h, const Locus& l) {
    return h.cid == l.cid && h.is_rev == l.is_rev && std::abs(h.pos_0based - l.beg) <= 8;
}

struct Copy {
    int cid, beg;
    bool is_rev;
};

// Where a locus inside `from` lies in the copy `to`.
Locus project(const Locus& l, const Copy& from, const Copy& to, int length) {
    const int beg = from.is_rev ? from.beg + length - l.end : l.beg - from.beg;
    const int span = l.end - l.beg;
    const bool rev = l.is_rev != (from.is_rev != to.is_rev);
    const int start = to.is_rev ? to.beg + length - beg - span : to.beg + beg;
    return {to.cid, start, start + span, rev};
}
std::vector<Locus> projections(const Locus& l, const std::vector<Copy>& copies, size_t from, int length) {
    std::vector<Locus> out;
    for (const Copy& c : copies) out.push_back(project(l, copies[from], c, length));
    return out;
}

void plant(std::vector<std::string>& contigs, const std::vector<Copy>& copies, const std::string& unit) {
    for (const Copy& c : copies) {
        contigs[static_cast<size_t>(c.cid)].replace(static_cast<size_t>(c.beg), unit.size(), c.is_rev ? revcomp(unit) : unit);
    }
}

constexpr size_t kMaxTies = 96; // limits every reported list keeps to
constexpr int kTieSlack = 18;
constexpr int kTieRepeat = 2000;
const std::vector<Copy> kTieCopies{{0, 10000, false}, {0, 30000, true}, {1, 5000, false}, {1, 20000, false}, {2, 40000, true}};
const std::vector<Copy> kTieOther{{0, 50000, false}, {1, 50000, true}, {2, 10000, false}};

// Properties of every reported list; the first entry is the reported placement.
void check_ties(const std::vector<TiedPair>& ties, const Alignment& a, const Alignment& b, const std::string& label) {
    check(!ties.empty() && ties.size() <= kMaxTies, label + ": 1 to 96 ties, got " + std::to_string(ties.size()));
    if (ties.empty()) return;
    const auto placed = [](const CandidateHit& h, const Alignment& x) {
        return !x.is_mapped || hits(h, {x.contig_id, x.pos_0based, 0, x.is_rev});
    };
    check(placed(ties[0].r1, a) && placed(ties[0].r2, b), label + ": first tie is the reported placement");
    const auto key = [](const TiedPair& t) {
        return std::tuple(-t.pair_score, t.r1.cid, t.r1.pos_0based, t.r1.is_rev, t.r2.cid, t.r2.pos_0based, t.r2.is_rev);
    };
    const auto near = [](const CandidateHit& x, const CandidateHit& y) {
        return x.cid == y.cid && x.is_rev == y.is_rev && std::abs(x.pos_0based - y.pos_0based) <= 30;
    };
    bool sorted = true, distinct = true, close = true;
    for (size_t i = 1; i < ties.size(); ++i) {
        if (i > 1 && key(ties[i]) < key(ties[i - 1])) sorted = false;
        if (ties[i].pair_score < ties[0].pair_score - kTieSlack) close = false;
        for (size_t j = 0; j < i; ++j) distinct = distinct && !(near(ties[i].r1, ties[j].r1) && near(ties[i].r2, ties[j].r2));
    }
    check(sorted, label + ": sorted");
    check(distinct, label + ": distinct loci");
    check(close, label + ": within 18 points of the first");
}

void test_short_ties() {
    Rng rng(24);
    std::vector<std::string> contigs{random_dna(rng, 60000), random_dna(rng, 60000), random_dna(rng, 60000)};
    const std::string unit = random_dna(rng, kTieRepeat);
    plant(contigs, kTieCopies, unit);
    plant(contigs, kTieOther, random_dna(rng, kTieRepeat));
    // A diverged copy, 5 SNPs per read: too far behind to tie.
    std::string diverged = unit;
    for (size_t at = 10; at < diverged.size(); at += 30) diverged[at] = other_base(rng, diverged[at]);
    plant(contigs, {{2, 25000, false}}, diverged);
    Env e(make_reference(contigs), Tech::Illumina);
    ThreadScratch other;
    const InsertStats stats;
    const auto exact = [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); };
    const auto with_deletion = [&](const Locus& l) {
        std::string s = slice(e.ref, l);
        return make_sim(s.erase(static_cast<size_t>(uniform(rng, 50, 100)), 5), l, 5);
    };
    for (int i = 0; i < kReps; ++i) {
        const size_t from = static_cast<size_t>(i) % kTieCopies.size();
        const bool gapped = i % 3 == 0;
        const int len = gapped ? kReadLen + 5 : kReadLen;
        const int isize = uniform(rng, 340, 460);
        const int beg = kTieCopies[from].beg + uniform(rng, 0, kTieRepeat - isize);
        const PairSim p = gapped ? make_pair(kTieCopies[from].cid, beg, isize, len, len, i & 1, with_deletion)
                                 : make_pair(kTieCopies[from].cid, beg, isize, len, len, i & 1, exact);
        const std::string label = gapped ? "PE ties, 5 bp deletion" : "PE ties";
        std::vector<TiedPair> ties(3), again; // stale entries must go
        Alignment a, b, a2, b2;
        align(e, p, a2, b2);
        align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, stats, e.cfg, a, b, e.scratch, &ties);
        check(a.is_mapped && b.is_mapped && same_record(a, a2) && same_record(b, b2) && a.mapq == a2.mapq && b.mapq == b2.mapq,
              label + ": asking for ties leaves the records alone");
        check_ties(ties, a, b, label);
        const std::vector<Locus> l1 = projections(p.r1.truth, kTieCopies, from, kTieRepeat);
        const std::vector<Locus> l2 = projections(p.r2.truth, kTieCopies, from, kTieRepeat);
        check(ties.size() == kTieCopies.size(), label + ": one tie per copy, got " + std::to_string(ties.size()));
        for (size_t c = 0; c < l1.size(); ++c) {
            const auto it = std::find_if(ties.begin(), ties.end(), [&](const TiedPair& t) {
                return hits(t.r1, l1[c]) && hits(t.r2, l2[c]);
            });
            check(it != ties.end() && it->proper, label + ": copy " + std::to_string(c) + " listed as proper");
            if (it == ties.end()) continue;
            // Every tie can be emitted, and the first one reproduces the original records.
            Alignment x, y;
            emit_short_pair_at(e.ref, p.r1.read, p.r2.read, *it, stats, e.cfg, 37, 41, x, y, e.scratch);
            check(x.is_mapped && y.is_mapped && x.proper_pair && y.proper_pair && x.mapq == 37 && y.mapq == 41,
                  label + ": emitted as a proper pair with the resolved MAPQ");
            if (!x.is_mapped || !y.is_mapped) continue;
            check_record(e.ref, p.r1.read, x, {l1[c]}, label + " emitted");
            check_record(e.ref, p.r2.read, y, {l2[c]}, label + " emitted");
            check(x.nm == p.r1.edits && y.nm == p.r2.edits, label + " emitted: NM");
            if (it == ties.begin()) check(same_record(x, a) && same_record(y, b), label + ": first tie reproduces the records");
        }
        align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, stats, e.cfg, a2, b2, other, &again);
        check(std::equal(ties.begin(), ties.end(), again.begin(), again.end(), same_tie), label + ": deterministic");
    }

    for (int i = 0; i < 20; ++i) {
        const int off = uniform(rng, 0, kTieRepeat - kReadLen);
        const Sim in_repeat = exact({0, kTieCopies[0].beg + off, kTieCopies[0].beg + off + kReadLen, false});
        const Sim in_other = exact({1, kTieOther[1].beg + off, kTieOther[1].beg + off + kReadLen, false});
        const Sim unique = exact({2, 55000 + off, 55000 + off + kReadLen, true});
        const FastqRead junk = make_read(random_dna(rng, kReadLen));
        Alignment a, b;
        std::vector<TiedPair> ties;
        const auto distinct = [&](bool first) {
            std::vector<std::pair<int, int>> loci;
            for (const TiedPair& t : ties) loci.push_back(first ? std::pair{t.r1.cid, t.r1.pos_0based} : std::pair{t.r2.cid, t.r2.pos_0based});
            std::sort(loci.begin(), loci.end());
            return static_cast<size_t>(std::unique(loci.begin(), loci.end()) - loci.begin());
        };
        const auto run = [&](const FastqRead& r1, const FastqRead& r2, size_t n1, size_t n2, const std::string& label) {
            align_short_pair(e.ref, e.idx, r1, r2, stats, e.cfg, a, b, e.scratch, &ties);
            check_ties(ties, a, b, label);
            check(ties.size() == n1 * n2 && distinct(true) == n1 && distinct(false) == n2, label + ": all combinations");
            check(std::none_of(ties.begin(), ties.end(), [](const TiedPair& t) { return t.proper; }), label + ": not proper");
        };
        run(in_repeat.read, unique.read, 5, 1, "PE discordant ties, unique mate");
        run(unique.read, in_repeat.read, 1, 5, "PE discordant ties, unique first mate");
        run(in_repeat.read, in_other.read, 5, 3, "PE discordant ties, two repeats");
        run(in_repeat.read, junk, 5, 1, "PE ties, unmappable mate");
        check(ties[0].r2.cid == -1, "PE ties, unmappable mate: empty hit");
        emit_short_pair_at(e.ref, in_repeat.read, junk, ties.back(), stats, e.cfg, 30, 30, a, b, e.scratch);
        check(a.is_mapped && a.mapq == 30 && !b.is_mapped && b.mapq == 0 && !a.proper_pair && !b.proper_pair,
              "PE ties, unmappable mate: only the mapped mate is emitted");
        // Unambiguous pairs report nothing.
        const PairSim p = make_pair(1, 40000 + off, 400, kReadLen, kReadLen, i & 1, exact);
        align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, stats, e.cfg, a, b, e.scratch, &ties);
        check(a.mapq >= 30 && b.mapq >= 30 && ties.empty(), "PE unique pair: no ties");
    }
}

// Only two of 700 copies match the pair exactly. The seeds are all above the normal occurrence
// cap, and more copies tie on a few seeds than the normal budgets let through.
void test_short_high_copy() {
    Rng rng(25);
    const std::string unit = random_dna(rng, 500);
    const Family f = make_family(rng, 700, unit, "", [&](const std::string& s) {
        return add_snps(rng, add_snps(rng, s, uniform(rng, 60, 190)), uniform(rng, 310, 440));
    });
    Env e(f.ref, Tech::Illumina);
    for (int i = 0; i < 40; ++i) {
        const int off = uniform(rng, 45, 55);
        const PairSim p = make_pair(0, (i & 1 ? f.begs.front() : f.begs.back()) + off, 400, kReadLen, kReadLen, i & 2,
                                    [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); });
        Alignment a, b;
        std::vector<TiedPair> ties;
        align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, InsertStats{}, e.cfg, a, b, e.scratch, &ties);
        check(a.is_mapped && b.is_mapped && a.nm == 0 && b.nm == 0, "PE high copy: an exact copy is found");
        check_ties(ties, a, b, "PE high copy");
        for (const int copy : {f.begs.front(), f.begs.back()}) {
            check(std::any_of(ties.begin(), ties.end(), [&](const TiedPair& t) {
                      const CandidateHit& fwd = t.r1.is_rev ? t.r2 : t.r1;
                      return fwd.pos_0based == copy + off && t.pair_score == 4 * kReadLen;
                  }), "PE high copy: both exact copies tie");
        }
    }
}

// Copies of one unit on chr1, 300 bp apart; `vary(unit, copy)` makes each copy.
template <class Vary>
Family spaced_copies(Rng& rng, int copies, int length, const Vary& vary) {
    const std::string unit = random_dna(rng, length);
    std::string s = random_dna(rng, 1000);
    Family f{{}, {}, length};
    for (int i = 0; i < copies; ++i) {
        f.begs.push_back(static_cast<int>(s.size()));
        s += vary(unit, i) + random_dna(rng, 300);
    }
    f.ref = make_reference({s + random_dna(rng, 1000)});
    return f;
}

std::string with_snps(std::string s, std::initializer_list<int> at) {
    for (const int p : at) s[static_cast<size_t>(p)] = s[static_cast<size_t>(p)] == 'A' ? 'C' : 'A';
    return s;
}

bool lists_copy(const std::vector<TiedPair>& ties, int fwd_beg) {
    return std::any_of(ties.begin(), ties.end(), [&](const TiedPair& t) {
        return t.proper && std::abs((t.r1.is_rev ? t.r2 : t.r1).pos_0based - fwd_beg) <= 8;
    });
}

// Two copies match a pair exactly, one is 18 points behind (3 SNPs) and one 24 (4 SNPs).
void test_short_tie_slack() {
    Rng rng(27);
    const Family f = spaced_copies(rng, 4, 500, [](const std::string& unit, int i) {
        return i == 2 ? with_snps(unit, {60, 120, 350}) : i == 3 ? with_snps(unit, {60, 120, 350, 410}) : unit;
    });
    Env e(f.ref, Tech::Illumina);
    const PairSim p = make_pair(0, f.begs[0] + 20, 440, kReadLen, kReadLen, false,
                                [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); });
    Alignment a, b;
    std::vector<TiedPair> ties;
    align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, InsertStats{}, e.cfg, a, b, e.scratch, &ties);
    check_ties(ties, a, b, "PE tie slack");
    check(lists_copy(ties, f.begs[2] + 20) && ties.back().pair_score == ties[0].pair_score - 18, "PE tie slack: 18 points behind is listed");
    check(ties.size() == 3, "PE tie slack: 24 points behind is not, got " + std::to_string(ties.size()));
}

void test_short_many_ties() {
    Rng rng(28);
    const Family f = spaced_copies(rng, 120, 500, [](const std::string& unit, int) { return unit; });
    Env e(f.ref, Tech::Illumina);
    const PairSim p = make_pair(0, f.begs[0] + 20, 440, kReadLen, kReadLen, true,
                                [&](const Locus& l) { return make_sim(slice(e.ref, l), l, 0); });
    Alignment a, b;
    std::vector<TiedPair> ties;
    align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, InsertStats{}, e.cfg, a, b, e.scratch, &ties);
    check_ties(ties, a, b, "PE 120 identical copies");
    check(ties.size() == kMaxTies && std::all_of(ties.begin(), ties.end(), [](const TiedPair& t) { return t.proper; }),
          "PE 120 identical copies: 96 proper ties, got " + std::to_string(ties.size()));
}

// All copies look alike until the gapped alignment reaches the SNP before the deletion, so the
// true copy, the last of 180, must not fall to the DP budget. The occurrence cap makes the read
// repetitive.
void test_short_gapped_high_copy() {
    Rng rng(29);
    constexpr int kCopies = 180;
    const Family f = spaced_copies(rng, kCopies, 500, [](const std::string& unit, int i) {
        return i == kCopies - 1 ? unit : with_snps(unit, {50});
    });
    MapConfig cfg = default_config(Tech::Illumina);
    cfg.max_occ = 100;
    Env e(f.ref, cfg);
    for (int off = 20; off < 30; ++off) {
        const PairSim p = make_pair(0, f.begs.back() + off, 440, kReadLen, kReadLen, off & 1, [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            if (!l.is_rev) s.erase(65, 5);
            return make_sim(s, l, l.is_rev ? 0 : 5);
        });
        Alignment a, b;
        std::vector<TiedPair> ties;
        align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, InsertStats{}, e.cfg, a, b, e.scratch, &ties);
        check(a.is_mapped && b.is_mapped, "PE gapped, 180 copies: mapped");
        if (!a.is_mapped || !b.is_mapped) continue;
        check_record(e.ref, p.r1.read, a, {p.r1.truth}, "PE gapped, 180 copies");
        check_record(e.ref, p.r2.read, b, {p.r2.truth}, "PE gapped, 180 copies");
        check_ties(ties, a, b, "PE gapped, 180 copies");
        check(ties.size() >= 2 && lists_copy(ties, f.begs.back() + off), "PE gapped, 180 copies: true copy listed");
    }
}

// The forward mate fits every copy and the reverse one has no seed, so only rescue tells the
// copies apart. The true copy is the best one; `decoy` comes second.
void check_rescue_copies(int copies, int true_copy, int decoy, bool reachable, const std::string& label) {
    Rng rng(30);
    const Family f = spaced_copies(rng, copies, 500, [&](const std::string& unit, int i) {
        return i == true_copy ? unit : i == decoy ? with_snps(unit, {330}) : with_snps(unit, {330, 372, 400, 428});
    });
    Env e(f.ref, Tech::Illumina);
    for (const bool swap : {false, true}) {
        const PairSim p = make_pair(0, f.begs[static_cast<size_t>(true_copy)] + 20, 440, kReadLen, kReadLen, swap, [&](const Locus& l) {
            std::string s = slice(e.ref, l);
            for (size_t at = 13; l.is_rev && at < s.size() - 5; at += 14) s[at] = other_base(rng, s[at]);
            return make_sim(s, l, 0);
        });
        Alignment a, b;
        std::vector<TiedPair> ties;
        align_short_single(e.ref, e.idx, (swap ? p.r1 : p.r2).read, e.cfg, a, e.scratch);
        check(!a.is_mapped, label + ": mate has no seed of its own");
        align_short_pair(e.ref, e.idx, p.r1.read, p.r2.read, InsertStats{}, e.cfg, a, b, e.scratch, &ties);
        check(a.is_mapped && b.is_mapped, label + ": mapped");
        if (!a.is_mapped || !b.is_mapped) continue;
        if (reachable) {
            check_record(e.ref, p.r1.read, a, {p.r1.truth}, label);
            check_record(e.ref, p.r2.read, b, {p.r2.truth}, label);
        } else {
            check(a.mapq < 20 && b.mapq < 20, label + ": MAPQ " + std::to_string(a.mapq) + "/" + std::to_string(b.mapq));
        }
    }
}

void test_short_rescue_copies() {
    check_rescue_copies(20, 15, 3, true, "PE rescue, 20 copies");
    // More copies than rescue visits: the best visited one must not look unique.
    check_rescue_copies(60, 50, 3, false, "PE rescue, 60 copies");
}

// Base-level alignment at a given locus, without any search.
void test_short_locus(Env& e) {
    Rng rng(26);
    const InsertStats stats;
    for (int i = 0; i < kReps; ++i) {
        for (const int gap : {0, 5, -5}) { // deleted bases; negative for an insertion
            const int len = kReadLen + gap;
            const PairSim p = make_pair(kUniqueContig, uniform(rng, 0, 590000), 400, len, len, i & 1, [&](const Locus& l) {
                std::string s = slice(e.ref, l);
                const size_t at = static_cast<size_t>(uniform(rng, 50, 90));
                if (gap > 0) s.erase(at, 5);
                if (gap < 0) s.insert(at, random_dna(rng, 5));
                return make_sim(s, l, std::abs(gap));
            });
            const std::string label = "PE locus, gap " + std::to_string(gap);
            const auto hit = [&](const Sim& s) { return CandidateHit{s.truth.cid, s.truth.beg, 0, s.truth.is_rev, gap == 0}; };
            Alignment a, b, x, y;
            align(e, p, a, b);
            const TiedPair chosen{hit(p.r1), hit(p.r2), 0, true};
            align_short_locus(e.ref, p.r1.read, chosen.r1, e.cfg, x, e.scratch);
            check(same_record(x, a) && !x.proper_pair, label + ": same record as the full search");
            emit_short_pair_at(e.ref, p.r1.read, p.r2.read, chosen, stats, e.cfg, 25, 55, x, y, e.scratch);
            check(same_record(x, a) && same_record(y, b), label + ": same pair as the full search");
            check(x.proper_pair && y.proper_pair && x.mapq == 25 && y.mapq == 55, label + ": proper pair and MAPQ");
            if (x.is_mapped) check_record(e.ref, p.r1.read, x, {p.r1.truth}, label);
            if (y.is_mapped) check_record(e.ref, p.r2.read, y, {p.r2.truth}, label);
            check(x.nm <= std::abs(gap) && y.nm <= std::abs(gap), label + ": NM");

            TiedPair changed = chosen;
            changed.proper = false;
            emit_short_pair_at(e.ref, p.r1.read, p.r2.read, changed, stats, e.cfg, 25, 55, x, y, e.scratch);
            check(x.is_mapped && y.is_mapped && !x.proper_pair && !y.proper_pair, label + ": not proper when not chosen so");
            // Outside the contig, across its end, or no locus: unmapped, whatever the hit claims.
            for (const CandidateHit& bad : {CandidateHit{}, CandidateHit{kUniqueContig, 700000, 300, false, true},
                                            CandidateHit{kUniqueContig, -500, 300, false, gap == 0},
                                            CandidateHit{kUniqueContig, 600000 - 10, 300, false, true}}) {
                changed.r1 = bad;
                changed.proper = true;
                emit_short_pair_at(e.ref, p.r1.read, p.r2.read, changed, stats, e.cfg, 25, 55, x, y, e.scratch);
                check(!x.is_mapped && x.mapq == 0 && !x.proper_pair && y.is_mapped && y.mapq == 55 && !y.proper_pair,
                      label + ": bad locus is unmapped");
            }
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
        std::vector<CandidateHit> long_ties(1);
        std::vector<TiedPair> pair_ties(1);
        if (is_long) {
            align_long_read(e.ref, e.idx, make_read(s), e.cfg, a, e.scratch, &long_ties);
            check(long_ties.empty(), "long unmappable read: no ties");
            b.is_mapped = true;
            emit_long_read_at(e.ref, e.idx, make_read(s), {0, 1000, 0, false, false}, e.cfg, 60, b, e.scratch);
        } else {
            align_short_pair(e.ref, e.idx, make_read(s), make_read(s), InsertStats{}, e.cfg, a, b, e.scratch, &pair_ties);
            check(pair_ties.empty(), "short unmappable pair: no ties");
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

// Three copies of a 20 kb repeat, the last one reverse-complemented.
void test_long_ties(Tech tech, const std::string& name, double snp, double indel) {
    Rng rng(33);
    constexpr int kRepeat = 20000;
    const std::vector<Copy> copies{{0, 30000, false}, {0, 90000, false}, {1, 40000, true}};
    std::vector<std::string> contigs{random_dna(rng, 150000), random_dna(rng, 100000)};
    plant(contigs, copies, random_dna(rng, kRepeat));
    Env e(make_reference(contigs), tech);
    const std::string label = name + " ties";
    for (int i = 0; i < 30; ++i) {
        const size_t from = static_cast<size_t>(i) % copies.size();
        const int beg = copies[from].beg + uniform(rng, 0, kRepeat - kLongLen);
        const Sim s = mutate(e.ref, e.cfg, {copies[from].cid, beg, beg + kLongLen, (i & 1) != 0}, snp, indel, rng);
        const std::vector<Locus> loci = projections(s.truth, copies, from, kRepeat);
        std::vector<CandidateHit> ties(5), again;
        Alignment a, other;
        align_long_read(e.ref, e.idx, s.read, e.cfg, a, e.scratch, &ties);
        align_long_read(e.ref, e.idx, s.read, e.cfg, other, e.scratch, &again);
        check(same_record(a, align_long(e, s.read)), label + ": asking for ties leaves the record alone");
        check(std::equal(ties.begin(), ties.end(), again.begin(), again.end(), same_hit), label + ": deterministic");
        check(a.is_mapped && a.mapq < 20 && ties.size() == 3, label + ": one per copy, got " + std::to_string(ties.size()));
        if (ties.size() != 3) continue;
        std::array<int, 3> seen{};
        for (size_t t = 0; t < ties.size(); ++t) {
            emit_long_read_at(e.ref, e.idx, s.read, ties[t], e.cfg, 42, other, e.scratch);
            check(other.is_mapped && other.mapq == 42, label + ": emitted with the resolved MAPQ");
            if (!other.is_mapped) continue;
            if (t == 0) check(same_record(other, a), label + ": first tie reproduces the record");
            check(ties[t].score * 100 >= ties[0].score * 85, label + ": near-tied chain score");
            for (size_t c = 0; c < loci.size(); ++c) {
                if (iou(other, loci[c]) < 0.9) continue;
                ++seen[c];
                check_record(e.ref, s.read, other, {loci[c]}, label + " emitted");
                check(other.nm <= s.edits * 1.05 + 3, label + " emitted: NM");
                check(ties[t].cid == loci[c].cid && ties[t].is_rev == loci[c].is_rev &&
                          std::abs(ties[t].pos_0based - loci[c].beg) <= 300, label + ": emitted at its own locus");
            }
        }
        check(seen == std::array{1, 1, 1}, label + ": every copy emitted once");
        // The locus alone decides, not the chain score in the hit.
        emit_long_read_at(e.ref, e.idx, s.read, {loci[2].cid, loci[2].beg, 0, loci[2].is_rev, false}, e.cfg, 7, other, e.scratch);
        check(other.is_mapped && other.mapq == 7, label + ": third copy from its start position");
        if (other.is_mapped) check_record(e.ref, s.read, other, {loci[2]}, label + ", third copy");
        for (const CandidateHit& bad : {CandidateHit{}, CandidateHit{0, 5000000, 1, false, false}, CandidateHit{0, 60000, 1, false, false}}) {
            emit_long_read_at(e.ref, e.idx, s.read, bad, e.cfg, 42, other, e.scratch);
            check(!other.is_mapped && other.mapq == 0, label + ": nothing to emit at a foreign locus");
        }
        const int unique = uniform(rng, 60000, 70000);
        align_long_read(e.ref, e.idx, mutate(e.ref, e.cfg, {1, unique, unique + kLongLen, false}, snp, indel, rng).read,
                        e.cfg, a, e.scratch, &ties);
        check(a.mapq >= 40 && ties.empty(), label + ": none for a unique read");
    }
}

// Copies one unit apart share the search window; each tie must still be emitted at its own start.
void test_long_tandem_ties(Tech tech, const std::string& name, double snp, double indel) {
    Rng rng(34);
    constexpr int kUnit = 3000, kUnits = 10, kBeg = 30000;
    std::string s = random_dna(rng, 100000);
    const std::string unit = random_dna(rng, kUnit);
    for (int i = 0; i < kUnits; ++i) s.replace(static_cast<size_t>(kBeg + i * kUnit), kUnit, unit);
    Env e(make_reference({s}), tech);
    const std::string label = name + " tandem ties";
    for (int i = 0; i < 20; ++i) {
        const int beg = kBeg + uniform(rng, 0, kUnits * kUnit - kLongLen);
        const Sim sim = mutate(e.ref, e.cfg, {0, beg, beg + kLongLen, (i & 1) != 0}, snp, indel, rng);
        Alignment a, x;
        std::vector<CandidateHit> ties;
        align_long_read(e.ref, e.idx, sim.read, e.cfg, a, e.scratch, &ties);
        check(a.is_mapped && a.mapq < 20 && ties.size() >= 2, label + ": found, got " + std::to_string(ties.size()));
        for (const CandidateHit& t : ties) {
            emit_long_read_at(e.ref, e.idx, sim.read, t, e.cfg, 20, x, e.scratch);
            check(x.is_mapped && x.contig_id == t.cid && x.is_rev == t.is_rev && std::abs(x.pos_0based - t.pos_0based) <= 300,
                  label + ": emitted at " + std::to_string(x.pos_0based) + " for " + std::to_string(t.pos_0based));
            if (x.is_mapped) check_record(e.ref, sim.read, x, {{0, x.pos_0based, x.pos_0based + x.ref_len, x.is_rev}}, label);
        }
    }
}

template <class F>
void section(const std::string& name, const F& run) {
    if (!name.starts_with(g_only)) return;
    const int checks = g_checks, failures = g_failures;
    run();
    std::printf("%-28s %7d checks %4d failures\n", name.c_str(), g_checks - checks, g_failures - failures);
}

}  // namespace

// An optional argument ("short", "ONT", "HiFi unique", ...) selects sections, so that slow
// sanitizer builds can run them in parallel.
int main(int argc, char** argv) {
    if (argc > 1) g_only = argv[1];
    const Reference ref = repeat_reference(), tandem = tandem_reference();
    {
        Env e(ref, Tech::Illumina);
        section("short unique", [&] { test_short_unique(e); });
        section("short offsetting indels", [&] { test_short_offset_indels(e); });
        section("short divergent", [&] { test_short_divergent(e); });
        section("short repeats and rescue", [&] { test_short_repeats(e); });
        section("short truncated search", [&] { test_short_truncated(); });
        section("short ties", [&] { test_short_ties(); });
        section("short high copy", [&] { test_short_high_copy(); });
        section("short tie slack", [&] { test_short_tie_slack(); });
        section("short many ties", [&] { test_short_many_ties(); });
        section("short gapped high copy", [&] { test_short_gapped_high_copy(); });
        section("short rescue copies", [&] { test_short_rescue_copies(); });
        section("short locus", [&] { test_short_locus(e); });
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
        section(t.name + " ties", [&] { test_long_ties(t.tech, t.name, t.snp, t.indel); });
        section(t.name + " tandem ties", [&] { test_long_tandem_ties(t.tech, t.name, t.snp, t.indel); });
        section(t.name + " seed-poor interval", [&] { test_long_seed_poor(e, t.name); });
        section(t.name + " degenerate", [&] { test_degenerate(e, true); });
    }
    std::printf("total: %d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 && g_checks > 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
