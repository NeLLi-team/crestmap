#include "common.hpp"

#include <bit>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <stdexcept>
#include <sys/resource.h>
#include <utility>

// A second test build with -Wl,--wrap=dlopen exercises the built-in decoder.
extern "C" void* __wrap_dlopen(const char*, int) { return nullptr; }

namespace {
using namespace crestmap;

struct Fixture {
    FILE* file = std::tmpfile();
    std::string path;

    explicit Fixture(std::string_view data) {
        assert(file);
        path = "/proc/self/fd/" + std::to_string(fileno(file));
        assert(std::fwrite(data.data(), 1, data.size(), file) == data.size());
        assert(std::fflush(file) == 0);
    }
    ~Fixture() { std::fclose(file); }
};

template<class F>
void must_fail(F action) {
    try {
        action();
    } catch (const std::exception&) {
        return;
    }
    assert(false);
}

void test_inputs() {
    const Fixture tsv("sample\ttech\tfiles\r\ns1\tillumina\treads/a.fq,/b.fq.gz\r\n");
    const auto manifest = load_manifest(tsv.path);
    assert(manifest.sample == "s1" && manifest.tech == Tech::Illumina);
    assert((manifest.files == std::vector<std::string>{"/proc/self/fd/reads/a.fq", "/b.fq.gz"}));
    for (const auto& [name, tech] : {std::pair{"ont", Tech::ONT}, {"hifi", Tech::HiFi}}) {
        const Fixture single(std::string("sample\ttech\tfiles\ns\t") + name + "\treads.fq");
        auto m = load_manifest(single.path);
        assert(m.tech == tech && m.files.size() == 1);
    }
    for (const char* row : {"s\tillumina\ta", "s\tillumina\ta,", "s\tont\ta,b",
                            "s\thifi\t", "s\tother\ta", "s\tont\ta\ns\tont\tb"}) {
        const Fixture bad(std::string("sample\ttech\tfiles\n") + row);
        must_fail([&] { load_manifest(bad.path); });
    }
    const Fixture bad("sample\tfiles\ttech\ns\tont\ta\n");
    must_fail([&] { load_manifest(bad.path); });

    const Fixture fa(">one description\r\nacgt\r\nNrY\r\n>two\tmore\nttAC");
    const auto ref = load_reference(fa.path);
    assert(ref.contigs.size() == 2 && ref.concat == "ACGTNRYNTTAC");
    assert(ref.contigs[0].name == "one" && ref.contigs[1].name == "two");
    assert(ref.contig_view(0) == "ACGTNRY" && ref.contig_view(1) == "TTAC");
    assert(ref.contig_of(0) == 0 && ref.contig_of(6) == 0 && ref.contig_of(7) == -1);
    assert(ref.contig_of(8) == 1 && ref.contig_of(11) == 1 && ref.contig_of(12) == -1);
    const Fixture large(">one\n" + std::string(1100000, 'a') + "\n>two\ncc\n");
    const auto big = load_reference(large.path);
    assert(big.contig_view(0) == std::string(1100000, 'A') && big.contig_view(1) == "CC");
}

void test_fastq() {
    const std::string plain = "@pair/1 some info\nacgtN\n+\nI!BCD\n@pair/2\tz\nryTT\n+pair/2\n!aBC\n";
    // Three gzip members with stored, fixed and dynamic blocks respectively.
    using namespace std::string_literals;
    const std::string stored = "\x1f\x8b\x08\x08\0\0\0\0\0\x03reads.fq\0\x01\x3c\0\xc3\xff"s
                               + plain + "\xce\xff\x63\x0b\x3c\0\0\0"s;
    const std::string fixed =
        "\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03\x73\x28\x48\xcc\x2c\xd2"
        "\x37\x54\x28\xce\xcf\x4d\x55\xc8\xcc\x4b\xcb\xe7\x4a\x4c\x4e\x2f"
        "\xf1\xe3\xd2\xe6\xf2\x54\x74\x72\x76\xe1\x72\x00\xcb\x1b\x71\x56"
        "\x71\x15\x55\x86\x84\x70\x69\x43\xb8\x5c\x8a\x89\x4e\xce\x5c\x00"
        "\xce\xff\x63\x0b\x3c\x00\x00\x00"s;
    const std::string dynamic =
        "\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03\xed\xcb\xb1\x0d\x82\x50"
        "\x14\x40\xd1\xda\x37\x05\xd4\x14\x44\x27\x20\x60\x43\x63\xc5\x02"
        "\x3f\x06\x0c\x85\x40\x90\x46\xa7\x37\x01\x47\xb0\x3c\xe5\xcd\xcd"
        "\xa9\x96\x34\xae\xe5\x39\x7b\xcd\xcf\x3e\x1b\xa7\x61\x8e\x74\x7f"
        "\x6c\xb7\x28\xa2\xcd\xeb\xe6\x1a\xd5\xfe\x2f\xa7\x4f\xac\xef\xae"
        "\x8b\xe2\xc8\xc8\x53\xdd\xfc\x1e\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2"
        "\x2c\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2\x2c"
        "\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2\x2c\xcb\xb2\x2c\xcb"
        "\xb2\x2c\xcb\xb2\xff\xb2\x5f\xa5\xd2\x89\x7f\x00\x3c\x00\x00"s;
    FastqReader reader;
    std::vector<FastqRead> batch;
    for (const auto& data : {plain, stored, fixed, dynamic, stored + fixed + dynamic}) {
        const Fixture fq(data);
        assert(reader.open(fq.path));
        assert(reader.read_batch(batch, 1) == 1);
        assert(batch[0].name == "pair" && batch[0].seq == "ACGTN" && batch[0].qual == "I!BCD");
        FastqReader moved(std::move(reader));
        size_t total = 1;
        while (moved.read_batch(batch, 17)) {
            for (const auto& r : batch) {
                assert(r.name == "pair");
                assert((total % 2) ? (r.seq == "RYTT" && r.qual == "!aBC")
                                   : (r.seq == "ACGTN" && r.qual == "I!BCD"));
                ++total;
            }
        }
        assert(batch.empty());
        assert(total == (data == dynamic ? 512 : data.size() > dynamic.size() ? 516 : 2));
        reader = std::move(moved);
    }
    const Fixture big("@long\r\n" + std::string(1100000, 'a') + "\r\n+\r\n" + std::string(1100000, '!'));
    assert(reader.open(big.path) && reader.read_batch(batch, 2) == 1);
    assert(batch[0].seq == std::string(1100000, 'A') && batch[0].qual == std::string(1100000, '!'));
    for (const auto& data : {"@x\nAA\n+\n!\n"s, fixed.substr(0, fixed.size() - 4)}) {
        const Fixture bad(data);
        assert(reader.open(bad.path));
        must_fail([&] { reader.read_batch(batch, 2); reader.read_batch(batch, 2); });
    }
    reader.close();
    assert(!reader.open("/proc/self/fd/invalid"));
}

std::string dna(size_t n) {
    std::string seq(n, 'A');
    uint64_t seed = 1234567;
    for (char& base : seq) {
        seed = seed * 6364136223846793005ULL + 1;
        base = "ACGT"[seed >> 62];
    }
    return seq;
}

void check_index(const Reference& ref, const MapConfig& cfg) {
    std::vector<std::pair<uint64_t, uint64_t>> expected;
    std::vector<Minimizer> mins;
    for (size_t i = 0; i < ref.contigs.size(); ++i) {
        extract_minimizers(ref.contig_view(i), cfg.k, cfg.w, mins);
        for (auto m : mins)
            expected.emplace_back(m.hash, pack_ref_occ(ref.contigs[i].offset + m.pos, m.is_rev));
    }
    std::sort(expected.begin(), expected.end());
    const auto one = build_index(ref, cfg, 1);
    const auto four = build_index(ref, cfg, 4);
    assert(one.k == cfg.k && one.w == cfg.w && one.mask == (1ULL << (2 * cfg.k)) - 1);
    assert(one.positions == four.positions && one.table.size() == four.table.size());
    assert(std::has_single_bit(one.table.size()) && one.table_mask == one.table.size() - 1);
    size_t keys = 0;
    for (size_t i = 0; i < one.table.size(); ++i) {
        const auto& a = one.table[i];
        const auto& b = four.table[i];
        assert(a.key == b.key && a.offset == b.offset && a.count == b.count);
        keys += a.count != 0;
    }
    assert(keys * 20 <= one.table.size() * 11);
    size_t used = 0;
    for (size_t i = 0, j; i < expected.size(); i = j) {
        for (j = i + 1; j < expected.size() && expected[i].first == expected[j].first; ++j) {}
        uint32_t lo = 0, hi = 0;
        const size_t count = std::min(j - i, size_t(cfg.rescue_occ) + 1);
        assert(one.lookup(expected[i].first, lo, hi) == count && hi - lo == count);
        for (size_t n = 0; n < count; ++n) {
            const size_t offset = count == 1 ? 0 : n * (j - i - 1) / (count - 1);
            assert(one.positions.at(lo + n) == expected[i + offset].second);
        }
        used += count;
        --keys;
    }
    assert(!keys && one.positions.size() == used);
}

void test_index() {
    auto cfg = default_config(Tech::Illumina);
    check_index({}, cfg);
    std::string seq = dna(1100000);
    seq.replace(262140, 7, "NRYNANN");
    seq.replace(524260, 73, 73, 'C');
    seq.replace(1048556, 4, "NACN");
    seq += "NN" + std::string(5000, 'A') + "R" + dna(17);
    Reference ref{{{"one", 0, uint32_t(seq.size())}, {"two", seq.size() + 1, 18}}, seq + "N" + dna(18)};
    check_index(ref, cfg);
    for (Tech tech : {Tech::HiFi, Tech::ONT}) check_index(ref, default_config(tech));
    seq = "NN" + std::string(28, 'A') + "R" + std::string(280000, 'A') + "N";
    for (int i = 0; i < 70000; ++i) seq += "ACG";
    seq += "N" + std::string(6000, 'T') + "N" + std::string(37, 'A');
    Reference runs{{{"repeat", 0, uint32_t(seq.size())}}, seq};
    check_index(runs, cfg);
    cfg.rescue_occ = 0;
    check_index(runs, cfg);
    cfg.rescue_occ = 3;
    cfg.max_occ = 2;
    ref.concat.resize(3000);
    ref.contigs = {{"x", 0, 3000}};
    for (int k : {1, 4, 10, 20, 21, 31}) {
        cfg.k = k;
        for (int w : {1, 3, 10, 32}) {
            cfg.w = w;
            check_index(ref, cfg);
        }
    }
}

void test_sam() {
    const Reference ref{{{"c1", 0, 12}, {"c2", 13, 4}}, "ACGTTTGGCATANTATA"};
    const FastqRead r1{"q", "ACCT", "ABCD"}, r2{"q", "TATG", "1234"};
    Alignment a;
    a.is_mapped = a.proper_pair = true;
    a.contig_id = 0;
    a.ref_len = 4;
    a.score = 6;
    a.mapq = 55;
    a.nm = 70;
    a.cigar = {make_cigar(4, CIGAR_M)};
    Alignment b = a;
    b.pos_0based = 8;
    b.is_rev = true;
    std::string rc;
    auto sam = [&](const FastqRead& read, const Alignment& aln, const Alignment* mate, bool first) {
        std::string line;
        format_sam_record(ref, read, aln, mate, mate != nullptr, first, line, rc);
        return line;
    };
    assert(sam(r1, a, &b, true) == "q\t99\tc1\t1\t55\t4M\t=\t9\t12\tACCT\tABCD\tAS:i:6\tNM:i:1\n");
    assert(sam(r2, b, &a, false) == "q\t147\tc1\t9\t55\t4M\t=\t1\t-12\tCATA\t4321\tAS:i:6\tNM:i:0\n");
    assert(sam(r2, b, nullptr, true) == "q\t16\tc1\t9\t55\t4M\t*\t0\t0\tCATA\t4321\tAS:i:6\tNM:i:0\n");
    Alignment missing;
    assert(sam(r1, a, &missing, true) == "q\t73\tc1\t1\t55\t4M\t*\t0\t0\tACCT\tABCD\tAS:i:6\tNM:i:1\n");
    assert(sam(r1, missing, &missing, true) == "q\t77\t*\t0\t0\t*\t*\t0\t0\tACCT\tABCD\n");
    b.pos_0based = 9;
    assert(sam(r2, b, &a, false) == "q\t133\t*\t0\t0\t*\tc1\t1\t0\tTATG\t1234\n");
    b.pos_0based = 0;
    b.contig_id = 1;
    assert(sam(r1, a, &b, true) == "q\t97\tc1\t1\t55\t4M\tc2\t1\t0\tACCT\tABCD\tAS:i:6\tNM:i:1\n");
    b.contig_id = 2;
    assert(sam(r2, b, nullptr, false) == "q\t4\t*\t0\t0\t*\t*\t0\t0\tTATG\t1234\n");
    a.cigar = {make_cigar(1, CIGAR_M), make_cigar(1, CIGAR_I), make_cigar(1, CIGAR_EQ),
               make_cigar(1, CIGAR_D), make_cigar(1, CIGAR_M)};
    int32_t len, nm;
    assert(replay_cigar_nm("N", 0, "N", {make_cigar(1, CIGAR_M)}, len, nm) && nm == 1);
    assert(replay_cigar_nm(ref.contig_view(0), 0, r1.seq, a.cigar, len, nm) && len == 4 && nm == 2);
    assert(sam(r1, a, nullptr, true) == "q\t0\tc1\t1\t55\t1M1I1=1D1M\t*\t0\t0\tACCT\tABCD\tAS:i:6\tNM:i:2\n");
    a.cigar = {make_cigar(2, CIGAR_M), make_cigar(1, CIGAR_S), make_cigar(1, CIGAR_M)};
    assert(!replay_cigar_nm(ref.contig_view(0), 0, r1.seq, a.cigar, len, nm));
    assert(sam(r1, a, nullptr, false) == "q\t4\t*\t0\t0\t*\t*\t0\t0\tACCT\tABCD\n");
}

constexpr int flank = 250;

Reference repeat_reference() {
    const std::string seq = dna(2000);
    const std::string repeat = seq.substr(0, 1500);
    return {{{"copy0", 0, 1750}, {"copy1", 1751, 1750}},
            seq.substr(1500, flank) + repeat + "N" + seq.substr(1750) + repeat};
}

char alternate(char base) {
    return "CGTA"[base_to_2bit(base)];
}

Alignment placement(int cid, int pos, int len, bool rev = false) {
    Alignment a;
    a.contig_id = cid;
    a.pos_0based = pos;
    a.ref_len = len;
    a.is_rev = rev;
    a.is_mapped = true;
    a.cigar = {make_cigar(len, CIGAR_M)};
    return a;
}

std::string resolve_pairs(const Reference& ref, int threads, bool variants) {
    const auto cfg = default_config(Tech::Illumina);
    DonorEvidence evidence(ref.total_len());
    std::string donor(ref.contig_view(1));
    if (variants) {
        donor[flank + 25] = alternate(donor[flank + 25]); // low quality in the anchor
        donor[flank + 45] = alternate(donor[flank + 45]);
        donor[flank + 620] = alternate(donor[flank + 620]);
        FastqRead anchor{"flank", {}, std::string(150, '!')};
        revcomp_into(donor.substr(flank - 75, 150), anchor.seq);
        anchor.qual[149 - 120] = '5';
        Alignment a = placement(1, flank - 75, 150, true);
        a.mapq = 20;
        evidence.add_alignment(ref, anchor, a);
    } else {
        // Deep coverage on just one copy must never break a perfect reference tie.
        for (int i = 0; i < 8; ++i)
            evidence.add_alignment(ref, {"ref", donor, {}}, placement(1, 0, 1750));
    }

    std::vector<AmbigPairRecord> pairs;
    ThreadScratch scratch;
    // Interior first. Only the first fragment overlaps the flank SNP. Its reverse
    // mate passes an insertion to the next fragment, which passes a deletion and SNP.
    for (int hop = 2; hop >= 0; --hop) {
        AmbigPairRecord rec;
        auto mate = [&](int fragment, bool reverse) {
            const int start = flank + 260 * fragment;
            std::string seq = donor.substr(start, 150);
            if (variants && fragment == 1) {
                seq.insert(60, {alternate(seq[60]), alternate(seq[59])});
            } else if (variants && fragment == 2) {
                seq.erase(60, 1);
            }
            FastqRead read{"hop" + std::to_string(hop), seq, std::string(seq.size(), 'I')};
            if (reverse) revcomp_into(seq, read.seq);
            return read;
        };
        rec.r1 = mate(hop, false);
        rec.r2 = mate(hop + 1, true);
        for (int cid : {0, 1}) {
            const int start = flank + 260 * hop;
            rec.ties.push_back({{cid, start, 280, false, rec.r1.seq.size() == 150},
                                {cid, start + 260, 280, true, rec.r2.seq.size() == 150},
                                560, true});
        }
        emit_short_pair_at(ref, rec.r1, rec.r2, rec.ties[0], {}, cfg, 0, 0,
                           rec.init1, rec.init2, scratch);
        assert(rec.init1.is_mapped && rec.init2.is_mapped);
        assert(rec.init1.contig_id == 0 && rec.init2.contig_id == 0);
        // A duplicate at the winning locus must not act as a rival.
        rec.ties.push_back(rec.ties[1]);
        pairs.insert(pairs.end(), 65, rec);
    }
    evidence.resolve_short_pairs(ref, {}, cfg, pairs, threads);
    std::string sam, line;
    // One observation of the flank SNP, then repeated indel support, then
    // repeated support for both the deletion and SNP.
    for (const auto& rec : pairs) {
        const int hop = rec.r1.name.back() - '0';
        assert(rec.init1.contig_id == int(variants) && rec.init2.contig_id == int(variants));
        assert(rec.init1.pos_0based == flank + 260 * hop);
        assert(rec.init2.pos_0based == flank + 260 * (hop + 1));
        if (variants) {
            assert(rec.init1.mapq >= 12 && rec.init1.mapq == rec.init2.mapq);
            if (hop == 2) assert(rec.init1.mapq >= 30);
        } else {
            assert(rec.init1.mapq == 0 && rec.init2.mapq == 0);
        }
        assert(!rec.init1.is_rev && rec.init2.is_rev);
        format_sam_record(ref, rec.r1, rec.init1, &rec.init2, true, true, line, scratch.rc1);
        sam += line;
        format_sam_record(ref, rec.r2, rec.init2, &rec.init1, true, false, line, scratch.rc2);
        sam += line;
    }
    return sam;
}

std::string resolve_long(const Reference& ref, const MinimizerIndex& index, int threads,
                         bool variants) {
    DonorEvidence evidence(ref.total_len());
    std::string donor(ref.contig_view(1));
    if (variants) {
        for (int pos : {20, 40, 60, 80, 100, 120, 140, 160, 380, 420, 460, 500, 740, 780, 820})
            donor[flank + pos] = alternate(donor[flank + pos]);
        Alignment anchor = placement(1, 0, flank + 180);
        anchor.mapq = 20;
        for (int rep = 0; rep < 2; ++rep) {
            evidence.add_alignment(ref, {"flank", donor.substr(0, anchor.ref_len),
                                         std::string(anchor.ref_len, '!')}, anchor, true);
        }
    } else {
        for (int i = 0; i < 8; ++i)
            evidence.add_alignment(ref, {"ref", donor, {}}, placement(1, 0, 1750), true);
    }
    std::vector<AmbigLongRecord> reads;
    for (int hop = 2; hop >= 0; --hop) {
        const int start = flank + 350 * hop;
        AmbigLongRecord rec;
        rec.read = {"long" + std::to_string(hop), donor.substr(start, 540), std::string(540, '!')};
        if (hop == 1) revcomp_into(donor.substr(start, 540), rec.read.seq);
        rec.init = placement(0, start, 540, hop == 1);
        for (int cid : {0, 1}) rec.ties.push_back({cid, start, 400, hop == 1, false});
        reads.insert(reads.end(), 65, rec);
    }
    evidence.resolve_long_reads(ref, index, default_config(Tech::ONT), reads, threads);
    std::string sam, line, rc;
    for (const auto& rec : reads) {
        const int hop = rec.read.name.back() - '0';
        assert(rec.init.contig_id == int(variants) && rec.init.pos_0based == flank + 350 * hop);
        if (variants) assert(rec.init.mapq >= 15);
        else assert(rec.init.mapq == 0);
        assert(rec.init.is_rev == (hop == 1));
        format_sam_record(ref, rec.read, rec.init, nullptr, false, false, line, rc);
        sam += line;
    }
    return sam;
}

AmbigPairRecord repeat_pair(std::string_view donor, int start, int copies = 2) {
    AmbigPairRecord rec;
    rec.r1 = {"pair", std::string(donor.substr(start, 100)), {}};
    rec.r2.name = rec.r1.name;
    revcomp_into(donor.substr(start + 250, 100), rec.r2.seq);
    rec.init1 = placement(0, start, 100);
    rec.init2 = placement(0, start + 250, 100, true);
    for (int cid = 0; cid < copies; ++cid) {
        rec.ties.push_back({{cid, start, 190, false, true},
                            {cid, start + 250, 190, true, true}, 380, true});
    }
    return rec;
}

void test_long_repeat() {
    constexpr int hops = 100;
    constexpr int length = 250 * hops + 100;
    std::string donor = dna(length);
    const Reference ref{{{"a", 0, length}, {"b", length + 1, length}}, donor + "N" + donor};
    for (int start = 0; start < length; start += 250) {
        donor[start + 30] = alternate(donor[start + 30]);
        donor[start + 60] = alternate(donor[start + 60]);
    }
    DonorEvidence evidence(ref.total_len());
    evidence.add_alignment(ref, {"seed", donor.substr(0, 100), {}}, placement(1, 0, 100));
    // Each reverse mate seeds just the next forward mate, in reverse input order.
    std::vector<AmbigPairRecord> pairs;
    for (int i = hops - 1; i >= 0; --i) pairs.push_back(repeat_pair(donor, 250 * i));
    evidence.resolve_short_pairs(ref, {}, default_config(Tech::Illumina), pairs, 8);
    for (const auto& rec : pairs) {
        assert(rec.init1.contig_id == 1 && rec.init2.contig_id == 1);
        assert(rec.init1.mapq > 0 && rec.init2.mapq == rec.init1.mapq);
    }
}

void test_feedback_priority(const Reference& ref) {
    std::string donor(ref.contig_view(1));
    for (int pos : {20, 260, 280, 520, 540, 560, 780, 1020})
        donor[flank + pos] = alternate(donor[flank + pos]);
    DonorEvidence evidence(ref.total_len());
    evidence.add_alignment(ref, {"left", donor.substr(flank, 100), {}}, placement(0, flank, 100));
    evidence.add_alignment(ref, {"right", donor.substr(flank + 1000, 100), {}},
                           placement(1, flank + 1000, 100));
    // Both ends advance on a single SNP. The two-SNP left bridge must then
    // take priority over the single SNP on the right of the middle pair.
    std::vector<AmbigPairRecord> pairs;
    for (int pos : {500, 750, 250, 0}) pairs.push_back(repeat_pair(donor, flank + pos));
    evidence.resolve_short_pairs(ref, {}, default_config(Tech::Illumina), pairs, 8);
    assert(pairs[1].init1.contig_id == 1 && pairs[2].init1.contig_id == 0);
    assert(pairs[0].init1.contig_id == 0 && pairs[0].init1.mapq > 0);
}

void test_sparse_alleles(const Reference& ref) {
    std::string donor(ref.contig_view(1));
    for (int pos : {20, 50, 80, 300}) donor[flank + pos] = alternate(donor[flank + pos]);
    auto seed = donor.substr(flank, 100);
    seed[50] = ref.contig_view(1)[flank + 50];
    for (int depth : {1, 2, 12}) {
        DonorEvidence evidence(ref.total_len());
        for (int i = 0; i < depth; ++i)
            evidence.add_alignment(ref, {"seed", seed, {}}, placement(1, flank, 100));
        // Two flanking SNPs link the unseen allele at low depth. A strong
        // contradiction must keep the next pair out of the evidence.
        std::vector<AmbigPairRecord> pairs{repeat_pair(donor, flank),
                                           repeat_pair(donor, flank + 250)};
        evidence.resolve_short_pairs(ref, {}, default_config(Tech::Illumina), pairs, 1);
        assert(pairs[0].init1.contig_id == 1);
        assert(pairs[1].init1.contig_id == (depth == 12 ? 0 : 1));
    }
}

void test_copy_collisions() {
    constexpr int copies = 20;
    std::string donor = dna(600);
    Reference ref;
    for (int cid = 0; cid < copies; ++cid) {
        ref.contigs.push_back({std::to_string(cid), ref.concat.size(), 600});
        ref.concat += donor + "N";
    }
    for (int pos : {15, 270, 290, 310, 330}) donor[pos] = alternate(donor[pos]);
    const auto cfg = default_config(Tech::Illumina);
    for (auto [depth, len, spread] : {std::array{1, 100, 8}, std::array{2, 39, 8},
                                      std::array{2, 100, 0}, std::array{2, 40, 8}}) {
        DonorEvidence evidence(ref.total_len());
        // Even repeated observations of one shared SNP must not transfer
        // the other mate's four SNPs across 20 indistinguishable copies.
        for (int i = 0; i < depth; ++i)
            evidence.add_alignment(ref, {"seed", donor.substr(0, len), {}}, placement(1, 0, len));
        std::vector<AmbigPairRecord> pairs{repeat_pair(donor, 0, copies),
                                           repeat_pair(donor, 250, copies),
                                           repeat_pair(donor, 250, copies)};
        pairs[0].ties.back().pair_score -= spread;
        pairs[2].ties[0].pair_score += 8;
        evidence.resolve_short_pairs(ref, {}, cfg, pairs, 8);
        const bool propagated = depth == 2 && len >= 40 && spread > 0;
        assert(pairs[1].init1.contig_id == int(propagated));
        assert((pairs[1].init2.mapq > 0) == propagated);
        assert(pairs[1].init1.mapq < 30);
        // Even four matching SNPs must not erase a clear raw alignment lead.
        assert(pairs[2].init1.contig_id == 0 && pairs[2].init2.contig_id == 0);
        assert(pairs[2].init1.mapq == 0);
    }

    // Three common alleles, including the reference, are not a useful SNP anchor.
    DonorEvidence collapsed(ref.total_len());
    std::string seed = donor.substr(0, 100);
    seed[15] = ref.concat[15];
    for (int allele = 0; allele < 3; ++allele) {
        for (int i = 0; i < 2; ++i)
            collapsed.add_alignment(ref, {"mix", seed, {}}, placement(1, 0, 100));
        seed[15] = alternate(seed[15]);
    }
    std::vector<AmbigPairRecord> mixed{repeat_pair(donor, 0, copies)};
    collapsed.resolve_short_pairs(ref, {}, cfg, mixed, 1);
    assert(mixed[0].init1.contig_id == 0 && mixed[0].init1.mapq == 0);
}

void test_homozygous_exclusion(const Reference& ref) {
    const auto cfg = default_config(Tech::Illumina);
    std::string donor(ref.contig_view(1));
    donor[flank + 300] = alternate(donor[flank + 300]);
    std::string alt = donor.substr(flank, 100);
    alt[20] = alternate(alt[20]);
    for (int depth : {5, 6}) {
        for (int covered : {0, 49, 50}) {
            DonorEvidence evidence(ref.total_len());
            for (int i = 0; i < depth; ++i)
                evidence.add_alignment(ref, {"alt", alt, {}}, placement(0, flank, 100));
            if (covered)
                evidence.add_alignment(ref, {"ref", donor.substr(flank, covered), {}},
                                       placement(1, flank, covered));
            std::vector<AmbigPairRecord> pairs{repeat_pair(donor, flank),
                                               repeat_pair(donor, flank + 250)};
            evidence.resolve_short_pairs(ref, {}, cfg, pairs, 1);
            // The read-only tie-break can choose B in all cases. Only a covered
            // B with strong exclusion of A can seed the next fragment.
            assert(pairs[0].init1.contig_id == 1 && pairs[0].init1.mapq == 8);
            const bool propagated = depth == 6 && covered == 50;
            assert(pairs[1].init1.contig_id == int(propagated));
            assert((pairs[1].init2.mapq > 0) == propagated);
        }
    }
}

void test_feedback_thresholds(const Reference& ref) {
    const auto cfg = default_config(Tech::Illumina);
    std::string donor(ref.contig_view(1));
    for (int p : {flank + 50, flank + 300}) donor[p] = alternate(donor[p]);
    auto pair = [&](int start, int deficit) {
        auto rec = repeat_pair(donor, start);
        rec.ties[1].pair_score -= deficit;
        return rec;
    };
    for (int margin : {4, 8, 9}) {
        DonorEvidence evidence(ref.total_len());
        evidence.add_alignment(ref, {"seed", donor.substr(flank, 100), {}}, placement(1, flank, 100));
        std::vector<AmbigPairRecord> first{pair(flank, 12 - margin)};
        evidence.resolve_short_pairs(ref, {}, cfg, first, 1);
        assert(first[0].init1.contig_id == 1 && first[0].init1.mapq >= margin);
        // Only the clean single-SNP lock (margin 9) seeds a later batch. The final
        // tie-break (margins 4 and 8) emits without writing back to evidence.
        std::vector<AmbigPairRecord> next{pair(flank + 250, 0)};
        evidence.resolve_short_pairs(ref, {}, cfg, next, 1);
        assert(next[0].init1.contig_id == (margin == 9 ? 1 : 0));
        assert((next[0].init1.mapq > 0) == (margin == 9));
    }

    // A positive runner-up donor score rules out Q30 even with a wide lead.
    DonorEvidence shared(ref.total_len());
    shared.add_alignment(ref, {"shared", donor.substr(flank, 100), {}}, placement(0, flank, 100));
    for (int p : {flank + 20, flank + 80}) donor[p] = alternate(donor[p]);
    for (int i = 0; i < 2; ++i)
        shared.add_alignment(ref, {"other", donor.substr(flank, 100), {}}, placement(1, flank, 100));
    std::vector<AmbigPairRecord> rival{pair(flank, 0)};
    shared.resolve_short_pairs(ref, {}, cfg, rival, 1);
    assert(rival[0].init1.contig_id == 1 && rival[0].init1.mapq >= 12 && rival[0].init1.mapq < 30);

    // A saturated non-reference lane still contradicts the reference read.
    DonorEvidence deep(ref.total_len());
    donor = ref.contig_view(1);
    donor[flank + 50] = alternate(donor[flank + 50]);
    for (int i = 0; i < 256; ++i)
        deep.add_alignment(ref, {"seed", donor.substr(flank, 100), {}}, placement(0, flank, 100));
    donor = ref.contig_view(1);
    std::vector<AmbigPairRecord> exact{pair(flank, 0)};
    deep.resolve_short_pairs(ref, {}, cfg, exact, 1);
    assert(exact[0].init1.contig_id == 1 && exact[0].init1.mapq == 8);

    // Reverse-strand insertions must survive both saturation and table growth.
    DonorEvidence gaps(ref.total_len());
    std::vector<AmbigPairRecord> inserted{pair(flank, 0)};
    auto& rec = inserted[0];
    auto& seq = rec.r1.seq;
    seq.insert(50, {alternate(seq[50]), alternate(seq[49])});
    for (auto& tie : rec.ties) tie.r1.ungapped = false;
    FastqRead anchor{"insertion", {}, std::string(seq.size(), '!')};
    revcomp_into(seq, anchor.seq);
    Alignment gap = placement(1, flank, 100, true);
    gap.cigar = {make_cigar(50, CIGAR_EQ), make_cigar(2, CIGAR_I), make_cigar(50, CIGAR_M)};
    rec.init1.cigar = gap.cigar;
    for (int i = 0; i < 65536; ++i) gaps.add_alignment(ref, anchor, gap);
    gap.cigar.front() = make_cigar(50, CIGAR_M);
    for (int i = 1; i <= 1000; ++i) {
        gap.pos_0based = flank + i;
        gaps.add_alignment(ref, anchor, gap);
    }
    gaps.resolve_short_pairs(ref, {}, cfg, inserted, 1);
    assert(rec.init1.contig_id == 1 && rec.init1.mapq >= 20 && rec.init1.mapq < 30);

    // Overlapping mates must count a shared fragment SNP once, not twice.
    DonorEvidence overlap(ref.total_len());
    const auto overlap_seq = [&](int off) {
        std::string s(ref.contig_view(1).substr(flank + off, 100));
        if (off <= 50 && 50 < off + 100) s[50 - off] = alternate(s[50 - off]);
        if (off <= 60 && 60 < off + 100) s[60 - off] = alternate(s[60 - off]);
        return s;
    };
    const std::string ov1 = overlap_seq(0), ov2 = overlap_seq(20);
    const Alignment a_ov1 = placement(1, flank, 100, false);
    const Alignment a_ov2 = placement(1, flank + 20, 100, false);
    overlap.add_alignment(ref, {"ov1", ov1, std::string(100, 'I')}, a_ov1);
    const uint64_t olo = ref.contigs[1].offset + flank;
    overlap.add_alignment(ref, {"ov2", ov2, std::string(100, 'I')}, a_ov2, false, olo, olo + 100);
    std::vector<AmbigPairRecord> ov_pair(1);
    auto& ovr = ov_pair[0];
    ovr.r1 = {"qov", ov1, std::string(100, 'I')};
    ovr.r2 = {"qov", ov2, std::string(100, 'I')};
    ovr.init1 = placement(0, flank, 100, false);
    ovr.init2 = placement(0, flank + 20, 100, false);
    for (int cid : {0, 1})
        ovr.ties.push_back({{cid, flank, 200, false, true}, {cid, flank + 20, 200, false, true}, 400, true});
    overlap.resolve_short_pairs(ref, {}, cfg, ov_pair, 1);
    // With two SNPs observed once (alt=1), MAPQ must stay below Q30 (strong_pos_hits == 0).
    assert(ovr.init1.contig_id == 1 && ovr.init1.mapq >= 20 && ovr.init1.mapq < 30);

    // A uniquely anchored mate (init MAPQ 60) must keep its MAPQ when its locus is unchanged.
    DonorEvidence keep_mq(ref.total_len());
    const std::string km1 = overlap_seq(0);
    keep_mq.add_alignment(ref, {"k", km1, std::string(100, 'I')}, placement(1, flank, 100, false));
    std::vector<AmbigPairRecord> km_pair(1);
    auto& kmr = km_pair[0];
    kmr.r1 = {"qkm", km1, std::string(100, 'I')};
    kmr.r2 = {"qkm", std::string(ref.contig_view(1).substr(flank + 220, 100)), std::string(100, 'I')};
    kmr.init1 = placement(1, flank, 100, false);
    kmr.init1.mapq = 60;
    kmr.init2 = placement(0, flank + 220, 100, false);
    kmr.init2.mapq = 0;
    kmr.ties.push_back({{1, flank, 200, false, true}, {0, flank + 220, 200, false, true}, 400, false});
    kmr.ties.push_back({{1, flank, 200, false, true}, {1, flank + 220, 200, false, true}, 400, true});
    keep_mq.resolve_short_pairs(ref, {}, cfg, km_pair, 1);
    assert(kmr.init1.contig_id == 1 && kmr.init1.mapq == 60);

    // Noisy 30x long-read coverage on one copy with zero donor variants must not bias resolution.
    DonorEvidence noisy(ref.total_len());
    const std::string clean(ref.contig_view(1));
    uint64_t rng = 0x123456789abcdefULL;
    auto mutate_noise = [&](std::string s) {
        for (char& ch : s) {
            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
            if ((rng >> 48) % 1000 < 15) ch = alternate(ch);
        }
        return s;
    };
    for (int i = 0; i < 30; ++i) {
        noisy.add_alignment(ref, {"n", mutate_noise(clean), {}}, placement(1, 0, 1750), true);
    }
    const auto ont_idx = build_index(ref, default_config(Tech::ONT), 1);
    std::vector<AmbigLongRecord> noisy_reads;
    for (int i = 0; i < 20; ++i) {
        AmbigLongRecord lr;
        lr.read = {"nr" + std::to_string(i), mutate_noise(clean.substr(flank, 540)), std::string(540, '!')};
        lr.init = placement(0, flank, 540, false);
        for (int cid : {0, 1}) lr.ties.push_back({cid, flank, 400, false, false});
        noisy_reads.push_back(std::move(lr));
    }
    noisy.resolve_long_reads(ref, ont_idx, default_config(Tech::ONT), noisy_reads, 2);
    for (const auto& lr : noisy_reads) assert(lr.init.contig_id == 0 && lr.init.mapq == 0);
}

void test_resolver() {
    const auto ref = repeat_reference();
    const auto index = build_index(ref, default_config(Tech::ONT), 1);
    for (bool variants : {false, true}) {
        assert(resolve_pairs(ref, 1, variants) == resolve_pairs(ref, 8, variants));
        assert(resolve_long(ref, index, 1, variants) == resolve_long(ref, index, 8, variants));
    }
    test_feedback_thresholds(ref);
    test_long_repeat();
    test_feedback_priority(ref);
    test_sparse_alleles(ref);
    test_copy_collisions();
    test_homozygous_exclusion(ref);
}

void benchmark() {
    Reference ref{{{"synthetic", 0, 50000000}}, dna(50000000)};
    const auto before = std::chrono::steady_clock::now();
    const auto idx = build_index(ref, default_config(Tech::Illumina), 8);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - before).count();
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    size_t keys = 0;
    for (auto slot : idx.table) keys += slot.count != 0;
    assert(keys > 0 && keys <= idx.positions.size());
    std::printf("50 Mb, 8 threads, %.3f s, peak RSS %ld KiB, %zu keys, %zu occurrences, %zu slots\n",
                seconds, usage.ru_maxrss, keys, idx.positions.size(), idx.table.size());
}
}  // namespace

int main() {
    test_inputs();
    test_fastq();
    test_index();
    test_sam();
    test_resolver();
    benchmark();
    std::puts("Part 1 tests passed");
    return 0;
}
