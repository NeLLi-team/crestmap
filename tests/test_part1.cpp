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

namespace crestmap {
// Exact matches on the first contig suffice for synthetic insert-size checks.
void align_short_single(const Reference& ref, const MinimizerIndex&, const FastqRead& read,
                        const MapConfig&, Alignment& out, ThreadScratch& scratch) {
    out.reset();
    const auto bases = ref.contig_view(0);
    size_t pos = bases.find(read.seq);
    if (pos == bases.npos) {
        revcomp_into(read.seq, scratch.rc1);
        pos = bases.find(scratch.rc1);
        if (pos == bases.npos) return;
        out.is_rev = true;
    }
    out.is_mapped = true;
    out.contig_id = 0;
    out.pos_0based = int32_t(pos);
    out.mapq = 20;
    out.ref_len = int32_t(read.seq.size());
    out.cigar.push_back(make_cigar(out.ref_len, CIGAR_M));
}

void align_short_pair(const Reference&, const MinimizerIndex&, const FastqRead&, const FastqRead&,
                      const InsertStats&, const MapConfig&, Alignment& a, Alignment& b, ThreadScratch&) {
    a.reset();
    b.reset();
}

void align_long_read(const Reference&, const MinimizerIndex&, const FastqRead&,
                     const MapConfig&, Alignment& out, ThreadScratch&) {
    out.reset();
}
}  // namespace crestmap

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
    benchmark();
    std::puts("Part 1 tests passed");
    return 0;
}
