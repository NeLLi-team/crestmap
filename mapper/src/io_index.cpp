#include "common.hpp"

#include <array>
#include <bit>
#include <charconv>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <filesystem>
#include <fstream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace crestmap {
namespace {
constexpr size_t buffer_size = 1 << 20;
constexpr std::string_view space = " \t\r\n\v\f";

void trim_cr(std::string& line) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
}

void uppercase(std::string& bases) {
    for (char& c : bases)
        if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
}
}  // namespace

Manifest load_manifest(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open manifest " + path);
    std::string header, row, extra;
    std::getline(input, header);
    std::getline(input, row);
    trim_cr(header);
    trim_cr(row);
    if (header != "sample\ttech\tfiles" || row.empty() || std::getline(input, extra) || input.bad())
        throw std::runtime_error("Expected manifest header and one sample row");
    const size_t a = row.find('\t');
    const size_t b = row.find('\t', a + 1);
    if (!a || a == row.npos || b == row.npos || row.find('\t', b + 1) != row.npos ||
        row.find('\0') != row.npos)
        throw std::runtime_error("Invalid manifest fields");

    Manifest m;
    m.sample = row.substr(0, a);
    const auto tech = row.substr(a + 1, b - a - 1);
    if (tech == "illumina") m.tech = Tech::Illumina;
    else if (tech == "hifi") m.tech = Tech::HiFi;
    else if (tech == "ont") m.tech = Tech::ONT;
    else throw std::runtime_error("Unknown read technology");

    const auto dir = std::filesystem::absolute(path).parent_path();
    for (size_t i = b + 1;;) {
        const size_t comma = row.find(',', i);
        const auto file = row.substr(i, comma - i);
        if (file.empty()) throw std::runtime_error("Empty read path in manifest");
        m.files.push_back((dir / file).lexically_normal().string());
        if (comma == row.npos) break;
        i = comma + 1;
    }
    if (m.files.size() != (m.tech == Tech::Illumina ? 2u : 1u))
        throw std::runtime_error("Incorrect number of read files for " + tech);
    return m;
}

Reference load_reference(const std::string& path) {
    auto buffer = std::make_unique_for_overwrite<char[]>(buffer_size);
    std::ifstream input;
    input.rdbuf()->pubsetbuf(buffer.get(), buffer_size);
    input.open(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open reference " + path);
    Reference ref;
    std::error_code ec;
    const auto size = std::filesystem::file_size(path, ec);
    if (!ec) ref.concat.reserve(size);
    auto finish_contig = [&] {
        auto& c = ref.contigs.back();
        const size_t length = ref.concat.size() - c.offset;
        if (!length || length > INT32_MAX) throw std::runtime_error("Invalid FASTA contig length");
        c.length = static_cast<uint32_t>(length);
    };
    std::string line;
    while (std::getline(input, line)) {
        trim_cr(line);
        if (line.empty()) continue;
        if (line.front() == '>') {
            const size_t i = line.find_first_not_of(space, 1);
            if (i == line.npos) throw std::runtime_error("Missing FASTA contig name");
            if (!ref.contigs.empty()) {
                finish_contig();
                ref.concat += 'N';
            }
            ref.contigs.push_back({line.substr(i, line.find_first_of(space, i) - i), ref.concat.size(), 0});
        } else {
            if (ref.contigs.empty()) throw std::runtime_error("FASTA sequence before header");
            if (line.find(' ') != line.npos || line.find('\t') != line.npos)
                std::erase_if(line, [](char c) { return c == ' ' || c == '\t'; });
            ref.concat += line;
        }
    }
    if (input.bad() || ref.contigs.empty()) throw std::runtime_error("Cannot read FASTA sequence");
    finish_contig();
    uppercase(ref.concat);
    return ref;
}

namespace {
constexpr size_t bucket_count = 256;
constexpr size_t chunk_size = 1 << 18;

struct Run {
    uint64_t hash, occ, step;
    size_t extra;
};
using Runs = std::unordered_map<uint64_t, std::vector<Run>>;

// A long arithmetic progression of equal hashes can otherwise fill both
// partition buffers before the occurrence cap takes effect. Leave cap entries
// in place for the final samples and describe the tail at the last one.
size_t compress_runs(std::vector<Minimizer>& mins, size_t lo, size_t hi, uint64_t offset,
                     size_t cap, std::vector<Run>& runs) {
    const size_t threshold = std::max<size_t>(cap, 256);
    auto occ = [&](size_t i) { return pack_ref_occ(offset + mins[i].pos, mins[i].is_rev); };
    size_t src = lo, dest = lo;
    for (size_t i = lo; i + threshold < hi;) {
        if (mins[i].hash != mins[i + threshold].hash) {
            i += threshold;
            continue;
        }
        const uint64_t step = occ(i + 1) - occ(i);
        size_t j = i + 1;
        while (j < hi && mins[j].hash == mins[i].hash && occ(j) - occ(j - 1) == step) ++j;
        if (j - i > threshold) {
            runs.push_back({mins[i].hash, occ(i + cap - 1), step, j - i - cap});
            const size_t n = i + cap - src;
            if (src != dest) std::memmove(&mins[dest], &mins[src], n * sizeof(Minimizer));
            dest += n;
            src = j;
        }
        i = j;
    }
    if (dest != src && src < hi)
        std::memmove(&mins[dest], &mins[src], (hi - src) * sizeof(Minimizer));
    return dest + hi - src;
}

// Store only the low hash bits with each coordinate. The bucket supplies the
// other bits. For typical genomes each entry fits in one positions element.
template<class Hit>
constexpr unsigned half_bits = 4 * sizeof(Hit);

template<class Hit>
struct Chunk {
    std::string_view bases;
    uint64_t offset;
    uint32_t lo, hi;
    std::array<uint32_t, bucket_count + 1> bounds{};
    std::unique_ptr<Hit[]> hits;
    std::vector<Run> runs;
};

template<class Hit>
std::vector<Hit> partition(const Reference& ref, const MinimizerIndex& idx, int shift, int threads,
                           std::array<size_t, bucket_count + 1>& bounds, Runs& runs) {
    const int k = idx.k, w = idx.w;
    std::vector<Chunk<Hit>> chunks;
    for (const auto& c : ref.contigs) {
        if (c.length < static_cast<unsigned>(k)) continue;
        const std::string_view bases(ref.concat.data() + c.offset, c.length);
        for (size_t i = 0; i < bases.size(); i += chunk_size) {
            // Own k-mer coordinates [i,j). Include all windows that can elect
            // them on either side. Any partial window at an artificial right
            // edge can only elect a coordinate >= j.
            const size_t j = std::min(i + chunk_size, bases.size());
            const size_t left = i - std::min(i, size_t(w - 1));
            const size_t right = std::min(bases.size(), j + k + w - 2);
            chunks.push_back({bases.substr(left, right - left), c.offset + left,
                              uint32_t(i - left), uint32_t(j - left), {}, {}, {}});
        }
    }
    #pragma omp parallel num_threads(threads)
    {
        std::vector<Minimizer> mins;
        #pragma omp for schedule(dynamic, 1)
        for (auto& chunk : chunks) {
            extract_minimizers(chunk.bases, k, w, mins);
            size_t a = 0, b = mins.size();
            while (a < b && mins[a].pos < chunk.lo) ++a;
            while (b > a && mins[b - 1].pos >= chunk.hi) --b;
            if (a == b) continue;
            b = compress_runs(mins, a, b, chunk.offset, idx.max_indexed_occ, chunk.runs);
            for (size_t i = a; i < b; ++i) ++chunk.bounds[1 + (mins[i].hash >> shift)];
            std::partial_sum(chunk.bounds.begin(), chunk.bounds.end(), chunk.bounds.begin());
            auto cursor = chunk.bounds;
            chunk.hits = std::make_unique_for_overwrite<Hit[]>(b - a);
            for (size_t i = a; i < b; ++i) {
                const auto& m = mins[i];
                const auto occ = pack_ref_occ(chunk.offset + m.pos, m.is_rev);
                chunk.hits[cursor[m.hash >> shift]++] = (Hit(m.hash) << half_bits<Hit>) | occ;
            }
        }
    }
    for (const auto& c : chunks) {
        for (size_t i = 1; i <= bucket_count; ++i) bounds[i] += c.bounds[i];
        for (const auto& run : c.runs) runs[run.hash].push_back(run);
    }
    std::vector<Hit> hits(bounds.back());
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t i = 0; i < bucket_count; ++i) {
        size_t dest = bounds[i];
        for (const auto& c : chunks) {
            const size_t length = c.bounds[i + 1] - c.bounds[i];
            if (length) {
                std::copy_n(c.hits.get() + c.bounds[i], length, hits.data() + dest);
                dest += length;
            }
        }
    }
    return hits;
}

template<class Hit>
void sample_hits(Hit* out, const Hit* data, size_t n, size_t cap, uint64_t key, const Runs& runs) {
    const auto found = runs.find(key);
    if (found == runs.end()) {
        for (size_t p = 0; p < cap; ++p)
            out[p] = data[cap == 1 ? 0 : p * (n - 1) / (cap - 1)];
        return;
    }
    const auto& spans = found->second;
    size_t total = n;
    for (const auto& span : spans) total += span.extra;
    size_t rank = 0, next = 0, p = 0;
    for (size_t i = 0; i < n && p < cap; ++i) {
        const Hit hit = data[i];
        const uint64_t occ = sizeof(Hit) == 8 ? uint32_t(hit) : uint64_t(hit);
        size_t count = 1;
        uint64_t step = 0;
        if (next < spans.size() && spans[next].occ == occ) {
            count += spans[next].extra;
            step = spans[next++].step;
        }
        while (p < cap) {
            const size_t target = cap == 1 ? 0 : p * (total - 1) / (cap - 1);
            if (target >= rank + count) break;
            out[p++] = hit + (target - rank) * step;
        }
        rank += count;
    }
}

// Input is already in coordinate order. Stable radix passes on the remaining
// hash bits give (hash, occurrence) order without sorting coordinates again.
template<class Hit>
void sort_bucket(Hit* data, size_t n, int bits, std::vector<Hit>& temp) {
    if (!bits || n < 2) return;
    if (n < 1024 || n > (1 << 21)) {
        if (!std::is_sorted(data, data + n)) std::sort(data, data + n);
        return;
    }
    temp.resize(n);
    Hit* src = data;
    Hit* dst = temp.data();
    for (int b = 0; b < bits; b += 10) {
        std::array<uint32_t, 1024> freq{};
        const auto digit = [b](Hit h) { return unsigned(h >> (half_bits<Hit> + b)) & 1023; };
        for (size_t i = 0; i < n; ++i) ++freq[digit(src[i])];
        if (freq[digit(src[0])] == n) continue;
        std::exclusive_scan(freq.begin(), freq.end(), freq.begin(), 0u);
        for (size_t i = 0; i < n; ++i) dst[freq[digit(src[i])]++] = src[i];
        std::swap(src, dst);
    }
    if (src != data) std::copy_n(src, n, data);
}

template<class Hit>
void fill_index(MinimizerIndex& idx, const Reference& ref, int threads) {
    const int shift = std::max(2 * idx.k - 8, 0);
    std::array<size_t, bucket_count + 1> bounds{};
    Runs runs;
    auto hits = partition<Hit>(ref, idx, shift, threads, bounds, runs);
    auto suffix = [](Hit h) { return uint64_t(h >> half_bits<Hit>); };
    std::array<size_t, bucket_count> kept{};
    size_t keys = 0;
    #pragma omp parallel num_threads(threads) reduction(+:keys)
    {
        std::vector<Hit> temp;
        #pragma omp for schedule(dynamic, 1)
        for (size_t bucket = 0; bucket < bucket_count; ++bucket) {
            size_t i = bounds[bucket], end = bounds[bucket + 1], dest = i;
            if (i == end) continue;
            sort_bucket(hits.data() + i, end - i, shift, temp);
            while (i < end) {
                size_t j = i + 1;
                while (j < end && suffix(hits[j]) == suffix(hits[i])) ++j;
                ++keys;
                const size_t cap = idx.max_indexed_occ;
                if (j - i < cap) {
                    if (dest != i) std::memmove(&hits[dest], &hits[i], (j - i) * sizeof(Hit));
                    dest += j - i;
                } else {
                    const uint64_t key = (uint64_t(bucket) << shift) | suffix(hits[i]);
                    sample_hits(&hits[dest], &hits[i], j - i, cap, key, runs);
                    dest += cap;
                }
                i = j;
            }
            kept[bucket] = dest - bounds[bucket];
        }
    }
    size_t total = 0;
    for (size_t b = 0; b < bucket_count; ++b) {
        if (kept[b] && total != bounds[b])
            std::memmove(&hits[total], &hits[bounds[b]], kept[b] * sizeof(Hit));
        bounds[b] = total;
        total += kept[b];
    }
    bounds.back() = total;
    if (total > UINT32_MAX) throw std::runtime_error("Too many indexed positions");
    hits.resize(total);
    if (hits.capacity() > total + (1 << 20)) hits.shrink_to_fit();
    if constexpr (sizeof(Hit) > 8) idx.positions.resize(total);
    idx.table.resize(std::bit_ceil((keys * 20 + 10) / 11));
    idx.table_mask = idx.table.size() - 1;

    // Fixed insertion order also makes linear-probe collisions reproducible.
    // Prefetch independent probe chains before touching their first slots.
    for (size_t b = 0; b < bucket_count; ++b) {
        const auto key = [&](size_t i) { return (uint64_t(b) << shift) | suffix(hits[i]); };
        const auto home = [&](uint64_t h) { return (h ^ (h >> 32)) & idx.table_mask; };
        const size_t end = bounds[b + 1];
        for (size_t i = bounds[b]; i < end;) {
            if (i + 32 < end) __builtin_prefetch(&idx.table[home(key(i + 32))], 1);
            const uint64_t h = key(i);
            const size_t first = i;
            do {
                if constexpr (sizeof(Hit) == 8) hits[i] = uint32_t(hits[i]);
                else idx.positions[i] = uint64_t(hits[i]);
                ++i;
            } while (i < end && key(i) == h);
            size_t slot = home(h);
            while (idx.table[slot].count) slot = (slot + 1) & idx.table_mask;
            idx.table[slot] = {h, uint32_t(first), uint32_t(i - first)};
        }
    }
    if constexpr (sizeof(Hit) == 8) idx.positions = std::move(hits);
}
}  // namespace

MinimizerIndex build_index(const Reference& ref, const MapConfig& cfg, int threads) {
    if (cfg.k < 1 || cfg.k > 31 || threads < 1) throw std::invalid_argument("Invalid index parameters");
    MinimizerIndex idx;
    idx.k = cfg.k;
    idx.w = std::max(cfg.w, 1);
    idx.mask = (uint64_t{1} << (2 * idx.k)) - 1;
    idx.max_indexed_occ = cfg.rescue_occ == UINT32_MAX ? UINT32_MAX : cfg.rescue_occ + 1;
    idx.high_freq_cut = cfg.max_occ;
    if (idx.k <= 20 && ref.total_len() <= (uint64_t{1} << 31))
        fill_index<uint64_t>(idx, ref, threads);
    else
        fill_index<__uint128_t>(idx, ref, threads);
    return idx;
}

namespace {
struct gzFile_s;
using GzFile = gzFile_s*;

struct Zlib {
    void* lib = dlopen("libz.so.1", RTLD_NOW | RTLD_LOCAL);
    template<class Fn>
    Fn symbol(const char* name) const {
        return lib ? reinterpret_cast<Fn>(dlsym(lib, name)) : nullptr;
    }
    GzFile (*open)(const char*, const char*) = symbol<decltype(open)>("gzopen");
    int (*buffer)(GzFile, unsigned) = symbol<decltype(buffer)>("gzbuffer");
    int (*read)(GzFile, void*, unsigned) = symbol<decltype(read)>("gzread");
    int (*close)(GzFile) = symbol<decltype(close)>("gzclose");
    const char* (*error)(GzFile, int*) = symbol<decltype(error)>("gzerror");

    bool available() const { return open && buffer && read && close && error; }
    ~Zlib() { if (lib) dlclose(lib); }
};

const Zlib& zlib() {
    static const Zlib api;
    return api;
}

// Streaming gzip reader for hosts without libz. Only the sliding window,
// the current codes and an unfinished copy survive an output buffer refill.
class Inflater {
    [[noreturn]] static void invalid() { throw std::runtime_error("Invalid or truncated gzip stream"); }

    FILE* file;
    uint32_t pending = 0;
    unsigned available = 0;
    uint32_t checksum = 0;
    uint64_t produced = 0;
    std::array<uint8_t, 32768> window;
    unsigned remaining = 0, distance = 0;
    bool need_header = true, final_block = false, coded = false;

    unsigned bits(unsigned n) {
        while (available < n) {
            const int c = std::fgetc(file);
            if (c == EOF) invalid();
            pending |= unsigned(c) << available;
            available += 8;
        }
        const unsigned result = pending & ((1u << n) - 1);
        pending >>= n;
        available -= n;
        return result;
    }

    uint32_t word() {
        const uint32_t lo = bits(16);
        return lo | (bits(16) << 16);
    }

    static uint32_t update_crc(uint32_t crc, uint8_t byte) {
        static constexpr auto table = [] {
            std::array<uint32_t, 256> t{};
            for (unsigned i = 0; i < t.size(); ++i) {
                unsigned v = i;
                for (int j = 0; j < 8; ++j) v = (v >> 1) ^ ((v & 1) ? 0xedb88320u : 0);
                t[i] = v;
            }
            return t;
        }();
        return table[(crc ^ byte) & 255] ^ (crc >> 8);
    }

    bool header() {
        const int first = std::fgetc(file);
        if (first == EOF && !std::ferror(file)) return false;
        if (first != 0x1f) invalid();
        uint32_t crc = update_crc(UINT32_MAX, first);
        auto byte = [&] {
            const auto c = bits(8);
            crc = update_crc(crc, c);
            return c;
        };
        if (byte() != 0x8b || byte() != 8) invalid();
        const auto flags = byte();
        if (flags & 0xe0) invalid();
        for (int i = 0; i < 6; ++i) byte();
        if (flags & 4) {
            unsigned len = byte();
            len |= byte() << 8;
            while (len--) byte();
        }
        if (flags & 8) while (byte()) {}
        if (flags & 16) while (byte()) {}
        if ((flags & 2) && bits(16) != (~crc & 0xffff)) invalid();
        checksum = UINT32_MAX;
        produced = 0;
        need_header = final_block = false;
        return true;
    }

    // Canonical codes in increasing length, then increasing symbol order.
    struct Huffman {
        std::array<unsigned, 16> counts;
        std::array<uint16_t, 288> symbols;

        void build(const uint8_t* lengths, unsigned n, bool complete = false) {
            counts.fill(0);
            for (unsigned i = 0; i < n; ++i) ++counts[lengths[i]];
            std::array<unsigned, 16> offset{};
            int unused = 1;
            for (unsigned len = 1; len <= 15; ++len) {
                unused = 2 * unused - int(counts[len]);
                if (unused < 0) invalid();
                if (len < 15) offset[len + 1] = offset[len] + counts[len];
            }
            if (unused && (complete || counts[0] + counts[1] != n)) invalid();
            for (unsigned i = 0; i < n; ++i)
                if (lengths[i]) symbols[offset[lengths[i]]++] = i;
        }
    } literals, distances;

    unsigned decode(const Huffman& h) {
        unsigned code = 0, first = 0, base = 0;
        for (unsigned n = 1; n <= 15; ++n) {
            code = (code << 1) | bits(1);
            if (code < first + h.counts[n]) return h.symbols[base + code - first];
            base += h.counts[n];
            first = (first + h.counts[n]) << 1;
        }
        invalid();
    }

    void block() {
        final_block = bits(1);
        const unsigned type = bits(2);
        if (type == 3) invalid();
        if (type == 0) {
            bits(available);
            remaining = bits(16);
            if ((remaining ^ bits(16)) != 0xffff) invalid();
            distance = 0;
            return;
        }
        coded = true;
        std::array<uint8_t, 320> lengths{};
        if (type == 1) {
            std::fill_n(lengths.data(), 144, 8);
            std::fill_n(lengths.data() + 144, 112, 9);
            std::fill_n(lengths.data() + 256, 24, 7);
            std::fill_n(lengths.data() + 280, 8, 8);
            std::fill_n(lengths.data() + 288, 32, 5);
            literals.build(lengths.data(), 288);
            distances.build(lengths.data() + 288, 32);
            return;
        }
        const unsigned nl = bits(5) + 257;
        const unsigned nd = bits(5) + 1;
        const unsigned nc = bits(4) + 4;
        if (nl > 286) invalid();
        constexpr uint8_t order[] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
        for (unsigned i = 0; i < nc; ++i) lengths[order[i]] = bits(3);
        Huffman codes;
        codes.build(lengths.data(), 19, true);
        for (unsigned i = 0; i < nl + nd;) {
            const unsigned symbol = decode(codes);
            if (symbol < 16) {
                lengths[i++] = symbol;
            } else {
                if (symbol == 16 && !i) invalid();
                const uint8_t value = symbol == 16 ? lengths[i - 1] : 0;
                const unsigned count = symbol == 16 ? 3 + bits(2) :
                                       symbol == 17 ? 3 + bits(3) : 11 + bits(7);
                if (i + count > nl + nd) invalid();
                std::fill_n(lengths.data() + i, count, value);
                i += count;
            }
        }
        if (!lengths[256]) invalid();
        literals.build(lengths.data(), nl);
        distances.build(lengths.data() + nl, nd);
    }

    void match(unsigned symbol) {
        constexpr unsigned base[] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,
                                     35,43,51,59,67,83,99,115,131,163,195,227,258};
        if (symbol > 285) invalid();
        const unsigned i = symbol - 257;
        remaining = base[i] + bits(i < 8 || i == 28 ? 0 : i / 4 - 1);
        const unsigned d = decode(distances);
        if (d >= 30) invalid();
        if (d < 4) distance = d + 1;
        else {
            const unsigned extra = d / 2 - 1;
            distance = 1 + ((2 + (d & 1)) << extra) + bits(extra);
        }
        if (distance > produced) invalid();
    }

public:
    explicit Inflater(FILE* input) : file(input) {}

    size_t read(char* out, size_t capacity) {
        size_t n = 0;
        while (n < capacity) {
            unsigned c;
            if (remaining) {
                c = distance ? window[(produced - distance) & 32767] : bits(8);
                --remaining;
            } else if (coded) {
                c = decode(literals);
                if (c == 256) { coded = false; continue; }
                if (c > 256) { match(c); continue; }
            } else if (final_block) {
                bits(available);
                if (word() != ~checksum || word() != uint32_t(produced)) invalid();
                need_header = true;
                final_block = false;
                continue;
            } else {
                if (need_header && !header()) break;
                block();
                continue;
            }
            window[produced++ & 32767] = c;
            checksum = update_crc(checksum, c);
            out[n++] = char(c);
        }
        return n;
    }
};
}  // namespace

struct FastqReader::Impl {
    FILE* file = nullptr;
    GzFile gz = nullptr;
    std::unique_ptr<Inflater> inflater;
    std::unique_ptr<char[]> data = std::make_unique_for_overwrite<char[]>(buffer_size);
    size_t cursor = 0, end = 0;
    std::string line_buf;

    ~Impl() {
        if (file) std::fclose(file);
        if (gz) zlib().close(gz);
    }

    size_t refill() {
        if (gz) {
            const int n = zlib().read(gz, data.get(), buffer_size);
            if (n < int(buffer_size)) {
                int error = 0;
                zlib().error(gz, &error);
                if (n < 0 || error < 0) throw std::runtime_error("Cannot decode gzip FASTQ");
            }
            return size_t(n);
        }
        if (inflater) return inflater->read(data.get(), buffer_size);
        const size_t n = std::fread(data.get(), 1, buffer_size, file);
        if (std::ferror(file)) throw std::runtime_error("Cannot read FASTQ");
        return n;
    }

    bool line(std::string& out, bool append = false) {
        if (!append) out.clear();
        const size_t before = out.size();
        for (;;) {
            if (cursor == end) {
                cursor = 0;
                end = refill();
                if (!end) {
                    if (out.size() == before) return false;
                    break;
                }
            }
            const char* p = data.get() + cursor;
            const char* lf = static_cast<const char*>(std::memchr(p, '\n', end - cursor));
            const size_t length = lf ? size_t(lf - p) : end - cursor;
            out.append(p, length);
            cursor += length + (lf != nullptr);
            if (lf) break;
        }
        trim_cr(out);
        return true;
    }

    bool record(FastqRead& r) {
        if (!line(line_buf)) return false;
        if (line_buf.empty() || line_buf.front() != '@') throw std::runtime_error("Invalid FASTQ name");
        r.name.assign(line_buf, 1, line_buf.find_first_of(space) - 1);
        if (r.name.ends_with("/1") || r.name.ends_with("/2")) r.name.resize(r.name.size() - 2);
        if (r.name.empty() || !line(r.seq) || r.seq.empty()) throw std::runtime_error("Invalid FASTQ record");
        for (;;) {
            if (!line(line_buf)) throw std::runtime_error("Missing FASTQ separator");
            if (!line_buf.empty() && line_buf.front() == '+') break;
            r.seq += line_buf;
        }
        uppercase(r.seq);
        r.qual.clear();
        while (r.qual.size() < r.seq.size()) {
            if (!line(r.qual, true)) throw std::runtime_error("Truncated FASTQ quality line");
        }
        if (r.qual.size() != r.seq.size()) throw std::runtime_error("Invalid FASTQ quality length");
        return true;
    }
};

FastqReader::FastqReader() = default;
FastqReader::~FastqReader() { close(); }
FastqReader::FastqReader(FastqReader&& other) noexcept : impl_(std::exchange(other.impl_, nullptr)) {}
FastqReader& FastqReader::operator=(FastqReader&& other) noexcept {
    if (this != &other) {
        close();
        impl_ = std::exchange(other.impl_, nullptr);
    }
    return *this;
}

bool FastqReader::open(const std::string& path) {
    close();
    auto in = std::make_unique<Impl>();
    in->file = std::fopen(path.c_str(), "rb");
    if (!in->file) return false;
    const int a = std::fgetc(in->file);
    const int b = std::fgetc(in->file);
    if (std::ferror(in->file)) return false;
    if (a == 0x1f && b == 0x8b && zlib().available()) {
        std::fclose(std::exchange(in->file, nullptr));
        in->gz = zlib().open(path.c_str(), "rb");
        if (!in->gz || zlib().buffer(in->gz, buffer_size) != 0) return false;
    } else {
        if (b != EOF && std::ungetc(b, in->file) == EOF) return false;
        if (a != EOF && std::ungetc(a, in->file) == EOF) return false;
        if (a == 0x1f && b == 0x8b) in->inflater = std::make_unique<Inflater>(in->file);
    }
    impl_ = in.release();
    return true;
}

void FastqReader::close() { delete std::exchange(impl_, nullptr); }

size_t FastqReader::read_batch(std::vector<FastqRead>& batch, size_t max_reads) {
    size_t n = 0;
    if (impl_) {
        while (n < max_reads) {
            if (n == batch.size()) batch.emplace_back();
            if (!impl_->record(batch[n])) break;
            ++n;
        }
    }
    batch.resize(n);
    return n;
}

void format_sam_record(const Reference& ref, const FastqRead& read, const Alignment& aln,
                       const Alignment* mate_aln, bool is_paired, bool is_first,
                       std::string& buf, std::string& scratch_rc) {
    auto located = [&](const Alignment& a) {
        return a.is_mapped && a.contig_id >= 0 && size_t(a.contig_id) < ref.contigs.size() &&
               a.pos_0based >= 0 && uint32_t(a.pos_0based) < ref.contigs[a.contig_id].length;
    };
    bool mapped = located(aln);
    std::string_view seq = read.seq;
    int32_t ref_len = 0, nm = 0;
    if (mapped) {
        if (aln.is_rev) {
            revcomp_into(read.seq, scratch_rc);
            seq = scratch_rc;
        }
        mapped = replay_cigar_nm(ref.contig_view(aln.contig_id), aln.pos_0based,
                                 seq, aln.cigar, ref_len, nm);
        if (!mapped) seq = read.seq;
    }
    const bool reverse = mapped && aln.is_rev;
    const bool mate = is_paired && mate_aln && located(*mate_aln);
    const bool same = mapped && mate && aln.contig_id == mate_aln->contig_id;
    int flag = (mapped ? 0 : 4) | (reverse ? 16 : 0);
    if (is_paired) {
        flag |= 1 | (is_first ? 64 : 128);
        if (same && aln.proper_pair) flag |= 2;
        if (!mate) flag |= 8;
        else if (mate_aln->is_rev) flag |= 32;
    }
    int64_t tlen = 0;
    if (same) {
        const int64_t p = aln.pos_0based, q = mate_aln->pos_0based;
        int64_t mate_len = 0;
        for (const auto op : mate_aln->cigar) {
            const auto code = cigar_op(op);
            if (code == CIGAR_M || code == CIGAR_D || code == CIGAR_N ||
                code == CIGAR_EQ || code == CIGAR_X) mate_len += cigar_len(op);
        }
        if (mate_aln->cigar.empty()) mate_len = mate_aln->ref_len;
        tlen = std::max(p + ref_len, q + mate_len) - std::min(p, q);
        if (p > q || (p == q && !is_first)) tlen = -tlen;
    }

    auto number = [&](int64_t value) {
        char digits[24];
        const auto result = std::to_chars(digits, digits + sizeof(digits), value);
        buf.append(digits, result.ptr);
    };
    buf.clear();
    buf.reserve(read.name.size() + 2 * seq.size() + 96);
    buf += read.name;
    buf += '\t';
    number(flag);
    buf += '\t';
    if (mapped) {
        buf += ref.contigs[aln.contig_id].name;
        buf += '\t';
        number(int64_t(aln.pos_0based) + 1);
        buf += '\t';
        number(aln.mapq);
        buf += '\t';
        for (const auto op : aln.cigar) {
            number(cigar_len(op));
            buf += cigar_char(cigar_op(op));
        }
    } else {
        buf += "*\t0\t0\t*";
    }
    buf += '\t';
    if (!mate) buf += '*';
    else if (same) buf += '=';
    else buf += ref.contigs[mate_aln->contig_id].name;
    buf += '\t';
    number(mate ? int64_t(mate_aln->pos_0based) + 1 : 0);
    buf += '\t';
    number(tlen);
    buf += '\t';
    buf += seq.empty() ? "*" : seq;
    buf += '\t';
    if (read.qual.empty() || read.qual.size() != seq.size()) buf += '*';
    else if (reverse) buf.append(read.qual.rbegin(), read.qual.rend());
    else buf += read.qual;
    if (mapped) {
        buf += "\tAS:i:";
        number(aln.score);
        buf += "\tNM:i:";
        number(nm);
    }
    buf += '\n';
}

}  // namespace crestmap
