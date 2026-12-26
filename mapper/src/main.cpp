#include "common.hpp"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <memory>
#include <omp.h>
#include <stdexcept>

namespace {
using namespace crestmap;

void write_sam(FILE* output, std::string_view text) {
    if (std::fwrite(text.data(), 1, text.size(), output) != text.size())
        throw std::runtime_error("Cannot write SAM output");
}

double median(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    return (values[(values.size() - 1) / 2] + values[values.size() / 2]) * 0.5;
}

InsertStats estimate_inserts(const Reference& ref, const MinimizerIndex& index,
                             const MapConfig& cfg, const std::vector<FastqRead>& left,
                             const std::vector<FastqRead>& right) {
    const size_t n = std::min<size_t>(left.size(), 8192);
    std::vector<double> spans(n);
    #pragma omp parallel
    {
        ThreadScratch scratch;
        Alignment a, b;
        #pragma omp for schedule(dynamic, 32)
        for (size_t i = 0; i < n; ++i) {
            a.reset();
            b.reset();
            align_short_single(ref, index, left[i], cfg, a, scratch);
            align_short_single(ref, index, right[i], cfg, b, scratch);
            if (!a.is_mapped || !b.is_mapped || a.mapq < 20 || b.mapq < 20 ||
                a.contig_id != b.contig_id || a.is_rev == b.is_rev) continue;
            const auto& f = a.is_rev ? b : a;
            const auto& r = a.is_rev ? a : b;
            if (f.pos_0based > r.pos_0based) continue;
            const int64_t span = std::max<int64_t>(f.ref_len,
                int64_t(r.pos_0based) + r.ref_len - f.pos_0based);
            if (span >= 50 && span <= 2500) spans[i] = double(span);
        }
    }
    std::erase(spans, 0.0);
    if (spans.size() < 100) return {};
    InsertStats stats;
    stats.mean = median(spans);
    for (double& span : spans) span = std::abs(span - stats.mean);
    stats.sd = std::max(1.0, 1.4826 * median(spans));
    stats.min_isize = std::max(0, int(std::floor(stats.mean - 4.5 * stats.sd)));
    stats.max_isize = std::min(3000, int(std::ceil(stats.mean + 4.5 * stats.sd)));
    stats.estimated = true;
    return stats;
}

// Validate both mates before either record reports its partner's coordinates.
// Replay only needs the query length here. The formatter scores oriented bases.
void check_mate(const Reference& ref, const FastqRead& read, Alignment& a) {
    if (!a.is_mapped) return;
    int32_t unused_nm;
    if (a.contig_id < 0 || size_t(a.contig_id) >= ref.contigs.size() ||
        !replay_cigar_nm(ref.contig_view(a.contig_id), a.pos_0based, read.seq,
                         a.cigar, a.ref_len, unused_nm))
        a.reset();
}

void map_pairs(const Reference& ref, const MinimizerIndex& index, const MapConfig& cfg,
               FastqReader& first, FastqReader& second, FILE* output) {
    constexpr size_t batch_size = 32768, chunk_size = 64;
    std::vector<FastqRead> left, right;
    left.reserve(batch_size);
    right.reserve(batch_size);
    std::vector<std::string> chunks;
    InsertStats stats;
    bool initial = true;
    for (;;) {
        const size_t n = first.read_batch(left, batch_size);
        if (second.read_batch(right, batch_size) != n)
            throw std::runtime_error("Paired FASTQ files have different read counts");
        if (!n) return;
        if (initial) {
            stats = estimate_inserts(ref, index, cfg, left, right);
            initial = false;
        }
        chunks.resize((n + chunk_size - 1) / chunk_size);
        #pragma omp parallel
        {
            ThreadScratch scratch;
            Alignment a, b;
            std::string line;
            #pragma omp for schedule(dynamic, 1)
            for (size_t j = 0; j < chunks.size(); ++j) {
                auto& chunk = chunks[j];
                chunk.clear();
                const size_t end = std::min(n, (j + 1) * chunk_size);
                for (size_t i = j * chunk_size; i < end; ++i) {
                    a.reset();
                    b.reset();
                    align_short_pair(ref, index, left[i], right[i], stats, cfg, a, b, scratch);
                    check_mate(ref, left[i], a);
                    check_mate(ref, right[i], b);
                    format_sam_record(ref, left[i], a, &b, true, true, line, scratch.rc1);
                    chunk += line;
                    format_sam_record(ref, right[i], b, &a, true, false, line, scratch.rc2);
                    chunk += line;
                }
            }
        }
        for (const auto& chunk : chunks) write_sam(output, chunk);
    }
}

void map_long(const Reference& ref, const MinimizerIndex& index, const MapConfig& cfg,
              FastqReader& input, FILE* output) {
    constexpr size_t batch_size = 2048;
    std::vector<FastqRead> reads;
    reads.reserve(batch_size);
    std::vector<std::string> lines;
    while (const size_t n = input.read_batch(reads, batch_size)) {
        lines.resize(n);
        #pragma omp parallel
        {
            ThreadScratch scratch;
            Alignment aln;
            #pragma omp for schedule(dynamic, 16)
            for (size_t i = 0; i < n; ++i) {
                aln.reset();
                align_long_read(ref, index, reads[i], cfg, aln, scratch);
                format_sam_record(ref, reads[i], aln, nullptr, false, false, lines[i], scratch.rc1);
            }
        }
        for (const auto& line : lines) write_sam(output, line);
    }
}
}  // namespace

int main(int argc, char** argv) {
    using namespace crestmap;
    if (argc != 5) {
        std::fprintf(stderr, "Usage: crestmap <ref.fa> <manifest.tsv> <out.sam> <threads>\n");
        return 2;
    }
    try {
        int threads = 0;
        const std::string_view arg(argv[4]);
        const auto result = std::from_chars(arg.data(), arg.data() + arg.size(), threads);
        if (result.ec != std::errc{} || result.ptr != arg.data() + arg.size() || threads < 1)
            throw std::invalid_argument("Thread count must be a positive integer");
        omp_set_num_threads(threads);
        const auto manifest = load_manifest(argv[2]);
        const auto cfg = default_config(manifest.tech);
        const auto ref = load_reference(argv[1]);
        FastqReader first, second;
        const bool paired = manifest.files.size() == 2;
        if (!first.open(manifest.files[0]) || (paired && !second.open(manifest.files[1])))
            throw std::runtime_error("Cannot open FASTQ input");
        const auto index = build_index(ref, cfg, threads);

        constexpr size_t buffer_size = 4 << 20;
        auto buffer = std::make_unique_for_overwrite<char[]>(buffer_size);
        std::unique_ptr<FILE, int (*)(FILE*)> out(std::fopen(argv[3], "wb"), std::fclose);
        if (!out || std::setvbuf(out.get(), buffer.get(), _IOFBF, buffer_size) != 0)
            throw std::runtime_error("Cannot open buffered SAM output");
        write_sam(out.get(), "@HD\tVN:1.6\tSO:unsorted\n");
        for (const auto& c : ref.contigs)
            write_sam(out.get(), "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.length) + "\n");
        write_sam(out.get(), "@PG\tID:crestmap\tPN:crestmap\tVN:1.0.0\n");
        if (paired) map_pairs(ref, index, cfg, first, second, out.get());
        else map_long(ref, index, cfg, first, out.get());
        if (std::fclose(out.release()) != 0) throw std::runtime_error("Cannot finish SAM output");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "crestmap: %s\n", e.what());
        return 1;
    }
}
