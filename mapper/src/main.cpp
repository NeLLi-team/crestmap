#include "common.hpp"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <memory>
#include <omp.h>
#include <stdexcept>
#include <utility>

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

void append_pair(const Reference& ref, const FastqRead& first, const FastqRead& second,
                 const Alignment& a, const Alignment& b, std::string& chunk,
                 std::string& line, std::string& rc) {
    format_sam_record(ref, first, a, &b, true, true, line, rc);
    chunk += line;
    format_sam_record(ref, second, b, &a, true, false, line, rc);
    chunk += line;
}

// Keep just one batch of formatted SAM in memory, even at the ambiguity limit.
void write_resolved(FILE* output, size_t n, size_t batch_size, size_t chunk_size, auto format) {
    std::vector<std::string> chunks;
    for (size_t start = 0; start < n; start += batch_size) {
        const size_t end = std::min(n, start + batch_size);
        chunks.resize((end - start + chunk_size - 1) / chunk_size);
        #pragma omp parallel
        {
            std::string line, rc;
            #pragma omp for schedule(dynamic, 1)
            for (size_t j = 0; j < chunks.size(); ++j) {
                auto& chunk = chunks[j];
                chunk.clear();
                const size_t begin = start + j * chunk_size;
                const size_t stop = std::min(end, begin + chunk_size);
                for (size_t i = begin; i < stop; ++i) format(i, chunk, line, rc);
            }
        }
        for (const auto& chunk : chunks) write_sam(output, chunk);
    }
}

// Drop spare capacity from reused FASTQ slots before retaining a read.
uint64_t compact_read(FastqRead& read, const Alignment& aln) {
    read.name.shrink_to_fit();
    read.seq.shrink_to_fit();
    read.qual.shrink_to_fit();
    return read.name.capacity() + read.seq.capacity() + read.qual.capacity() +
           aln.cigar.capacity() * sizeof(uint32_t);
}

constexpr uint64_t pending_budget = 8'000'000'000;
constexpr size_t pending_limit = 4'000'000;
constexpr size_t span_bytes = 16;  // Profiles::Span in resolve.cpp

void map_pairs(const Reference& ref, const MinimizerIndex& index, const MapConfig& cfg,
               FastqReader& first, FastqReader& second, FILE* output) {
    constexpr size_t batch_size = 32768, chunk_size = 64;
    struct Chunk {
        std::string sam;
        std::vector<size_t> confident;
        std::vector<AmbigPairRecord> pending;
    };
    std::vector<FastqRead> left, right;
    left.reserve(batch_size);
    right.reserve(batch_size);
    std::vector<Chunk> chunks;
    std::vector<std::pair<Alignment, Alignment>> alignments(batch_size);
    DonorEvidence evidence(ref.total_len());
    std::vector<AmbigPairRecord> ambig;
    uint64_t pending_bytes = 0;
    InsertStats stats;
    const auto flush = [&] {
        if (ambig.empty()) return;
        evidence.resolve_short_pairs(ref, stats, cfg, ambig, omp_get_max_threads());
        write_resolved(output, ambig.size(), batch_size, chunk_size,
            [&](size_t i, std::string& chunk, std::string& line, std::string& rc) {
                const auto& r = ambig[i];
                append_pair(ref, r.r1, r.r2, r.init1, r.init2, chunk, line, rc);
            });
        ambig.clear();
        pending_bytes = 0;
    };
    bool initial = true;
    for (;;) {
        const size_t n = first.read_batch(left, batch_size);
        if (second.read_batch(right, batch_size) != n)
            throw std::runtime_error("Paired FASTQ files have different read counts");
        if (!n) break;
        for (size_t i = 0; i < n; ++i) {
            if (left[i].name != right[i].name)
                throw std::runtime_error("Paired FASTQ QNAME mismatch: R1=" + left[i].name +
                                         ", R2=" + right[i].name);
        }
        if (initial) {
            stats = estimate_inserts(ref, index, cfg, left, right);
            initial = false;
        }
        chunks.resize((n + chunk_size - 1) / chunk_size);
        #pragma omp parallel
        {
            ThreadScratch scratch;
            std::string line;
            #pragma omp for schedule(dynamic, 1)
            for (size_t j = 0; j < chunks.size(); ++j) {
                auto& chunk = chunks[j];
                chunk.sam.clear();
                chunk.confident.clear();
                chunk.pending.clear();
                const size_t end = std::min(n, (j + 1) * chunk_size);
                for (size_t i = j * chunk_size; i < end; ++i) {
                    auto& [a, b] = alignments[i];
                    std::vector<TiedPair> ties;
                    align_short_pair(ref, index, left[i], right[i], stats, cfg, a, b, scratch, &ties);
                    if (ties.size() < 2) {
                        append_pair(ref, left[i], right[i], a, b, chunk.sam, line, scratch.rc1);
                        if (a.mapq >= 20 && b.mapq >= 20) chunk.confident.push_back(i);
                    } else {
                        ties.shrink_to_fit();
                        chunk.pending.push_back({std::move(left[i]), std::move(right[i]),
                                                 std::move(a), std::move(b), std::move(ties)});
                    }
                }
            }
        }
        for (auto& chunk : chunks) {
            write_sam(output, chunk.sam);
            for (size_t i : chunk.confident) {
                const auto& [a, b] = alignments[i];
                evidence.add_alignment(ref, left[i], a);
                uint64_t elo = 0, ehi = 0;
                if (a.is_mapped && a.contig_id >= 0 && a.ref_len > 0) {
                    elo = ref.contigs[a.contig_id].offset + a.pos_0based;
                    ehi = elo + a.ref_len;
                }
                evidence.add_alignment(ref, right[i], b, false, elo, ehi);
            }
            for (auto& r : chunk.pending) {
                pending_bytes += sizeof(r) + compact_read(r.r1, r.init1) +
                                 compact_read(r.r2, r.init2) + r.ties.capacity() * sizeof(TiedPair) +
                                 r.ties.size() * (2 * span_bytes + 48);
                ambig.push_back(std::move(r));
                if (ambig.size() >= pending_limit || pending_bytes >= pending_budget) flush();
            }
        }
    }
    flush();
}

void map_long(const Reference& ref, const MinimizerIndex& index, const MapConfig& cfg,
              FastqReader& input, FILE* output) {
    constexpr size_t batch_size = 2048;
    std::vector<FastqRead> reads;
    reads.reserve(batch_size);
    std::vector<std::string> lines(batch_size);
    std::vector<Alignment> alignments(batch_size);
    std::vector<std::vector<CandidateHit>> ties(batch_size);
    DonorEvidence evidence(ref.total_len());
    std::vector<AmbigLongRecord> ambig;
    uint64_t pending_bytes = 0;
    const auto flush = [&] {
        if (ambig.empty()) return;
        evidence.resolve_long_reads(ref, index, cfg, ambig, omp_get_max_threads());
        write_resolved(output, ambig.size(), batch_size, 16,
            [&](size_t i, std::string& chunk, std::string& line, std::string& rc) {
                const auto& r = ambig[i];
                format_sam_record(ref, r.read, r.init, nullptr, false, false, line, rc);
                chunk += line;
            });
        ambig.clear();
        pending_bytes = 0;
    };
    while (const size_t n = input.read_batch(reads, batch_size)) {
        #pragma omp parallel
        {
            ThreadScratch scratch;
            #pragma omp for schedule(dynamic, 16)
            for (size_t i = 0; i < n; ++i) {
                auto& aln = alignments[i];
                align_long_read(ref, index, reads[i], cfg, aln, scratch, &ties[i]);
                if (ties[i].size() < 2)
                    format_sam_record(ref, reads[i], aln, nullptr, false, false, lines[i], scratch.rc1);
            }
        }
        for (size_t i = 0; i < n; ++i) {
            auto& aln = alignments[i];
            if (ties[i].size() < 2) {
                write_sam(output, lines[i]);
                if (aln.mapq >= 20) evidence.add_alignment(ref, reads[i], aln, true);
            } else {
                const size_t candidates = ties[i].size();
                ties[i].shrink_to_fit();
                pending_bytes += sizeof(AmbigLongRecord) + compact_read(reads[i], aln) +
                                 ties[i].capacity() * sizeof(CandidateHit) +
                                 candidates * (span_bytes + reads[i].seq.size());
                ambig.push_back({std::move(reads[i]), std::move(aln), std::move(ties[i])});
                if (ambig.size() >= pending_limit || pending_bytes >= pending_budget) flush();
            }
        }
    }
    flush();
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
