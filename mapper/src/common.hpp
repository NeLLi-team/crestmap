#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace crestmap {

// -----------------------------------------------------------------------------
// Platform / Technology & Configuration
// -----------------------------------------------------------------------------

enum class Tech : uint8_t {
    Illumina = 0,
    HiFi = 1,
    ONT = 2,
};

struct MapConfig {
    // Minimizer index parameters
    int k = 17;               // k-mer length (<= 31)
    int w = 5;                // minimizer window size
    uint32_t max_occ = 200;   // default occurrence cap for normal seeding
    uint32_t rescue_occ = 500; // occurrence cap during fallback/rescue seeding

    // Scoring parameters (affine gap)
    int match = 2;
    int mismatch = 4;
    int gap_open = 6;
    int gap_ext = 1;
    int clip_penalty = 5;     // soft-clip bonus/penalty threshold for end clipping

    // Chaining / alignment budgets
    int max_chain_skip = 2500;
    int max_chain_iter = 64;
    int min_chain_score = 40;
    int band_width = 16;      // short-read banded DP half-width
    int z_drop = 200;         // long-read extension Z-drop
    int max_mate_dist = 2000; // fallback max insert size before empirical estimation
};

inline MapConfig default_config(Tech tech) noexcept {
    MapConfig c;
    if (tech == Tech::Illumina) {
        c.k = 17;
        c.w = 5;
        c.max_occ = 250;
        c.rescue_occ = 4096;
        c.match = 2;
        c.mismatch = 4;
        c.gap_open = 6;
        c.gap_ext = 1;
        c.clip_penalty = 5;
        c.max_chain_skip = 100;
        c.max_chain_iter = 32;
        c.min_chain_score = 20;
        c.band_width = 16;
        c.z_drop = 100;
    } else if (tech == Tech::HiFi) {
        c.k = 19;
        c.w = 10;
        c.max_occ = 250;
        c.rescue_occ = 600;
        c.match = 2;
        c.mismatch = 4;
        c.gap_open = 6;
        c.gap_ext = 1;
        c.clip_penalty = 5;
        c.max_chain_skip = 5000;
        c.max_chain_iter = 64;
        c.min_chain_score = 60;
        c.band_width = 64;
        c.z_drop = 200;
    } else {  // ONT (HQ R10/PBSIM3 ~98-99% accuracy)
        c.k = 15;
        c.w = 10;
        c.max_occ = 250;
        c.rescue_occ = 600;
        c.match = 2;
        c.mismatch = 4;
        c.gap_open = 4;
        c.gap_ext = 2;
        c.clip_penalty = 5;
        c.max_chain_skip = 5000;
        c.max_chain_iter = 64;
        c.min_chain_score = 40;
        c.band_width = 80;
        c.z_drop = 200;
    }
    return c;
}

// -----------------------------------------------------------------------------
// Base encoding & reverse-complement utilities
// -----------------------------------------------------------------------------

// Returns 0=A, 1=C, 2=G, 3=T, 4=other/N
inline uint8_t base_to_2bit(char c) noexcept {
    static constexpr std::array<uint8_t, 256> kLut = [] {
        std::array<uint8_t, 256> t{};
        t.fill(4);
        t['A'] = t['a'] = 0;
        t['C'] = t['c'] = 1;
        t['G'] = t['g'] = 2;
        t['T'] = t['t'] = 3;
        return t;
    }();
    return kLut[static_cast<uint8_t>(c)];
}

inline char complement_iupac(char c) noexcept {
    static constexpr std::array<char, 256> kComp = [] {
        std::array<char, 256> t{};
        for (int i = 0; i < 256; ++i) t[static_cast<size_t>(i)] = 'N';
        t['A'] = 'T'; t['a'] = 'T';
        t['C'] = 'G'; t['c'] = 'G';
        t['G'] = 'C'; t['g'] = 'C';
        t['T'] = 'A'; t['t'] = 'A';
        t['R'] = 'Y'; t['r'] = 'Y';
        t['Y'] = 'R'; t['y'] = 'R';
        t['M'] = 'K'; t['m'] = 'K';
        t['K'] = 'M'; t['k'] = 'M';
        t['S'] = 'S'; t['s'] = 'S';
        t['W'] = 'W'; t['w'] = 'W';
        t['B'] = 'V'; t['b'] = 'V';
        t['V'] = 'B'; t['v'] = 'B';
        t['D'] = 'H'; t['d'] = 'H';
        t['H'] = 'D'; t['h'] = 'D';
        t['N'] = 'N'; t['n'] = 'N';
        return t;
    }();
    return kComp[static_cast<uint8_t>(c)];
}

inline void revcomp_into(std::string_view seq, std::string& out) {
    const size_t n = seq.size();
    out.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out[i] = complement_iupac(seq[n - 1 - i]);
    }
}

inline uint64_t hash64(uint64_t key, uint64_t mask) noexcept {
    key = (~key + (key << 21)) & mask;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & mask;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & mask;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & mask;
    return key;
}

// -----------------------------------------------------------------------------
// Reference genome representation
// -----------------------------------------------------------------------------

struct Contig {
    std::string name;
    uint64_t offset = 0; // Start offset inside Reference::concat
    uint32_t length = 0;
};

// Concatenated uppercase reference separated by a single 'N' sentinel between contigs
// so sliding windows and seed extractions never bleed across contig boundaries.
struct Reference {
    std::vector<Contig> contigs;
    std::string concat; // All contigs uppercase, separated by 'N'

    uint64_t total_len() const noexcept { return concat.size(); }

    // Binary search contig containing global coordinate `gpos`.
    // Returns -1 if `gpos` is out of range or on a sentinel 'N' between contigs.
    int32_t contig_of(uint64_t gpos) const noexcept {
        if (contigs.empty() || gpos >= concat.size()) return -1;
        size_t lo = 0, hi = contigs.size();
        while (lo + 1 < hi) {
            const size_t mid = lo + (hi - lo) / 2;
            if (contigs[mid].offset <= gpos) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        const Contig& c = contigs[lo];
        if (gpos < c.offset || gpos >= c.offset + c.length) return -1;
        return static_cast<int32_t>(lo);
    }

    std::string_view contig_view(int32_t cid) const noexcept {
        const Contig& c = contigs[static_cast<size_t>(cid)];
        return std::string_view(concat.data() + c.offset, c.length);
    }
};

// -----------------------------------------------------------------------------
// Minimizer Index (CSR flat open-addressed hash table)
// -----------------------------------------------------------------------------

// Packed reference occurrence:
//   bits [63..1] : global 0-based start coordinate of the k-mer in Reference::concat
//   bit  [0]     : 0 if forward k-mer == canonical, 1 if revcomp k-mer == canonical
inline uint64_t pack_ref_occ(uint64_t gpos, bool is_rev) noexcept {
    return (gpos << 1) | static_cast<uint64_t>(is_rev ? 1u : 0u);
}
inline uint64_t occ_gpos(uint64_t occ) noexcept { return occ >> 1; }
inline bool occ_is_rev(uint64_t occ) noexcept { return (occ & 1u) != 0; }

struct Minimizer {
    uint64_t hash = 0;
    uint32_t pos = 0;   // 0-based start of k-mer in sequence
    uint8_t is_rev = 0; // 1 if canonical k-mer came from reverse complement
};

// Open-addressed table mapping 64-bit canonical k-mer hash -> (offset, count) into `positions`.
// Empty slot has `count == 0`.
struct IndexSlot {
    uint64_t key = 0;
    uint32_t offset = 0;
    uint32_t count = 0;
};

struct MinimizerIndex {
    int k = 17;
    int w = 5;
    uint64_t mask = 0;             // (1ULL << (2*k)) - 1
    uint32_t max_indexed_occ = 0;  // Occurrences stored per key (0 = unlimited/all kept)
    uint32_t high_freq_cut = 200;  // 99.9th percentile or configured cap
    std::vector<IndexSlot> table;  // Size is power of 2
    uint64_t table_mask = 0;
    std::vector<uint64_t> positions; // Packed ref occurrences sorted by gpos per key

    // Lookup hash in O(1). Returns occurrence count; sets [beg, end) in `positions`.
    // Returns 0 if absent.
    inline uint32_t lookup(uint64_t h, uint32_t& beg, uint32_t& end) const noexcept {
        if (table.empty()) return 0;
        uint64_t idx = (h ^ (h >> 32)) & table_mask;
        for (;;) {
            const IndexSlot& s = table[static_cast<size_t>(idx)];
            if (s.count == 0) return 0;
            if (s.key == h) {
                beg = s.offset;
                end = s.offset + s.count;
                return s.count;
            }
            idx = (idx + 1) & table_mask;
        }
    }
};

// Deterministic canonical minimizer extraction shared by index builder and read aligners.
// Extracts (hash, pos, is_rev) for every window of `w` consecutive valid k-mers in `seq`.
// Deduplicates adjacent identical (pos) minimizers and skips k-mers containing 'N'/IUPAC.
inline void extract_minimizers(std::string_view seq, int k, int w, std::vector<Minimizer>& out) {
    out.clear();
    const size_t n = seq.size();
    if (static_cast<int>(n) < k || k <= 0 || k > 31) return;
    const uint64_t mask = (k == 32) ? ~uint64_t{0} : ((uint64_t{1} << (2 * k)) - 1);
    const int shift = 2 * (k - 1);

    // Circular buffer for sliding window minimum over `w` k-mers.
    struct Entry {
        uint64_t hash;
        uint32_t pos;
        uint8_t is_rev;
    };
    const int win = std::max(1, w);
    std::vector<Entry> ring(static_cast<size_t>(win));
    int ring_pos = 0;
    int min_idx = 0;
    uint64_t min_hash = std::numeric_limits<uint64_t>::max();
    uint32_t last_emitted_pos = std::numeric_limits<uint32_t>::max();

    uint64_t fwd = 0, rev = 0;
    int valid = 0;
    int filled = 0;

    for (size_t i = 0; i < n; ++i) {
        const uint8_t b = base_to_2bit(seq[i]);
        if (b >= 4) {
            valid = 0;
            filled = 0;
            ring_pos = 0;
            min_idx = 0;
            min_hash = std::numeric_limits<uint64_t>::max();
            fwd = rev = 0;
            continue;
        }
        fwd = ((fwd << 2) | b) & mask;
        rev = (rev >> 2) | (static_cast<uint64_t>(3u - b) << shift);
        if (++valid < k) continue;

        const uint32_t kpos = static_cast<uint32_t>(i + 1 - static_cast<size_t>(k));
        // Skip palindromic self-reverse-complement k-mers? Keep deterministic tie-break:
        const bool is_rev = rev < fwd;
        const uint64_t canon = is_rev ? rev : fwd;
        const uint64_t h = hash64(canon, mask);

        const Entry cur{h, kpos, static_cast<uint8_t>(is_rev ? 1u : 0u)};
        ring[static_cast<size_t>(ring_pos)] = cur;

        if (filled < win) {
            ++filled;
            if (cur.hash <= min_hash) {
                min_hash = cur.hash;
                min_idx = ring_pos;
            }
            if (filled == win) {
                const Entry& m = ring[static_cast<size_t>(min_idx)];
                if (m.pos != last_emitted_pos) {
                    out.push_back({m.hash, m.pos, m.is_rev});
                    last_emitted_pos = m.pos;
                }
            }
        } else {
            if (cur.hash <= min_hash) {
                min_hash = cur.hash;
                min_idx = ring_pos;
            } else if (ring_pos == min_idx) {
                min_hash = std::numeric_limits<uint64_t>::max();
                for (int j = 0; j < win; ++j) {
                    const int idx = (ring_pos + 1 + j) % win;
                    if (ring[static_cast<size_t>(idx)].hash <= min_hash) {
                        min_hash = ring[static_cast<size_t>(idx)].hash;
                        min_idx = idx;
                    }
                }
            }
            const Entry& m = ring[static_cast<size_t>(min_idx)];
            if (m.pos != last_emitted_pos) {
                out.push_back({m.hash, m.pos, m.is_rev});
                last_emitted_pos = m.pos;
            }
        }
        ring_pos = (ring_pos + 1) % win;
    }
    // Emit best minimizer of a trailing partial run shorter than `w` if we haven't emitted anything yet.
    if (filled > 0 && filled < win) {
        const Entry& m = ring[static_cast<size_t>(min_idx)];
        if (m.pos != last_emitted_pos) {
            out.push_back({m.hash, m.pos, m.is_rev});
        }
    }
}

// -----------------------------------------------------------------------------
// FASTQ & Manifest I/O types
// -----------------------------------------------------------------------------

struct Manifest {
    std::string sample;
    Tech tech = Tech::Illumina;
    std::vector<std::string> files; // Resolved full paths (1 for SE, 2 for PE)
};

struct FastqRead {
    std::string name; // Without leading '@' and without trailing '/1' or '/2'
    std::string seq;  // Uppercase IUPAC
    std::string qual; // ASCII Phred qualities, same length as seq
};

// -----------------------------------------------------------------------------
// SAM CIGAR & Alignment output types
// -----------------------------------------------------------------------------

enum CigarOp : uint8_t {
    CIGAR_M = 0,
    CIGAR_I = 1,
    CIGAR_D = 2,
    CIGAR_N = 3,
    CIGAR_S = 4,
    CIGAR_H = 5,
    CIGAR_P = 6,
    CIGAR_EQ = 7,
    CIGAR_X = 8,
};

inline uint32_t make_cigar(uint32_t len, CigarOp op) noexcept {
    return (len << 4) | static_cast<uint32_t>(op);
}
inline uint32_t cigar_len(uint32_t c) noexcept { return c >> 4; }
inline uint8_t cigar_op(uint32_t c) noexcept { return static_cast<uint8_t>(c & 0xFu); }
inline char cigar_char(uint8_t op) noexcept {
    static constexpr char kOps[] = "MIDNSHP=X";
    return op < 9 ? kOps[op] : 'M';
}

inline void append_cigar_op(std::vector<uint32_t>& cigar, uint32_t len, CigarOp op) {
    if (len == 0) return;
    if (!cigar.empty() && cigar_op(cigar.back()) == static_cast<uint8_t>(op)) {
        cigar.back() = make_cigar(cigar_len(cigar.back()) + len, op);
    } else {
        cigar.push_back(make_cigar(len, op));
    }
}

struct Alignment {
    int32_t contig_id = -1;
    int32_t pos_0based = 0;   // 0-based start on contig
    int32_t ref_len = 0;      // Reference bases consumed by CIGAR
    int32_t score = 0;        // Alignment DP score (AS:i:)
    int32_t second_score = 0; // Second-best distinct score (XS:i:)
    int32_t nm = 0;           // Edit distance (NM:i:)
    uint8_t mapq = 0;         // Mapping quality [0..60]
    bool is_rev = false;
    bool is_mapped = false;
    bool proper_pair = false;
    std::vector<uint32_t> cigar;

    void reset() noexcept {
        contig_id = -1;
        pos_0based = 0;
        ref_len = 0;
        score = 0;
        second_score = 0;
        nm = 0;
        mapq = 0;
        is_rev = false;
        is_mapped = false;
        proper_pair = false;
        cigar.clear();
    }
};

struct InsertStats {
    double mean = 375.0;
    double sd = 100.0;
    int32_t min_isize = 50;
    int32_t max_isize = 1200;
    bool estimated = false;
};

// Reusable per-thread scratch space to avoid per-read heap allocations.
struct ThreadScratch {
    std::vector<Minimizer> mins1;
    std::vector<Minimizer> mins2;
    std::string rc1;
    std::string rc2;
    std::vector<uint64_t> u64_buf;
    std::vector<int32_t> i32_buf;
};

// Exact CIGAR replay check & NM computation matching SAM specification.
// Returns true if valid, and fills `out_ref_len` and `out_nm`.
inline bool replay_cigar_nm(std::string_view ref_contig, int32_t pos_0based,
                            std::string_view oriented_seq, const std::vector<uint32_t>& cigar,
                            int32_t& out_ref_len, int32_t& out_nm) noexcept {
    if (cigar.empty() || pos_0based < 0) return false;
    size_t q = 0;
    size_t r = static_cast<size_t>(pos_0based);
    int32_t nm = 0;
    int32_t aligned_bases = 0;
    const size_t qlen = oriented_seq.size();
    const size_t rlen = ref_contig.size();

    for (size_t idx = 0; idx < cigar.size(); ++idx) {
        const uint32_t len = cigar_len(cigar[idx]);
        const uint8_t op = cigar_op(cigar[idx]);
        if (len == 0 || op > CIGAR_X) return false;
        if (op == CIGAR_H && idx != 0 && idx + 1 != cigar.size()) return false;
        if (op == CIGAR_S) {
            const bool at_left = (idx == 0) || (idx == 1 && cigar_op(cigar[0]) == CIGAR_H);
            const bool at_right = (idx + 1 == cigar.size()) ||
                                  (idx + 2 == cigar.size() && cigar_op(cigar.back()) == CIGAR_H);
            if (!at_left && !at_right) return false;
        }
        if (op == CIGAR_M || op == CIGAR_EQ || op == CIGAR_X) {
            if (q + len > qlen || r + len > rlen) return false;
            aligned_bases += static_cast<int32_t>(len);
            for (uint32_t k = 0; k < len; ++k) {
                const char a = oriented_seq[q + k];
                const char b = ref_contig[r + k];
                if (a != b || base_to_2bit(a) >= 4) ++nm;
            }
            q += len;
            r += len;
        } else if (op == CIGAR_I) {
            if (q + len > qlen) return false;
            nm += static_cast<int32_t>(len);
            q += len;
        } else if (op == CIGAR_D) {
            if (r + len > rlen) return false;
            nm += static_cast<int32_t>(len);
            r += len;
        } else if (op == CIGAR_N) {
            if (r + len > rlen) return false;
            r += len;
        } else if (op == CIGAR_S) {
            if (q + len > qlen) return false;
            q += len;
        }
    }
    if (q != qlen || aligned_bases == 0) return false;
    out_ref_len = static_cast<int32_t>(r - static_cast<size_t>(pos_0based));
    out_nm = nm;
    return true;
}

// -----------------------------------------------------------------------------
// Part 1 API (implemented in io_index.cpp)
// -----------------------------------------------------------------------------

Manifest load_manifest(const std::string& manifest_path);
Reference load_reference(const std::string& fasta_path);
MinimizerIndex build_index(const Reference& ref, const MapConfig& cfg, int threads);

// Streaming gzip or plain-text FASTQ reader (handles both .gz via dlopen(libz.so.1)
// with pure-C++ DEFLATE fallback and uncompressed .fastq/.fq).
class FastqReader {
public:
    FastqReader();
    ~FastqReader();
    FastqReader(const FastqReader&) = delete;
    FastqReader& operator=(const FastqReader&) = delete;
    FastqReader(FastqReader&&) noexcept;
    FastqReader& operator=(FastqReader&&) noexcept;

    bool open(const std::string& path);
    void close();
    // Read up to `max_reads` records into `batch` (clearing `batch` first).
    // Returns number of reads read (0 at EOF).
    size_t read_batch(std::vector<FastqRead>& batch, size_t max_reads);

private:
    struct Impl;
    Impl* impl_ = nullptr;
};

// Format one SAM alignment line (terminated with '\n') into `buf`.
// Replays CIGAR against `ref` to guarantee valid POS/CIGAR/SEQ/NM; demotes to unmapped on mismatch.
void format_sam_record(const Reference& ref, const FastqRead& read, const Alignment& aln,
                       const Alignment* mate_aln, bool is_paired, bool is_first,
                       std::string& buf, std::string& scratch_rc);

// Compact candidate locus representation for multi-read repeat resolution.
struct CandidateHit {
    int32_t cid = -1;
    int32_t pos_0based = 0; // contig-local 0-based start (or diagonal for short reads)
    int32_t score = 0;      // alignment or chain score
    bool is_rev = false;
    bool ungapped = false;
};

struct TiedPair {
    CandidateHit r1;
    CandidateHit r2;
    int32_t pair_score = 0;
    bool proper = false;
};

// -----------------------------------------------------------------------------
// Part 2 API (implemented in align_short.cpp and align_long.cpp)
// -----------------------------------------------------------------------------

// Align a paired-end Illumina read pair (r1, r2) with joint insert-size scoring,
// mate-anchored rescue, and calibrated paired/single MAPQ.
// When `ties != nullptr` and the pair is ambiguous (out1.mapq < 20 || out2.mapq < 20),
// fills `*ties` with up to 96 distinct near-tied candidate pairs (best placement first).
void align_short_pair(const Reference& ref, const MinimizerIndex& idx,
                      const FastqRead& r1, const FastqRead& r2,
                      const InsertStats& isize, const MapConfig& cfg,
                      Alignment& out1, Alignment& out2, ThreadScratch& scratch,
                      std::vector<TiedPair>* ties = nullptr);

// Align one short read at a specific candidate locus (for repeat-resolution scoring).
void align_short_locus(const Reference& ref, const FastqRead& read,
                       const CandidateHit& hit, const MapConfig& cfg,
                       Alignment& out, ThreadScratch& scratch);

// Emit final CIGAR/NM/proper_pair/MAPQ for a short read pair resolved to `chosen`.
void emit_short_pair_at(const Reference& ref, const FastqRead& r1, const FastqRead& r2,
                        const TiedPair& chosen, const InsertStats& isize, const MapConfig& cfg,
                        uint8_t resolved_mapq1, uint8_t resolved_mapq2,
                        Alignment& out1, Alignment& out2, ThreadScratch& scratch);

// Align a single short read (used for initial insert-size estimation or single-end fallback).
void align_short_single(const Reference& ref, const MinimizerIndex& idx,
                        const FastqRead& read, const MapConfig& cfg,
                        Alignment& out, ThreadScratch& scratch);

// Align a long read (HiFi or ONT) via sparse DP collinear chaining, anchor-guided
// banded affine-gap alignment, Z-drop tail extension, and secondary-chain MAPQ calibration.
// When `ties != nullptr` and out.mapq < 20, fills `*ties` with up to 32 near-tied chain loci.
void align_long_read(const Reference& ref, const MinimizerIndex& idx,
                     const FastqRead& read, const MapConfig& cfg,
                     Alignment& out, ThreadScratch& scratch,
                     std::vector<CandidateHit>* ties = nullptr);

// Emit final alignment for a long read resolved to a specific chain locus `chosen`.
void emit_long_read_at(const Reference& ref, const MinimizerIndex& idx,
                       const FastqRead& read, const CandidateHit& chosen,
                       const MapConfig& cfg, uint8_t resolved_mapq,
                       Alignment& out, ThreadScratch& scratch);

// -----------------------------------------------------------------------------
// Part 3 API: Multi-read donor-consensus wavefront repeat resolution (resolve.cpp)
// -----------------------------------------------------------------------------

struct AmbigPairRecord {
    FastqRead r1;
    FastqRead r2;
    Alignment init1;
    Alignment init2;
    std::vector<TiedPair> ties;
};

struct AmbigLongRecord {
    FastqRead read;
    Alignment init;
    std::vector<CandidateHit> ties;
};

class DonorEvidence {
public:
    explicit DonorEvidence(uint64_t ref_len);
    ~DonorEvidence();
    DonorEvidence(const DonorEvidence&) = delete;
    DonorEvidence& operator=(const DonorEvidence&) = delete;

    // Record base & indel observations from a confidently placed alignment (thread-safe).
    // Coordinates in [excl_lo, excl_hi) are skipped to avoid double-counting overlapping mates.
    void add_alignment(const Reference& ref, const FastqRead& read, const Alignment& aln,
                       bool is_long = false, uint64_t excl_lo = 0, uint64_t excl_hi = 0);

    // Run deterministic Jacobi-synchronous wavefront resolution over ambiguous short pairs.
    void resolve_short_pairs(const Reference& ref, const InsertStats& isize,
                             const MapConfig& cfg, std::vector<AmbigPairRecord>& ambig,
                             int threads);

    // Run deterministic Jacobi-synchronous wavefront resolution over ambiguous long reads.
    void resolve_long_reads(const Reference& ref, const MinimizerIndex& idx,
                            const MapConfig& cfg, std::vector<AmbigLongRecord>& ambig,
                            int threads);

private:
    struct Impl;
    Impl* impl_ = nullptr;
};

}  // namespace crestmap
