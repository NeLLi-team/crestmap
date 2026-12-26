# CrestMap

CrestMap is a deterministic, multithreaded C++23/OpenMP multi-platform DNA read mapper supporting paired-end Illumina short reads, PacBio HiFi, and Oxford Nanopore long reads.

## Algorithm

CrestMap maps reads to a nucleotide reference in five stages:

1. **Parallel canonical minimizer indexing (`io_index.cpp`)**: Loads the reference FASTA into a contiguous uppercase sequence buffer with inter-contig sentinels, extracts canonical rolling 2-bit minimizers (`k = 17, w = 5` for Illumina; `k = 19, w = 10` for HiFi; `k = 15, w = 10` for ONT) hashed via an invertible 64-bit mixing function, and builds a flat open-addressed CSR occurrence table sorted by reference coordinate in parallel across OpenMP threads.
2. **Paired-end short-read alignment and mate rescue (`align_short.cpp`)**: Infers empirical insert-size mean and standard deviation from uniquely mapped pairs in the initial batch. For each read pair, CrestMap selects rarest-first seeds with adaptive repeat budgets (`rescue_occ = 4096`), clusters seed hits on diagonal offsets, applies an ungapped Hamming fast path for near-exact hits and SIMD anti-diagonal banded affine-gap dynamic programming otherwise, scores concordant pairs jointly by alignment score and insert-size deviation, performs local k-mer-seeded mate rescue (up to 32 tied anchors when no concordant pair exists), calibrates MAPQ from primary-to-secondary distinct score margins plus hidden/skipped-anchor bounds, and exports up to 96 near-tied distinct candidate pairs (`MAPQ < 20`) for multi-read resolution.
3. **Long-read sparse chaining and anchor-guided alignment (`align_long.cpp`)**: Extracts canonical minimizers from each long read, performs O(N*W) sparse collinear dynamic-programming chaining with concave gap penalties to identify up to 32 non-overlapping candidate chains, bridges consecutive anchors with fast ungapped verification or banded affine-gap DP, extends flanking tails with Z-drop soft-clipping, applies half-length alignment and forced-gap MAPQ safeguards, and exports near-tied candidate loci for repeat resolution.
4. **Donor-consensus priority-hysteresis wavefront repeat resolution (`resolve.cpp`)**: Confident Pass 1 alignments (`MAPQ >= 20`) populate a compact 4 B/bp packed saturating base pileup and open-addressed indel table (counting overlapping short-read mate positions once per fragment). Ambiguous records with multiple tied candidates are then resolved through deterministic Jacobi-synchronous OpenMP rounds over a shrinking active list with dirty-block skipping. Five priority tiers lock multi-variant concordant reads first and always return to the strictest tier after every unlock, using >=25% allele-fraction filtering, Q20 base filtering, copy-count-aware anti-collision gates, multi-allelic collapsed-site rejection, and covered-locus homozygous exclusion before a final read-only tie-break pass.
5. **Streaming gzip/plain FASTQ I/O and deterministic SAM output (`io_index.cpp`, `main.cpp`)**: Streams gzip-compressed or plain FASTQ batches via dynamic `libz.so.1` (with pure-C++ DEFLATE fallback), dispatches read batches across OpenMP threads with per-thread scratch buffers, replays every emitted CIGAR against the reference to compute exact `NM:i:` edit distances and enforce SAM compliance, and emits deterministic SAM output identical across thread counts (`1T == 8T`).

## Workflow

1. Build offline with `mapper/build.sh` (`g++ -O3 -std=c++23 -fopenmp -march=native -ldl`), producing `mapper/bin/crestmap`.
2. Run `mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>`.
3. CrestMap writes a plain SAM file with `@HD`, `@SQ`, and `@PG` headers and one primary record per read (or per mate for paired-end Illumina), with confident records streamed in input order followed by resolved ambiguous records in input order.

## References

- Gotoh O (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology* 162:705-708.
- Li H (2016). Fast mapping and de novo assembly for noisy long sequences with minimizers. *Bioinformatics* 32:2103-2110.
- Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25:2078-2079.
- Roberts M, Hayes W, Hunt BR, Mount SM, Yorke JA (2004). Reducing storage requirements for biological sequence comparison. *Bioinformatics* 20:3363-3369.
- Smith TF, Waterman MS (1981). Identification of common molecular subsequences. *Journal of Molecular Biology* 147:195-197.

## Development results

- Unit, sanitizer (`-fsanitize=address,undefined`), and determinism (`1T == 8T` bit-identical SAM) test suites (`tests/test_part1.cpp` and `tests/test_part2.cpp`, 129,015+ checks) pass with zero warnings under `-O2 -Wall -Wextra -Werror`.
- Evaluated locally on all 7/7 BioCode Arena `readmapping` core datasets (`8c-64g`, resource caps enforced, zero audit warnings):
  - **Baseline single-read (v1):** Quality `96.3`, total wall `346.4 s`, peak RSS `6.5 GB`.
  - **Donor-consensus wavefront (Round 3F):** Quality `97.8`, total wall `487.8 s`, peak RSS `9.3 GB`.
  - **Priority-hysteresis wavefront + review fixes (Final):** Quality `98.2` (`98.21`), total wall `486.4 s`, peak RSS `9.4 GB`, `wrong_q30 <= 0.000081`, improving every repeat-rich dataset (`divergent-pe150` `0.9340 -> 0.9904`, `maize-pe100` `0.9443 -> 0.9707`, `dmel-pe150` `0.9352 -> 0.9528`, `dmel-ont` `0.9950 -> 0.9976`, `dmel-hifi` `0.9981 -> 0.9990`, `ecoli-pe150` `0.9907 -> 0.9922`, `chr20-pe150` `0.9781 -> 0.9785`).

## Limits

- Targets primary linear DNA alignments for Illumina paired-end, PacBio HiFi, and Oxford Nanopore reads; spliced RNA alignment, bisulfite reads, and multi-segment split structural-variant supplementary alignments are outside scope.
- Single-genome uncompressed contiguous reference representation and 4 B/bp donor-evidence array assume genomes fitting comfortably in host RAM (tens to hundreds of megabases within benchmark memory limits).
- Ambiguous multi-candidate records are emitted after confident Pass 1 records (`SO:unsorted`), in deterministic input order independent of thread count.
