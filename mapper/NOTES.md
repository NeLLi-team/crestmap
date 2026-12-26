# CrestMap

CrestMap is a deterministic, multithreaded C++23/OpenMP multi-platform DNA read mapper supporting paired-end Illumina short reads, PacBio HiFi, and Oxford Nanopore long reads.

## Algorithm

CrestMap maps reads to a nucleotide reference in four stages:

1. **Parallel minimizer indexing (`io_index.cpp`)**: Loads the reference FASTA into a contiguous uppercase sequence buffer with inter-contig sentinels, extracts canonical rolling 2-bit minimizers (`k = 17, w = 5` for Illumina; `k = 19, w = 10` for HiFi; `k = 15, w = 10` for ONT) hashed via an invertible 64-bit mixing function, and builds a flat open-addressed CSR occurrence table sorted by reference coordinate in parallel across OpenMP threads.
2. **Paired-end short-read alignment and mate rescue (`align_short.cpp`)**: Infers empirical insert-size mean and standard deviation from uniquely mapped pairs in the initial batch. For each read pair, CrestMap clusters seed hits on diagonal offsets, applies an ungapped Hamming fast path for near-exact hits and banded affine-gap dynamic programming otherwise, scores concordant pairs jointly by alignment score and insert-size deviation, performs local banded Smith-Waterman mate rescue inside the expected mate window when only one mate anchors cleanly, and calibrates MAPQ from primary-to-secondary distinct score margins.
3. **Long-read sparse chaining and anchor-guided alignment (`align_long.cpp`)**: Extracts canonical minimizers from each long read, performs O(N*W) sparse collinear dynamic-programming chaining with concave gap penalties to identify non-overlapping primary and secondary chains, bridges consecutive anchors with fast ungapped verification or banded affine-gap DP, extends flanking tails with Z-drop soft-clipping, and computes MAPQ from primary vs non-overlapping secondary chain scores.
4. **Streaming gzip/plain FASTQ I/O and deterministic SAM output (`io_index.cpp`, `main.cpp`)**: Streams gzip-compressed or plain FASTQ batches via dynamic `libz.so.1` (with pure-C++ DEFLATE fallback), dispatches read batches across OpenMP threads with per-thread scratch buffers, replays every emitted CIGAR against the reference to compute exact `NM:i:` edit distances and enforce SAM compliance, and flushes output strictly in input read order.

## Workflow

1. Build offline with `mapper/build.sh` (`g++ -O3 -std=c++23 -fopenmp -march=native -ldl`), producing `mapper/bin/crestmap`.
2. Run `mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>`.
3. CrestMap writes a plain SAM file with `@HD` and `@SQ` headers and one primary record per read (or per mate for paired-end Illumina).

## References

- Gotoh O (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology* 162:705-708.
- Li H, Durbin R (2009). Fast and accurate short read alignment with Burrows-Wheeler transform. *Bioinformatics* 25:1754-1760.
- Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25:2078-2079.
- Roberts M, Hayes W, Hunt BR, Mount SM, Yorke JA (2004). Reducing storage requirements for biological sequence comparison. *Bioinformatics* 20:3363-3369.
- Smith TF, Waterman MS (1981). Identification of common molecular subsequences. *Journal of Molecular Biology* 147:195-197.

## Development results

- Initial architecture scaffolded; unit, integration, and BioCode Arena benchmark evaluation pending completion of core implementation.

## Limits

- Targets primary linear DNA alignments for Illumina paired-end, PacBio HiFi, and Oxford Nanopore reads; spliced RNA alignment, bisulfite reads, and multi-segment split structural-variant supplementary alignments are outside scope.
- Single-genome uncompressed contiguous reference representation assumes genomes fitting comfortably in host RAM (tens to hundreds of megabases within benchmark memory limits).
