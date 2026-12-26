# CrestMap

CrestMap is a deterministic, multithreaded C++23/OpenMP multi-platform DNA read mapper supporting paired-end Illumina short reads, PacBio HiFi, and Oxford Nanopore long reads, built collaboratively by an agent team (`gpt-6.3-astra:max` + `claude-opus-5-6:high`) for the BioCode Arena `readmapping` benchmark.

## Build and Run

```bash
bash mapper/build.sh
bash mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
```

Requirements: `g++` with C++23 and OpenMP support, `libz.so.1` (optional; falls back to built-in C++ DEFLATE). No external bioinformatics binaries or pretrained weights are used.

## Architecture

- [`mapper/src/io_index.cpp`](mapper/src/io_index.cpp): Streaming gzip/plain FASTQ reader (`libz.so.1` + built-in DEFLATE fallback), parallel canonical rolling minimizer CSR index, SAM record formatter, and CIGAR/NM replayer.
- [`mapper/src/align_short.cpp`](mapper/src/align_short.cpp): Rarest-first short-read seeding with adaptive repeat budgets, diagonal clustering, ungapped Hamming fast path, SIMD anti-diagonal banded affine-gap DP, joint insert-size pairing, k-mer-seeded mate rescue, and near-tied candidate pair export (up to 96 loci).
- [`mapper/src/align_long.cpp`](mapper/src/align_long.cpp): Sparse collinear DP chaining with concave gap penalties, anchor-guided banded affine-gap bridging, Z-drop tail extension, forced-gap/half-length alignment safeguards, and candidate chain export (up to 32 loci).
- [`mapper/src/resolve.cpp`](mapper/src/resolve.cpp): Compact 4 B/bp saturating donor base pileup and indel table with fragment-deduplicated mate counting, deterministic Jacobi-synchronous active-list priority-hysteresis wavefront repeat resolution (`1T == 8T` bit-identical SAM), allele-fraction/Q20 filtering, and calibrated MAPQ.
- [`mapper/src/main.cpp`](mapper/src/main.cpp): Insert-size estimation, streaming Pass 1 dispatch, memory-bounded ambiguity buffering, and deterministic SAM writer.

## Local BioCode Arena Core Results (`8c-64g`, caps enforced)

- **Weighted Quality:** `98.2` (`98.21`) across all 7/7 core datasets (`wrong_q30 <= 0.000081`)
- **Total Wall Time:** `~486 s` (`<= 9.4 GB` peak RAM)
- **Short reads (Illumina):** `ecoli-pe150` `0.9922`, `dmel-pe150` `0.9528`, `chr20-pe150` `0.9785`, `maize-pe100` `0.9707`, `divergent-pe150` `0.9904`
- **Long reads (ONT / HiFi):** `dmel-ont` `0.9976`, `dmel-hifi` `0.9990`

See [`mapper/NOTES.md`](mapper/NOTES.md) for algorithm details and [`biocode-arena.json`](biocode-arena.json) for the full self-test report.

## License

MIT — see [`LICENSE`](LICENSE).
