# CollieBAM 0.1.0rc1 accelerates SAMtools 1.25 with mandatory libdeflate, a Rust BGZF/BAM core, and sort memory budgets

CollieBAM is an MIT/Expat optimized flavor of upstream `samtools 1.25` and `htslib 1.25`. Every upstream SAMtools subcommand works identically, while hot BAM read paths and memory-bounded sorting are accelerated without breaking output compatibility.

## What CollieBAM adds to SAMtools 1.25

1. **Mandatory `libdeflate` and `-O3` in bundled `htslib-1.25`**: `./scripts/build_colliebam.sh` auto-detects `libdeflate` on macOS (Homebrew) and Linux, requires `--with-libdeflate` so the build never silently falls back to slow zlib compression, compiles with `-O3`, and enables ARM64 NEON in bundled `htscodecs 1.6.7`.
2. **Rust `colliebam-core` C-ABI static library (`crates/colliebam-core`)**: Links directly into `colliebam` using parallel `libdeflater` + `rayon` BGZF decompression and a zero-copy 36-byte BAM core scanner (skipping read names, CIGAR, sequence, base qualities, and auxiliary tags) to accelerate:
   - `colliebam flagstat` (default text, `-O tsv`, `-O json`, `-@/--threads`)
   - `colliebam view -c` (fast filtered counting with `-@`, `-f`, `-F`, `-G`, `--rf`, `-q`, and `-o`)
   - `colliebam idxstats` (single-pass BAI meta-bin scan plus header-only BAM reference read)
3. **Transparent fallback and escape hatch**: Any CRAM, SAM, stdin (`-`), remote URL, region query, missing/CSI index, unhandled filter option, or corrupt input returns sentinel `-2` and runs unmodified upstream `samtools 1.25`. Setting `COLLIEBAM_FORCE_UPSTREAM=1` forces unmodified upstream execution for all subcommands.
4. **Advisory `--memory-budget <SIZE>` on `colliebam sort`**: Accepts human-readable total memory budgets such as `512M`, `2G`, `4GiB`, or `1.5G` and computes a safe per-thread `-m` limit dividing the budget across active sort threads after reserving runtime, BGZF queue, and `bam1_tag`/sort-scratch overhead. This keeps multi-threaded sorts within `8 / 16 / 32 GiB` unified-memory machines instead of allocating upstream's default `768 MiB` per thread.

## Build and verify from source

Prerequisites: C compiler (`clang` or `gcc`), `make`, Rust toolchain (`cargo`), `zlib`, `libbz2`, `liblzma`, and `libdeflate` (`brew install libdeflate` on macOS, `sudo apt-get install libdeflate-dev` on Ubuntu).

```bash
# Build colliebam with mandatory libdeflate and Rust colliebam-core
./scripts/build_colliebam.sh

# Run Rust unit tests
cargo test --release --manifest-path crates/colliebam-core/Cargo.toml

# Run differential parity checks against COLLIEBAM_FORCE_UPSTREAM=1
python3 tests/ci_colliebam_parity.py --colliebam ./colliebam
```

## License and upstream attribution

CollieBAM preserves the upstream MIT/Expat license in `LICENSE` (and Modified 3-Clause BSD for `htslib-1.25/cram/`). See `THIRD_PARTY_NOTICES.md` for pinned upstream SAMtools 1.25 and HTSlib 1.25 commit SHAs and the full permissive Cargo dependency inventory (11 external crates, 0 copyleft).
