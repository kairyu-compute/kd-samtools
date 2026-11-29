# Third-Party Notices for CollieBAM 0.1.0rc1

CollieBAM 0.1.0rc1 is an optimized flavor of upstream SAMtools 1.25 and HTSlib 1.25, licensed under the MIT/Expat License (see `LICENSE`). All upstream copyright holders and permissive licenses are preserved verbatim.

## Upstream C/C++ Components

1. **SAMtools 1.25**
   - Repository: https://github.com/samtools/samtools
   - Tag: `1.25` (tag SHA `17b11c98dba4f877975a6e0de4150ca850164f47`, commit SHA `7162950d0988480faeddeb49f03520737e13a9c4`)
   - Release archive: `samtools-1.25.tar.bz2` (SHA-256 `8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1`)
   - License: MIT/Expat (`LICENSE`)
   - Copyright: Copyright (C) 2008-2026 Genome Research Ltd., with portions copyrighted by the Broad Institute and contributors as noted in source files.

2. **HTSlib 1.25** (bundled under `htslib-1.25/`)
   - Repository: https://github.com/samtools/htslib
   - Tag: `1.25` (tag SHA `c47ecce850186a26ebe540f707c391f19a521da8`, commit SHA `20b9f2a85371732a10f4ea285b9708ceb2dd41e2`)
   - License: MIT/Expat for files outside `cram/`; Modified 3-Clause BSD for files inside `cram/` (`htslib-1.25/LICENSE`). Includes bundled `htscodecs 1.6.7` (BSD-3-Clause).
   - Copyright: Copyright (C) 2012-2026 Genome Research Ltd.

3. **LZ4** (bundled under `lz4/` from upstream SAMtools)
   - License: BSD-2-Clause (`lz4/LICENSE`).

4. **libdeflate** (mandatory system/Homebrew link in HTSlib and vendored inside `libdeflate-sys 1.26.1`)
   - Repository: https://github.com/ebiggers/libdeflate
   - License: MIT (`libdeflate-sys` crate wrapper is Apache-2.0).

## Rust Cargo Dependencies (`crates/colliebam-core`, 11 external crates, 0 copyleft)

Resolved from `crates/colliebam-core/Cargo.lock`:

| Crate | Version | License | Role |
| :--- | :--- | :--- | :--- |
| `cc` | `1.12.0` | MIT OR Apache-2.0 | Build-time C compiler driver for `libdeflate-sys` |
| `crossbeam-deque` | `0.8.8` | MIT OR Apache-2.0 | Work-stealing deque used by `rayon-core` |
| `crossbeam-epoch` | `0.9.21` | MIT OR Apache-2.0 | Epoch memory reclamation used by `crossbeam-deque` |
| `crossbeam-utils` | `0.8.23` | MIT OR Apache-2.0 | Concurrency utilities used by `crossbeam-*` |
| `either` | `1.19.0` | MIT OR Apache-2.0 | Sum type used by `rayon` |
| `find-msvc-tools` | `0.1.16` | MIT OR Apache-2.0 | Build-time toolchain helper used by `cc` |
| `libdeflate-sys` | `1.26.1` | Apache-2.0 (vendored `libdeflate`: MIT) | Low-level bindings and static `libdeflate` build |
| `libdeflater` | `1.26.1` | Apache-2.0 | Safe Rust BGZF gzip/deflate decompression bindings |
| `rayon` | `1.12.0` | MIT OR Apache-2.0 | Parallel BGZF block decompression |
| `rayon-core` | `1.13.0` | MIT OR Apache-2.0 | Scoped thread pool runtime for `rayon` |
| `shlex` | `2.0.1` | MIT OR Apache-2.0 | Build-time argument quoting used by `cc` |
