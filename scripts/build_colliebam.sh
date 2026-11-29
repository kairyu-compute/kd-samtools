#!/usr/bin/env bash
set -euo pipefail

# Build CollieBAM 0.1.0rc1 with mandatory libdeflate linkage in bundled htslib-1.25,
# htscodecs NEON/SIMD support, -O3 optimization, and the Rust colliebam-core static library.

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

EXTRA_CPPFLAGS=""
EXTRA_LDFLAGS=""

if [ -n "${LIBDEFLATE_PREFIX:-}" ]; then
    EXTRA_CPPFLAGS="-I${LIBDEFLATE_PREFIX}/include"
    EXTRA_LDFLAGS="-L${LIBDEFLATE_PREFIX}/lib"
elif command -v brew >/dev/null 2>&1 && brew --prefix libdeflate >/dev/null 2>&1; then
    BREW_LD="$(brew --prefix libdeflate)"
    EXTRA_CPPFLAGS="-I${BREW_LD}/include"
    EXTRA_LDFLAGS="-L${BREW_LD}/lib"
elif [ -d "/opt/homebrew/opt/libdeflate/include" ]; then
    EXTRA_CPPFLAGS="-I/opt/homebrew/opt/libdeflate/include"
    EXTRA_LDFLAGS="-L/opt/homebrew/opt/libdeflate/lib"
elif [ -d "/usr/local/opt/libdeflate/include" ]; then
    EXTRA_CPPFLAGS="-I/usr/local/opt/libdeflate/include"
    EXTRA_LDFLAGS="-L/usr/local/opt/libdeflate/lib"
fi

# Pass --with-libdeflate so bundled htslib-1.25 fails loudly if libdeflate is unavailable.
./configure \
    --without-curses \
    --with-libdeflate \
    --disable-libcurl \
    --disable-gcs \
    --disable-s3 \
    CFLAGS="-O3 ${CFLAGS:-}" \
    CPPFLAGS="${EXTRA_CPPFLAGS} ${CPPFLAGS:-}" \
    LDFLAGS="${EXTRA_LDFLAGS} ${LDFLAGS:-}"

JOBS="$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
make -j"${JOBS}" colliebam

# Confirm mandatory libdeflate linkage is active in the resulting binary.
if ! ./colliebam --version | grep -q "libdeflate=yes"; then
    echo "ERROR: colliebam was built without libdeflate=yes in htslib!" >&2
    ./colliebam --version >&2
    exit 1
fi

echo "Built colliebam successfully:"
./colliebam --version | head -n 5
