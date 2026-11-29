#!/bin/sh
# linux-deps.sh -- install the libraries a released Linux Mathilda is built on.
#
# USAGE
#   tools/package/linux-deps.sh            # on ubuntu-22.04, as a sudo-capable user
#
# ONE recipe for every Linux build in the release workflow: the shipped package
# (`linux` job) and the binary that generates The Mathilda Book (`book` job).
# Both run this script, so the book's examples are computed by a binary built
# from the same sources against the same library versions as the one in the
# download; the jobs then compare `Mathilda -v` to prove it (release.yml).
#
# From apt (Ubuntu 22.04): GMP, MPFR, GMP-ECM, LAPACKE + OpenBLAS, SuiteSparse,
# PCRE2, FFTW, readline. Built from source, because 22.04's packages are too old:
#
#   FLINT 3.6.0     apt has 2.8. Built TWICE, at the same version:
#                   - generic x86-64, installed in /usr/local: what Mathilda is
#                     compiled and linked against, and what runs on any x86-64;
#                   - x86-64-v3 (AVX2, BMI2, FMA), installed in $FLINT_V3_PREFIX:
#                     FLINT's fft_small (its fast multiplication) only exists
#                     when AVX2 is enabled at compile time. package.sh ships it
#                     as lib/glibc-hwcaps/x86-64-v3/libflint.so.N, which glibc
#                     (>= 2.33) loads in place of the generic copy on a CPU that
#                     has those instructions. No CPU is excluded, none is
#                     penalised.
#                   Both are built with gcc-12: Ubuntu 22.04's gcc 11 rejects
#                   fft_small's inline assembly ("impossible constraints").
#   arpack-ng 3.9.1 apt has 3.8, whose ISO C binding lacks a_dcomplex (the
#                   makefile's ARPACK probe rejects it); installed in /usr/local.
#
# Environment: FLINT_VERSION (3.6.0), ARPACK_VERSION (3.9.1),
# FLINT_V3_PREFIX (/opt/flint-x86-64-v3), JOBS (nproc).
set -eu

FLINT_VERSION=${FLINT_VERSION:-3.6.0}
ARPACK_VERSION=${ARPACK_VERSION:-3.9.1}
FLINT_V3_PREFIX=${FLINT_V3_PREFIX:-/opt/flint-x86-64-v3}
JOBS=${JOBS:-$(nproc)}
REPO=$(cd "$(dirname "$0")/../.." && pwd)

say() { printf '==> %s\n' "$*"; }

say "apt packages"
sudo apt-get update
sudo apt-get install -y --no-install-recommends \
    gcc-12 gfortran cmake patchelf \
    libgmp-dev libmpfr-dev libreadline-dev \
    libecm-dev liblapacke-dev libopenblas-dev \
    libpcre2-dev libfftw3-dev libsuitesparse-dev
# The 3.8 ARPACK must not be found ahead of the 3.9 build.
sudo apt-get remove -y libarpack2-dev libarpack2 2>/dev/null || true

say "FLINT $FLINT_VERSION, generic x86-64 -> /usr/local"
CC=gcc-12 FLINT_VERSION=$FLINT_VERSION FLINT_FORCE=1 \
    FLINT_CONFIGURE_FLAGS="--host=x86_64-pc-linux-gnu" \
    "$REPO/tools/install-flint.sh"

say "FLINT $FLINT_VERSION, x86-64-v3 -> $FLINT_V3_PREFIX"
# FLINT picks its target CPU from the host triple, which its own config.guess
# otherwise detects as the build machine's exact model (-march=znver3, ...):
# --host=x86_64-pc-linux-gnu is the generic target, x86_64v3-pc-linux-gnu the
# x86-64-v3 one (AVX2 => fft_small). There is no --disable-arch option in
# FLINT 3; configure ignores it.
CC=gcc-12 FLINT_VERSION=$FLINT_VERSION FLINT_FORCE=1 PREFIX=$FLINT_V3_PREFIX \
    FLINT_CONFIGURE_FLAGS="--host=x86_64v3-pc-linux-gnu" \
    "$REPO/tools/install-flint.sh"
# Prove each build targets what it claims: the flags gcc records in the
# library, and fft_small present in exactly the v3 one.
check_flint() {   # $1 = prefix, $2 = expected -march, $3 = yes|no fft_small
    so=$(ls "$1"/lib/libflint.so.* | head -n 1)
    strings "$so" | grep -q -- "-march=$2 " \
        || { echo "linux-deps.sh: $so was not built with -march=$2" >&2; exit 1; }
    if grep -q '^#define FLINT_HAVE_FFT_SMALL' "$1/include/flint/flint-config.h"; then
        have=yes; else have=no; fi
    [ "$have" = "$3" ] \
        || { echo "linux-deps.sh: $so has fft_small=$have, expected $3" >&2; exit 1; }
    echo "  $so: -march=$2, fft_small=$have"
}
check_flint /usr/local x86-64 no
check_flint "$FLINT_V3_PREFIX" x86-64-v3 yes

say "arpack-ng $ARPACK_VERSION -> /usr/local"
work=$(mktemp -d)
curl -fsSL -o "$work/arpack.tar.gz" \
    "https://github.com/opencollab/arpack-ng/archive/refs/tags/$ARPACK_VERSION.tar.gz"
tar -xzf "$work/arpack.tar.gz" -C "$work"
cmake -S "$work/arpack-ng-$ARPACK_VERSION" -B "$work/build" \
    -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON \
    -DICB=ON -DMPI=OFF -DEXAMPLES=OFF -DTESTS=OFF \
    -DCMAKE_INSTALL_PREFIX=/usr/local -DCMAKE_INSTALL_LIBDIR=lib
cmake --build "$work/build" -j"$JOBS"
sudo cmake --install "$work/build"
rm -rf "$work"

sudo ldconfig
say "done"
