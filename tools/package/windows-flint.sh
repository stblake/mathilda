#!/bin/sh
# windows-flint.sh -- build the FLINT a released Windows Mathilda ships.
#
# USAGE
#   tools/package/windows-flint.sh        # in an MSYS2 UCRT64 shell
#
# The MSYS2 package (mingw-w64-ucrt-x86_64-flint) is configured with
# -DENABLE_AVX2=ON, so its libflint DLL is compiled with -mavx2 -mfma
# throughout -- not just fft_small but every function, down to
# mpoly_ctx_init. FLINT does not dispatch on CPUID, so the DLL raises
# 0xc000001d (illegal instruction) on the first FLINT call on any CPU without
# AVX2: issue #148, where Integrate[x^2, x] crashed on a Core i7 L 620 (2010).
#
# This builds the same FLINT version from source, the same way MSYS2 does
# (CMake + Ninja, shared, into $MINGW_PREFIX, so the DLL keeps its name and
# tools/package/package.sh bundles it unchanged), with AVX2/AVX-512 and -march
# off. FLINT's CMake build adds -mpopcnt by itself, so the result targets
# x86-64-v2 (SSE4.2 + POPCNT), the release's baseline. The cost is fft_small,
# FLINT's AVX2 FFT for very large products: Windows has no counterpart of the
# Linux bundle's glibc-hwcaps/x86-64-v3 copy, which loads the AVX2 build only
# on CPUs that can run it.
#
# Link-time optimisation is off, as in MSYS2's recipe (which turns it off for
# GCC only). FLINT's CMake enables IPO whenever the compiler supports it, and a
# GCC-LTO libflint links with an import library whose every export is DATA,
# without the jmp thunks that code exports get (FLINT marks nothing dllexport,
# so ld exports everything, and from LTO objects it evidently cannot tell
# code from data). Each `call fmpz_set_mpz` in Mathilda.exe is then resolved by
# auto-import as a 32-bit runtime pseudo-relocation -- 24,063 of them, to 992
# FLINT functions -- and the process dies before main ("32 bit pseudo
# relocation ... out of range") whenever high-entropy ASLR loads the DLL more
# than 2 GB from the exe, which on Windows 10/11 is every time. Without IPO the
# exe has no pseudo-relocations at all. check-pseudo-relocs.py below fails the
# build on the DLL's own; the release workflow runs it on Mathilda.exe and on
# the whole bundle.
#
# Environment: FLINT_VERSION (3.6.0, the Linux release's version), JOBS (4),
# FLINT_CACHE (unset). FLINT_CACHE names a directory that keeps the installed
# files as a tarball: when it holds one for this FLINT_VERSION it is unpacked
# into the prefix instead of rebuilding (eight minutes on a runner), and when
# it does not, the fresh install is saved there. build.yml's Windows FLINT job
# restores the directory with actions/cache; the release always rebuilds. The
# checks at the end run either way.
set -eu

FLINT_VERSION=${FLINT_VERSION:-3.6.0}
JOBS=${JOBS:-4}
PREFIX=${MINGW_PREFIX:?run this in an MSYS2 UCRT64 shell}

say() { printf '==> %s\n' "$*"; }
die() { printf 'windows-flint.sh: %s\n' "$*" >&2; exit 1; }

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT INT TERM
tarball="flint-$FLINT_VERSION.tar.gz"

# The MSYS2 package must not be installed alongside: its AVX2 DLL has the same
# name, and anything that pulled it in would put it back on the next update.
if pacman -Q "${MINGW_PACKAGE_PREFIX:-mingw-w64-ucrt-x86_64}-flint" >/dev/null 2>&1; then
    say "removing the MSYS2 FLINT package (built for AVX2)"
    pacman -Rdd --noconfirm "${MINGW_PACKAGE_PREFIX:-mingw-w64-ucrt-x86_64}-flint"
fi

cached=""
if [ -n "${FLINT_CACHE:-}" ]; then
    cached="$FLINT_CACHE/flint-$FLINT_VERSION-install.tar"
fi
if [ -n "$cached" ] && [ -f "$cached" ]; then
    say "FLINT $FLINT_VERSION (generic x86-64) from $cached -> $PREFIX"
    tar -xf "$cached" -C "$PREFIX"
else
    say "FLINT $FLINT_VERSION (generic x86-64) -> $PREFIX"
    curl -fsSL -o "$work/$tarball" \
        "https://github.com/flintlib/flint/releases/download/v$FLINT_VERSION/$tarball" \
        || curl -fsSL -o "$work/$tarball" "https://flintlib.org/download/$tarball" \
        || die "could not download $tarball"
    tar -xzf "$work/$tarball" -C "$work"

    # cmake.exe is a native Windows program: hand it Windows paths.
    src=$(cygpath -m "$work/flint-$FLINT_VERSION")
    bld=$(cygpath -m "$work/build")
    cmake -S "$src" -B "$bld" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="$(cygpath -m "$PREFIX")" \
        -DBUILD_SHARED_LIBS=ON \
        -DBUILD_TESTING=OFF \
        -DENABLE_ARCH=NO \
        -DENABLE_AVX2=OFF \
        -DENABLE_AVX512=OFF \
        -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF
    cmake --build "$bld" -j "$JOBS"
    cmake --install "$bld"
    if [ -n "$cached" ]; then
        # install_manifest.txt lists every installed file by its Windows path.
        pfx=$(cygpath -m "$PREFIX")
        sed "s|^$pfx/||" "$work/build/install_manifest.txt" > "$work/files"
        mkdir -p "$FLINT_CACHE"
        tar -cf "$cached" -C "$PREFIX" -T "$work/files"
        say "saved the install to $cached"
    fi
fi

# Prove the build is what it claims: no fft_small (it exists only with AVX2),
# and no -mavx*/-march in the flags pkg-config hands to Mathilda's build.
cfg="$PREFIX/include/flint/flint-config.h"
[ -f "$cfg" ] || die "no $cfg after the install"
# The autotools header spells "off" as "#undef FLINT_HAVE_FFT_SMALL", the CMake
# one (#cmakedefine01) as "#define FLINT_HAVE_FFT_SMALL 0"; FLINT tests it with
# #if, so only a nonzero value means fft_small was built.
if grep -Eq '^#define FLINT_HAVE_FFT_SMALL([[:space:]]+[1-9]|[[:space:]]*$)' "$cfg"; then
    die "$cfg defines FLINT_HAVE_FFT_SMALL: this FLINT was built with AVX2"
fi
flags=$(pkg-config --cflags flint)
case " $flags " in
    *-mavx*|*-march=*|*-mfma*) die "pkg-config --cflags flint carries CPU flags: $flags" ;;
esac
# No 32-bit pseudo-relocations (auto-imported data reached RIP-relatively):
# see the IPO note at the top.
dll=$(ls "$PREFIX"/bin/libflint*.dll 2>/dev/null | head -n 1)
[ -n "$dll" ] || die "no libflint DLL in $PREFIX/bin after the install"
python "$(dirname "$0")/check-pseudo-relocs.py" "$dll" \
    || die "$dll has 32-bit pseudo-relocations: it cannot load under ASLR"
echo "  FLINT $(pkg-config --modversion flint): fft_small=no, cflags='$flags'"
