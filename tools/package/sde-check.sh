#!/bin/sh
# sde-check.sh -- run an unpacked bundle on an emulated pre-AVX CPU.
#
# USAGE
#   tools/package/sde-check.sh <bundle root> <path to Intel SDE's sde / sde.exe>
#
# Every CI runner has AVX2, so a binary that needs it passes every other test
# and crashes on a user's older CPU with an illegal instruction (issue #148:
# the Windows FLINT DLL was built for AVX2; Integrate[x^2, x] died at once on
# a 2010 Core i7). Intel's Software Development Emulator runs the kernel as a
# Nehalem (-nhm: SSE4.2 + POPCNT, the x86-64-v2 baseline the release
# promises): CPUID reports that CPU, so runtime-dispatched libraries (OpenBLAS,
# GMP, FFTW, ...) and Mathilda's own *_avx2 kernels choose their baseline
# paths, and SDE stops the program at the first instruction that CPU lacks.
#
# The probe script touches each library whose code a crash could hide in --
# FLINT (mpoly, factoring, GCD), MPFR, LAPACK/BLAS, FFTW, GMP-ECM, primesieve,
# and the packed-integer kernels with AVX2 clones. Its output under SDE must be
# identical to the native run's: emulated or not, the answers are the same.
#
# check-isa.sh is the static half of this check. POSIX sh; MSYS2 and Linux.
set -eu

die() { printf 'sde-check.sh: FAIL: %s\n' "$*" >&2; exit 1; }
[ $# -eq 2 ] && [ -d "$1" ] && [ -f "$2" ] || die "usage: $0 <bundle root> <sde>"
ROOT=$(cd "$1" && pwd -P)
SDE=$2
EXE="$ROOT/bin/Mathilda"
[ -f "$EXE.exe" ] && EXE="$EXE.exe"
[ -f "$EXE" ] || die "no kernel at $EXE"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT INT TERM
# Numeric answers are rounded to integers: a BLAS or FFT kernel chosen for a
# different CPU may differ in the last bit, which is not what this tests.
cat >"$WORK/probe.m" <<'EOF'
Print[Integrate[x, x]];
Print[Integrate[x^2, x]];
Print[Integrate[1/(1 + x^3), x]];
Print[Factor[x^30 - 1]];
Print[Factor[Expand[(x^2 + y + 1) (x - y^3 + 2) (x y - 5)]]];
Print[PolynomialGCD[Expand[(x^5 + y + 1)^2 (x - y)], Expand[(x^5 + y + 1) (x + y)]]];
Print[FactorInteger[2^64 + 1]];
Print[N[Pi, 50]];
Print[Round[10^8 Eigenvalues[N[{{2, 1, 0}, {1, 3, 1}, {0, 1, 4}}]]]];
Print[Round[10^8 LinearSolve[N[{{4, 1}, {2, 3}}], N[{1, 2}]]]];
Print[Round[10^8 Abs[Fourier[N[Range[16]]]]]];
Print[BitShiftLeft[Range[32], 3]];
Print[PrimePi[10^7]];
EOF

run() {   # $1 = label; the rest = command prefix (empty: run natively)
    label=$1; shift
    st=0
    "$@" "$EXE" -file "$WORK/probe.m" >"$WORK/out.$label" 2>&1 || st=$?
    [ "$st" -eq 0 ] || { cat "$WORK/out.$label" >&2; die "$label: exited with status $st"; }
}

run native
echo "native run:"; cat "$WORK/out.native"
run sde "$SDE" -nhm --
if grep -q 'SDE-ERROR\|not valid for specified chip' "$WORK/out.sde"; then
    cat "$WORK/out.sde" >&2
    die "an instruction a Nehalem CPU lacks was executed (see above)"
fi
if ! cmp -s "$WORK/out.native" "$WORK/out.sde"; then
    diff "$WORK/out.native" "$WORK/out.sde" >&2 || true
    die "the emulated Nehalem run answered differently from the native run"
fi
echo "sde-check.sh: the bundle runs on an emulated Nehalem (x86-64-v2) and agrees with the native run"
