#!/bin/sh
# linux-hwcaps-check.sh -- both FLINT builds in a Linux bundle load and agree.
#
# USAGE
#   tools/package/linux-hwcaps-check.sh <bundle root>
#
# A Linux bundle carries FLINT twice (package.sh, FLINT_HWCAPS_V3): the generic
# x86-64 lib/libflint.so.N and lib/glibc-hwcaps/x86-64-v3/libflint.so.N. This
# runs the kernel twice:
#
#   as is          on an x86-64-v3 machine (every GitHub runner) glibc must load
#                  the v3 copy;
#   AVX2 masked    GLIBC_TUNABLES hides AVX2 from the loader, which must then
#                  fall back to the generic copy -- what a pre-2013 CPU gets.
#
# Each run's loaded library is read from LD_DEBUG=libs, and both answer the same
# FLINT-heavy script, whose outputs must be identical: the two libraries are one
# FLINT version and must not differ in any answer.
set -eu

die() { printf 'linux-hwcaps-check.sh: FAIL: %s\n' "$*" >&2; exit 1; }
[ $# -eq 1 ] && [ -d "$1" ] || die "usage: $0 <bundle root>"
ROOT=$(cd "$1" && pwd -P)
EXE="$ROOT/bin/Mathilda"
so=$(basename "$(ls "$ROOT"/lib/libflint.so.* | head -n 1)")
[ -f "$ROOT/lib/glibc-hwcaps/x86-64-v3/$so" ] || die "no glibc-hwcaps/x86-64-v3/$so in the bundle"
grep -qw avx2 /proc/cpuinfo || die "this runner has no AVX2; cannot test the v3 copy"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT INT TERM
cat >"$WORK/flint.m" <<'EOF'
Print[Factor[x^120 - 1]];
Print[Factor[Expand[(x^50 + 3 x + 1) (x^60 - x^7 + 2) (x^3 - 5)]]];
Print[CoefficientList[Expand[(1 + 2 x + 3 x^2)^400], x][[{1, 200, 401, 650, 801}]]];
Print[PolynomialGCD[Expand[(x^40 + x + 7)^3 (x^9 - 2)], Expand[(x^40 + x + 7)^2 (x^9 + 2)]]];
Print[FactorInteger[2^128 + 1]];
Print[Det[Table[1/(i + j - 1), {i, 12}, {j, 12}]]];
c = CoefficientList[Expand[(3 + 2 x + x^2)^3000], x];
Print[{Length[c], Total[c] == 6^3000, Mod[c[[3001]], 1000000007]}];
EOF

# $1 = label, $2 = expected path fragment of the loaded libflint, $3.. = env
run_mode() {
    label=$1 want=$2; shift 2
    env "$@" LD_DEBUG=libs LD_DEBUG_OUTPUT="$WORK/ld.$label" \
        "$EXE" -file "$WORK/flint.m" >"$WORK/out.$label" 2>&1 \
        || { cat "$WORK/out.$label" >&2; die "$label: the kernel failed"; }
    loaded=$(cat "$WORK"/ld."$label".* | sed -n "s/.*calling init: \(.*$so\)\$/\1/p" | head -n 1)
    [ -n "$loaded" ] || die "$label: LD_DEBUG shows no $so being initialised"
    case "$loaded" in
        *"$want"*) printf 'ok  %-12s %s\n' "$label" "$loaded" ;;
        *) die "$label: loaded $loaded, expected a path in $want" ;;
    esac
}

run_mode x86-64-v3 "/lib/glibc-hwcaps/x86-64-v3/$so"
# The tunable's feature name gained/lost its _Usable suffix across glibc
# releases; whichever this glibc knows must yield the generic copy.
masked=""
for t in glibc.cpu.hwcaps=-AVX2 glibc.cpu.hwcaps=-AVX2_Usable; do
    if (run_mode generic "$ROOT/lib/$so" GLIBC_TUNABLES=$t) 2>/dev/null; then
        run_mode generic "$ROOT/lib/$so" GLIBC_TUNABLES=$t
        masked=$t; break
    fi
done
[ -n "$masked" ] || die "no GLIBC_TUNABLES setting made the loader fall back to the generic $so"

cat "$WORK/out.x86-64-v3"
cmp -s "$WORK/out.x86-64-v3" "$WORK/out.generic" || {
    diff "$WORK/out.x86-64-v3" "$WORK/out.generic" >&2 || true
    die "the generic and x86-64-v3 FLINT give different answers"; }
echo "linux-hwcaps-check.sh: both FLINT builds load where they should and agree ($masked)"
