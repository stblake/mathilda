#!/bin/sh
# check-isa.sh -- does an x86-64 bundle run on a CPU without AVX?
#
# USAGE
#   tools/package/check-isa.sh <bundle root>     # the directory holding bin/ (and lib/)
#
# A released Mathilda must run on any x86-64-v2 CPU (SSE4.2 + POPCNT: Intel
# Nehalem/Westmere 2008-2010, AMD Bulldozer 2011, and everything since). An
# instruction beyond that -- AVX/AVX2/AVX-512, FMA, F16C, BMI1/BMI2, LZCNT,
# MOVBE, ADX -- executed on an older CPU is an "illegal instruction" crash
# (0xc000001d on Windows, SIGILL elsewhere), and it is invisible on the build
# machine and on every CI runner, which all have AVX2. Issue #148: the MSYS2
# FLINT package is built with -DENABLE_AVX2=ON, so the first FLINT call of
# Integrate[x^2, x] died on a 2010 Core i7 at `vpxor` in mpoly_ctx_init.
#
# This disassembles the kernel and every bundled library and fails if any
# function outside a runtime-dispatched kernel contains such an instruction:
#
#   bin/Mathilda[.exe]       only functions named *_avx2 may use them: they are
#                            __attribute__((target("avx2"))) clones selected by
#                            __builtin_cpu_supports("avx2") (src/ndinteger.c,
#                            src/poly/gb_dense.c, src/poly/gb_gf2.c);
#   bin/*.dll, lib/*.so*     none may, except the libraries below, which choose
#                            their kernels from CPUID at run time by design.
#                            Their own fallbacks are not checked here (their
#                            symbol tables name only exported functions, so
#                            a static kernel cannot be told from its caller).
#
# lib/glibc-hwcaps/ is skipped: glibc loads the copy in x86-64-v3/ only on a
# CPU that has x86-64-v3 (linux-hwcaps-check.sh tests the fallback).
#
# The static scan is a gate, not a proof: a runtime-dispatched library could
# still dispatch wrongly. The Windows release therefore also runs the bundle
# under Intel SDE emulating a Nehalem CPU (sde-check.sh, release.yml's
# windows-old-cpu job).
#
# Environment: OBJDUMP (objdump). POSIX sh + awk; Linux and MSYS2.
set -eu

die() { printf 'check-isa.sh: FAIL: %s\n' "$*" >&2; exit 1; }
[ $# -eq 1 ] && [ -d "$1" ] || die "usage: $0 <bundle root>"
ROOT=$(cd "$1" && pwd -P)
OBJDUMP=${OBJDUMP:-objdump}
command -v "$OBJDUMP" >/dev/null 2>&1 || die "$OBJDUMP not found"

# Libraries allowed beyond-baseline code because they dispatch on CPUID at run
# time. Each pattern maps to a string that must occur in the file to prove the
# dispatching build (empty: the library always dispatches); without it the
# library is scanned like the rest (a plain generic build passes).
#   libopenblas   DYNAMIC_ARCH build: one kernel set per CPU, chosen at load.
#   libgmp        fat build (--enable-fat): mpn kernels chosen via __gmpn_cpuvec.
#   libfftw3      SIMD codelets registered only when CPUID reports the ISA.
#   libgfortran   matmul_*_avx/avx2/avx512f/fma variants chosen at run time.
#   libprimesieve AVX-512 sieve kernels chosen at run time.
#   libzstd       DYNAMIC_BMI2 build: the Huffman/FSE decoders are compiled twice,
#                 the *_bmi2 copies called only when ZSTD_cpuid reports BMI2.
exempt_evidence() {   # $1 = basename; prints the evidence string, or "-" if not exempt
    case "$1" in
        libopenblas*)   echo "DYNAMIC_ARCH" ;;
        libgmp*)        echo "cpuvec" ;;
        libfftw3*)      echo "" ;;
        libgfortran*)   echo "" ;;
        libprimesieve*) echo "" ;;
        libzstd*)       echo "_bmi2" ;;
        *)              echo "-" ;;
    esac
}

# Prints "<function> <mnemonic> <count>" for every function that uses an
# instruction beyond x86-64-v2, skipping functions named *_avx2.
scan() {   # $1 = file
    "$OBJDUMP" -d --no-show-raw-insn "$1" 2>/dev/null | awk '
    BEGIN {
        prefix = "^(lock|rep|repz|repe|repnz|repne|cs|ds|ss|es|fs|gs|data16|data32|addr16|addr32|notrack|bnd|rex(\\.[WRXB]+)?|rex64|\\{[a-z0-9]+\\})$"
        # VEX/EVEX (every AVX, AVX2, AVX-512, FMA, F16C mnemonic starts with v),
        # AVX-512 mask registers, BMI1, BMI2, LZCNT, MOVBE, ADX. TZCNT is
        # absent on purpose: it decodes as BSF on older CPUs, and compilers
        # emit it only where the two agree.
        ext = "^(v[a-z0-9]+|k[a-z0-9]+|(andn|bextr|blsi|blsmsk|blsr|bzhi|mulx|pdep|pext|rorx|sarx|shlx|shrx|lzcnt|movbe|adcx|adox)[bwlq]?)$"
        # Legacy (non-VEX) mnemonics that also start with v: VMX/SVM, VERR/VERW.
        legacy = "^(verr|verw|vmcall|vmlaunch|vmresume|vmxon|vmxoff|vmread[lq]?|vmwrite[lq]?|vmptrld|vmptrst|vmclear|vmfunc|vmrun|vmload|vmsave|vmmcall)$"
        fn = "?"
    }
    /^[0-9a-f]+ <.*>:$/ { fn = $2; sub(/^</, "", fn); sub(/>:$/, "", fn); next }
    /^ *[0-9a-f]+:[ \t]/ {
        line = $0; sub(/^ *[0-9a-f]+:[ \t]+/, "", line)
        n = split(line, t, /[ \t]+/)
        i = 1; while (i < n && t[i] ~ prefix) i++
        m = t[i]
        if (m ~ ext && m !~ legacy && fn !~ /_avx2$/) {
            if (!(fn in cnt)) first[fn] = m
            cnt[fn]++
        }
    }
    END { for (f in cnt) print f, first[f], cnt[f] }'
}

files=$(
    for f in "$ROOT"/bin/Mathilda "$ROOT"/bin/Mathilda.exe "$ROOT"/bin/*.dll "$ROOT"/lib/*.so*; do
        if [ -f "$f" ] && [ ! -L "$f" ]; then echo "$f"; fi
    done
)
[ -n "$files" ] || die "no kernel or libraries under $ROOT/bin or $ROOT/lib"

first=$(echo "$files" | head -n 1)
if ! "$OBJDUMP" -f "$first" 2>/dev/null | grep -qi 'x86-64'; then
    echo "check-isa.sh: $first is not x86-64; nothing to check"
    exit 0
fi

bad=0
for f in $files; do
    b=$(basename "$f")
    ev=$(exempt_evidence "$b")
    # An exempt library whose evidence is missing is not a dispatching build:
    # it is scanned like any other (a plain generic build passes).
    if [ "$ev" != "-" ] && { [ -z "$ev" ] || grep -a -q "$ev" "$f"; }; then
        printf 'ok   %-28s exempt (runtime CPU dispatch)\n' "$b"
        continue
    fi
    out=$(scan "$f" | sort -k3,3nr)
    if [ -z "$out" ]; then
        printf 'ok   %s\n' "$b"
    else
        nf=$(echo "$out" | wc -l | tr -d ' ')
        printf 'FAIL %-28s %s function(s) use instructions beyond x86-64-v2, e.g.\n' "$b" "$nf"
        echo "$out" | head -n 8 | awk '{printf "       %-48s %s (x%s)\n", $1, $2, $3}'
        bad=1
    fi
done

[ "$bad" -eq 0 ] || die "the bundle would crash with an illegal instruction on a CPU without AVX/BMI (issue #148); build the offending library for generic x86-64 or dispatch at run time"
echo "check-isa.sh: every binary in $ROOT runs on x86-64-v2"
