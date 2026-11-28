#!/bin/sh
# smoke.sh -- prove an unpacked Mathilda bundle runs on its own.
#
# USAGE
#   tools/package/smoke.sh <bundle root>      # the directory holding bin/ and share/
#
# The bundle is run from an empty temporary directory with a scrubbed
# environment: MATHILDA_HOME, LD_LIBRARY_PATH, DYLD_* and the Homebrew
# variables are unset and PATH holds only the system directories, so a library
# or module the bundle forgot cannot be found by accident. Each probe exercises
# one dependency the bundle must carry:
#
#   2 + 3                      the binary starts
#   N[Pi, 50]                  MPFR
#   Factor[x^4 - 1]            the polynomial kernel (FLINT where bundled)
#   Integrate[1/(1 + x^2), x]  init.m and the lazily loaded integration packages
#   $InstallationDirectory     the module tree was found exe-relative
#
# Any LoadModule::nofile message or dynamic-loader error fails the check.
# Modelled on tools/check_install.sh. POSIX sh; Linux, macOS, MSYS2.
set -eu

die() { printf 'smoke.sh: FAIL: %s\n' "$*" >&2; exit 1; }

[ $# -eq 1 ] || die "usage: $0 <bundle root>"
[ -d "$1" ] || die "no such directory: $1"
ROOT=$(cd "$1" && pwd -P)

EXE="$ROOT/bin/Mathilda"
[ -f "$EXE.exe" ] && EXE="$EXE.exe"
[ -x "$EXE" ] || die "no executable at $ROOT/bin/Mathilda[.exe]"
[ -f "$ROOT/share/mathilda/internal/init.m" ] || die "no module tree at $ROOT/share/mathilda/internal"

# $InstallationDirectory is printed in the binary's own path syntax; on
# Windows that is a mixed C:/... path.
EXPECT_DIR=$ROOT
if command -v cygpath >/dev/null 2>&1; then EXPECT_DIR=$(cygpath -m "$ROOT"); fi

WORK=$(mktemp -d "${TMPDIR:-/tmp}/mathilda-smoke.XXXXXX")
trap 'rm -rf "$WORK"' EXIT INT TERM

cat >"$WORK/smoke.m" <<'EOF'
Print[2 + 3];
Print[N[Pi, 50]];
Print[Factor[x^4 - 1]];
Print[Integrate[1/(1 + x^2), x]];
Print[$InstallationDirectory];
EOF

# System PATH only. MSYS2 keeps /usr/bin (sh, coreutils); Windows always
# searches the executable's own directory and System32 for DLLs.
SYS_PATH=/usr/bin:/bin:/usr/sbin:/sbin
status=0
out=$(cd "$WORK" && env -i HOME="$WORK" PATH="$SYS_PATH" LANG=C \
          ${SYSTEMROOT:+SYSTEMROOT="$SYSTEMROOT"} \
          "$EXE" -file "$WORK/smoke.m" 2>&1) || status=$?

printf '%s\n' "--- output (exit $status)" "$out" "---"

[ "$status" -eq 0 ] || die "Mathilda exited with status $status"
case "$out" in
    *LoadModule::nofile*) die "a module was not found (LoadModule::nofile)" ;;
    *"error while loading shared libraries"*|*"Library not loaded"*|*dyld*|*"was not found"*)
        die "dynamic-loader error" ;;
esac

# Strip CR (Windows console output) before comparing lines.
out=$(printf '%s\n' "$out" | tr -d '\r')
expect_line() {   # $1 = line number, $2 = expected text, $3 = label
    got=$(printf '%s\n' "$out" | sed -n "$1p")
    [ "$got" = "$2" ] || die "$3: expected '$2', got '$got'"
    printf 'ok  %-22s %s\n' "$3" "$got"
}
expect_line 1 '5' 'startup'
expect_line 2 '3.1415926535897932384626433832795028841971693993751' 'N[Pi, 50] (MPFR)'
expect_line 3 '(-1 + x) (1 + x) (1 + x^2)' 'Factor'
expect_line 4 'ArcTan[x]' 'Integrate (modules)'
got=$(printf '%s\n' "$out" | sed -n 5p)
# Compare case-insensitively and separator-insensitively: on Windows the binary
# reports its native path (backslash separators) and either drive-letter case.
# shellcheck disable=SC1003,SC2018,SC2019  # ASCII drive letters; a literal backslash
lc() { printf '%s' "$1" | tr 'A-Z' 'a-z' | tr '\\' '/'; }
[ "$(lc "$got")" = "$(lc "$EXPECT_DIR")" ] \
    || die "\$InstallationDirectory: expected '$EXPECT_DIR', got '$got'"
printf 'ok  %-22s %s\n' "\$InstallationDirectory" "$got"
nlines=$(printf '%s\n' "$out" | wc -l | tr -d ' ')
[ "$nlines" -eq 5 ] || die "unexpected extra output ($nlines lines)"

echo "smoke.sh: all checks passed for $ROOT"
