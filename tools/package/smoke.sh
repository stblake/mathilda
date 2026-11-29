#!/bin/sh
# smoke.sh -- prove an unpacked Mathilda bundle runs on its own.
#
# USAGE
#   tools/package/smoke.sh <bundle root>       # the directory holding bin/ and share/
#   tools/package/smoke.sh --exe <kernel> --home <internal dir> [--libpath <dir>]
#                                              # a kernel inside a notebook app bundle,
#                                              # launched the way the app launches it
#
# SMOKE_EXPECT (environment) lists the libraries this build must carry, as the
# words `Mathilda -v` names them ("FLINT ECM LAPACK SuiteSparse ARPACK FFTW
# PCRE2 Readline ..."). Each one missing from `-v` fails the check: a library
# the makefile could not find is a warning at build time and a silently slower
# or weaker binary afterwards, so the release names what it ships and holds
# every platform to its list.
#
# The kernel is run from an empty temporary directory with a scrubbed
# environment: MATHILDA_HOME, LD_LIBRARY_PATH, DYLD_* and the Homebrew
# variables are unset and PATH holds only the system directories, so a library
# or module the bundle forgot cannot be found by accident. Each probe exercises
# one dependency the bundle must carry:
#
#   2 + 3                      the binary starts
#   N[Pi, 50]                  MPFR
#   Factor[x^4 - 1]            the polynomial kernel (FLINT where bundled)
#   Integrate[1/(1 + x^2), x]  init.m and the lazily loaded integration packages
#   RegularExpression          PCRE2 (only when SMOKE_EXPECT names it)
#   $InstallationDirectory     the module tree was found exe-relative (bundle mode)
#   {"type":"ping"}            the NDJSON pipe protocol the notebook app speaks
#
# In --exe mode MATHILDA_HOME is set to --home, as the notebook app does
# (frontend/src-tauri/src/kernel.rs), and --libpath is prepended to PATH, as
# the app does on Windows for its kernel-lib resource.
#
# Any LoadModule::nofile message or dynamic-loader error fails the check.
# Modelled on tools/check_install.sh. POSIX sh; Linux, macOS, MSYS2.
set -eu

die() { printf 'smoke.sh: FAIL: %s\n' "$*" >&2; exit 1; }

EXE="" HOME_DIR="" LIBPATH="" ROOT=""
if [ "${1:-}" = "--exe" ]; then
    while [ $# -gt 0 ]; do
        case "$1" in
            --exe)     EXE=$2; shift 2 ;;
            --home)    HOME_DIR=$2; shift 2 ;;
            --libpath) LIBPATH=$2; shift 2 ;;
            *) die "unknown option $1" ;;
        esac
    done
    [ -f "$EXE" ] || die "no kernel at $EXE"
    [ -f "$HOME_DIR/init.m" ] || die "no init.m in $HOME_DIR"
    EXE=$(cd "$(dirname "$EXE")" && pwd -P)/$(basename "$EXE")
    HOME_DIR=$(cd "$HOME_DIR" && pwd -P)
else
    [ $# -eq 1 ] || die "usage: $0 <bundle root> | --exe <kernel> --home <dir> [--libpath <dir>]"
    [ -d "$1" ] || die "no such directory: $1"
    ROOT=$(cd "$1" && pwd -P)
    EXE="$ROOT/bin/Mathilda"
    [ -f "$EXE.exe" ] && EXE="$EXE.exe"
    [ -f "$ROOT/share/mathilda/internal/init.m" ] || die "no module tree at $ROOT/share/mathilda/internal"
fi
[ -x "$EXE" ] || die "$EXE is not executable"

# $InstallationDirectory is printed in the binary's own path syntax; on
# Windows that is a mixed C:/... path.
EXPECT_DIR=$ROOT
if [ -n "$ROOT" ] && command -v cygpath >/dev/null 2>&1; then EXPECT_DIR=$(cygpath -m "$ROOT"); fi

WORK=$(mktemp -d "${TMPDIR:-/tmp}/mathilda-smoke.XXXXXX")
trap 'rm -rf "$WORK"' EXIT INT TERM

# System PATH only. MSYS2 keeps /usr/bin (sh, coreutils); Windows always
# searches the executable's own directory and System32 for DLLs.
SYS_PATH=/usr/bin:/bin:/usr/sbin:/sbin
if [ -n "$LIBPATH" ]; then SYS_PATH="$LIBPATH:$SYS_PATH"; fi
run() {   # the kernel, scrubbed; arguments are passed through
    (cd "$WORK" && env -i HOME="$WORK" PATH="$SYS_PATH" LANG=C \
        ${SYSTEMROOT:+SYSTEMROOT="$SYSTEMROOT"} \
        ${HOME_DIR:+MATHILDA_HOME="$HOME_DIR"} \
        "$EXE" "$@")
}
loader_errors() {   # $1 = output, $2 = what was run
    case "$1" in
        *LoadModule::nofile*) die "$2: a module was not found (LoadModule::nofile)" ;;
        *"error while loading shared libraries"*|*"Library not loaded"*|*dyld*|*"was not found"*)
            die "$2: dynamic-loader error" ;;
    esac
}

# --- The libraries this build carries ----------------------------------------
status=0
ver=$(run -v 2>&1 | tr -d '\r') || status=$?
printf '%s\n' "--- Mathilda -v (exit $status)" "$ver" "---"
[ "$status" -eq 0 ] || die "Mathilda -v exited with status $status"
loader_errors "$ver" "Mathilda -v"
# The list inside the parentheses, one name per word: "FLINT 3.6.0" -> FLINT.
libs=$(printf '%s\n' "$ver" | sed -n 's/^Mathilda [^ ]* (\(.*\))$/\1/p' | tr ',' '\n' \
       | sed 's/^ *//' | awk '{print $1}')
[ -n "$libs" ] || die "cannot read the library list from: $ver"
missing=""
for want in ${SMOKE_EXPECT:-}; do
    printf '%s\n' "$libs" | grep -qx "$want" || missing="$missing $want"
done
[ -z "$missing" ] || die "built without:$missing (SMOKE_EXPECT='${SMOKE_EXPECT:-}')"
if [ -n "${SMOKE_EXPECT:-}" ]; then printf 'ok  %-22s %s\n' "libraries" "$SMOKE_EXPECT"; fi
case " ${SMOKE_EXPECT:-} " in *" PCRE2 "*) want_regex=1 ;; *) want_regex=0 ;; esac

# --- A script --------------------------------------------------------------
{
    echo 'Print[2 + 3];'
    echo 'Print[N[Pi, 50]];'
    echo 'Print[Factor[x^4 - 1]];'
    echo 'Print[Integrate[1/(1 + x^2), x]];'
    if [ "$want_regex" = 1 ]; then
        echo 'Print[StringReplace["abc", RegularExpression["b+"] -> "X"]];'
    fi
    # shellcheck disable=SC2016  # a Mathilda symbol, not a shell variable
    if [ -n "$ROOT" ]; then echo 'Print[$InstallationDirectory];'; fi
} >"$WORK/smoke.m"

status=0
out=$(run -file "$WORK/smoke.m" 2>&1) || status=$?
printf '%s\n' "--- output (exit $status)" "$out" "---"
[ "$status" -eq 0 ] || die "Mathilda exited with status $status"
loader_errors "$out" "the script"

# Strip CR (Windows console output) before comparing lines.
out=$(printf '%s\n' "$out" | tr -d '\r')
n=0
expect_line() {   # $1 = expected text, $2 = label
    n=$((n + 1))
    got=$(printf '%s\n' "$out" | sed -n "${n}p")
    [ "$got" = "$1" ] || die "$2: expected '$1', got '$got'"
    printf 'ok  %-22s %s\n' "$2" "$got"
}
expect_line '5' 'startup'
expect_line '3.1415926535897932384626433832795028841971693993751' 'N[Pi, 50] (MPFR)'
expect_line '(-1 + x) (1 + x) (1 + x^2)' 'Factor'
expect_line 'ArcTan[x]' 'Integrate (modules)'
if [ "$want_regex" = 1 ]; then expect_line 'aXc' 'RegularExpression'; fi
if [ -n "$ROOT" ]; then
    n=$((n + 1))
    got=$(printf '%s\n' "$out" | sed -n "${n}p")
    # Compare case-insensitively and separator-insensitively: on Windows the binary
    # reports its native path (backslash separators) and either drive-letter case.
    # shellcheck disable=SC1003,SC2018,SC2019  # ASCII drive letters; a literal backslash
    lc() { printf '%s' "$1" | tr 'A-Z' 'a-z' | tr '\\' '/'; }
    [ "$(lc "$got")" = "$(lc "$EXPECT_DIR")" ] \
        || die "\$InstallationDirectory: expected '$EXPECT_DIR', got '$got'"
    printf 'ok  %-22s %s\n' "\$InstallationDirectory" "$got"
fi
nlines=$(printf '%s\n' "$out" | wc -l | tr -d ' ')
[ "$nlines" -eq "$n" ] || die "unexpected extra output ($nlines lines, expected $n)"

# --- The notebook's protocol: a non-tty stdin selects NDJSON pipe mode --------
status=0
pong=$(printf '{"type":"ping"}\n' | run 2>&1) || status=$?
pong=$(printf '%s\n' "$pong" | tr -d '\r')
[ "$status" -eq 0 ] || die "pipe mode exited with status $status: $pong"
loader_errors "$pong" "pipe mode"
case "$pong" in
    *'"pong"'*) printf 'ok  %-22s %s\n' "pipe protocol" "$(printf '%s\n' "$pong" | head -n 1)" ;;
    *) die "pipe mode: no pong in: $pong" ;;
esac

echo "smoke.sh: all checks passed for ${ROOT:-$EXE}"
