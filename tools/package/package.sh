#!/bin/sh
# package.sh -- build a self-contained, relocatable Mathilda bundle.
#
# USAGE
#   tools/package/package.sh <platform> <outdir>
#
#   <platform>  linux-x86_64 | macos-arm64 | macos-x86_64 | windows-x86_64
#   <outdir>    where the archive is written (created if missing)
#
# Run from the repository root AFTER `make` has built ./Mathilda with the same
# flags (pass them in MAKE_ARGS, see below): `make install` is re-run into a
# staging prefix, and a changed flag set would rebuild the whole tree.
#
# ENVIRONMENT
#   MAKE       GNU make to use (default: make)
#   MAKE_ARGS  extra make arguments, word-split, e.g. "USE_GRAPHICS=0 USE_ECM=0";
#              must match the flags the tree was built with
#   BOOK_PDF   path to TheMathildaBook.pdf; copied into the bundle root. If it is
#              set it must exist. If unset, the bundle has no book and a warning
#              is printed (CI always sets it).
#
# OUTPUT
#   <outdir>/stage/mathilda/     the unpacked bundle (installer scripts reuse it)
#     bin/Mathilda[.exe]         (+ the bundled DLLs on Windows)
#     lib/                       bundled shared libraries (Linux, macOS)
#     share/mathilda/internal/   the runtime .m module tree
#     README.txt LICENSE TheMathildaBook.pdf
#   <outdir>/mathilda-<platform>.tar.gz   (Linux, macOS)
#   <outdir>/mathilda-<platform>.zip      (Windows)
#
# The bundle keeps the bin/ + share/ layout because the binary finds its module
# tree at <exedir>/../share/mathilda/internal/ (src/loadmodule.c); a flat
# layout is NOT found. Asset names carry no version so download links are stable.
set -eu

die()  { printf 'package.sh: error: %s\n' "$*" >&2; exit 1; }
say()  { printf '==> %s\n' "$*"; }

[ $# -eq 2 ] || die "usage: $0 <linux-x86_64|macos-arm64|macos-x86_64|windows-x86_64> <outdir>"
PLATFORM=$1
OUTDIR=$2
case "$PLATFORM" in
    linux-x86_64)  OS=linux ;;
    macos-arm64|macos-x86_64) OS=macos ;;
    windows-x86_64) OS=windows ;;
    *) die "unknown platform '$PLATFORM'" ;;
esac

[ -f src/version.h ] && [ -f makefile ] || die "run from the repository root"
MAKE=${MAKE:-make}
MAKE_ARGS=${MAKE_ARGS:-}
BOOK_PDF=${BOOK_PDF:-}

# Same parse as the makefile's MATHILDA_VERSION_STRING.
VERSION=$(sed -n 's/^#define[[:space:]]*MATHILDA_VERSION_STRING[[:space:]]*"\(.*\)".*/\1/p' src/version.h)
[ -n "$VERSION" ] || die "could not read MATHILDA_VERSION_STRING from src/version.h"

if [ -n "$BOOK_PDF" ]; then
    [ -f "$BOOK_PDF" ] || die "BOOK_PDF=$BOOK_PDF does not exist"
fi

EXE=Mathilda
[ "$OS" = windows ] && EXE=Mathilda.exe
[ -x "$EXE" ] || die "./$EXE not found; run make first"

mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
STAGE="$OUTDIR/stage"
ROOT="$STAGE/mathilda"
rm -rf "$STAGE"
mkdir -p "$STAGE"

say "Mathilda $VERSION, platform $PLATFORM"
say "make install prefix=$ROOT $MAKE_ARGS"
# shellcheck disable=SC2086  # MAKE_ARGS is a deliberately word-split flag list
"$MAKE" -s install prefix="$ROOT" DESTDIR= $MAKE_ARGS >"$STAGE/install.log" 2>&1 || {
    cat "$STAGE/install.log" >&2; die "make install failed"; }
[ -x "$ROOT/bin/$EXE" ] || die "make install did not produce bin/$EXE"
[ -f "$ROOT/share/mathilda/internal/init.m" ] || die "make install did not produce the module tree"

# The embedding API (header, static/shared kernel library, pkg-config) is not
# part of the user package; the binary does not link libmathilda.
rm -rf "${ROOT:?}/include" "${ROOT:?}/lib"
rm -f "$ROOT/bin/libmathilda.dll"
mkdir -p "$ROOT/lib"

# ---------------------------------------------------------------------------
# Shared-library bundling. BUNDLED collects a human-readable list for the log.
BUNDLED=""
note_bundled() { BUNDLED="$BUNDLED
  $1"; }

bundle_linux() {
    command -v patchelf >/dev/null 2>&1 || die "patchelf not found (apt install patchelf)"
    # ldd already reports the transitive closure. Skip the base system:
    # glibc and its loader, the GCC runtime, X11/GL (graphics are off).
    ldd "$ROOT/bin/$EXE" >"$STAGE/ldd.txt" || die "ldd failed on bin/$EXE"
    if grep -q 'not found' "$STAGE/ldd.txt"; then
        cat "$STAGE/ldd.txt" >&2; die "unresolved libraries in the build"
    fi
    awk '$2 == "=>" && $3 ~ /^\// {print $1, $3}' "$STAGE/ldd.txt" |
    while read -r soname path; do
        case "$soname" in
            linux-vdso*|ld-linux*|libc.so*|libm.so*|libdl.so*|libpthread.so*|\
            librt.so*|libutil.so*|libresolv.so*|libgcc_s.so*|libstdc++.so*|\
            libX*|libxcb*|libGL*|libEGL*|libdrm*|libwayland*)
                continue ;;
        esac
        cp -L "$path" "$ROOT/lib/$soname"
        chmod 755 "$ROOT/lib/$soname"
        printf '%s\n' "$soname <- $path" >>"$STAGE/bundled.txt"
    done
    # $ORIGIN is for the dynamic loader, not the shell.
    # shellcheck disable=SC2016
    for f in "$ROOT"/lib/*; do
        [ -f "$f" ] || continue
        patchelf --set-rpath '$ORIGIN' "$f"
    done
    # shellcheck disable=SC2016
    patchelf --set-rpath '$ORIGIN/../lib' "$ROOT/bin/$EXE"
    # Prove the result: every dependency resolves, and the bundled ones from lib/.
    ldd "$ROOT/bin/$EXE" >"$STAGE/ldd-after.txt"
    if grep -q 'not found' "$STAGE/ldd-after.txt"; then
        cat "$STAGE/ldd-after.txt" >&2; die "bundle has unresolved libraries"
    fi
    for f in "$ROOT"/lib/*; do
        [ -f "$f" ] || continue
        b=$(basename "$f")
        # ldd prints the RUNPATH-expanded path, <root>/bin/../lib/<b>.
        grep -qE "$b => $ROOT/(bin/\.\./)?lib/$b " "$STAGE/ldd-after.txt" || {
            cat "$STAGE/ldd-after.txt" >&2; die "$b does not resolve from the bundle"; }
    done
    [ -n "${FLINT_HWCAPS_V3:-}" ] && bundle_linux_flint_v3
    return 0
}

# FLINT_HWCAPS_V3=<prefix> adds an x86-64-v3 build of the SAME FLINT version
# (tools/package/linux-deps.sh) as lib/glibc-hwcaps/x86-64-v3/<soname>. glibc
# (>= 2.33) searches that subdirectory of every library directory first on a
# CPU with x86-64-v3 (AVX2, BMI2, FMA), so such a machine gets FLINT's
# fft_small multiplication and any other x86-64 machine the generic copy.
#
# Mathilda is compiled against the generic headers and runs against either
# library, so every FLINT symbol the bundle IMPORTS (the binary and each
# bundled library) must be defined by the v3 copy; a missing one would be a
# load failure on exactly the machines CI does not run on, so it is checked
# here. (A plain superset check is too strict: FLINT makes a few undeclared
# internal helpers, e.g. _fmpz_mod_pow_ui, `static` in its fft_small
# configuration, so they are exported by the generic library only, and no
# program can call them.)
bundle_linux_flint_v3() {
    gen=$(ls "$ROOT"/lib/libflint.so.* 2>/dev/null | head -n 1)
    [ -n "$gen" ] || die "FLINT_HWCAPS_V3 is set but no libflint was bundled"
    so=$(basename "$gen")
    v3="$FLINT_HWCAPS_V3/lib/$so"
    [ -f "$v3" ] || die "no $so in $FLINT_HWCAPS_V3/lib (a different FLINT version?)"
    defined() { nm -D --defined-only "$1" | awk '{print $3}' | sed 's/@.*//' | sort -u; }
    defined "$gen" >"$STAGE/flint-generic.syms"
    defined "$v3" >"$STAGE/flint-v3.syms"
    # What the bundle takes from FLINT: its undefined symbols that the generic
    # libflint defines.
    for f in "$ROOT/bin/$EXE" "$ROOT"/lib/*; do
        [ -f "$f" ] && [ "$f" != "$gen" ] || continue
        nm -D --undefined-only "$f" | awk '{print $2}' | sed 's/@.*//'
    done | sort -u | comm -12 - "$STAGE/flint-generic.syms" >"$STAGE/flint-imported.syms"
    [ -s "$STAGE/flint-imported.syms" ] || die "the bundle imports nothing from $so?"
    lost=$(comm -23 "$STAGE/flint-imported.syms" "$STAGE/flint-v3.syms" | head -n 20)
    [ -z "$lost" ] || die "the x86-64-v3 $so lacks symbols the bundle imports:
$lost"
    say "x86-64-v3 $so defines all $(wc -l <"$STAGE/flint-imported.syms" | tr -d ' ') FLINT symbols the bundle imports"
    mkdir -p "$ROOT/lib/glibc-hwcaps/x86-64-v3"
    cp -L "$v3" "$ROOT/lib/glibc-hwcaps/x86-64-v3/$so"
    chmod 755 "$ROOT/lib/glibc-hwcaps/x86-64-v3/$so"
    # Its dependencies (GMP, MPFR) are the bundled ones two levels up.
    # shellcheck disable=SC2016
    patchelf --set-rpath '$ORIGIN/../..' "$ROOT/lib/glibc-hwcaps/x86-64-v3/$so"
    printf '%s\n' "glibc-hwcaps/x86-64-v3/$so <- $v3" >>"$STAGE/bundled.txt"
}

# --- macOS ------------------------------------------------------------------
# Resolve one load command <ref>, as seen from the Mach-O file <from>, to a
# real path on this machine; prints nothing for a system library.
# The directory a staged copy was loaded from on the build machine: dyld
# resolves @loader_path (and @loader_path-relative LC_RPATHs) against the
# ORIGINAL image, not against our copy in lib/ (arm64 Homebrew's libgfortran
# finds libgcc_s through @loader_path-relative rpaths).
mac_origin_dir() {
    case "$1" in
        "$ROOT"/lib/*)
            o=$(awk -v l="$(basename "$1")" '$1 == l {print $3; exit}' "$STAGE/bundled.txt")
            [ -n "$o" ] && { dirname "$o"; return 0; } ;;
    esac
    dirname "$1"
}

mac_resolve() {
    ref=$1 from=$2
    base=$(mac_origin_dir "$from")
    case "$ref" in
        /usr/lib/*|/System/*) return 0 ;;
        @executable_path/*) printf '%s\n' "$ROOT/bin/${ref#@executable_path/}"; return 0 ;;
        @loader_path/*) printf '%s\n' "$base/${ref#@loader_path/}"; return 0 ;;
        @rpath/*)
            leaf=${ref#@rpath/}
            # Already bundled under that name: the same library.
            if [ -f "$ROOT/lib/$leaf" ]; then printf '%s\n' "$ROOT/lib/$leaf"; return 0; fi
            # The referencing file's own LC_RPATHs (relative ones against its
            # original location, before and after resolving symlinks), then
            # the Homebrew prefix.
            rbase=$( (cd "$base" 2>/dev/null && pwd -P) || printf '%s' "$base")
            for rp in $(otool -l "$from" | awk '/cmd LC_RPATH/ {getline; getline; print $2}') \
                      "${HOMEBREW_PREFIX:-}/lib" /opt/homebrew/lib /usr/local/lib; do
                for b in "$base" "$rbase"; do
                    case "$rp" in
                        @loader_path*) cand="$b${rp#@loader_path}" ;;
                        @executable_path*) cand="$ROOT/bin${rp#@executable_path}" ;;
                        *) cand=$rp ;;
                    esac
                    if [ -f "$cand/$leaf" ]; then printf '%s\n' "$cand/$leaf"; return 0; fi
                done
            done
            die "cannot resolve $ref referenced by $from" ;;
        /*) printf '%s\n' "$ref"; return 0 ;;
        *) die "unexpected load command '$ref' in $from" ;;
    esac
}

# The dependent libraries of a Mach-O file (skips its own install name).
mac_deps() {
    id=$(otool -D "$1" | tail -n +2)
    otool -L "$1" | tail -n +2 | awk '{print $1}' | while read -r d; do
        [ "$d" = "$id" ] && continue
        printf '%s\n' "$d"
    done
}

bundle_macos() {
    command -v otool >/dev/null 2>&1 || die "otool not found (install the Xcode command line tools)"
    # Worklist: copy every non-system dependency into lib/, by the leaf name
    # of the load command that names it (that is what we rewrite it to).
    todo="$ROOT/bin/$EXE"
    while [ -n "$todo" ]; do
        next=""
        for f in $todo; do
            for ref in $(mac_deps "$f"); do
                real=$(mac_resolve "$ref" "$f")
                [ -n "$real" ] || continue
                leaf=$(basename "$ref")
                case "$real" in "$ROOT"/*) continue ;; esac
                [ -f "$real" ] || die "$ref (from $f) resolves to missing $real"
                if [ ! -f "$ROOT/lib/$leaf" ]; then
                    cp -L "$real" "$ROOT/lib/$leaf"
                    chmod 755 "$ROOT/lib/$leaf"
                    printf '%s\n' "$leaf <- $real" >>"$STAGE/bundled.txt"
                    next="$next $ROOT/lib/$leaf"
                fi
            done
        done
        todo=$next
    done

    # Rewrite every non-system reference to the bundled copy.
    for f in "$ROOT/bin/$EXE" "$ROOT"/lib/*; do
        [ -f "$f" ] || continue
        if [ "$f" = "$ROOT/bin/$EXE" ]; then
            prefix='@executable_path/../lib'
        else
            prefix='@loader_path'
            install_name_tool -id "@rpath/$(basename "$f")" "$f" 2>>"$STAGE/int.log"
        fi
        for ref in $(mac_deps "$f"); do
            case "$ref" in /usr/lib/*|/System/*) continue ;; esac
            leaf=$(basename "$ref")
            [ -f "$ROOT/lib/$leaf" ] || die "$ref (from $f) was not bundled"
            install_name_tool -change "$ref" "$prefix/$leaf" "$f" 2>>"$STAGE/int.log"
        done
        # Drop LC_RPATHs into the build machine; nothing uses @rpath any more
        # except the ids, which no one loads by.
        for rp in $(otool -l "$f" | awk '/cmd LC_RPATH/ {getline; getline; print $2}'); do
            case "$rp" in
                @*) ;;
                *) install_name_tool -delete_rpath "$rp" "$f" 2>>"$STAGE/int.log" ;;
            esac
        done
    done
    # Rewriting invalidated the signatures; arm64 dyld refuses unsigned code.
    for f in "$ROOT"/lib/* "$ROOT/bin/$EXE"; do
        [ -f "$f" ] || continue
        codesign --force --sign - "$f" 2>>"$STAGE/codesign.log" || {
            cat "$STAGE/codesign.log" >&2; die "codesign failed on $f"; }
    done
    # Assert: no reference into the build machine's package prefixes remains.
    leaks=""
    for f in "$ROOT/bin/$EXE" "$ROOT"/lib/*; do
        [ -f "$f" ] || continue
        bad=$(otool -L "$f" | tail -n +2 | awk '{print $1}' | grep -E '^(/opt/|/usr/local/)' || true)
        [ -n "$bad" ] && leaks="$leaks
$f: $bad"
        bad=$(otool -l "$f" | awk '/cmd LC_RPATH/ {getline; getline; print $2}' | grep -E '^(/opt/|/usr/local/)' || true)
        [ -n "$bad" ] && leaks="$leaks
$f (rpath): $bad"
    done
    [ -z "$leaks" ] || die "build-machine paths remain:$leaks"
}

bundle_windows() {
    command -v ldd >/dev/null 2>&1 || die "ldd not found (run under the MSYS2 UCRT64 shell)"
    mp=${MINGW_PREFIX:-/ucrt64}
    ldd "$ROOT/bin/$EXE" >"$STAGE/ldd.txt" || die "ldd failed on bin/$EXE"
    if grep -q 'not found' "$STAGE/ldd.txt"; then
        cat "$STAGE/ldd.txt" >&2; die "unresolved DLLs in the build"
    fi
    # Windows searches the executable's directory first, so the DLLs go in bin/.
    awk '$2 == "=>" {print $1, $3}' "$STAGE/ldd.txt" |
    while read -r dll path; do
        case "$path" in
            "$mp"/bin/*)
                cp "$path" "$ROOT/bin/$dll"
                printf '%s\n' "$dll <- $path" >>"$STAGE/bundled.txt" ;;
        esac
    done
    rmdir "$ROOT/lib" 2>/dev/null || true
}

: >"$STAGE/bundled.txt"
case "$OS" in
    linux)   bundle_linux ;;
    macos)   bundle_macos ;;
    windows) bundle_windows ;;
esac
rmdir "$ROOT/lib" 2>/dev/null || true
while read -r line; do note_bundled "$line"; done <"$STAGE/bundled.txt"

# ---------------------------------------------------------------------------
# Documentation.
cp LICENSE "$ROOT/LICENSE"
if [ -n "$BOOK_PDF" ]; then
    cp "$BOOK_PDF" "$ROOT/TheMathildaBook.pdf"
else
    printf 'package.sh: warning: BOOK_PDF not set; the bundle has no TheMathildaBook.pdf\n' >&2
fi
COMMIT=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)

case "$OS" in
    windows) RUN='  bin\Mathilda.exe                 interactive session (pipe mode in a non-console)
  bin\Mathilda.exe -file script.m  run a script' ;;
    *)       RUN='  bin/Mathilda                 interactive session
  bin/Mathilda -file script.m  run a script' ;;
esac

{
    printf 'Mathilda %s (%s), commit %s\n' "$VERSION" "$PLATFORM" "$COMMIT"
    printf '%s\n' \
'' \
'Mathilda is a symbolic computer algebra system. https://github.com/stblake/mathilda' \
'Documentation: https://stblake.github.io/mathilda/' \
'' \
'RUNNING' "$RUN" \
'' \
'LAYOUT' \
'  bin/                       the executable' \
'  lib/                       bundled shared libraries (Linux, macOS)' \
'  share/mathilda/internal/   the runtime module tree; keep it beside bin/' \
'  TheMathildaBook.pdf        The Mathilda Book' \
'' \
'The directory is relocatable: move it anywhere, but keep bin/ and share/ (and' \
'lib/) together. The executable finds its modules at ../share/mathilda/internal' \
'relative to itself, so no environment variable is needed.' \
''
    case "$OS" in
        macos) printf '%s\n' \
'MACOS' \
'  The binaries are ad-hoc signed and not notarized. If Gatekeeper refuses to' \
'  run them, clear the quarantine flag once:' \
'      xattr -dr com.apple.quarantine /path/to/mathilda' \
'  (for the .pkg installer: right-click it in Finder and choose Open).' \
'' ;;
        windows) printf '%s\n' \
'WINDOWS' \
'  Built with MSYS2 UCRT64. The DLLs beside Mathilda.exe are required.' \
'  Readline line editing is not available on Windows.' \
'' ;;
    esac
    printf 'BUNDLED LIBRARIES%s\n' "${BUNDLED:-
  (none)}"
} >"$ROOT/README.txt"

say "bundled:${BUNDLED:-  (none)}"

# Extended attributes (e.g. a quarantine flag on the book) would travel as
# AppleDouble ._ files in a .pkg payload. Signatures live in the Mach-O, not
# in xattrs, so clearing them is safe.
if [ "$OS" = macos ]; then xattr -cr "$ROOT"; fi

# ---------------------------------------------------------------------------
# Archive. The archive holds a single top-level mathilda/ directory.
case "$OS" in
    windows)
        ARCHIVE="$OUTDIR/mathilda-$PLATFORM.zip"
        rm -f "$ARCHIVE"
        command -v zip >/dev/null 2>&1 || die "zip not found (pacman -S zip)"
        (cd "$STAGE" && zip -qr "$ARCHIVE" mathilda) ;;
    *)
        ARCHIVE="$OUTDIR/mathilda-$PLATFORM.tar.gz"
        rm -f "$ARCHIVE"
        # COPYFILE_DISABLE: no AppleDouble ._ files from bsdtar on macOS.
        (cd "$STAGE" && COPYFILE_DISABLE=1 tar -czf "$ARCHIVE" mathilda) ;;
esac
say "wrote $ARCHIVE ($(du -h "$ARCHIVE" | cut -f1))"
