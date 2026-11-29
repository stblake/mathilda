#!/bin/sh
# notebook.sh -- build the Mathilda Notebook app (frontend/, Tauri) around a
# released kernel bundle.
#
# USAGE
#   tools/package/notebook.sh <platform> <kernel bundle root> <outdir>
#
#   <platform>            linux-x86_64 | macos-arm64 | macos-x86_64 | windows-x86_64
#   <kernel bundle root>  an unpacked package.sh archive (bin/, lib/, share/)
#
# The app's kernel IS the released one: the same binary, with the same bundled
# libraries and module tree, that tools/package/smoke.sh has already passed. It
# is not rebuilt (frontend/build-sidecar.sh builds a development kernel linked
# against the build machine's own libraries, which would run nowhere else).
#
# Layout inside the app (Tauri's externalBin + resources):
#
#   sidecar    Linux   usr/bin/mathilda                 (.deb and AppImage)
#              macOS   Mathilda.app/Contents/MacOS/mathilda
#              Windows <install dir>\mathilda.exe
#   resources  Linux   usr/lib/Mathilda/{internal,kernel-lib}
#              macOS   Mathilda.app/Contents/Resources/{internal,kernel-lib}
#              Windows <install dir>\{internal,kernel-lib}
#
# `internal` is the kernel bundle's share/mathilda/internal, which the app
# hands the kernel as MATHILDA_HOME (frontend/src-tauri/src/kernel.rs).
# `kernel-lib` holds its shared libraries; the sidecar's own load path is
# rewritten to reach it (RUNPATH on Linux, @executable_path on macOS), and on
# Windows the app puts it on the kernel's PATH.
#
# Outputs, in <outdir>:
#   mathilda-notebook-linux-x86_64.AppImage   mathilda-notebook-linux-x86_64.deb
#   mathilda-notebook-macos-<arch>.dmg        mathilda-notebook-windows-x86_64-setup.exe
#
# Needs Node (npm) and Rust (cargo); Linux also the WebKitGTK development
# packages (release.yml installs them) and patchelf.
set -eu

say() { printf '==> %s\n' "$*"; }
die() { printf 'notebook.sh: error: %s\n' "$*" >&2; exit 1; }

[ $# -eq 3 ] || die "usage: $0 <platform> <kernel bundle root> <outdir>"
PLATFORM=$1
KROOT=$(cd "$2" && pwd)
mkdir -p "$3"
OUTDIR=$(cd "$3" && pwd)
REPO=$(cd "$(dirname "$0")/../.." && pwd)
FE="$REPO/frontend"
TAURI="$FE/src-tauri"

# The bundle directory Tauri resolves resources against on Linux is
# usr/lib/<productName> (tauri-utils platform::resource_dir).
PRODUCT=$(sed -n 's/^ *"productName": *"\([^"]*\)".*/\1/p' "$TAURI/tauri.conf.json")
[ -n "$PRODUCT" ] || die "no productName in tauri.conf.json"

VERSION=$(sed -n 's/^#define[[:space:]]*MATHILDA_VERSION_STRING[[:space:]]*"\(.*\)".*/\1/p' "$REPO/src/version.h")
[ -n "$VERSION" ] || die "cannot read the version from src/version.h"

command -v rustc >/dev/null 2>&1 || die "rustc not found"
command -v npm >/dev/null 2>&1 || die "npm not found"
TRIPLE=$(rustc -vV | sed -n 's/^host: //p')
[ -n "$TRIPLE" ] || die "cannot read rustc's host triple"

[ -f "$KROOT/share/mathilda/internal/init.m" ] || die "$KROOT is not a kernel bundle (no share/mathilda/internal)"

say "Mathilda Notebook $VERSION, $PLATFORM ($TRIPLE), kernel from $KROOT"

# --- The sidecar and its resources -------------------------------------------
rm -rf "$TAURI/kernel-lib" "$TAURI/kernel-internal"
mkdir -p "$TAURI/binaries" "$TAURI/kernel-lib"
rm -f "$TAURI"/binaries/mathilda-*
cp -R "$KROOT/share/mathilda/internal" "$TAURI/kernel-internal"

case "$PLATFORM" in
    linux-*)
        command -v patchelf >/dev/null 2>&1 || die "patchelf not found"
        SIDECAR="$TAURI/binaries/mathilda-$TRIPLE"
        cp "$KROOT/bin/Mathilda" "$SIDECAR"
        cp -R "$KROOT/lib/." "$TAURI/kernel-lib/"
        # usr/bin/mathilda -> usr/lib/<product>/kernel-lib. The libraries keep
        # their own $ORIGIN (and glibc-hwcaps/x86-64-v3 its $ORIGIN/../..).
        # shellcheck disable=SC2016
        patchelf --set-rpath "\$ORIGIN/../lib/$PRODUCT/kernel-lib" "$SIDECAR"
        BUNDLES=deb,appimage ;;
    macos-*)
        SIDECAR="$TAURI/binaries/mathilda-$TRIPLE"
        cp "$KROOT/bin/Mathilda" "$SIDECAR"
        cp -R "$KROOT/lib/." "$TAURI/kernel-lib/"
        # Contents/MacOS/mathilda -> Contents/Resources/kernel-lib. Library-to-
        # library references are @loader_path and need no change.
        for ref in $(otool -L "$SIDECAR" | tail -n +2 | awk '{print $1}'); do
            case "$ref" in
                @executable_path/../lib/*)
                    install_name_tool -change "$ref" \
                        "@executable_path/../Resources/kernel-lib/${ref#@executable_path/../lib/}" "$SIDECAR" ;;
            esac
        done
        if otool -L "$SIDECAR" | tail -n +2 | awk '{print $1}' | grep -E '^(@executable_path/\.\./lib/|/opt/|/usr/local/)'; then
            die "the sidecar still references a path outside the app"
        fi
        codesign --force --sign - "$SIDECAR"
        BUNDLES=dmg ;;
    windows-*)
        SIDECAR="$TAURI/binaries/mathilda-$TRIPLE.exe"
        cp "$KROOT/bin/Mathilda.exe" "$SIDECAR"
        for f in "$KROOT"/bin/*.dll; do
            [ -f "$f" ] && cp "$f" "$TAURI/kernel-lib/"
        done
        BUNDLES=nsis ;;
    *) die "unknown platform $PLATFORM" ;;
esac
say "sidecar: $SIDECAR"
say "kernel-lib: $(ls "$TAURI/kernel-lib" | wc -l | tr -d ' ') files"

# --- The release configuration, merged over tauri.conf.json ------------------
# (RFC 7396 merge: null removes the development mapping of the repo's
# src/internal, so the app carries exactly the kernel bundle's module tree.)
# macOS: ad-hoc signed ("-") and WITHOUT the hardened runtime. The hardened
# runtime is for notarization, which an ad-hoc app cannot have; under it,
# library validation refuses every ad-hoc-signed dylib in kernel-lib ("mapping
# process and mapped file (non-platform) have different Team IDs") and the
# kernel dies at launch.
# The version is the kernel's: 0.6913 -> 0.6913.0 (Tauri needs semver).
CONF="$OUTDIR/tauri.release.json"
cat >"$CONF" <<EOF
{
  "version": "$VERSION.0",
  "bundle": {
    "resources": {
      "../../src/internal": null,
      "kernel-internal": "internal",
      "kernel-lib": "kernel-lib"
    },
    "macOS": { "signingIdentity": "-", "hardenedRuntime": false }
  }
}
EOF

# --- Build --------------------------------------------------------------------
cd "$FE"
[ -d node_modules ] || npm ci
say "tauri build --bundles $BUNDLES"
npx tauri build --ci --config "$CONF" --bundles "$BUNDLES"

# --- The AppImage's kernel ----------------------------------------------------
# Tauri builds the AppImage with linuxdeploy, which treats every ELF file in the
# AppDir as its own: it rewrote the sidecar's RUNPATH to $ORIGIN/../lib and
# copied the sidecar's dependencies from the BUILD MACHINE into usr/lib -- the
# runner's generic libflint (no glibc-hwcaps copy) and, for anything on its
# exclude list (libgmp), nothing at all, leaving the system's. The .deb is
# untouched. So the AppImage is opened, the released sidecar and its kernel-lib
# and internal resources are put back exactly as staged above, every library
# linuxdeploy copied only for the kernel (one that nothing else in the AppDir
# names as DT_NEEDED) is removed, and the AppDir is repacked.
repair_appimage() {   # $1 = the AppImage, rewritten in place
    work=$(mktemp -d "${TMPDIR:-/tmp}/mathilda-nb-appimage.XXXXXX")
    (cd "$work" && "$1" --appimage-extract >/dev/null) || die "cannot extract $1"
    R="$work/squashfs-root"
    res="$R/usr/lib/$PRODUCT"
    [ -f "$R/usr/bin/mathilda" ] && [ -d "$res" ] || die "unexpected AppImage layout (no usr/bin/mathilda or usr/lib/$PRODUCT)"
    cp "$SIDECAR" "$R/usr/bin/mathilda"
    chmod 755 "$R/usr/bin/mathilda"
    rm -rf "$res/kernel-lib" "$res/internal"
    cp -R "$TAURI/kernel-lib" "$res/kernel-lib"
    cp -R "$TAURI/kernel-internal" "$res/internal"
    # What the rest of the AppDir needs, by DT_NEEDED.
    needed="$work/needed.txt"
    : >"$needed"
    find "$R" -type f ! -path "$res/kernel-lib/*" ! -path "$R/usr/bin/mathilda" | while IFS= read -r f; do
        [ "$(head -c 4 "$f" | od -An -c | tr -d ' ')" = '177ELF' ] || continue
        readelf -d "$f" 2>/dev/null | sed -n 's/.*(NEEDED).*\[\(.*\)\]/\1/p'
    done | sort -u >"$needed"
    removed=0
    for f in "$res"/kernel-lib/*; do
        [ -f "$f" ] || continue
        b=$(basename "$f")
        if [ -f "$R/usr/lib/$b" ] && ! grep -qx "$b" "$needed"; then
            rm -f "$R/usr/lib/$b"
            removed=$((removed + 1))
        fi
    done
    say "AppImage: sidecar and kernel-lib restored; $removed kernel-only copies removed from usr/lib"
    tool=$("$REPO/tools/package/fetch-appimagetool.sh" "$work/tool")
    rm -f "$1"
    ARCH=x86_64 APPIMAGE_EXTRACT_AND_RUN=1 "$tool" --no-appstream "$R" "$1" >"$work/appimagetool.log" 2>&1 \
        || { cat "$work/appimagetool.log" >&2; die "appimagetool failed"; }
    rm -rf "$work"
}

# --- Collect, under stable names ----------------------------------------------
B="$TAURI/target/release/bundle"
pick() {   # $1 = glob, $2 = output name
    # shellcheck disable=SC2086  # the glob is meant to expand
    set -- $1 "$2"
    [ $# -eq 2 ] && [ -f "$1" ] || die "expected exactly one bundle matching the pattern, got: $*"
    cp "$1" "$OUTDIR/$2"
    say "$OUTDIR/$2"
}
case "$PLATFORM" in
    linux-*)
        pick "$B/deb/*.deb" "mathilda-notebook-$PLATFORM.deb"
        pick "$B/appimage/*.AppImage" "mathilda-notebook-$PLATFORM.AppImage"
        repair_appimage "$OUTDIR/mathilda-notebook-$PLATFORM.AppImage" ;;
    macos-*)
        pick "$B/dmg/*.dmg" "mathilda-notebook-$PLATFORM.dmg" ;;
    windows-*)
        pick "$B/nsis/*-setup.exe" "mathilda-notebook-$PLATFORM-setup.exe" ;;
esac
