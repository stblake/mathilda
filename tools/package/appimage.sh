#!/bin/sh
# appimage.sh -- turn a staged Linux bundle into an AppImage.
#
# USAGE
#   tools/package/appimage.sh <bundle root> <outdir>
#
#   <bundle root>  the staged tree package.sh leaves at <outdir>/stage/mathilda
#                  (its binary already has RUNPATH $ORIGIN/../lib)
#
# AppDir layout:
#   AppRun                        execs usr/bin/Mathilda "$@"
#   mathilda.desktop, mathilda.png
#   usr/bin/Mathilda
#   usr/lib/                      the bundled shared libraries
#   usr/share/mathilda/internal/  the module tree (found exe-relative)
#   usr/share/doc/mathilda/       README.txt, LICENSE, TheMathildaBook.pdf
#
# appimagetool is downloaded at a pinned release and checked against its
# published SHA-256 (override APPIMAGETOOL with a local, already-trusted copy).
# Output: <outdir>/mathilda-linux-x86_64.AppImage
set -eu

die() { printf 'appimage.sh: error: %s\n' "$*" >&2; exit 1; }

[ $# -eq 2 ] || die "usage: $0 <bundle root> <outdir>"
SRC=$1 OUTDIR=$2
[ -x "$SRC/bin/Mathilda" ] || die "$SRC/bin/Mathilda not found; run package.sh first"

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
# The icon is the desktop app's (the docs site carries no raster logo).
ICON="$REPO/frontend/src-tauri/icons/128x128@2x.png"
[ -f "$ICON" ] || die "icon $ICON not found"

TOOL_VERSION=1.9.1
TOOL_SHA256=ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0
TOOL_URL="https://github.com/AppImage/appimagetool/releases/download/$TOOL_VERSION/appimagetool-x86_64.AppImage"

mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
WORK=$(mktemp -d "${TMPDIR:-/tmp}/mathilda-appimage.XXXXXX")
trap 'rm -rf "$WORK"' EXIT INT TERM

if [ -z "${APPIMAGETOOL:-}" ]; then
    APPIMAGETOOL="$WORK/appimagetool"
    curl -fsSL -o "$APPIMAGETOOL" "$TOOL_URL" || die "download of $TOOL_URL failed"
    got=$(sha256sum "$APPIMAGETOOL" | cut -d' ' -f1)
    [ "$got" = "$TOOL_SHA256" ] || die "appimagetool checksum mismatch: $got"
    chmod +x "$APPIMAGETOOL"
fi

APPDIR="$WORK/Mathilda.AppDir"
mkdir -p "$APPDIR/usr/share/doc/mathilda"
cp -R "$SRC/bin" "$APPDIR/usr/bin"
if [ -d "$SRC/lib" ]; then cp -R "$SRC/lib" "$APPDIR/usr/lib"; fi
cp -R "$SRC/share/mathilda" "$APPDIR/usr/share/mathilda"
for f in README.txt LICENSE TheMathildaBook.pdf; do
    if [ -f "$SRC/$f" ]; then cp "$SRC/$f" "$APPDIR/usr/share/doc/mathilda/$f"; fi
done
cp "$HERE/appimage/AppRun" "$APPDIR/AppRun"
chmod 755 "$APPDIR/AppRun"
cp "$HERE/appimage/mathilda.desktop" "$APPDIR/mathilda.desktop"
cp "$ICON" "$APPDIR/mathilda.png"

OUT="$OUTDIR/mathilda-linux-x86_64.AppImage"
rm -f "$OUT"
# Extract-and-run: CI runners and containers usually lack FUSE.
ARCH=x86_64 APPIMAGE_EXTRACT_AND_RUN=1 "$APPIMAGETOOL" --no-appstream "$APPDIR" "$OUT"
[ -f "$OUT" ] || die "appimagetool produced no output"
printf '==> wrote %s (%s)\n' "$OUT" "$(du -h "$OUT" | cut -f1)"
