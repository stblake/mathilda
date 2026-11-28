#!/bin/sh
# macos-pkg.sh -- wrap a staged bundle in an unsigned macOS installer package.
#
# USAGE
#   tools/package/macos-pkg.sh <bundle root> <arch> <outdir>
#
#   <bundle root>  the staged tree package.sh leaves at <outdir>/stage/mathilda
#   <arch>         arm64 | x86_64 (names the output)
#
# The payload is installed at /usr/local/mathilda/ (bin/, lib/, share/,
# README.txt, LICENSE, TheMathildaBook.pdf), and the postinstall script
# (tools/package/macos/postinstall) links /usr/local/bin/Mathilda to it.
# Output: <outdir>/mathilda-macos-<arch>.pkg
#
# The package is NOT signed or notarized (no Developer ID is available), so
# Gatekeeper asks for confirmation: right-click the .pkg and choose Open, or
# `xattr -d com.apple.quarantine mathilda-macos-<arch>.pkg` first.
set -eu

die() { printf 'macos-pkg.sh: error: %s\n' "$*" >&2; exit 1; }

[ $# -eq 3 ] || die "usage: $0 <bundle root> <arm64|x86_64> <outdir>"
SRC=$1 ARCH=$2 OUTDIR=$3
case "$ARCH" in arm64|x86_64) ;; *) die "unknown arch '$ARCH'" ;; esac
[ -x "$SRC/bin/Mathilda" ] || die "$SRC/bin/Mathilda not found; run package.sh first"
command -v pkgbuild >/dev/null 2>&1 || die "pkgbuild not found"
command -v productbuild >/dev/null 2>&1 || die "productbuild not found"

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
VERSION=$(sed -n 's/^#define[[:space:]]*MATHILDA_VERSION_STRING[[:space:]]*"\(.*\)".*/\1/p' "$REPO/src/version.h")
[ -n "$VERSION" ] || die "could not read the version from src/version.h"

mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
WORK=$(mktemp -d "${TMPDIR:-/tmp}/mathilda-pkg.XXXXXX")
trap 'rm -rf "$WORK"' EXIT INT TERM

mkdir -p "$WORK/root/usr/local" "$WORK/scripts"
cp -R "$SRC" "$WORK/root/usr/local/mathilda"
# Extended attributes (quarantine, Finder info) would be stored as ._ files.
xattr -cr "$WORK/root"
cp "$HERE/macos/postinstall" "$WORK/scripts/postinstall"
chmod 755 "$WORK/scripts/postinstall"

ID=io.github.stblake.mathilda
pkgbuild --root "$WORK/root" --install-location / \
         --identifier "$ID" --version "$VERSION" \
         --scripts "$WORK/scripts" \
         "$WORK/mathilda-component.pkg"
OUT="$OUTDIR/mathilda-macos-$ARCH.pkg"
rm -f "$OUT"
productbuild --identifier "$ID" --version "$VERSION" \
             --package "$WORK/mathilda-component.pkg" "$OUT"
printf '==> wrote %s (%s)\n' "$OUT" "$(du -h "$OUT" | cut -f1)"
