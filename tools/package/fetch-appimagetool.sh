#!/bin/sh
# fetch-appimagetool.sh -- download the pinned appimagetool and print its path.
#
# USAGE
#   tool=$(tools/package/fetch-appimagetool.sh <dir>)
#
# The release is pinned and checked against its published SHA-256. An
# APPIMAGETOOL already set in the environment (a local, already-trusted copy)
# is printed as is. Used by appimage.sh (the kernel AppImage) and notebook.sh
# (repacking the notebook AppImage).
set -eu

die() { printf 'fetch-appimagetool.sh: error: %s\n' "$*" >&2; exit 1; }
[ $# -eq 1 ] || die "usage: $0 <dir>"

if [ -n "${APPIMAGETOOL:-}" ]; then
    printf '%s\n' "$APPIMAGETOOL"
    exit 0
fi

TOOL_VERSION=1.9.1
TOOL_SHA256=ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0
TOOL_URL="https://github.com/AppImage/appimagetool/releases/download/$TOOL_VERSION/appimagetool-x86_64.AppImage"

mkdir -p "$1"
tool="$(cd "$1" && pwd)/appimagetool"
curl -fsSL -o "$tool" "$TOOL_URL" || die "download of $TOOL_URL failed"
got=$(sha256sum "$tool" | cut -d' ' -f1)
[ "$got" = "$TOOL_SHA256" ] || die "appimagetool checksum mismatch: $got"
chmod +x "$tool"
printf '%s\n' "$tool"
