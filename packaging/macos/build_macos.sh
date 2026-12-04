#!/usr/bin/env bash
# Build the stand-alone macOS bundle of MDATK.
#
#   packaging/macos/build_macos.sh [--out DIR] [--work DIR] [--no-ffmpeg]
#
# Steps: application icons (MDATK, RNAdo) -> PyInstaller bundle (packaging/mdatk.spec: mdatk,
# rnado-gui) -> FFmpeg into _internal/tools -> launcher scripts -> licence notices -> bundle folder.
# Result: OUT/MDATK-<version>-darwin-<arch>/ (a flat bundle folder with mdatk, mdatk-gui,
# rnado-gui, _internal/, licenses/, etc.).
#
# Requirements: the Python that runs MDATK with its dependencies, GTK 3 + PyGObject from Homebrew,
# and PyInstaller; barnaba + mdtraj (unless MDATK_NO_BARNABA=1); curl, tar, xz.
# Build on macOS 11.0 (Big Sur) or later. For Apple Silicon, build on arm64; for Intel, build on x86_64.
#
# Environment:
#   PYTHON          interpreter to use (default: python3)
#   FFMPEG_URL      static FFmpeg archive (.tar.xz); default depends on ARCH
#   FFMPEG_ARCHIVE  local copy of that archive instead of downloading it

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG="$(dirname "$HERE")"
ROOT="$(dirname "$PKG")"
PYTHON="${PYTHON:-python3}"
OUT="$ROOT/dist"
WORK="$ROOT/build/macos"
WITH_FFMPEG=1
FFMPEG_BRANCH="${FFMPEG_BRANCH:-8.1}"
ARCH="$(uname -m)"

# Select the FFmpeg URL based on architecture
if [ "$ARCH" = "arm64" ]; then
    FFMPEG_URL="${FFMPEG_URL:-https://github.com/BtbN/FFmpeg-Builds/releases/download/latest/ffmpeg-n${FFMPEG_BRANCH}-latest-macos-arm64-gpl-${FFMPEG_BRANCH}.tar.xz}"
else
    FFMPEG_URL="${FFMPEG_URL:-https://github.com/BtbN/FFmpeg-Builds/releases/download/latest/ffmpeg-n${FFMPEG_BRANCH}-latest-macos-intel-gpl-${FFMPEG_BRANCH}.tar.xz}"
fi

while [ $# -gt 0 ]; do
    case "$1" in
        --out) OUT="$(realpath -m "$2")"; shift 2 ;;
        --work) WORK="$(realpath -m "$2")"; shift 2 ;;
        --no-ffmpeg) WITH_FFMPEG=0; shift ;;
        -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

cd "$ROOT"
VERSION="$("$PYTHON" -c 'import mdatk; print(mdatk.__version__)')"
DIST="$WORK/dist/mdatk"
NAME="MDATK-$VERSION-darwin-$ARCH"
echo "== $NAME, work folder $WORK"
mkdir -p "$WORK" "$OUT"

echo "== icons"
"$PYTHON" "$PKG/make_icon.py" "$WORK/icons"
# make_icon.py writes mdatk.png and rnado.png (the launcher needs these for reference)

echo "== PyInstaller"
rm -rf "$WORK/dist" "$WORK/pyinstaller"
MDATK_ICON_DIR="$WORK/icons" "$PYTHON" -m PyInstaller --noconfirm --clean --log-level WARN \
    --distpath "$WORK/dist" --workpath "$WORK/pyinstaller" "$PKG/mdatk.spec"
"$PYTHON" "$PKG/trim.py" "$DIST" 1 | head -n 1

# PyInstaller on macOS produces a bundle in _internal/ with the frozen Python app.
# The output directory DIST/mdatk/ contains:
#   mdatk             console entry
#   mdatk-gui         GUI entry (on macOS, no console)
#   rnado-gui         RNAdo entry (no console)
#   _internal/        bundled shared libraries, Python framework, package data

FFMPEG_VERSION=""
FFMPEG_DIR=""
FFMPEG_SHA256=""
if [ "$WITH_FFMPEG" = 1 ]; then
    echo "== FFmpeg"
    archive="${FFMPEG_ARCHIVE:-}"
    if [ -z "$archive" ]; then
        archive="$WORK/ffmpeg.tar.xz"
        # a dated autobuild instead of the moving "latest" link, so the licence notice stays valid
        FFMPEG_URL="$("$PYTHON" "$PKG/pin_ffmpeg_url.py" "$FFMPEG_URL")"
        if ! curl -fsSL --retry 3 -o "$archive" "$FFMPEG_URL"; then
            # Fall back to the master build for the architecture
            if [ "$ARCH" = "arm64" ]; then
                FFMPEG_URL="https://github.com/BtbN/FFmpeg-Builds/releases/download/latest/ffmpeg-master-latest-macos-arm64-gpl.tar.xz"
            else
                FFMPEG_URL="https://github.com/BtbN/FFmpeg-Builds/releases/download/latest/ffmpeg-master-latest-macos-intel-gpl.tar.xz"
            fi
            echo "   n$FFMPEG_BRANCH build not available, using $FFMPEG_URL"
            curl -fsSL --retry 3 -o "$archive" "$FFMPEG_URL"
        fi
    fi
    FFMPEG_DIR="$WORK/ffmpeg"
    rm -rf "$FFMPEG_DIR" && mkdir -p "$FFMPEG_DIR"
    tar -C "$FFMPEG_DIR" -xf "$archive"
    
    # FFmpeg macOS builds from BtbN may have different internal structures.
    # Try several common layouts:
    exe="$(find "$FFMPEG_DIR" -type f -name 'ffmpeg' -o -name 'ffmpeg.exe' | head -n 1)"
    if [ -z "$exe" ]; then
        # Some builds extract to a nested directory with bin/ffmpeg
        exe="$(find "$FFMPEG_DIR" -type f -path '*/bin/ffmpeg' | head -n 1)"
    fi
    [ -n "$exe" ] || { echo "no ffmpeg binary found in $archive" >&2; exit 1; }
    
    mkdir -p "$DIST/_internal/tools"
    cp "$exe" "$DIST/_internal/tools/ffmpeg"
    FFMPEG_VERSION="$("$DIST/_internal/tools/ffmpeg" -hide_banner -version 2>&1 | head -n 1)"
    echo "   $FFMPEG_VERSION"
    FFMPEG_SHA256="$(sha256sum "$archive" | cut -d' ' -f1)"
    echo "   sha256 $FFMPEG_SHA256"
fi

echo "== licence notices"
"$PYTHON" "$PKG/collect_licenses.py" --dist "$DIST" --work "$WORK/pyinstaller/mdatk" \
    ${FFMPEG_DIR:+--ffmpeg-dir "$FFMPEG_DIR"} --ffmpeg-version "$FFMPEG_VERSION" \
    --ffmpeg-url "${FFMPEG_ARCHIVE:-$FFMPEG_URL}${FFMPEG_SHA256:+ (sha256 $FFMPEG_SHA256)}" > "$WORK/licenses.log"
tail -n 3 "$WORK/licenses.log"

echo "== launcher scripts"
# Copy the launcher script template to the bundle root for each program
LAUNCHER="$HERE/launch_macos.sh"
for prog in mdatk mdatk-gui rnado-gui; do
    cp "$LAUNCHER" "$DIST/$prog"
    chmod +x "$DIST/$prog"
    echo "   $prog -> _internal/$prog"
done

echo "== icons (bundle)"
# Copy the PNG icons into the bundle for reference (not used by the launcher, but included
# for users who want to create .app bundles or desktop shortcuts manually)
if [ -f "$WORK/icons/mdatk.png" ]; then
    mkdir -p "$DIST/icons"
    cp "$WORK/icons/mdatk.png" "$DIST/icons/mdatk.png"
    cp "$WORK/icons/rnado.png" "$DIST/icons/rnado.png" 2>/dev/null || true
fi

echo "== README"
cat > "$DIST/README.txt" << 'README'
MDATK stand-alone macOS bundle

This folder contains a stand-alone MDATK build for macOS. No Python, Homebrew, or
virtual environment is required to run it.

Programs:
  ./mdatk-gui [PROJECT]          GTK 3 interface (windowed)
  ./mdatk-gui project.mdatk.toml Open GUI with a project
  ./rnado-gui [PROJECT]          RNAdo workflow planner (windowed)
  ./mdatk <command> [args]       Command line interface

FFmpeg is bundled in _internal/tools/ffmpeg.

To add to PATH:
  ln -s $(pwd)/mdatk-gui ~/bin/mdatk-gui
  ln -s $(pwd)/rnado-gui ~/bin/rnado
  ln -s $(pwd)/mdatk ~/bin/mdatk

Licences are in licenses/. THIRD_PARTY_NOTICES.txt lists every component.

MDATK source: https://github.com/htchamblee/MDATK
README

# Copy the main MDATK license
cp "$ROOT/LICENSE" "$DIST/LICENSE.txt"

echo "== done"
du -sh "$DIST" | sed 's/^/   bundle (unpacked): /'
echo "   Output: $OUT/$NAME/"
cp -a "$DIST" "$OUT/$NAME"
echo "   Copied to: $OUT/$NAME/"
