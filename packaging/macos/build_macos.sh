#!/usr/bin/env bash
# Build the stand-alone macOS bundle of MDATK (beta; Apple Silicon releases).
#
#   packaging/macos/build_macos.sh [--out DIR] [--work DIR] [--ffmpeg-archive FILE]
#
# Steps: PyInstaller bundle (packaging/mdatk.spec: mdatk, mdatk-gui, rnado-gui, all next to
# _internal/) -> optional FFmpeg into _internal/tools -> licence notices -> README -> bundle folder and
# zip. The programs are PyInstaller's own: no launcher script and no DYLD_LIBRARY_PATH (PyInstaller
# points the bundled .dylib files at each other).
# Result: OUT/MDATK-<version>-darwin-<arch>/ and OUT/MDATK-<version>-darwin-<arch>.zip (made with ditto,
# so permissions and symbolic links survive; default OUT: dist/), plus the unpacked bundle in
# WORK/dist/mdatk (default WORK: build/macos/).
#
# FFmpeg: BtbN's FFmpeg-Builds (used for Linux and Windows) has no macOS builds, so nothing is
# downloaded. Give a static macOS FFmpeg archive (.zip or .tar.*, with an "ffmpeg" program for this
# architecture) with --ffmpeg-archive FILE or FFMPEG_ARCHIVE=FILE, and its download location with
# FFMPEG_URL (it goes into the licence notice). Without one, MDATK uses the ffmpeg on PATH (e.g.
# Homebrew's: brew install ffmpeg) for videos.
#
# Requirements: macOS 11 or later on the architecture to build for; the Python that runs MDATK with its
# dependencies (pip install .), PyGObject + pycairo built against Homebrew's GTK 3 (brew install gtk+3
# gobject-introspection adwaita-icon-theme) and PyInstaller; barnaba + mdtraj (unless
# MDATK_NO_BARNABA=1).
#
# Environment:
#   PYTHON          interpreter to use (default: python3)
#   FFMPEG_ARCHIVE  static macOS FFmpeg archive to bundle (see above)
#   FFMPEG_URL      where that archive was downloaded from (licence notice)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG="$(dirname "$HERE")"
ROOT="$(dirname "$PKG")"
PYTHON="${PYTHON:-python3}"
OUT="$ROOT/dist"
WORK="$ROOT/build/macos"
FFMPEG_ARCHIVE="${FFMPEG_ARCHIVE:-}"
FFMPEG_URL="${FFMPEG_URL:-}"

# an absolute path without GNU realpath -m (macOS's realpath has no -m; the folder may not exist yet)
absolute() { case "$1" in /*) printf '%s\n' "$1" ;; *) printf '%s\n' "$PWD/$1" ;; esac; }

while [ $# -gt 0 ]; do
    case "$1" in
        --out) OUT="$(absolute "$2")"; shift 2 ;;
        --work) WORK="$(absolute "$2")"; shift 2 ;;
        --ffmpeg-archive) FFMPEG_ARCHIVE="$(absolute "$2")"; shift 2 ;;
        -h|--help) sed -n '2,28p' "$0"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

[ "$(uname -s)" = Darwin ] || { echo "build_macos.sh builds on macOS only" >&2; exit 2; }
cd "$ROOT"
VERSION="$("$PYTHON" -c 'import mdatk; print(mdatk.__version__)')"
ARCH="$(uname -m)"  # arm64 or x86_64
DIST="$WORK/dist/mdatk"
NAME="MDATK-$VERSION-darwin-$ARCH"
echo "== $NAME, work folder $WORK"
mkdir -p "$WORK" "$OUT"

echo "== PyInstaller"
rm -rf "$WORK/dist" "$WORK/pyinstaller"
# PyInstaller's GObject hooks look up the libraries of GLib, GTK & co by file name (libgio-2.0.0.dylib ...) and,
# on macOS, search only DYLD_LIBRARY_PATH and /usr/lib: without Homebrew's lib folder there the build stops
# ("Could not resolve any shared library of Gio 2.0", v0.1.4 on macos-15). The folder is given to the
# PyInstaller run alone; the bundle's programs need none (PyInstaller points the bundled .dylib files at each other).
BREW_LIB=""
if command -v brew >/dev/null 2>&1; then BREW_LIB="$(brew --prefix)/lib"; fi
DYLD_LIBRARY_PATH="${BREW_LIB}${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}" \
"$PYTHON" -m PyInstaller --noconfirm --clean --log-level WARN \
    --distpath "$WORK/dist" --workpath "$WORK/pyinstaller" "$PKG/mdatk.spec"
"$PYTHON" "$PKG/trim.py" "$DIST" 1 | head -n 1
for prog in mdatk mdatk-gui rnado-gui; do
    [ -x "$DIST/$prog" ] || { echo "PyInstaller made no $DIST/$prog" >&2; exit 1; }
done

FFMPEG_VERSION=""
FFMPEG_DIR=""
FFMPEG_SHA256=""
if [ -n "$FFMPEG_ARCHIVE" ]; then
    echo "== FFmpeg"
    FFMPEG_DIR="$WORK/ffmpeg"
    rm -rf "$FFMPEG_DIR" && mkdir -p "$FFMPEG_DIR"
    case "$FFMPEG_ARCHIVE" in
        *.zip) ditto -x -k "$FFMPEG_ARCHIVE" "$FFMPEG_DIR" ;;
        *) tar -C "$FFMPEG_DIR" -xf "$FFMPEG_ARCHIVE" ;;
    esac
    exe="$(find "$FFMPEG_DIR" -type f -name ffmpeg -perm -u+x | head -n 1)"
    [ -n "$exe" ] || { echo "no ffmpeg program in $FFMPEG_ARCHIVE" >&2; exit 1; }
    lipo -archs "$exe" | grep -qw "$ARCH" || { echo "$exe is not built for $ARCH ($(lipo -archs "$exe"))" >&2; exit 1; }
    mkdir -p "$DIST/_internal/tools"
    install -m 755 "$exe" "$DIST/_internal/tools/ffmpeg"
    xattr -c "$DIST/_internal/tools/ffmpeg"
    # Apple Silicon runs only signed code: an ad-hoc signature, as PyInstaller gives its own programs
    codesign --force --sign - "$DIST/_internal/tools/ffmpeg"
    FFMPEG_VERSION="$("$DIST/_internal/tools/ffmpeg" -hide_banner -version | head -n 1)"
    echo "   $FFMPEG_VERSION"
    FFMPEG_SHA256="$(shasum -a 256 "$FFMPEG_ARCHIVE" | cut -d' ' -f1)"
    echo "   sha256 $FFMPEG_SHA256"
else
    echo "== FFmpeg: none bundled (no --ffmpeg-archive); videos use the ffmpeg on PATH"
fi

echo "== licences"
"$PYTHON" "$PKG/collect_licenses.py" --dist "$DIST" --work "$WORK/pyinstaller/mdatk" \
    ${FFMPEG_DIR:+--ffmpeg-dir "$FFMPEG_DIR"} --ffmpeg-version "$FFMPEG_VERSION" \
    --ffmpeg-url "${FFMPEG_URL:-$FFMPEG_ARCHIVE}${FFMPEG_SHA256:+ (sha256 $FFMPEG_SHA256)}" > "$WORK/licenses.log"
tail -n 3 "$WORK/licenses.log"

echo "== README"
sed -e "s/@VERSION@/$VERSION/g" -e "s/@NAME@/$NAME/g" "$HERE/README-macOS.txt" > "$DIST/README.txt"

echo "== bundle folder and zip"
rm -rf "${OUT:?}/$NAME" "$OUT/$NAME.zip"
cp -a "$DIST" "$OUT/$NAME"
ditto -c -k --keepParent "$OUT/$NAME" "$OUT/$NAME.zip"
du -sh "$OUT/$NAME" | sed 's/^/   bundle (unpacked): /'
ls -l "$OUT/$NAME.zip" | awk '{print "   " $NF ": " $5 " bytes"}'
