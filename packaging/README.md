# Stand-alone builds (Linux AppImage, Windows, macOS)

This folder builds MDATK as programs that need no Python, conda or virtual environment:

| Build | File | Status |
|---|---|---|
| Linux x86-64 | `MDATK-<version>-x86_64.AppImage` | built on Rocky Linux 9, runs on Ubuntu 22.04 / RHEL 9 and newer |
| Windows 10/11 x64 | `MDATK-<version>-windows-x64.zip`, `MDATK-<version>-windows-x64-setup.exe` | **beta, untested** on real machines (CI smoke test only) |
| macOS 15+ Apple Silicon | `MDATK-<version>-darwin-arm64.zip` (a bundle folder, no `.app`) | **beta, untested** on real machines; no FFmpeg bundled |

All are [PyInstaller](https://pyinstaller.org) "one-folder" bundles of the MDATK source tree
with Python 3.12, GTK 3 + PyGObject, NumPy, SciPy, Matplotlib, MDAnalysis, Barnaba (+ mdtraj)
and (Linux, Windows) a static GPL build of FFmpeg. The GitHub Actions workflow `.github/workflows/release.yml`
builds, tests and publishes them (see [CI](#ci-and-releases)). Each build holds two programs:
MDATK (analysis and videos) and **RNAdo**, the workflow planner for RNA MD set-ups, as a program of
its own (see [RNAdo](#rnado)).

## Files

| File | Purpose |
|---|---|
| `mdatk.spec` | PyInstaller spec: one Analysis, the `mdatk` console program (+ `mdatk-gui`: Windows, without console, and macOS) and `rnado-gui` (RNAdo, windowed); bundles `mdatk/assets` |
| `entry_cli.py`, `entry_gui.py` | entry scripts; call `mdatk.frozen.setup()` first, then `mdatk.cli.main` |
| `entry_rnado.py` | entry script of `rnado-gui`: `mdatk.frozen.setup()`, then `mdatk.gui.rnado.main` with every argument |
| `trim.py` | what the builds leave out (module excludes, data/library filters); `python packaging/trim.py DIR` prints a size report |
| `make_icon.py` | draws the MDATK icon (PNG + ICO) with Pillow at build time; puts `rnado.ico` together from the committed RNAdo PNGs; `--assets` redraws the committed `mdatk/assets/mdatk-icon-<size>.png` (the icons of `mdatk desktop install`) |
| `make_rnado_art.py` | draws the RNAdo logo, wordmark banner and icons (`mdatk/assets`, committed) from MDATK's own A-form RNA model; run it after changing the art |
| `collect_licenses.py` | writes `licenses/` into the bundle: licence files of every bundled Python distribution, system package copyright files (dpkg / rpm / pacman / Homebrew), FFmpeg notice, `THIRD_PARTY_NOTICES.txt` |
| `notices/FFMPEG.txt` | FFmpeg licence / source notice template |
| `smoke_test.py` | tests a finished build (`--version`, `demo`, `analyze`, `render`, barnaba, GUI and RNAdo start); stdlib only |
| `linux/build_appimage.sh` | the Linux build: PyInstaller → FFmpeg → licences → AppDir → `appimagetool` |
| `linux/AppRun` | AppImage entry point: no argument or a project file → GUI, `rnado ...` (or a link named `rnado`) → `mdatk rnado ...` (RNAdo, or a workflow action: `rnado write ...`), otherwise the command line; adds the `_internal/fallback` folder of each Wayland library the host lacks to the library path |
| `linux/check_glibc.sh` | newest glibc symbol version the bundle needs (RHEL 9 = 2.34) |
| `windows/build_windows.sh` | the Windows build, in an MSYS2 UCRT64 shell (optionally installs the dependencies) |
| `windows/mdatk.iss` | Inno Setup installer (per-user by default, optional PATH entry; Start-menu entries and optional desktop shortcuts for MDATK and RNAdo) |
| `windows/README-Windows.txt` | `README.txt` of the Windows build |
| `macos/build_macos.sh` | the macOS build: PyInstaller → optional FFmpeg → licences → README → bundle folder and zip |
| `macos/README-macOS.txt` | the `README.txt` of the macOS bundle (first start, quarantine, PATH, FFmpeg) |

Frozen-app support inside the package is in `mdatk/frozen.py`: the bundled FFmpeg
(`_internal/tools/ffmpeg[.exe]`) goes in front of `PATH`, programs MDATK starts (generated
scripts, the file manager, cpptraj) get an environment without the bundle's GTK / library
settings, and MDAnalysis' warning about the (deliberately left out) netCDF4 is silenced. On macOS
nothing more is needed: PyInstaller points the bundle's `.dylib` files at each other, so
`DYLD_LIBRARY_PATH` is not set (and a bundle folder in it is removed for the programs MDATK
starts). The GI typelib path, GDK pixbuf loaders and GSettings schemas are set up by PyInstaller's
own runtime hooks. On Windows (`mdatk/workflows/runner.py`, `runner_problem()`), MDATK writes workflow
scripts but does not run them; the GUI's *Run* explains that they run on Linux, a cluster or WSL.

## Building locally

### Linux AppImage

Build on the **oldest** distribution the AppImage must support (glibc is not bundled): releases
are built in a `rockylinux:9` container (glibc 2.34) with Rocky's own Python 3.12 and GTK 3. A
build on a newer system works on that system but not on older ones (`check_glibc.sh` tells).

```bash
# Rocky / Alma / RHEL 9 (as root, or with sudo)
dnf install -y dnf-plugins-core && dnf config-manager --set-enabled crb
dnf install -y python3.12 python3.12-devel python3.12-pip gcc pkgconf-pkg-config \
    gobject-introspection-devel cairo-devel cairo-gobject-devel gtk3 librsvg2 \
    adwaita-icon-theme xorg-x11-server-Xvfb xorg-x11-xauth binutils file tar xz
# (Ubuntu / Debian instead: apt install libgirepository1.0-dev libcairo2-dev pkg-config
#  gir1.2-gtk-3.0 librsvg2-common adwaita-icon-theme xvfb binutils)
python3.12 -m venv /tmp/mdatk-build && . /tmp/mdatk-build/bin/activate
pip install "PyGObject<3.51" pycairo pyinstaller        # PyGObject 3.51+ needs GLib 2.80
pip install . && pip uninstall -y mdatk                  # MDATK's dependencies only
pip install mdtraj future && pip install --no-deps barnaba
PYTHON=python packaging/linux/build_appimage.sh          # -> dist/MDATK-<version>-x86_64.AppImage
packaging/linux/check_glibc.sh build/appimage/dist/mdatk 2.34
xvfb-run -a python packaging/smoke_test.py dist/MDATK-*-x86_64.AppImage --render --bundled-ffmpeg --barnaba --gui 15 \
    --rnado 15
```

Options: `--work DIR` (default `build/appimage`, holds the unpacked bundle `dist/mdatk`),
`--out DIR` (default `dist`), `--no-ffmpeg`; environment `FFMPEG_ARCHIVE` (use a local FFmpeg
archive), `FFMPEG_URL`, `APPIMAGETOOL`, `APPIMAGETOOL_VERSION` (default 1.9.1),
`MDATK_NO_BARNABA=1`, `MDATK_NO_TRIM=1` (keep everything, to measure the trimming).

### Windows

In an [MSYS2](https://www.msys2.org) **UCRT64** shell, from the repository folder:

```bash
packaging/windows/build_windows.sh --install-deps   # first time: pacman + pip dependencies
packaging/windows/build_windows.sh                  # later builds
```

`--install-deps` installs Python, GTK 3, PyGObject, NumPy, SciPy, Matplotlib and PyInstaller
from MSYS2 and builds MDAnalysis, mdtraj and barnaba with pip (MSYS2's Python has no wheels; if
mdtraj or barnaba fail to build, the bundle is made without barnaba). MSYS2's GCC 14+ treats some
old C as errors that MDAnalysis still contains, so the script relaxes them for these builds
(`CFLAGS=-Wno-error=implicit-function-declaration ...`). The installer is made when
Inno Setup 6 (`ISCC.exe`) is installed. Test from PowerShell or cmd, **not** from the MSYS2 shell
(its `PATH` would hide DLLs missing from the bundle):
`python packaging\smoke_test.py build\windows\dist\mdatk\mdatk.exe --render --bundled-ffmpeg`.

### macOS

On a Mac of the architecture to build for (releases: Apple Silicon, macOS 15), from the repository
folder, with a Python 3.12 that is not Homebrew's own (python.org or `actions/setup-python`):

```bash
brew install gtk+3 gobject-introspection adwaita-icon-theme pkg-config
python3 -m pip install "PyGObject>=3.42,<3.51" "pycairo>=1.20" pyinstaller   # built against Homebrew's GTK
python3 -m pip install . && python3 -m pip uninstall -y mdatk   # MDATK's dependencies; the bundle uses the source
python3 -m pip install mdtraj future && python3 -m pip install --no-deps barnaba
packaging/macos/build_macos.sh       # -> dist/MDATK-<version>-darwin-<arch>/ and .zip
```

Options: `--work DIR` (default `build/macos`, holds the unpacked bundle `dist/mdatk/`), `--out DIR`
(default `dist`), `--ffmpeg-archive FILE` (environment `FFMPEG_ARCHIVE`; `FFMPEG_URL` names where it came
from); `MDATK_NO_BARNABA=1`, `MDATK_NO_TRIM=1`.

The bundle is a folder with PyInstaller's own programs `mdatk`, `mdatk-gui` and `rnado-gui` next to
`_internal/` (no launcher script, no `DYLD_LIBRARY_PATH`), zipped with `ditto` so that permissions and
symbolic links survive. **FFmpeg**: BtbN's FFmpeg-Builds (Linux, Windows) has no macOS builds, so none
is downloaded; `--ffmpeg-archive` bundles a static macOS FFmpeg of your choice (checked to be built for
the architecture and signed ad hoc), otherwise videos use the ffmpeg on `PATH` (`brew install ffmpeg`).
The build is not signed with a Developer ID or notarized: users clear the download mark once
(`xattr -dr com.apple.quarantine <folder>`, see `README.txt` of the bundle).

Test: `python3 packaging/smoke_test.py dist/MDATK-*-darwin-*/mdatk --render --gui 20 --rnado 20`
(`--render` needs an ffmpeg; `--bundled-ffmpeg` only for a build with `--ffmpeg-archive`).

## CI and releases

`.github/workflows/release.yml` runs on a pushed tag `v*` (publishing a GitHub release with a
new tag pushes one), on pushes to any branch that change `packaging/` or the workflow, and on
manual dispatch:

1. **appimage** (`rockylinux:9` container, Rocky's Python 3.12 and GTK 3): build, glibc check
   (fails if anything needs more than 2.34), smoke test including the GUI and RNAdo under Xvfb.
2. **rhel9** and **ubuntu2204**: the same smoke test of the AppImage on a clean `rockylinux:9`
   container (no GTK installed) and on Ubuntu 22.04.
3. **windows** (windows-2022, MSYS2 UCRT64): build zip + installer, smoke test (`--version`,
   `demo`, `analyze`, headless `render`) with only the bundle's DLLs.
4. **macos-arm64** (macos-15, beta): build the bundle and its zip, smoke test (`--version`, `demo`,
   `analyze`, `render` with Homebrew's ffmpeg, installed after the build, the GUI and RNAdo).
5. **release** (tags only): attaches the AppImage, the Windows files, the macOS zip and `SHA256SUMS.txt` to the
   GitHub release; the notes mark Windows as *beta, untested*. It runs only when the Linux and Windows jobs
   passed, so a failed build there leaves the release without files instead of half-filled: fix the
   build and publish a new tag. The macOS job (beta) is not required: when it fails, or is cancelled
   because GitHub had no macOS arm64 runner free, the release goes out without the macOS zip and its
   notes say so; re-running the run's failed jobs (Actions -> the run -> Re-run failed jobs) adds the
   zip, the checksums and the macOS notes once the macOS job passes.

Branch and manual runs only upload the files as workflow artifacts. The actions are pinned to commit SHAs
(versions in the comments); the FFmpeg download is BtbN's current `n8.1` "gpl" build (falls back
to the `master` build when BtbN drops the branch) - its sha256 is printed in the build log.

## RNAdo

RNAdo is the workflow planner (with the script wizard, PDB hygiene and the structure builder) as a
program of its own; the analysis window starts it with `mdatk.gui.launch.rnado_command`. The builds
start it like this:

| Build | RNAdo |
|---|---|
| AppImage | `./MDATK-<version>-x86_64.AppImage rnado [PROJECT]`, or a symbolic link to the AppImage named `rnado` (`ln -s MDATK-*.AppImage ~/bin/rnado`); the MDATK desktop entry has an "RNAdo" action (right-click on the launcher) once the AppImage is integrated (AppImageLauncher, appimaged); `./MDATK-<version>-x86_64.AppImage desktop install` (or the GUI's *Add MDATK and RNAdo to the applications menu…*) adds an RNAdo entry of its own |
| bundle folder (Linux, Windows, macOS) | `rnado-gui [PROJECT]` (`rnado-gui.exe` on Windows) next to `mdatk` |
| Windows installer | Start menu "RNAdo", optional desktop shortcut |
| source / pip install | `rnado` / `rnado-gui` (console and gui scripts of `pyproject.toml`); `mdatk desktop install` adds the menu entries (templates `mdatk/assets/mdatk.desktop`, `rnado.desktop`) |

Every further argument is passed on (the analysis window adds `--open TOOL`). An AppImage has
one integrated desktop entry, so RNAdo is not a separate launcher there: the AppDir carries
`usr/share/applications/rnado.desktop` and the RNAdo icon in every size
(`usr/share/icons/hicolor/*/apps/rnado.png`, `scalable/apps/rnado.svg`) for tools that read them,
and the MDATK entry's "RNAdo" action becomes `AppImage rnado %f` when desktop integration replaces
the program of each `Exec` line.

Menu entries of their own for both programs come from MDATK itself (`mdatk/launchers.py`):
`./MDATK-*.AppImage desktop install` (`mdatk desktop install` elsewhere, `rnado --install-launchers`, or
the GUI's *Add MDATK and RNAdo to the applications menu…*) writes `mdatk.desktop` and `rnado.desktop`
into `~/.local/share/applications` (`$XDG_DATA_HOME`) and the icons of `mdatk/assets` into
`~/.local/share/icons/hicolor`. The `Exec` lines start what runs: the AppImage at `$APPIMAGE` (`gui %f`,
`rnado %f`; with `APPIMAGE_EXTRACT_AND_RUN=1` when it runs without FUSE), the programs of a bundle folder
(`mdatk gui`, `rnado-gui`; an extracted AppDir's `AppRun`), or the scripts of a pip / venv installation.
They hold that path, so moving the AppImage or the folder breaks them until they are added again. Every
file carries `X-MDATK-Installed`; `desktop uninstall` removes only those, `desktop status` shows them.
The templates are `mdatk/assets/mdatk.desktop` and `rnado.desktop` (package data, so pip installs and
the bundles have them; `build_appimage.sh` reads them there too). On Windows the installer's Start-menu
entries do this job, and `desktop install` says so.

The logo, wordmark banner and icons in `mdatk/assets` (installed and bundled as package data) are
drawn by `make_rnado_art.py` from the ideal A-form duplex of MDATK's own builder (P-atom ribbons,
C1'/N1·N3 rungs, 32.7° twist, 2.81 Å rise; the funnel taper scales only the radius), so the
helix keeps real A-RNA geometry: 11 bp per turn, pairs off the axis and inclined, a narrow, deep
major groove and a wide, shallow minor groove. The script is seeded and reproducible (same font,
same bytes) and needs pycairo, Pillow, NumPy, SciPy and matplotlib; the PNGs are committed, so
neither the GUI nor the builds draw anything. The wordmark's letters are outlines of Inter Black
Italic (SIL Open Font License 1.1, which allows its use in a logo); no font file is shipped. The
art is GPL v3 like the rest of MDATK.

## What is bundled and what is not

Bundled: MDATK (with the `.py` sources: workflow generators embed some of them, and the RNAdo art
in `mdatk/assets`), Python 3.12,
GTK 3, PyGObject / pycairo, NumPy, SciPy, Matplotlib (Agg/PDF/PS/SVG back-ends), MDAnalysis,
Barnaba + mdtraj (only what `barnaba.annotate` needs), FFmpeg (`_internal/tools`), the Adwaita
icon theme and the licence texts (`licenses/`); the macOS build has no FFmpeg unless one is given. The AppImage also carries the host's
Wayland client libraries in `_internal/fallback`: PyInstaller leaves them out because they must match
the host's graphics drivers, so `AppRun` uses each copy (in a folder of its own, `fallback/<name>/<name>`)
only on hosts that lack that library (minimal or server installs, e.g. a cluster node used over
`ssh -X`); desktops keep their own.

Left out (`trim.py`): test suites and their data, translations, documentation and headers,
Matplotlib sample data and toolbar images, Adwaita icons above 48 px and cursors, the build
machine's other hicolor icons, Qt / Tk / wx back-ends, optional stacks MDAnalysis and mdtraj
import when present (pandas, scikit-learn, netCDF4 + HDF5, numba, ...), `libgcc_s` (always on the
host). Without the cursor files GDK on Windows has no cursor for names it does not map to a system
cursor (the pointer disappeared over the structure panel, "grab"), so on Windows the GUI asks for
cursor types that map to Win32 system cursors (`mdatk/gui/cursors.py`); on Linux the desktop's cursor
theme is used. Not bundled on purpose: **cpptraj / AmberTools** (the user's own installation; MDATK
detects it as before), the optional **VTK** renderer, and every program the generated workflow
scripts call (Amber, GROMACS, Rosetta, Phenix, Coot, VMD ...).

Sizes measured on Ubuntu 24.04 (Python 3.12, NumPy 2.5, SciPy 1.18, FFmpeg 8.1 is ~172 MB of
the unpacked bundle):

| | unpacked bundle | AppImage (zstd) |
|---|---|---|
| untrimmed (`MDATK_NO_TRIM=1`) | 584 MB | 199 MB |
| trimmed | 514 MB | 180 MB |

## Licences

MDATK is GPL v3, so bundling GPL components is fine for these builds:

- **Barnaba** (GPL v3) is bundled; mdtraj is LGPL 2.1+.
- **FFmpeg**: BtbN's "gpl" variant (GPL v3: x264, x265 ...). `licenses/ffmpeg/FFMPEG-NOTICE.txt`
  names the exact version and where its corresponding source is (FFmpeg git commit + the
  FFmpeg-Builds scripts that pin every library). If a stricter reading of GPL §6 is wanted, attach
  the FFmpeg source tarball to the release as well.
- **GTK 3, GLib, Pango, PyGObject, pycairo** (LGPL): shipped as separate shared libraries, so
  users can replace them (AppImage: `--appimage-extract`; Windows: the install folder).
- **PyInstaller bootloader**: GPL 2+ with the bootloader exception.
- Everything else: see `licenses/THIRD_PARTY_NOTICES.txt` in a build (generated from the
  distribution metadata, `dpkg` and `pacman` / `brew`; entries marked "[no licence file found]"
  need a look).

`LICENSING.md` (plan for a future C++ version) says Barnaba is never bundled and FFmpeg must be
LGPL-only; that applies to the C++ version, not to these GPL v3 Python builds.

## Known limitations

- The Windows build is untested on real machines; MDAnalysis / mdtraj are compiled from source
  with MSYS2's GCC in CI.
- cpptraj cannot run on Windows (AmberTools has no Windows build): clean trajectories on Linux /
  WSL, or use already-cleaned ones.
- AppImages need FUSE 2 or 3 (`fusermount`) to mount; without it run
  `./MDATK-*.AppImage --appimage-extract-and-run` or set `APPIMAGE_EXTRACT_AND_RUN=1`.
- The macOS build is untested on real machines: a bundle folder (no `.app` or `.dmg`), Apple
  Silicon only (CI has no Intel build), macOS 15 or newer (Homebrew's libraries of the build
  machine), not notarized (clear the quarantine mark once), and without FFmpeg unless one is given.
- Matplotlib's font cache is rebuilt at every start (PyInstaller keeps it in a temporary
  folder); this costs a second or two.
