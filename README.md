<p align="center"><img src="mdatk/assets/rnado-wordmark.png" alt="RNAdo, MDATK's workflow planner" width="600"></p>

<p align="center"><b>RNAdo</b>, MDATK's workflow planner, ships with MDATK as a program of its own.</p>

# MDATK

MDATK, the Molecular Dynamic Analysis Tool Kit, is a Linux-native GTK 3 desktop toolkit, with a
companion command line, for molecular dynamics (MD) simulations of RNA systems. It is two programs that
work on the same project file (`*.mdatk.toml`):

- **The analysis window** (`mdatk-gui`, and the `mdatk` command line) analyses MD trajectories and turns
  them into multi-panel MP4 videos, high-resolution time charts and selected-frame PDB files.
- **RNAdo**, MDATK's workflow planner (`rnado`), lays out the steps from sequence to MD ensemble on a
  canvas and writes, and on request runs, consistently named control files and scripts for Rosetta
  FARFAR2, SimRNA, RNAMake, Amber, GROMACS, OpenMM, NAMD, VMD, Phenix, Coot and scripts of your own. Its script
  wizard, PDB clean-up and structure builder prepare the files that go in.

Everything runs locally; MDATK makes no network calls of its own, with one exception you ask for:
PubChem look-ups of SMILES for restraint dictionaries (`mdatk dict pubchem`, or *Fetch SMILES from
PubChem when writing (network)* in the restraint-dictionary step, off by default). The downloads in
`packaging/` (FFmpeg, appimagetool, the MSYS2 and pip packages that the Windows build's
`--install-deps` installs, and `pin_ffmpeg_url.py` asking GitHub which release holds the FFmpeg build)
happen only when the stand-alone versions are built, never when MDATK runs. Generated
scripts run only when you start them or ask RNAdo to; what they do is up to the programs they call.

---

## Contents

- [What's new in 0.1.4](#whats-new-in-014)
- [Installation](#installation)
  - [Stand-alone downloads (no Python needed)](#stand-alone-downloads-no-python-needed)
  - [Installing from source](#installing-from-source)
  - [Applications menu (Linux)](#applications-menu-linux)
  - [Optional: cpptraj](#optional-cpptraj)
- [Quick start](#quick-start)
- [The GUI](#the-gui)
  - [The analysis window](#the-analysis-window)
  - [RNAdo's window](#rnados-window)
  - [One project in both programs](#one-project-in-both-programs)
- [Analysis workflow](#analysis-workflow)
- [Analyses](#analyses)
  - [Residue groups and selections](#residue-groups-and-selections)
- [Structural view, colouring and glow](#structural-view-colouring-and-glow)
- [3D representations](#3d-representations)
- [Density maps](#density-maps)
- [Panels, data keys and layouts](#panels-data-keys-and-layouts)
- [Outputs](#outputs)
- [Caching and reproducibility](#caching-and-reproducibility)
- [RNAdo, MDATK's workflow planner](#rnado-mdatks-workflow-planner)
  - [Starting RNAdo](#starting-rnado)
  - [The plan](#the-plan)
  - [Script wizard](#script-wizard)
  - [Running steps](#running-steps)
  - [File names](#file-names)
  - [Folder tags and MANIFEST](#folder-tags-and-manifest)
  - [Previous runs](#previous-runs)
  - [Step types](#step-types)
  - [Amber MD stages](#amber-md-stages)
  - [OpenMM MD stages](#openmm-md-stages)
  - [FARFAR2 decoys: scores, run audit and frames](#farfar2-decoys-scores-run-audit-and-frames)
  - [Custom scripts](#custom-scripts)
  - [Decoy interfaces](#decoy-interfaces)
  - [Command line](#command-line)
  - [What was tested](#what-was-tested)
- [PDB clean-up](#pdb-clean-up)
  - [PDB hygiene for the next step](#pdb-hygiene-for-the-next-step)
  - [Base-pair annotation](#base-pair-annotation)
  - [Model checks](#model-checks)
- [Structure builder](#structure-builder)
  - [D/L chimeras](#dl-chimeras)
  - [Single nucleotides of the other hand](#single-nucleotides-of-the-other-hand)
- [Restraint dictionaries, real-space refinement and MDFF](#restraint-dictionaries-real-space-refinement-and-mdff)
  - [Restraint dictionaries for L-RNA (Coot / Phenix)](#restraint-dictionaries-for-l-rna-coot--phenix)
  - [Real-space refinement (Phenix / Coot)](#real-space-refinement-phenix--coot)
  - [MDFF with NAMD on the Amber topology (`namd-mdff`)](#mdff-with-namd-on-the-amber-topology-namd-mdff)
- [Decoy ensembles, map-model scores and statistics](#decoy-ensembles-map-model-scores-and-statistics)
- [Citations](#citations)
- [Command line reference](#command-line-reference)
- [Project files](#project-files)
- [Architecture and extending MDATK](#architecture-and-extending-mdatk)
- [Testing](#testing)
- [Notes and limitations](#notes-and-limitations)
- [License](#license)

---

## What's new in 0.1.4

- **OpenMM in RNAdo**: the new step *OpenMM · MD stages* runs the MD stages with OpenMM on the Amber build's
  topology, with everything the build applied (OL3 + CP, NBfix19 / 0BPh, L-RNA types, Mg²⁺ models, HMR,
  four-site waters), the Amber MD step's stages and checks, restraints, resume, the separate production script
  and cluster jobs. See [OpenMM MD stages](#openmm-md-stages).
- **AMOEBA in the OpenMM step**: a second system source, the polarisable AMOEBA force field (OpenMM's
  amoeba2018.xml, AMOEBA03 water; AMOEBA14 as an option) on a PDB with every hydrogen, solvated by the step in a
  truncated octahedron with NaCl and optional Mg²⁺; mutual polarisation, 7 / 12 Å cutoffs, 1 fs (2 fs with
  multiple time stepping). L-RNA runs on the D templates, which the step checks are mirror-symmetric, and keeps
  its names in every output. See [AMOEBA (polarisable)](#amoeba-polarisable).
- **Amber build: ions and L names.** Mg²⁺ and the extra salt can be given as a concentration (a first tleap run
  counts the waters of the box); the planner counts the ions an input PDB already holds and warns when the build
  adds its own on top (*Ions of the input*: keep or remove); with an L-RNA library that stores D names in its units,
  the L residues get MDATK's L names in the topology (*L names in the topology*), so NAMD MDFF and the other steps
  after the build know their hand. See [Ions](#amber-ions) and [L names in the topology](#l-labels).

### Also new in 0.1.3

- **Watson-Crick A-RNA helices with a crystal-derived repeat unit.** The Arnott fibre helix put each base
  0.3 Å too close to the sugar before it (H2′…H6/H8 1.57–1.70 Å with hydrogens). The builder now uses a unit
  derived from 13 RNA duplex crystal structures at 0.95–1.2 Å: twist 33.25°, rise 2.655 Å, H2′…H6/H8
  2.18 / 2.33 Å as in the crystals, no close contacts. Every RNA helix the builder writes changes.
- **Stacked Hoogsteen duplexes and pyrimidine-motif triplexes** from RNA triplex crystal structures (PDB 3P22,
  4PLX, 6SVS, 7JNH): twist ≈ 30–31°, rise 3.2–3.3 Å, base planes 3.3–3.5 Å apart (before: 3.9–5.3 Å), the
  same model on every machine.
- **Forms RNA is not known to adopt are refused** (`reverse-wc`, `reverse-hoogsteen`, the purine-motif
  triplex), `hh` builds A·A only, and the Hoogsteen kinds need purines on strand 1. Builds warn of pairs
  without a base-base H-bond and of strained link angles. With hydrogens, C+ is written as the CCD's `CH`.
- **NBfix19's values are cited to the paper they come from** (Mlýnský et al., JCTC 2026; source record in
  [docs/NBFIX19.md](docs/NBFIX19.md)).

### Also new in 0.1.2

- **Fixes of an external bug report on 0.1.1** (106 items, MDATK-BUG-001 to 106; 103 fixed, 3 by design). Every
  fix was reproduced first and has a regression test; the full list is in [CHANGELOG.md](CHANGELOG.md).
- **Opening and saving a project in the analysis window keeps it as it was**: numbers outside a spin button's
  range or with more digits, colours such as `tab:orange`, chart formats without a check box, unknown choices,
  relative paths, keys this version does not know, and the panels of a smaller grid preset. Empty slots are
  placeholders (*Add a panel*), each panel has *Remove this panel*, and New, Open, Close and closing the window ask
  about unsaved settings (the title bar shows "(modified)").
- **Results that change** (cached results are recomputed once): periodic pair distances are exact; selections are
  made at the first analysed frame and follow *use_pbc*; energy exclusions follow the whole bond graph and virtual
  sites carry no Lennard-Jones term; hydrogen-bond donors are guessed with periodic distances; stacking rings are
  made whole across the box; guessed bonds find S–S and P–S; RMSD is computed by SVD (fitted values change by
  rounding only); `prop 6 < x` means `x > 6`; heatmap columns sit at their frame times; videos are tagged BT.709.
- **Readers name the file and the problem** instead of showing a Python traceback, and their warnings (missing
  elements, missing times …) are shown; several files that failed now load (hybrid-36 CONECT, NetCDF with zero
  cell lengths, trajectory chains of mixed extensions).

### Also new in 0.1.1

- **The energy analysis' Lennard-Jones table for topologies without atom types is replaced and documented.**
  With a PDB, GRO or PSF topology every atom now takes the parameters of one Amber atom type of its element,
  hydrogens the type of the atom they are bonded to, and monatomic ions the Joung-Cheatham and Li-Merz values
  Amber loads for TIP3P. Every number, the file it was read from and the publications are in
  [docs/GENERIC_LJ.md](docs/GENERIC_LJ.md), and a test keeps the document and the code identical. The table up
  to 0.1.0 gave every hydrogen one large radius, which made hydrogen-bonded interfaces strongly repulsive (demo
  duplex, strand against strand: +145.4 kcal/mol; now -34.1; with the topology's own parm7 parameters -34.7), and
  held values for Ca²⁺, Mn²⁺ and unknown elements that matched no published set. Energies from parm7 topologies
  are unchanged; cached energy results are recomputed once.

### Also new in 0.1.0

- **Cluster jobs.** The Amber MD, GROMACS, OpenMM and NAMD MDFF steps write a job script for your cluster beside
  their scripts, and the plan a script that submits them all. Clusters are described once, in **cluster profiles**
  kept outside project files (RNAdo's menu > *Cluster profiles…*): job header, module lines per program, GPU,
  queues and their limits, a cushion. The wall time of an Amber, OpenMM or NAMD job is estimated from the stages
  it runs, the system's atoms and the seconds/ns of earlier runs of that engine on that GPU, and the job goes into
  the shortest queue that holds it. See
  [Cluster job scripts](#cluster-job-scripts).
- **RNA force field *None*** in the Amber build, for DNA-only systems: tleap sources no RNA force field.
- **A pre-release audit of the whole code base**: about 90 fixes, each reproduced first and covered by a test. The
  ones that change results: periodic distances in triclinic boxes (hydrogen bonds across the boundary of a
  truncated octahedron were dropped), hydrogen bonds counted twice by distance only, the time step override
  ignored for NetCDF trajectories, a temperature ramp repeated in every segment of a split Amber MD stage, the
  default restraint mask of a duplex without chain ids, L-DNA without GROMACS position restraints, and modelling
  steps that reused files of an earlier run; in the windows, text typed into a table cell and left with a click
  was dropped. Cached results of the corrected analyses are recomputed once. The
  list is in [CHANGELOG.md](CHANGELOG.md#010-2026-11-20).

Earlier releases: see [CHANGELOG.md](CHANGELOG.md).

---

## Installation

### Stand-alone downloads (no Python needed)

Each [GitHub release](https://github.com/htchamblee/MDATK/releases) has ready-to-run builds
that bring their own Python, GTK 3, NumPy / SciPy / Matplotlib, MDAnalysis, Barnaba and FFmpeg.
No virtual environment, conda or system packages are needed for analysis and videos.

**Linux** (x86-64; Ubuntu 22.04, RHEL / Rocky / Alma 9 or newer): download
`MDATK-<version>-x86_64.AppImage`, then

```bash
chmod +x MDATK-<version>-x86_64.AppImage
./MDATK-<version>-x86_64.AppImage                          # the analysis window
./MDATK-<version>-x86_64.AppImage project.mdatk.toml       # the analysis window with a project
./MDATK-<version>-x86_64.AppImage rnado project.mdatk.toml # RNAdo, the workflow planner
./MDATK-<version>-x86_64.AppImage rnado write -p plan.mdatk.toml  # = mdatk workflow write
./MDATK-<version>-x86_64.AppImage --help                   # the command line (any mdatk command)
./MDATK-<version>-x86_64.AppImage demo ~/mdatk-demo        # e.g. the synthetic demo system
./MDATK-<version>-x86_64.AppImage desktop install          # MDATK and RNAdo in the applications menu
```

With no argument (or a project file) the AppImage starts the analysis window; with `rnado` it is
`rnado` (RNAdo, or with an action `mdatk workflow ACTION`); with any other command it is the `mdatk`
command line. For shorter names, link it: `ln -s ~/Apps/MDATK-<version>-x86_64.AppImage
~/.local/bin/mdatk`; a link named `mdatk-gui` always starts the analysis window, and one named `rnado`
(or `rnado-gui`) is `rnado` with all its arguments. Once the AppImage is integrated into the desktop
(AppImageLauncher, appimaged), the MDATK launcher has an *RNAdo (workflow planner)* action
(right-click). If the AppImage does not start because FUSE is missing (some containers and minimal
installs), run it with `--appimage-extract-and-run` or install `fuse`/`libfuse2`; *Open in RNAdo…* then
starts RNAdo the same way.

**An RNAdo entry in the applications menu:** desktop integration takes only one desktop entry from an
AppImage (MDATK's), so RNAdo gets no menu entry of its own that way. *Add MDATK and RNAdo to the
applications menu…* (main menu of either window) or `./MDATK-<version>-x86_64.AppImage desktop install`
adds both, with their icons (see [Applications menu (Linux)](#applications-menu-linux)). The entries start
the AppImage at its current path: after moving or renaming it, add them again from the new place.

**Windows 10 / 11** (64-bit) - **beta, not yet tested on real machines**: run
`MDATK-<version>-windows-x64-setup.exe` (installs per user, no administrator rights needed;
Start-menu entries "MDATK" and "RNAdo", optional desktop shortcuts, optional PATH entry for
`mdatk.exe`) or unzip `MDATK-<version>-windows-x64.zip` anywhere and start `mdatk-gui.exe` (the
analysis window), `rnado-gui.exe` (RNAdo, the workflow planner) or `mdatk.exe` (the command line). On
Windows:

- the generated workflow scripts (Amber, GROMACS, Rosetta, Phenix, Coot ...) are bash scripts:
  MDATK writes them but does not run them - run them on a Linux machine, a cluster or in
  [WSL](https://learn.microsoft.com/windows/wsl/); RNAdo's *Run* says so;
- cpptraj (AmberTools) does not run natively, so clean trajectories on Linux / WSL first, or
  analyse trajectories that are already cleaned.

**What you still install yourself** (both platforms):

- **cpptraj / AmberTools** - only for automatic solvent stripping and cleaning (see [Optional:
  cpptraj](#optional-cpptraj)); the stand-alone builds detect it exactly like the source installation
  (`PATH`, `$AMBERHOME`, conda environments such as `AmberTools26`).
- The programs the generated workflow scripts call (Amber, GROMACS, Rosetta, Phenix, Coot, VMD
  ...), on the machine where you run those scripts.
- The optional VTK renderer is not included (the built-in 3D renderer is used).

FFmpeg is bundled: the default "FFmpeg executable" setting (`ffmpeg`) uses the bundled one;
set a path there to use another build. The licences of all bundled components are in the
`licenses` folder of each build (`licenses/THIRD_PARTY_NOTICES.txt`; the IBM Plex fonts' licence in
`licenses/fonts`); the FFmpeg build is GPL v3
(`licenses/ffmpeg/FFMPEG-NOTICE.txt` says where its source is). Building the stand-alone
versions yourself: [packaging/README.md](packaging/README.md).

### Installing from source

MDATK needs Python ≥ 3.9 on Linux. It is installed from a clone of this repository:
`pip install .` only works from **inside the cloned project directory** (the one containing
`pyproject.toml`).

**1. Install the system packages** (Debian/Ubuntu names):

```bash
sudo apt install git python3-venv python3-gi python3-gi-cairo gir1.2-gtk-3.0 ffmpeg
```

- `python3-gi`, `python3-gi-cairo` and `gir1.2-gtk-3.0` provide PyGObject, its Cairo bridge and
  GTK 3 (needed for the GUI only; the CLI works without them).
- `ffmpeg` encodes the videos.

**2. Clone the repository and enter it:**

```bash
git clone https://github.com/htchamblee/MDATK.git
cd MDATK
```

**3. Create a virtual environment and install MDATK** (still inside `MDATK/`):

```bash
# PyGObject comes from the system packages, so the venv needs --system-site-packages
python3 -m venv --system-site-packages .venv
. .venv/bin/activate
python -m pip install --upgrade pip   # first: see below
pip install .            # installs MDAnalysis, NumPy, SciPy, Matplotlib (+ tomli on Python < 3.11)
pip install '.[test]'    # optional: adds pytest for running the test suite
pip install '.[vtk]'     # optional: VTK as an alternative 3D renderer (see 3D representations)
pip install '.[barnaba]' # optional: Barnaba for Leontis-Westhof base-pair classes and stacking
```

Upgrade pip in the new venv before installing. A venv starts with the pip its Python shipped with, and
on older systems (Python 3.9 on RHEL / Rocky / Alma 9 brings pip 21) that pip lets the system's
setuptools build MDATK in a `--system-site-packages` venv, and a setuptools older than 61 does not read
`pyproject.toml`. `pip install .` then reports `Successfully installed
UNKNOWN-0.0.0` and no command is installed. If that happened, upgrade pip, run `pip uninstall UNKNOWN`
and install again.

This installs four commands: `mdatk` (CLI), `mdatk-gui` (the analysis window), `rnado` and
`rnado-gui` (RNAdo, the workflow planner); `python -m mdatk` works too. Activate the venv
(`. .venv/bin/activate`) in each new shell before using them. `mdatk desktop install` (or *Add MDATK
and RNAdo to the applications menu…* in either window) puts both programs into your applications menu,
started from this installation without activating the venv (see [Applications menu
(Linux)](#applications-menu-linux)).

### Applications menu (Linux)

*Add MDATK and RNAdo to the applications menu…* in the main menu of the analysis window and of RNAdo,
`mdatk desktop install` or `rnado --install-launchers` writes two desktop entries, `mdatk.desktop` (with
its *RNAdo* action) and `rnado.desktop`, into `~/.local/share/applications`, and their icons into
`~/.local/share/icons/hicolor/<size>/apps` (`mdatk.png` and `rnado.png` in every size, `rnado.svg` in
`scalable`); `$XDG_DATA_HOME` replaces `~/.local/share` when it is set. The window first lists the files
and what the entries start, and afterwards what it wrote. The entries start what is running now:

| MDATK runs from | MDATK's entry | RNAdo's entry |
|---|---|---|
| the AppImage | `"<AppImage>" gui %f` | `"<AppImage>" rnado %f` |
| the AppImage without FUSE (extracted) | `env APPIMAGE_EXTRACT_AND_RUN=1 "<AppImage>" gui %f` | the same with `rnado` |
| a bundle folder | `<folder>/mdatk gui %f` (`mdatk-gui` where there is one) | `<folder>/rnado-gui %f` |
| an extracted AppImage folder (`squashfs-root`) | `<folder>/AppRun gui %f` | `<folder>/AppRun rnado %f` |
| a pip / venv installation | the `mdatk-gui` script that runs this Python (the venv's `bin`, the user's `~/.local/bin` or `PATH`), else `<python> -m mdatk gui %f` | `rnado-gui`, else `<python> -m mdatk.gui.rnado %f` |
| a source checkout that is not installed | `env PYTHONPATH=<checkout> <python> -m mdatk gui %f` | the same with `-m mdatk.gui.rnado` |

Paths are quoted as the Desktop Entry Specification asks (spaces, `$`, quotes, backslashes, `%` written
as `%%`); a program whose path holds a `%` starts through `env` (`sh -c 'exec "$0" "$@"'` when the path
also holds a `=`), since GNOME-family menus look the program up before they read `%%` as `%` and would
drop the entry. The entries hold these paths: after moving the AppImage, the bundle folder or the venv,
add them again.
`mdatk desktop status` lists the files, which are there, which start something else (`outdated`) and what
the entries start now.

Every file MDATK writes carries the mark `X-MDATK-Installed=<version>` (a key of the desktop entry, a text
chunk of the PNG, a comment of the SVG). Adding again rewrites only MDATK's own files; an entry or icon of
the same name that MDATK did not write (one you made yourself, or `xdg-icon-resource`'s) is left alone and
listed, and `mdatk desktop install --replace` moves it to `<file>.bak` first. *Remove them* (offered by
the same question once MDATK's entries are there) or `mdatk desktop uninstall` removes the marked files
(of any MDATK version) and nothing else.
Afterwards `update-desktop-database` runs on the applications folder and `gtk-update-icon-cache` on the
icon folder when that has a cache (without one, GTK reads the folders; no cache is made), each only when
installed; a failure of either is reported, never fatal. Some desktops show new entries only after the
next log-in. An AppImage that AppImageLauncher integrated keeps its own MDATK entry, so MDATK can then be
in the menu twice. On Windows the installer makes the Start-menu entries *MDATK* and *RNAdo*; the menu
item says so and writes nothing.

### Optional: cpptraj

cpptraj (part of [AmberTools](https://ambermd.org/AmberTools.php), e.g.
`conda install -c conda-forge ambertools`) is only needed for automated solvent stripping and
cleaning. Everything else works without it, e.g. on trajectories you have already cleaned. If
you use it, set the **conda environment** that provides it (e.g. `AmberTools26`) in the cleaning
options or with `--conda-env`; every cpptraj call then runs through `conda run -n <env>`, which is
equivalent to `conda activate <env>`. When no environment is set, MDATK uses cpptraj from `PATH`
or `$AMBERHOME/bin`, and otherwise finds an environment by looking for `bin/cpptraj` in
`~/miniforge3`, `~/mambaforge`, `~/miniconda3`, `~/anaconda3`, `/opt/conda`, … (the analysis
window pre-fills the field with what it finds; `mdatk list` prints the candidates).

## Quick start

```bash
mdatk demo ./demo                        # synthetic solvated RNA aptamer/target system + project
mdatk gui ./demo/demo.mdatk.toml         # open it in the analysis window and press "Render"
rnado ./demo/demo.mdatk.toml             # plan the steps before the analysis in RNAdo
# or headless:
mdatk render -p ./demo/demo.mdatk.toml   # add --clean to strip solvent with cpptraj first
```

The demo writes a genuine Amber `demo.parm7` + `demo.nc` pair (a 12-bp aptamer/target duplex,
three Mg²⁺ ions, Na⁺ and ~4 000 waters, 120 frames) in which one end of the duplex frays and
re-anneals, a Mg²⁺ bridge between the strands breaks and reforms, and another ion visits a
phosphate. It exists to exercise every feature without real data; its geometry is schematic.

For your own system start from `examples/aptamer_target.mdatk.toml` (relative paths in a
project file are resolved against its folder) or from the analysis window, which opens empty: nothing
is loaded at start-up; *Open project* has a drop-down with the recent projects, the demo project and
*Browse…*. RNAdo without a project opens an empty plan; `examples/rna_plan.mdatk.toml` is a complete
example plan.

## The GUI

Each program has one main window. Both open, save and remember the same project files, run long jobs in
a background thread that can be cancelled, and name the extensions their file choosers accept, e.g.
"Trajectory files (.nc, .mdcrd, .crd, .trj, .dcd, .trr, .gro, .xtc, .pdb, .xyz, .binpos, .ncdf)". Value
fields (spin buttons, drop-downs, sliders) ignore the mouse wheel, so scrolling a form never changes a
value.

**Fonts.** MDATK draws all its text in IBM Plex, which it carries itself (`mdatk/assets/fonts`: IBM's
release files, SIL Open Font License 1.1), the same fonts as MDBridge. IBM Plex Serif is used for the
interface and every figure, chart and video; its I, l and 1 cannot be mistaken for one another. IBM Plex
Mono is used for fixed-width text: logs, reports, script previews, and the sequence letters and residue
tick labels of figures. IBM Plex Math supplies the characters those two lack, such as the ⁺ and ⁻ of Mg²⁺
and Cl⁻. Figures use only these fonts, whatever the machine has installed (a `matplotlibrc` font setting
included), so a chart looks the same on a laptop and on a cluster node. The interface keeps the desktop's
font size; if neither fontconfig nor Pango 1.56 or later can load the files, it keeps the desktop's fonts
and says so in the log.

### The analysis window

`mdatk-gui` (or `mdatk gui [PROJECT]`) opens the analysis window. It *is* the figure: it shows the
selected layout drawn by the same code that renders the video, at the video's aspect ratio, filled with
**example data** (sine-like traces, residue heatmaps sized from your groups and a schematic duplex) so
the layout can be arranged without computing anything. *Load real frame* replaces the schematic with the
reference frame of your trajectory.

- **Drag a panel** onto another slot to swap them; panels snap to the slots of the grid preset.
- **Drag the structure panel** to rotate the model (drag its title strip, or hold Shift, to move
  it instead). The X/Y/Z sliders follow and show the exact angles in degrees and radians.
- **Double-click a panel** to edit its settings.

The settings live in a permanent side bar on the left (fixed 520 px wide, never scrolled
sideways), opened at the *Input & cleaning* page; the icon bar above it switches pages (hover for the
name):

| Page | Contents |
|---|---|
| **Input & cleaning** | project notes, topology/trajectory/external-data choosers, *Use the plan's files*, frame range, time-step override, display time unit, cpptraj cleaning options (conda environment, masks, imaging, fitting), *Run cleaning now*, *Inspect system* |
| **Residue groups** | table of named groups (residue ranges or selections) with colour swatches and a colour picker; renames follow every use; *Groups from chains* |
| **Analyses** | enable switches and parameters for RMSD, contacts, H-bonds, O–Mg–O / Mg occupancy, π–π stacking, base pairs and intermolecular energy |
| **Structure view** | orientation sliders, residue-number tags, colouring, proximity and glow, appearance, 3D representations, density map |
| **Layout & panels** | grid preset and, per slot, panel type, data, residue groups, extra keys, title (follows the data until you type your own) and options; *Render still* renders one frame from real data |
| **Outputs** | output/cache folders, video, charts, PDB export, timestamps, *Re-render video + charts from cache* |

The settings are checked as you edit them (a moment after the last change). A page with problems gets
a **red badge with their count** on its button (amber when they are only warnings); clicking the button
also scrolls to the page's next problem. The field itself is **flagged**: red frame and text, an error
icon at the end of entries, and the message as its tooltip; in the group, RMSD-target and external-data
tables the offending cell is tinted. The **problems button** next to the page title lists every
problem with its location; click one to go to its field. Flags and badges disappear when the setting
is fixed. A setting that *Render* would not use is flagged as a warning, not an error (e.g. the proximity
set while the video is off, or a draft group nothing uses), and does not stop it; *Render still*,
*Export PDBs now* and the density map's *Global search* / *Refine* check what they use themselves (see
[Residue groups and selections](#residue-groups-and-selections)). A selection that fails during a run
(e.g. a group that matches no atom of the structure) is flagged the same way until that setting or the
residue groups change.

The bottom bar holds **Render** (Ctrl+R), **Cancel**, the progress bar, **Open output folder** (shown
in your file manager) and **Open video** (the most recent video); the log of the pipeline and of
cpptraj is in the expander above it. The header bar has *Open project* (Ctrl+O; its drop-down lists the
recent projects, the demo project and *Browse…*), *Save* (Ctrl+S) and *Save as…* (Ctrl+Shift+S). The
main menu has *New project (defaults)*, *Close project* (back to the defaults, tied to no file), *Create
demo system…*, *Project log…* (the steps that ran),
*Export citations (BibTeX)…*, *Add MDATK and RNAdo to the applications menu…* (see [Applications menu
(Linux)](#applications-menu-linux)) and *About and citations*. The **RNAdo** menu next to them starts
RNAdo on the project:

- *Open in RNAdo…* (Ctrl+P) opens the plan;
- *Script wizard: open in RNAdo…* (Ctrl+Shift+W), *PDB clean-up: open in RNAdo…* and *Structure
  builder: open in RNAdo…* open the plan and that tool;
- *Use the plan's files as inputs* is the *Use the plan's files* button of the Input & cleaning page
  (see [The plan](#the-plan)).

RNAdo reads the project file, so the window first offers to save unsaved changes (a project that was
never saved can also be left out: RNAdo then opens without it). A start of RNAdo that fails within a few
seconds is reported in the analysis window.

### RNAdo's window

`rnado` opens RNAdo's window (see [Starting RNAdo](#starting-rnado) for the other ways). Top to bottom:

- **Header bar:** *Open* (Ctrl+O; its drop-down lists the recent projects and *Browse…*), *Save* (Ctrl+S;
  it saves the plan into the project file), the tools *Script wizard* (Ctrl+Shift+W), *PDB clean-up* and
  *Structure builder*, *Close* (the project: back to an empty, unsaved plan, after asking about unsaved
  changes), and a menu with *New project* (Ctrl+N), *Open project…*, *Save*, *Save as…* (Ctrl+Shift+S),
  *Close project*, the three tools, *Show the output log*, *Project log…*, *Add MDATK and RNAdo to the
  applications menu…* (see [Applications menu (Linux)](#applications-menu-linux)) and *About RNAdo* (with
  the citations of the plan and *Export BibTeX…*). *Cat-proof mode*, a check box beside the tools, makes
  RNAdo ignore the keyboard: every key press and release in its window, its tool windows and its dialogs
  is dropped before GTK sees it, so a cat walking across the keys types nothing, triggers no shortcut and
  deletes no step. The mouse keeps working, so the box is unticked with it; the output log says how many
  keystrokes were ignored, and the setting is remembered (`cat_proof` in `~/.config/mdatk/settings.toml`)
  and announced in the log when RNAdo starts with it on.
- **The planner:** its toolbar (*Add step*, *Templates*, *Delete*, *Arrange*, zoom, *Fit*, *Check
  previous runs*, *Select all steps*, *Clear selection*, *Write all files*, *Write selected steps*, *Run
  all…*, *Run selected steps*, *Stop scripts*, *Open folder*), the naming bar (project name, *Time
  stamp*, *New stamp*, *Step folders*, *Move completed runs aside*, the plan folder and *Change…*, then
  *CPU cores*, *GPUs* and *At once* for running steps), the canvas and the details pane of the selected
  box (see [The plan](#the-plan) and [Running steps](#running-steps)). In a window narrower than these
  rows, the toolbar's buttons from *Select all steps* on and the naming bar's *CPU cores*, *GPUs* and *At
  once* go onto a line of their own instead of widening the window.
- **Output log panel:** drag its edge to resize it; the arrow or Ctrl+L folds it away, and a run
  unfolds it. It shows the planner's messages (files written, completed runs moved aside with their files,
  previous runs checked, runs used or dropped), MDATK's warnings, and every line the scripts print, marked
  with their step (`[03] …`).
  Standard error is red, lines starting with ERROR (and failed steps) bold red, lines starting with
  WAITING or WARNING (and waiting or stopped steps) amber. Each step gets a start line (with the cores
  and GPU it got), a finished / failed / cancelled / stopped line, and a waiting or not-started line
  when it does not run to the end. *Step* shows the lines of one step
  only; *Last run* shows the stored log of the selected box's last run, from the project's step log. The
  other buttons follow new lines (auto-scroll), copy or save the lines shown as text, or clear them.
  Lines are inserted in batches and the panel keeps the last 5 000–6 000 lines; a script that prints
  faster than the panel can show them gets lines skipped, with a note per step of how many, so the
  window stays responsive and *Cancel* reachable. Every run is also recorded in the project file.
- **Status bar:** the planner's status line (steps, connections, errors, warnings, plan folder), the
  progress bar and *Cancel*, which stops every running script (as *Stop scripts* does). Closing RNAdo
  during a run asks first and stops the scripts.

### One project in both programs

Both programs can have one project open at the same time; each owns one part of the file.

- RNAdo writes only the plan (the file's `workflow` section) and leaves the analysis settings as the
  file has them. When the file brings new analysis settings it takes them; renamed residue groups are
  followed in its unsaved plan, so a plan changed only by those renames is no conflict.
- The analysis window writes the analysis settings and the plan it finds in the file, with its own
  residue-group renames applied to it.
- When the file changed on disk (the window gets the focus, or the file monitor reports it), each
  program takes the other's part, and reloads its own part when it has no unsaved changes there.
  Otherwise it asks in a bar above its content: *Reload it* / *Keep mine* in RNAdo (the plan), *Reload
  them* / *Keep mine* in the analysis window (the analysis settings). After *Keep mine*, saving replaces
  the other program's version without asking again.
- Saving asks first when the other program saved the same part meanwhile (*Replace with mine* /
  *Reload theirs* in RNAdo, *Replace them* in the analysis window), then re-reads the file and writes
  it under the file's lock after any question, so nothing the other program saved meanwhile is lost.
  *Save* without changes of your own takes the newer version instead ("Nothing to save").
- Opening a script wizard is no change to the plan.

## Analysis workflow

The analysis window and the `mdatk` command line read Amber topologies (`.parm7`) and NetCDF
trajectories (`.nc`) directly, can strip and clean solvated trajectories with **cpptraj**, compute the
analyses you select in a single streaming pass, cache every result, and render a configurable grid of
panels: a rotatable structural view with proximity glow (a 2D backbone projection, or VMD-style 3D
representations: New Cartoon with base slabs, ribbon, tube, licorice, VDW spheres, surface), time
series with a moving time cursor, per-residue heatmaps and contact maps. A cryo-EM / crystallographic
density map can be fitted to the model and drawn as a projected shadow.

1. **Load** a topology (`.parm7` preferred; cleaned PDB or any MDAnalysis topology) and one or
   more trajectories (`.nc` preferred; DCD, XTC, … are concatenated in order).
2. **Clean** (optional): MDATK writes a cpptraj script that strips solvent and ions (Mg²⁺ is
   kept by default), images/re-centres (`autoimage`), optionally fits to the first frame, a
   numbered frame or a reference file, and writes a cleaned trajectory plus the matching stripped
   topology and a reference PDB. The cpptraj log streams into the analysis window. Results are cached and
   reused while inputs and cleaning parameters are unchanged.
3. **Configure** residue groups, analysis parameters, colouring, proximity glow, orientation,
   grid layout and panel contents.
4. **Render**: MDATK computes the analyses the enabled outputs need (with progress), caches them,
   then writes the MP4, the charts and the PDB files, plus a parameter log.
5. **Reproduce**: save/open project files, re-render from the cache, or replay a run from its
   `MDATK_params_log.toml`.

## Analyses

All analyses run over the selected frames in **one streaming pass** (MDAnalysis keeps a single
frame in memory). Neighbour searches use `scipy.spatial.cKDTree` (or MDAnalysis' cell-list grid
when periodic distances are enabled), so the cost grows roughly linearly with system size.

| Analysis | What is computed | Key parameters |
|---|---|---|
| **RMSD** | RMSD of each target selection to a reference frame, optionally after superposition on a separate fit selection; default targets are all heavy atoms (`rmsd/Complex`) and the C4′ backbone (`rmsd/Backbone`) | targets (label, selection, fit selection), reference frame, superposition, mass weighting |
| **Pairwise contacts** | heavy-atom pairs between group A and B within the cutoff; residue–residue contact counts per frame (sparse), per-residue contact heatmaps, fraction of native residue contacts *Q* | groups, cutoff (4.5 Å) |
| **H-bonds** | inter-group H-bonds: donor–acceptor distance ≤ cutoff and D–H···A angle ≥ cutoff. Donor hydrogens come from topology bonds (or are assigned by distance); N atoms bearing H or three heavy neighbours are not acceptors; without hydrogens a distance-only criterion is used | groups, distance (3.5 Å), angle (135°) |
| **O–Mg–O / Mg occupancy** | Mg–O inner-sphere (≤ 2.6 Å) and outer-sphere (≤ 4.5 Å) contacts with oxygens of the selected ranges; O–Mg–O bridges (pairs of oxygens on one ion), bridges between group A and B and the ions forming them; optional octahedral geometry check (O–Mg–O ≈ 90°/180° ± tolerance); per-residue occupancy class per frame (none / outer / inner sphere) | Mg selection, ligand selection/elements, cutoffs, bridge shell, geometry |
| **π–π stacking** | ring centroids, least-squares normals and planarity per base (purine: 9 ring atoms, pyrimidine: 6; aromatic amino acids too); a pair is stacked when both rings are planar, centroids are within the distance cutoff, normals within the angle cutoff and the lateral offset is small | distance (4.5 Å), angle (30°), offset (2.5 Å), planarity (0.25 Å RMS), scope (all pairs or A vs B) |
| **Intermolecular energy** | Coulomb + Lennard-Jones energy between group A and B within a cutoff (exact Amber LJ tables when the topology is parm7; otherwise one Amber atom type per element, hydrogens by the atom they are bonded to, and ion parameters for monatomic ions: [docs/GENERIC_LJ.md](docs/GENERIC_LJ.md)), plus the magnitude of the net force of B on A; a target value can be drawn on charts/panels | cutoff (12 Å), dielectric (optionally distance dependent, ε·r), bonded-pair exclusions, target |

Three internal analyses feed the structure panel: **trace** (one point per residue — the first
available atom of the *trace atoms* list such as `C4'` or `P`, or the heavy-atom centroid for
ligands — superposed onto the reference frame), **proximity** (per residue minimum distance
to the proximity set, stored up to the *proximity search radius* so the render-time cutoff can be
changed without recomputation) and **atoms** (per-atom coordinates of the structure-view residues,
superposed like the trace, for the 3D representations and the density fit).

A fourth internal analysis, **basepairs**, feeds the secondary-structure panel (it runs only when a
`secondary` panel needs it). Every *stride*-th frame (10) it finds the base pairs; the frames in
between reuse the last result. Two engines are available (*Analyses → Base pairs*):

- **builtin** (default, no extra dependency): canonical pairs from donor–acceptor distances
  ≤ *cutoff* (3.5 Å). G–C needs 2 of its 3 Watson–Crick H-bonds, A–U / A–T both; G–U wobble
  pairs (both H-bonds) are optional. The C1′ atoms must be 8.5–12.5 Å apart (about 10.5 Å in a
  real pair), which keeps stacked neighbours such as a 5′-GpC-3′ step out. Each base pairs at most
  once (the pair with the shortest summed distance wins; near-ties go to the C1′–C1′ distance closer
  to 10.5 Å). It works for L-RNA too, because it uses
  distances only.
- **barnaba** (optional, `pip install barnaba`): Leontis–Westhof classes of all pairs, including
  non-canonical ones (*Barnaba: keep non-canonical pairs* draws them too). Barnaba's classification
  assumes D-nucleotide geometry; for L-RNA the edges and cis/trans may be mirrored, so the builtin
  engine is the safer choice there.

The result is a sparse residue × residue map per frame (1 = Watson–Crick, 2 = wobble, 3 = other),
cached like the other analyses.

### Residue groups and selections

Groups are named residue ranges such as `1-40, 45, 50-60` (chain/segment qualified: `A:1-40`)
or raw [MDAnalysis selections](https://docs.mdanalysis.org/stable/documentation_pages/selections.html).
Wherever a selection is expected you can write `group:<Name>`, e.g.
`group:Aptamer and name P C4'`. Fields that ask for a group accept its bare name. Amber
topologies number residues 1…N in file order. Defaults are provided for the reference system
(`Aptamer` = 1–12, `Target` = 13–24) — edit them for yours.

**Renaming a group** in the Groups table (confirm the name with Enter or by leaving the cell; Escape
cancels) renames it everywhere the project uses it: the group choices of the analyses, selections that
are just its name or contain `group:<Name>`, *Groups shown*, the groups of 3D representations, the
proximity set, the per-panel group choices and data keys (`contacts@Aptamer+Target/map`), chart
series, the PDB export subset, other groups' selections and the planner steps' settings. A token that
only starts with the name (`group:Aptamers`, `group:Aptamer_2`) is another group and stays; project
notes are never rewritten. Automatic panel titles follow. The status line says how many places
changed (hover it for the list). Empty names, names with spaces or other characters than letters,
digits, `_`, `.` and `-`, and names another group has are refused, and flagged red while you type.
Deleting a group that is still used names the settings that still refer to it; a panel keeps showing
it as *(missing)* until you choose another group. `Project.rename_group(old, new)` does the same from
Python and returns the changed locations; `Project.group_references(name)` lists them.

**Groups from chains.** One group per polymer chain of the topology, water and ions left out: from
the chain IDs when there are several (PDB, or a parm7 written with `RESIDUE_CHAINID`), else from
segment ids that name several chains, else from bonded fragments numbered in order (`Chain_1`,
`Chain_2` …; consecutive residues within covalent distance count as bonded when the file has no
bonds). Groups are named `Chain_<ID>` and get distinct colours. Each group's residue spec is checked
to select exactly its chain's atoms in that topology: plain ranges (`1-44`) when the residue numbers
are unique, chain-qualified ranges (`A:1-44`) when chains repeat them, else a selection (as a last
resort `index …`, which only holds for topologies with the same atom order).

- Choosing a topology on the Input & cleaning page (or taking the plan's files with *Use the plan's
  files*) fills the groups
  **automatically only when nothing you made is overwritten** (opening a project never does): when there
  are no groups, or the two untouched defaults. The defaults are replaced when the topology has at least
  two chains, unless they already select one chain each (as in the demo); every reference to `Aptamer`
  then names the first chain's group and every reference to `Target` the second's, so the analyses keep
  comparing two groups, and further chains are added. With a single chain the defaults stay.
- Otherwise nothing changes by itself; the status line lists the chains without a group and
  **Groups from chains** adds them (a chain that a group already selects exactly is skipped, an existing
  name gets a suffix). Your groups are never changed, and neither are the untouched defaults: the button
  only adds.

**When a group or selection is wrong, the message says where and what.** Every problem starts with
the place of its setting, as the analysis window shows it, and names the offending part:

| Problem | Example message |
|---|---|
| unknown group | `Analyses › Hydrogen bonds › Group B: unknown residue group 'Tagret' (defined: Aptamer, Target); did you mean 'Target'?` |
| MDAnalysis cannot parse it | `Analyses › RMSD › Target 3 (X) › Selection: invalid selection 'group:Aptamer and nme P' (expanded: '((resid 1:12)) and nme P'): MDAnalysis says: Unknown selection token: 'nme' (did you mean 'name'?)` |
| nothing matches (each group, then each and / or part, is tried on its own) | `Analyses › Pairwise contacts › Group B: selection 'group:Target' matched no atoms: group 'Target' (residues '100-112') matches no atoms - the structure's residues are numbered 1-24` |
| a group's own definition | `Residue groups › Group 3 (Loop) › Selection (overrides): unknown residue group 'Aptamr' (defined: Aptamer, Target, Loop); did you mean 'Aptamer'?` |
| a panel's group pair | `Layout & panels › Panel 4 (Contact map) › Groups: …` |

The settings are checked before every run (`mdatk render` refuses with the list; warnings, e.g. a group
in *Groups shown* that does not exist and is left out, are logged); a selection that fails while
analysing (it can only be matched against the structure then) names its setting the same way.
**Only what is about to run can block it**: a wrong setting is an error if the run uses it, and only a
warning otherwise. The structure view's settings (*Groups shown*, the proximity set, the
representations' groups, the Mg selection while the Mg analysis is off) are errors only when the
structure view is rendered: the video is on (and the layout has a structure, sequence or
secondary-structure panel), or *Render still*. `mdatk render --no-video`, `mdatk analyze` with the
video off, `mdatk export-pdb` (and *Export PDBs now*) and the density fit are not refused for them;
the density fit does use *Groups shown* and the Mg selection. The PDB atom subset is an error only when
PDBs are exported; one made only of commas names no group and is an error too (an empty subset exports
every atom). A selection that uses a broken group is not blamed for it: the group's definition is. That
definition is an error when something about to run selects the group (a setting that is an error, the
groups the rendered structure view shows, a panel or chart that is drawn), directly or through other
groups, and a warning for a draft group nothing uses. Circular definitions (`Stem` uses `group:Loop`,
`Loop` uses `group:Stem`) are reported at every group of the circle. A run of an analysis on a panel's
or chart's groups (`rmsd@Loop/Heavy`) that fails is reported at that panel or chart, else at the
group's definition, never at the analysis' own settings. In Python, `Project.validate()` (errors) and
`Project.problems()` (errors and warnings) take what is about to run (`video`, `charts`, `pdb`: default
the output switches; `density`) and return `mdatk.problems.Problem` strings whose text is the message
above and which carry the setting's `field` path (`analyses.hbonds.group_b`), GUI page (`tab`), readable
`location` and offending `token`; `SelectionError` carries the same plus `kind`, the selection as written
and expanded and MDAnalysis' own message.

## Structural view, colouring and glow

- 2D projection of the backbone trace of the selected groups (consecutive residues of the same
  chain are linked), Mg²⁺ ions and a time label, with depth cueing (size, width and fog).
- **Orientation**: drag the preview of the reference frame with the mouse, or use the X/Y/Z
  sliders. The angles (degrees and radians) are stored in the project (`visual.rotation`,
  `R = Rz·Ry·Rx` about the reference-frame centroid) and applied to every frame. Frames are
  superposed onto the reference frame first (*superpose frames*), so the model does not drift.
- **Zoom and centre** (`visual.zoom`, `visual.center_on`, `visual.center_follow`): the mouse wheel
  over the structure panel (or *Zoom* on the Structure view page) magnifies the view; *Centre on* puts a
  residue (`12`, `B:12`) or the coordinate origin (`origin`) in the middle instead of the model's
  centre, and *Follow the centre residue* keeps it there in every frame. All three are saved in the
  project and used in the video, e.g. to stay on one interface.
- **Colouring modes**: `chain` (chainID, segment or bonded fragment), `groups` (group colours) and
  `proximity` (residues within the cutoff of the proximity set blend from the base colour to the
  proximity colour; set members keep their group colour).
- **Proximity glow** around residues near the proximity set:
  1. `ever` — glows for the entire movie if the residue ever meets the cutoff;
  2. `fade` — glows while in proximity, then fades over *fade frames* after separation;
  3. `current` — glows only while in proximity (no fade).
- **Residue-number tags** on every N-th residue (`visual.label_every`) and/or listed residues
  (`visual.label_residues`, e.g. `1, 12, 24, 40-45`), placed just outside the trace, in the video
  and in the analysis window.
- The view is framed by the model's bounding sphere, so changing the orientation never zooms.

## 3D representations

Instead of the 2D trace, the structural view can draw residue groups as VMD-style
representations (*Structure view → Representations (3D)*, `visual.representations`). Each row is a
style, the groups it draws (empty: every shown group), a colouring, a size factor, an opacity
and, for cartoons, a *sugars* switch. Representations intersect correctly by depth, so a cartoon
of the aptamer and licorice of a binding pocket can share the view.

| Style | What it draws |
|---|---|
| `cartoon` | New Cartoon for nucleic acids: an elliptical tube along a spline through P (or C4′, `visual.backbone_atom`), a rung from the backbone through C1′ to the glycosidic N (N9 / N1; C5 for pseudouridine), and each base as a closed slab (purines as the whole fused 9-atom outline). With *sugars*, the ribose ring is a lighter slab and the rung runs backbone → C4′, C1′ → N. |
| `ribbon` | a flat band through the backbone points, facing the bases |
| `tube` | a round tube through the backbone points |
| `licorice` | bonds as sticks with atom balls (r = 0.3 Å); bonds leaving the group run to the neighbouring atom, so it reaches a neighbouring cartoon |
| `vdw` | van der Waals spheres (Bondi radii) |
| `surf` | a smooth molecular surface (sum of atomic Gaussians, like VMD QuickSurf), coloured by the nearest residue |
| `trace` | a ball at each backbone point and sticks to its neighbours (the 2D trace, but in 3D) |

- **Base positioning.** The cartoon deliberately differs from VMD where it hides base geometry:
  the rung bends at C1′, so the glycosidic angle (*syn*/*anti*) shows; the full purine outline
  shows inclination, propeller twist, buckle and stacking; the optional sugar slab shows the
  pucker; the backbone keeps the analysis colours (groups / proximity / glow) while bases are
  coloured by nucleotide (A blue, G green, C gold, U/T red; Amber, CHARMM and other names, or the
  base's own atoms for unknown names). The spline is computed along whole strands, so a
  representation of part of a strand has the same shape as the full one.
- **Colouring.** `auto`: residue colours for backbones, carbons and surfaces, nucleotide colours
  for cartoon bases, element colours for other atoms; or `residue`, `element` (surfaces by the
  nearest atom), `nucleotide` throughout.
- **Other residues.** Residues no representation draws (including those a style cannot draw, such
  as a small-molecule target under a cartoon) are shown as a `trace`, ligands without a backbone
  atom as `licorice` (default), or hidden (`visual.rep_rest: hide`). Mg²⁺ ions are spheres in the
  scene.
- **Look.** Lit surfaces, the same depth cue (fog toward the panel colour) as the 2D trace, ink
  outlines at depth steps (they separate stacked bases of the same colour) and anti-aliased edges.
  Glowing residues get a soft halo and a tint in the glow colour. Translucent representations show
  what is behind them (the front-most translucent surface over the opaque ones).
- **Renderer.** `visual.renderer: auto` (default) uses the built-in renderer: a numpy z-buffer
  rasteriser that needs no OpenGL, so the same video comes out of a laptop, the analysis window and
  a headless cluster node. It costs roughly 50–80 ms per 1080p frame for cartoon or licorice of a
  ~500-atom RNA, about 150 ms for surfaces, on top of the figure itself; while you drag the
  preview it renders at half resolution. `renderer: vtk` uses VTK (`pip install '.[vtk]'`) where it
  can render (a display, or EGL / OSMesa libraries on a headless machine, e.g. `libegl1
  libegl-mesa0`); this is checked once in a separate process, and where VTK cannot render, the
  built-in renderer is used with a note in the log. With VTK the glow is drawn the same way;
  translucent representations use VTK's own blending (all layers show).

## Density maps

A cryo-EM or crystallographic map (MRC2014 / CCP4: `.mrc`, `.map`, `.ccp4`) can be drawn behind the
structural view as a projected **shadow**: the density above the contour level, summed along the
viewing direction, in one colour with adjustable opacity. The model stays where it is and the map is
placed on it by a rigid-body fit.

- **Fit.** MDATK simulates a map from the model (one Gaussian per heavy atom, weighted by atomic
  number, σ = 0.225 × resolution and a grid spacing of resolution / 3, as ChimeraX `molmap` does). It
  then maximises the correlation about the mean between that map and yours, using the grid points
  inside the model's envelope.
  - *Global search*: about 550 orientations at 30° (`density.angular_step`, 5–45°).
    - For each orientation, an FFT finds the best translations on a coarse grid. The score is a
      locally normalised correlation, so other molecules in the map (protein in an RNP, for example)
      do not attract the fit.
    - The 12 best distinct poses, spread over several sites, are refined against a map smoothed to
      8 Å.
    - The best poses and their 180° flips about the model's principal axes are then refined at the
      real resolution.
  - *Refine*: a local optimisation from the current placement.
  - Points of the model outside the map box are ignored. A pose needs at least half of the model
    inside the map to get its full score.
  - A search takes 10–60 s, depending on the map size and resolution. On synthetic maps with noise,
    with unrelated density next to the model, or with half the model outside the box, it recovers
    the true pose to within about a degree.
- **Frame.** The fit uses the reference frame (the first analysed frame, which the video is
  superposed on) or any trajectory frame number (`density.fit_frame`). That frame is superposed
  exactly like the video frames, so the placement applies to every frame.
- **Manual start.**
  1. Choose *Centre on model*, which puts the density centre on the model.
  2. Toggle *Move the map with the mouse* and drag the shadow in the structure panel; Shift + drag
     rotates it about its centre.
  3. Choose *Refine*.
- **Automatic fitting.** With *Fit automatically before rendering* (`density.auto_fit`), a render
  without a stored placement runs the global search first. The placement (`density.transform`: a 3×3
  rotation and a translation from model to map), its correlation and a summary are stored in the
  project file.
- **Appearance.**
  - Contour level `density.level`, in σ above the map mean; default 2. Lower it for faint maps.
  - Colour, opacity (0–1) and *show*.
  - The shadow sits under the molecule, glow and labels. With 3D representations, *in front*
    (`density.front`) draws it over them instead, since opaque cartoons hide much of it. In the
    video it is part of the static background (no per-frame cost). In the analysis window it
    follows rotations, coarser while dragging.

```bash
mdatk density info map.mrc                               # grid, voxel size, origin, statistics
mdatk density fit -p run.mdatk.toml --map map.mrc --resolution 4.5 --save   # store the placement
mdatk density fit -p run.mdatk.toml --search manual --frame 250             # refine on another frame
mdatk density simulate -p run.mdatk.toml --resolution 6 -O model_6A.mrc [--placed]
```

## Panels, data keys and layouts

Every analysis output is addressed by a data key `<analysis>/<output>`:

| Kind | Keys |
|---|---|
| time series | `rmsd/<label>`, `contacts/atom_pairs`, `contacts/residue_pairs`, `contacts/q_native`, `hbonds/count`, `mg/contacts`, `mg/outer_contacts`, `mg/bridges`, `mg/inter_bridges`, `mg/bridging_ions`, `mg/inner_residues`, `stacking/count`, `stacking/inter`, `stacking/intra`, `energy/total`, `energy/elec`, `energy/vdw`, `energy/net_force`, `external/<label>.<column>` |
| per-residue matrices | `contacts/per_residue_a`, `contacts/per_residue_b`, `hbonds/per_residue_a`, `hbonds/per_residue_b`, `mg/occupancy`, `proximity/min_distance` |
| residue maps | `contacts/map`, `hbonds/map`, `stacking/map` |

**Residue groups per panel.** By default an analysis compares the groups set in its settings
(e.g. contacts between *Aptamer* and *Target*). A data key can name its own groups after `@`:
`contacts@Target+Mg/atom_pairs`, `hbonds@Aptamer+Target/count`, `energy@Aptamer+Target/total`,
or a single group for RMSD (`rmsd@Aptamer/Heavy`, `rmsd@Aptamer/Backbone`). Each group choice is
computed on demand in the same pass over the trajectory and cached on its own; in the analysis
window the *Groups* drop-downs of a panel build these keys. Group names may contain letters, digits,
`_`, `.` and `-`.

Panel titles default to the label of the data shown. Count series (contacts, H-bonds, Mg
bridges, stacked pairs …) always get whole-number axis ticks, in panels and charts.

Panel types (`mdatk list` prints them):

| Type | Shows | Options (JSON) |
|---|---|---|
| `structure` | structural view described above | — |
| `timeseries` | one or more series vs time, moving cursor and value markers, optional target line | `progressive` (reveal over time), `smooth` (frames), `target`, `ylim` |
| `dual_axis` | two series on independent left/right axes | — |
| `heatmap` | residues × time (counts, values or occupancy classes) with cursor | `vmin`, `vmax`, `max_ticks` |
| `contact_map` | residue × residue map: `instant` (evolves with the movie), `frame` (fixed) or `frequency` (fraction of frames); `transpose` puts the first group along x | `mode`, `frame`, `max_ticks`, `transpose` |
| `sequence` | one-letter sequence of the structure-view residues (chains separated, chain letters shown) in the structure panel's colours, proximity glow and number tags; wraps into rows, and more than two rows log a warning to choose a smaller range | `residues` (e.g. `A:1-20, B:5-30`), `per_row` |
| `secondary` | arc diagram on a fixed layout: residues along a line (same colours, glow and tags), base pairs within a chain as arcs above it, pairs between chains as transparent yellow arcs below it | `source`: `dynamic` (pairs re-detected every *n* frames by the base-pair analysis), `first` (first frame) or `dotbracket` (with `dotbracket`, `&` or a space between chains); `residues` |

Layout presets: `single`; `large_plus_2`, `large_plus_3`, `large_plus_4` (one large panel and 2–4
small ones on the right); `large_top_2`, `large_top_3` (small panels below); `equal_2` …
`equal_6` (2–6 equal panels); `single_strip`, `large_plus_2_strip`, `large_plus_3_strip`,
`large_top_3_strip`, `equal_4_strip` add a thin full-width strip at the bottom (their last slot) for
a sequence or secondary-structure panel. Panels fill the slots in order; the first slot is the
large one.
The pipeline computes exactly the analyses that the chosen panels and charts need.

## Outputs

All outputs go to the output directory (default `MDATK_output/`):

| File | Content |
|---|---|
| `MDATK_video_<timestamp>.mp4` | H.264 video of the multi-panel figure (FPS, resolution, DPI, frame stride, codec and CRF configurable). Rendering is headless (Matplotlib Agg) and frames are piped straight into FFmpeg; static content is drawn once and only moving artists are redrawn per frame. |
| `MDATK_chart_<key>_<timestamp>.png/svg/pdf` | standalone time charts (all series or a chosen subset), optionally per-residue heatmaps; DPI, size, Matplotlib style (or MDATK's own chrome), colour, labels, title template, running-mean smoothing and target line are configurable |
| `MDATK_frame_<n>_<timestamp>.pdb` | selected frames by number (`0, 10, 20-50:10, last`) and/or time (`1.5ns, 2000ps`, nearest frame), optionally restricted to groups or a selection |
| `MDATK_params_log.toml` | full parameters, software versions, input fingerprints, cache keys, the run's timestamp, the list of outputs and the project's citations; open it as a project to repeat the run |
| `MDATK_cache/` | analysis cache (see below) and cleaned trajectories |

All outputs of one run share a timestamp such as `2026-10-15_143205`, so runs never overwrite
each other; the cache and the parameter log keep fixed names. Set
`output.timestamp_files` to `false` for plain names.

## Caching and reproducibility

- Each analysis result is stored as a compressed `<analysis>-<key>.npz` with a JSON sidecar; the
  manifest `MDATK_cache.json` records the system, frame selection, time axis, residue groups,
  available data keys and the entries of the latest run.
- The key hashes everything that influences the numbers: input file fingerprints (path, size,
  modification time), frame selection, the analysis parameters and the definitions of the
  residue groups it uses. Changing a contact cutoff recomputes only contacts; changing colours,
  orientation, layout, glow or chart style recomputes nothing.
- `mdatk render --from-cache` (or *Re-render video + charts from cache* in the analysis window)
  re-renders video and charts from the manifest without touching the trajectory.
- Cleaned trajectories live in `MDATK_cache/cleaned/<key>/` with the generated `cpptraj.in`,
  the full `cpptraj.log` and a completion marker.
- Any project file or `MDATK_params_log.toml` can be passed back with `-p` to reproduce a run.

## RNAdo, MDATK's workflow planner

RNAdo lays the steps from sequence to MD ensemble out on a canvas (the plan), writes their control files
and scripts with consistent names and, on request, runs them. Its script wizard writes the files of one
program at a time; its [PDB clean-up](#pdb-clean-up) and [structure builder](#structure-builder)
prepare the structures that go in. The window is described in [RNAdo's window](#rnados-window);
everything it writes can also be written from the command line (`mdatk workflow`, see [Command
line](#command-line)).

### Starting RNAdo

- `rnado` (an empty plan) or `rnado project.mdatk.toml`; `rnado --open wizard|pdb|builder` opens one of
  its tools as well, and `rnado-gui` is the same without a terminal;
- the analysis window's *RNAdo* menu (see [The analysis window](#the-analysis-window));
- the stand-alone builds: `MDATK-<version>-x86_64.AppImage rnado [PROJECT]` or a link to the AppImage
  named `rnado`; on Windows `rnado-gui.exe` or the Start-menu entry *RNAdo* (see
  [Installation](#installation));
- the applications menu (Linux): the entry *RNAdo*, or the *RNAdo* action of the entry *MDATK*, once
  *Add MDATK and RNAdo to the applications menu…* or `mdatk desktop install` (`rnado
  --install-launchers`) added them (see [Applications menu (Linux)](#applications-menu-linux));
- `mdatk rnado [PROJECT]`, `mdatk gui --rnado [PROJECT]` (or `--planner`; `--open TOOL` alone starts
  RNAdo too), or `python -m mdatk.gui.rnado [PROJECT]` from a source checkout.

`rnado ACTION …` with an action of `mdatk workflow` (`write`, `run`, `status`, `manifest`, `check`,
`template`, `generate`, `tools`, `restraints`) is the same as `mdatk workflow ACTION …`.

### The plan

Place boxes (steps) with *Add step* (in the visible part of the canvas, where there is room) or the
canvas's right-click menu (where you clicked), and connect them by dragging from an output port (right
edge) to an input port (left edge), or onto the box itself: its first free input that takes the file;
only compatible files connect, and loops are refused. To move a connection, drag its end off the input
it goes into and drop it on another input or another box; dropped anywhere else, or back on its input, it
stays. Boxes keep apart: a box dragged onto another stops at its edge and slides along it, and jumps
past it once the pointer is on free canvas beyond; hold Shift while dragging to put it anywhere.
*Duplicate* places the copy in the nearest free spot and *Arrange* spaces the rows by the boxes' heights.
Connections are drawn with a dark outline, so they stand out from the canvas, the boxes and each other.
Dragging a box or a connection to the edge of the visible canvas scrolls it that way (faster
nearer the edge), so a box can be moved a long way in one drag. *Delete connection* (right-click on a
connection) deletes only that connection. A large, stacked dot is a **set**: the full set of N files of one kind, such as *Every decoy* on
the right of a FARFAR2 box, whose files are known only once that step has run (see [Every decoy from the
FARFAR2 step](#farfar2-decoys-scores-run-audit-and-frames)). A set connects only to inputs drawn as large
dots, on the left of the steps that take many models (the models of *Model check*, *Decoy interfaces*,
*Register census*, *Ensemble comparison* (both arms), *MDATK · frame check* and *Map-model score*); they
take files connected one by one as well. Dropped on an input that takes a decoy table, a set connects its
step's decoy table instead; connections of a set are drawn thicker, and an output that needs an option of
its step (here *Extract every decoy after the runs*) switches it on when connected. Double-click a box to
edit it in the wizard. The details pane of the selected box has *Edit in
wizard…*, *Write step*, *Run step…*, the previous-run buttons (see [Previous runs](#previous-runs)) and,
on an MDATK analysis box, *Use for analysis…*. *Templates* insert pre-connected chains (FARFAR2 → models
→ Amber build → helix restraints → MD → MDATK analysis + VMD; Amber protocol; Amber → GROMACS; ideal
helix → Amber build → restraints → MD; model + map → restraint dictionaries → Phenix RSR → Coot RSR;
model + map → Amber build → NAMD MDFF; and *Decoy validation (FARFAR2)*, the order for a decoy campaign
against a map: FARFAR2 → models (closure filter before clustering) → model check (clashes) → decoy
interfaces (segment support) → map-model score (Q-score, interface vs scaffold dQ) → model check (kinks),
with notes on the validity filters, the rule "filter on validity before clustering; filter on quality
after, when choosing representatives" and the kink test (virtual C1′ angle; positions that in-line probing
shows flexible are allowed); the models step's decoy table, which lists every decoy and not the cluster
centres the later steps check, goes to none of them). *Write all files* writes every step, a master script
that runs the steps in order, and a Markdown summary of the plan; every write also rewrites the plan
folder's `MANIFEST`, which says which folder is which step's (see [Folder tags and
MANIFEST](#folder-tags-and-manifest)).

The details pane names the selected box: *Title* (shown on the box; empty: the type's label), *Step* (the
`<step>` part of its folder and file names) and *Folder tag*, a short name such as `model12` that is added
to the step's folder name (`03_amber-md_model12/`), so that the parallel branches of one plan write into
folders that say which branch they are. The box shows the tag as a badge tinted like its header, left of
the cores and GPUs it uses, and a tag that cannot be one gets an error icon in the entry. Below them the
pane says where the step's files go: *Folder: 03_amber-md_model12/*, or *No folder: this step writes no
files* for existing files, notes and the MDATK analysis box, which have no folder (their *Folder tag* is
greyed out).

Each step box has a check box in its title bar (also Space on the selected box, or the right-click
menu): *Select all steps* in the toolbar (*Tick all steps* on the canvas) ticks every step that writes
files and *Clear selection* (*Untick all steps*) unticks them, greyed out while nothing is ticked.
*Write selected steps (N)* writes only the ticked steps' files, and *Run selected steps (N)* writes them
and runs their main scripts in plan order, whatever order you ticked them in. Steps they read from are
not written or run again, so their outputs must exist already. The ticks are not saved with the
project.

The plan is saved in the project file (`workflow` section), so one file holds the plan and the analysis
settings. The analysis window's *Use the plan's files* (Input & cleaning, also in its *RNAdo* menu) puts
the topology and trajectories an MDATK analysis box reads into Input & cleaning, from the plan saved in
the project file (*Use for analysis…* on the box in RNAdo saves the plan for it); with several analysis
boxes it asks which. `examples/rna_plan.mdatk.toml` is a complete example plan (open it in RNAdo and set
the output folder).

### Script wizard

*Script wizard* in RNAdo's header bar (Ctrl+Shift+W) writes the files of one step on its own; a box's
*Edit in wizard…* opens the same form for that box. Pick a program on the left, fill in its options
(check boxes, radio buttons, text fields; every option has a tooltip), choose input files, and *Write
files*, or *Write and run…*. The options are the RNA-relevant ones for each program plus a free-text box
for anything else. Logic checks run on every change: **errors** (conflicting or impossible settings)
block writing, **warnings** flag likely mistakes and **infos** point out redundant or noteworthy
choices; the offending fields are highlighted and clicking a message jumps to the field. A live preview
shows every file that will be written. The **Commands** tab (next to *Files*) shows what the step will
run, from the settings as they are and updated with the checks: the program and helper calls of each run
script under the script's name, without the set-up (conda, modules, `cd`), checks, messages and error
handling, with continued lines joined, here-documents kept and a variable the script sets once shown with
its value (`pmemd.cuda -O -i …` rather than `$PMEMD -O -i …`); a script run separately (production) is
marked as such. *Whole scripts* shows the scripts as written, *Copy* copies what is shown, and a step with
errors lists its errors there instead. On the command line, `mdatk workflow generate` is the wizard.

### Running steps

The plan writes files and scripts; nothing is executed unless you ask for it with *Run all…* /
*Run selected steps* (planner toolbar), *Run step…* (a box's details) or *Write and run…* (wizard).
RNAdo then asks for confirmation and runs each step's main script with `bash`. Each step starts once the
steps it reads from (through the planner's connections) have finished and the CPU cores and GPUs it
uses are free; otherwise steps go in plan order.

- **CPU cores and GPUs** (naming bar, saved with the project): the scripts that run at the same time
  share two budgets, *CPU cores* (8 in a new project; 0 is *auto*: half of this computer's cores; on a
  computer with fewer than 8 cores, set it to at most their number) and *GPUs* (default
  *auto*: the GPUs `nvidia-smi -L` lists, or those in RNAdo's own `CUDA_VISIBLE_DEVICES`). Each box
  shows what one run of its step uses, e.g. `8c+1g`, and its details say it in words:

  | Step | Uses |
  |---|---|
  | Amber MD stages | pmemd.cuda: 1 core and 1 GPU (its *GPU* option names it); pmemd.MPI: its *MPI processes*; pmemd: 1 core |
  | NAMD MDFF | its *CPU cores* (`+p`) and 1 GPU (`+devices` names it) |
  | GROMACS | its OpenMP threads (`-ntomp`, times `-ntmpi` among the extra mdrun flags, or `-nt` there; without `-ntomp` every core, as mdrun takes them all, so no other step runs beside it) and 1 GPU when the work is offloaded (`-gpu_id` or `-gputasks` among the extra mdrun flags name it) |
  | FARFAR2, SimRNA | their parallel runs (at most the number of runs); FARFAR2 with *Extract every decoy* its parallel extractions when there are more |
  | FARFAR2 models | its parallel extractions when every model is extracted, else 1 core |
  | Phenix RSR | its processors (`nproc`) |
  | Register census, frame check | their worker processes |
  | Custom script | its *Cores and GPUs* section (*CPU cores*, 0: all of them; *GPUs*) |
  | every other step (Amber build, model check, map-model score with ChimeraX, ...) | 1 core |

  A step that uses a GPU gets a free one in `CUDA_VISIBLE_DEVICES` (the start line in the log says
  which, and how many cores the step got; the step log records it in the command), unless the step
  names its own: the Amber MD step's *GPU*, NAMD's `+devices`, GROMACS's `-gpu_id` / `-gputasks` among
  the extra mdrun flags or `CUDA_VISIBLE_DEVICES` in the step's *Environment* setup commands (`+devices`
  and `-gpu_id` count the GPUs the Environment leaves visible); it then runs when no other step uses
  that GPU. A later step that fits may start while an earlier one waits for room, except behind a step
  that needs every core: that one starts once nothing runs, before the steps after it. A step larger
  than the whole budget runs alone the same way, with a warning; with no GPU found (and none set), the
  steps that use a GPU run one at a time, with a warning. *At once* caps the number of scripts (default
  *no limit*: the budgets decide); projects saved before 0.0.12 keep their earlier *Parallel* value
  there (1: one script at a time, as before). On the command line:
  `mdatk workflow run --cores N --gpus N [--parallel N]`.
- **Output:** every line goes to the [output log panel](#rnados-window), marked with its step, and
  every run is recorded in the project file.
- **Failures:** a failed script stops every step that depends on it; independent steps carry on.
- **Stop scripts** (planner toolbar, red while scripts run; also *Cancel* in the status bar) stops
  every running script.
- **Stopping one step:** the small square stop button in the title bar of a running box (or *Stop this
  step* in its right-click menu, also for a step that has not started) stops only that step's script
  and the programs it started (its process group). The log says so, the box shows a square, the steps
  that read from it are not started (`not started (step 03 was stopped)`) and the other scripts carry
  on. The step log records the run as *stopped*, and the run leaves a note beside the step's files
  (`<project>_<step>_stopped_<time>.txt`), so *Check previous runs* calls it **partial** until the step
  runs again (or a file of the run is written after the note).
- **Output log of each step:** every script RNAdo or `mdatk workflow run` runs writes what it prints
  (standard output and error, line by line as it comes, readable with `tail -f` while it runs) to
  `<script>.log` beside it, e.g. `03_amber-md/apt1_03_amber-md_<stamp>.sh.log`. It starts with a line
  giving the start time and the command, and ends with one giving the end time and the outcome:
  `==== Step completed successfully - 2026-11-05 14:03:12 (exit status 0)`, or *Step failed* (with the
  exit status), *Step stopped by the user*, *Step waiting* (for its separately run script) or *Run
  cancelled*. Each run starts a new log; it carries the run's name and stamp, so it moves aside with the
  run (see [Previous runs](#previous-runs)).
- **Running markers:** a box whose script is running shows a turning arc in its title bar, and a
  waiting box a dashed ring. When a script ends, its box shows a tick (done), a cross (failed), two
  bars (waiting for a separately run script, see below), a square (stopped) or a dash (cancelled / not
  started) until that step runs again (running other steps leaves it). A step whose folder holds a
  complete run of the plan's current stamp (or that uses an earlier run) shows the tick too, also after
  RNAdo is restarted: RNAdo looks for finished runs when a project is opened and after each run (see
  [Previous runs](#previous-runs)). Writing a step again, which moves its run aside, removes it.
- **Windows:** the generated scripts are bash scripts for Linux; RNAdo on Windows writes them but does
  not run them (*Run* says so), see [Installation](#installation).
- **Writing again:** *Run all…*, *Run selected steps* and *Run step…* write the steps first, so a step
  that has a completed run is moved aside before it runs again (see [Previous runs](#previous-runs)).

Scripts marked *run separately* (stages meant for a cluster queue: the production stages of the Amber
MD and GROMACS steps with *Separate production script*, and the Amber MD stages set to *Run in the
separate script: Yes*, see [Amber MD stages](#amber-md-stages)) are not started unless you tick *Also run
the scripts marked 'run separately'* in the confirmation (or give `--include-separate`); they then run
right after their step's main script, and the main script runs once more after them for the rest of the
step (the stages after the separate ones, the dry copies made at its end), before the steps that read from
it. A separate script activates the step's *Conda environment* only when MDATK runs it
on this computer (MDATK sets `MDATK_LOCAL=1` for every script it runs; by hand:
`MDATK_LOCAL=1 bash <script>`): a cluster job skips the conda lines, as clusters provide their programs their own way, while
the *Setup commands* (`module load …`) run everywhere. *Conda in the separate script on a cluster too*
(Environment) activates it there as well. Such a step is complete only when its separate script has
finished, and its main script checks that:

- it runs its own stages before the separate ones (equilibration; for GROMACS also the conversion) only
  while the separate script has not finished - once it has, they are not redone, as the separate stages
  started from them;
- while the separate script has not finished (its stages and the dry copies it makes), it then stops,
  naming the script to run (`WAITING: the production stages have not finished. Run them … with: bash
  …/<name>_amber-prod_….sh`, or *the separately run stages* when they are not all production stages).
  The step's *While the separate script has not finished* says how: *Exit status 75* (the default) exits
  with status **75**; *Exit 0 + .waiting file* exits 0 and leaves the WAITING line in
  `<script>.waiting` beside the script, for batch schedulers that cancel the jobs depending on a job that
  fails (`sbatch --dependency=afterok`); the file is removed when the script starts and when it finishes.
  Either way MDATK reports such a step as **waiting**, not as failed, and does not start the steps that
  read from it; `mdatk workflow run` exits with 75 in both modes, and the plan's master script stops after
  the step (in the file mode with exit status 0 and a WAITING line: `03_amber-md/…sh waits for its
  separately run script; run that, then this script again`). Run the separate script (e.g. on the
  cluster), then the step again;
- once the separate script has finished, the stages after it (e.g. a cooling stage) and the dry PDB run,
  and the step succeeds.

```text
$ mdatk workflow run -p plan.mdatk.toml                      # exit status 75
==== step 03: 03 · anneal cycle 1 - bash apt1_03_amber-md_20261107-1200.sh (1 core)
[03] WAITING: the separately run stages have not finished. Run them (e.g. on a cluster) with:
[03]   bash …/plan/03_amber-md/apt1_03_amber-prod_20261107-1200.sh
[03] then run this script again.
[03] ==== step 03: 03 · anneal cycle 1 - waiting for a separately run script: apt1_03_amber-prod_20261107-1200.sh
==== step 04: 04 · relax movie - not started (step 03 waits for a separately run script)
$ mdatk workflow run -p plan.mdatk.toml --include-separate   # main, separate, main again: exit status 0
==== step 03: 03 · anneal cycle 1 - bash apt1_03_amber-md_20261107-1200.sh (1 core)
[03] WAITING: the separately run stages have not finished. Run them (e.g. on a cluster) with:
[03]   bash …/plan/03_amber-md/apt1_03_amber-prod_20261107-1200.sh
[03] then run this script again.
==== step 03: 03 · anneal cycle 1 - bash apt1_03_amber-prod_20261107-1200.sh (1 core)
==== step 03: 03 · anneal cycle 1 - bash apt1_03_amber-md_20261107-1200.sh (1 core)
==== step 04: 04 · relax movie - bash apt1_04_vmd_20261107-1200.sh (1 core)
```

Main scripts written before 0.0.10 do not make this check; MDATK treats such a step as waiting and
asks you to write it again (and does not run such a main script again after its separate scripts).

#### Cluster job scripts

The Amber MD, OpenMM MD and GROMACS steps have a *Cluster job* section. A step with a separately run script and a *Cluster
profile* (or a *Job header* of its own) also writes `<project>_<NN>_job_<stamp>.<ext>` in its folder (`.slurm` for
`#SBATCH` lines, `.pbs` for `#PBS`, `.lsf` for `#BSUB`, `.sge` for `#$`, else `.job`), and the plan writes
`<project>_00_submit_<stamp>.sh` beside its master script, which submits every step's job from that step's folder.

**Cluster profiles** describe the clusters you use, once, outside project files: RNAdo's menu > *Cluster
profiles…* (kept in `~/.config/mdatk/clusters.toml`, for every project on this computer; `mdatk cluster list`).
*Duplicate* makes the profile of a similar cluster. A profile has:

- the *Job header*: the scheduler's directives and the commands every job of the cluster starts with (e.g.
  `module purge`), without the wall time and the queue (a wall-time line in it is left out, with a note);
  `{job_name}` (`<project>_<NN>`), `{project}`, `{step}` and `{folder}` are filled in, e.g.
  `#SBATCH --output={job_name}.%j`;
- the *Modules*: the commands that set up each program family (Amber / AmberTools, OpenMM, GROMACS, NAMD), several
  separated by `;`. A job runs, after the header, only those of the programs its step uses: an Amber MD job
  Amber's; an OpenMM job OpenMM's, and Amber's too when it needs cpptraj (the dry production trajectory) or must
  compare with sander (*Stop without sander*); a GROMACS job GROMACS's, and Amber's for the ParmEd / acpype
  conversion when the job runs the whole step. The planner warns when a step's program has no line, when a header
  loads modules in every job, and notes when a job loads two families (check that they load together, e.g. builds
  for different CUDA versions). A new profile starts with the lines of TAMU HPRC's Grace:

  | Program | Module line (Grace, December 2026) | Other versions there |
  |---|---|---|
  | Amber | `module load GCC/13.2.0 OpenMPI/4.1.6 Amber/24-NCCL-2.20.5-CUDA-12.4.1` | `Amber/22.4-AmberTools-22.5-CUDA-11.7.0` |
  | OpenMM | `module load GCC/13.2.0 OpenMPI/4.1.6 OpenMM/8.3.1-CUDA-12.2.0` | 7.5.0 to 8.2.0 (CUDA 11.7 to 12.2) |
  | GROMACS | `module load GROMACS/2024.4-CUDA-12.4.1` | 2021.5 to 2024.4, with or without CUDA / PLUMED |
  | NAMD | `module load NAMD/3.0.1-muliticore-CUDA` (the module's own spelling) | `NAMD/2.14-CUDA-11.7.0`, `NAMD/2.14-mpi`, `NAMD/3.0-mpi` |

  The GROMACS and NAMD lines are the module names only: if `module spider` lists toolchain modules to load first
  (as `GCC/13.2.0 OpenMPI/4.1.6` for Amber and OpenMM), add them. A NAMD MDFF job loads NAMD's line and Amber's
  (sander for the energy comparison, cpptraj for NetCDF coordinates);
- the *GPU* the header asks for, as part of the name pmemd gives the device (`A100` for `NVIDIA A100-SXM4-40GB`);
- the *Queues*: each with its wall-time limit and the lines that choose it (`#SBATCH --partition=gpu`);
- the *Cushion*, 1-20 %, added to every estimate; how a job asks for its wall time (by default the scheduler's
  `--time` / `walltime` / `-W` / `h_rt` line) and how it is submitted (by default `sbatch --job-name={name}
  {file}`, `qsub -N …`, `bsub -J … <`);
- the *Run speeds*: GPU, atoms, time step and seconds/ns of finished pmemd.cuda runs, read from their `.out` files,
  and of finished GPU runs (CUDA / OpenCL) of the OpenMM step, read from the `MDATK-OpenMM` lines of their `.out`
  logs, and of finished NAMD MD runs on a GPU, read from NAMD's run logs (`Info: Benchmark time: … days/ns`, else
  the wall clock over the ns run; the GPU from `binding to CUDA device … '<name>'`); each speed records its engine
  (shown as *(OpenMM)*, *(OpenMM AMOEBA)* or *(NAMD)* in the list), as one GPU runs pmemd.cuda, OpenMM, OpenMM
  with AMOEBA and NAMD at very different speeds (*Learn from runs…*, `mdatk cluster learn PROFILE FOLDER…`, and *Write cluster jobs*, below).

**The wall time** of an Amber pmemd.cuda job, of an OpenMM job on CUDA / OpenCL, or of a NAMD MDFF job, is estimated
when its job file is written: the ns of the stages the job runs (each stage's `nstlim` × segments × `dt`) times the seconds/ns of the
profile's nearest earlier runs of the same engine on its
GPU - the median of the three nearest in size, each scaled by the system's atoms (from the step's topology) and
time step - plus 5 minutes and 2 per minimisation, plus the cushion, rounded up to 5 minutes. The job goes into
the shortest queue whose limit holds it; a job longer than the longest queue is submitted as that many jobs in a row
(Slurm `--dependency=afterany`; finished stages and segments are skipped). The job file says how its time was
worked out (`# Wall time: 52,345 atoms, 206 ns at 159.7 s/ns (NVIDIA A100-…; from 3 earlier runs of …) + 9 min,
+ 10% = 10:15:00`), and so does the step's note in the planner. Without the topology yet (the build has not
run), without an earlier run on the GPU, or for another engine, the job asks for the limit of the longest queue,
with a note.

**Keeping the estimates current.** A step's job file is written again by itself when its main script stops to wait
for the separate script (its topology exists then). *Write cluster jobs* (RNAdo's menu; `mdatk workflow jobs`)
writes the plan's job files and submit script again and nothing else - no completed run moves - after adding the
speeds of the runs that came back from the cluster to the profiles: only those of the separate script's MD runs
at least as new as the note `<job file>.started` that the step's first cluster job leaves (the host it ran on), so
runs made on another computer never count as the cluster's.

**A NAMD MDFF job** runs the step's one script (the step has no separate script, so there is no *The job runs*
choice): the coordinate conversion, the MDFF preparation, the energy comparison, every stage (finished runs are
skipped) and the fitted model. Its MD runs' logs are learnt as NAMD speeds. A NAMD run has no checkpoint here: a job
cut off by the wall time starts that run over in the next one, so the planner warns when a NAMD job is longer than
the longest queue (give long stages more segments, each shorter than the queue's limit). The NAMD log format was
taken from NAMD 2.14 / 3.0 logs as documented, not from a run on Grace.

**The job** changes to its step folder (where it was submitted from: `$SLURM_SUBMIT_DIR`, `$PBS_O_WORKDIR` …; it
stops with a message if the step's scripts are not there) and runs, with *The job runs: The whole step* (the
default), the main script - the stages before the separate ones; finished stages are skipped, so it costs nothing
when they ran here - then the separate script(s), then the main script again (the stages after them and the step's
last files, such as the dry PDB): the step is complete when the job ends, and *Check previous runs* finds it done
once its folder is back. *The separate script(s) only* leaves the main script to MDATK here, before and after the
job. In the job the step's scripts skip their conda lines (`MDATK_JOB=1`; the header's modules set up the
programs), unless *Conda in the separate script on a cluster too* is ticked; the main script of a step without a
job is written as before. The step's *Job header / extra lines* adds lines after the profile's header (e.g. an
account); without a profile it is the whole header, written as it is. *Submit command* overrides the profile's.

The submit script submits the jobs in plan order, Slurm jobs with `--dependency=afterok` on the jobs of the steps
they read from. The steps without a job (structures, builds, restraints …) must have run before.

```bash
rsync -av runs/plan_workflow/ cluster:/scratch/me/plan_workflow/    # after the local steps have run
ssh cluster 'bash /scratch/me/plan_workflow/plan_00_submit_20261113-1200.sh'
rsync -av cluster:/scratch/me/plan_workflow/ runs/plan_workflow/    # when the jobs have finished
mdatk workflow jobs -p plan.mdatk.toml                              # learn their speeds (and write the jobs again)
```

### File names

Every file is named `<project>_<step>_<tool>_<time>.<ext>`, e.g. `apt1_03_tleap_20261015-1432.parm7`:
the project name, the step number of the box, the program or stage that writes the file, and one
time stamp per plan. The stamp is fixed the first time files are written (and stored in the project),
so later re-generations keep the same names; *New stamp* starts a new set, and the stamp can be
switched off. Each step that writes files writes into its own folder, `<step>_<tool>/` (`03_amber-build/`),
or `<step>_<tool>_<folder tag>/` for a step with a folder tag (`03_amber-build_model12/`, see [Folder tags
and MANIFEST](#folder-tags-and-manifest)); the tag is not part of the file names. Steps that write no files
(existing files, notes, the MDATK analysis box) have no folder. Scripts refer to the files
of other steps by relative paths (`../03_amber-build/apt1_03_parmed_….parm7`), so a whole plan folder
can be copied to a cluster. Every script starts with `cd "$(dirname "$0")"`, so it can be started from
anywhere. Each script's header cites what that step uses (see [Citations](#citations)). Every write also
leaves `MANIFEST` in the plan folder and `MDATK_step.toml` in each step folder it writes into, which say
which folder is which step's.

### Folder tags and MANIFEST

Step numbers say where a step is in the plan, not which branch or model it belongs to: four parallel
branches made from the *Amber RNA protocol* template write into `01_amber-build/`, `04_amber-build/`,
`07_amber-build/` and `10_amber-build/`, and no name on disk says which model each one is. MDATK never
renumbers steps on its own (a new step gets the number after the highest one in the plan, so after the
last steps are deleted the next new ones get their numbers and folders again; a template's steps are
numbered after the existing ones), but a plan made again from scratch, e.g. by a script of your own, can
number them differently, and a step's folder then holds another step's files.

**Folder tags.** A step's *Folder tag* (in the details pane; `folder_tag` of its `[[workflow.nodes]]` entry
in the project file, saved only when set) is added to its folder name: `03_amber-md_model12/` instead of
`03_amber-md/`. The box shows the tag as a badge, and the step's title carries it wherever MDATK names the
step (logs, messages, the step log, the master script, the summary, `workflow status`: `03 · production
model12 · model12`), so steps that share a number can be told apart. A tag holds ASCII letters and
digits, with `-` only between them; anything else is a check error that suggests a tag (`folder tag 'model
12': use ASCII letters and digits, with '-' only between them (e.g. 'model-12'); it is added to the step's
folder name`), and so are two steps that would write into one folder, also through tags that differ only
in case (one folder on macOS and Windows). A tag on a step that writes no files is a warning (the step
has no folder; the entry stays editable until the tag is cleared), and in a plan without step folders an
info: the tag then names only the folder the step's completed runs move into
(`superseded/03_amber-md_model12/`). File names keep their four parts. Changing a tag changes the folder
the step writes into and looks in for earlier runs; files already written stay where they are. Without
tags nothing changes, and a project without tags is saved as before. Step ids (`n1`, `n2` …) are never
given out twice: the project file keeps the highest one given out (`last_node`, saved once a step is
added).

**MANIFEST and MDATK_step.toml.** Every write of the plan (*Write all files*, *Write step*, *Write
selected steps*, the *Run* actions, the wizard's *Write files* for a box, `mdatk workflow write`; the
planner logs `Manifest: <path>`) rewrites `<plan folder>/MANIFEST` from the plan, also when only some
steps are written: one tab-separated line per step in plan order (notes left out, `-` for an empty cell)
under a header line, here aligned:

```text
step  folder                       node  tool              title               folder_tag  inputs                                         holds
-     -                            n1    input-file        model12 PDB         -           file=/data/model12.pdb                         -
01    01_amber-build_model12       n2    amber-build       build model12       model12     structure=/data/model12.pdb                    this step
02    02_amber-restraints_model12  n3    amber-restraints  restraints model12  model12     topology=01_amber-build_model12/apt1_01_…      this step
03    03_amber-md_model12          n4    amber-md          production model12  model12     topology=01_amber-build_model12/apt1_01_…; …   this step
```

A step that writes no files has `-` for number and folder, and its inputs name the file it stands for; in
a plan without step folders the folder is `.`. The inputs are `port=path`, joined by `; `. *holds* is what
the step's folder holds after the write: `this step` (`this step (node id only)` when only the node id
says so), the step its `MDATK_step.toml` names instead (`n4 'production model12' (step 03, written
2026-11-07 21:21)`), `unknown (no MDATK_step.toml)` or `-`. Each step
folder a write puts files into gets `MDATK_step.toml`, a commented TOML file with the step's node id,
type, title, label, folder tag, number and folder, the plan's project name and time stamp, the MDATK
version, the time of writing and a fingerprint of the settings the files were written with (`settings`, which
`workflow run` compares). It does not belong to the step's runs: it stays in the folder when a
completed run moves aside, and the run's `manifest.toml` keeps what it said (`[written_by]`), so a tree
written before the plan changed still says which step each folder and each moved run was. The stand-alone
wizard (`workflow generate`) leaves `MANIFEST` alone, and a plan without step folders gets no
`MDATK_step.toml`. If the records cannot be written, the write warns (`WARNING  MANIFEST / MDATK_step.toml
not written: …`) and still completes.

**Matching a plan to a tree.** `mdatk workflow manifest -p plan.mdatk.toml [--tree DIR]` (`rnado
manifest`) lists the plan's steps against the step folders of an output tree (default: the plan folder)
and the runs moved into their `superseded/`. A folder holds the files of the one step of the plan with the
type and folder tag its `MDATK_step.toml` names, else of the one with its type, folder tag and title
(titles count where both have one; another project name means another plan's files). The node id only
confirms that, or tells apart steps that agree on all of these; such a match is shown as *by node id
only*, since a plan made again from scratch numbers its ids afresh and its `n3` may be another step than
the `n3` that wrote a folder: titles or folder tags tell steps apart for certain. A folder without
`MDATK_step.toml` (written before MDATK recorded its folders, or by hand) holds the files of the one step
with its type and the folder tag in its name. Records that disagree (the identity file and the folder's
name, the folder tag and the title, the node id and the rest) pick no step. A plan of two models (build →
restraints → MD each) made again by a script with two branches in front, every step renumbered and the
node ids given out afresh, against the tree the first plan wrote:

```text
$ mdatk workflow manifest -p plan.mdatk.toml        # tagged: every old folder found, exit status 0
step  folder                        node  title               in the tree
01    01_amber-build_inv1/          n2    build inv1          not there
…
09    09_amber-md_model12/          n12   production model12  not there; its files are in 03_amber-md_model12/ (step 03, by folder tag)
…
$ mdatk workflow manifest -p plan.mdatk.toml        # untagged: exit status 1
step  folder                node  title               in the tree
03    03_amber-md/          n4    production inv1     holds another step's files: 03_amber-md/ (step 03, node n4: 03 · production model12, written …), now 09 · production model12; this step has its node id with another title
…
09    09_amber-md/          n12   production model12  not there; its files are in 03_amber-md/ (step 03, by title)
…
6 step(s) would write into a folder that holds another step's files: 01 · build inv1, 02 · restraints inv1, …
```

A step is `this step's`, `not there` (with where its files are), `holds another step's files: …`, `holds
files no step can be told for: …` or `there, without MDATK_step.toml`; the folders that belong to no step
follow, with what disagrees (e.g. a folder renamed since its records were written). The exit status is 1
when a step's folder holds another step's files or files no step can be told for: writing that step would
put its files beside them and move their completed run aside as its own. `--json` gives the same for
scripts, `--table` the `MANIFEST` a write of every step would leave. The planner checks the same before a
write: such a step gets a warning (`03_amber-md/ holds the files of 03 · production model12 (node n4,
written …), now 09 · production model12: writing this step puts its files beside them and moves a completed
run there aside as this step's; give it a folder tag or another step number`), also a step renamed since
it was written (`…, or, if it is that step under a new title, write it again`), and its run is not offered
as its own (see [Previous runs](#previous-runs)).

### Previous runs

Each iteration of a project may get a new time stamp (*New stamp*), and the stamp is part of every file
name, so after an update the plan no longer sees the outputs of its earlier runs. RNAdo looks for them
by itself, quietly, when a project is opened and after each run: steps with a complete or partial run get
the footer below (a complete run of the current stamp also the tick), steps without outputs nothing.
*Check previous runs* (planner toolbar; for one box or the ticked boxes in the right-click menu and the
details pane) does the same for every step, lists the result in the output log and looks
in each step's folder for the files the step's outputs name: under the plan's stamp first, otherwise
under the newest earlier stamp with all of them. Only the files the step's scripts make count; for
Amber MD every stage's output must also end with pmemd's closing lines, so a run still in progress is
*partial*, and a custom script's run counts only with the marker its run script writes last (see
[Custom scripts](#custom-scripts)). Each box then shows a footer: **done** with the stamp and the time
its files were last written, **partial** with how many files are there (the details list the missing
ones), or **missing**. A step with a folder tag is looked for in its tagged folder, here and when its runs
move aside.

A run in a folder whose `MDATK_step.toml` names another step (see [Folder tags and
MANIFEST](#folder-tags-and-manifest)) is that step's, not this one's: the check reports it as `not this
step's run: 03_amber-md/ holds the files of 03 · production model12 (node n4, written …), now 09 ·
production model12`, the box gets no tick, *Use this run* stays greyed out, the offer after a check lists
it as not offered, and `workflow status --adopt` refuses it with a line (`workflow status --json`:
`held`).

A step with a complete run can **use it** (*Use this run* in the details, the right-click menu, or the
offer after a check): the project file stores the run's stamp in the step (`adopted`), and the planner
points the step's outputs at that run's files. The steps after it then read existing files, so the
checks that look into their inputs run, and the scripts they write refer to the right files; the step
itself is not written or run again (the master script lists it as used). *Run selected steps* / *Run
all…* ask whether to skip such steps or run them again; *Stop using it* returns a step to normal. If a
file of the run disappears, the planner warns. On the command line:

```bash
mdatk workflow status -p plan.mdatk.toml              # done / partial / missing for every step
mdatk workflow status -p plan.mdatk.toml --adopt      # use every complete run found (saved)
mdatk workflow status -p plan.mdatk.toml --forget --step 3   # step 3 is written and run again
```

`workflow run` skips steps that use an earlier run and says so.

**Completed runs move aside before a step is written again.** Writing a step again under the same stamp
would replace the scripts and inputs its last run was made with, and running it again that run's outputs.
So when a step is about to be written (*Write all files*, *Write step*, the wizard's *Write files*, and
every *Run* action, which writes first) and its folder holds a **complete** run of the plan's current
stamp (*done*, as above), that run first moves into `<step folder>/superseded/<stamp>_<YYYYMMDD-HHMMSS>/`,
even if the step is never run again. The scripts go with it, as the step may be written with changed
settings, so the outputs keep the scripts that made them and the run stays repeatable. What moves, only
from the step's own folder and only of that stamp:

- the step's outputs, and every file the step writes for the stamp (scripts, inputs, helpers);
- its logs: the files a step type checks for closing lines and every other file named
  `<project>_<NN>_*_<stamp>.*` in the folder;
- outputs whose names carry no stamp (a custom script's fixed file names, plans without time stamps,
  which use `superseded/no-stamp_<time>/`) with the completion marker that ties them to the run;
- the stamp-free folders a run fills: `runs/` of FARFAR2 and SimRNA, `models/` of FARFAR2 (*Extract every
  decoy after the runs*) and of the FARFAR2 models step (*Extract every model* or validity filters), the
  `qscore/` of the map-model score and body hybrids, moved whole so `models/r01/S_000001.pdb` keeps its
  place (also when the option that fills them has been turned off since); likewise the frame check's folder
  of moved decoys, `<project>_<NN>_reframed_<stamp>/`.

A `manifest.toml` in the run's folder says what moved, from which step and stamp, when and why; to use the
run again, move its files back. It also keeps what the step folder's `MDATK_step.toml` said when the run
moved (`[written_by]`): when that names another step (a renumbered plan), the run is that step's, the
question before moving, the lines of `workflow write` and the step log say so (`not this step's run: …`),
and `mdatk workflow manifest` reports the moved run under the step that wrote it (`not there; its files are
in 03_amber-md/superseded/20261107-1200_20261107-212335/ (step 03, moved 2026-11-07 21:23, by title)`).
Nothing else moves: partial runs stay where they are (resuming relies on
them), steps that use an earlier run are never written, files of other stamps and your own files stay, and
nothing in `superseded/` is ever replaced (a second move in the same second gets `…-2`). In a plan without
step folders a step's runs go to `superseded/<NN>_<tool>/` in the plan folder
(`superseded/<NN>_<tool>_<folder tag>/` for a step with a folder tag), the `<project>_<NN>_*` rule
applies only when no other step has the number, the step's own folders (`<project>_<NN>_models/`,
`<project>_<NN>_qscore/`, `<project>_<NN>_reframed_<stamp>/`) move with it on the same terms, and `runs/`
(steps share it) is left alone.
A step's move is all or nothing: if a file cannot be moved, the files moved so far go back, the step is not
written and the write reports it. *Check previous runs* never looks inside `superseded/`. Steps that skip
finished stages when run again (Amber MD *Skip finished stages*, NAMD MDFF *Skip finished runs*) reuse
them from a run left in place, i.e. a partial run, or any run with the option below off; a complete run
moves aside, so the step runs again from the start.

RNAdo asks first: *Write all files*, *Write step*, the *Run* actions and the wizard list the steps whose
completed runs would move and where (*Cancel*, *Delete them and write* or *Move aside and write*). *Delete
them and write* removes the same files and folders for good instead of keeping them in `superseded/`, for
trial runs not worth the disk space (a link is removed, never what it points to; a step whose run could
not be deleted completely is not written); the output log then lists what
moved, and a saved project records each move in its step log (`workflow supersede`). While a step that
reads those outputs runs or waits to run (or the wizard's run, which RNAdo does not follow), RNAdo refuses
such a write: write again once the scripts have finished. Only the runs listed move: a run that completes
while the question is open (the runner works on) stays in place and its step is not written, with a
message; write again. To keep a run in place, let the step use it instead (*Use this run*). The naming
bar's *Move completed runs aside* (project option `workflow.supersede_runs`, on by default) turns moving
off: writing then replaces the scripts, and the next run the outputs, as before 0.0.12. On the command
line `workflow write` (also with `--run`) and `workflow generate` print the runs they moved on standard
error and under `superseded` in their JSON (`deleted` true for a deleted run); `workflow write
--delete-old-runs` deletes those runs instead of moving them; `workflow run` only runs scripts already
written, so it moves nothing. It runs them only when they are the ones the plan's settings write now: a step
whose settings (or those of a step it reads from) changed since its files were written, or whose files are
not written yet, stops the run before anything starts ("write the plan first"; `--force` runs the scripts
on disk anyway). Steps that read, directly or through others, from a step with errors are not run either,
also when only they are selected, and the master script lists them as not run:

```bash
mdatk workflow write -p plan.mdatk.toml --dry-run   # what would be written, and which runs would move
mdatk workflow write -p plan.mdatk.toml             # moved    03 · Amber · MD stages: moved its …
mdatk workflow write -p plan.mdatk.toml --delete-old-runs   # deleted  03 · Amber · MD stages: deleted its …
```

### Step types

| Step | Writes | Notes |
|---|---|---|
| **Rosetta · FARFAR2** | FASTA + secstruct from a sequence and dot-bracket, a flags file, a script running *N* seeds in parallel (`xargs -P`), one silent file per run; optionally, after the runs, every decoy (`models/rNN/<tag>.pdb`), the decoy table and the list of the decoys | fixed helices (`-s`, `-input_res` typed or all helix residues), cryo-EM map (`-edensity:*`), score weights, constant seeds; checks that paired bases are complementary (rna_denovo stops otherwise); output *Every decoy* (a large dot: the full set for the steps that take many models) and *Decoy table*, see [FARFAR2 decoys](#farfar2-decoys-scores-run-audit-and-frames) |
| **Rosetta · FARFAR2 models** | script: `rna_cluster` → `extract_pdbs` → `x3dna-dssr`; optionally validity filters before clustering (hands, base identity, closure, required pairs), a quality filter after it (score limits on the ranked centres), every model of every run (`models/rNN/<tag>.pdb`) and the decoy table | ranked models `…_model-01_….pdb` (best first) feed the Amber build; see [FARFAR2 decoys](#farfar2-decoys-scores-run-audit-and-frames) |
| **Model check (clashes · backbone · chirality)** | a script running MDATK's PDB tools and model checks (copied into the step folder, standard library only) on every connected model: a report table `…_report_….tsv`, the passed models and the best one | report, filter or stop; see [Model checks](#model-checks) |
| **Rosetta · run audit** | script calling `python3 -m mdatk rosetta audit` | what each rna_denovo run was given (logged command lines, flags files, input fingerprints), the Rosetta build and the seed of every run (duplicate seeds are an error), conditions compared in pairs; see [FARFAR2 decoys](#farfar2-decoys-scores-run-audit-and-frames) |
| **MDATK · frame check** | script calling `python3 -m mdatk frame check` (and `reframe`) | fit one body, measure the others: one frame or sampled placements; models moved into a re-fitted reference's frame when one rigid transform suffices |
| **SimRNA** | `config.dat`, sequence, secondary-structure (pseudoknots on extra lines) and restraint files, parallel replica-exchange runs, clustering + all-atom rebuild (`clustering`, `SimRNA_trafl2pdbs … AA`) | links SimRNA's `data/` folder into every run folder |
| **RNAMake** | script for `design_rna_scaffold` (current, `--options`) or the legacy `design_rna` (`-options`): motif-graph search, sequence optimisation, thermal-fluctuation scoring | needs `RNAMAKE`; current RNAMake has no separate builder / optimiser programs |
| **Amber · system build** | tleap inputs (force field, water, box, ions, extra frcmod / libraries / leap commands; a second input that saves the box without ions when ions are given as a concentration), ParmEd inputs, helpers (PDB preparation, L-RNA naming and name check, CP library, TIP4P/2005 files, ion counts from concentrations, L names in the topology, topology check) and the build script | see below |
| **Amber · helix restraints** | DISANG file of the hydrogen bonds of every base pair (G–C ×3, A–U ×2, optional G·U), found by residue number and atom name in the final topology | written directly when the topology exists, otherwise by a small Python script (no ParmEd needed) the step runs |
| **Amber · MD stages** | one mdin per stage and the run scripts | see below and [Amber MD stages](#amber-md-stages) |
| **GROMACS · MD** | ParmEd (or acpype) conversion, RNA position restraints, mdp files, grompp / mdrun scripts | 2024+ (workstation) or 2023.3 (cluster module `GROMACS/2023.3-CUDA-11.8.0`) |
| **OpenMM · add hydrogens** | a script running the OpenMM step's helper (`hydrogens IN OUT`; needs Python with OpenMM) | adds the missing hydrogens of a PDB with OpenMM, keeping its names; the C5' hydrogens of L sugars named for their hand; for the AMOEBA source, see [Adding hydrogens](#adding-hydrogens) |
| **OpenMM · MD stages** | a run helper (needs only Python with OpenMM), the sander mdin of the energy check, the main and production scripts | OpenMM reads the Amber build's parm7 itself: nothing is converted; or the AMOEBA force field on a PDB, solvated by the helper; see [OpenMM MD stages](#openmm-md-stages) |
| **VMD** | Tcl script + start script | one representation per residue group in the MDATK colours (chain groups keep to their chain), bases as licorice, Mg²⁺ spheres, frame alignment, smoothing, snapshot or movie (Tachyon + ffmpeg) |
| **Structure builder (MDATK)** | a script calling `python3 -m mdatk build` (the step's *Python*; from the Linux AppImage, the AppImage itself): ideal A-form RNA or B-form DNA helix (D or L), a D/L chimera of such helices, base mutations with compensatory partners, or a rigid-body fit into a map | the PDB tells the steps it feeds its hand (D, L, or mixed for a chimera of both, or a helix with a [nucleotide of the other hand](#single-nucleotides-of-the-other-hand)) and whether it has L-RNA; see [Structure builder](#structure-builder) and [D/L chimeras](#dl-chimeras) |
| **PDB hygiene (MDATK)** | a script running MDATK's PDB tools and hygiene module (copied into the step folder, standard library only) and, when the target needs every hydrogen, the OpenMM step's helper: the prepared PDB `…_hygiene_….pdb` and a report `…_report_….txt` of every change | *Prepare for* Auto: the profile of the step it feeds (Amber build, OpenMM AMOEBA / add hydrogens, Phenix / Coot, FARFAR2, SimRNA / RNAMake, MDATK's analyses); see [PDB hygiene for the next step](#pdb-hygiene-for-the-next-step) |
| **Restraint dictionaries · acedrg / eLBOW** | per residue code a SMILES file, the acedrg or phenix.elbow call and MDATK's renaming to the model's atom names | L-RNA 5'/3' variants (0A5, 0G3 …) for Coot and Phenix; see [Restraint dictionaries](#restraint-dictionaries-for-l-rna-coot--phenix) |
| **Phenix · real-space refinement** | `phenix.real_space_refine` script (1.21 / 2.x), optional base-pair `.eff` from a dot-bracket or the model's REMARK 950 annotation | see [Real-space refinement](#real-space-refinement-phenix--coot) |
| **Coot · real-space refinement (batch)** | headless Coot 0.9 / 1.x script refining each chain in overlapping windows | see [Real-space refinement](#real-space-refinement-phenix--coot) |
| **NAMD · MDFF (Amber topology)** | NAMD configurations per stage, the sander / NAMD energy comparison, a preparation helper and the run script | NAMD reads the Amber topology natively; see [MDFF with NAMD](#mdff-with-namd-on-the-amber-topology-namd-mdff) |
| **Register census (MDATK)** | a script calling `python3 -m mdatk ensemble census` | which register (named set of defining base pairs) each decoy formed or approached, by folder and build condition; see [Decoy ensembles](#decoy-ensembles-map-model-scores-and-statistics) |
| **Ensemble comparison (MDATK)** | a script calling `mdatk ensemble compare` | two ensembles: closure, defining pairs, map occupancy, exact statistics and the detectable difference (modes compare / sweep / pilot) |
| **Map-model score (Q-score / CC)** | a script calling `mdatk map score` | per-residue Q-score (ChimeraX's `qscore`, on the models as they are) or MDATK's per-residue CC, and the models ranked by the dQ of named regions against a reference (scaffold) |
| **Body hybrids** | a script calling `mdatk pdb hybrids` | every old/new combination of up to six re-fitted bodies, optionally scored, with each body's main effect |
| **Custom script** | your bash, Python or other script (typed in, or copied from a file) and a run script that passes it the file names and checks its outputs | input and output files you declare; see [Custom scripts](#custom-scripts) |
| **Decoy interfaces (MDATK)** | a script calling `python3 -m mdatk decoys census / clusters / support` (from the Linux AppImage, the AppImage itself) | interface census of an ensemble between two sides, clusters of the contact fingerprints with medoid representatives (PDB outputs), support of rebuilt segments; see [Decoy interfaces](#decoy-interfaces) |
| **MDATK analysis**, **Existing file**, **Note** | nothing | link a plan to this project's analysis, feed an existing file into steps, annotate the canvas |

**Amber.** The defaults reproduce a working RNA protocol: OL3 + CP (phosphate oxygens retyped, see
below), the NBfix19 and 0BPh Lennard-Jones pair modifications applied with ParmEd (only offered with
OL3 + CP, whose atom types their masks assume; NBfix19's values are those of Mlýnský et al., JCTC 2026, with
their source recorded in [docs/NBFIX19.md](docs/NBFIX19.md)), SPC/E water in a 15 Å truncated octahedron, neutralising Na⁺,
optional Mg²⁺ balanced with Cl⁻ (a number of ions or a concentration, see [Ions](#amber-ions)), and the stages min1 (solute restrained) → min2 → heat (Langevin from
0 K) → NPT equilibration → NPT equilibration without positional restraints → production; the mdin files
match the hand-written reference files line for line. Other choices: RNA force fields OL3, LJbb,
ROC-RNA, YIL, DESRES, or *None* for a system without RNA (no RNA `leaprc` is sourced); waters TIP3P, OPC, OPC3, TIP4P-Ew, TIP3P-FB, TIP4P-D, TIP4P/2005; four Mg²⁺
models (see below); hydrogen mass repartitioning;
positional restraints (mask, weight, reference); helix distance restraints with `LISTOUT=POUT`;
temperature ramps; Berendsen / Monte Carlo barostat; stages split into segments for wall-time limits;
a separate script for the cluster with the production stages or any stages you choose (the main script
then waits for it, see above); resuming (finished stages are skipped); dry PDBs and dry, imaged
trajectories of the stages you choose (see [Amber MD stages](#amber-md-stages)). The engine is pmemd,
pmemd.cuda or pmemd.MPI (with an MPI launcher such as `mpirun -np {n}` or `srun`); Amber 24 and 26 use
the same input, the version is recorded in the scripts. The *Environment* section adds
`conda activate` / `module load` / `source amber.sh` lines.

**Input structure.** *Remove Rosetta virtual residues (VRT/XXX)* (on, part of *Prepare the PDB for
tleap*) drops the virtual residues of density-scored Rosetta models, which tleap cannot type. *Check
O3′–P links before tleap* (off by default; warn or stop) measures O3′(i)–P(i+1) of consecutive
nucleotides in every TER segment of the PDB tleap reads (after the preparation and the L-RNA naming)
with MDATK's model checks, copied into the step folder. tleap bonds them by name whatever the distance,
so a chain break left in a model (Rosetta numbers continuously across its cutpoints) becomes a bond
that the first minimisation has to relax, with a strain E = k(r − r0)² (Amber's k, no ½). Up to
*Longest unstrained O3′–P link* (2.0 Å) a link is a bond; from there to *Longest O3′–P link before a
break* (3.0 Å) it is listed with its strain, a warning; longer it is a break (as are links shorter than
1.4 Å or unmeasurable), and *Stop* ends the script before tleap. k and r0 come from the force field the
first tleap input loads: the check follows its `source` and `loadamberparams` lines into
`$AMBERHOME/dat/leap` (leaprc → parm10.dat) and the frcmods, a later term replacing an earlier one, O3′
typed OR for OL3 + CP, else OS; parm10.dat's OS–P is 230 kcal/mol/Å² and 1.61 Å (about 35 kcal/mol at
2.0 Å, 180 at 2.5 Å, 440 at 3.0 Å), unchanged by the frcmods of OL3, LJbb, ROC, YIL and DESRES and
copied for OR by the CP helper, and MDATK's default when no file can be read (the report names the
source). With the check on, the PDB is prepared, named and checked first, before the CP, L-RNA library
and TIP4P/2005 helpers and before every tleap run (the dry one of a two-pass build included). With an
existing input PDB the planner measures the links when the plan is written. A structure from a model
check's *Passed models* may be an empty slot (see [Model checks](#model-checks)): the script then stops
at its first line, before any helper or tleap, with the slot's message.

<a id="amber-ions"></a>**Ions.** *Ions of the input* (Solvent & ions; part of *Prepare the PDB for tleap*) decides what
happens to the ions a PDB already holds: residues of a single metal or halide atom (MG, NA / Na+, K, CL / Cl- …, by
element or atom name, as MDATK's PDB hygiene finds them), e.g. the Mg²⁺ and Na⁺ of a structure taken from an earlier
simulation. *Keep* (default, as before; crystal-bound Mg²⁺ is sometimes kept on purpose): tleap builds them, the
build's Mg²⁺ and salt come on top, and the neutralising cations count their charge (tleap neutralises the whole unit).
*Remove*: the PDB preparation drops them before tleap and its log lists them (`removed the ions of the input: 52 Na+,
10 Mg2+`); kept ones are listed too. When the input PDB exists, or an earlier step's data give the count (the PDB
hygiene step's), the planner counts them and warns when the build adds Mg²⁺ or salt on top, with the Mg²⁺ in all and
the concentration they give in the estimated box (below), e.g. *in.pdb already holds 52 Na⁺, 10 Mg²⁺; they are kept
…, and the build adds 10 Mg²⁺ on top: about 20 Mg²⁺ in ≈24,000 waters, ≈46 mM*, and names the fix; kept ions and
no ions added is an info.

*Mg²⁺ given as* and *Extra salt given as* choose between a number (*Mg²⁺ ions*, *Extra salt pairs*, as before) and a
concentration (*Mg²⁺ concentration*, default 10 mM; *Extra salt concentration*, default 150 mM, cation / Cl⁻ pairs
besides the neutralising cations). tleap cannot compute, so a build with either as a concentration runs tleap twice:
`…_tleap-box_….leap` is the final input up to and including the `solvateoct` / `solvatebox` line and saves the box
without ions; a small standard-library helper (`…_ions_….py`) counts its waters N (residues WAT) and writes
`…_ions_….leap` with the `addIonsRand` lines in the order of a build by numbers (neutralising cation, Mg²⁺, salt
cation, Cl⁻: two per Mg²⁺ when balanced, one per salt pair), each count round(c × N / 55.4 M), halves up; the final
`…_tleap_….leap` reads it with `source`. Its log (and the build's) lists the waters, the solute's charge, the ions the
input brought, each count with its formula and the concentrations of the box. 55.4 M is the water molarity OpenMM's
Modeller uses (`modeller.py`: "Pure water is about 55.4 molar (depending on temperature)"), and so MDATK's OpenMM
step: the two steps count ions alike. It is water at about 20 °C (998.2 g/L / 18.015 g/mol = 55.41 M); at 25 °C it
is 55.34 M, at 300 K 55.32 M, at 4 °C 55.51 M, differences far below the rounding to whole ions. The tooltip of
*Extra salt pairs* said 55.5 M (water at 4 °C) before and now says 55.4 M too. The concentration counts the waters of the box
before the ions replace some of them, and the build's own ions only: the input's Mg²⁺ (kept) come on top, unless
*Count the input's Mg²⁺* is ticked, when the build adds only the difference. The second run solvates the same
structure with the same command, box and buffer; tleap's solvation places copies of the solvent box around the
solute and removes the overlapping waters, with no random element (only `addIonsRand` places ions at random), so it
builds the same box (the topology check reports whether the waters left and the ions added account for the waters
counted, as `addIonsRand` puts each ion in the place of a water). The planner shows the formula and, with an
existing input PDB, an estimated count: ≈ waters from the solute's extent (+3 Å), the buffer and the box shape (a truncated octahedron whose inscribed sphere has the radius of
half the largest extent plus the buffer; a box of the extents plus twice the buffer; a cube of the largest), less
15.5 Å³ per heavy atom, 0.0334 waters per Å³ — a rough estimate (±20 %); the script counts tleap's. A build by numbers
writes the same files as before.

**L-RNA.** *Name L-nucleotides for leap* (on by default) runs MDATK's PDB tools, copied into the step
folder, on the starting structure before tleap: residues whose sugar chirality (C1′, C3′, C4′) is L
get the Dudek & Trylska names (LA LC LG LU, LA5/LA3 … at chain ends), the others Amber names; *Force L
for* (e.g. `C:45-73`) overrides the detection, and *5′/3′ terminal names* can be switched off for
libraries that map chain ends with `addPdbResMap` (plain LG, as `to_lrna.sh` wrote). This replaces
`to_lrna.sh`.

*L-RNA library* decides where the L units and their parameters come from:

- **Generated by MDATK.** The build script writes `LRNA.lib` and `frcmod.lrna` from the force field in
  use (OL3, or OL3 + CP with the retyped library or your own CP frcmod) with a small standard-library
  helper. An L-nucleotide is the mirror image of a D-nucleotide, and every Amber term is unchanged by
  mirroring except a dihedral or improper whose phase is not 0° or 180°: that one needs the phase −γ.
  In OL3 every such term contains O5′ or O4′ (α O3′-P-O5′-C5′, γ O5′-C5′-C4′-C3′, χ O4′-C1′-N-C).
  So, as in Dudek & Trylska's scheme, the L units give these two oxygens their own types: LD for a
  bridging O5′, LH for a 5′-OH, and, with CP, LE for O4′ (OR and OS are different types there).
  `frcmod.lrna` repeats every term of their D twins for the new types (masses, Lennard-Jones, bonds,
  angles, and dihedrals and impropers with mirrored phases). `LRNA.lib` holds the D units mirrored
  (tleap builds missing hydrogens from these templates) and named the Dudek way inside and out: LA LC
  LG LU, LA5 / LA3 / LAN …. Because the names live inside the units, ambpdb writes L names back out
  and a two-pass build keeps the L units. The tests check what must hold: built with tleap, a D duplex
  and its mirror image have the same sander energy, term by term, for OL3 and OL3 + CP. Without the
  mirrored phases the dihedral energy of an 8-bp duplex is off by about 3 kcal/mol.
- **My own files.** The libraries and parameters listed under *Force field* (Dudek & Trylska's
  `nucleic12_LRNA.lib` + `parm10_LRNA.dat`, or your own `LRNA.lib` + `frcmod.LRNA`).
- **Automatic** (default). Generated when the structure is known to have L-RNA residues when the plan is
  made (an existing input PDB with L-RNA residues, *Force L for*, or an L-RNA helix or a chimera with
  L-RNA segments straight from the builder; L-DNA does not count, the library has no units for it), the
  force field is OL3 or OL3 + CP, and no own L-RNA files are listed or loaded (extra libraries, a
  parameter file defining LD / LH / LE, or load commands in the leap fields); own files otherwise. For a
  structure that an earlier step makes (mutation, fitting, FARFAR2 …), choose *Generated by MDATK*.

The generator refuses a parameter set with a dihedral or improper whose phase is not 0° / 180° and
contains none of the twinned types (e.g. a 2′-OH torsion from an extra frcmod): the generated library
could not make such a molecule's mirror image equal in energy. With CP from an own frcmod and an own
CP residue library, use your own L-RNA files too (the generated units mirror AmberTools' `RNA.lib`).

When the input PDB exists, the build step checks it and reports L residues without a library as an
error.

<a id="l-dna"></a>**DNA and L-DNA.** When the structure has DNA (from the structure builder, or DA/DC/DG/DT or
L-DNA residues in an existing input PDB), the build sources the *DNA force field* after the RNA one:
**OL24** (default; Zgarbová, Šponer & Jurečka, JCTC 2025: OL21 with refined δ and deoxyribose τ1 torsions
and the χOL3 glycosidic torsion), **OL21** (JCTC 2021: OL15 with refined α / γ) or **OL15**, AmberTools'
`leaprc.DNA.OL24` / `OL21` / `OL15`. A structure without DNA is built exactly as before. The DNA types are
not RNA's (C3′ C7, C5′ CJ, χ on CK / CM / C1 / C2 against RNA's C5 / CP / C4 / CS), so RNA and DNA in one
structure each keep their own terms. The naming step then gives DNA its Amber names too (DA5 / DA3 …, and
L-DNA MDATK's LDA LDC LDG LDT, three characters at the chain ends too, also from the CCD's 0DA …). A PDB
residue name has three characters, and tleap reads no more: the build maps an L-DNA residue at a chain's
5′ / 3′ end to the library's end unit (LDA5 / LDA3 …), as `leaprc.DNA` maps DA to DA5 / DA3.

*L-DNA library* (Automatic: generated when the structure has L-DNA; or Generated / My own files) works as
the generated L-RNA library does, from the DNA force field's own files (`ff-nucleic-OL24.lib` with
`parm10.dat`, `frcmod.ff14SB` and `ff-nucleic-OL24.frcmod`; the OL21 / OL15 equivalents): `LDNA.lib` holds
the D units mirrored and named LDA LDC LDG LDT (end units LDA5 LDA3 LDAN …, whose residues are still named
LDA …, so topologies and the PDB files written from them keep three-character names), and `frcmod.ldna` the terms of the new
types with mirrored phases. In DNA two oxygens are not enough: OL15 / OL21 have ε and ζ terms through O3′
(C2′/C4′-C3′-O3′-P, C3′-O3′-P-OP) and OL24 adds δ (O3′-C3′-C4′-C5′) and τ1 (O4′-C1′-C2′-C3′), so every
sugar and backbone oxygen gets a twin: O5′, O4′ and O3′ typed OS become **LS**, the 5′/3′-OH (OH) **LT**
(distinct from the L-RNA types, whose χ differs). Every handedness-dependent term of the three force
fields contains one of these oxygens. The tests check, for every unit of OL15, OL21 and OL24, that the L
unit at the mirror coordinates has the D unit's dihedral energy (to 10⁻⁹ kcal/mol; without the twins it
differs by up to 1.6, 2.6 and 38 kcal/mol per residue), and, where AmberTools is installed, that tleap and
sander give a D-DNA duplex and its mirror image the same energy term by term. At a D/L junction the
torsions across the link take the types of the residue that owns each oxygen (ζ through the D residue's
O3′ keeps the D phase), as the L-RNA library does.

<a id="mirror-benchmark"></a>**An independent benchmark.** Bao, Xu & Huang, "Into the Mirror: Assessing Force Field
Compatibility across Nucleic Acid Chirality", J. Chem. Theory Comput. 2026, doi:10.1021/acs.jctc.6c01864 (with
its Supporting Information and the data on Zenodo, doi:10.5281/zenodo.22313716), tested mirror-image nucleic acids
with CHARMM36, OL3, OL3_L (Dudek & Trylska's L-RNA set, with mirrored phases), OL21 and OL24.

- **Energy.** Its Table S2 lists the torsion terms whose phase is not 0° or 180°, those that give an L molecule
  another energy than its D mirror image:
  - CHARMM36: β only;
  - OL3: α, γ, χ;
  - OL21: α, β, γ, ε, ζ, χ;
  - OL24: OL21's and δ, τ1.

  For 2–4 bp, the mirror-image energy is off by up to 0.2 (CHARMM36, RNA), 3.8 (OL3), 1.4 (OL21) and 29.5
  kcal/mol (OL24) (Tables S3, S4). Negating those phases, as OL3_L does and as the paper did by hand for OL24,
  restores the D energy exactly. MDATK's twin types cover every term of Table S2 for the force fields it builds:
  - L-RNA: α, γ through O5′, χ through O4′.
  - L-DNA: β, γ through O5′; ε, ζ, δ through O3′; χ and τ1 through O4′.
- **L-RNA.** For an L-RNA duplex, OL3 and OL3_L sample the same ensemble, close to the experimental survey: the
  mirrored phases barely change RNA structure. MDATK's generated L-RNA library is OL3_L applied to the force field
  in use.
- **L-DNA.** The paper's L-DNA was simulated with the unflipped OL21 and OL24 (mirrored OL24 only as a
  single-point check). Their broader, multimodal torsion distributions and OL24's A- and Z-DNA problems were
  obtained with that setup, and the paper links them to those terms. MDATK's mirrored L-DNA instead behaves
  exactly as the same force field does for D-DNA: equivalent, and as accurate as the force field is for D-DNA.
  The paper did not simulate that combination.
- **D/L junctions.** No force field was fitted for them. The paper's heterochiral DNA (1FV7, DL7, 1FV8) used the
  unflipped force fields and matched the NOEs reasonably, but its L-thymidine in DL7 sits about 10–35° below the
  NMR χ. MDATK's treatment is compared with experiment in [docs/VALIDATION_DL7.md](docs/VALIDATION_DL7.md)
  (project: [validation/dl7](validation/dl7/README.md)), with the paper's DL7 systems as the baseline:
  - DL7 built with MDATK's mirrored L-DNA and the build of its mirror image agree term by term to 0.006 kcal/mol
    (OL21 and OL24), where the paper's own topologies differ in the dihedral term by 6.1 and 53.4 kcal/mol.
  - In 12 µs of MD the mirrored L-thymidine fits its NOE intensities 20–35 % better than the unflipped one, with
    both force fields. It holds the phosphate before it in the state that DL7's NOEs, and a crystal structure of an
    RNA duplex with an L-uridine (36LL), have. The phosphate after it is wrong with every parameter set.
  - The junction rule itself (ζ by the O3′ side's sugar, α by the O5′ side's) is tested by
    [junction_hand.py](validation/dl7/junction_hand.py) on a base-free junction, with energy models that treat a
    molecule and its mirror image alike (AIMNet2, GFN2-xTB, DFT). It holds for their whole energies and for the part
    that Amber leaves to its ζ and α terms.

The twins also get their D types' Mg²⁺ terms: the microMg / nanoMg pair terms (LS as OS, LT as OH), and,
for the 12-6-4 model, a polarizability table `lj_1264_pol_mdatk.dat` with a line per twin type (ParmEd's
`add12_6_4` stops on an atom type its table lacks; the same table now carries the L-RNA types LD / LH / LE
when the structure has L-RNA, which 12-6-4 builds with L-RNA needed). NBfix19 is fitted for RNA and **kept off the DNA**: ParmEd changes Lennard-Jones pairs by LJ type, which
DNA atoms share with RNA, so the ParmEd input first gives the DNA atoms of NBfix19's types their own LJ types
(`addLJType` on the DNA residues: base NB / NC and H, terminal HO, and with the plain types phosphate O2 and
bridging OS together with the L-DNA twin LS, which tleap merges with OS), and every NBfix19 pair names the
RNA atoms only (masks such as `@%NB,NC&!:DA,DA5,…`; RNA-DNA contacts keep the standard terms). 0BPh is left
as it was: with the retyped CP library it addresses OP / OR, which DNA does not have; with the plain types
its H5 / H4 - OS pairs are written for the RNA and the DNA oxygens alike (a warning says so). A test runs
the lines through ParmEd on a topology of RNA, D-DNA and L-DNA residues whose types share LJ types as tleap
merges them: no pair of a DNA atom changes by NBfix19, and 0BPh changes D- and L-DNA the same way.

> **L residue names must match the library.** MDATK writes the Dudek names (LA LC LG LU, LA5/LA3 …).
> A library whose units have other names (e.g. A0/C0/G0/U0 with A05/A03 terminals) needs
> `addPdbResMap` lines under *Leap commands before loadpdb*. Without them tleap invents
> parameterless units for LC and LG, and, without any warning, builds LA and LU as the lanthanum
> and lutetium ions of AmberTools' `atomic_ions.lib`; the atoms it cannot place land near the origin,
> and the solvent box grows to fill the gap (in one case 13 times the volume and an hour of tleap).
> The planner reads the library's unit names and the map, reports every unmapped L name as an
> error, and suggests the map lines; when an earlier step makes the structure, it checks every name
> MDATK may write (LA LC LG LU, with *5′/3′ terminal names* also LA5 / LA3 …) and warns. The build
> script also checks before the first tleap, for builds with own libraries (listed under
> *Extra residue libraries* or loaded with `loadOff` in the leap commands): a small standard-library
> helper reads the L names of the renamed PDB, the units of every library the tleap input loads
> before `loadpdb` (a name in leap's search path is looked up in `$AMBERHOME/dat/leap`) and its
> `addPdbResMap` lines, and stops the script on a name that is neither a unit nor mapped. A library
> it cannot read gives a warning and the build goes on. The topology check (below) is the last net.
> The warning for a structure from an earlier step and the check in the build script come with an
> L-RNA set-up only: *My own files* chosen under *L-RNA library*, a structure known to have L
> residues (*Force L for*, an L helix, an input PDB with L sugars), or an own library that looks like
> an L-RNA one (it uses the atom types LD / LH / LE, or has nucleotide units named the L-RNA ways:
> LA…, A0…, 0A…, with their 5′ / 3′ / N forms; D libraries of modified nucleotides such as
> `all_modrna08.lib` do not count). A D build with, say, a ligand library is written as before.

<a id="l-labels"></a>**L names in the topology.** tleap labels every residue (`%FLAG RESIDUE_LABEL`) with the name
stored in the unit it built it from. MDATK's generated L-RNA and L-DNA libraries store L names (LA, LG5 …, LDA …),
but some L-RNA libraries store the D names in their L units (G5, C, A … C3): the parameters are L (atom types LD / LH
/ LE …), the labels say D, and every step after the build that reads the hand from the label (NAMD MDFF's chirality
restraints and the fitted model it writes, MDATK's analyses) takes those residues for D. *L names in the topology*
(L-RNA section; Automatic, Yes, No) runs a small standard-library helper (`…_labels_….py`) after tleap and ParmEd: it
reads the PDB tleap read (where MDATK's naming named the L residues), matches its residues to the topology's in order
(tleap keeps the PDB's order; waters and ions come after) and gives every residue the PDB names L and the topology
labels otherwise MDATK's L name: L + base + the terminal suffix of the label (G5 → LG5, C → LC, C3 → LC3; also the
A0 / G05 units of older libraries), LD + base for L-DNA. Only the 4-character fields of `RESIDUE_LABEL` change, in
place (the topology keeps its name); the helper checks that no other line changes, and stops the script, leaving the
topology as it was, when the residues do not match (fewer topology residues, or a nucleotide whose base differs).
ParmEd cannot do it: its `change` action takes CHARGE, MASS, RADII, SCREEN, ATOM_NAME, AMBER_ATOM_TYPE / ATOM_TYPE,
ATOM_TYPE_INDEX, ATOMIC_NUMBER and TREE_CHAIN_CLASSIFICATION only (ParmEd 4.3.1, `parmed/tools/actions.py`), and no
action renames residues. In a two-pass build the dry topology is relabelled too, before ambpdb, so ambpdb writes L
names and the second tleap reads them (without it, the L residues reach the second tleap under D names, and tleap
builds them from the D units). *Automatic* is *Yes* with your own L-RNA files (the same L-RNA set-ups that get the name
check above) and *No* otherwise: the generated libraries write L names already, and a D build has none. For implicit
solvent, the relabelled residues are then treated as those of the generated libraries: sander's igb=8 gives its
nucleic-acid GB parameters to D names only, and the OpenMM step reads MDATK's names under their standard ones (see
[Implicit solvent](#implicit-solvent)). The topology check reports every nucleotide whose label tells another hand
than its sugar geometry.

The optional
**two-pass build** (L-RNA naming → dry tleap → ParmEd → ambpdb, keeping the dry topology's residue
names → solvated tleap → ParmEd) is kept for set-ups that need the dry intermediate files.

**OL3 + CP library.** The CP correction of Steinbrecher, Latzer & Case (JCTC 2012) gives the phosphate
oxygens their own Lennard-Jones types: non-bridging OP (Rmin/2 1.7493 Å, ε 0.21 kcal/mol) and
bridging OR (1.7718 Å, 0.17 kcal/mol). AmberTools' `RNA.lib` types them O2 / OS like other oxygens
(O4′ is also OS), so by default (*CP parameters: Retyped library*) the build script writes
`RNA_CP.lib` (OP1/OP2 → OP; bridging O5′/O3′ → OR; terminal hydroxyls and O4′ unchanged) and
`frcmod.cp` (the CP values plus every parm10.dat bonded term of O2 / OS repeated for OP / OR) from
the AmberTools installation, and loads them after `leaprc.RNA.OL3`. The NBfix19 and 0BPh masks then
address the phosphate oxygens as `@%OP` / `@%OR`, as their authors describe (0BPh: "H5−OR/OS and
H4−OR/OS atom types", OR in OL3CP). *Own frcmod file* loads a CP parameter file you provide instead
(masks stay `@%O2` / `@%OS`). Only standard (D-) residues are retyped; L-RNA libraries keep their own
types (Dudek & Trylska type O5′ and O4′ as LD; other libraries give O4′ its own type, e.g. LE). With
*NBfix19 / 0BPh / CP for L-RNA* (on by default, also when the input PDB already has L names) a build with L-RNA
declares the L-RNA library's types for tleap
(`addAtomTypes { { "LD" "O" "sp3" } { "LH" "O" "sp3" } { "LE" "O" "sp3" } }`)
and adds the same pairs for its oxygen type: `changeLJPair @%HO @%LD 3.03 0.01` (NBfix19),
`@%H5 @%LD 2.8808 0.0505` and `@%H4 @%LD 2.9308 0.0505` (0BPh). A build has L-RNA with MDATK's generated L-RNA
library (its own types: LD LH, and LE with the CP library) or with L-RNA files of your own: *My own files*, a
listed or loaded library with L units or L-RNA types, a parameter file defining LD / LH / LE, or a structure
known to have L residues. A D build gets none of these lines (before 0.1.5 every build did). The CP correction of
L residues comes with the L-RNA parameter file (e.g. `frcmod.LRNA`); the types are editable (*L-RNA atom types*)
for libraries that name them differently.

**TIP4P/2005.** AmberTools ships no TIP4P/2005 files. The build script derives `frcmod.tip4p2005` and
`tip4p2005box.off` from AmberTools' TIP4P-Ew files with the Abascal & Vega (2005) values (ε/k 93.2 K,
σ 3.1589 Å, q_H 0.5564 e, d_OM 0.1546 Å; Rmin/2 1.772873 Å, ε 0.185207 kcal/mol), keeps residue
WAT and the atom names (so `:WAT` masks and SETTLE work) and maps crystal waters to it. A 200 ps NPT
run of 608 waters (sander, 298 K, 1 bar, 9 Å cutoff, PME) gave 0.9964 ± 0.002 g/cm³ against the
paper's 0.9979; sander keeps the extra point at 0.1546 Å. There are no Na⁺/K⁺ or 12-6-4 parameters
for TIP4P/2005: neutralising ions come from the TIP4P-Ew (Joung–Cheatham) set, with a warning, and
12-6-4 is not offered. microMg / nanoMg include the authors' TIP4P/2005 Cl⁻ (Grotz & Schwierz 2022,
Table 2).

**GB radii.** *GB radii (PBRadii)* (Solvent & ions) chooses the intrinsic radii tleap writes into the topology
(`RADII`, named in `%FLAG RADIUS_SET`), which only generalized Born implicit solvent uses: *Default* writes
nothing and keeps tleap's own default, mbondi (leap's help text; none of the leaprc files MDATK sources sets
another), as before; mbondi3, mbondi2, mbondi, bondi or amber6 add `set default PBRadii <set>` before `loadpdb`
(a `set default PBRadii` in the step's own leap commands comes later and wins). Each GB model was made for one
set (Amber manual): mbondi3 for GBn2 (igb=8, whose parameters were refined for nucleic acids; for RNA mbondi2 gives
the same radii, Nguyen et al. 2015), mbondi2 for OBC (igb=2 / 5), mbondi for HCT (igb=1), bondi for GBn (igb=7).
The build's topology data carry the set, and the OpenMM step compares it with its GB model. A topology for implicit solvent
is built with the water model *none* (no box, no water, no ions).

> tleap merges atom types with identical Lennard-Jones parameters: HO (2′-OH hydrogen) shares its LJ
> type with water HW (both have zero LJ terms) and O2 with base carbonyl O. ParmEd's
> `changeLJPair @%HO @%O2` / `@%OS` therefore also changes water-H…O2/OS and HO…O interactions. The
> wizard warns, and *Separate HO and O2 Lennard-Jones types first* (`addLJType @%HO`,
> `addLJType @%O2`; with the CP library only `@%HO`, since the phosphate oxygens are already OP)
> restricts the pairs to the intended atoms. It is on by default for new projects since 0.0.5.1;
> untick it only to reproduce a protocol that did not separate them (projects saved earlier keep their
> setting). In a real TIP3P build the HW Lennard-Jones type held 18,716 atoms:
> 18,700 water hydrogens and 16 hydroxyl hydrogens. The topology check's log lists every
> Lennard-Jones type shared by solute and water atoms.

**Mg²⁺ models.** *Mg²⁺ Lennard-Jones model* in the build step:

| Model | What MDATK writes | GROMACS |
|---|---|---|
| 12-6 (default) | nothing extra: the Li & Merz 12-6 parameters loaded with the water model | yes |
| 12-6-4 (Li & Merz) | loads `frcmod.ions…_1264_<water>` and runs ParmEd `add12_6_4 :MG` | no (C4 terms) |
| microMg / nanoMg (Grotz, Cruz-León & Schwierz) | a frcmod with the optimised Mg²⁺ Lennard-Jones terms, and ParmEd `changeLJPair` lines with the authors' Mg²⁺–RNA pair terms for all 27 parmBSC0χOL3 atom types, plus their Mg²⁺–Cl⁻ pair | yes, as `[ nonbond_params ]` |

microMg and nanoMg are plain 12-6 models, so they work in GROMACS. microMg keeps the experimental
(µs) water exchange. nanoMg exchanges water on the nanosecond scale, which helps sample ion binding.
Their Mg²⁺–RNA pair terms (scaled combination rules, the same scaling for every RNA atom type)
reproduce binding to phosphate oxygens. Mg²⁺–water uses the Lorentz-Berthelot rule. The numbers come
from the authors' GROMACS parameter files and are cited in `mdatk/workflows/mg_params.py` with commit
links:

- TIP3P: JCTC 17, 2530 (2021), doi:10.1021/acs.jctc.0c01281
- SPC/E, TIP3P-FB, TIP4P/2005, TIP4P-Ew, TIP4P-D: JCTC 18, 526 (2022), doi:10.1021/acs.jctc.1c00791.
  For TIP4P/2005, Table 1 of the paper repeats the microMg Mg–OP pair (0.2217 nm / 6.6266 kJ/mol) in
  the nanoMg row; the nanoMg λ factors of that row and the authors' parameter file both give
  0.2197 nm / 7.6257 kJ/mol, which MDATK uses.
- OPC (the SPC/E values, shown to transfer): J. Chem. Phys. 156, 114501 (2022), doi:10.1063/5.0087292

Where a paper's table and the parameter file differ, the file is right: N. Schwierz confirmed that
the files on GitHub match the published scaling factors and the tables carry transcription errors.
For TIP4P-D microMg, σ(Mg–OP) is 0.2598 nm (λσ = 1.3255; Table 1 prints 0.2197 nm, and nanoMg is
affected likewise); for TIP3P nanoMg σ(Mg–OP) is 0.2279 nm (not 0.2277); for OPC microMg σ(Mg–Cl)
is 0.4318 nm (not 0.4316). MDATK uses the file values throughout, so every water model above has
both microMg and nanoMg. OPC3 has no published set.

The authors publish no Amber files, so MDATK converts their values: Rmin/2 = 2^(1/6)·σ/2,
Rmin_ij = 2^(1/6)·σ_ij, 1 kcal = 4.184 kJ. An Amber build with these sets, converted to GROMACS, gives
the published σ/ε in `[ nonbond_params ]` (checked by the opt-in integration test).

- **Order.** The pair lines come after every `addLJType`, including NBfix19's `addLJType @%NB,NC` and
  *Separate HO and O2 types*, because `addLJType` resets the pair terms of the atoms it moves.
- **CP library.** With the retyped CP library (the default) the phosphate oxygens are OP / OR; they
  get the authors' O2 / OS terms, and the build step says so. This is MDATK's choice: the authors fitted
  against plain OL3 oxygens.
- **Ion atom type.** The frcmod defines the ion's terms for both type names in use: `Mg2+` (the
  type of the `MG` unit in AmberTools' `atomic_ions.lib`) and `MG` (the older type of `parm10.dat`
  and `leaprc.RNA.OL3`). On AmberTools 26 the `MG` unit carries `Mg2+` with charge +2, so the
  published terms applied in earlier MDATK versions too (checked on a built nanoMg / TIP3P topology).
  The second name only guards against a release that types the unit differently, and the topology
  check (below) shows the ion's type, charge and terms in every build. tleap's message
  `MG has a charge of 0. Adding the ions anyway.` during `addIonsRand mol MG` is misleading: the
  ions carry +2 and MDATK's 2 Cl⁻ per Mg²⁺ leave the box neutral.
- **Other types.** Atom types outside the authors' table get no pair term from the table, and the
  combination rule with these ions binds Mg²⁺ several times too strongly. Before 0.0.5 that was
  the case for the oxygens of an L-RNA library. Now each L-RNA atom type of a build with L-RNA (see
  above) gets the term of its D-RNA twin (*L-RNA atom types*: LD and LE as OS, LH as OH; `TYPE:REF` for
  others, e.g. `LX:OS`; a D build gets no L-RNA pair terms), and
  *Extra Mg²⁺ pair types* does the same for any library (`XO:OS XH:OH`). References: the 27
  parmBSC0χOL3 types and the CP types OP / OR. Choose the reference with the same Lennard-Jones
  terms as the type (its LJ twin): tleap merges types with equal LJ terms, and a pair set for one
  applies to all of them (the topology check reports conflicting maps). The planner reads the extra
  residue libraries and warns about atom types without a reference.
- **Topology check.** *Check the final topology* (on by default) runs a small standard-library
  Python script on the final parm7. It stops the build script when:
  - the box is not neutral, when it should be (neutralised, and Mg²⁺ balanced with Cl⁻ or none added);
  - fewer Mg²⁺ than requested are present;
  - a Mg²⁺ does not carry +2;
  - with microMg / nanoMg, the ion's own Lennard-Jones terms are not the published ones;
  - with microMg / nanoMg, a solute atom type with Lennard-Jones terms has no explicit Mg²⁺ pair term;
  - a residue named as a nucleotide (A, G5, LA, LU3 …) has fewer than 10 atoms: tleap matched the name to
    another unit, such as the lanthanum ion LA (also for dry L-RNA builds).
  - with the generated L-RNA library, the number of topology residues carrying LD / LH / LE differs from
    the number of L residues in the PDB that the final tleap read: D units were loaded for L residues,
    and the L strand would be simulated as D.

  It also reports, without stopping: the waters and every ion of the box with the concentration it gives (count ×
  55.4 M / waters); every nucleotide whose residue label tells another hand than its sugar geometry (measured on
  the build's coordinates as NAMD MDFF measures it), with the fix (*L names in the topology*); and, for ions by
  concentration, the Mg²⁺ count the script computed (the check's *fewer Mg²⁺ than requested*) and whether the waters
  left and the ions added account for the waters counted in the box.

  The report is written to `…_check_….log`. It reads the stored coefficients, so it also catches a
  misspelt mask or a later `addLJType` that reset a pair.
- **ParmEd output.** ParmEd's messages, including skipped masks, go into the step's log.
- **Cl⁻.** Amber's Cl⁻ is kept (except with TIP4P/2005, where Amber has none and the authors' Cl⁻ is
  used); only the Mg²⁺–Cl⁻ pair takes the authors' value, which was fitted with
  their Cl⁻ model. Without that pair (*Mg²⁺–Cl⁻ pair term* unticked), Mg²⁺–Cl⁻ follows the combination
  rule with the optimised Mg²⁺. That is not a published combination and gives far too strong Mg²⁺–Cl⁻
  contacts, so the build step warns about it.

> With *CP parameters: Own frcmod file*, the file is loaded after `leaprc.RNA.OL3`. If it defines new
> atom types (OP / OR) and no CP residue library is loaded, no atom uses them and the CP correction
> has no effect. The build step warns when it can read the frcmod and finds such types.

**GROMACS.** ParmEd's GROMACS writer (and acpype) keep only the diagonal Lennard-Jones terms, so the
NBfix19 / 0BPh pairs would be lost silently. MDATK's conversion script therefore gives every LJ type
its own name and adds the modified pairs from the Amber tables as `[ nonbond_params ]` (and, for 1-4
interactions, `[ pairtypes ]` scaled by fudgeLJ); the microMg / nanoMg pair terms are carried over the
same way. Converting such a topology with acpype is an error, and 12-6-4 topologies cannot be
converted. Checks cover grompp warnings that stop a run with
`-maxwarn 0` (Berendsen coupling, Parrinello-Rahman with new velocities), `-update gpu` restrictions
(no Nose-Hoover, no virtual-site waters such as OPC / TIP4P-Ew), `mass-repartition-factor`
(GROMACS 2024+ only), time steps that need hydrogen mass repartitioning, and more.

### Amber MD stages

The stages of *Amber · MD stages* run in order, each from the previous one's restart. Besides its mdin,
every MD stage says what else happens with it. *Production stage* did all of it at once and is now the
shorthand of the four options after it, which take it apart, so that a chained protocol whose
temperature, time step or restraints change between stages can run on a cluster as a whole and still
pass on only the frames meant for analysis:

| Stage option | Values | What it does |
|---|---|---|
| *Production stage* (`production`) | off / on | the shorthand the Auto settings below follow: the separate script (with the step's *Separate production script*), the *Trajectory* output, and with the step's *Dry, imaged production trajectory* the dry production trajectory `dry-prod.nc` |
| *Run in the separate script* (`separate`) | Auto / Yes / No | which script runs the stage. Auto: the separate script when it is a production stage and *Separate production script* is on; Yes: the separate script, whatever those say; No: the main script |
| *Pass the trajectory on* (`export`) | Auto / Yes / No | whether its trajectory goes out on *Trajectory* to analysis and VMD steps. Auto: when it is a production stage (with Auto on every stage and no production stage with frames, the last MD stage with a trajectory goes out, as before); Yes: always (it needs ntwx > 0); No: never. Once a stage says Yes or No, no other stage goes out in place of the ones asked for |
| *Pass on each segment's restart* (`pass_restarts`) | on / off | an output of its own for the restart pmemd writes at the end of every segment of the stage (`restart_<stage>-001`, `-002` …; `restart_<stage>` for a stage of one segment): the whole system with its velocities and box, in double precision, for steps that branch from it (quenches from a hold, replicas, windows), which continue it exactly (*Velocities* Auto: irest=1). For snapshots at fixed times, give the stage segments that end at those times: a 10 ns hold as 4 segments of 2.5 ns passes on restarts at 2.5, 5, 7.5 and 10 ns. With a Langevin thermostat leave `ig` empty, so the segments do not repeat the same random forces |
| *Dry trajectory label* (`dry`) | a label; empty: none | right after the stage, cpptraj images its trajectory (`autoimage`), strips the step's *Strip mask (trajectory)* and writes `<project>_<step>_dry-<label>.nc`, an output of its own (`dry_<label>`); the stages with one label are concatenated in stage order into one file, made after the last of them; `prod` joins `dry-prod.nc` |
| *Dry PDB of its last frame* (`dry_pdb`) | off / on | right after the stage, cpptraj strips the step's *Strip mask* from its final restart into `<project>_<step>_dry-<stage>.pdb`, an output of its own (`dry_pdb_<stage>`); needs no trajectory frames |

A minimisation stage has none of them (values set there are ignored). The step's own options: *Separate
production script* (on by default; a stage's Yes or No takes precedence), *While the separate script has
not finished* (*Exit status 75* or *Exit 0 + .waiting file*, see [Running steps](#running-steps)), *Dry PDB
before production* (on by default: the last restart of the main script, stripped into `dry.pdb`), *Dry,
imaged production trajectory* (`dry_traj`: `dry-prod.nc` of the production stages with a trajectory and
no dry label of their own, plus the stages labelled `prod`), *Strip mask* (the dry PDBs) and *Strip mask
(trajectory)* (the dry trajectories). A step that uses none of the stage options is written exactly as
before.

For example an annealing cycle in one node, of which only the 300 K relaxation may enter the analysis:
heat1 (ramp 300 → 340 K), hold1 (340 K), cool1 (ramp 340 → 300 K) and relax1 (300 K), all four with *Run in
the separate script: Yes*, *Pass the trajectory on: No* on the first three and *Yes* on relax1, the *Dry
trajectory label* `relax1` on relax1 and *Dry PDB of its last frame* on heat1. The separate script runs
the four pmemd runs; after heat1 it writes `apt1_03_dry-heat1_….pdb` (the structure at the top of the
ramp), after relax1 the dry topology and `apt1_03_dry-relax1_….nc`, whose cpptraj input reads relax1's
trajectory alone. The main script runs no pmemd at all and only waits for the separate script. The step's
outputs are *Topology*, *Final restart*, *Trajectory* (relax1), *Dry topology*, *Dry trajectory relax1*
and *Dry PDB of heat1*, so a VMD or analysis step can be connected to the 300 K frames alone. After an
Amber MD step that ended at 300 K, `mdatk workflow check` gives this node no warning.

Where the dry copies are made:

- each right after the last segment of its stage (of a label: of its last stage), in the script that runs
  that stage: a separately run stage dries in the separate script, a stage of the main script in the main
  script. The first dry trajectory of each script also writes the dry topology
  (`<project>_<step>_dry.parm7`);
- cpptraj writes `<file>.part`, renamed once complete, so a copy cut off by the stop button or a wall-time
  limit never counts as made: the main script's waiting check tests the separate script's dry copies too,
  so it keeps waiting, and *Check previous runs* calls the run partial;
- the main script's stages before the separate script are not run again once it has finished, so their
  dry copies come after that part: each is made when one of its stages ran (not when it was skipped as
  finished), and when it is missing (asked for later) or older than the output of one of its stages. A
  dry production trajectory of such stages is made the same way;
- `dry-prod.nc` at the end of the script that runs its last stage and the step's `dry.pdb` keep the lines
  0.0.12 wrote (no `.part`).

The checks:

- **errors:** a stage of the main script between two separately run stages (the later one would start from
  a restart that the main script writes only once the separate script has finished, so neither could
  finish; *Production stage* on stages that are not next to each other counts too, and the GROMACS step
  has the same rule for its production stages); a dry label on a stage without trajectory frames (ntwx =
  0); a label with characters other than letters, digits, `-` and `_`; the reserved labels `pdb`,
  `topology`, `trajectory` and `pdb_…` (the names of the step's other dry outputs); a label that reads as
  true or false (`false`, `no`, `off` …); two labels that would write one file (`_` becomes `-` in file
  names, so `hot_1` and `hot-1`, or `prod_` beside the dry production trajectory); a dry copy that would
  write a stage's own trajectory (the label `relax` beside a stage named `dry-relax`); *Pass the
  trajectory on: Yes* on a stage without frames (`its trajectory is to be passed on ('Pass the trajectory
  on': Yes), but it writes none (ntwx=0)`). A label refused for its characters, as reserved or as a
  true/false word is no label: no dry copy, no output;
- **warnings:** a production stage on Auto without frames (`production stage without trajectory
  output (ntwx=0)`, with the stage the *Trajectory* output carries instead, or `the step passes no
  trajectory on`); with Auto on every stage, the last MD stages without frames, so that an earlier
  stage goes out (`stage relax1 writes no trajectory frames (ntwx=0), so the 'Trajectory' output
  carries stage cool1 instead`); a ramp on a continued run that does not start at the temp0 the
  previous MD stage ended at, for the first stage the input restart's when an Amber MD step wrote it (`stage
  heat: the ramp starts at tempi = 310 K, but stage eq ended at 300 K`; when that temperature is not known, a
  heating ramp gets `a ramp from tempi on a continued run starts below the current temperature` and a
  cooling ramp nothing); *MD stages use different temperatures* only when a change of temp0 is not a ramp
  from the previous stage's temp0;
- **infos:** `every production stage runs in the main script ('Run in the separate script': No);
  everything runs in one script`. *tempi is ignored when velocities are continued* is not given for a
  ramp, which starts at tempi.

*Velocities* (Auto, New, Continue) and *Initial temperature (tempi)*: the default heat stage takes new
velocities (New, at tempi = 0 K: the atoms start at rest and the thermostat warms them), the equilibration and
production stages continue the previous stage's (Continue), in the Amber MD and OpenMM steps alike, and so do the
stage templates (*Heating* New, *Equilibration* / *Production* Continue). The wizard greys out tempi when a stage
continues the velocities, as it is not used then, unless the temperature is ramped (the ramp starts at tempi).
A Continue stage right after a minimisation is an error (`cannot continue velocities after a minimisation`):
remove the heat stage only together with setting the next stage's Velocities to New (or Auto).

The outputs:

| Output | Offered when | File |
|---|---|---|
| `topology` | always | the input topology |
| `restart` (*Final restart*) | always | the last stage's restart; its data say whether it has velocities and, when the last stage is an MD stage, its temp0 (for the ramp check of the step it feeds) |
| `trajectory` | a stage's trajectory is passed on | their trajectories, every segment (data: the stages) |
| `dry_pdb` (*Dry final PDB*) | *Dry PDB before production* is on and a stage runs in the main script | `<project>_<step>_dry.pdb` |
| `dry_topology` | a dry trajectory is written | `<project>_<step>_dry.parm7` |
| `dry_trajectory` | `dry-prod.nc` is written | `<project>_<step>_dry-prod.nc` (data: its stages) |
| `dry_<label>` (*Dry trajectory relax1*, *Dry trajectory relax (relax1, relax2)*) | a dry label is given | `<project>_<step>_dry-<label>.nc` (`relax_1`: `dry-relax-1.nc`; data: its stages and label) |
| `dry_pdb_<stage>` (*Dry PDB of heat1*) | a stage has *Dry PDB of its last frame* | `<project>_<step>_dry-<stage>.pdb` |

In a project file the stage keys are `separate` and `export` (`"auto"`, `"yes"`, `"no"`), `dry` and
`dry_pdb`, and the step's `waiting_exit` is `"status"` or `"file"`; written by hand, `dry = true` names the
label after the stage (`false`: none), and `separate` / `export` = true / false read as Yes / No. The
command line sets them as other stage options do (stages counted from 0): `mdatk workflow generate
amber-md … --set stages.4.separate=yes --set stages.5.dry=prod5 --set waiting_exit=file`.

### OpenMM MD stages

*OpenMM · MD stages* (`openmm-md`, category *OpenMM*) runs the same protocol as *Amber · MD stages* with OpenMM,
on the topology and coordinates of the Amber build (or of an Amber / OpenMM MD step: its *Topology* and *Final
restart*). Its *System* section says where the system comes from: *Amber topology (parm7 + rst7)*, the
default, or the polarisable AMOEBA force field on a PDB (see [AMOEBA (polarisable)](#amoeba-polarisable)), and its
*Solvent*: *Explicit water* (default, as described here) or *Implicit solvent*, generalized Born for the Amber
topology and generalized Kirkwood for AMOEBA (see [Implicit solvent](#implicit-solvent)). With the
Amber topology OpenMM's `AmberPrmtopFile` reads the parm7 itself, so nothing is converted and everything the Amber
build applies is kept (fixed-charge force fields):

| In the parm7 | In OpenMM (checked with OpenMM 8.6.1) |
|---|---|
| OL3 + CP, L-RNA types, dihedrals with their own phases, per-dihedral 1-4 scaling | the bonded terms and 1-4 exceptions as written (`SCEE` / `SCNB` per dihedral) |
| NBfix19 / 0BPh pairs, microMg / nanoMg pair terms (off-diagonal A / B) | a table that breaks the combining rules becomes a `CustomNonbondedForce` with the A / B table, cut at the cutoff with the long-range correction; two atoms and the solvated test system give the energy of a hand sum |
| 12-6-4 Mg²⁺ (`LENNARD_JONES_CCOEF`) | `−C/r⁴` in a `CustomNonbondedForce` (checked against a hand sum likewise); the planner notes it |
| four-site waters (extra points) | virtual sites placed from the topology's bond lengths, in water residues named `WAT` (or `HOH`, `TP4`, `TP5`, `T4E`) with `EP*` / `LP*` atoms: OPC and TIP4P-Ew as tleap writes them (`WAT` with `EPW`), MDATK's TIP4P/2005; a massless particle that is no virtual site stops the run (it would stay fixed in space) |
| HMR masses | used as written: the run logs the mean hydrogen mass, 4 fs runs |

**Stages.** The default stages, their templates and values are those of the Amber MD step (min1 with the solute
restrained at 10 kcal/mol/Å², min2 and heat with the helix restraints, heat from 0 K to 300 K in NVT, NPT
equilibration, NPT equilibration without positional restraints, production of 150 M steps with frames every 5000
steps), with the same option names where the meaning is the same (`nstlim`, `dt`, `tempi`, `temp0`, `gamma_ln`,
`pres0`, `mcbarint`, `ntp`, `ntpr`, `ntwx`, `ntwr`, `ig`, `tol`, positional restraint mask and weight, segments,
*Production stage*, *Run in the separate script*, *Pass the trajectory on*). The stages leave `dt` empty: the
system's time step, 2 fs (0.002 ps) for the Amber topology, 1 fs for AMOEBA (see *Time steps* there); a value
typed into a stage is its own. The same checks and messages apply (2 fs
with the bonds to hydrogen constrained; above 2.5 fs only with HMR: an error when the topology has none, a warning
when that is not known, as the script stops without HMR; above 4 fs an error; no continued velocities after a
minimisation; heating at constant pressure; ramps; temperature changes; a main-script stage between separately run
stages). OpenMM's own parts:

- minimisation: L-BFGS (`LocalEnergyMinimizer`), *Iterations* (`maxcyc`, 0: until converged) and a tolerance in
  kJ/mol/nm; minimisations run without constraints and with flexible water, as Amber's `ntc=1`;
- MD: `LangevinMiddleIntegrator` (friction `gamma_ln`), a temperature ramp updated every 100 steps, the
  `MonteCarloBarostat` (or the anisotropic one, `ntp=2`; the planner warns for a truncated octahedron) every
  `mcbarint` steps (default 25, OpenMM's own; Amber's default is 100), HBonds constraints and rigid water (*Constrain bonds to hydrogen*, `tol` optional);
- PME with the step's real-space cutoff (*System*: 10 Å as the Amber stages, no switching, the dispersion
  correction on; *Ewald error tolerance* 5e-4); the planner checks the cutoff against the box (OpenMM takes at
  most half the box's smallest width);
- positional restraints: E = weight × |x − x_ref|² (Amber's `restraint_wt`, no ½) on the atoms of an Amber mask, a
  `CustomExternalForce` with the periodic distance, to the previous stage's final coordinates or the starting ones
  (*Positional restraint reference*); an empty mask restrains the solute as in Amber;
- helix distance restraints: the `&rst` restraints (`iat`, `r1`-`r4`, `rk2`, `rk3`; values a restraint leaves out
  carry over from the one before, as in Amber) of the DISANG file of *Amber · helix restraints*, with Amber's
  flat-bottom potential as a `CustomBondForce`: harmonic `rk2 (r − r2)²` below r2 and `rk3 (r − r3)²` above r3,
  linear beyond r1 and r4 with the slope there, flat between r2 and r3. Angle, torsion and group restraints are
  refused.

The run helper evaluates Amber masks itself (the cluster needs no ParmEd or AmberTools): `:` residues by number,
range or name, `@` atoms by number, range or name, `@%` atom types, `@/` elements, the wildcards `*`, `=` and `?`,
`!`, `&`, `|` (in this order of precedence) and parentheses, e.g. `:1-73`, `@P,C4'`, `!:WAT,Na+,Cl-`,
`:1-73&!@H=`, `@%OS`. Distance (`<:`, `>@`) and molecule selections are refused. The planner checks every mask, and
counts its atoms when the topology exists.

**Engine.** *Platform* CUDA (default), OpenCL, CPU or Reference (tests); *Precision* mixed (default), single or
double; *GPU (CUDA_VISIBLE_DEVICES)* exported by the scripts; *OpenMM device index* among the visible GPUs (`0,1`
runs on two); CPU threads; the *Python* that has OpenMM. The *Environment* section loads it (on a cluster a
module, on a workstation `conda activate …`); a script that runs anything with OpenMM first
checks that this Python imports `openmm` (a main script that only waits for its separately run stages needs no
OpenMM where it runs). RNAdo's GPU budget counts one core and the GPUs the step uses.

When OpenMM fails for a reason of the machine, the helper says what it means and how to fix it instead of
printing a traceback: a CUDA toolkit (a conda environment's NVRTC) newer than the NVIDIA driver
(`CUDA_ERROR_UNSUPPORTED_PTX_VERSION`: pin the environment's `cuda-version` to what `nvidia-smi` shows, update
the driver, or use OpenCL), a driver older than the build (`CUDA_ERROR_INSUFFICIENT_DRIVER`), no visible GPU, a
full GPU, or a CUDA compiler that cannot run; other CUDA errors point to `python -m openmm.testInstallation`.

On TAMU HPRC's Grace, OpenMM is a CUDA module that needs its toolchain loaded first:

```
module load GCC/13.2.0 OpenMPI/4.1.6 OpenMM/8.3.1-CUDA-12.2.0
```

The *Dry, imaged production trajectory* also needs cpptraj where the main script runs (on Grace, from the
AmberTools 24 module). The run helper was tested with OpenMM 8.3.1, Grace's version, and 8.6.1, on CPU.
AMOEBA's `amoeba2018.xml` is the same from 8.0.0 to 8.3.1, and every force's energy of a solvated RNA strand
with Na⁺, Cl⁻ and Mg²⁺ agrees with 8.6.1 to 5e-9 kJ/mol. Before 8.4, OpenMM's `Modeller` cannot place water with
the AMOEBA force field, so the helper places the water with the van der Waals radii of `amber14-all.xml` + TIP3P
on every version (they only decide which waters overlap the solute), and places the ions itself: the same
structure and seed give the same box, waters and ions on every OpenMM version (checked: a 5-nt strand in a
13 Å octahedron with 3 Mg²⁺ and 0.1 M NaCl gives the same 3386 waters and 25 ions with 8.3.1 and 8.6.1;
the ions choose among the waters by their places, as OpenMM lists the same waters in another order). The system it simulates is AMOEBA's either way.

**Files.** The step writes `<project>_<NN>_openmm_<stamp>.py`, the run helper (OpenMM and NumPy are all it
needs), `…_openmm-md_….sh` (the main script), `…_openmm-prod_….sh` (the production stages, run separately, e.g.
on a cluster, with *Separate production script*; the main script waits for it as the Amber step's does) and, with
the energy check, the sander input `…_energy_….mdin`. Each stage run (`<stage>` or `<stage>-001` … in segments)
writes:

| File | What |
|---|---|
| `…_<run>_….out` | the run's log; lines starting `MDATK-OpenMM`: OpenMM version, atoms, virtual sites, HMR, platform, device, precision, constraints, cutoff, the energy of every force at the start and the end, a report every `ntpr` steps (energies, temperature, volume, density, ns/day), `dt_ps`, `speed: … ns/day = … s/ns`, and last `MDATK-OpenMM: run finished` |
| `…_<run>_….dcd` (or `.xtc`) | frames every `ntwx` steps (MD stages; 0: none), in the *Trajectory format* (Engine section): DCD (default) or XTC |
| `…_<run>_….xml` | the final OpenMM state (positions, velocities, box: the next stage starts from it) |
| `…_<run>_….rst7` | the final coordinates as an ASCII Amber restart, with velocities (MD) and box |
| `…_<run>_….chk` | the checkpoint every `ntwr` steps, removed when the run has finished |
| `…_final_….pdb` | every atom of the last stage's final frame |
| `…_dry_….pdb` | *Dry PDB before production*: the main script's last coordinates without the *Strip mask* |
| `…_dry-prod_….nc`, `…_dry_….parm7` | *Dry, imaged production trajectory*: cpptraj autoimage + strip of the production DCDs (or XTCs: cpptraj reads both), made by the main script once production has finished (cpptraj must be found where it runs) |

The outputs: *Topology* (passed on), *Final restart* (rst7; its data say it has velocities and the last stage's
temp0, so an Amber or OpenMM MD step connected to it continues the run), *Final structure (PDB)*, *Trajectory
(DCD)* or *Trajectory (XTC)* (the stages passed on, file kind `dcd` or `xtc`; MDATK's analysis, its cpptraj
cleaning and the VMD step read both with the parm7), *Dry final PDB*, *Dry topology* and *Dry trajectory*.

**Trajectory format.** *DCD* (default): OpenMM's `DCDReporter`, single-precision coordinates. *XTC*: GROMACS'
compressed format, coordinates to 0.001 nm, about a third of DCD's size (a 1798-atom frame: 21.7 kB as DCD,
6.4 kB as XTC here), written with OpenMM's `XTCFile`, which OpenMM has from 8.1 on (Grace's 8.3.1 has it,
FASTER's OpenMM/8.0.0 module not). On an older OpenMM the helper stops before the first setup, energy check or
stage runs, naming the version found; the planner notes the requirement. The helper numbers XTC frames itself
(frame *k* is step *k* × `ntwx`), also after a checkpoint: OpenMM 8.1's `XTCReporter` numbered the frames it
appends from the step it starts at, which would give a continued run's frames the wrong steps and times.

**Resuming.** With *Skip finished stages* (default) a stage run whose log ends with the closing line is skipped,
and a run that was interrupted (a wall-time limit, a stopped job) continues from its last checkpoint: the frames
after it are cut from the trajectory and written again, so every frame is there once. A DCD is cut by its header's
frame size; an XTC, whose compressed frames differ in length, by walking its frames (magic number, atom count,
the byte count of each compressed frame); a frame the interruption cut off is not counted. The checkpoint
records the frames written up to it after syncing the trajectory to disk. The input coordinates of a stage
may also be a NetCDF restart of pmemd: the helper reads classic NetCDF itself.

**Energy check.** *Single-point energy check first* (on by default) logs OpenMM's energy terms of the starting
coordinates, without constraints and long-range corrections, as sander prints them: BOND, ANGLE, DIHED, VDW (with
1-4, the NBfix / Mg²⁺ pairs and 12-6-4) and ELECT (with 1-4). Where `sander` is found, the script runs a sander
single point of the same topology and coordinates (`vdwmeth=0`) and compares term by term (BOND, ANGLE, DIHED
0.05 kcal/mol or 1e-4; VDW 0.5 or 1e-3; ELECT 2.0 or 2e-3 relative, as the NAMD step's comparison); a mismatch
stops the step before any stage runs. *Stop without sander* makes the comparison a must. In implicit solvent the
check adds EGB, the generalized Born energy, against sander's of the same igb (see
[Implicit solvent](#implicit-solvent)).

**Cluster jobs.** The *Cluster job* section works as the Amber step's (see [Cluster job scripts](#cluster-job-scripts));
the wall time of a CUDA / OpenCL job is estimated from the profile's earlier OpenMM runs (learnt from the logs above,
apart from pmemd.cuda's), a CPU job asks for the queue's limit. The runs' logs name their system
(`MDATK-OpenMM system: Amber topology, explicit solvent (PME)`), and each kind of system has its own engine, as
their speeds differ by orders of magnitude for the same RNA: *openmm* (explicit water; logs of before 0.1.4 name
no system and count as this), *openmm-gb* (generalized Born), *openmm-amoeba* and *openmm-amoeba-gk*.

**What was tested here.** OpenMM 8.6.1 (pip, CPU and Reference platforms; no GPU, no sander, no tleap were
available): a 2-bp RNA duplex in TIP3P water with Na⁺ (made with OpenMM's Amber force-field files and written by
ParmEd 4.3, given Amber types and water names; `tests/data/openmm`) ran every stage kind through the generated
scripts, including a killed and resumed production run; the helper's masks were compared with MDAnalysis
selections on the demo topology; NBfix and 12-6-4 pairs were checked against hand sums, a TIP4P-Ew box written as
tleap writes it against OpenMM's virtual sites, and an HMR topology at 4 fs.

#### AMOEBA (polarisable)

*System from: AMOEBA (polarisable multipoles, amoeba2018) from a PDB* builds the system in the step itself, with
OpenMM's `amoeba2018.xml` (converted by OpenMM from Tinker's `amoebabio18.prm`: the AMOEBA nucleic acids of Zhang
et al. 2018, the proteins of Shi et al. 2013, AMOEBA03 water and ions). Its inputs are then *Structure (PDB)*, an
optional *Starting state (OpenMM XML)* and the optional *Restraints (DISANG)*; the *AMOEBA* section holds its
settings. AMOEBA is roughly an order of magnitude slower than fixed-charge MD of the same system (the planner says
so); the CPU and Reference platforms compute it with OpenMM's single-threaded reference code and are for tests only
(a warning).

**The setup** (`python3 <helper> setup`, first in the script that runs the first stage; a finished setup is
skipped when the script runs again) reads the structure, checks it, solvates it and writes
`…_system_….pdb` (the topology of every run) and `…_setup_….xml` (the starting coordinates), and logs every step
in `…_setup_….out`:

- **Names.** The nucleotides of every MDATK name scheme (A/C/G/U, Amber's A5 …, RA …; L-RNA 0A/0C/0G/0U, LA …,
  with their 5'/3' variants; DNA DA …, T; L-DNA 0DA, LDA) are read under OpenMM's standard names, so that
  OpenMM's `PDBFile` makes their bonds and the AMOEBA templates (RA5 / RA / RA3 / RAN by the atoms: 5'-OH and
  3'-OH ends) match; the original residue and atom names are put back for every output (the system PDB, the
  final and dry PDBs keep the input's names, chain ids and residue numbers), so MDATK still knows which residues
  are L.
- **Hydrogens are required.** AMOEBA needs every hydrogen, and the step itself does not add them: MDATK's
  structure builder writes every hydrogen with *Hydrogens*, for D and L alike, and an *OpenMM · add hydrogens*
  step adds them to any other PDB (see [Adding hydrogens](#adding-hydrogens)). The planner refuses a builder step
  without *Hydrogens* connected directly, and a PDB on disk whose residues have none.
- **Refused, with the residue named:** N3-protonated cytidines CH (the C+ of G·C+ Hoogsteen pairs built with
  hydrogens: no template, refused for now), D/L chimeras (LINK records of 3'-3' / 5'-5' junctions, D and L
  nucleotides in one chain: out of scope for now), 5'-phosphates (amoeba2018's 5' ends are 5'-OH) and any residue
  no AMOEBA template matches. Separate D and L chains (an L aptamer and a D target) are fine.
- **L-RNA** uses the D templates, which describe the mirror image exactly: no RNA multipole of amoeba2018 has a
  chirality (y-axis) atom or a y component (the dipole's y, the quadrupole's xy and yz change sign in a mirrored
  local frame), every RNA torsion (also of the stretch- and angle-torsion terms) has a phase of 0 or 180°, and no
  torsion-torsion term involves RNA. The setup and every run check these conditions on the parameters of the L
  residues present and stop with the reasons if they do not hold (another parameter set). (Bao, Xu & Huang 2026,
  [above](#mirror-benchmark), note that mirror consistency has been left out of most polarizable force fields;
  for amoeba2018's nucleic acids these checks show it holds exactly.) Since 0.1.5 the setup also
  checks it numerically: the chains that hold L nucleotides, built alone in vacuum (with generalized Kirkwood when
  the step uses it) on the Reference platform, must give the same energy for every force and mirrored forces at the
  structure and its mirror image (relative 1e-8; logged as *mirror check (numeric)*). That catches a term that
  depends on the hand whatever its force is called, which the parameter check cannot (it takes four amoeba2018
  forms by their names, and generalized Kirkwood has scalars only). Checked here: a 6-nt
  strand and its mirror image with L names, through the helper's own system building (no cutoff, mutual
  polarisation converged to 1e-8 D), have energies that agree to 1.2e-9 kJ/mol and mirrored forces to 1e-8
  kJ/mol/nm, also for a randomly distorted conformation; an L strand keeps its L hands (MDATK's chirality
  assignment) after minimisation and MD.

  <a id="mirror-check-system"></a>*Mirror check of the whole system* (off by default; explicit solvent) adds the
  check of the solvated system the run uses: PME multipoles, polarisation through water and ions, the periodic
  box. The setup reflects every atom x → −x and the box with it (a stays along x, b and c get their x components
  negated, which is still OpenMM's reduced form). It stops unless every force that can tell hands apart has the
  same energy and mirrored forces, to 1e-8 relative on the Reference platform. That takes about a minute per
  10,000 atoms. A 19,896-atom L duplex in a truncated octahedron agreed to 9.2e-12 (forces 3e-15).

  The van der Waals energy is logged but left out of the verdict. It is a function of distances only, so it
  cannot tell hands apart, and OpenMM's Reference neighbour list misses pairs in some triclinic boxes whose cutoff
  comes close to half their width ([openmm/openmm#5612](https://github.com/openmm/openmm/issues/5612), open for
  OpenMM 8.6.1). AMOEBA's van der Waals goes through it on the Reference and CPU platforms. In a 1,300-atom
  truncated octahedron with an 8 Å cutoff (9.2 Å half width), the original, inverted and reflected systems differ
  from the 2 × 2 × 2 supercell's energy per cell by 0.015, 0.11 and 0.027 kJ/mol out of 10,006 (about 1e-5). The
  three supercells agree to 1e-10. With MDATK's defaults (13 Å padding, 12 Å cutoff) the box is far larger than
  that, and GPU runs do not use this code.

  Two ready plans in [validation/amoeba_mirror](validation/amoeba_mirror/README.md) go further: the whole
  solvated periodic system against its mirror image, and the same duplex run as D and as L (three replicas each),
  compared after the paper's sign rules.
- **Solvation** (*Solvate and add ions*, on by default): OpenMM's `Modeller.addSolvent` adds the water, with
  the van der Waals radii of `amber14-all.xml` + TIP3P deciding which waters overlap the solute (the same on every
  OpenMM version; AMOEBA's radii would keep about 6 % more waters, and OpenMM before 8.4 cannot use them), in a
  truncated octahedron by default (cube and rhombic dodecahedron as options), *Padding* 13 Å from the solute (its
  bounding sphere) to the box faces, as tleap's buffer (OpenMM's own padding is the distance between periodic
  images, twice this). The water is placed as OpenMM's TIP3P box and takes the AMOEBA geometry in the first
  minimisation. The helper then places every ion itself, replacing waters chosen at random with *Ion placement
  seed* (1): the same seed and structure give the same places on every OpenMM version (OpenMM's own ion placement
  is not seeded, and before 8.4 it let ions start about 3 Å apart). First the *Divalent ions* (default 0) of the
  *Divalent ion* (Mg²⁺ by default; Ca²⁺, Zn²⁺, Sr²⁺, Ba²⁺), each with two anions of the salt, at least *Divalent
  ions / their anions from the solute* (6 Å) from every solute atom and *from other ions* (6 Å) from every ion; then
  the counter-ions that neutralise the solute (its AMOEBA charge) and the salt pairs of the ionic strength (0.1 M
  NaCl, Zhang et al. 2018), counted as OpenMM counts them (the waters less the counter-ions, times the molarity
  over 55.4 M), at least *Counter-ions / salt from other ions* (5 Å, as OpenMM since 8.4) from every ion. *Salt* is
  any monovalent cation and anion of amoeba2018.xml: Li⁺, Na⁺, K⁺, Rb⁺ or Cs⁺ with F⁻, Cl⁻, Br⁻ or I⁻ (NaCl by
  default; the option keeps its key and its values NaCl and KCl, so project files of before load unchanged). The
  ions are amoeba2018's single-ion templates (residues LI, NA, K, RB, CS, MG, CA, ZN, SR, BA, F, CL, BR, I), which
  OpenMM matches by element. Sr²⁺ and Ba²⁺ are in amoeba2018.xml from OpenMM 8.4 on (checked in the 8.1.1, 8.3.1,
  8.4.0, 8.5.0, 8.6.0 and 8.6.1 packages): on Grace's 8.3.1 or FASTER's 8.0.0 the setup stops before solvating,
  naming the ion and the OpenMM version (the planner cannot know the version and notes it). Be²⁺ is not offered.
  Zn²⁺ is offered with a note: a single-ion model does not describe zinc's partly covalent binding to N7 or
  phosphate. The log gives the solute's charge, the counts and the nearest distances. The setup checks the box
  against the cutoffs (OpenMM takes at most half the box's smallest width), and the planner does too when the PDB
  exists. Without solvation the structure must be a solvated system with its box: the *System* PDB of another
  AMOEBA step.
- the energy of every force of the starting coordinates (the AMOEBA counterpart of the energy check; there is no
  sander comparison). On a GPU platform, *Check the GPU against the CPU* (Engine section, on by default) computes
  the same energies and the forces again with OpenMM's Reference platform (the CPU, double precision; about a
  minute for 10,000 atoms), logs both side by side, and stops the step when a force's energy differs by more than
  the *Tolerance* (relative, 1e-3; at least 0.01 kcal/mol; the total against the Reference total), or the
  root-mean-square force difference exceeds it relative to the root-mean-square force. Below that it warns (and
  goes on) when a force's energy differs by more than 1e-5 of it, the root-mean-square force difference by more
  than 1e-4 of the root-mean-square force, or one atom's force by more than 1e-3 of it: 1e-3 of a water box's
  electrostatic energy is hundreds of kcal/mol, and one wrong atom hardly moves a root-mean-square value in 80,000
  atoms. This checks the GPU code of the OpenMM version the cluster has (Grace:
  8.3.1; FASTER: 8.0.0) on the actual system.

| AMOEBA setting | Default | |
|---|---|---|
| *Water* | AMOEBA03 | the water of amoeba2018.xml (Ren & Ponder 2003; checked: O R0 3.405 Å, ε 0.110 kcal/mol, H reduction 0.91, O charge −0.51966); *AMOEBA14* (Laury et al. 2015) as an option: the parameters of Tinker's `params/water14.prm`, converted as OpenMM converted AMOEBA03 (the same conversion of amoebabio18's AMOEBA03 lines gives amoeba2018.xml's water to 1e-9; a test checks every value against Table 1 as transcribed from the paper, its units and quadrupole convention against the paper's Table 2, and its functional form, eqs 2-5, against amoeba2018.xml's global settings), with a warning: the ions and the nucleic acids were parametrised with AMOEBA03 |
| *Polarisation* | mutual | the induced dipoles iterated until their RMS change falls below *Induced-dipole convergence*, 1e-5 Debye (OpenMM's `mutualInducedTargetEpsilon`; 1e-5 is its default, Tinker's `polar-eps` default is 1e-6); *Extrapolated* (OpenMM's OPT) as an option, with a warning (an approximation of the mutual dipoles) |
| *Electrostatics cutoff* / *van der Waals cutoff* | 7 Å / 12 Å | PME for the multipoles (*Ewald error tolerance* 1e-4, OpenMM's default for AMOEBA); the buffered 14-7 van der Waals terms tapered over their last 10 % with the long-range correction (Zhang et al. 2018: 7.0 and 12.0 Å) |
| constraints | none | flexible water, as AMOEBA is parametrised: the stages' *Constrain bonds to hydrogen* and `tol` are not used (a note) |
| *Multiple time stepping (2 fs)* | off | see time steps |

**Time steps.** Without constraints AMOEBA runs at 1 fs: an MD stage takes `dt` 0.001 ps (Langevin middle
integrator, friction `gamma_ln`, 1/ps by default). `dt` 0.002 ps is refused unless *Multiple time stepping* is on;
then it runs OpenMM's `MTSLangevinIntegrator` (BAOAB-RESPA): the multipole and van der Waals forces once per 2 fs
step, the valence terms (bonds, angles, torsions, flexible water) and the restraints every *Inner time step*
(0.5 fs by default; 1 and 0.25 fs as options). Above 2 fs is refused. The fixed-charge rules (2 fs with constraints,
HMR above 2.5 fs) do not apply. The stages leave `dt` empty, which means 1 fs here and 2 fs with multiple time
stepping, so the default stages need no change after choosing AMOEBA; a `dt` typed into a stage is checked as
above. The Monte Carlo
barostat moves every `mcbarint` steps (25), and the planner warns about anisotropic scaling of an octahedron or a
dodecahedron.

**Restraints.** Positional restraints take an Amber mask evaluated on the system PDB: residue names as written
(L names included), atom names, elements (`@/P`), numbers; atom types (`@%`) are refused (the PDB has none). An
empty mask restrains `!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+` (water and ions by OpenMM's and Amber's names), and the
default strip mask of the dry PDB stands for `:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+`; a system with other ions (the
salt's, the divalent ion, the ions of a structure from another step: its port data, or the file) gets their names
added to both (e.g. `!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+,CS,CA,BR` for CsBr and Ca²⁺), and its *System* output passes
them on to a step that continues it. The helix distance restraints of
*Amber · helix restraints* name the atoms of the Amber topology by number, which an AMOEBA system does not share;
the step finds them instead by the residue numbers and atom names of the comment the restraint step writes before
each restraint (`# 1 N1 -- 8 N3`), the residues counted in the order of the structure (the Amber topology the
restraints come from must list the solute residues in that order, as an Amber build of the same PDB does). A
DISANG file without these comments is refused, by the planner when the file exists.

**Files and outputs.** `…_setup_….out`, `…_system_….pdb` and `…_setup_….xml` besides the runs' `.out`, `.dcd`,
`.xml` (no `.rst7`: there is no parm7 to go with it) and `.chk` files, `…_final_….pdb` and `…_dry_….pdb`. The
outputs are *System (PDB)* (the solvated system with the structure's names and its box: the topology of the
trajectory for MDATK's analysis, its loader reads PDB + DCD or XTC, and the VMD step; the energy analysis finds no
partial charges in a PDB), *Final state (OpenMM XML)* (positions, velocities, box), *Final structure (PDB)*,
*Trajectory (DCD)* (or XTC) and *Dry final PDB*; the dry, imaged trajectory (cpptraj with the parm7) is not offered.
Another AMOEBA step continues the run with *Solvate and add ions* off, the *System* as its *Structure* and the
*Final state* as its *Starting state*; an Amber MD step cannot take the state.

**Cluster jobs.** The runs' logs say `MDATK-OpenMM system: AMOEBA`, and their GPU speeds are learnt as a separate
engine (*openmm-amoeba*, shown as *(OpenMM AMOEBA)*) and used only for AMOEBA jobs, whose atoms come from the
system PDB once the setup has run; in generalized Kirkwood implicit solvent the engine is *openmm-amoeba-gk*
(*(OpenMM AMOEBA GK)*).

**Speed, and what to trade for it.** A first GPU run (December 2026): a 73-nt RNA complex (44 D + 29 L
nucleotides) in a 13 Å octahedron, 83,733 atoms (27,065 AMOEBA03 waters, Na⁺ / Cl⁻ at 0.1 M, 5 Mg²⁺), on an NVIDIA
RTX A2000 (OpenMM 8.6.1, CUDA, mixed precision, 1 fs, mutual polarisation to 1e-5 D, 7 / 12 Å cutoffs) ran at
0.63 ns/day in NVT and 0.57–0.58 ns/day in NPT: 175 ps of heating, equilibration and production took about 7 h,
and 100 ns would take about half a year on that card. The run was stable (300 ± 1.5 K; the box settled from the
TIP3P-placed 873 nm³ to about 830 nm³ in 10 ps of NPT, 1.03 g/cm³ with the RNA and ions, about 1.00 g/cm³ of water,
AMOEBA03's density), and its setup's GPU check agreed with the Reference platform to a few parts per million; that
check took 45 min on one CPU core at this size (it grows with about the square of the atoms). A data-centre GPU
(e.g. an A100) should be several times faster than the RTX A2000 (not measured here). What makes AMOEBA faster, in
order of how little it changes the model:

- *Multiple time stepping* (2 fs, inner steps 0.5 fs): the multipoles and van der Waals once per 2 fs, close to
  twice the ns/day on a GPU (the multipoles dominate the cost);
- a smaller box: *Padding* 10 Å instead of 13 Å has about a quarter fewer atoms here;
- a shorter *van der Waals cutoff*: 9 Å (OpenMM's AMOEBA examples) instead of 12 Å (Zhang et al. 2018);
- *Polarisation: Extrapolated* (OPT): no iterations of the induced dipoles, about 1.5–2 times faster, an
  approximation of the mutual dipoles whose energies differ slightly;
- untick *Check the GPU against the CPU* once a cluster's OpenMM has passed it on a system of this kind: it costs
  CPU time at setup only, but much of it for a large system.

**Large systems: residue numbers.** Past 9,999 residues (a system of 27,000 waters is one) OpenMM writes residue
numbers in hexadecimal (10000 is `A000`) and repeats its water-box tiles' residue ids; MDAnalysis then merges waters
(21,005 residues read for 90,345) and MDATK's PDB reader stopped (`unreadable residue number 'A000'`). The helper
therefore writes the System, final and dry PDBs with every chain whose numbers would not be plain and increasing
numbered 1 … 9999 again, continued in chains of their own (`W`, `X` …: ids no chain of the file has) after a TER;
atom serials past 99,999 wrap (the CONECT records are then left out). The solute keeps its chains and numbers, the
atom order never changes (the DCDs fit), and a `REMARK   1 MDATK:` line says what was done. MDATK's PDB reader also
reads OpenMM's hexadecimal numbers, hybrid-36 and the tiles' ids, for PDBs written before (`mdatk pdb check` on
them works).

**What was tested here.** OpenMM 8.6.1 (pip; CPU and Reference platforms only, so no GPU speeds): 2-nt L strands
and a 2-bp L duplex built by MDATK with hydrogens, solvated with a 5 Å padding (845 atoms in the octahedron, 3175
for the duplex in a cube; the CPU platform took about 0.3-0.5 s per 1 fs step of the strand and 5 s per 2 fs MTS
step of the duplex; the strand with the default 13 Å padding has 10535 atoms and took 30 s per step), ran setup, minimisation, heating with a ramp, NPT and production
segments through the generated scripts in an octahedron and a cube, at 1 fs and at 2 fs with multiple time stepping,
with one Mg²⁺ placed, helix restraints from the DISANG comments, a killed and resumed production run and a second
step continuing the state; the analysis pipeline ran on the system PDB and the DCD. Multiple time stepping was checked on a 3-nt
strand in about 570 AMOEBA03 waters (1814 atoms, 9 Å van der Waals cutoff) over 1.5 ps of NVT Langevin dynamics
from the same coordinates (300 K velocities on a structure not yet equilibrated): 1 fs Langevin middle, and 2 fs MTS
with inner steps of 1, 0.5 and 0.25 fs, all stayed bounded with the temperature relaxing towards 300 K (283-293 K
on average over the second half, ±5-7 K, none above 304 K) and the same potential energy within its fluctuations
(−5714 ± 21 kcal/mol at 1 fs, −5710 to −5730 ± 27-35 with MTS). These are short runs on one small system; the
reference code gives no speed-up on the CPU (about 0.8 s of wall time per simulated fs either way), so the GPU speed-up of
MTS, and longer stability, are still to be measured on a GPU. The ions (OpenMM 8.3.1 and 8.6.1): Li⁺, Na⁺, K⁺,
Rb⁺, Cs⁺, F⁻, Cl⁻, Br⁻, I⁻, Mg²⁺, Ca²⁺, Zn²⁺, Sr²⁺ and Ba²⁺ (as LiF + Mg²⁺, NaCl + Ca²⁺, KBr + Zn²⁺, RbI + Sr²⁺,
CsCl + Ba²⁺ at 0.3 M) were placed by the helper in a water box around a 5-nt strand and matched by amoeba2018's
single-ion templates, each with its charge and the system neutral; with 8.3.1 the helper finds no Sr²⁺ / Ba²⁺
template and the setup stops with the message above; a setup with KBr and one Ca²⁺ (8.3.1 and 8.6.1) or Sr²⁺
(8.6.1) wrote a neutral system whose default strip mask removes every ion and water.

#### Implicit solvent

*Solvent: Implicit solvent* (System section) replaces the water by a continuum: no box, no barostat, far fewer
atoms, every pair of atoms interacting. The equilibration and production stages are on *Ensemble: Auto*, which is
NPT with explicit water and NVT with implicit solvent, so the default stages run with either; a stage set to NPT by
hand is an error under implicit solvent (run NVT).

**Generalized Born (Amber topology).** OpenMM's `AmberPrmtopFile` builds the model on the parm7 of an Amber build
with the water model *none* (no water, no box: a solvated topology is an error); the run logs
`MDATK-OpenMM system: Amber topology, generalized Born implicit solvent (GBn2 = Amber igb=8)`.

| Option | Default | |
|---|---|---|
| *Generalized Born model* | GBn2 | GBn2 = igb=8 (GB-Neck2, Nguyen, Roe & Simmerling 2013; mbondi3 radii), OBC2 = igb=5 and OBC1 = igb=2 (Onufriev, Bashford & Case 2004; mbondi2), GBn = igb=7 (GB-Neck, Mongan et al. 2007; bondi), HCT = igb=1 (Hawkins, Cramer & Truhlar 1995/1996; mbondi). GBn2 is the model with parameters refined for nucleic acids (Nguyen et al. 2015) |
| *Salt concentration (saltcon)* | 0.1 M | Debye-Hückel screening; κ computed as sander computes it from saltcon, 0.73 √(0.10806 · saltcon) Å⁻¹ (sander's `mdread2.F90`: 298.15 K, dielectric 78.5, scaled by 0.73), so OpenMM and Amber runs with the same saltcon agree (OpenMM's own formula differs by 0.1 %) |
| *Solute dielectric (intdiel)* / *Solvent dielectric (extdiel)* | 1 / 78.5 | sander's defaults |
| *Nonpolar surface-area term (ACE)* | off | OpenMM's ACE term (Schaefer, Bartels & Karplus 1998); off as sander's `gbsa=0` (Amber's `gbsa=1` is LCPO, which `AmberPrmtopFile` has from OpenMM 8.5 on only) |
| *Non-bonded interactions* / *Cutoff* | no cutoff / 20 Å | every pair, as Amber's implicit-solvent runs; with a cutoff (`CutoffNonPeriodic`) the GB pairs are cut too and OpenMM shifts the Coulomb energy to zero at the cutoff |

- **Radii.** The topology's own radii are used (the parm7's `RADII`). The planner reads the radii set from the
  parm7's `RADIUS_SET` when the file exists, else from the Amber build (its *GB radii*, described with the Amber
  build's Mg²⁺ models above), and warns when it is not the model's (GBn2 with mbondi2: a
  note, the same radii for RNA); the run logs both sets and OpenMM's own note when the radii are not the model's.
- **Nucleotide names.** OpenMM's GBn2 gives the nucleic-acid parameters (Nguyen et al. 2015) only to residues
  named A, C, G, U, DA, DC, DG, DT; `AmberPrmtopFile` reads Amber's D end names (G5, C3) as those, not the L names
  (LG5 …), which would get the protein parameters (the 2-bp test duplex: −435.7 instead of −220.0 kcal/mol). The
  helper builds the system with every MDATK nucleotide name read under its standard one (and puts the names back),
  so D and L residues get the same. sander's igb=8 has a list of D names only (`isnucat` in `egb.F90`: A, A5, A3,
  AN … DA … G … U …), so for a topology with L residues and GBn2 the energy check does not compare EGB, and says
  why (the planner notes it).
- **Ions and Lennard-Jones pairs.** A dry topology's NBfix19 / 0BPh pairs, Mg²⁺ pair terms and 12-6-4 C terms stay
  a `CustomNonbondedForce` (no cutoff, or the GB cutoff) beside the generalized Born force, which takes the charges
  and radii: checked with an NBfix pair and a C coefficient on the dry duplex (the van der Waals energy changes by
  the hand sum over the pairs, EGB not at all), and in MD with a cutoff.
- **Energy check.** The sander input becomes `ntb=0, igb=<model>, cut=9999.0, rgbmax=9999.0, gbsa=0` with the
  step's `saltcon`, `intdiel` and `extdiel`; OpenMM's terms add EGB (the GB force without the ACE term, no cutoff)
  and are compared as the others (2.0 kcal/mol or 2e-3 relative).
- **Restraints, outputs.** Positional and distance restraints use plain (non-periodic) distances; the energy
  reports have no volume or density; the rst7, final and dry PDBs have no box; *Wrap into the box* does nothing
  (a note); there is no dry, imaged production trajectory (nothing to strip or image).
- **Cluster jobs.** Engine *openmm-gb*.

**Generalized Kirkwood (AMOEBA).** OpenMM's `ForceField` reads `amoeba2018.xml` and `amoeba2018_gk.xml` into one
force field: the second adds an `AmoebaGeneralizedKirkwoodForce` (Schnieders & Ponder 2007, with the updates of
Corrigan et al. 2021 that the file names: solvent dielectric 78.3, the cavity term) and an
`AmoebaWcaDispersionForce` for amoeba2018's atom types. OpenMM takes no cutoff (`NoCutoff`) and no box with it, so
the setup does not solvate (*Solvate and add ions*, the box, the ions and the cutoffs do not apply) and drops a
CRYST1 of the structure; waters of the structure stay as explicit AMOEBA waters (a note). Another step continues
a generalized Kirkwood system as an AMOEBA one (its *System* data say so; a solvated system or a state with a box
is refused).

- **Force groups.** OpenMM computes the generalized Kirkwood energy in the multipoles' kernel (the induced dipoles
  respond to the continuum): it shares their force group and is logged as `AmoebaMultipoleForce +
  AmoebaGeneralizedKirkwoodForce`; with *Multiple time stepping* the continuum and the WCA dispersion are in the
  slow (2 fs) group with the multipoles and van der Waals.
- **L-RNA.** The mirror check covers the two forces: generalized Kirkwood gives each atom scalars only (charge,
  radius, descreening scale, descreening radius, neck factor), its energy comes from the Born radii (distances) and
  the multipoles and induced dipoles, whose mirror symmetry the multipole check guarantees; the WCA dispersion and
  the cavity term take radii, well depths and distances. A D strand (5 nt) and its mirror image with L names have
  energies that agree to 1.0e-9 kJ/mol and mirrored forces to 9e-9 kJ/mol/nm (OpenMM 8.3.1 and 8.6.1, mutual
  polarisation converged to 1e-7 D), also for a distorted conformation.
- **Checks.** The GPU check against the Reference platform applies as with water (without a box). Polarisation does
  not converge to 1e-8 D within OpenMM's iterations with the continuum; 1e-5 (the default) and 1e-7 do.
- **Cluster jobs.** Engine *openmm-amoeba-gk*.

**What was tested here.** OpenMM 8.3.1 and 8.6.1 (pip; CPU and Reference platforms): the 2-bp duplex without water
(`tests/data/openmm/rna_gb`: `rna_tip3p` stripped of water and ions by ParmEd 4.3, no box, mbondi3 radii) ran
minimisations, a ramped heating, restrained NVT and a production in segments in GBn2 with 0.15 M salt through the
generated scripts (about 45 steps per second on two CPU threads); GBn2, OBC2 and OBC1 on its parm7 give the
generalized Born energy of OpenMM's own `implicit/*.xml` files for the same RNA (amber14 RNA.OL3) exactly, with
salt and the ACE term; HCT and GBn, made for other radii, differ by 11.7 and 2.5 kcal/mol and the log says so; the
same duplex under every name scheme (G, G5, LG5, RG) has the same GBn2 energy, and its mirror image under L names
the same GB energy and mirrored forces (1e-8 kcal/mol) in GBn2, OBC2 and GBn. An L strand ran setup, minimisation,
heating at 2 fs by multiple time stepping and a production in segments in generalized Kirkwood, keeping its names
and hands; the analysis loader read its system PDB with the XTC frames. No GPU, no sander: the sander comparison
was checked with sander outputs written for it.

#### Adding hydrogens

*OpenMM · add hydrogens* (category OpenMM) takes a PDB with no hydrogens, or some, and writes it with every
hydrogen, for the AMOEBA source above: the models of FARFAR2, SimRNA, Phenix or a crystal structure have none.
Connect its *Structure with hydrogens (PDB)* output to the OpenMM step's *Structure (PDB)* input.

- OpenMM's `Modeller.addHydrogens` places the missing hydrogens with the templates of `amber14-all.xml` (it cannot
  use `amoeba2018.xml`: it stops with *Invalid nonbonded method for AmoebaMultipoleForce*) at the step's *pH* (7;
  it matters for amino acids: the nucleotides stay neutral A, C, G, U), and relaxes them on one CPU thread, so
  every machine places them alike. The hydrogens the file has are kept; *Rebuild every hydrogen* removes them first
  (for hydrogens under names OpenMM does not know, or at bad places).
- The nucleotides are read under OpenMM's standard names (L under D) and written back under their own residue and
  atom names, chain ids and residue numbers; new hydrogens take the standard names (the CCD's in 0DA / 0DT), as
  MDATK's structure builder names them. LINK records are kept.
- OpenMM gives the C5' hydrogens of an L sugar the D names (3 of 5 residues of an L strand whose hydrogens were
  rebuilt, checked), so the helper names H5' / H5'' (and the C2' hydrogens of DNA, H2' / H2'') by their side for
  the residue's hand: in a D sugar H5' is on the positive side of the chiral volume (C5'; O5', C4', H), in an L
  sugar on the negative side, as the builder places them.
- Refused, with the residue named: the N3-protonated cytidine CH (OpenMM has no hydrogens for C+; the builder
  writes them with *Hydrogens*) and any residue OpenMM has no template for (modified nucleotides).
- Checked (`tests/test_add_hydrogens.py`, OpenMM 8.3.1 and 8.6.1): bare D and L strands of RNA and DNA get the
  builder's atom names, every hydrogen, with the H5' / H5'' and H2' / H2'' within 0.25 Å of the builder's places
  (a swapped pair would be about 1.7 Å off); the hands stay; the AMOEBA templates match the result.

### FARFAR2 decoys: scores, run audit and frames

**Scores by column name.** Every silent file has header lines `SCORE: score … linear_chainbreak …
description`; MDATK looks each term up by its name in the header that applies, never by a fixed column,
which points at another term as soon as the score function emits one term more or less.

**Decoy table.** The FARFAR2 models step writes `<project>_<step>_scores_<time>.tsv` (output *scores*,
file kind *table*) with *Write the decoy table*, and always with a filter or *Extract every model*. Its
columns are `run`, `tag`, `pdb` and then every SCORE term by name (with validity filters also their columns,
below); one row per decoy of every run:

```text
run  tag       pdb                                         score    …  linear_chainbreak  …
r01  S_000001  02_farfar2-models/models/r01/S_000001.pdb  -412.31     0.074
r02  S_000001  02_farfar2-models/models/r02/S_000001.pdb  -398.85     6.210
```

- `run` is `rNN` from the silent file's name (`…_farfar2-rNN_<time>.out`; with two FARFAR2 steps feeding
  one models step `01-r01`, `05-r01` …), so the tags that every run reuses never collide.
- `pdb` is relative to the plan folder, empty when the decoy was not extracted; ranked models of an
  unclustered ranking fill it too.
- Steps that take a decoy table (input *scores*) and `--scores TSV` on the command line read terms by name
  and accept extra columns (`mdatk.rosetta.read_decoy_table`).

**Filtering order: validity before clustering, quality after it.** A register census is a statement about
cluster populations, so the populations must be those of every decoy that is a model of the construct at
all. A score cut before clustering reshapes them by a quantity that need not track quality (the best-scoring
decoys can be the clashing ones), so the step separates the two:

- *Validity filters (before clustering)*, judged on every decoy and counted in this order:
  1. *Hands*: every sugar's hand from its geometry (C4′, C3′, C1′; `mdatk.pdbtools.residue_hands`) against
     expected counts (`44 D / 29 L`) and / or ranges (*Residues expected L* `C:*`, *… D* `A:*, B:*`,
     `group:NAME`); a residue of the other hand, an epimerised or flat sugar and, with counts, any other
     count or an unmeasurable sugar make a decoy invalid.
  2. *Base identity against the sequence*: every nucleotide's base (from its atoms) at its chain and number
     must be the sequence's (the connected FARFAR2 step's, numbered by the `A:1-16` tags of its *Existing
     FASTA* when it uses one, or a typed one: FASTA with `A:1-16` tags or `A: GGGC…`); a missing or extra
     residue is invalid too.
  3. *Chain closure*: a score term by name (`linear_chainbreak <= 5` by default), every O3′–P link of
     consecutive nucleotides at most 2.0 Å (`mdatk.modelcheck.check_backbone`), or both.
  4. *Required pairs*: the defining pairs of a register (`pres=B:22-B:37, B:23-B:36, B:24-B:35`, as
     `mdatk ensemble census` reads it), each formed (Watson-Crick N1/N3 < 3.5 Å) or, if chosen, approached
     (N1–N3 < 6 Å with C1′–C1′ 8–13 Å) - the distances of `mdatk.ensemble`.

  They need every decoy as a PDB, so they extract every model of every run (below). A helper written into the
  step folder (`…_validity_….py`: MDATK's PDB tools, model checks and silent-file scores, standard library
  only) judges each decoy and writes `…_validity_….tsv` (a row per decoy: `valid` 1 / 0, `invalid_by` - the
  first criterion it fails - `invalid_reason`, and per criterion its columns: `hands_D`, `hands_L`,
  `hands_undetermined`, `hands_ok`, `base_errors`, `bases_ok`, `o3p_max`, `closure_ok`, `pairs_formed`,
  `pairs_approached`, `pairs_ok`) and the report `…_validity_….txt` (output *validity*):

  ```text
    decoys                12
    after hands           10   (2 fail)
    after bases            8   (2 fail)
    after closure          6   (2 fail)
    after pairs            4   (2 fail)
  ```

  with every criterion also counted on its own, an example reason each and the valid decoys of each run.
  The valid decoys of each run are written into `…_filtered-rNN_….out` (every line of a structure ends with
  its tag, so the file keeps whole structures), and only those are clustered (or ranked). The decoy table
  gets the validity columns, so every decoy keeps its row and its reason.
- *Quality filters (after clustering, choosing representatives)*: *Score limits* such as
  `score <= -300, elec_dens_fast <= -40` (`<=`, `<`, `>=`, `>`; terms by column name) skip the ranked
  cluster centres outside them when the representatives are extracted. None by default. *Before clustering
  (changes cluster populations)* is still offered, with a planner warning; the step then clusters only the
  (valid) decoys within the limits. A term missing from a SCORE header stops the step with the header's
  columns. (Plans of earlier 0.0.12 builds: their score filter becomes a limit `TERM <= MAX`.)

No filter is on by default, and the step's files are then those of 0.0.11.

**Extract every model.** *Extract every model of every run* (implied by the validity filters) writes
`models/<run>/<tag>.pdb` (in a plan without step folders `<project>_<NN>_models/<run>/<tag>.pdb`, a folder
per step, so two steps never extract into one). `extract_pdbs` writes `<tag>.pdb` into the folder it runs
in, so each run is extracted in a `mktemp` folder of its own (*Parallel extractions* at a time), the run's
earlier models are removed first, and afterwards every run must have exactly one PDB per SCORE line: a
missing decoy stops the step and is named. A new run of the step replaces `models/`.

**Every decoy from the FARFAR2 step.** The FARFAR2 box has two more outputs: *Every decoy (PDB)*, the large
dot on its right (a set, see [The plan](#the-plan)), and *Decoy table*. Connecting either switches on
*Extract every decoy after the runs* (section *Decoys*; it can be ticked without a connection too). After
the rna_denovo runs, the step's script runs `<project>_<step>_decoys_<time>.sh`, which extracts every
model of every run into `models/<run>/<tag>.pdb` of the FARFAR2 folder (`<project>_<NN>_models/` without
step folders) as *Extract every model* does
(*Parallel extractions*, `extract_pdbs` from the box's *extract_pdbs executable* with its Rosetta database,
one PDB per SCORE line checked) and writes the decoy table `<project>_<step>_scores_<time>.tsv` (columns as
above) and the list of the decoys `<project>_<step>_decoys_<time>.txt` (one PDB per line, relative to the
plan folder, in the table's order). Run that script alone to extract again without running rna_denovo. The
decoys are known only when the runs have finished (`-autofilter`, the chain-closure filters and failed runs
leave fewer than runs × models per run), so the set passes its list: the steps that take it (model check,
decoy interfaces, register census, ensemble comparison, frame check, map-model score) read the list when
their scripts run, beside any files connected one by one, and stop when it is missing or empty; what they
plan by count (the model check's passed models, the frame check's moved models) assumes at most runs ×
models per run, and the numbered files no decoy fills are written as empty slots (no atoms), so the step
writes every file it promised. The decoys come straight from the runs: the cluster-centre models of
*FARFAR2 models* are another output of another step. A register census groups decoys by folder: with *Group by folder level* 1
each run (`models/rNN`) is a group, with 2 every run of the FARFAR2 step together; its *Rosetta log
folders* take the FARFAR2 step's folder, where the runs' logs are. The set also carries FARFAR2's
`-input_res` (the residues of the fixed-helix PDB; none without one), which the segment support of *Decoy
interfaces* reads. Without the option the step's files are unchanged.

**Run audit** (step *Rosetta · run audit*, `mdatk rosetta audit`). The authoritative record of what a run was
given is the command line Rosetta logs (`core.init: command: …`). MDATK reads every such line of every
rna_denovo log. A fully expanded command line is the normal case; `@flags` files are expanded recursively too
(MDATK's FARFAR2 step passes its flags that way; `#` starts a comment). MDATK reads `::` as `:`, and treats
short and long spellings as one flag (`-s` = `-in:file:s`, `-obligate_pair_explicit` =
`-rna:denovo:obligate_pair_explicit`; a repeated flag counts with its last value). The input files the flags
name (`-fasta`, `-secstruct_file`, `-s`, `-native`, `-edensity:mapfile`) are fingerprinted by their whole
content, since two runs can name the same path and still have read different files. A condition is a folder of
runs (a FARFAR2 step folder, or an experiment folder of a campaign run outside RNAdo); its runs must agree,
and the report lists what differs between conditions. The completed runs moved aside into a step folder's
`superseded/` are never read (give such a run's own folder to audit it). *Pairs* (`--pair CONTROL=TREATMENT`, or `--pair-suffix`)
should differ only in the pairing: `-secstruct_file`, `-obligate_pair(_explicit)`, `-filter_lores_base_pairs`,
the secondary structure itself and what *Controlled residues* derive (`--allow` adds flags); seeds, output
names, `-nstruct` and `-database` are ignored in the comparison. Any other difference makes the pair
*confounded*. With *Controlled residues* (`--controlled A:22-24,A:35-37`, numbered as in the FASTA) the report
says how each condition gives their pairing: paired in the secondary structure, as obligate pairs, or fixed in
the `-s` structure or `-input_res` (chain by chain) - a pairing imposed through `-obligate_pair_explicit`
while the secondary structure leaves the residues unpaired is noted. The output is a text report and a table
with one row per flag and one column per condition.

*Which Rosetta.* The flags cannot say which build made a run (a custom L-RNA build with its own step library
has the flags of any other). The provenance is the block Rosetta writes before the command line:
`core.init: Rosetta version: <package> r<revision> <version> <commit> <repository> <date>`,
`core.init: Rosetta extras: [...]`, the block that `-version` writes instead, and other `core.init` lines
naming a commit, checkout or branch. They are kept raw and parsed tolerantly (older `… from <repository>`
lines too) into the derived entries `[rosetta version]`, `[rosetta extras]` and `[rosetta provenance]`,
compared like flags: runs of a condition must agree, and a pair built with different versions is
confounded. The report lists every build (B1, B2 … with commit, repository, date, extras, the raw lines and
its runs per condition) and warns when the runs were built with more than one.

*Seeds.* The seed is a run's identity and is never normalised away: the value Rosetta logs after the
command line (`Constant seed mode, seed=… real_seed=…`, `-seed_offset` included), else `-constant_seed`
with `-jran` (Rosetta's default 1111111 without one). The report gives the seed and build of every run (and
of every restart), the conditions their seed ranges, the flags table a `[seeds]` row, and `--runs-tsv`
(output *runs* of the step) a row per start of every run: seed, `-constant_seed`, `-jran` as given, where
the seed was read, the build's fields and its raw lines. Two runs, or two starts of one run, with the same
seed under `-constant_seed` and the same inputs (flags and input contents; output names, `-nstruct`, the
executable's path aside) write the same decoys: they are listed under *DUPLICATE SEEDS* as an error (and on
standard error; `--strict` fails). The same seed with other inputs or another build is a matched-seed design
and is only noted; without `-constant_seed` Rosetta ignores `-jran`.

**Frame check** (step *MDATK · frame check*, `mdatk frame check`). Models built around pre-placed parts
(helices given with `-s`, a fit into a map) inherit their relative placement. Each model is superposed on
the reference with the atoms of one body (*Fit on*, default P, C1′, C4′ of `group:Aptamer`), and the RMSD of
each other body (*Measure*, one or more) under that superposition says how far it moved relative to the fit
body. A model whose fit body is more than 1 Å from the reference's does not contain it: it is listed, not
counted. With the 95th percentile of every measured body below 1 Å the models share one frame; otherwise
the placement was sampled. Atoms are matched by chain, residue number and insertion code; *Model numbering*
pairs differently numbered residues (`C:1-29=B:45-73`). The report table has a row per model (run and tag
from a decoy table), also for models that could not be measured. Every file is read once: a model given that
is also a decoy of the connected table (the set of a FARFAR2 step together with its decoy table) is that
decoy, with its run and tag, and the table's cut (*Decoys of the table*) leaves it out. Folders given are
searched for PDB files, never inside `superseded/`.

**Re-fitted reference** (`mdatk frame reframe`). The old reference is superposed onto the re-fitted one on
the fit body; if every measured body is carried to its new place within 1 Å, one rigid transform
describes the re-fit and the models are moved with it (ANISOU tensors rotated, decoys of a table written
as `<run>/<tag>.pdb`, a manifest and a decoy table pointing at the moved files). The step names the moved
models `<project>_<NN>_reframed-01_<time>.pdb` … (`--pattern`) and writes exactly as many as its output
*Moved models* lists (`--slots`): with fewer models (a set of decoys, a cut of the table) the rest are empty
slots. Otherwise the bodies moved relative to each other and the step fails: the models must be built
again on the new reference. Models sampled with the map in the score (`elec_dens_fast`) were drawn towards
the old placement; moving them keeps their geometry, which is not what sampling in the new frame would
build, and the step warns.

For a construct with an aptamer of chains A and B (1-16, 17-44) and a target in chain C (45-73):

```bash
mdatk rosetta scores 01_farfar2/ --max linear_chainbreak=5 --tsv scores.tsv
mdatk rosetta audit runs/ --pair-suffix _nointernalpairs --controlled B:22-24,B:35-37 -o audit.txt \
    --runs-tsv runs.tsv
mdatk frame check helices.pdb --scores 02_farfar2-models/apt1_02_scores_20261015-1432.tsv \
    --fit A:1-16,B:17-44 --measure Target=C:45-73 --tsv frame.tsv
mdatk frame reframe helices.pdb helices_sharpened.pdb models/ --fit A:1-16,B:17-44 \
    --measure C:45-73 -O reframed --manifest reframed.tsv
```

Flags given to `--allow` / `--ignore` start with a dash: write them with `=` (`--allow=-cycles`).

### Custom scripts

A **Custom script** step (`user-script`, *Add step → Custom*) runs a script of your own as part of a
plan, for whatever the built-in steps do not cover: renaming residues, a quick analysis, converting a
file for another program.

- **Script.** Type it into the step (*typed here*) or choose a file (*from a file*). Either way its text
  is copied into the step folder each time the step's files are written, so the plan folder stays
  self-contained; after editing the original file, write the step again. *Name in the step folder*
  names the copy (default `<project>_<step>_script_<time>.sh` / `.py`, or the file's own name without
  a leading `.`, `-` or `+`), e.g. when a program wants an extension (`.pml` for PyMOL).
- **Run with** bash, python3 or another command (`Rscript`, `python3.12 -u`,
  `vmd -dispdev text -e {script} -args`: the script's name goes where `{script}` is, otherwise at the
  end). *Arguments* follow, in shell syntax.
- **Input files** and **Output files** are lists (*+* adds one from a template): a name and a file
  type each, *Optional* and *Several connections* for inputs, and a file name for outputs (empty:
  `<project>_<step>_<name>_<time>.<ext>`). Each one becomes a port of the box. An input of type *any
  file* accepts every output; a typed input only outputs of its type, as for other steps.
- **Cores and GPUs.** What the script uses when RNAdo runs it beside other steps (default 1 core, no
  GPU; see [Running steps](#running-steps)); a script that asks for GPUs gets free ones in
  `CUDA_VISIBLE_DEVICES`, unless its *Environment* sets `CUDA_VISIBLE_DEVICES`. The run script does not
  change.
- **Environment.** A conda environment and setup lines (`module load …`), as for the other steps.

The step's run script (`<project>_<step>_custom_<time>.sh`, the one *Run* starts) changes into the
step folder and exports these variables (`<NAME>` is the declared name in upper case, `-` as `_`):

| Variable | Value |
|---|---|
| `MDATK_IN_<NAME>` | the input's path, relative to the step folder; one path per line when it carries several files, empty for an optional input without a file |
| `MDATK_OUT_<NAME>` | the name of the file the script must write into the step folder |
| `MDATK_PROJECT`, `MDATK_STEP`, `MDATK_STAMP` | the parts of the plan's file names |

It then replaces `{in:<name>}`, `{out:<name>}` and `{script}` in the arguments with the names, quoted
for the shell (one word per file; do not put quotes around them). `<name>` stands for a declared name:
for an input named `structure` and an output named `result`, write `{in:structure}` and
`{out:result}`, e.g. `{in:structure} C1,29 > {out:result}`; the planner names the placeholders that
would work when one names nothing declared. An optional input without a file
becomes `''`, an empty word that keeps the place of a positional argument, or no word at all with
*Several connections*. The run script removes the declared outputs of an earlier run, runs the script,
checks that every declared output exists and is not empty, and only then writes the marker
`<project>_<step>_custom_<time>.done`. A script that fails (non-zero exit status) or misses an output
fails the step, so the steps that read from it are not started; a file left from an earlier run does
not count. *Check previous runs* counts a run as done only with its marker, so a run that failed or was
stopped half-way, perhaps after writing part of an output, is *partial*. An output with a fixed file
name is the same file under every stamp: it belongs to the stamp whose marker is there, and a new run
removes the markers of the step's earlier stamps too. For example, a python3 step with the input
`structure` (PDB), the output `fixed` (PDB, file `fixed.pdb`) and the arguments
`--model {in:structure} -o {out:fixed}` writes

```bash
export MDATK_IN_STRUCTURE=../01_build/apt1_01_helix_20261015-1432.pdb
export MDATK_OUT_FIXED=fixed.pdb

rm -f -- apt1_02_custom_20261015-1432.done fixed.pdb
rm -f -- apt1_02_custom.done apt1_02_custom_????????-????.done

python3 apt1_02_script_20261015-1432.py --model ../01_build/apt1_01_helix_20261015-1432.pdb -o fixed.pdb

[ -s "fixed.pdb" ] || { echo "ERROR: apt1_02_script_20261015-1432.py did not write fixed.pdb" >&2; exit 1; }

echo "MDATK: custom script finished $(date '+%Y-%m-%d %H:%M:%S')" > apt1_02_custom_20261015-1432.done
```

and an Amber build connected to `fixed` reads `../02_custom/fixed.pdb`.

The planner reports as errors: a missing, unreadable or empty script; a placeholder that names no
declared input or output, or a misspelt one (`{input:x}`); two inputs or two outputs with the same
name; output file names that are not plain file names (letters, digits, `.`, `_`, `-` and `+`,
starting with a letter, digit or `_`; no folders or spaces); an output that is one of the step's own
input files (the run would remove it before the script reads it); an output file that another step
writes too, which can happen in a plan without step folders. A `#!` line that does not match *Run
with* is a warning. The plan summary shows the command line. MDATK cites nothing for this step and
downloads nothing for it; what the script itself does is up to you, so review it like any other script
before running it.

### Decoy interfaces

The **Decoy interfaces** step (`decoy-interface`, *Add step → Analysis*) describes, model by model, the
interface between two parts of an ensemble (e.g. every decoy of a FARFAR2 step), groups the models
by the contacts they make and checks what holds their rebuilt segments. It assumes no register, construct
or numbering: the two **sides** are residue selections, as chain-qualified ranges (`A:1-16,B:17-44`),
whole chains (`C`), ranges for every chain (`1-44`) or the project's residue groups (`group:Aptamer`,
written into the script as ranges). Side B may be left empty: every nucleotide not in side A. Residues are
keyed by chain, number and insertion code, so chains numbered alike (Amber or tleap output) stay apart;
only nucleotides count (names in any scheme, also L names such as LA or 0A, and unknown names such as
Rosetta's `0` or `LA0` whose atoms show a sugar and a base); ions, water, Rosetta's virtual residues and
hydrogens (by element, also `1H5'`) never do. The sugar's hand (D / L) comes from its chiral volumes.

**Census** (the `census` table, one row per model), across the boundary only:

| Column | What is counted (defaults) |
|---|---|
| `contacts` | heavy-atom pairs closer than 4.5 Å |
| `stack` | base stacking: ring centroids < 4.5 Å apart, ring normals within 30°, at least 2.5 Å of the offset along the mean normal (a coplanar base pair has its offset in the base plane) |
| `wc`, `gu` | Watson-Crick and G·U pairs from the chosen engine: builtin (the pair's hydrogen bonds by base identity and a C1′–C1′ window, so an A·C mismatch or a trans pair is no Watson-Crick pair), barnaba or DSSR |
| `other` | non-canonical pairs (barnaba, DSSR; empty with builtin) |
| `bph` | base N-H donors (A N6, G N1/N2, C N4, U N3) within 3.5 Å of OP1/OP2 of the other side, per donor-acceptor atom pair; optionally also the C-H donors of the base-phosphate classes (A C2/C8, G C8, C/U C5/C6) |
| `ohph` | 2′-OH to OP1/OP2 within 3.5 Å |
| `mgbr` | phosphate pairs, one per side, with a P–P distance of 5–7 Å that one ion could bridge (an opportunity, not an observed ion); every P–P pair is tested |
| `residues_a`, `residues_b`, `fingerprint` | the residues in contact and the residue pairs in contact (`A:8/C:60 …`) |

With a **scores table** connected (the `scores` output of the FARFAR2 models step: columns `run`, `tag`,
`pdb` relative to the plan folder, then every Rosetta score term by name; extra columns are ignored),
models are matched to their rows by path (then file name, then a tag unique across runs), the table's
`score` and the filtered terms are copied into the census, and **score filters** keep the models whose
terms pass, one condition per line (default `linear_chainbreak <= 5`: a severed backbone lets the loops
collapse onto each other and inflates the contacts). A filtered term missing from the table is an error,
not a silent pass. *Models: every decoy in the scores table* takes the models from the table's `pdb`
column instead of the connected ones.

**Clusters** (`clusters` table, `representatives` PDB outputs): leader clustering of the fingerprints by
Jaccard distance (cut 0.5), at the level of the residues of each side (default), residues binned into
blocks per chain, or residue pairs. Seeds go in order of fingerprint size, ties by model name, so the
input order does not matter; the representative of each cluster is its medoid over all members, and the
medoids of the largest clusters are copied as `…_rep-01_….pdb`, `rep-02` … (*Representatives*, default
5), ready for the Amber build, Phenix or NAMD MDFF steps. Clusters with at least *Recurring from* members
(default 5) give the coverage and a neutral summary of the pattern in the log (dispersed / few / several
recurring interfaces). **Reference interfaces** are typed residue sets per side, or the census of
connected *reference models* (measured with the same cut-offs as the ensemble). Each cluster is scored on
the residues exclusive to each reference, on both sides, as the mean share of those residues its members
touch, normalised per reference so that a reference with more exclusive residues does not win by size; the
log gives the size-weighted shares over all recurring clusters, also without *broad* clusters (whose
representative touches more than 10 side-B residues).

**Segment support** (`support` table, plus per-residue and per-residue-share tables): for every rebuilt
residue, its heavy-atom contacts (4.5 Å) beyond a sequence separation of 3, counted within a strand only
(residues of other strands are never neighbours; a strand ends at a chain change, a TER record, a 5′ end
without its phosphate or an O3′–P gap over 4 Å, so files without chain ids keep their strands apart), by
source: the partner side (`#`), its own side outside the rebuilt segments (`o`, scaffold), optionally
base pairs between rebuilt residues (`=`, two distinct base-edge hydrogen bonds within 3.3 Å, or
canonical pairs) and its own rebuilt segments only (`:`, which is no support). A model is flagged when
it has a run of 4 unsupported residues (or *auto*: the largest gap of the ensemble's longest runs). The
rebuilt residues are the rest of the sides outside FARFAR2's fixed residues when the connected models
carry them (*Every decoy* of a FARFAR2 step does), or typed (fixed or rebuilt residues).

For the 73-nt construct the scripts came from (an aptamer in chains A and B, a target in chain C), the
sides are `A:1-16,B:17-44` and `C:45-73`, and FARFAR2's fixed helices `A:1-6 A:13-16 B:17-20 B:39-44
C:45-57 C:64-73`. The same work on the command line:

```bash
mdatk decoys census models/*.pdb --side-a A:1-16,B:17-44 --side-b C:45-73 \
    --scores scores.tsv --filter 'linear_chainbreak<=5' -o census.tsv
mdatk decoys clusters census.tsv --level residues --cut 0.5 --min-size 5 \
    --reference 'pres=A:8-9,B:25-28,B:33-35/C:58-64' \
    --representatives 'rep-{n}.pdb' --n-representatives 5 -o clusters.tsv
mdatk decoys support --census census.tsv --side-a A:1-16,B:17-44 --side-b C:45-73 \
    --fixed 'A:1-6 A:13-16 B:17-20 B:39-44 C:45-57 C:64-73' --run auto --pairs contacts -o support.tsv
mdatk pdb interface model.pdb --side-a group:Aptamer --side-b group:Target -p project.mdatk.toml \
    --engine dssr -o interface.tsv      # pairs, stacks, base / 2'-OH - phosphate H-bonds, hands
```

`-p PROJECT` resolves `group:NAME` and records the command in the project's step log; without `-o` the
table goes to standard output and the summary to standard error.

### Command line

Every `mdatk workflow ACTION` is also `rnado ACTION` (e.g. `rnado write -p plan.mdatk.toml --run`).

```bash
mdatk workflow tools                       # step types; `mdatk workflow tools amber-md` lists options
mdatk workflow generate amber-md -o out --step 4 --project-name apt1 \
    -i topology=sys.parm7 -i coordinates=sys.rst7 -i restraints=helix.dist \
    --set engine=pmemd.MPI --set nproc=32 --set stages.5.nstlim=150000000
mdatk workflow generate user-script -o out --step 2 -i model=model.pdb \
    --set source=file --set script_file=fix.py --set interpreter=python3 \
    --set 'inputs=[{"name": "model", "kind": "pdb"}]' \
    --set 'outputs=[{"name": "fixed", "kind": "pdb", "file": "fixed.pdb"}]' \
    --set 'arguments={in:model} {out:fixed}'          # a custom script step
mdatk workflow template farfar2-amber -p plan.mdatk.toml   # add a template to a project's plan
mdatk workflow check -p plan.mdatk.toml                    # list the plan's problems
mdatk workflow write -p plan.mdatk.toml [--step 3] [--run] # write files, master script, summary
mdatk workflow write -p plan.mdatk.toml --dry-run    # ... list them, and the completed runs that would move
mdatk workflow write -p plan.mdatk.toml --step 03_amber-md_model12   # one step, by its folder (or n4)
mdatk workflow run -p plan.mdatk.toml [--step 3] [--parallel 2]  # run the written main scripts (logged)
mdatk workflow run -p plan.mdatk.toml --cores 16 --gpus 2   # within 16 CPU cores and 2 GPUs
mdatk workflow run -p plan.mdatk.toml --include-separate  # ... and the scripts marked 'run separately'
mdatk workflow run -p plan.mdatk.toml --force    # ... even when the settings changed since the scripts were written
mdatk workflow status -p plan.mdatk.toml [--adopt|--forget]  # earlier runs of the steps (see above)
mdatk workflow manifest -p plan.mdatk.toml [--tree DIR]  # which step folder holds which step's files
mdatk workflow manifest -p plan.mdatk.toml --table   # the MANIFEST a write of every step leaves
mdatk workflow restraints --top sys.parm7 --sequence "GGGCAC GUGCCC" \
    --dotbracket "(((((( ))))))" -o helix.dist       # DISANG file for an existing topology
```

### What was tested

The Amber chain was run end to end with AmberTools 26: tleap, ParmEd 4.3.1, ambpdb and cpptraj, with
sander standing in for pmemd. The restraints, segments, a 4 fs HMR step and the dry trajectory were
included. The GROMACS output was run through ParmEd conversion, grompp and mdrun with GROMACS 2023.3,
including microMg (TIP3P) and nanoMg (SPC/E) builds with NBfix19. In 0.0.3a the default build (CP
library, NBfix19, 0BPh, HMR) and a CP + TIP4P/2005 + nanoMg build were run with tleap and ParmEd, and
the default build was converted to GROMACS and run with grompp / mdrun.
For Rosetta, SimRNA, RNAMake, VMD and x3dna-dssr, the flags were checked against each program's
source or documentation. The scripts were tested with stand-in executables. Review the generated
scripts before running them on your machines.

## PDB clean-up

*PDB clean-up* in RNAdo's header bar (or *RNAdo → PDB clean-up: open in RNAdo…* in the analysis
window) and `mdatk pdb` on the command line repair and rewrite PDB files with fixed-column output that
keeps coordinates, occupancies and B-factors verbatim:

- **ChimeraX damage** such as a residue name fused with the chain id (`GC:` = residue G of chain C)
  is repaired automatically; only the first MODEL is kept.
- **L-nucleotides** are detected from the signed chiral volumes at C1′, C3′ and C4′ (all usable
  centres must agree; flat or contradicting centres leave the residue to its name) and ranges such as
  `C:45-73` force L. A warning lists L-named residues with D geometry and vice versa.
- **Residue names**: `amber` (D: A C G U, A5/A3 …; L: LA LC LG LU, LA5/LA3 … as in Dudek & Trylska's
  library; a single-residue L segment gets the 5′ unit), `ccd` for Coot / Phenix (L: 0A 0C 0G 0U and
  0A5/0A3 … - these terminal variants are not CCD entries; a 5′ end that keeps its phosphate is named
  after the component itself, e.g. 0G), `rosetta` (L: 0A …, no terminal variants,
  every polymer residue as ATOM because Rosetta ignores HETATM residues), `pdb` (non-standard
  residues as HETATM) and `standard` (plain A C G U for both hands and every record ATOM: a copy for
  programs that read standard RNA only and ignore chirality, such as DSSR; ChimeraX's Q-score reads L
  names as they are and needs no copy; a warning says that the names no longer record the hand, so the
  copy is never meant for tleap, refinement or name-based analyses). Any of these, plus common aliases
  (RA, G5, ADE …) and the DNA names of the [structure builder](#structure-builder) (DA …, the CCD's
  L-DNA 0DA 0DC 0DG 0DT, MDATK's Amber-style LDA …, and the LDA5, LDA3, LDAN … of files from before 0.0.17), is recognised on input; DNA and
  unknown residues pass through (the PDB tools rename RNA only; the builder names DNA in every scheme). A
  name alone is no nucleotide: the readers that see the atoms want a backbone atom (a primed name or P),
  so the CCD's detergent LDA, the ligand LDT and the ions LA, LU and RA are not taken for nucleotides.
  0DA and 0DT are written with their CCD components' own atom names (0DA: N9A, C8A … HN61, HN62; 0DT:
  C5M) and read back as the standard ones (N9, C8 … C7). *5′/3′ terminal names* can be switched off.
- **Hydrogens and Rosetta's virtual residues**: `--strip-h` removes hydrogens (element column, else the
  name), `--drop-virtual` the VRT / XXX residues Rosetta writes into density-scored models (no atoms of
  the molecule: tleap cannot type them, and a map-model score would read them as atoms).
- **CONECT** records are stripped by default (until final deposition processing).
- **LINK records** (bonds the polymer order does not imply, such as the PO2 phosphate of the builder's
  3′–3′ and 5′–5′ chimeras) follow their residues through every renaming, renumbering, chain change and
  removal (and `mdatk build mutate`), so that the model check, which finds a record's atoms by chain,
  number, insertion code and residue name, still bonds them: only the residue columns of a record are
  rewritten (and an atom name where a residue is renamed to or from 0DA / 0DT, whose atoms have names of
  their own), a record whose residue or atom was removed is dropped, and one that names no atom of the
  model is kept as it was, each with a note; a warning names an end that now shares its id with an
  earlier residue (chains combined without renumbering). LINK lines after the coordinates are read and
  followed where they are. A chain end that a LINK record bonds to another residue through its O3′, or
  its P / O5′ (a chimera's junction; not its own 5′-phosphate residue, water, an ion or a symmetry mate),
  keeps the internal name, as the builder names it (A, LA at a 3′–3′ bridge, not A3, LA3), with a note.
- **5′ phosphates**: `--strip-5p` (window: *Remove 5′-terminal phosphates*, ticked automatically for
  the Amber scheme) removes P/OP1/OP2/OP3 from every chain's 5′ nucleotide, as Amber's 5′ units
  (G5, LG5 …) expect; a residue with hydrogens gets HO5′ where the phosphorus was. A phosphate that a LINK
  record bonds to another residue (the 5′–5′ phosphate of a chimera) is a link, not a 5′ end, and stays.
- **Chains**: restore the chain ids of a cpptraj PDB by copying them residue by residue from a
  reference (e.g. the structure the topology was built from), from a list per TER segment, or as
  A, B, C …; split chains per TER segment or at a residue (new ids); combine chains; sort them.
- **Numbering**: continuous across chains (default) or restarting per chain, optional start number
  and kept gaps; **SEQRES** records and an optional **FASTA** file (L chains are marked). Residues made
  only of phosphate atoms (a chimera's PO2 bridge, a lone 5′-phosphate) are left out of the sequences, as
  in `mdatk pdb check`, and SEQRES names have three characters: a four-character nucleotide name
  (the LDA5, LDG3 … of files from before 0.0.17) is written as its CCD component (0DA, 0DG …), any other long name
  as UNK; MDATK's LDA … are written as 0DA … too (the CCD's LDA is another compound).

`mdatk pdb check` also measures every sugar: `--expect-l` / `--expect-d RANGES` give the hands
expected (`C:45-73`, `A,B`, `*:45-73` for every chain), `--strict` exits with status 1 when a residue
has the other hand, cannot be measured where a hand is expected, or has an epimerised (C3′ or C1′
against the other centres), contradicting or flat centre, and `--table` prints one line per residue
(name, the hand the name implies, the three-centre call, the C4′ hand alone, the C4′ / C3′ / C1′
volumes, the expectation and a note).

```bash
mdatk pdb check model.pdb                                   # chains, sequences, names, chirality (JSON)
mdatk pdb check refined.pdb --expect-l C --expect-d A,B --strict --table   # every sugar, per residue
mdatk pdb clean decoy.pdb -o amber.pdb --scheme amber --strip-5p --strip-h --drop-virtual  # decoy for tleap
mdatk pdb clean decoy.pdb -o std.pdb --scheme standard --strip-h --drop-virtual   # chirality-blind tools
mdatk pdb clean rosetta.pdb -o amber.pdb --scheme amber     # L names from the geometry
mdatk pdb clean cpptraj.pdb -o fixed.pdb --chain-reference start.pdb --scheme amber
mdatk pdb clean chimerax.pdb -o rosetta.pdb --scheme rosetta --l-ranges C --renumber --keep-gaps
mdatk pdb to-lrna in.pdb A:45-73 -o out.pdb [--no-terminal-names]   # the to_lrna.sh replacement
mdatk pdb mirror d_aptamer.pdb -o l_aptamer.pdb                # the mirror image (the enantiomer)
mdatk pdb mirror complex.pdb -o mirror.pdb --plane x --scheme amber   # x -> -x, Amber names
```

<a id="pdb-mirror"></a>`mdatk pdb mirror` writes the **mirror image** of a structure: an L aptamer from a D
structure (or back), a D-protein target for a mirror-image selection, the L twin of a system for a D/L
comparison. By default every atom is inverted through the origin (x, y, z → −x, −y, −z). That is the same
enantiomer as a reflection, turned 180°, and it keeps a unit cell or periodic box exactly: CRYST1 keeps its
cell and gets the space group's enantiomorph (P 41 21 2 → P 43 21 2 …; I 41, I 41 2 2 and F 41 3 2 need
another origin and become P 1, with a warning). `--plane x` reflects x → −x instead, the convention of the
structure builder's L helices (a D helix mirrored so gives the builder's L helix atom for atom). `y` and `z`
are the other planes. A reflection rewrites the cell angles for the mirrored lattice in the PDB's frame
(x: α, 180° − β, 180° − γ) and writes P 1 for any other space group. `--centre` mirrors through the centre
of the atoms, so the model stays in place; a space group then becomes P 1.

- **Names** follow the hands: every nucleotide gets the other hand's name, in the input's own scheme. Amber
  names stay Amber (A5 → LA5, LDA → DA), plain names stay plain (A → 0A, DA → 0DA, as the structure builder
  writes them), and CCD names with terminal variants stay CCD (0A5 → A). `--scheme` names them in another
  scheme. A D file in CCD names cannot be told from plain names (the CCD's D names have no terminal
  variants): give `--scheme ccd` for 0A5 / 0A3 ends.
- **Amino acids** become the CCD's D components (ALA ↔ DAL, MET ↔ MED, ASN ↔ DSG …; glycine has no hand).
  The PDB tools and the hygiene step read the D components as polymer residues. Amber's protonation variants
  (HIE, CYX …) have no D names: they keep theirs, with a warning.
- **Atom names** stay: an L residue is the mirror image of the D residue, OP1 / OP2 and the C5′ hydrogens
  included, as the builder writes it. Waters and ions have no hand. Any other residue keeps its name and is
  listed: a chiral ligand or modified residue becomes its enantiomer, another compound.
- **Records**: ANISOU tensors, MTRIXn, REMARK 350 BIOMTn and REMARK 290 SMTRYn are transformed with the
  coordinates, SEQRES and LINK records are renamed, and SCALEn / ORIGXn (which follow from CRYST1) and
  MDATK's REMARK 950 annotations are dropped.

Every mirrored sugar is measured again and must have the other hand. The planner's *PDB hygiene* step does
the same with *Mirror image* ([below](#pdb-hygiene-for-the-next-step)).

<a id="mirror-compare"></a>`mdatk mirror-compare` compares the same nucleic acid simulated as D and as L. A
force field that treats both hands alike gives an L ensemble that is the mirror image of the D one. The L runs
are mapped onto D by the sign rules of Bao, Xu & Huang (J. Chem. Theory Comput. 2026): every torsion negated,
so the pseudorotation phase comes out as P + 180°. Then α, β, γ, δ, ε, ζ, χ and P are compared with D.

- **Verdict:** for each torsion, pooled over the nucleotides, the Jensen–Shannon divergence between D and mapped
  L (base 2, 10° bins) must be no larger than the largest divergence between two replicas of one hand.
- **Report:** the divergences, the circular means, and the C3′-endo / C2′-endo fractions.
- **Hands:** every residue's hand is measured at C4′, and a residue of the other hand than its run is named.
- **Replicas:** each `-d` / `-l` value is a list of trajectories (commas or new lines, as a custom script step's
  `$MDATK_IN_…` variables hold them). Its files are grouped by folder: one folder is one replica, and the
  segments of a production run are joined in the order given.
- **Topology:** `--d-top` / `--l-top`, else the OpenMM AMOEBA step's `*_system_*.pdb` next to each trajectory,
  else the folder's one Amber topology.
- **Backbone links:** residues are linked through α, ε and ζ only where O3′ and the next P are bonded, so
  strands numbered on without chain ids are not joined.
- **Exit status:** 0 when every torsion is within the scatter, 1 otherwise. Needs MDAnalysis.

```bash
mdatk mirror-compare -d "D-rep*/*_prod_*.dcd" -l L-rep1/a.dcd,L-rep1/b.dcd -l L-rep2/a.dcd \
    --start 100 -o mirror_compare.txt --table mirror_compare.csv   # patterns are expanded, sorted
mdatk mirror-compare -d "$MDATK_IN_D_TRAJ" -l "$MDATK_IN_L_TRAJ" -o report.txt   # in a custom script step
```

Add `-p project.mdatk.toml` to record the clean-up in the project's step log. The same module is
copied into Amber build steps, so generated scripts need only `python3`.

### PDB hygiene for the next step

The planner step *PDB hygiene (MDATK)* (category Structure building) takes any PDB - a crystal, cryo-EM or
NMR entry, a model of FARFAR2, SimRNA, Phenix, Coot or another program - and writes it as the step
connected to its output needs it. *Prepare for* **Auto** reads which steps the output feeds and their
settings (the planner hands every step the steps its outputs feed, with their normalised settings, and
resolves the plan again after every change, so the choice follows the connections and the consumer's
settings; an open wizard of the step follows a setting changed in the consumer's wizard); a profile can also
be chosen by hand. Each profile sets the operations below to what the program's step requires; the planner
lists what it sets and quotes the reason for each requirement (from the code of that step). Several
consumers get the values they all accept; consumers whose needs conflict (the Amber build and Phenix, say)
are an error that names them: use one hygiene step per target. Nothing connected: an info, and a clean
PDB. Every operation can be set by hand; a value a connected step cannot take is an error.

| Operation | Amber build | OpenMM AMOEBA | OpenMM · add hydrogens | Phenix / Coot / dictionaries | FARFAR2 (`-s`) | SimRNA / RNAMake | MDATK analyses | clean (nothing connected) |
|---|---|---|---|---|---|---|---|---|
| alternate locations | highest occupancy | highest occupancy | highest occupancy | keep | highest occupancy | highest occupancy | highest occupancy | highest occupancy |
| waters | remove | remove | remove | keep | remove | remove | remove | remove |
| ions | keep | those amoeba2018 has (Li Na K Rb Cs Be Mg Ca Sr Ba Zn F Cl Br I) | those OpenMM's amber14 takes (not Fe: two templates) | keep | remove | remove | keep | keep |
| ligands | remove (*Keep residues* for your own units) | remove | remove | keep | remove | remove | keep | remove |
| modified nucleotides | convert | convert | convert | keep (CCD components) | convert | convert | keep | keep |
| protonated C (CH) | keep (the build checks for a CH unit) | keep: refused, listed (*Convert* by choice) | keep: refused, listed (*Convert* by choice) | keep | convert | convert | keep | keep |
| missing heavy atoms | rebuild | rebuild, the rest refused | rebuild, the rest refused | report | report | rebuild | report | report |
| hydrogens | strip | rebuild (OpenMM) | keep | keep | strip | strip | keep | keep |
| residue names | amber (terminal names as the build's *5′/3′ terminal names*) | rosetta (any MDATK scheme but standard) | rosetta | ccd | rosetta | standard (D only) | keep | keep |
| 5′-phosphates | removed (kept when the build keeps them) | removed | removed | kept | kept | kept | kept | kept |
| TER at chain breaks | yes | yes | yes | no | no | no | no | no |
| records | keep | keep | keep | pdb | rosetta (polymer ATOM) | all ATOM | keep | keep |
| LINK records | keep | those to waters / ions dropped, others refused | keep | keep | keep | those to waters / ions dropped | keep | keep |

Why, from the code of each step: the Amber build's PDB preparation keeps every ATOM line (both conformers
would reach tleap), strips hydrogens and 5′-phosphates (tleap's 5′ units have none) and renames L residues
with `mdatk.pdbtools`' amber scheme; tleap bonds consecutive residues of a TER segment by name whatever the
distance and has no unit for ligands or modified nucleotides. The AMOEBA source refuses structures without
every hydrogen, with 5′-phosphates, CH, LINK records or residues without an amoeba2018 template, and reads
nucleotides under MDATK's scheme names only; OpenMM's `addHydrogens` (amber14's templates) refuses a
5′-phosphate (tested with OpenMM 8.6.1) and CH. Phenix and Coot know the CCD's names (L-RNA 0A … with the
0A5 / 0A3 variants of the restraint dictionaries; DNA DA …, L-DNA 0DA …) and the modified nucleotides,
which are CCD components. Rosetta ignores HETATM residues; SimRNA and RNAMake read standard D-RNA. NAMD's
map-frame model is matched to the topology by heavy-atom names: it takes the PDB as prepared for the Amber
build that made the topology. A PDB read as the topology of a trajectory (MDATK analysis, VMD) is a
warning: the hygiene changes the atoms.

The operations, in the order the script applies them (`mdatk.hygiene`):

- **Model** *N* of a multi-model file (NMR ensembles); **alternate locations**: per residue the conformer
  with the highest summed occupancy (or label A, or all), and of a residue modelled twice under two names
  the more occupied one; the **chains** to keep.
- **Waters, ions, ligands** removed or kept; ions a target has no parameters for are removed and named;
  Rosetta's virtual residues always go. A phosphate of the chain (a D/L chimera's PO2 bridge, a lone
  5′-phosphate) is no ligand; a free nucleotide (GTP …) bonded to nothing is.
- **Modified nucleotides** of a chain to their parent component in the wwPDB Chemical Component
  Dictionary: PSU, 5MC, 5MU, 1MA, MAD, 2MA, 6MZ, MA6, A2M, 6IA, MIA, T6A, 12A, A23, 1MG, 2MG, M2G, 7MG,
  G7M, OMG, YYG, OMC, 4OC, 5IC, CBV, OMU, 2MU, UR3, 3MU, 5BU, H2U, 4SU, S4U; DNA 5CM, 5HC, CBR, 6MA,
  8OG, 6OG; MSE of proteins. The table was checked against the CCD's atom and bond tables: every atom kept
  has the parent's name and element, and every parent bond between kept atoms is a bond of the component.
  The atoms the parent does not have are deleted and nothing is invented: pseudouridine's ring is
  relabelled onto uridine's (its C5, bonded to C1′, is uridine's N1; every atom stays where it is),
  4-thiouridine's S4 becomes O4 on the C4–S4 bond at 1.23 Å, MSE's SE is relabelled SD (its bonds 0.15 Å
  long: minimise), dihydrouridine keeps its puckered ring. An L residue gets the L parent (0U …). The
  hydrogens of a converted residue are removed. C-glycosides other than PSU (3TD, FHU), arabinose sugars
  (1RN) and unknown codes are refused and named.
- **Atom names**: PDB v2 and program spellings become the PDB v3 names (O1P → OP1, C1* → C1′,
  1H5′ / H5′1 → H5′, 2H5′ → H5″, H5T → HO5′, thymine C5M → C7 …); the two C5′ hydrogens (C2′ of DNA) are
  named by their side for the residue's measured hand, as the structure builder and the hydrogen step
  name them.
- **Hydrogens** stripped, kept, or (AMOEBA) removed and placed anew by OpenMM after the clean-up: the
  script then runs the OpenMM step's helper (`hydrogens IN OUT`, the command of *OpenMM · add hydrogens*),
  so its Python must import OpenMM (the planner says so); a last pass puts back the header records OpenMM
  does not write (CRYST1 …) and stops if a residue's heavy atoms or sugar hand changed.
- **Missing heavy atoms** of nucleotides, placed only where they can be placed for the residue's own
  hand: base atoms by fitting the structure builder's base template (mirrored for L) on the base atoms
  present (three or more, RMSD at most 0.3 Å); O2′ and O3′ on their carbon, OP1 / OP2 on a phosphorus
  bonded to O5′ and the previous O3′, each on the side the measured hand gives (the signs of the builder's
  templates, the opposite for L). A residue whose hand cannot be measured, and every other atom (the sugar
  ring, C5′, O5′, P, amino acids), is refused: listed, and for the targets that need complete residues
  (AMOEBA, OpenMM) a refusal. The hand is measured again afterwards and a placement that would change it
  is undone. An RNA residue that lost its O2′ in a chain of RNA stays RNA (it is never renamed as DNA).
- **TER at chain breaks** (O3′–P longer than 3 Å), **5′-phosphates** (a phosphate a LINK record bonds
  elsewhere stays), **residue names** (MDATK's schemes, hands from the sugar geometry, DNA renamed too),
  **numbers** (kept by default: later steps name residues by them; or per chain from 1), **records**,
  **LINK records** (they follow their residues; those to waters and ions can be dropped; a D/L chimera's
  3′–3′ / 5′–5′ junctions are preserved, never repaired), **CRYST1** kept or removed. CONECT records go.
- **Mirror image** (*no* by default; *invert through the origin* or *reflect x → −x*): the enantiomer of the
  whole structure, as [`mdatk pdb mirror`](#pdb-mirror) writes it, before the names are set. The facts the
  step passes on (D, L, L-RNA) follow, so an OpenMM or Amber step after it sees L-RNA.

Hands change only with *Mirror image*. Otherwise nothing is mirrored, a residue is never renamed against its
measured hand, and the L residues of a program of D-RNA only (SimRNA, RNAMake) are refused. What a target cannot take and the
step cannot repair (a refusal) stops the script with the report written and no PDB, or (*When something
cannot be repaired*: write it anyway) is listed in the report. An empty slot of a model check is passed on
as it is.

When the input exists, the planner scans it (models, alternate locations, waters, ions, ligands,
modified nucleotides, nucleotides with missing heavy atoms, hydrogens, old names, LINK records, hands,
CRYST1), runs the same preparation on it and lists what the script will remove, convert, rename, add and
keep, with each refusal as an error. The prepared PDB's port data say what the builder's do (hand D, L or
mixed from the geometry, L-RNA, L-DNA, hydrogens, 5′-phosphates, CH), so the checks of the steps after it
work before the file exists. mmCIF input is not read (MDATK has no mmCIF coordinate reader); PDBFixer is not
used.

Tested (`tests/test_hygiene*.py`) with messy inputs made from the structure builder's D and L RNA and DNA:
two models, alternate locations (and a residue modelled twice), waters, Mg²⁺ with a LINK record, Mn²⁺,
glycerol and sulphate, OMG / PSU / 5MC / 1MA / 4SU and an unknown modification, deleted base, sugar and
phosphate atoms, partly removed hydrogens, PDB v2 names, 5′-phosphates, chain breaks and the builder's
3′–3′, 5′–5′ and 3′–5′ chimeras: the rebuilt atoms are within 0.1 Å of the builder's own (D and L; the
other hand's O2′ would be more than 1.5 Å off), PSU's relabelled ring lies on uridine's, the hands stay,
the chimeras keep their LINK records and PO2 bridges, and the embedded helper gives the module's result.
The planner checks of the Amber build and the AMOEBA source find nothing to object to in the outputs, Phenix's
asks only for the restraint dictionary of the L-RNA 3' variant (0C3); for AMOEBA (OpenMM 8.3.1 and 8.6.1) the
prepared L model with its hydrogens matches amoeba2018's templates in OpenMM's template matching, and the model
check reads it as L. tleap, Phenix, Coot, Rosetta, SimRNA and RNAMake themselves
were not run.

### Base-pair annotation

`mdatk pdb annotate` (and *Annotation* in the PDB clean-up window, applied after the clean-up)
writes the base pairs of a PDB file into its header as REMARK 950 records. Pairs come from the
first model; every other line (all models, atom serials, CONECT) is copied unchanged, an earlier
annotation is replaced and a MASTER record is dropped. `mdatk pdb clean` drops the records (they name
the input's residues), so annotate after cleaning; the clean-up window does this when *Annotation* is
on. Strands are TER segments, so files with blank chain ids (Amber, cpptraj) still get a `&` between
strands:

```text
REMARK 950 MDATK BASE-PAIR ANNOTATION
REMARK 950 ENGINE barnaba 0.1.9
REMARK 950 PAIRS 20 (WATSON-CRICK 18, WOBBLE 2, OTHER 0)
REMARK 950 PAIR  A   1 G   B  24 C   WCc        Leontis-Westhof class (builtin: WCc / GUc)
REMARK 950 STACK A   1 G   A   2 C   >>         stacking (Barnaba only)
REMARK 950 CHAINS A,B                           one block per group of paired chains
REMARK 950 SEQ   GCAUGGCUAGCU&AGCUAGCCAUGC
REMARK 950 DBN   ((((((((((((&))))))))))))      Watson-Crick and wobble pairs
```

```bash
mdatk pdb annotate model.pdb -o annotated.pdb                   # Barnaba if installed, else builtin
mdatk pdb annotate model.pdb -o annotated.pdb --engine builtin --no-stacking
```

`--no-pairs`, `--no-stacking` and `--no-dotbracket` leave record types out; `-p PROJECT` logs the
step (with the Barnaba citation when it was used).

### Model checks

`mdatk pdb qc MODEL.pdb …` and the planner step *Model check (clashes · backbone · chirality)* look
for what a score, a map fit and the base pairs do not show: atoms pressed together, a chain break that
tleap would bond anyway, a loop coiled into a knot, a ribose of the wrong hand. Both run the same code
(`mdatk/modelcheck.py` on top of the PDB tools, standard library only); residues are addressed by
chain, number and insertion code, and every range is written as for the PDB tools (`A:7-12, B:25-34`,
`C` for a whole chain, `*:45-73` for every chain; in the step also `group:NAME` for a residue group).

- **Clashes**: heavy atoms closer than their van der Waals contact (Bondi radii) by at least 0.4 Å
  (`--clash-tol`), listed with the overlap. An N/O pair with a donor on either side is a hydrogen bond
  between 2.2 and 3.2 Å (`--hbond-min` / `--hbond-max`), not a clash, and closer than 2.2 Å a clash
  (no room for the hydrogen). Donors follow the base (2′-OH; A N6; G N1, N2; C N4; U N3), plus terminal
  5′/3′ hydroxyls, A N1 / C N3 of residues given with `--protonated`, waters, and the N/O atoms of
  other residues; two pure acceptors (a phosphate oxygen and O4′, say) never H-bond. A carbon one bond
  from an H-bonded atom, against its partner and no closer than the H-bond itself, is the same contact
  and is not counted either. Atoms up to three bonds apart are left out, along the bonds of the
  nucleotide templates and the O3′–P links of each TER segment, so neighbouring residues (stacking,
  sugar–base) and all chains are checked. LINK records add the bonds the polymer order does not imply
  (the PO2 phosphate of the builder's 3′–3′ and 5′–5′ chimeras): they are listed with their lengths,
  with a warning beyond `--link-fail`, and an oxygen bonded through one (the bridge's O3′ / O5′) is no
  hydroxyl donor; a record that names an atom the check leaves out, or an ion (its coordination is what
  `--ions check` measures), is not used, nor is one to a symmetry mate (its two symmetry operators
  differ: the second atom is in a copy of the model that the crystal makes), each counted in a note.
  Records after the coordinates count too, and the PDB tools keep every record in step with the residues
  they rename, renumber or re-chain (see [PDB clean-up](#pdb-clean-up)). Waters and ions are skipped
  unless asked for (`--waters`, `--ions check`: ions against their first-shell distances, so Mg²⁺–O at
  2.1 Å is coordination).
  Hydrogens are never part of it: their positions differ between programs, and a short hydrogen
  contact usually comes from the heavy atoms. The Arnott fibre helix (the builder's A-form up to 0.1.2)
  had H2′(i)…H6/H8(i+1) at 1.57–1.70 Å because its C2′(i)…C8/C6(i+1) was 3.5 Å (crystal A-RNA 3.8–3.9 Å;
  the builder's crystal-derived unit since 0.1.3 has 2.2–2.3 Å), so smaller hydrogen radii would hide a
  geometry rather than fix a threshold. The builder places H2′ from the sugar's own geometry (1.09 Å
  from C2′, within 7° of the exact tetrahedral direction from C1′, C3′ and O2′).
- **Hydrogen contacts** (`--hydrogen-check`, off by default; reported in a section and columns of their
  own, `h_atoms h_clashes h_worst_overlap h_clashscore h_radii`, and never a gate or a filter): the
  model's explicit hydrogens on MolProbity's conventions, none added. Radii from Probe (`atomprops.h`):
  for hydrogens at nuclear positions (C–H 1.09 Å, as Amber, Rosetta and the builder place them) 1.17 Å
  on carbon and 1.00 Å for a polar or aromatic (base C–H) hydrogen, for electron-cloud positions (C–H
  0.97 Å, Reduce's default for X-ray models) 1.22 and 1.05 Å, chosen from the model's median C–H
  (`--hydrogen-radii auto|nuclear|ecloud`); heavy atoms C 1.70, N 1.55, O 1.40, P 1.80 Å. An overlap
  of 0.4 Å or more is a clash; a polar hydrogen may overlap an acceptor by 0.6 Å (a hydrogen bond,
  Probe's `-HBRegular`) before the excess counts; pairs up to four bonds apart are left out; the
  clashscore is clashes per 1000 atoms. The builder's helices have none (the Arnott fibre helix of
  0.1.2 and earlier had one at every H2′(i)…H6/H8(i+1)).
- **Backbone**: O3′(i)–P(i+1) of consecutive nucleotides within each TER segment, as tleap bonds them
  (by name, whatever the distance): up to 2.0 Å a bond (`--link-max`); from 2.0 to 3.0 Å
  (`--link-fail`) a strained bond, a warning that gives the strain the first minimisation has to relax,
  E = k(r − r0)² with Amber's k (no ½): 230 kcal/mol/Å² and 1.61 Å (OS–P of parm99 / parm10.dat), about
  35 kcal/mol at 2.0 Å, 180 at 2.5 Å, 440 at 3.0 Å, or read from the force field with `--link-params`
  (a tleap input or leaprc followed through its `source` / `loadamberparams` lines, parm*.dat, frcmod;
  `--link-types OR,OS` for the CP force field, `--amberhome`) or given (`--link-k`, `--link-r0`);
  longer than 3.0 Å a break (the chain is usually in two pieces), shorter than 1.4 Å an overlap, a
  missing atom an unmeasurable link, which fail the links gate. Report columns `strained_links` and
  `link_strain` (kcal/mol, every link outside the limits); consecutive P–P outside 5.0–7.5 Å are
  reported. The bonds of LINK records (matched as the clash check matches them) are measured here too,
  so `--checks links` alone lists them and warns of one longer than `--link-fail` (`2 LINK bond(s) longer
  than 3 A (…)`: a broken junction), never a gate (JSON `links.link_bonds`).
- **Loop compaction**: end-to-end distance over contour length along C1′ for `--segments` and for the
  runs of three or more residues unpaired in every `--secstruct` file given (two registers of one
  sequence, say: a segment that is a hairpin in one and a strand in the other is left out). Below 0.20
  (`--compaction-flag`) a loop is flagged for inspection; there is no verdict: a loop is meant to turn.
- **Sugar hands** from the C4′, C3′ and C1′ geometry (never from the names, which a Rosetta silent file
  does not keep), against `--expect-l` / `--expect-d`; epimers and flat centres are named.
- **Kinks**: the virtual angle C1′(i−1)–C1′(i)–C1′(i+1) of every residue between two consecutive
  nucleotides of a TER segment (A-form 152°); below 60° (`--kink-min`) a sharp kink is flagged, except
  where one is allowed: `--kink-allow RANGES` (the flexible positions of in-line probing, say) and the
  positions of a two-column reactivity file (`--kink-reactivity FILE`: position, reactivity; tabs,
  commas or spaces; NaN skipped) that reach `--kink-reactivity-min`, numbered in
  `--kink-reactivity-chain` (default: every chain). Report columns `kinks`, `sharpest_kink`,
  `sharpest_kink_at`; a gate only with `--gate-kinks`.
- **Decoy table** (`--scores`): Rosetta score terms per decoy (columns `run`, `tag`, `pdb` relative to
  the plan root, then the terms by name), matched to the models by path, file name or tag:
  `--score-terms` copies terms into the report, `--score-limits 'linear_chainbreak<=1'` gates on them,
  `--order score` ranks by `--rank-term`.
- **Gates** (`--max-clashes`, links and hands on by default, `--gate-pp`, `--gate-kinks`, score limits;
  strained links and ungated kinks are warnings, column `warnings`, and hydrogen contacts never gate)
  and what happens to failing models: `--on-fail report` (default; all models passed on), `filter` or
  `stop` (status 1 when any fails). `filter` passes on the models that pass, up to `--pass N` of them,
  and fails only when fewer than `--min-pass M` pass (default 1: when none does; 0: never), since how
  many pass can be the finding itself. With `--pass N` the models fill N slots in order and the slots
  left over are written as empty-slot files (`REMARK 951 empty slot 4 of 5: only 3 models passed`,
  `END`, no atoms), so a plan keeps its fixed number of files
  without pretending that N models passed; the report states `M of K models passed the gates` (and how
  many slots were written empty, once they are: a filter below its minimum writes nothing). `report`
  and `stop` take `--slots N` for the same fixed number of files: the models fill the slots in order,
  the slots left over (inputs that were empty slots, a set of decoys that listed fewer than planned) are
  written as empty slots that say why (`empty slot 6 of 6: only 5 models were given`, `only 1 of 3
  inputs were models (2 empty slots)`), and more models than slots is an error.
  `--passed-out 'passed-{n:02d}.pdb'` and `--best-out` copy the models
  passed on (in input order, `--order clashes` or `--order score`; the best is an empty slot when none
  passed and `--min-pass 0`). The report is text, `--tsv` (one row per model) or `--json`, with `-o FILE`
  for the table while the text goes to the screen.
- **Empty slots downstream**: `pdbtools.is_empty_slot(path)` (and `empty_slot`, its note) tells them
  apart; the model check itself, the decoy interfaces (`mdatk decoys`, `mdatk pdb interface`), the
  register census and ensemble comparison (`mdatk ensemble`), the frame check (`mdatk frame`) and the
  map-model score (`mdatk map score`) skip them with a note, `read_pdb` refuses one by name, and an
  Amber build whose structure is one stops before any helper or tleap runs. Other steps that read one
  model (SimRNA, FARFAR2's `-s`, RNAMake, the real-space refinements, MDFF, restraint dictionaries) do
  not check: they take the first slot, which is empty only when a filter with `--min-pass 0` passed none.

```bash
mdatk pdb qc model-*.pdb --segments 'A:7-12, B:25-34, C:58-63' --expect-d A,B --expect-l C
mdatk pdb qc decoys/*.pdb --secstruct presentation.secstruct --secstruct invasion.secstruct \
    --scores decoys.tsv --score-terms score,linear_chainbreak --on-fail filter --pass 5 --order score \
    --passed-out 'passed-{n:02d}.pdb' --best-out best.pdb --tsv -o qc.tsv
mdatk pdb qc decoys/*.pdb --kink-reactivity inline.tsv --kink-reactivity-min 0.5 \
    --kink-reactivity-chain C --gate-kinks --hydrogen-check --link-params tleap.leap --tsv -o qc.tsv
```

The planner step takes the models (several, or the set *Every decoy* of a FARFAR2 step: a large dot),
optional secondary structures and an optional decoy table (the FARFAR2 models step's `scores`, or the
FARFAR2 step's *Decoy table*), and writes the report (table), the passed models and the
best one (the first passed). With *Models that fail: filter*, *Models passed on (up to)* is the number
of slots and *Fewest passing models* the minimum (1); its *Passed models* then carry a mark that the
slots may be empty, and an Amber build fed one writes the guard that stops it before tleap. In every
mode the step writes one passed file per connected model (of a set of decoys, as many as it can hold),
so the next step finds every file it was planned with: with *report* and *stop* the slots no model fills
(inputs that were empty slots, decoys the set did not list) are empty slots too. *Kinks* and
*Report hydrogen contacts* set the checks above. *Expected hands* is automatic by default: the hands
measured on the first connected model when the plan is written (when it exists then; of a set of decoys
the first it lists once its step has run), or the hand of a builder helix or of a builder chimera of one
hand ("expected hands from the builder's L chimera"; a D/L chimera has no single hand, so until its model
exists when the plan is written its hands are reported, not checked); *Ranges* takes them typed.
Its script copies MDATK's PDB tools and model checks into the step folder, so the machine that runs it
needs `python3` only, and removes the outputs of an earlier run
first, so a check that fails leaves nothing that looks finished. This replaces `model_sanity.py`,
`chirality.py` and `bbcheck.py`; `mdatk pdb clean --scheme amber --strip-5p --strip-h --drop-virtual`
replaces `to_amber.py`, and `--scheme standard` the renaming of `q_prep.py`.
`--engine dssr` runs x3dna-dssr (licensed separately, free for academic use; never bundled; `--dssr-exe`
names the executable) on a copy in a temporary folder, so its auxiliary `dssr-*` files never land next to
your files. The copy gives every nucleotide its canonical name (A C G U, DA …; L names and names DSSR does
not know are mapped from the residue or its atoms), leaves ions, water and Rosetta's virtual residues out,
and numbers the residues itself, so DSSR's answer maps back by residue index and never depends on how a
DSSR version writes its residue ids (`A.G1`, `1:A.G1`, `A.0A/45`, `A.G1^B`, atom ids `N1@A.G1`). Its
Leontis-Westhof classes are written in the same form as Barnaba's (`cWW` Watson-Crick → `WCc`, wobble →
`GUc`, `tHS` → `HSt`), stacks as `--`. The stacks are DSSR's `stacks` plus the stacking inside its
`stems`: DSSR's list of stacks leaves out the stacking within a stem, so MDATK takes it from the stem's
consecutive pairs (neighbours along each strand). Cross-strand stacking inside a stem, which DSSR
reports only in its non-pair list (`--non-pair`, not run), is not included, so `mdatk pdb interface
--engine dssr` lists no stacks between the two strands of an intermolecular stem where the builtin engine
or Barnaba may find some. DSSR, like Barnaba, does not check chirality: it classifies a D–L
pair like any other. `mdatk pdb interface` (see [Decoy interfaces](#decoy-interfaces)) lists the pairs,
stacks and base / 2′-OH to phosphate hydrogen bonds between two sides of each model, with the hand of each
partner, from the builtin engine, Barnaba or DSSR.

## Structure builder

*Structure builder* in RNAdo's header bar (or *RNAdo → Structure builder: open in RNAdo…* in the
analysis window), `mdatk build` and the planner step *Structure builder (MDATK)* make starting
structures without external programs: ideal A-form RNA and B-form DNA helices of either hand, D/L
chimeras of such helices ([below](#dl-chimeras)), base mutations and rigid-body fits into a density map.
The window has a page for each (*Ideal helix*, *Chimera*, *Mutate*, *Fit to map*): *Check* validates
the inputs of the first three without writing anything, *Write PDB* builds and writes (it asks before it
replaces an existing file that the window suggested), and the two long jobs, the junction fits of a
chimera and the density fit, run in the background with a progress bar and stop with *Cancel* (nothing
is written, and the step log records the build as cancelled).

**Ideal helices.** An A-form RNA duplex (Watson-Crick complement, or an explicit partner 5'→3' of the
same length with mismatches / G·U wobbles) or a single strand. Every nucleotide is an A-RNA repeat unit
derived from 95 Watson-Crick paired, stacked steps of 13 RNA duplex crystal structures at 0.95–1.2 Å
(`tools/derive_arna_unit.py`, data in `tools/arna_unit.json`) carrying the Arnott A-RNA fibre bases (the
`$ARNA` table of AmberTools' `dat/leap/parm/nucgen.dat`, embedded in MDATK, moved rigidly): C3'-endo sugars
(phase 13°, amplitude 44°), χ ≈ −160°, 10.8 bp per turn (twist 33.25°, rise 2.655 Å), Watson-Crick pairs
with C1'–C1' 10.63 Å and O3'–P 1.60 Å; C2′(i)…C6/C8(i+1) 3.79 / 3.91 Å and H2′(i)…H6/H8(i+1) 2.18 / 2.33 Å,
as in the crystals. Up to 0.1.2 the whole Arnott fibre monomer was used (twist 32.7°, rise 2.81 Å), whose
C6/C8 sat 0.3 Å too close to the C2′ before it. The **L** helix is the exact mirror image (left-handed, L-nucleotides) with the L names of
the chosen scheme (*Residue names* below; by default 0A/0C/0G/0U, all ATOM, no terminal variants).
Chains start with a 5'-OH unless `--phosphate5`; `--hydrogens` adds all hydrogens (heavy atoms only by
default). G·U pairs get a wobble geometry fitted to crystal G·U pairs: each nucleotide turned in its base plane
about C1', about its glycosidic bond and, whole, about its P–P line (so both O3'–P links stay): G O6–U N3 2.78 Å,
G N1–U O2 2.89 Å, U C6–O5′ 3.05 Å, no close contact in any neighbourhood (0.1.4.1 turned the bases in their plane
only, which left the U's H6 1.84 Å from its own O5′); other mismatches keep the Watson-Crick frame and colliding bases are reported. The helix axis is z, the centre
at the origin.

**B-form DNA.** `--na dna` (*Nucleic acid: DNA (B-form)* in the window and in the planner step) builds
DNA with the same options: Watson-Crick duplexes (mismatches and G·T wobbles in an explicit partner) and
single strands; the Hoogsteen and hh pairings and the pyrimidine-motif triplex below are RNA only. U is
read as T. Every nucleotide is a B-DNA unit derived from crystal structures, on NAB's B-DNA screw (10 bp
per turn: twist 36.0°, rise 3.38 Å) with the axis and dyad of the A-RNA helix. `tools/derive_bdna_unit.py`
derives it, as `tools/derive_arna_unit.py` derives the A-RNA unit:

- the data: the 182 Watson-Crick paired, stacked BI steps (S-type sugars, anti) of the 41 DNA-only crystal
  structures at 1.6 Å or better without bound ligands (`tools/bdna_unit.json` lists them; every DNA build cites
  them with the PDB);
- the unit: their mean nucleotide on the screw, regularised to their mean bond lengths, angles, backbone
  torsions and step distances, with the Arnott bases (Arnott & Hukins 1972, the `$ABDNA` table of `nucgen.dat`)
  moved rigidly onto it;
- the result: C2'-endo sugars (phase 150°), χ −108°, the BI backbone (α −48°, β 172°, γ 44°, ε −175°,
  ζ −112°), Watson-Crick pairs with C1'–C1' 10.7 Å and propeller −12°, O3'–P 1.59 Å (C3'–O3'–P 122.8°,
  P–O5'–C5' 118.7°, C2'(i)–OP2(i+1) 3.16 Å), and H1'(i)–H6/H8(i+1) 3.39 Å and H2''(i)–H6/H8(i+1) 2.21 Å, as in
  the crystals (3.48 ± 0.50 and 2.42 ± 0.45 Å). The [model check](#model-checks) finds no heavy-atom clash and
  no hydrogen contact in Watson-Crick duplexes, single strands and G·T wobbles of either hand.

The steps fit a 37.8° / 3.28 Å screw best (9.5 bp per turn, from overwound GC-rich crystal duplexes); on the
builder's 10-fold screw the unit fits them within 0.01 Å r.m.s. per atom as well and keeps every helix-level
length. Until 0.1.6 the nucleotide was the Arnott fibre monomer itself (C3'-exo, χ −98°, ε +155°, its
phosphate turned 6° to clear OP2 from the previous C2'), whose H1'(i)–H6/H8(i+1) of 2.72 Å lay below the NOE
lower bounds of B-DNA in solution.

With `--hydrogens` the 2'-deoxyribose carries H2' and H2'' as IUPAC and Amber's DNA libraries name them
(H2'' cis to O3' and to H1', 2.30 Å from it; H2' trans to O3') and thymine a staggered methyl (H71–H73
on C7). G·T pairs of an explicit partner are wobbles, turned in their base plane (as the G·U ones were before
0.1.5) kept clear of the sugars and the neighbours (G O6–T N3 2.84 Å, G N1–T O2 2.92 Å).

**Residue names.** `--scheme` (*Residue names*) names every residue for its nucleic acid and hand, with
the schemes of the [PDB clean-up](#pdb-clean-up); the records are ATOM but for the L residues of `pdb`:

| `--scheme` | D-RNA | L-RNA | D-DNA | L-DNA |
|---|---|---|---|---|
| default, `rosetta` | A C G U | 0A 0C 0G 0U | DA DC DG DT | 0DA 0DC 0DG 0DT |
| `amber` | A …; A5 / A3, one residue AN | LA …; LA5 / LA3, one residue LA5 | DA …; DA5 / DA3, DAN | LDA … (ends too: tleap maps them) |
| `ccd` | A … | 0A …; 0A5 / 0A3 | DA … | 0DA … |
| `pdb` | A … | 0A … (HETATM) | DA … | 0DA … (HETATM) |
| `standard` | A … | A … (the hand is lost) | DA … | DA … (the hand is lost) |

The Amber names are the units of AmberTools' RNA and DNA libraries and of Dudek & Trylska's
`nucleic12_LRNA.lib`; LDA … are MDATK's own names in the same pattern, since AmberTools ships no L-DNA
library: the Amber build step mirrors them from the DNA force field (see [L-DNA](#l-dna)). The CCD has no 5'/3' variants of DNA, so
*5'/3' terminal names* matter for DNA in the `amber` scheme only; 0A5 / 0A3 are no CCD entries either (a
5' end that keeps its phosphate is named after the component, 0A). 0DA, 0DC, 0DG and 0DT are the CCD's
2'-deoxy-L-ribonucleotides, and two of them spell some atoms their own way: 0DA its adenine N9A, C8A,
N7A … (H8A, H2A, HN61, HN62), 0DT its methyl carbon C5M. MDATK writes these names for every residue
named 0DA / 0DT, so that Coot and Phenix find every atom in the dictionary, and reads them back as the
standard names (N9, C8 … C7; a file that has the standard names there is read the same, with a note);
LDA … have the standard names. The PDB clean-up reads every name of the table but renames RNA only:
`mdatk pdb clean --scheme …` keeps DNA names, so the builder names DNA itself.

**Other pairings, parallel duplexes and triplexes** (RNA). `--pairing` (*Pairing* in the builder window
and in the planner step) chooses the base-pair geometry of the duplex; `wc` (the default) is the A-form
duplex above, unchanged. The Leontis-Westhof rules fix the strand orientation:

| `--pairing` | pairs (strand 1 · strand 2) | strands | Leontis-Westhof |
|---|---|---|---|
| `wc` | A·U, G·C (G·U wobble) | antiparallel | cis WC/WC |
| `hoogsteen` | A·U, G·C+ (U / C on the Hoogsteen edge of the strand-1 purine; strand 1 A / G only) | parallel | cis WC/Hoogsteen (`HWc`) |
| `hh` | A·A only (N6–N7 twice; other bases are refused) | parallel | trans Hoogsteen/Hoogsteen (`HHt`), as PDB 4JRD |

`reverse-wc` (parallel trans WC/WC) and `reverse-hoogsteen` (antiparallel trans WC/Hoogsteen) are refused for
RNA, which is not known to form them (Pallan et al. 2007; Habibian et al. 2018); the builder window greys them
out, and the command line and the planner step stop with that reason.

`--partner auto` gives the canonical partner of each strand-1 base (the complement for `hoogsteen`, A for
`hh`); a parallel partner is read 5'→3' in the same direction as strand 1 (residue *i* pairs with residue
*i*). For `hoogsteen` and the triplex strand 1 must be the purine strand: a strand-1 C or U is refused, with
its positions. `--triplex hoogsteen` (pyrimidine motif: U·A-U, C+·G-C, third strand parallel to strand 1)
adds a third strand in the major groove on the Hoogsteen edge of the strand-1 purines of a Watson-Crick
duplex; `--triplex reverse-hoogsteen` (the purine motif) is refused for RNA: it forms only when all three
strands are DNA (Semerad & Maher 1994); `--third-strand` gives its sequence 5'→3' (default `auto`: the canonical motif
bases), `--chains A,B,C` / `--start=1,1,1` its chain id and numbering (default: the next free chain id).
Mismatches of a strand-1 purine are allowed: they are placed in the frame of the reference pair and
reported, and a pair without a base-base H-bond (no N/O donor-acceptor pair within 3.5 Å) is named in a
warning. With `--hydrogens` the C+ of G·C+ Hoogsteen pairs and C+·G-C triples is N3-protonated and written
as CH, the wwPDB CCD's N3-protonated cytidine (hydrogen HN3); AmberTools' RNA libraries have no CH unit, so
the Amber build step asks for a CH library or a build without hydrogens. Without hydrogens, and in L builds
(the CCD has no L form), it is plain C with a note (protonate N3 or restrain the pair for the
simulation).

How they are built: every nucleotide is the C3'-endo / anti nucleotide of PDB 4JRD (the poly(rA) parallel
duplex; its coordinates are embedded, PDB data are CC0) carrying the Arnott base. `hh` is the 4JRD helix
itself (twist 41.8°, rise 3.79 Å; a poly(A) 10-mer has a phosphorus RMSD of 0.8 Å to 4JRD). `hoogsteen`
and the `hoogsteen` triplex take their geometry from RNA triplex crystal structures (PDB 3P22, 4PLX, 6SVS
and 7JNH: 67 stacked U·A-U / C+·G-C triples, `tools/derive_hoogsteen_geometry.py`): the mean step, the
partner poses, the base-plane angles and the sugars, fitted with closed O3'–P links, H-bonds of 2.9 Å and
no close contacts over 12 levels. They have twist ≈ 30–31°, rise 3.2–3.3 Å and base planes 3.3–3.5 Å apart
(crystals: 30.7°, 2.9–3.0 Å, 3.3 Å); uniform G·C+ / C+·G-C helices have their own fit. Levels with other
pairs (G·C+ among A·U, mismatches) are then closed by small rigid moves of each level (pairs kept, the
stacking of each step held), solved to convergence, so the model is the same on every machine (within
0.001 Å). These are **starting models to be minimised**, and the notes say how far off the
model is — O3'–P link range and gaps, link angles more than 5° off C3'–O3'–P 119.7° / O3'–P–O5' 104.0°,
heavy-atom contacts closer than 2.4 Å, the H-bond distances, base pairs without a base-base H-bond, the
mismatches and the mean backbone torsions of each strand next to the 4JRD values. Long mixed sequences
can take some seconds. The secondary-structure output of the
planner step (the dot-bracket for helix restraints) is written for Watson-Crick duplexes only (a
triplex: the third strand unpaired); the other pairings write none, since the Amber helix restraints
assume Watson-Crick H-bonds. L builds are the mirror images, as for the A-form helix.

```bash
mdatk build helix --seq AAAAAAAAAA --pairing hh -o polyA_hh.pdb          # parallel A·A, as PDB 4JRD
mdatk build helix --seq AAGAGAAGGA --pairing hoogsteen -o hoog.pdb       # parallel U·A / C+·G
mdatk build helix --seq AAGAGAAGGA --triplex hoogsteen -o triplex.pdb    # third strand UUCUCUUCCU
mdatk build helix --seq AAGAG --triplex hoogsteen --chirality L --chains A,B,T -o t_L.pdb
```

**Mutations.** `A:5G, B:20C`: the new base is superposed on the old glycosidic frame (C1', N9/N1 and the
two ring atoms bonded to it: purine N9/C4/C8 ↔ pyrimidine N1/C2/C6); sugar and backbone atoms stay as
they are, the residue keeps its name scheme, chirality and terminal variant (LG5 → LC5, 0G → 0C,
G5 → C5) and record type. A residue with hydrogens gets the new base's hydrogens in place of the old base's
(placed from the monomer's ideal geometry); a heavy-atom model stays without hydrogens.
With *compensatory* mutations (default) every mutated base that is Watson-Crick / G·U paired in the
input (builtin pair detection) gets its partner changed to the complement unless the partner is mutated
explicitly; `--wobble` keeps a G·U pair where the new base allows it. Every change is listed. A DNA
residue gets the base of the B-DNA monomer (A, C, G, T; U is read as T, and T on an RNA residue is an
error) and keeps its name pattern (DA5 → DT5, 0DA → 0DT, LDT3 → LDA3); its partner gets the DNA
complement (`--wobble`: G·T), and a partner of the other nucleic acid is left as it is, with a note.
LINK records (the junctions of a [chimera](#dl-chimeras)) follow the renamed residues.

**Rigid-body fit.** The density-map fit of `mdatk density fit` (global search: rotations × FFT
translations, then local refinement; or local refinement of the model as placed) applied to a PDB
file: only the coordinates change (ANISOU records are rotated), every other line is copied. An ideal
self-complementary duplex is two-fold symmetric, so the fit may swap its strands.

```bash
mdatk build helix --seq GGCAUCGAUGCC -o helix.pdb                      # D duplex, A/C/G/U
mdatk build helix --seq GGCAU --chirality L --scheme amber --hydrogens -o lhelix.pdb
mdatk build helix --seq GGCAU --partner AAGCU -o wobble.pdb            # G·U + A·A mismatch
mdatk build helix --seq GGACU --partner none --chains C --start 45 -o strand.pdb
mdatk build helix --seq GATCGTACGT --na dna -o bdna.pdb                # B-form DNA duplex, DA/DC/DG/DT
mdatk build helix --seq GGCAT --na dna --chirality L --scheme amber --hydrogens -o ldna.pdb  # LDG5 … LDT3
mdatk build helix --seq GGCAT --na dna --partner ATGTC -o gt.pdb       # one G·T wobble
mdatk build mutate lhelix.pdb "A:2C, B:3G" [--no-compensatory] [--wobble] -o mutant.pdb
mdatk build fit model.pdb map.mrc --resolution 4 [--search local] [--step 30] -o fitted.pdb
```

Add `-p project.mdatk.toml` to log the step (the fit logs its correlation; a helix or a chimera cites the
Arnott fibre model of each nucleic acid it holds and, for the other pairings, PDB 4JRD). The planner
step writes a short script calling `python3 -m mdatk build …` (the step's *Python*, which must be able
to import MDATK; with the default `python3`, a step written from the Linux AppImage calls the AppImage
itself). Its modes are *Ideal helix* (*Nucleic acid* RNA or DNA; *Pairing* and *Triplex* for RNA only; the reverse pairings and the purine motif greyed out),
*D/L chimera*, *Mutate bases* and *Fit into a density map*; the residue names, terminal names,
5'-phosphate and hydrogens of a helix or a chimera are on its page *Names & atoms*. A chain id that
starts with `-` is written as one word (`--chains=-,B`), so that argparse does not take it for an
option. Its inputs are the model (mutate, fit) and the map (fit), its outputs the PDB and, for a
Watson-Crick duplex of RNA or DNA, the secondary structure (DNA's T is read as U there: A·T and G·T have
the hydrogen-bond atoms of A·U and G·U that the restraint steps use; the `.secstruct` file keeps the T).
The PDB tells the steps it feeds the hand of what was built (D, L, or mixed for a chimera of both hands)
and whether it has L-RNA residues: the model check expects that hand (a mixed chimera has none, so its
hands are reported, not checked, until its model exists when the plan is written), and the refinement
steps ask for L-RNA restraint dictionaries and the Amber build generates its L-RNA library only for
L-RNA (L-DNA needs neither). The Amber build loads RNA
force fields only: DNA needs a DNA force field as well (e.g. `source leaprc.DNA.OL15` under *Leap
commands before parameter files*), and L-DNA residue units of MDATK's names LDA … (AmberTools has none,
and the generated L-RNA library has no L-DNA units either).

### D/L chimeras

`mdatk build chimera --design "…"` (the *Chimera* page of the window, the mode *D/L chimera* of the
planner step) joins ideal helices of the builder, each of its own hand and nucleic acid, through strand
1: by phosphodiesters (3'-5', 5'-3') or by a phosphate that bridges two 3' or two 5' ends (3'-3',
5'-5'). A design is one line of tokens separated by spaces, `SEGMENT LINK SEGMENT [LINK SEGMENT …]`:

- a **segment** is `HAND[-NA]:SEQUENCE[/PARTNER]`: `HAND` D or L; `NA` RNA or DNA, in either case
  (without it the segment takes `--na`, the *Default nucleic acid*, RNA unless set); `SEQUENCE` strand 1 of
  the segment 5'→3' (RNA reads T as U, DNA U as T, with a note); `PARTNER` `auto` or nothing (the
  Watson-Crick complement: an A-form RNA or B-form DNA duplex), `none` or `-` (a single strand) or the
  partner strand 5'→3' of the same length (mismatches and G·U / G·T wobbles are allowed and reported);
- a **link** is `3'-5'`, `5'-3'`, `3'-3'` or `5'-5'` (also written `3-5`, `35` or `3'5'`, typographic
  primes too). Its first end is the free end of the strand built so far: segment 1 is read 5'→3' unless
  the first link starts at 5'; after a link that ends at 3' (`3'-3'`, `5'-3'`) the next segment is read
  3'→5', so that its free end is its 5' end, and after one that ends at 5' it is read 5'→3'. A link at
  the wrong end is an error that says why and which links fit: `link 2 (5'-3') starts at a 5' end, but
  the free end of segment 2 (L-RNA:GCC, read 5'->3' after link 1 3'-5') is its 3' end: use 3'-5' or
  3'-3'`.

| design | the strand as the notes write it | chains |
|---|---|---|
| `D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC` | `5'-D-RNA(6)-p-L-RNA(6)-3'`: a D and an L duplex on one strand 1 | 3 |
| `D-DNA:GGCAT 3'-3' L-DNA:GGCAT` | `5'-D-DNA(5)-3'p3'-L-DNA(5)-5'`: two 3' ends bonded to one phosphate | 4 |
| `D:GAUC/none 5'-5' L-DNA:GATC` | `3'-D-RNA(4)-5'p5'-L-DNA(4)-3'`: an RNA single strand and an L-DNA duplex | 3 |
| `D-RNA:GGCC 3'-5' D-DNA:GGCC` | `5'-D-RNA(4)-p-D-DNA(4)-3'`: RNA and DNA of one hand | 3 |
| `D:GG 5'-3' L:CC 5'-5' D:AA` | `3'-D-RNA(2)-p-L-RNA(2)-5'p5'-D-RNA(2)-3'`: three segments | 5 |

**The junction fit.** Every segment is the builder's ideal helix (or single strand) of its nucleic acid
and hand; segment 1 stays where the builder puts it, and every next one is placed as a rigid body on the
structure built so far: O–P 1.60 Å, C–O–P 119.7° and O–P–O 104° (the targets of the builder's backbone
closure, Parkinson et al. 1996), the end pairs stacked 3.6 Å apart (a weak wish at a bridge, where the
ends meet head to head). The residue that carries the P of a phosphodiester gets its OP1 and OP2 rebuilt
from P, O3' and O5' in every step of the fit, as the builder builds a phosphate (P–OP 1.485 Å, OP1–P–OP2
119.6°, so O3'–P–OP about 108°; OP1 named by the residue's hand), so that the O3' cannot land on an OP
or invert the P. When that residue is DNA, its γ and β may turn as well, pulled back towards the B-form;
an RNA one stays rigid. A 3'-3' or 5'-5' link adds a free phosphorus bonded to both O3' (O5'), with OP1
and OP2 built the same way. Contacts are scored for the pairs four or more bonds apart through the
junction, with the segments' hydrogens whether or not they are written (so the heavy atoms do not depend
on `--hydrogens`): heavy atoms 3.2 Å from every atom already placed, 3.0 Å four or five bonds apart
(3.2 Å between two DNA residues), never closer than the model check's clash distance plus 0.1 Å (C–C
3.1, P–C 3.2 Å); hydrogens 2.1 Å from hydrogens and 2.4 Å from heavy atoms; a bridge 2.9 Å from every
atom but the two oxygens it is bonded to and their carbons. 18 turns about the axis of the previous
segment × 2 tilts (7 for a turning or bridged link) are fitted to the junction terms, and the 8 lowest in
the full cost, one per pose, are refitted with the contacts. The design and its mirror image (every hand
flipped) are both fitted, and the lower cost is written, as it is or as the exact mirror image, so a
design and its twin give exact mirror images, hydrogens included. The two fits take seconds per junction
(the examples below 2–6 s each, start-up included); the RNAdo window keeps the fits of the last 64
designs, so building one again with other names or hydrogens refits nothing. With `--phosphate5` a
partner strand's 5' end at a junction keeps a 5'-OH (its phosphate would stand in the way of the next
segment's end pair). A junction is no minimised geometry: these are **starting models to be
minimised** (`REMARK 951 RIGID-BODY JUNCTION: MINIMISE BEFORE PRODUCTION`).

**Output.** Strand 1 is split into chains at the bridges, each written 5'→3' (a segment read 3'→5' is
written 5'→3' like any chain, so consecutive residues of a chain are always O3'(i)–P(i+1) linked); the
partner strands follow in segment order. Chains are A, B, C … (`--chains`, *Chain ids*: one id per
chain), residues are numbered from 1 in each. A bridging phosphate is a residue PO2 (P, OP1, OP2;
HETATM, ATOM in the `standard` scheme) written as a TER segment of its own after the run before it, with
that run's chain id and the number after its last residue, so that FASTA and SEQRES leave it out; LINK
records give its two O–P bonds and CONECT records its four bonds. Every residue is named for its hand
and nucleic acid in the chosen scheme (the table above), with terminal variants at the free strand ends
only: the residues bonded through a junction get internal names, OP3 (`--phosphate5`) goes on free 5'
ends only, HO5' / HO3' (`--hydrogens`) on free hydroxyl ends. The model is centred on its heavy atoms; a
design too long for the PDB coordinate columns (2000 Å for a centred model) is refused before any fit.
The header names the strand, every segment and every junction (`--scheme amber`):

```text
REMARK 951 MDATK CHIMERA 5'-D-DNA(5)-3'p3'-L-DNA(5)-5'
REMARK 951 SEGMENT 1 A:1-5 D-DNA B-FORM, PARTNER C:1-5, GGCAT
REMARK 951 SEGMENT 2 B:1-5 L-DNA B-FORM, PARTNER D:1-5, GGCAT
REMARK 951 JUNCTION 1 3'-3' A:5:O3'-A:6:P-B:5:O3' (PO2): O-P 1.60/1.60 A, C3'-O3'-P 121.8/121.0, …
REMARK 951 RIGID-BODY JUNCTION: MINIMISE BEFORE PRODUCTION
LINK         O3'  DT A   5                 P   PO2 A   6     1555   1555  1.60
LINK         P   PO2 A   6                 O3' LDT B   5     1555   1555  1.60
…
TER     102       DT A   5
HETATM  103  P   PO2 A   6       4.900  -5.404  -0.305  1.00  0.00           P
…
TER     106      PO2 A   6
```

**Notes.** For every junction its bonds and angles (for a phosphodiester O3'–P–OP1 / OP2 too), the γ / β
turns of a DNA residue, how far apart the end pairs are, the closest heavy-atom contact between the
segments, that of a hydrogen (`--hydrogens`) and that of the bridging phosphate; which fit was written
(the design's own or its twin's mirror image, with both costs); the pairs, mismatches and wobbles of
every segment; the names; the turned B-DNA phosphates when there is DNA; the size. A junction of the written
model that misses its targets (an O–P bond by more than 0.05 Å, an angle by more than 10°, a
phosphodiester's end pairs more than 2.5 Å beyond the stacking, a pair more than 0.1 Å inside its
contact distance) gets a `WARNING: junction k (link) did not close: …` note with the numbers and the fit
cost: `D:GC 3'-5' L:A 3'-5' D:GC`, whose one-pair segment cannot stack, warns of end pairs 6.87 Å apart.
*Check* and the planner's checks read the design without fitting it: the strand, the pairs of every
segment, the atom count, the chain ids and the errors.

**Linked partner strands.** Without it each segment's partner strand is a chain of its own, nicked at every
junction. `--link-partners` (*Link the partner strands* on the window's *Chimera* page and in the planner
step's *D/L chimera* section; off by default) joins the partner strands too: at every junction the partner
3' end that faces it gets a phosphodiester to the other partner's 5' end, which carries P, OP1 and OP2
instead of a 5'-OH. The partners then make one continuous chain, written after strand 1, so there are two
chains in all, with no TER inside the partner chain and internal names at its junction residues (still three
characters: L-DNA LDA … everywhere, D-DNA DA5 / DA3 only at the free ends). For `D-DNA:CTGGCGTCTT 3'-5'
L-DNA:AAGACGCCAG --na dna --scheme amber`, chain A is `5'-D(CTGGCGTCTT)-p-L(AAGACGCCAG)-3'` and chain B
`5'-L(CTGGCGTCTT)-p-D(AAGACGCCAG)-3'` (B:1-20; the notes say `5'-L-DNA(10)-p-D-DNA(10)-3'`). The junction
fit closes both phosphodiesters at once: both phosphates are rebuilt, the γ / β of both P residues turn (RNA
ones too, since a rigid body cannot close two links), the contacts count through either link, and every start is
fitted with the rigid body alone and with the turns before the 8 best poses are refitted. That takes a few times
longer than without the option (20–40 s for the design and its twin in the examples here). For the example
both links come out at O3'–P 1.61 Å, C3'–O3'–P 121.0°, O3'–P–O5' 103.6° and P–O5'–C5' 115.9° (as in the builder's B-DNA), with the
closest heavy-atom contact between the segments 3.10 Å. A D/L RNA junction stacks as without the option
(`D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC`: end pairs 4.59 Å apart). A D/L B-DNA junction cannot stack with both
backbones closed, because the L pair's backbones run on the other side of the pair: its halves stay coaxial
but the end pairs are about 6.4–7.5 Å apart (a rise of about 5.2 Å and an offset of about 4 Å), and the
closure warning names this. Minimise before use. The notes and the header give the partners' phosphodiester
too (`REMARK 951 JUNCTION 1 3'-5' B:10:O3'-B:11:P: … , PARTNER STRANDS`). A bridging link (3'-3', 5'-5')
or a single-strand segment cannot be linked: it is an error of the design check (the planner shows it on
the option) and of the build. With linked partners of one nucleic acid, the planner step also writes the
duplex pairs of strand 1 and the partner chain to its *Secondary structure* port (e.g. for helix restraints).

**Amber.** tleap has no unit for PO2 and does not read LINK records. With `--scheme amber` the notes say
what it needs: a PO2 unit (P, OP1, OP2; MDATK writes none) loaded before `loadpdb`, and after it the
`bond` commands for the LINK atoms, written for a unit `m = loadpdb …` with the residues numbered as
tleap numbers them, in file order across the chains (`bond m.6.P m.5.O3' (A:6 P - A:5 O3'); bond
m.6.P m.11.O3' (A:6 P - B:5 O3')` for the example above). The residues bonded to a 5'-5' bridge have
internal names but no phosphate of their own, so their units must not add one (tleap adds the atoms a
unit has and the file lacks), and L-DNA needs units of MDATK's names LDA … (AmberTools has no L-DNA
library). The bond commands follow tleap's syntax and were not run with tleap here. The Amber build
step does not handle a bridge for you: its PDB preparation keeps no LINK records. It keeps the PO2
itself (*Remove 5′-terminal phosphates* removes the 5'-phosphates of nucleotides only), so tleap stops
at a PO2 it has no unit for instead of building the two strands unconnected; list a PO2 unit under
*Extra residue libraries* and put the bond commands, for the unit `mol`, under *Leap commands after
loadpdb* (not tried with tleap either).

The [model check](#model-checks) bonds the LINK records, so the 1.6 Å bonds of a bridge are no clashes,
and the [PDB tools](#pdb-clean-up) keep the records in step with the residues when they rename,
renumber or re-chain them, and name LINK-bonded chain ends as the builder does (`mdatk pdb clean`
strips the CONECT records by default; the LINK records stay). The window's *Chimera* page has the design
(its tooltip gives the grammar and three of the examples), the default nucleic acid, the chain ids, the
names and atoms, and an output named after the design next to the project file
(`chimera_D-RNA6_p_L-RNA6_c1e9cc.pdb`, `chimera_D-DNA5_3p3_L-DNA5_882f20.pdb`: the segments, the links
and six hex digits of the design, so that two designs of one layout get two files; `…_linked_<digits>.pdb`
with the partner strands linked) until you choose your own. *Check* reports wrong chain ids as the command line and the planner step do, and the step-log
entry is the command line's (`build chimera`, *Chimera* and the strand, the notes, the citations), its
summary led by the design and the options (`Design: D:GC 3'-3' L:GC (default nucleic acid RNA; chains
P,Q,R,S; residue names amber)`). The planner step's mode has no inputs and writes the PDB only (a
secondary structure only with linked partner strands of one nucleic acid); its *Chain ids* are checked
against the chains the design writes.

```bash
mdatk build chimera --design "D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC" -o dl_rna.pdb
mdatk build chimera --design "D-DNA:GGCAT 3'-3' L-DNA:GGCAT" --scheme amber -o dl_dna_33.pdb
mdatk build chimera --design "D:GAUC/none 5'-5' L-DNA:GATC" --hydrogens --chains P,Q,R -o mixed.pdb
mdatk build chimera --na dna --design "D:GGCAT 3'-5' L:ATGCC" -o dna_35.pdb   # the segments are DNA
mdatk build chimera --na dna --design "D:CTGGCGTCTT 3'-5' L:AAGACGCCAG" --link-partners --scheme amber -o dl_duplex.pdb
```

### Single nucleotides of the other hand

A chimera's segments are whole duplexes of one hand, so a lone L nucleotide paired with a D partner, as in
DL7 (d(GCG-(L)TGCG)·d(CGCACGC), Blommers et al. 1994), can't be built from them. The ideal helix can:
`(L)` in front of a base in the sequence puts an L nucleotide in a D helix, and `(D)` puts a D nucleotide
in an L helix (`mdatk build helix --seq 'GCG(L)TGCG'`, the *Helix* page of the window, the planner step's
*Ideal helix*). Marks go in strand 1 or in an explicit partner, in Watson-Crick duplexes and single
strands of RNA or DNA. Nucleotides that are not marked are built exactly as before
(`mdatk/handswap.py`).

The helix is built as usual. Each marked nucleotide is replaced by a mirrored monomer of that base, with
its base and C1' laid exactly on the base it replaces. A base is planar, so its mirror image lies on it,
and the base pair stays as built. DNA gets the builder's own B-form monomer; RNA gets the nucleotide of a
crystal structure (below). Its two phosphodiesters are then closed in two stages:

1. A rigid fit adjusts χ, the γ/β of the nucleotide and of the next one, a crankshaft of each
   phosphate, and a small move of the whole nucleotide, against the builder's backbone targets
   (O3'-P 1.60 Å, C3'-O3'-P 119.7°, O3'-P-O5' 104°, P-O5'-C5' 119.6°) and its contact distances.
2. A relaxation then frees the sugar-phosphate backbone of that nucleotide and of two neighbours on each
   side, atom by atom. It is held to the bond lengths and angles of the ideal helix, with every centre
   keeping its hand (the sugar's chirality, and which atom is H2'/H2'', H5'/H5'' and OP1/OP2) and each ε
   and ζ at the helix's value (ε trans, ζ gauche(−); mirrored for the new nucleotide), so α takes up the
   junction. Bases do not move.

The note and REMARK 951 give each junction's geometry, χ, how far the base moved and the closest
contact. A junction that does not close is a WARNING, and any leftover angle strain is flagged like any
other strained link. The model is a starting model: minimise it before production.

**RNA** follows the one crystal structure of an RNA duplex with an L nucleotide inside, PDB 36LL (1.35 Å, an
L-uridine; [Essex et al. 2026](https://doi.org/10.1021/jacs.6c14723)). Its L sugar is C2'-endo and anti, not
the A-form's C3'-endo, and pairs Watson-Crick. α is trans on the way into it; on the way out ε is +83°, ζ
trans, α gauche(+) and the next γ trans. The builder uses that sugar and backbone for all four bases and holds
the junction to those torsions. For 36LL's own sequence the model has:

- the L-U·A pair at N3–N1 2.84 Å (crystal 2.75 Å);
- every backbone torsion of the two junctions within 11° of the crystal's;
- the trinucleotide around the L residue 0.5 Å r.m.s. from the crystal's.

All 64 combinations of L base and neighbours close with their pairs intact (H-bonds up to 3.2 Å). There is no
structure of two L nucleotides in a row in RNA: the step between them closes strained, with a WARNING.

**DNA**: DL7 comes out with:

- hands DDDLDDDDDDDDDD;
- both junctions at C3'-O3'-P 122–124°;
- α trans and ζ gauche(−) at P4 and P5, and ε trans throughout: the state Blommers et al. read from the
  ³¹P shifts (the published model of Bao, Xu & Huang 2026, minimised with the force field, has α and ζ
  both trans at P4);
- t4 χ 160°, inside the NMR range of 150–183° (the published model: 143°).

Against the NMR data it scores 60.9 % of the NOEs within bounds and 37 of 41 non-NOEs silent, against
52.2 % and 37 for the published model ([DL7 validation](docs/VALIDATION_DL7.md)).

```bash
mdatk build helix --seq 'GCG(L)TGCG' --na dna --hydrogens --scheme amber --start 1,8 -o dl7.pdb
mdatk build helix --seq GCGTGCG --partner 'CGC(L)ACGC' --na dna -o dl7_partner.pdb   # the mark in the partner
mdatk build helix --seq 'GGC(D)AUCC' --chirality L --hydrogens -o l_rna_d_site.pdb   # a D nucleotide in L-RNA
```

## Restraint dictionaries, real-space refinement and MDFF

MDATK writes the scripts; acedrg, Phenix and Coot run on your machine. These command lines were
written from the programs' documentation and checked with stand-in executables only (none of the three
is installed where MDATK was tested), so check the first run - every version-dependent detail sits in
one table at the top of `mdatk/workflows/dictstep.py` and `mdatk/workflows/refine.py`.

### Restraint dictionaries for L-RNA (Coot / Phenix)

Coot and Phenix need an mmCIF restraint dictionary for every residue name they do not know, with atom names
identical to the model's. The CCD has the L-ribonucleotides 0A, 0C, 0G and 0U, but not the terminal variants
0A5/0A3, 0C5/0C3, 0G5/0G3 and 0U5/0U3 that `mdatk pdb clean --scheme ccd` writes at L-RNA chain ends.
acedrg (CCP4) and phenix.elbow (Phenix) build restraints from a SMILES string but invent their own atom names;
MDATK supplies the SMILES and renames the result:

- `mdatk dict list` - the twelve codes with the isomeric SMILES given to the programs (all four sugar centres
  L; `--json` for scripts). `mdatk dict smiles 0G5` prints one.
- `mdatk dict finish work_0G5/ --code 0G5 -o 0G5.cif` - finds the dictionary acedrg / eLBOW wrote (a file,
  a folder or a glob), maps every atom to the CCD names by graph matching (element + bonds; hydrogens by
  their heavy atom: H5'/H5'', H61/H62 ... from the generated coordinates), checks the sugar chirality and sets
  `_chem_comp.id`, name and `group` (`RNA` by default so the residue is linked into the chain;
  `--group non-polymer` for a free ligand). `--project` records the step in the project log.
- `mdatk dict pubchem CID` - the only command that uses the network: fetches the isomeric SMILES of a PubChem
  compound and reports which code it matches (wrong stereochemistry or compound is refused).
- Planner step **Restraint dictionaries · acedrg / eLBOW** (Refinement): program acedrg or phenix.elbow
  (Phenix 1.21 / 2.x, sourcing `phenix_env.sh`; or a CCP4 setup script), the codes (by default the 5'/3'
  variants the connected model needs - detected from the sugar geometry, so Amber or cpptraj names work - or
  all eight), custom `code = SMILES` lines and, off by default, "Fetch SMILES from PubChem when writing
  (network)" with `code = CID` lines. The step writes one `.smi` file per code, runs the program in
  `work_<code>/`, then a copy of `dictionaries.py` (`python3 ..._dictionaries_....py finish ...`) writes
  `<project>_<step>_<code>_<time>.cif`; the output port carries these dictionaries.

Conventions: `<code>5` = no 5'-phosphate, HO5' on O5' (a 5' end that keeps its phosphate is named
after the CCD component itself, `0G` etc., by `mdatk pdb clean --scheme ccd`, so it needs no extra
dictionary); `<code>3` = P, OP1, OP2 without the leaving OP3 and a
free 3'-OH (generated from the 5'-monophosphate; `finish` deletes OP3 and every restraint that uses it); the
parents keep OP3 and HO3' as leaving atoms of the polymer link, as in the CCD.

Note on the CCD files of 0A/0C/0G/0U (monomer-library form): their SMILES / InChI descriptors and ideal
coordinates describe the **D** enantiomer (CIP R,R,S,R at C1'/C2'/C3'/C4'; InChI .../m1/s1 like natural AMP);
only their `_chem_comp_chir` restraints are L. Do not feed those descriptors to acedrg / eLBOW - MDATK's table
has L SMILES (S,S,R,S). `mdatk dict finish` on such a file warns about the D coordinates.

### Real-space refinement (Phenix / Coot)

Two planner steps (category *Refinement*) refine a model against a cryo-EM map (MRC / CCP4). Both take the
model (PDB), the map and, optionally, restraint dictionaries (mmCIF, e.g. from the *Restraint dictionaries*
step) and produce the refined model (PDB) and a log. MDATK only writes the scripts; Phenix and Coot are not
run when the files are written.

**Phenix · real-space refinement** (`phenix-rsr`) writes a script running `phenix.real_space_refine` from
Phenix 1.21 or 2.x (the script sources `phenix_env.sh` of the installation folder you give, or uses the
conda / module lines of *Environment*): resolution (required), macro cycles, the run strategy as check
boxes (global minimisation, rigid body, local grid search, morphing, simulated annealing, ADP), nproc, an
optional random seed, the output prefix and extra parameters appended verbatim. *Nucleic-acid
secondary-structure restraints* switch on Phenix's automatic base-pair / stacking search. *Explicit base
pairs* are written to a parameter file (`…_basepairs_….eff`) from a connected or typed dot-bracket
(positions mapped to the nucleotides of the model in file order, or numbered continuously / per chain when
the model does not exist yet) or from the REMARK 950 annotation of the model (`mdatk pdb annotate`;
Watson-Crick and G·U pairs, optionally the STACK records as stacking restraints). Phenix names its output
`<prefix>_real_space_refined_NNN.pdb`; the script copies the newest one to the step's own
`…_refined_….pdb` (and the mmCIF to `…_refined_….cif`).

**Coot · real-space refinement (batch)** (`coot-rsr`) runs Coot 0.9 or 1.x without graphics
(`coot --no-graphics [--no-guano] --script …py`). The generated Python script works in both Coot
generations: every Coot function is looked up by name (the `coot` module first, then the global functions
of 0.9), and it is Python 2.7 compatible. Each chain - or only the residue ranges you give, e.g.
`A:1-20, B` - is refined in overlapping windows of N residues (`refine_zone` + accept), for a number of
cycles, with Coot's default map weight, `auto_weight_for_refinement` or a fixed `set_matrix` weight, and
optional torsion restraints. When the model exists while the files are written the windows are listed in
the script; otherwise the script finds the chains and residues in the model when it runs. To refine
interactively, open the model and map in Coot yourself.

Checks: a missing model / map / resolution, a resolution outside 1–20 Å, map files that do not exist,
L-RNA 5'/3' variants (0A5, 0G3 …) without restraint dictionaries (the CCD defines only 0A/0C/0G/0U),
dictionaries that miss a code of the model, Amber-style names (LA/LA5, A5/A3) and L sugars with D names
(cpptraj output) that Phenix and Coot would not recognise or would restrain as D - convert those with
`mdatk pdb clean --scheme ccd` first. L-DNA needs no dictionaries: 0DA, 0DC, 0DG and 0DT are CCD
entries without 5'/3' variants (an info line says so). DNA names the CCD lacks (DA5 / DA3, LDA …) and
L-DNA sugars with D-DNA names get a warning of their own, with a fix that works: rename them to DA, DC,
DG, DT (L-DNA: 0DA, 0DC, 0DG, 0DT), since `mdatk pdb clean` renames RNA only, or build them with
*Residue names: CCD for Coot / Phenix* (`--scheme ccd`). Before the model exists, the builder's port
data say whether it will have L-RNA: only then are the dictionaries asked for ("the model is L-RNA",
"the model has L-RNA residues (a D/L chimera)").

```bash
mdatk workflow generate phenix-rsr -i model=model_ccd.pdb -i map=emd_1234.map \
    -i dictionaries="0G5.cif;0C3.cif" --set resolution=3.4 --set phenix_version=1.21 \
    --set run_simulated_annealing=true -o refine
mdatk workflow generate coot-rsr -i model=model_ccd.pdb -i map=emd_1234.map --set coot_version=0.9 \
    --set residues="A:1-40" --set zone_size=8 -o refine
```

### MDFF with NAMD on the Amber topology (`namd-mdff`)

**NAMD · MDFF (Amber topology)** (category *Refinement*) fits the Amber system into a density map by
molecular dynamics flexible fitting (MDFF; Trabuco et al. 2008) in NAMD. NAMD reads the parm7 of the
*Amber build* natively (`amber on`, `parmfile`, `ambercoor`), so nothing is converted or
re-parameterised. Everything the build put into the topology is used exactly as built:

- the OL3 + CP and L-RNA atom types (LD / LE / LH ...) and the L-RNA dihedrals;
- every off-diagonal Lennard-Jones pair of the parm7 table: NBfix19, 0BPh, the microMg / nanoMg
  Mg²⁺ pair terms and the `addLJType` splits;
- the HMR masses.

A CHARMM PSF conversion would lose exactly these terms, so MDATK does not offer one.

**Inputs and output.**

- **Topology and coordinates:** the topology and coordinates of the Amber build, or a restart of
  *Amber · MD stages*. NetCDF restarts are converted with cpptraj; vacuum runs take the dry PDB. A
  PDB of a solvated system must be in the topology's atom order and carry the box (CRYST1; the
  angles are taken from the topology, so a truncated octahedron keeps its exact 109.4712°).
- **Map:** the density map (MRC / CCP4, or an OpenDX density).
- **Map-frame model:** the PDB that was fitted into the map, usually the input of the Amber build.
- **Secondary structure** (optional), for the dihedral and base-pair restraints.
- **Output:** the fitted model, solute only, in the map's frame, ready for *Phenix* / *Coot*
  real-space refinement. It keeps the chains and residue numbers of the map-frame model (without
  one, every strand gets its own chain), with TER between strands, so renaming tools such as
  `mdatk pdb clean --scheme ccd` find every strand end. With *Outputs for a continuation step* also
  the final coordinates of the whole system and the topology, for a second NAMD MDFF step (see
  *Continuing a fit* below).

Drop the step after an existing *Amber build* (or MD) step. It adds new files only; the steps
already in the plan and their files do not change.

**What the script does.**

1. **Start coordinates** (`…_start_….rst7`): NetCDF restarts are converted with cpptraj.
2. **Preparation** (`…_mdff_….py prep`, standard-library Python):
   - **Checks, before anything runs:**
     - 12-6-4 C4 terms (NAMD cannot apply them; use 12-6, microMg or nanoMg for NAMD);
     - per-dihedral 1-4 scaling different from 1.2 / 2.0;
     - a polarisable topology;
     - box, four-site water and time step that do not fit the topology (4 fs needs HMR);
     - bonds longer than 3 Å: strands a PDB numbered as one chain, which tleap joined.
   - **Map frame:** tleap moves (and may rotate) the solute when it solvates it. The script
     superposes the coordinates on the map-frame model and moves the potential with them; a
     rotation is resampled on a grid twice as fine as the map. It stops if less than 30 % of the
     coupled RNA atoms lie on density above the map's mean + 1σ (read from the map itself, whatever the
     threshold), which catches a missing or wrong frame.
   - **MDFF potential** (`…_potential_….dx`): V = (ρmax − max(ρ, threshold)) / (ρmax − threshold),
     Equation 3 of Trabuco et al. (2008) and the formula of VMD's `mdff griddx`. The paper sets the
     threshold at the minimum between the solvent and biomolecule peaks of the density histogram, or at
     the map's average when they are not resolved; the default is 0, as in `mdff griddx`. It is cropped to
     the RNA plus a margin and must fit into the periodic cell the way NAMD checks it: padded by one
     voxel and wrapped about its centre, no corner may reach half a cell vector. A truncated
     octahedron, the Amber build's default box, takes a grid only about half as wide as the box, so
     the usual 8 Å margin rarely fits; the *amber-mdff* template therefore builds a rectangular box.
     The script stops with an explanation before NAMD would.
   - **Coupling** (`…_coupling_….pdb`, as VMD's `mdff gridpdb`: occupancy 1 couples an atom, beta is its
     mass): the RNA heavy atoms by default, weighted by standard masses, so HMR does not change the map
     forces. *Couple ions too* adds the ions that start within the margin around the RNA; the
     counterions spread through the box are left alone.
   - **Restraints** (below) and the periodic cell (`…_cell_….xsc`, triclinic boxes included).
3. **Energy comparison** (on by default). sander and NAMD evaluate the start coordinates once, with
   the same cutoff, no rigid bonds, no long-range LJ correction and no map or restraints. The terms
   must agree:
   - bonds, angles and torsions within 0.01 %;
   - van der Waals within 0.1 %; this term holds every off-diagonal pair;
   - electrostatics within 0.2 %. In vacuum both programs sum plain Coulomb terms without a cutoff
     (NAMD with `switching off` and a 999 Å cutoff, sander with `cut=999`).

   On a mismatch nothing is fitted. This is how the step proves, for each topology, that NAMD kept
   the force field.
4. **Stages.** Each stage is a NAMD run, or several segments, restarting from the previous one:
   - minimisation at ξ = 0.3;
   - MD with the map coupling ξ ramped 0.05 → 0.3 over five segments;
   - MDFF at ξ = 0.3 (the default of VMD's `mdff setup`);
   - a final minimisation with strong coupling (ξ = 10).

   ξ is in kcal/mol per amu: each atom feels ξ × its mass × the potential gradient. A ramp needs at
   least two segments. Stage names must differ from each other and from the step's own files
   (`energy`, `prep`, `cell` ...).

   When the script is run again, finished runs are skipped as long as their inputs (topology, start
   coordinates, potential, coupling and restraint files) and the stage files up to them are unchanged.
   A change reruns that stage and every stage after it. The date line that tleap and ParmEd write into
   a topology does not count. A rebuild of a solvated system still restarts the fit: tleap places the
   ions anew at random (`addIonsRand`), which gives new start coordinates. To keep finished runs, run
   only the MDFF step (*Run selected steps*, or its own script), not the whole plan.
5. **Final model** (`…_mdff_….py final`): NAMD's last coordinates, back in the map's frame.

**Amber settings in NAMD.**

- Always: `exclude scaled1-4`, `1-4scaling 0.833333`, `scnb 2.0`, `readexclusions yes`,
  `switching off`, `cutoff` 10 Å (as MDATK's Amber MD), `rigidBonds all` with SETTLE.
- Time step: 4 fs when the topology has HMR masses, else 2 fs.
- Solvated runs (the default): PME and `LJcorrection on` in the build's periodic box, NVT with a
  Langevin thermostat. The map is fixed in space, so the box must not change.
- Vacuum runs: the dry topology, optionally with NAMD's GBIS implicit solvent.
- Four-site waters (OPC, TIP4P-Ew, TIP4P-D, TIP4P/2005) get `watermodel tip4`. For a topology chosen
  as a file, the step reads the extra points (and HMR masses) from the parm7. MDATK has not verified
  NAMD's handling of Amber extra points, so the planner warns: trust such a run only when the energy
  comparison passes.

**L-RNA-safe restraints.** VMD's stereochemistry plugins (`chirality`, `cispeptide`, `ssrestraints`,
whose restraint files `mdff setup -extrab` and the MDFF GUI add to a run) validate against D-nucleotide
libraries. On an
L-RNA they push every L sugar towards the inverted centre, and the model still looks fine
afterwards: the error would be silent. **Do not use them on these systems.** The step never calls
VMD and writes its own restraints:

- **Chirality** (`…_chirality_….txt`, NAMD `extraBonds`): one harmonic improper per ribose centre
  (C1′ O4′ N C2′, C2′ C1′ O2′ C3′, C3′ C2′ O3′ C4′, C4′ C3′ O4′ C5′), default
  200 kcal/mol/rad². N is the base atom bonded to C1′: N9 or N1, or C5 for C-nucleosides such as
  pseudouridine.
  - The targets come from the C3'-endo Arnott A-RNA fibre nucleotide (MDATK's Watson-Crick helix
    nucleotide up to 0.1.2):
    −35.0°, +40.0°, +38.3° and +33.3° for D residues, and the mirror image (opposite signs) for L
    residues.
  - Each residue's hand comes from its name (LA/LC/LG/LU and terminal forms, CCD 0A…) and must
    agree with its coordinates. Some L-RNA libraries write D names (G5, C3 …) into their units; the
    Amber build's *L names in the topology* (Automatic with own L-RNA files, see [L names in the
    topology](#l-labels)) gives such residues MDATK's L names, and the step then needs nothing more (the
    planner says so). For a topology built otherwise, list the L residues under *L residues* (topology
    numbers, e.g. `45-73`); the planner suggests both when the names and the geometry disagree. Every
    other nucleotide is then D, and the geometry must still agree with the declaration. A residue
    named D whose sugar is L, or the reverse, stops the run. So does any clearly defined sugar centre
    of the other hand, even in a residue whose overall geometry is ambiguous: its restraint would
    invert it. The planner reports these as soon as the files exist (for a NetCDF restart, the
    script does once it has converted the restart).
- **Secondary-structure dihedrals** (`…_ssdihedrals_….txt`, NAMD `extraBonds`), the RNA restraints
  of the MDFF paper (Trabuco et al. 2008).
  - α, β, γ, δ, ε, ζ and χ of every base-paired residue in the secondary structure are held at their
    starting values, k = 200 kcal/mol/rad².
  - The targets are measured on the model itself, so an L residue keeps its own mirror-image values.
  - α, ε and ζ reach into a neighbour only when it is bonded, never across a chain break.
  - The paper's authors discourage softening these restraints: they are what prevents overfitting.
  - The paper also restrains two inter-base distances per pair and stacked residues. MDATK uses the
    flat-bottom hydrogen-bond walls below for the pairs and does not restrain stacking.
- **Base pairs** (`…_basepairs_….txt`, NAMD `extraBonds` `wall`): the hydrogen-bond atom pairs of
  *Amber · helix restraints* from the connected or typed secondary structure.
  - Each distance is flat between 2.7 and 3.2 Å, with U = k (d − wall)² outside, k = 10 kcal/mol/Å²:
    the form of Amber's restraints (rk2 / rk3). The lower wall must be at least 0.1 Å: NAMD reads a
    lower wall of 0 as a bond of zero length.
  - Unlike Amber's restraints, the walls stay harmonic far from the window; they have no linear
    part.
- **Positional** (`…_posres_….pdb`, NAMD `constraints`): the RNA backbone or all heavy atoms,
  restrained to the start coordinates, in stages that ask for it. *Positional restraints on residues*
  limits them to some residues: topology residue numbers (`16-17`) or chains and numbers as in the
  fitted model, i.e. those of the map-frame model (`A:16-17, B:3`). Every other atom gets B = 0 in the
  restraint PDB. Empty (the default) holds every RNA residue, as before. A range that names no residue,
  or a selection without a single atom to hold, is an error in the planner (as soon as the topology,
  or for chains the coordinates, exist) and in the script, never a run that holds nothing or
  everything.
- **Extra distance restraints** (`…_extrabonds_….txt`, NAMD `extraBonds` `wall`; page *Extra distance
  restraints*, `[[extra_bonds]]` in the project file): walls of your own between two atoms, e.g. across
  a chain break that the map does not cover, which the fit would otherwise open with nothing objecting.
  Each has a name, two atoms as `residue:atom` (topology number, `16:O3'`) or `chain:residue:atom` (as in
  the fitted model, `A:16:O3'`), the flat bottom (default 1.4–1.8 Å, a covalent O3′–P distance) and k
  (default 20 kcal/mol/Å²). The script resolves the atoms on the topology as it does the base pairs, and
  stops if one does not exist; it notes a starting distance outside the window. Stages apply them unless
  their *Extra distance restraints* box is unticked. The planner checks the syntax, that the lower wall
  is not above the upper one and, once the files exist, that the atoms do.

```toml
[[workflow.nodes.settings.extra_bonds]]
name = "junction"
atom1 = "16:O3'"
atom2 = "17:P"
lower = 1.4
upper = 1.8
k = 20.0
```

All restraint files are NAMD `extraBonds` files (comments on lines of their own, 0-based atoms) plus
the positional-restraint PDB. Every restraint a fit applies is a setting of the step: `mdatk workflow
check` lists the extra walls and the positional residues (with the stages that apply them), the plan
summary (`…_00_plan_….md`) has them under *Restraints of the plan*, the planner box mentions them, and a
change reruns the stages. Nothing needs editing in a generated script after `workflow write`.

**Continuing a fit (two-part protocols).** *Outputs for a continuation step* (Engine page; connecting
either output turns it on) makes the step also write NAMD's last coordinates of every atom, solvent
included, as an Amber rst7 in the simulation frame with the box (`…_fitted-system_….rst7`, output
*Final coordinates, whole system*), and pass its topology on (output *Topology (passed on)*). A second
NAMD MDFF step connected to them continues the fit, with restraints of its own:

- *restart* → its *Coordinates*, *topology* → its *Topology*: the same topology file, so the atom order
  and the solvent numbering match (a rebuilt topology would number the solvent anew; the planner reports
  coordinates connected with another topology as an error);
- *fitted* → its *Map-frame model*: the first part's fitted model is in the map's frame, so the second
  part recovers the frame from it (RMSD ≈ 0); the planner warns without it, or with another model;
- the map, and the secondary structure if used.

Positional restraints of the second part hold the atoms where the first part left them. Each part keeps
its own stages, checks and energy comparison (the second part starts with fresh velocities). Every setting is stored with the project, and the step cites NAMD, MDFF,
CPPTRAJ (it converts NetCDF restarts) and AmberTools (for the energy comparison).

**What NAMD does with an Amber topology.** These settings were checked against the NAMD 3.0 user's guide
(section 3.3, AMBER file and force field support; grid forces; extra bonded terms; GPU-resident features)
and the NAMD 2.14 guide and source code.

- NAMD copies the parm7 Lennard-Jones A/B table pair by pair. Every off-diagonal pair is kept, and 1-4
  pairs are divided by `scnb`.
- NAMD silently ignores 12-6-4 C4 terms and per-dihedral 1-4 scaling factors, which is why the step
  refuses topologies that have them.
- The box is never read from the parm7 or coordinates; the step writes it as an `.xsc` file.
- NAMD finds waters (for SETTLE) by an oxygen of 14–18 amu. A mass-repartitioned water would not be
  rigid, so the step stops if it finds one; repartition the solute only (ParmEd's default).
- NAMD 3.0 has a new parm7 reader (`oldParmReader` selects the old one). The energy comparison checks
  each topology with the NAMD that will run it.
- `1-4scaling` is written as in the guide's own examples; NAMD 3.0 also calls it `oneFourScaling`. The
  old name is deprecated only for NAMD's Python interface.
- The runs use NAMD's classic mode. The 3.0 guide's table of GPU-resident features lists neither grid
  forces nor extra bonded terms, so the GPU-resident mode (`CUDASOAintegrate`) would not run MDFF.

**Limits.**

- 12-6-4 topologies cannot be used; per-dihedral 1-4 scaling is refused.
- Four-site water is unverified, as described above.
- NPT is not offered.
- The potential must fit into the periodic cell as NAMD checks it (see above): use a rectangular box,
  a larger buffer or a smaller margin.
- If NAMD ever disagrees with sander on a topology (energy comparison), the fallback would be a
  conversion that keeps the Lennard-Jones pair table. ParmEd's `chamber` / CHARMM writers do not
  do that, so MDATK does not generate one; ask before planning around it.

`examples/namd_mdff/` holds a small D + L test case: the model, a simulated map, a project, the
generated step files and the files the preparation writes. Its stand-in topology carries names and
masses only and is not a force field (see its README).

```bash
mdatk workflow generate namd-mdff -i topology=sys.parm7 -i coordinates=sys.rst7 -i map=emd_1234.map \
    -i model=fitted_model.pdb --set sequence="GGGCAC GUGCCC" --set dotbracket="(((((( ))))))" -o mdff
```

## Decoy ensembles, map-model scores and statistics

Four planner steps (and their commands) look at many models at once: which pairing each decoy formed and
under which input, how two ensembles differ, how well each residue fits a map, and which re-fitted body
earned its move. The library is `mdatk/ensemble.py` (NumPy), `mdatk/ensemble_stats.py` (standard library
only) and `mdatk/mapscore.py`; the steps write a short script calling `python3 -m mdatk …`, like the
structure builder, so MDATK must be installed where they run.

**Residues and ranges.** Residues are keyed by chain, number and insertion code throughout (read with
`mdatk.pdbtools`: first model, first alternate location), so two chains numbered from 1 never merge.
Ranges are chain-qualified as elsewhere in MDATK (`A:1-16,B:17-44`, `C` for a whole chain); in the steps
they may also name a project residue group (`group:Aptamer`; its unqualified numbers mean any chain).

**Registers** are named sets of defining base pairs, `pres=B:22-B:37, B:23-B:36, B:24-B:35`. A pair is
*formed* when its Watson-Crick N1/N3 distance (purine N1, pyrimidine N3) is below 3.5 Å, and *in register*
(approached) when it is formed or its N1-N3 is below 6 Å with C1'-C1' between 8 and 13 Å: textbook pair
geometry whose bases have not closed yet, which refinement or a short MD would close. Bases come from the
residue name (any MDATK scheme: A, 0A, LA5 …), else from one diagnostic atom (O6 G, N6 A, N4 C, O4 U),
which also reads names such as `0` or `LG0`.

**Numbering.** The registers and ranges are written in the numbering of a reference construct. With a
reference sequence (typed, a FASTA file, or the plan's FARFAR2 sequence), each chain of a decoy is located in
it by its sequence (gaps in its numbering become wildcards), so per-chain, shifted or renumbered decoys
still match; the bases of the defining residues are checked in every decoy, and a decoy that does not match
is reported, not counted. Explicit per-chain offsets (`B:-367,C:44`) do the same by hand. A plain sequence
leaves the chain ids open (the decoys keep theirs); FASTA records with Rosetta's tags (`>x A:1-16`) and
`A:GGGC` prefixes give them.

**Register census** (`register-census`, `mdatk ensemble census`). Counts, per group of decoys, how many
formed and approached each register (and every combination), the pairs per decoy, score deciles, the
scores of the decoys forming exactly one register (Mann-Whitney between registers) and, optionally, the
L-handed riboses per decoy. A group is a folder (or the folder `--group-depth` levels up); in the planner
each connection of decoys from another step is its own group. Its **build condition** is read, per
register, from the log of an rna_denovo run beside the decoys or in the given log folders (`core.init:
command:`; the logs of other programs, such as the `extract_pdbs` logs beside extracted decoys, are not a
build's), with `@flags` files expanded, relative paths tried from the log's folder and the run folders below
it: the
secondary structure it names (`-secstruct_file`, `-secstruct`; none given: all unpaired) and
`-obligate_pair(_explicit)`; failing a log, from a `*.secstruct` beside the decoys, then from a connected
secondary structure. FORCED: every defining pair is imposed; UNFORCED: none of the register's residues is
paired by the input; PARTIAL otherwise; a group without a source, or whose logs disagree, is UNKNOWN.
Defining residues held by the `-s` structure (`-input_res`) are noted. Groups are reported separately and
pooled only with groups of the same condition, never across conditions; `--pair-suffix` (e.g.
`_nointernalpairs`) sets each group X beside the group X<suffix> with Fisher tests. Scores come from the
decoy table (below), else from the pose energies table in the PDB, else from a `denovo_<100000+10·score>_`
file name; deciles are formed within one weight set only. Output: one row per decoy (`.tsv`) and a report.

**Ensemble comparison** (`ensemble-compare`, `mdatk ensemble compare`). Two arms, each with its register,
per decoy: closure, all defining pairs formed, both, and the share of interface atoms in the density.

- *Closure*: a score term of the decoy table below a cut (default `linear_chainbreak < 5`), or every
  O3'(i)-P(i+1) of consecutive nucleotides of one chain segment below 2.0 Å.
- *Occupancy*: heavy atoms of the interface regions above a contour set at the 5th percentile of the density
  at the atoms of regions held fixed; per decoy (its own fixed atoms), or one common level for both arms
  (pilot mode: the regions that did not move). Map values are interpolated trilinearly (`mdatk.density`);
  `nearest` takes the nearest voxel and reproduces the original scripts' numbers exactly. Atoms outside the
  map count as not in density and are reported.
- *Statistics* (`mdatk.ensemble_stats`, checked against SciPy in the tests): rates with exact
  Clopper-Pearson intervals (summed in log space, so ensembles of any size work) or Wilson intervals,
  two-sided Fisher exact tests, Mann-Whitney U (exact or normal approximation), and the **power
  statement**: the rates of arm B that a two-sided Fisher test would tell from arm A's with the given power
  (default 80%), computed exactly up to 4 000 decoys in both arms and from the normal approximation above.
  Both arms' sampling enters, so the uncertainty of the baseline rate is part of it.
- *Modes*: `compare` (the headline rates, best closed scores, median occupancy), `sweep` (also over a range
  of closure cuts - a sensitivity display; its p-values are not corrected for the number of cuts) and
  `pilot` (two runs of one register: common contour, Wilson intervals, optionally only the runs both arms
  have, by the decoy table's `run` column, with their seeds compared when log folders are given). Seeds are
  read as the run audit reads them (the seed Rosetta logs, `-seed_offset` included, else `-constant_seed`
  with `-jran`): a run shares its seed only when both arms ran it with `-constant_seed` and the same seed;
  without `-constant_seed` Rosetta ignores `-jran`, and the run is reported as random, not matched.

The report gives numbers only; deciding what they mean (e.g. whether to regenerate an ensemble) is left to
you.

**The decoy table.** The FARFAR2 models step's `scores` output (kind *table*) is a TSV with the columns
`run`, `tag`, `pdb` (relative to the plan folder; empty for a decoy not extracted) and every Rosetta SCORE
term by its name. The census and the comparison take it as input `scores` (`--scores TSV`, `--root PLAN`),
find each decoy's row by its path (else by file name, else by tag against the file name) and look terms up
by name; extra columns are ignored, comma-separated files are read too.

**Map-model score** (`map-model-score`, `mdatk map score`). Per residue of every model:

- `qscore` (default): the Q-score (Pintilie et al., Nat. Methods 17, 328-334 (2020)) computed by
  ChimeraX's `qscore` command, which comes with the *QScore* bundle of the ChimeraX Toolshed
  (ChimeraX-QScore by T. I. Croll; in ChimeraX: `toolshed install QScore`). ChimeraX reads the model as it
  is: L residue names (LG5, 0A …) and HETATM records are scored like any other residue, so no renamed copy
  is made. Each model is one ChimeraX run, the command you would type yourself:
  `chimerax --nogui --cmd "open MODEL id 1 maxModels 1; open MAP id 2; qscore #1 toVolume #2 useGui false
  logDetails true [options]; exit"` (`maxModels 1`: the first model of a multi-model file, as MDATK reads
  it). *Models per ChimeraX run* (`--batch N`) opens the map once and the models one after another, each
  opened as #2 (`id 2`, so the numbering never drifts), scored and closed, with a marker line (`log text
  MDATK-QSCORE k`) logged before each so that the tables are told apart; ChimeraX ends a `--nogui` run at the
  first command that fails, and MDATK then resumes after that model. Further qscore options are typed as
  keyword value pairs (`pointsPerShell 16 shellRadiusStep 0.05`; also `referenceGaussianSigma`,
  `maxShellRadius`); `useGui false logDetails true` are always set, and the command has no resolution or
  hydrogen option (hydrogens are never scored). Rosetta's virtual residues (VRT / XXX) are left out of the
  selection (`#1 & ~:VRT`) and of the table. The per-residue table that `logDetails` prints (Chain, Number,
  Name, Qavg, Qworst, Qbb, Qsc) is read from ChimeraX's log tolerantly: blank lines between the rows, the
  dashed rule, tabs or spaces, the `INFO:` lines and `<pre>` tags of a plain-text log, insertion codes
  after the number, `N/A` cells, warnings such as `Ignored bad PDB record` (counted in the report); the
  `Overall mean Q-Score` line closes the table and is reported per model (a mean over atoms, termini
  included). The per-residue output has all four Q columns plus `score`, the one the regions use: Qavg by
  default, or Qbb (backbone) / Qsc (side chain, i.e. the base) as ChimeraX classifies the atoms. ChimeraX's
  log of every run stays in the step's `qscore/` folder (`<project>_<NN>_qscore/` in a plan without step
  folders), which moves with a completed run when the step is written again (see [Previous
  runs](#previous-runs)). ChimeraX runs in a process group of its own: the time
  limit per model (`--timeout`) ends it whole, a launcher such as `xvfb-run -a chimerax` with the ChimeraX it
  started, and so does stopping MDATK (RNAdo's *Stop*). A model ChimeraX cannot score is listed in the
  report (with the reason and its log) and not ranked; the others are written and the command ends with
  status 1. Known limit of ChimeraX-QScore 1.2: a residue with an atom outside the map box makes its
  per-residue table stop there, so such a model fails with "atoms outside the map box".
- `cc`: MDATK's per-residue correlation, no external program: the model's map is simulated at the given
  resolution and, for each residue, correlated with the map over the grid points within 2.5 Å of its atoms.

Named regions (`interface=B:25-34,C:58-63`) are then averaged per model, with their difference to a reference
region (default the whole model; typically the scaffold, e.g. the fixed helices every decoy shares) from
which every named region is removed, so no residue counts on both sides. The first and last residue of every
chain segment are left out of every mean unless kept (a terminal residue scores lower for lack of
neighbours); residues without a score (outside the map) are counted, never averaged. Models are ranked by
**dQ** = Q(interface) − Q(scaffold) of the first region unless another order is given (`--sort NAME` for a
region's mean, `delta:NAME`, `reference`, `whole`): the scaffold is the same in every decoy and the
best-ordered part of the map, so dQ follows the interface and survives a change of map scaling or
sharpening, where a whole-model mean mostly measures the shared scaffold. The report gives, per model, the
mean of each region, its `dQ:NAME`, the reference and the whole model, then the spread of each over the
models. Outputs: the per-residue table, the region table (`delta` per region) and the ranking report.
`mdatk ensemble regions TABLE…` ranks per-residue tables written elsewhere (also ChimeraX logs with qscore
tables, one model per table, qscore's CSV and headless `chain,resnum,base,Q` CSV files). A table of a
ChimeraX log without its `Overall mean Q-Score` line is one ChimeraX stopped inside (a model that failed):
it is listed as not ranked, and the command then ends with status 1.

**Body hybrids** (`body-hybrids`, `mdatk pdb hybrids`). Up to six bodies (name and ranges, a body may span
chains) of an old and a re-fitted model; every one of the 2^k combinations is written, over the residues and
atoms both files have, with coordinates copied verbatim from each body's source (residues in no body stay
old). Residues are matched by chain and number, or by number alone for files whose chain ids differ (the
numbers must then be unique). With a map, every hybrid is scored (CC or Q-score) and each body's main effect
reported: the mean score of the hybrids with its new coordinates minus the mean of those with its old ones,
over the whole model and over the body itself.

Example, for a 73-nt construct numbered A 1-16, B 17-44, C 45-73 (a nicked aptamer and its target):

```bash
mdatk ensemble census runs/ -r \
    --reference GGGCAAAGAAACAGCUAGCUAGGGCGCGAGCAAACCCGUUGCCCGCCAGAUUUGAGCCUGGGAGCUCUCUGGC \
    --register 'pres=B:22-B:37,B:23-B:36,B:24-B:35' --register 'inv=B:35-C:60,B:36-C:61,B:37-C:62' \
    --exclude 'helices*' --exclude '*_native.pdb' --pair-suffix _nointernalpairs --jobs 8 -o census.tsv
mdatk ensemble compare --mode sweep --arm-a run/pres --arm-b run/inv --labels presentation,invasion \
    --register-a 'pres=B:22-B:37,B:23-B:36,B:24-B:35' --register-b 'inv=B:35-C:60,B:36-C:61,B:37-C:62' \
    --scores models_scores.tsv --map map.mrc --calibration A:1-6,A:13-16,B:17-20,B:39-44,C:45-57,C:64-73 \
    --regions B:25-34,C:58-63 --report sweep.txt
mdatk ensemble compare --mode pilot --register 'pres=B:22-B:37,B:23-B:36,B:24-B:35' --arm-a run/pres \
    --arm-b pilot/pres --labels baseline,pilot --scores scores.tsv --map map.mrc \
    --calibration A:13-16,B:17-20,C:45-57,C:64-73 --regions B:25-34,C:58-63 --matched-runs
mdatk map score decoy_*.pdb --map map.mrc --method qscore --chimerax /usr/bin/chimerax --batch 20 \
    --region pres-loops=B:25-34,C:58-63 --reference-region A:1-6,A:13-16,B:17-20,B:39-44,C:45-57,C:64-73
mdatk pdb hybrids helices_old.pdb helices_new.pdb --body terminal=A:1-6,B:39-44 \
    --body junction=A:13-16,B:17-20 --body L-TAR=C:45-57,C:64-73 --match number \
    --map map.mrc --resolution 4.8 --effects-out effects.tsv -o hybrids
```

Tested on synthetic D- and L-RNA duplexes (`tests/test_ensemble.py`): the register counts and the
nearest-voxel occupancy equal those of the scripts they replace. The Q-score runner was tested with a
stand-in `chimerax` that prints the log format of a real run (`tests/test_chimerax_qscore.py`), not with
ChimeraX itself; the command options (`open … id`, `maxModels`, `log text`, the qscore keywords) were checked
against the ChimeraX and ChimeraX-QScore sources.

## Citations

MDATK cites only what a project uses. Each planner step reports the programs, force fields,
modifications, water models and ion parameters its settings turn on (an Amber build with OL3 + CP,
NBfix19, TIP4P/2005 and nanoMg cites those papers, not the ones for options left off); the analysis
and video pipeline adds MDAnalysis, NumPy, SciPy, Matplotlib, cpptraj / FFmpeg / VTK when they
are used, and the sources of the energy analysis' generic Lennard-Jones table when the topology has no atom
types ([docs/GENERIC_LJ.md](docs/GENERIC_LJ.md)). The citations appear

- in the header of every generated script (that step only),
- in the step log entries and in `MDATK_params_log.toml` (the whole project),
- in the analysis window's *About and citations* (the whole project), with *Export citations
  (BibTeX)…*, and in RNAdo's *About RNAdo* (the plan), with *Export BibTeX…*.

The reference data live in `mdatk/_citation_data.py`; each entry records where its details were
checked (the paper's PDF, the project's own citation file, or a reference list), or that they are from
memory: so is all of Arnott & Hukins 1972 (*Optimised parameters for A-DNA and B-DNA*, Biochem.
Biophys. Res. Commun. 47, 1504–1509; `arnott1972dna`), the B-DNA fibre model of the structure builder,
which DNA helices and chimeras with DNA segments cite.

The structure builder cites the sources of the geometry it writes: an RNA Watson-Crick helix (and the RNA
segments of a chimera) the Arnott A-RNA fibre model of its bases and the primary papers of the 13 crystal
structures of its A-RNA unit (PDB 1QCU, 2V7R, 2VUQ, 3GVN, 3NJ6, 434D, 5AY3, 5DA6, 6XUR, 7QUA, 8PFQ, 9EN6,
9YDI); the Hoogsteen duplex and the triplex PDB 4JRD and the papers of the RNA triplex structures 3P22, 4PLX,
6SVS and 7JNH; `hh` PDB 4JRD. The details of these papers are those of each entry's primary citation in the
RCSB PDB.

## Command line reference

The analysis window and the analysis commands:

```text
mdatk gui [PROJECT]                the analysis window (opens PROJECT if given; nothing otherwise);
                                   mdatk-gui [PROJECT] is the same without a terminal
mdatk demo DIR [--n-frames N] [--dt PS] [--no-solvent] [--run]
mdatk init OUT.mdatk.toml [--overwrite]   write a project with the defaults (accepts the overrides below)
mdatk info      -p PROJECT         system summary and residue-group check (JSON)
mdatk list                         analyses, panel types, layout presets
mdatk clean     -p PROJECT [--force]
mdatk analyze   -p PROJECT [--only rmsd,contacts] [--force]
mdatk render    -p PROJECT [--no-video|--no-charts|--no-pdb] [--force] [--from-cache]
mdatk charts    -p PROJECT [--series k1,k2] [--formats png,svg,pdf] [--dpi N] [--from-cache]
mdatk export-pdb -p PROJECT [--frame-list "0, last"] [--times "1ns"] [--selection "Aptamer"]
mdatk preview   -p PROJECT --frame N [--output still.png] [--from-cache]
mdatk density info MAP | fit -p PROJECT [--map M] [--resolution R] [--search global|manual] [--save]
mdatk density simulate -p PROJECT --resolution R -O OUT.mrc [--frame F] [--placed]
mdatk desktop install [--replace] | uninstall | status   MDATK and RNAdo in the applications menu
                                   (Linux; see Applications menu)
```

`mdatk render` also takes `--video`, `--charts` and `--pdb` to switch an output on that the project has
off.

RNAdo and its tools:

```text
rnado [PROJECT] [--open wizard|pdb|builder]   RNAdo, the workflow planner (rnado-gui: no terminal)
rnado --install-launchers          the same as mdatk desktop install
rnado ACTION ...                   the same as mdatk workflow ACTION ... (tools, check, write, run,
                                   status, manifest, generate, template, restraints)
mdatk rnado ...                    the same as rnado ...
mdatk gui --rnado [PROJECT] [--open wizard|pdb|builder]   RNAdo instead of the analysis window
                                   (--planner is the same as --rnado; --open alone starts RNAdo too)
mdatk workflow tools [TOOL]        step types, or the options of one
mdatk workflow template [NAME] [-p PROJECT]   list templates, or add one to a project's plan
mdatk workflow check  -p PROJECT   resolve the plan and list its problems
mdatk workflow write  -p PROJECT [--step STEP] [--force] [--no-save] [--dry-run] [--delete-old-runs]
                      [--run [--parallel N] [--cores N] [--gpus N] [--include-separate]]
mdatk workflow run    -p PROJECT [--step STEP] [--parallel N] [--cores N] [--gpus N] [--include-separate]
                                   CPU cores (0: half of them) and GPUs (-1: those found) the scripts
                                   share; --parallel caps the scripts at once (0: no limit)
mdatk workflow status -p PROJECT [--step STEP] [--adopt | --forget] [--json]
                                   STEP: a step number (every step with it), a step folder
                                   (03_amber-md_model12) or a node id (n4)
mdatk workflow manifest -p PROJECT [--tree DIR] [--table] [--json]   the plan's steps against the step
                                   folders of a tree (default: the plan folder); --table: the MANIFEST
                                   a write of every step leaves
mdatk workflow generate TOOL [-o DIR] [--step N] [-i PORT=PATH ...] [-s KEY=VALUE ...] [--dry-run] [--run]
mdatk workflow generate user-script -i NAME=PATH --set source=file --set script_file=SCRIPT \
    --set interpreter=bash|python3|custom [--set command=CMD] --set 'inputs=[...]' \
    --set 'outputs=[...]' --set 'arguments=...'      a custom script step (see Custom scripts)
mdatk workflow restraints --top PARM7 --sequence SEQ --dotbracket DB [--wobble] -o OUT.dist
mdatk pdb check|clean|to-lrna|mirror|annotate|qc   (see PDB clean-up and Model checks)
mdatk mirror-compare -d TRAJS [-d ...] -l TRAJS [-l ...] [--d-top F] [--l-top F] [--start N] [--step N]
    [-o REPORT] [--table CSV]   D runs against mapped L runs (see Mirror images)
mdatk pdb check|clean|to-lrna|mirror|annotate|interface   (see PDB clean-up, Decoy interfaces)
mdatk decoys census|clusters|support   interfaces of an ensemble of models (see Decoy interfaces)
mdatk build helix|chimera|mutate|fit   (see Structure builder, D/L chimeras)
mdatk dict list|smiles|finish|pubchem   (see Restraint dictionaries; only 'pubchem' uses the network)
mdatk rosetta scores SILENT|DIR ... [--term T] [--max T=X] [--tsv OUT] [--extracted DIR] [--legacy-index N]
mdatk rosetta audit ROOT ... [--pair C=T] [--pair-suffix S] [--controlled RANGES] [--allow=-FLAG]
    [--ignore=-FLAG] [--fast-hash] [--shallow] [-o REPORT] [--tsv TABLE] [--runs-tsv RUNS] [--strict]
mdatk frame check REF [MODELS|DIR ...] [--scores TSV [--root DIR] [--max T=X]] --fit RANGES
    --measure [NAME=]RANGES ... [--atoms P,C1',C4'] [--model-map REF=MODEL] [--tsv OUT] [--strict]
mdatk frame reframe OLD NEW [MODELS|DIR ...] [--scores TSV] --fit RANGES --measure RANGES ... [--tol 1]
    [-O DIR] [--manifest TSV] [--scores-out TSV]      (see FARFAR2 decoys)
mdatk ensemble census|compare|regions   (see Decoy ensembles, map-model scores and statistics)
mdatk map score MODEL... --map MAP [--method cc|qscore] [--chimerax EXE] [--batch N] [--q-column qavg|qbb|qsc]
    [--region NAME=RANGES ...] [--reference-region RANGES]   per-residue map-model scores, ranked on dQ
mdatk pdb hybrids OLD NEW --body NAME=RANGES ... [--map MAP]   old/new body combinations
```

`run` and `write --run` exit with status 75 when a step waits for a separately run script (see [Running
steps](#running-steps)), also when its main script waits with exit status 0 and a `.waiting` file;
`status` without `--adopt` / `--forget` only reports; `manifest` exits with 1 when a step's folder holds
another step's files or files no step can be told for (see [Folder tags and
MANIFEST](#folder-tags-and-manifest)). The planner commands
share `-p/--project`, `-o/--out-dir` (the plan folder), `--project-name`, `--stamp`, `--no-stamp` and
`-q/--quiet`; `mdatk workflow ACTION --help` lists the rest. Examples are in [Command
line](#command-line) and the sections on the tools.

Common options of the analysis commands: `--top`, `--traj …`, `--frames start:stop:step`,
`--clean/--no-clean`, `--cpptraj PATH`, `--conda-env NAME`, `-o/--out-dir`, `--cache-dir`,
`-q/--quiet`, `-v/--verbose` and `-s/--set KEY=VALUE` (repeatable; values are JSON when they parse as
JSON), for example:

```bash
mdatk render -p run.mdatk.toml --set analyses.contacts.cutoff=5.0 \
    --set 'visual.rotation=[-90, 30, 0]' --set visual.glow_mode=current --no-pdb
```

Set `MDATK_DEBUG=1` to get full tracebacks.

## Project files

A project is a TOML file (`*.mdatk.toml`) mirroring `mdatk.config.Project`. Every entry has a
comment above it saying what it does (planner step settings carry their option's description), and
settings that are not set are written as commented lines (`# stop =   (not set)`). Below the settings
the file keeps a step log: one `[[log]]` entry per analysis run, render, PDB clean-up, plan write or
generated script that MDATK ran (time, status, duration, command, folder, files, summary, citations
and the tail of the program output). Saving the settings keeps the log; when the file would grow
beyond 50 MB the log moves to `<name>.log.toml` next to it. JSON presets of earlier versions are not
read.

```text
notes      free text (aims, decisions, to-dos)
inputs     topology, trajectories, start/stop/step, dt_ps, time_unit, external[]
cleaning   enabled, cpptraj_path, solvent/ion/extra masks, autoimage(+anchor), fit, fit_mask,
           fit_reference (first|frame|file), reference_frame/file, remove_box_after_fit,
           start/stop/offset, extra_commands
groups[]   name, residues, selection, color
analyses   rmsd, contacts, hbonds, mg, stacking, energy, basepairs, use_pbc, proximity_search_radius
visual     structure_groups, trace_atoms, representations[], renderer, rep_rest, align_frames, rotation,
           zoom, center_on, center_follow, color_mode, colours, proximity_set/cutoff,
           glow_mode/color/fade_frames/strength, theme, sizes, label_every, label_residues, title
density    map_path, show, resolution, level, color, opacity, front, fit_frame, search, angular_step,
           auto_fit, transform, anchor, fit_cc, fit_info (the stored placement, its correlation)
layout     preset, panels[] {type, series[], title, options{}}
output     out_dir, cache_dir, video{...}, charts{...}, pdb{...}, write_params_log, timestamp_files
workflow   project_name, stamp, use_stamp, out_dir, step_folders, supersede_runs, parallel, cpu_cores, gpus,
           last_node (once a step is added), nodes[] {id, tool, step, title, x, y, settings{}, files{},
           adopted, folder_tag (when set)}, edges[] {source, output, target, input},
           scratch[] (stand-alone wizard settings)
```

RNAdo writes only the `workflow` section; the analysis window writes the rest and keeps the plan RNAdo
saved (see [One project in both programs](#one-project-in-both-programs)).

Keys this version does not know are kept, with one warning, and saved back unchanged; missing keys take their
defaults, so project files stay compatible across versions (a newer file's `mdatk_version` is not lowered). The recent-projects list is kept in `~/.config/mdatk/settings.toml`.

## Architecture and extending MDATK

```text
mdatk/
  config.py          parameter model, hashing, validation; group renames and references
  problems.py        located problems: field path, GUI page and readable location of a setting
  projectfile.py, tomlio.py   commented TOML project files, the file lock, step log, parameter logs,
                     recent projects
  selections.py      residue ranges, group:<Name> expansion, frame/time specs, elements
  chaingroups.py     residue groups from the chains of a topology
  spatial.py         cKDTree / cell-list neighbour search, Kabsch superposition
  progress.py        progress reporting and cancellation shared by the CLI and the GUI
  cleaning/          cpptraj script generation, streaming execution, cached cleaned outputs;
                     conda environment detection / `conda run`
  io/                trajectory loading, parm7 parser/writer, cache store, external data, PDB export,
                     MRC / CCP4 maps (mrc.py)
  analysis/          registry + single-pass runner; rmsd, contacts, hbonds, mg, stacking, energy,
                     basepairs, structure (trace, proximity)
  secstruct.py       dot-bracket notation and base-pair detection
  data.py            standardised results: series, matrices, sparse residue maps; Dataset
  render/            layouts, panels (seqpanels.py: sequence and arc panels), colouring/glow,
                     orientation, theme, video (FFmpeg), charts, example data for the GUI preview;
                     molecule/ holds the 3D representations (topology roles, geometry per style,
                     surface nets, scene colours, the built-in z-buffer renderer and the optional
                     VTK one)
  density.py         density maps: simulated maps, rigid-body fitting, projected shadows
  pipeline.py        clean -> analyse (cached) -> outputs; shared by GUI and CLI
  pdbtools.py        PDB hygiene (ChimeraX repair, L-RNA detection and names, chains, numbering)
  hygiene.py         a PDB prepared for the program that reads it next (models, altlocs, solvent,
                     modified nucleotides, missing atoms for the residue's hand, names, hydrogens)
  annotate.py        REMARK 950 base-pair / stacking / dot-bracket annotation
  builder.py         structure builder: ideal A-form RNA (also non-canonical pairings, triplexes) and
                     B-form DNA helices (D / L), mutations, map fits
  chimera.py         D/L chimeras of the builder's helices: designs, junction fits, PO2 bridges with
                     LINK / CONECT records
  dictionaries.py    restraint dictionaries for L-RNA residues (SMILES, renaming, PubChem lookup)
  citations.py       per-use citations (data in _citation_data.py)
  workflows/         script generators: schema.py (option schemas, shared with the wizard),
                     base.py, registry.py, naming.py, rna.py; farfar2.py, simrna.py, rnamake.py,
                     amber.py (+ mg_params.py), gromacs.py, openmmstep.py (OpenMM MD), vmd.py,
                     namd.py (MDFF), buildstep.py, hygienestep.py, dictstep.py, refine.py (Phenix, Coot),
                     userscript.py (custom scripts), misc.py
                     (notes, existing files, MDATK analysis); plan.py resolves the plan graph and
                     names files; runner.py runs generated scripts on request, within the CPU and
                     GPU budgets of budget.py; runstate.py finds earlier runs; manifest.py records
                     which step folder is which step's (MANIFEST, MDATK_step.toml) and matches a plan
                     to a tree; commands.py reads the commands out of a script (the wizard's Commands
                     tab)
    scripts/         self-contained helper programs embedded in generated workflows: prep_pdb.py,
                     cp_retype.py, tip4p2005.py, lrna_lib.py (generated L-RNA library),
                     lrna_names.py (L names before tleap), topcheck.py (topology check),
                     helix_dist.py, amber2gmx.py, gmx_posre.py, namd_mdff.py, namd_energy.py,
                     openmm_md.py (OpenMM run helper: Amber masks, DISANG restraints, checkpoints)
  cli.py             the mdatk and rnado commands
  gui/               GTK 3 front ends:
    app.py           the analysis window (canvas.py: WYSIWYG figure canvas; problemview.py: problem
                     badges, field flags and the problems list; cursors.py: cursors that show on
                     every platform)
    rnado.py         RNAdo's window (planner.py: the plan canvas; logpanel.py: the output log panel;
                     wizard.py, pdbdialog.py, builderdialog.py: its tools, which use only host.py)
    host.py          what the planner and the tools need from the window that hosts them
    jobs.py          background jobs, progress, Cancel and the run confirmation of both windows
    launch.py        starting RNAdo from the analysis window (source, bundle, AppImage)
    projectui.py     project files in both programs: open menu, file choosers, co-editing
    about.py         About dialogs and BibTeX export; widgets.py, worker.py, desktop.py: helpers
  assets/            RNAdo's logo, wordmark and icons (drawn by packaging/make_rnado_art.py), the
                     MDATK icons (packaging/make_icon.py --assets) and the desktop-entry templates
                     mdatk.desktop and rnado.desktop
  frozen.py          stand-alone builds: bundled FFmpeg, environments of the programs MDATK starts
  demo.py            synthetic RNA system generator
packaging/           stand-alone builds (see packaging/README.md)
tests/               the test suite (see Testing); examples/: example projects
```

**Adding an analysis**: subclass `mdatk.analysis.base.Analysis`, implement `enabled`,
`params_for`, `selection_texts`, `expected_outputs`, `setup`, `process(k, ts)` and `finalize`,
describe the outputs on the returned `AnalysisResult` (`add_series`, `add_matrix`,
`add_pairmap`) and decorate the class with `@register`. Set `group_slots` (and `OUTPUT_LABELS`)
to let panels choose residue groups for it. Its data keys immediately work in panels, charts,
the cache and the GUI. Select through `self.ctx.select(text, field=self.field("selection"))` (or
`ctx.group_atoms(name, field=...)`) so a failing selection names its setting.

**Adding a panel type**: subclass `mdatk.render.panels.Panel`, implement `setup` /
`draw_frame` (and `animated_artists` for fast blitting) and decorate it with `@register_panel`.

**Adding a step type (script generator)**: subclass `mdatk.workflows.base.Tool`, describe the options
as `Section`s of `Option`s (the wizard builds its forms from them), declare `inputs` / `outputs`
ports with file kinds, and implement `check` (return `Issue`s), `output_values` (the planned output
names, from `ctx.name(tag, ext)`) and `generate` (return `GeneratedFile`s); decorate it with
`@register`. It appears in the wizard, the planner and `mdatk workflow`.

## Testing

```bash
pip install '.[test]'
xvfb-run -a python -m pytest                    # the whole suite; the GUI tests need a display (Xvfb)
python -m pytest tests/test_golden.py           # only the regression test of released planner output
MDATK_TEST_CPPTRAJ=/path/to/cpptraj python -m pytest tests/test_cleaning.py   # with real cpptraj
MDATK_TEST_AMBERHOME=$AMBERHOME python -m pytest tests/test_workflow_integration.py
                                                # run generated Amber scripts with tleap, ParmEd,
                                                # ambpdb, sander, cpptraj (add MDATK_TEST_GROMACS=1
                                                # with gmx on PATH for the GROMACS conversion + run)
```

Run the suite with the Python MDATK is installed in (`python` in the venv; for example `xvfb-run -a
python3.12 -m pytest` with a system Python 3.12). Without a display the GUI tests (both windows) are
skipped, and tests that need cpptraj, AmberTools, GROMACS or OpenMM (`tests/test_openmm_run.py`, `tests/test_openmm_amoeba_run.py`) are skipped
without them.

- **Optional AmberTools tests.** `MDATK_TEST_AMBERHOME` names an AmberTools installation:
  `tests/test_workflow_integration.py` runs the generated Amber chain end to end (sander standing in
  for pmemd), `tests/test_lrna_library.py` builds a D duplex and its mirror image with tleap and
  compares sander energies term by term for OL3 and OL3 + CP, and `tests/test_workflows.py` retypes
  AmberTools' `RNA.lib` for CP. The last two also take `$AMBERHOME` (the library test also the `tleap`
  on PATH).
- **Golden regression test.** `tests/test_golden.py` regenerates, with the current code, every file the
  planner writes and every planner message for every template, every step type (defaults, then each
  check box flipped and each radio / combo choice, one at a time), typed secondary structures and the
  example projects, and compares their hashes with `tests/data/golden_v0.0.7.json`, recorded from the
  0.0.7 release (`python3 tests/golden.py --write OUT.json` with that release importable). Only the
  "written by MDATK x.y.z" version and dates are normalised. A step type of 0.0.7 must not change its
  output unless the change is intended; the intended changes are listed in the test with their reasons
  (see [CHANGELOG.md](CHANGELOG.md)).
- **Shipped example.** `examples/namd_mdff` must be what `python3 tests/mdff_system.py --example
  examples/namd_mdff` makes now, apart from the date in script headers.

The suite covers exact geometric criteria of every analysis on hand-built systems, cache keys
and reuse, cpptraj script generation (with a stand-in executable, and with real cpptraj when
available), the full pipeline including FFmpeg output, the CLI and GUI smoke tests. For the 3D
view it checks the rasteriser against analytic spheres and cylinders, closed meshes without
pinholes, depth order beyond the panel's range, registration and handedness in the final figure,
fog, glow and translucency, thread safety and a render without a display. For RNAdo it covers the
script generators and their checks with stand-in executables, the plan, previous runs, custom scripts,
the run machinery (parallel runs, waiting steps, Cancel), the output log panel under a flood of lines,
how RNAdo is started, both programs saving one project, both programs ending with their windows and the
programs they start inheriting no AppImage descriptors, and the stand-alone packaging (spec, AppRun,
desktop entries, assets). The menu entries (`tests/test_launchers.py`) are checked for every way MDATK
runs, through GLib's own parser and a real launch of a program whose path has a space and a `$`, and
installed, updated and removed in a temporary data folder next to files MDATK did not write.

## Notes and limitations

- MDATK produces finished files; there is no interactive playback or frame scrubbing (the analysis
  window's preview shows example data, or one real frame, for arranging the layout).
- Interaction energies are non-bonded pair sums within a cutoff (no PME / long-range
  electrostatics, no solvent); use them for trends and comparisons against a target value.
- Without a parm7 topology, every atom takes the Lennard-Jones parameters of one Amber atom type of its
  element (hydrogens: by the atom they are bonded to; monatomic ions: Joung-Cheatham and Li-Merz for TIP3P), an
  approximation whose table and sources are in [docs/GENERIC_LJ.md](docs/GENERIC_LJ.md); the result metadata
  records it (`lj_source`, `lj_table`, and `lj_default_elements` for elements the table does not have, which
  take carbon's values).
- When fitting, cpptraj rotates the unit cell, which NetCDF cannot store, so the box is removed
  after fitting by default (`cleaning.remove_box_after_fit`).
- Very large systems: restrict groups and the structure selection to the region of interest;
  only selected atoms are processed per frame and cached results are compact (sparse maps,
  float32 traces).
- RNAdo's planner and script wizard write files; they run them only on request (*Run all…*, *Run
  selected steps*, *Run step…*, *Write and run…*). Generated scripts call the programs by name
  (`tleap`, `parmed`, `pmemd.cuda`, `rna_denovo`, `gmx` …); use the *Environment* section of each
  step (conda environment, `module load`, `source amber.sh`) when they are not on PATH. Scripts get
  your own `PYTHONPATH`, also when the analysis window started RNAdo. `conda init` puts conda on PATH
  for interactive shells only, so RNAdo started from the applications menu has none: when a script it
  runs uses conda (a step's *Conda environment*) and conda is not on PATH, RNAdo and `mdatk workflow
  run` find it as MDATK finds cpptraj (`$CONDA_EXE`, `~/miniforge3`, `~/miniconda3`, `~/anaconda3`, …,
  `~/.conda/environments.txt`) and put its `condabin` folder first on the script's PATH, saying so in
  the log; when none is found the log says how to point MDATK at it (`CONDA_EXE`).
  The same holds for everything else `~/.bashrc` sets up (`source ~/pmemd26/amber.sh` for `pmemd.cuda`,
  CCP4, Phenix, Rosetta …): started without a terminal (no `TERM`, no terminal on its standard streams,
  as from the applications menu), RNAdo and `mdatk workflow run` read the environment of an interactive
  bash once (`bash -i`, i.e. after `~/.bashrc`) and run the scripts in it, as from a terminal, saying so
  in the log; when it cannot be read the log says so and the step's *Setup commands* are the way to set
  the programs up. `MDATK_SHELL_ENV=1` always takes that environment, `MDATK_SHELL_ENV=0` never.
  Before a script runs, MDATK checks that the programs it calls (an Amber MD step's engine, `cpptraj`, the
  MPI launcher; an Amber build's `tleap`, `parmed` …; NAMD MDFF's NAMD and `sander`) are found in the environment the script gets, after
  its conda environment, *Setup file* and *Setup commands*; a missing one stops the step at once, naming
  the program and why, in the same words from a terminal and from the menu (only the sentence on which
  environment the scripts get differs). A program that is found but cannot start because the loader does not
  find one of its shared libraries (`ldd` says *not found*; e.g. `pmemd.cuda` without the CUDA toolkit's
  `libcufft.so.11` on `LD_LIBRARY_PATH`) stops the step the same way, naming the libraries and where to point the
  loader. A script that still exits 127 has the command bash did not find named the same way. *Setup file* (Environment) is a shell file the script sources if it exists (e.g.
  `/opt/amber26/amber.sh`) and skips with a warning if not; `module load` needs the modules init file
  sourced first when RNAdo was started from the menu (no login profile).
- 3D representations are made for nucleic acids. Protein chains get a round tube through CA in
  cartoons and ribbons (no helix / sheet detection), and licorice, VDW, surface and trace work for
  any residue. PDF / SVG previews embed the 3D layer as an image. Surfaces are rebuilt every frame
  (tens of ms for a few thousand atoms; the grid coarsens to 1.5 Å above 5 000 atoms).
- The builtin base-pair engine knows canonical Watson–Crick and G–U wobble pairs only; use
  Barnaba for non-canonical pairs and stacking. The arc diagram keeps one fixed layout (residues
  in file order), so pseudoknots appear as crossing arcs.
- The refinement and dictionary steps were not run against real Phenix, Coot or acedrg / eLBOW
  installations (only stand-in executables); the Phenix parameter scopes for explicit base pairs,
  the Coot function names that differ between 0.9 and 1.x, and the output file names of acedrg / eLBOW
  are assumptions listed in the version tables of `mdatk/workflows/refine.py` and
  `mdatk/workflows/dictstep.py`.
- The CCD files of 0A / 0C / 0G / 0U describe the D enantiomer in their SMILES, InChI and ideal
  coordinates; only their chirality restraints are L. MDATK's dictionary step uses its own L SMILES.
- The Hoogsteen and hh helices and the triplexes are clash-free starting models: the Hoogsteen duplex and
  the triplex follow RNA triplex crystal structures (twist ≈ 30–31°, rise 3.2–3.3 Å), but their backbones
  are closed by a fit and some torsions are unusual. Minimise or restrain them before production MD; long
  mixed sequences take several seconds to build (a 24-nt mixed Hoogsteen duplex about 12 s).
- Ideal helices are starting models: hydrogens, OP3 and G·U (DNA: G·T) wobble placements are idealised,
  the B-DNA phosphates are turned 6° from the fibre model (C3′–O3′–P and P–O5′–C5′ about 3 standard
  deviations off their targets), and a self-complementary duplex fitted into a map may come out with its
  strands swapped.
- D/L chimeras are ideal helices joined by rigid-body fits: the bonds and angles at a junction are on
  target, but its torsions (ζ, α) are not restrained and its stacking is what the fit found, so minimise
  them before production. For tleap they need a PO2 unit and `bond` commands, DNA a DNA force field and
  L-DNA residue units of their own, none of which the Amber build step provides (its PDB preparation
  keeps a bridging PO2 but no LINK records; see [D/L chimeras](#dl-chimeras)).
- Dual-axis plots are available because they are useful for juxtaposing e.g. contacts with
  another metric, but two y scales on one plot invite reading a correlation into an arbitrary
  alignment; prefer two stacked time-series panels when in doubt.

## License

GNU General Public License v3.0 — see [LICENSE](LICENSE).
