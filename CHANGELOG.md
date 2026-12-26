# Changelog

All releases of MDATK, newest first. The dates are those of the version commits. There was no 0.0.9:
0.0.10 followed 0.0.8. Since 0.0.8 a regression test (`tests/test_golden.py`) compares the files that
the step types of 0.0.7 write with the 0.0.7 output; the intended changes are listed in the test and in
the notes below.

- [Unreleased](#unreleased) · [0.1.6](#016-2026-12-21) · [0.1.5](#015-2026-12-09) · [0.1.4.1](#0141-2026-12-08) · [0.1.4](#014-2026-12-08) · [0.1.3](#013-2026-11-28) · [0.1.2](#012-2026-11-27) · [0.1.1](#011-2026-11-25) · [0.1.0](#010-2026-11-20) · [0.0.19](#0019-2026-11-13) · [0.0.18](#0018-2026-11-11) · [0.0.17](#0017-2026-11-11) · [0.0.16](#0016-2026-11-11) · [0.0.15](#0015-2026-11-11) · [0.0.14](#0014-2026-11-09) · [0.0.13](#0013-2026-11-07) · [0.0.12](#0012-2026-11-02) · [0.0.11](#0011-2026-10-31) · [0.0.10](#0010-2026-10-30) ·
  [0.0.8](#008-2026-10-29) · [0.0.7](#007-2026-10-25) · [0.0.6](#006-2026-10-25) ·
  [0.0.5.1](#0051-2026-10-25) · [0.0.5](#005-2026-10-25) · [0.0.4.1](#0041-2026-10-22) ·
  [0.0.4](#004-2026-10-21) · [0.0.3d](#003d-2026-10-20) · [0.0.3c](#003c-2026-10-18) ·
  [0.0.3b](#003b-2026-10-18) · [0.0.3a](#003a-2026-10-18) · [0.0.2c](#002c-2026-10-16) ·
  [0.0.2b](#002b-2026-10-15) · [0.0.2a](#002a-2026-10-15) · [0.0.1](#001-2026-10-12)

## Unreleased

- **B-DNA is built from a crystal-derived unit.** The builder's DNA nucleotide was the Arnott B-DNA fibre
  monomer (C3'-exo, χ −98°, ε +155°, its phosphate turned 6° to clear a clash), whose H1'(i)–H6/H8(i+1) of
  2.72 Å lay below the NOE lower bounds of B-DNA in solution. It is now the mean BI nucleotide of 182 Watson-Crick
  paired, stacked steps from 41 DNA-only crystal structures at 1.6 Å or better, regularised to their mean
  geometry and backbone torsions, with the Arnott bases. `tools/derive_bdna_unit.py` derives it as
  `tools/derive_arna_unit.py` derives the A-RNA unit. It sits on the same 10-fold screw, so helix lengths and
  chimeras keep their geometry: C2'-endo (phase 150°), χ −108°, α −48°, β 172°, γ 44°, ε −175°, ζ −112°,
  propeller −12°, H1'(i)–H6/H8(i+1) 3.39 Å (crystals: 3.48 ± 0.50 Å), no phosphate turn needed
  (C2'(i)–OP2(i+1) 3.16 Å). The model check finds no heavy-atom clash and no hydrogen contact (the fibre model
  had 41 hydrogen contacts in a 10-bp duplex). G·T wobbles are refitted on it (G O6–T N3 2.84 Å, N1–O2
  2.92 Å, against 2.73 / 3.14 Å). In D/L DNA chimeras the end pairs at a junction stack a little closer
  (4.42 Å, against 4.86), but with the partner strands linked, which cannot stack and is warned, they end
  8.77 Å apart, against 6.71. DNA builds and chimeras cite the PDB (Berman et al. 2000) for the unit; the note
  and REMARK about the turned phosphate are gone.
- **DL7 analysis: intensities, H2′ / H2″ assignments and time blocks** (`validation/dl7/dl7_analysis.py`).
  Most NOE misses of the first runs are below Blommers et al.'s lower bounds (NOEFIT −10 %), so the report
  now also scores Table 4's 200 ms intensities with a full relaxation matrix of every non-exchangeable proton
  (spin diffusion included; R6, the sixth-root R, at several correlation times). It scores t4's and A11's
  H2′ / H2″ both ways, and scores overlapping H2′ / H2″ peaks as sums (A11's resonate together, Table 2), which
  fits better in every arm. `--blocks N` scores each replica in consecutive blocks, to show whether a starting
  state holds. It back-calculates every sugar's coupling sums (Haasnoot–Altona, against Table 3) and each
  phosphate's ³¹P offset from its α / ζ populations, and splits each phosphate's trans population by the pucker
  of the sugar on its 5′ side. The maximum-entropy reweighting also takes the coupling sums (alone and with the
  NOEs), and reports how far the sugars' puckers and the junction's trans populations must move to fit them.
  It scores the frames of each ζ / α rotamer pair at the two junction phosphates on their own, compares t4's ε with
  the NMR, and reweights each arm to the other rules for the hand of the junction's four ζ and α terms, read from
  its topology.
- **The junction rule tested without a force field** (`validation/dl7/junction_hand.py`). MDATK gives ζ and α across a
  D/L junction the hand of their inner oxygen's sugar. The script scans a base-free sugar–phosphate–sugar, D–p–D and
  D–p–L, with energy models that are the same for a mirror image (AIMNet2, GFN2-xTB; ORCA single points as a check), and
  finds which sugar each torsion's handedness comes from, in the whole energy and in what is left of it for the ζ and α
  terms after subtracting Amber without them.
- **Other D/L-junction structures** in [docs/VALIDATION_DL7.md](docs/VALIDATION_DL7.md): the five PDB entries with a
  covalent D/L step and what each can test, among them a 1.35 Å crystal structure of an RNA duplex with an L-uridine
  (36LL).
- **DL7 follow-up project** (`validation/dl7/dl7_followup.mdatk.toml`, `make_followup_plan.py`): 1.8 µs of arms
  that each ask one question. S21 / S24 start from the builder model in the NMR's junction state (does the force
  field hold it?). N21 uses the NMR's buffer, 285 mM Na⁺. J21 / J24 add one torsion term on ζ(t4) only, from
  the first runs' reweighting, tested on what it was not fitted to. R21 holds the 23 NOEs as upper-bound
  restraints (`noe_restraints.py`).
- **The builder puts single nucleotides of the other hand in a helix.** `(L)` in front of a base puts an L
  nucleotide in a D helix, and `(D)` a D nucleotide in an L helix: `mdatk build helix --seq 'GCG(L)TGCG' --na
  dna` builds DL7 (Blommers et al. 1994), which D/L chimeras of whole duplexes can't. Marks work in strand 1
  or an explicit partner (Watson-Crick duplexes and single strands, RNA or DNA), from the command line, the
  window's *Helix* page and the planner step. A mirrored monomer goes onto the base it replaces, so the pair
  stays as built. A rigid fit closes its two phosphodiesters, then the sugar-phosphate backbone of it and of two
  neighbours on each side is relaxed against the ideal helix's bond lengths and angles, with every centre keeping
  its hand and ε and ζ at the helix's values. For DL7 this gives α trans and ζ gauche(−) at P4 and P5 (the state
  Blommers et al. read from the ³¹P shifts), both junctions at C3'-O3'-P 122–124° and t4 χ 160°, inside the NMR
  range. RNA gets the C2'-endo L nucleotide and the junction backbone of PDB 36LL (1.35 Å, an RNA duplex with an
  L-uridine; Essex et al. 2026, cited by such builds): the model of its own sequence has the L-U·A pair at 2.84 Å
  (crystal 2.75) and the trinucleotide around it 0.5 Å from the crystal's. Each site gets a note and REMARK 951
  with the junction geometry. The planner step reports such a helix as *mixed* (and L-DNA or L-RNA) to the steps it
  feeds. New module `mdatk/handswap.py`;
  [Single nucleotides of the other hand](README.md#single-nucleotides-of-the-other-hand).
- **RNAdo follows a run again on large plans.** With a plan whose canvas took longer to draw than the spinner's
  50 ms tick (the 70 boxes of three decoy pipelines, in 0.1.6's IBM Plex text), the GTK loop never went idle and
  the run's state changes, handed to the window as idle callbacks, never arrived: the box of step 01 kept
  spinning while the later steps ran and finished. The state changes, progress and end of background work now
  come at the default priority, the spinner redraws only its own corner, the planner draws only what the area
  to redraw shows, and its texts share one Pango context per drawing and are shortened by Pango (a full drawing
  of that plan: 71 ms, from 171 ms in 0.1.6; the spinner's: 4 ms).
- **A new project's CPU-core budget is 8.** RNAdo's *CPU cores* (the cores the scripts running at the same
  time may use together) starts at 8 instead of *auto* (half of this computer's cores). 0 still means auto,
  and projects keep the value they saved (a project file from before the setting existed: auto). On a
  computer with fewer than 8 cores, set it to at most their number.
- **README: upgrade pip in the venv before installing.** The pip of an older system Python (pip 21 with
  Python 3.9 on RHEL-family systems) lets the system's setuptools build MDATK in a `--system-site-packages`
  venv; setuptools before 61 ignores `pyproject.toml`, and pip installs an empty `UNKNOWN-0.0.0` with no
  commands. The install steps now upgrade pip first and say how to undo such an install.

## 0.1.6 (2026-12-21)

- **Segment restarts as outputs (Amber MD stages).** A stage's new option *Pass on each segment's restart* gives
  the restart pmemd writes at the end of every segment of it an output of its own (`restart_hold1-001`, `-002`
  …): the whole system with its velocities and box, in double precision, for quenches from a hold, replicas or
  windows, which continue it exactly (irest=1). Snapshots at fixed times are segments that end at those times (a
  10 ns hold as 4 segments of 2.5 ns: restarts at 2.5, 5, 7.5 and 10 ns); nothing is extracted from the
  trajectory afterwards, whose frames are single precision and hold no velocities.
- **IBM Plex for all text, as in MDBridge.** MDATK now carries IBM Plex Serif, Plex Mono and Plex Math
  (`mdatk/assets/fonts`: IBM's release files, checked by sha256; SIL Open Font License 1.1). Plex Serif replaces
  DejaVu Sans in every figure, chart and video and replaces the desktop's font in the interface. Its I, l and 1
  cannot be mistaken for one another. Plex Mono is used for the sequence letters, residue tick labels (new: these
  were in the default font), logs, reports and script previews. Plex Math draws what the other two lack (the ⁺ and
  ⁻ of ion labels, Greek in Plex Mono). Figures use only these fonts, whatever is installed or a `matplotlibrc`
  says, so they are the same on every machine. Text measures differently from DejaVu Sans, so labels and legends
  can sit slightly differently than in earlier outputs. The planner's boxes and the canvas messages are drawn with
  Pango instead of Cairo's own text. The interface keeps the desktop's font size.

- **Programs that cannot start are caught before the script runs.** The check of a step's programs (in its Conda
  environment, Setup file and Setup commands) now also runs `ldd` on every program it finds. One whose shared
  libraries the loader does not find (pmemd.cuda without the CUDA toolkit's `libcufft.so.11`) stops the step at once
  with the program, the libraries and where to point the loader (`LD_LIBRARY_PATH` in the Setup commands; for CUDA
  libraries, the toolkit version the program was built with). It used to start and fail with exit status 127.
- **Settings this MDATK does not know are a planner warning.** A step setting from a later MDATK (or a misspelt key
  in a hand-edited project file) has no effect; it used to be written to the log only. The planner now names it, also
  inside stage records ("stages 3 (heat): …"), and says to update and restart MDATK. A DL7 plan written for *Mirror
  image* ran in an MDATK from before mirror images and did not mirror, unseen. Keys of an older MDATK that a step
  reads into today's options (the FARFAR2 models step's single score filter) raise nothing.
- **Mirror images (`mdatk pdb mirror`, and *Mirror image* in the PDB hygiene step).** Writes the enantiomer of
  a structure: an L aptamer from a D structure or back, a D-protein target, the L twin of a system. By default
  every atom is inverted through the origin, which keeps a unit cell or periodic box exactly; `--plane x`
  reflects x → −x, as the structure builder mirrors its L helices (a D helix so mirrored is the builder's L
  helix atom for atom). Nucleotides get the other hand's names in the input's own scheme (or `--scheme`), amino
  acids the CCD's D components (DAL …, which the PDB tools now read as polymer residues), atom names stay.
  CRYST1 gets the space group's enantiomorph (or P 1 where that cannot be said, with a warning). MTRIX, BIOMT,
  SMTRY, ANISOU, SEQRES and LINK records follow. Every sugar is measured again. The hygiene step tells the
  steps after it the new hands.
- **Mirror check of the whole system** (OpenMM step, AMOEBA in explicit solvent; off by default): the setup
  reflects the solvated system with its box and stops unless every force that can tell hands apart agrees to 1e-8
  on the Reference platform. The van der Waals energy is logged apart: OpenMM's Reference neighbour list misses
  pairs in some triclinic boxes whose cutoff comes close to half their width
  ([openmm/openmm#5612](https://github.com/openmm/openmm/issues/5612)), and AMOEBA's van der Waals goes through it
  on the Reference and CPU platforms (about 1e-5 of it, checked against a 2 × 2 × 2 supercell).
- **`mdatk mirror-compare`**: D runs against L runs mapped by the sign rules (torsions negated, P + 180°),
  α … ζ, χ and P within the scatter between replicas; replicas by folder, segments joined, the hand of every
  residue measured.
- **AMOEBA mirror validation plans** (`validation/amoeba_mirror`): the whole solvated periodic system against
  its mirror image (1e-8 relative on the Reference platform), and the same duplex as D and as L (three replicas
  each) compared after the sign rules of Bao, Xu & Huang 2026. The DL7 validation plan for L-DNA junctions
  (`docs/VALIDATION_DL7.md`) and the paper's results in the README's L-RNA / L-DNA notes.
- **DL7 validation project** (`validation/dl7`): MDATK's mirrored L-DNA and D/L junction convention (OL21, OL24)
  against the paper's unflipped systems, three 1 µs replicas each. Before the MD, the mirror checks: the build and
  the build of its mirror image agree term by term (0.006 kcal/mol). The analysis compares every arm with
  Blommers et al.'s NMR data (1994, transcribed): 23 NOEs and 41 non-NOEs (Table 4), every sugar's S-type
  fraction and χ (Table 3). It names H2′ / H2″ by position in every arm, as the NMR does (by coupling sums); the
  2026 paper's topology gives the L-thymidine's the opposite names, and its figures plot one bound (G3H3′–t4CH3)
  as 6.30 Å where Table 4 prints 6.50.

## 0.1.5 (2026-12-09)

### Bug report on 0.1.4.1 (addendum 3), part 1: MDATK-BUG-116 to 122

- **The script wizard keeps what this version does not know (116).** Opening a step no longer replaces its
  settings with the normalised copy: keys of a later MDATK (also in stage records) stay after the known ones,
  a value this version refuses (a later water model, a hand-edited number) stays as written (the planner
  warns and plans with the default), only the option the user edits is stored, and *Defaults* keeps the
  unknown keys. Keys of an older MDATK that a step reads into today's options (FARFAR2's single score
  filter) are not kept twice.
- **Plan writes never follow a symbolic link inside the plan folder (117).** A step whose file or folder is
  a link is skipped ("refusing to write through a symbolic link: …", checked before its earlier run moves
  aside); a link at the plan's master script, summary or submit script stops the write before anything is
  written; temporary files get fresh names, created exclusively, and none is left behind. The plan folder
  itself may be a link.
- **TIP4P/2005 (118):** the charges are set whatever an atoms line's trailing white space (such a line kept
  TIP4P-Ew's); a TIP4P-Ew box without an atoms table, with an empty line, a position line of two numbers or
  a water whose M site cannot be placed gives a message instead of a traceback. AmberTools' own box gives
  the same files as before.
- **TIP4P-D cites its ions (119).** `leaprc.water.tip4pd` loads CHARMM22's Na⁺, K⁺, Cl⁻ and Mg²⁺
  (`frcmod.ions_charmm22`, checked in AmberTools 26): TIP4P-D builds cite Beglov & Roux 1994 instead of the
  Joung-Cheatham / Li-Merz sets, and the step's check says so.
- **Steps reading from a step with errors are not run (120)** by the master script (`(not run: reads from …,
  which has errors)`), `workflow run` with a selection that leaves the broken step out, the planner's *Write
  & run* or the wizard (`Plan.blocked`).
- **`workflow run` refuses scripts written with other settings (121).** Each write records a fingerprint of
  the step's settings, hand-picked files, input paths and the fingerprints of the steps it reads from in its
  `MDATK_step.toml` (`settings`); a run whose steps' settings changed since, or whose scripts are not written
  yet, runs nothing ("write the plan first"; `--force` runs the scripts on disk). Files that appear on disk
  (an earlier step's outputs) do not change a fingerprint; folders written by 0.1.4.1 and before have none
  and run as before.
- **The Amber build's PDB preparation (122)** keeps the first alternate location of an atom (column 17
  blanked; tleap built both), removes every water name MDATK knows (SPC, OPC, T3P, TIP4 …, passed on as
  solute) and keeps an Hg ion whose element column is blank (dropped as a hydrogen while reported as kept).

### L-RNA atom types only in builds with L-RNA

- The Amber build declares the L-RNA atom types (`addAtomTypes` LD LH LE) and writes their NBfix19 / 0BPh pairs,
  Mg²⁺ pair terms (microMg / nanoMg) and 12-6-4 polarisabilities only when the topology carries them: MDATK's
  generated L-RNA library (its own types: LD LH, and LE with the CP library, never LE without it), or L-RNA files
  of your own with *NBfix19 / 0BPh / CP for L-RNA* on (*My own files*, a listed or loaded library with L units
  or L-RNA types, a parameter file defining LD / LH / LE, or a structure known to have L residues). 0.1.x wrote
  LD LH LE and their pairs into every build; a D build now gets none of them, and its leap and ParmEd inputs
  differ from 0.1.4.1's by exactly those lines.

### Bug report on 0.1.4.1 (addendum 3), part 2: MDATK-BUG-123 to 131, 133 to 139

- **Non-finite numbers (123)** (`nan`, `inf`, `1e400`) in step settings are refused ("expected a finite
  number"): an integer setting of infinity stopped the whole plan with `OverflowError`, a NaN passed every
  check.
- **One step's generator error no longer stops the write (124).** It is an error of that step ("internal
  error while writing this step: …", also an error in its ports); the other steps, the master script (`(not
  written: internal error while writing this step)`) and the summary are written. The VMD step draws a colour
  that is not `#` and six hexadecimal digits grey (`#zz0000` stopped every write).
- **AmberTools not found (125):** without `AMBERHOME` and `tleap` on PATH the build script says so, instead of
  "AmberTools data not found under .".
- **`workflow restraints` (126)** ends with status 1 and writes nothing (an existing file stays) on an error or
  when no restraint could be written; nothing to restrain is an error of the helix-restraint step ("nothing to
  restrain: the secondary structure has no base pairs" / "… contains no restrainable base pairs"), whose script
  used to stop at the empty DISANG file.
- **Messages instead of tracebacks:** the CP helper names a `parm*.dat` without its five blocks (127); the PDB
  preparation says "no atoms left … all N atom records were removed (…)" when every atom was removed and gives
  an error message for an output it cannot write (128); the GROMACS conversion without ParmEd gives the install
  advice (130).
- **NBfix19 with an own CP frcmod (129):** a warning that its HO-OS pair also reaches the ribose O4'.
- **Topology path (131):** a hand-picked topology path with `$`, a backtick, a backslash or `"` is written
  single-quoted into the Amber MD script (it named another file).
- **GROMACS position restraints (133)** for CH (the builder's C+) and the CCD's L nucleotides 0A … 0U, 0DA … 0DT.
- **Sequences (134):** a character other than A C G U is named as typed (`ß`, not `S`); chain ids go on with
  a-z and 0-9 (a 27th chain was `[`) and a 63rd chain is refused; a residue number outside the sequence is
  refused (0 gave the last base).
- **Files named in settings (135)** (an own CP frcmod, extra residue libraries, FARFAR2's own FASTA and
  secstruct) are looked up where the step's script reads them, the step folder (an absolute path as it is),
  never in the folder RNAdo or the command was started in; FARFAR2 gets no model from a file it cannot place.
- ***New stamp* (136)** always gives another stamp: within the same minute (or after the clock was set back) the
  minute after the current one.
- **Programs left running (137):** a run waits for the programs its script started in the background with their
  output redirected (`nohup pmemd … &`), so the next step does not start on incomplete files, and *Cancel* ends
  them.
- **Windows (138):** a hand-picked drive or share path gets a warning in a script for Linux / WSL and is no longer
  made relative (`../../D:/…`); plan files are written with the project files' retried replace (no `.tmp`
  left); DISANG files of `workflow restraints` are written with LF.
- **ASCII-only checks (139):** RNAMake base pairs take ASCII digits only, SimRNA restraint keywords ASCII upper
  case (`ſlope` passed); a folder named as an existing file gets "file not found (yet)".

### Bug report on 0.1.4.1 (addendum 3), part 3: MDATK-BUG-132, 140 to 142

- **G·U wobble pairs of the structure builder (132).** Each wobble nucleotide gets three turns fitted to crystal G·U
  pairs (in its base plane about C1', about its glycosidic bond, and the whole nucleotide about its P–P line, which
  keeps both O3'–P links): G O6–U N3 2.78 Å (crystal 2.80 ± 0.08), G N1–U O2 2.89 Å (2.88 ± 0.08), U C6–O5′ 3.05 Å,
  H6–O5′ 2.02 Å, U O4′–C1′–N1 104.5°. The in-plane turns alone left the U's H6 1.84 Å from its own O5′ (C6 2.87 Å,
  O4′–C1′–N1 100.4°) wherever the pair was; MDATK's model check now finds no close contact in any neighbourhood
  (both pair orientations, in the helix and at either end, every Watson–Crick neighbour, with and without a
  5′-phosphate). G·T wobbles of B-DNA keep their in-plane turns.
- **AMOEBA L-RNA mirror check (140).** Besides the parameter check, the setup checks it numerically: the chains with
  L nucleotides, alone in vacuum (generalized Kirkwood with implicit solvent) on the Reference platform, give the
  same energy for every force and mirrored forces at the structure and its mirror image (relative 1e-8). A force
  whose form depends on the hand is caught whatever its name (the parameter check takes four amoeba2018 forms by
  name), and generalized Kirkwood is tested (the parameter check could not fail there; its claim is gone).
- **The GPU / CPU reference check (141)** compares the total with the Reference total (not with the sum of the
  groups' sizes) and warns, below its 1e-3 stop, when a force's energy differs by more than 1e-5 of it, the
  root-mean-square force difference by more than 1e-4 of the RMS force, or one atom's force by more than 1e-3 of the
  RMS force (logged before, never checked).
- **AMOEBA14 water against the paper (142).** The test's reference is now Laury et al. 2015's Table 1 as transcribed
  from the paper (it was the prm's numbers again); every AMOEBA14 value of the embedded `water14.prm` lines equals it.
  The conventions are checked against the paper too: Table 1's AMOEBA03 multipoles reproduce Table 2's AMOEBA03
  dipole and quadrupole only as traceless Buckingham quadrupoles in e bohr² (the third OpenMM takes is its own
  convention, as amoeba2018.xml's AMOEBA03 water shows), and the paper's functional form (eqs 2–5) is
  amoeba2018.xml's global settings. (Table 2's AMOEBA14 column is not traceless, a misprint, and is not used.)


## 0.1.4.1 (2026-12-08)

Packaging only; MDATK itself is the same as 0.1.4 (0.1.4 got no release files).

- macOS build: PyInstaller's GObject hooks found no Homebrew library ("Could not resolve any shared
  library of Gio 2.0") because they search only `DYLD_LIBRARY_PATH` and `/usr/lib` on macOS;
  `build_macos.sh` gives the PyInstaller run Homebrew's lib folder there (the bundle needs none).
- Releases: the release files go out once the Linux and Windows builds and their tests passed. The
  macOS build (beta) is attached when it passed; a failed or cancelled macOS job (no macOS runner free:
  the 0.1.4 tag) no longer leaves the release without files, and the notes say the macOS zip is missing.
- The NAMD MDFF example's project file lists the options of 0.1.4 (the Amber build's ion, GB radii and
  L-name options; the cluster profile).

## 0.1.4 (2026-12-08)

### OpenMM · MD stages (new step type, category OpenMM)

- `openmm-md` runs the MD stages with OpenMM on the Amber build's topology: OpenMM's AmberPrmtopFile reads the
  parm7 itself, so OL3 + CP types, NBfix19 / 0BPh and microMg / nanoMg pairs (a CustomNonbondedForce with the
  A / B table), L-RNA types and dihedrals, 12-6-4 C coefficients, four-site waters (virtual sites) and HMR masses
  are used as built. The System section's other choice is AMOEBA (below).
- The default stages, templates, values and checks are the Amber MD step's (min1 → min2 → heat → eq → eq-free
  → prod; 2 fs with HBonds constraints, 4 fs only with HMR): L-BFGS minimisation, Langevin middle integrator,
  Monte Carlo barostat (volume moves every 25 steps, OpenMM's default; Amber's is 100), PME at the same cutoff.
  Positional restraints take an Amber mask and restraint_wt; helix distance restraints are read from the DISANG
  file with Amber's flat-bottom potential.
- A run helper copied into the step folder needs only Python with OpenMM; it evaluates Amber masks, reads ASCII
  and NetCDF restarts, writes DCD frames, checkpoints (an interrupted run continues from its last one), the final
  state, an Amber rst7 with velocities and box, the final PDB and a dry PDB, and logs platform, device, atoms,
  time step and speed.
- Platforms CUDA (default), OpenCL, CPU, Reference; precision mixed / single / double; GPU and device index;
  Environment (module load / conda); separate production script, segments, the waiting exit and the Cluster job
  section as in the Amber MD step. An optional single-point check logs OpenMM's energy terms and compares them
  with sander's when sander is found.
- Outputs: topology, final restart (rst7), final PDB, DCD trajectory (new file kind `dcd`; the MDATK analysis and
  VMD steps take it), dry PDB, dry topology and dry production trajectory (cpptraj, so AmberTools is needed where
  the main script runs).
- Cluster profiles learn OpenMM GPU speeds from the step's logs, kept apart from pmemd.cuda speeds by engine
  (profiles written before read as pmemd.cuda speeds); OpenMM jobs on CUDA / OpenCL get a wall-time estimate.
- The Environment section's example is Grace's module line (`module load GCC/13.2.0 OpenMPI/4.1.6
  OpenMM/8.3.1-CUDA-12.2.0`); the run helper is tested on CPU with OpenMM 8.3.1 and 8.6.1.
- Cites OpenMM 8 (Eastman et al., J. Phys. Chem. B 2024).

### MD stages: velocities and tempi

- The default heat stage and the heating templates take new velocities (*Velocities: New*), the equilibration and
  production stages and templates continue them (*Continue*), in the Amber MD and OpenMM steps; before, every
  stage was on Auto (the same runs: the mdin files are unchanged).
- The stage's *Initial temperature (tempi)* is greyed out in the wizard when the stage continues the velocities
  (it is unused then), unless the temperature is ramped (the ramp starts at tempi). Options can now require one
  of several conditions (`schema.ANY`).

### Cluster profiles: module lines per program

- A profile has a module line for each program family (Amber / AmberTools, OpenMM, GROMACS, NAMD); a job loads only
  those of the programs its step runs (Amber MD: Amber; OpenMM: OpenMM, plus Amber for cpptraj or a required sander
  comparison; GROMACS: GROMACS, plus Amber for the ParmEd / acpype conversion). Before, the header's
  `module load Amber/24` ran in every job, whatever the step. The planner warns when a header loads modules in every
  job and when a step's program has no line.
- New profiles start with TAMU HPRC Grace's lines: `GCC/13.2.0 OpenMPI/4.1.6 Amber/24-NCCL-2.20.5-CUDA-12.4.1`,
  `GCC/13.2.0 OpenMPI/4.1.6 OpenMM/8.3.1-CUDA-12.2.0`, `GROMACS/2024.4-CUDA-12.4.1`, `NAMD/3.0.1-muliticore-CUDA`;
  the header keeps `module purge` only.
- The Cluster profiles window shows the job header, the modules and the queues on tabs.
- NAMD MDFF steps write cluster jobs: the job runs the step's one script (finished runs skipped) with the profile's
  NAMD and Amber module lines, and asks for a wall time from earlier NAMD runs on the profile's GPU, learnt from
  NAMD's logs (Benchmark time, else the wall clock) as a new engine, `namd`. A NAMD job longer than the longest queue
  gets a warning: a run cut off by the wall time starts over. *Learn from runs…* reads `.log` files too.

### OpenMM · add hydrogens (new step type, category OpenMM)

- Adds the missing hydrogens of a PDB with OpenMM's `Modeller.addHydrogens` (amber14's templates, at a pH; relaxed
  on one CPU thread), for the AMOEBA source, which needs every hydrogen: FARFAR2, SimRNA, Phenix and crystal
  models have none. The residue and atom names, chains and numbers of the file and its LINK records are kept;
  new hydrogens take the standard names. The C5' (and DNA C2') hydrogens are named by their side for the sugar's
  hand: OpenMM alone gives L sugars the D names. *Rebuild every hydrogen* replaces the file's own. CH and
  residues without a template are refused, named. The AMOEBA step's messages about missing hydrogens point to it.

### OpenMM · MD stages: AMOEBA (polarisable)

- AMOEBA as a second system source: OpenMM's amoeba2018.xml (Tinker amoebabio18: AMOEBA nucleic acids, Zhang et
  al. 2018; proteins, Shi et al. 2013) with AMOEBA03 water (Ren & Ponder 2003) or, as an option, AMOEBA14 (Laury
  et al. 2015, from Tinker's water14.prm; checked value by value against the paper's Table 1).
- The step sets up the system from a PDB with all hydrogens (MDATK's builder with *Hydrogens*): nucleotides of
  every MDATK naming scheme are read under OpenMM's standard names and keep their own residue and atom names,
  chains and numbers in every output. It refuses protonated C (`CH`), D/L chimeras (LINK records, or D and L
  nucleotides in one chain), 5'-phosphates and residues without a template, naming them.
- L-RNA (and L-DNA) take the D templates. In setup and in every run the step checks that the parameters of the
  L residues are mirror-symmetric (no multipole with a y-axis atom or y components, torsion phases 0 / 180°, no
  torsion-torsion terms); a D strand and its mirror image agree to 1e-9 kJ/mol, and L strands keep their hand
  through every stage.
- Solvation: truncated octahedron by default (cube and dodecahedron as options), 13 Å from the solute to the box
  face. OpenMM adds the water; the helper places every ion by replacing waters with one seed, the same on every
  OpenMM version: an optional number of Mg²⁺ (with 2 Cl⁻ each, 6 Å from the solute and other ions), then the
  counter-ions and 0.1 M NaCl or KCl (counted as OpenMM counts them, 5 Å from other ions). New options
  *Na⁺ / K⁺ / Cl⁻ from other ions* and *Ion placement seed* (replacing the Mg²⁺ seed).
- Mutual polarisation (induced dipoles converged to 1e-5 D; extrapolated as an option), PME with 7 Å real-space
  electrostatics and 12 Å van der Waals cutoffs, no constraints and flexible water. 1 fs (Langevin middle) by
  default; 2 fs with multiple time stepping (MTSLangevinIntegrator: multipoles and van der Waals once per step,
  the rest every 0.5 fs by default). The OpenMM step's stages leave `dt` empty for the system's time step (2 fs
  for the Amber topology, 1 fs for AMOEBA, 2 fs with multiple time stepping), so the default stages run under
  either system. Monte Carlo barostat every 25 steps.
- Positional restraints by mask on the system PDB; helix distance restraints from the restraint step's DISANG
  file, found by the residue and atom names in its comments.
- Outputs: System PDB, OpenMM state XML (new file kind `state`) for a continuing AMOEBA step, final PDB, DCD and
  dry PDB for analysis and VMD. Every force's energy is logged at setup.
- Runs with OpenMM 8.0 and later. amoeba2018.xml is the same in 8.0.0, 8.1.1 and 8.3.1, and every force's
  energy agrees with 8.6.1 to 5e-9 kJ/mol. OpenMM before 8.4 cannot place water with AMOEBA, so the step places the
  water with amber14's van der Waals radii on every version and the ions itself: the same structure and seed
  give the same box, waters and ions on every OpenMM version.
- *Check the GPU against the CPU* (on by default on CUDA / OpenCL): the setup computes every force's energy
  and the forces of the starting system again on OpenMM's Reference platform and stops the step when they
  differ by more than a relative tolerance (1e-3).
- Cluster profiles learn AMOEBA speeds as a separate engine, `openmm-amoeba`.
- The structure builder's PDB data now says whether it has hydrogens and 5'-phosphates.
- Cites Shi et al. 2013, Zhang et al. 2018, Ren & Ponder 2003 and, with AMOEBA14, Laury et al. 2015.

### OpenMM · MD stages: implicit solvent

- New *Solvent* option (System section): *Explicit water* (default, as before) or *Implicit solvent* (no box, no
  barostat). Stages get *Ensemble: Auto* (NPT with explicit water, NVT with implicit solvent), which the
  equilibration and production stages and templates use, so the default stages run with either solvent; a stage
  set to NPT by hand is refused under implicit solvent.
- Amber topology: OpenMM's AmberPrmtopFile generalized Born models GBn2 (igb=8, default), OBC2 (igb=5), OBC1
  (igb=2), GBn (igb=7), HCT (igb=1) on the topology of a build with the water model 'none' (a solvated one is
  refused); saltcon 0.1 M (the screening computed as sander computes it), intdiel 1, extdiel 78.5, an optional ACE
  surface-area term (off, as gbsa=0), no cutoff or a non-periodic one. The planner compares the parm7's
  RADIUS_SET (or the Amber build's GB radii) with the radii set of the model. Nucleotides are read under their
  standard names for GBn2's nucleic-acid parameters, so L residues get the D residues' (OpenMM alone gives them the
  protein ones). NBfix / Mg²⁺ pair / 12-6-4 terms stay a CustomNonbondedForce beside the GB force. The energy check
  runs sander with the same igb, saltcon and dielectrics and compares EGB too (not for L residues with igb=8,
  whose nucleic-acid parameters sander gives to D names only). Restraints use plain distances; no box in the
  outputs; no dry, imaged trajectory.
- AMOEBA: generalized Kirkwood (OpenMM's amoeba2018_gk.xml with amoeba2018.xml: AmoebaGeneralizedKirkwoodForce
  with the cavity term and AmoebaWcaDispersionForce) on the structure as it is: no solvation, no box, no cutoff.
  GK shares the multipoles' force group, the WCA dispersion is in the slow group of multiple time stepping; the
  L-RNA mirror check covers both (a D strand and its mirror image agree to 1e-9 kJ/mol, forces to 9e-9 kJ/mol/nm).
- The runs log their system; cluster profiles learn the speeds of generalized Born (openmm-gb) and generalized
  Kirkwood (openmm-amoeba-gk) runs as engines of their own.
- Cites what a setting uses: Hawkins et al. 1995 / 1996 (HCT), Onufriev et al. 2004 (OBC), Mongan et al. 2007
  (GBn), Nguyen et al. 2013 and 2015 (GBn2), Schaefer et al. 1998 (ACE), Schnieders & Ponder 2007 and Corrigan et
  al. 2021 (generalized Kirkwood).

### OpenMM · MD stages: machine errors explained

- An OpenMM error of the machine stops the helper with what it means and the fix instead of a traceback: a CUDA
  toolkit newer than the NVIDIA driver (`CUDA_ERROR_UNSUPPORTED_PTX_VERSION`, e.g. a conda environment's
  `cuda-version` above what `nvidia-smi` shows), a driver older than the build, no visible GPU, a full GPU, a CUDA
  compiler that cannot run; other CUDA errors point to `python -m openmm.testInstallation`.

### Amber · system build: GB radii

- *GB radii (PBRadii)*: mbondi3, mbondi2, mbondi, bondi or amber6 as 'set default PBRadii' before loadpdb;
  *Default* writes nothing (tleap's mbondi, as before). The topology's data carry the set for the OpenMM step.

### OpenMM · MD stages: AMOEBA ions

- *Salt*: any monovalent cation and anion of amoeba2018 (Li⁺, Na⁺, K⁺, Rb⁺, Cs⁺ with F⁻, Cl⁻, Br⁻, I⁻; NaCl by
  default, NaCl / KCl projects load unchanged). *Divalent ion*: Mg²⁺ (default), Ca²⁺, Zn²⁺, Sr²⁺, Ba²⁺, each with
  two anions of the salt; Sr²⁺ / Ba²⁺ need OpenMM 8.4 (the setup stops on an older one, naming its version). The
  helper still places every ion itself, seeded. The default masks add the system's other ions, and the System
  output passes them on.

### OpenMM · MD stages: XTC trajectories

- *Trajectory format*: DCD (default) or XTC (OpenMM 8.1 and later; the helper stops at once on an older OpenMM,
  e.g. FASTER's 8.0.0). A run continued from its checkpoint cuts the XTC frames written after it, as for DCD, and
  numbers its frames by step. The trajectory output has kind xtc; MDATK's analysis, VMD and cpptraj read it.

### PDB hygiene (MDATK): new step type (Structure building)

- Any PDB (crystal, cryo-EM or NMR entry; FARFAR2, SimRNA, Phenix, Coot models) written as the step it feeds needs
  it. *Prepare for* Auto takes the profile of the connected step from its settings (Amber build, OpenMM AMOEBA,
  OpenMM · add hydrogens, Phenix / Coot / restraint dictionaries, FARFAR2, SimRNA / RNAMake, MDATK's analyses).
  Several consumers get what they all accept; conflicting ones are an error that names them. Every operation can be
  set by hand, and a value a connected step cannot take is an error.
- Operations: model, alternate locations, chains, waters / ions / ligands, modified nucleotides to their CCD parent
  (39 codes; PSU relabelled onto uridine's ring; nothing invented), CH (refused for the OpenMM targets
  unless *Convert* is chosen: no protonation change unasked), PDB v2 atom names, hydrogens (stripped,
  kept, or placed by OpenMM through the OpenMM step's helper), missing heavy atoms placed for each residue's own
  measured hand (the builder's templates, mirrored for L), TER at chain breaks, 5′-phosphates, MDATK's name
  schemes, records, LINK, CRYST1. Hands are never changed; D/L chimeras keep their junctions. A report lists every
  change residue by residue. The planner scans an input that exists and says what the script will do; the port data
  describe the result as the structure builder's do.
- Planner: a step knows the steps its outputs feed and their settings (`StepContext.consumers`). In RNAdo, the open
  wizards of the steps feeding a step show their checks again when its settings change.
- Phenix / Coot and the AMOEBA source: their messages about unusable PDBs name the PDB hygiene step.

### Amber · system build: ions of the input, ions by concentration, L names in the topology

- Ions of the input (Solvent & ions; keep / remove, default keep as before): the PDB preparation lists the
  single-atom ions an input PDB holds (MG, NA / Na+, K, CL ...) and drops them with 'Remove'. The planner counts
  them (an existing input PDB, or an earlier step's data such as the PDB hygiene step's) and warns when the build
  adds Mg²⁺ or salt on top, with the Mg²⁺ in all, the concentration in an estimated box and the fix; an input
  that kept 10 Mg²⁺ and a build that added 10 more gave about 45 mM where 10 mM was meant.
- Mg²⁺ and the extra salt can be given as a concentration (Mg²⁺ given as / Extra salt given as; 10 mM and
  150 mM by default). The build script saves the solvated box without ions with a first tleap run, a helper
  counts its waters N and writes the addIonsRand lines, round(c × N / 55.4 M), that the final tleap input reads
  with 'source'; the build log lists the waters, counts and concentrations. 'Count the input's Mg²⁺' makes the
  input's Mg²⁺ count towards the concentration. 55.4 M is the water molarity OpenMM's Modeller and the OpenMM
  step use (≈ water at 20 °C; 55.3 M at 25 °C); the Extra salt pairs tooltip said 55.5.
- L names in the topology (L-RNA; Automatic: with own L-RNA files): L-RNA libraries that store D names in their
  units made tleap label L residues G5 / C / C3, and NAMD MDFF, its fitted model and MDATK's analyses took them
  for D. A standard-library helper now gives them MDATK's L names (LG5 / LC / LC3; L-DNA LDA) after tleap and
  ParmEd, and in a two-pass build on the dry topology before ambpdb. Only %FLAG RESIDUE_LABEL changes (ParmEd's
  'change' cannot set residue labels); the helper stops, leaving the topology as it was, when the PDB does not
  match the topology.
- The topology check also reports the ions of the box with their concentrations, residues whose label tells
  another hand than their sugar geometry, and, for ions by concentration, whether the waters counted and the
  ions added add up.
- NAMD MDFF: for a topology with L names from the build the planner says 'L residues' is not needed, and it
  suggests the build option when names and geometry disagree.
- Builds by numbers without the new options write the same scripts, leap and ParmEd inputs as before (the
  copied helpers prep.py and check.py changed).

### Large systems: PDB residue numbers

- Past 9,999 residues OpenMM writes residue numbers in hexadecimal (10000 is `A000`) and repeats its water-box
  tiles' ids: MDAnalysis merged the waters of such a System PDB (21,005 residues read for 90,345) and MDATK's PDB
  reader stopped. The OpenMM step's helper now writes the System, final and dry PDBs with such chains numbered
  1 … 9999 again, continued in chains of their own after a TER (serials past 99,999 wrap; CONECT then left out;
  the atom order unchanged); MDATK's PDB reader reads OpenMM's hexadecimal numbers, hybrid-36 and the tiles' ids
  (`mdatk pdb check` of PDBs written before).
- README (AMOEBA): the speed of a first GPU run (83,733 atoms, RTX A2000: 0.58 ns/day at 1 fs) and what to trade
  for speed (multiple time stepping, a smaller box, a shorter van der Waals cutoff, extrapolated polarisation, the
  GPU check).

## 0.1.3 (2026-11-28)

Structure-builder geometry (the second addendum of the external bug report, MDATK-BUG-107 to 115: all nine
fixed, each reproduced first and covered by a test in `tests/test_bugreport_builder_{rules,geometry,hydrogens}.py`)
and the source of the NBfix19 values.

### Watson-Crick A-RNA helices with a crystal-derived repeat unit (115)

- The Arnott fibre monomer on its 11-fold screw put C6/C8 of each nucleotide 0.3 Å too close to C2′ of the one
  before (with hydrogens H2′(i)…H6/H8(i+1) 1.57–1.70 Å; crystal A-RNA 2.20 ± 0.17 / 2.32 ± 0.23 Å). Every
  Watson-Crick RNA helix, single strand, chimera segment and mutation template now uses a unit derived from 95
  paired, stacked steps of 13 RNA duplex crystal structures at 0.95–1.2 Å (`tools/derive_arna_unit.py`, data in
  `tools/arna_unit.json`; the Arnott bases moved rigidly): twist 33.25°, rise 2.655 Å, C2′(i)…C6/C8(i+1)
  3.79 / 3.91 Å, H2′…H6/H8 2.18 / 2.33 Å, C1′–C1′ 10.63 Å, O3′–P 1.60 Å, C3′–O3′–P 120.2°, sugar pucker
  13° / 44°, χ −160°, and no close contacts with hydrogens (31 before in a 12-bp duplex). G·U wobble turns are
  refitted (−11.8° / 8.7°). B-DNA and the other pairings are unchanged.
- **Every RNA helix the builder writes changes** (heavy atoms too); `REMARK 951` reads
  `CRYSTAL A-RNA MONOMER, TWIST 33.25 DEG, RISE 2.655 A`. Chimera junctions are refitted on the new segments; a
  one-pair L segment between two-pair D segments (`D:GC 3'-5' L:A 3'-5' D:GC` with a 5′-phosphate) now ends
  with a strained junction angle, and `D:GGCA 3'-5' L:A 3'-5' D:GCCA` no longer stacks at junction 2 (both are
  warned; one-pair L:G / L:C / L:U segments already failed this way).

### Hoogsteen duplexes and pyrimidine-motif triplexes from RNA crystal structures (107, 109, 110)

- They were unstacked: layers 3.9–5.3 Å apart, twist 25–37°, rise 3.7–4.9 Å, and triplex link angles up to
  128°. Their geometry now comes from 67 stacked U·A-U / C+·G-C triples of PDB 3P22, 4PLX, 6SVS and 7JNH
  (`tools/derive_hoogsteen_geometry.py`; means and SDs in its docstring): twist ≈ 30–31°, rise 3.2–3.3 Å, base
  planes 3.33–3.47 Å apart (crystals 30.7°, 2.9–3.0 Å, 3.3 Å), H-bonds 2.8–3.0 Å, every link angle within 5° of
  experiment, no close contacts with hydrogens, room for the C+ N3 proton. The fits are stored, so nothing is
  fitted or downloaded at build time.
- The reference-helix fits score contacts over 12 levels instead of 3 (109).
- The strand closure of mixed sequences is smooth and solved to convergence: builds are the same on every
  machine and linear-algebra kernel within 0.001 Å (before: up to 0.1 Å between OpenBLAS kernels) (110).
  Mixed Hoogsteen duplexes take longer (12-mer about 7 s instead of 4 s); mixed triplexes are faster.

### The builder cites the crystal structures its geometry comes from

- RNA Watson-Crick helices and chimera RNA segments cite the primary papers of the 13 crystal structures of the
  A-RNA unit (resource `arna-crystal`), the Hoogsteen duplex and the triplex those of PDB 3P22, 4PLX, 6SVS and
  7JNH (`rna-triplex-crystal`), next to the Arnott fibre model and PDB 4JRD as before. The details are each
  entry's primary citation in the RCSB PDB. The command line, the builder window and the planner step choose
  them in one place (`mdatk.citations.helix_resources`).

### Refused builds, new warnings, protonated C+ (108, 111–114)

- RNA is no longer built in forms it is not known to adopt: the `reverse-wc` and `reverse-hoogsteen` pairings and
  the reverse-Hoogsteen (purine-motif) triplex are refused by the library, the command line (exit 1, nothing
  written) and the planner step, and greyed out in the builder window, with the reason (Pallan et al. 2007;
  Habibian et al. 2018; Semerad & Maher 1994) (108).
- `hh` duplexes are built for A·A pairs only (112); the Hoogsteen duplex and triplex refuse a pyrimidine on
  strand 1, the purine strand, naming the positions; other mismatches stay warnings (113).
- New warnings: base pairs without a base-base H-bond (no N/O donor-acceptor pair within 3.5 Å), and link angles
  more than 5° off C3′–O3′–P 119.7° / O3′–P–O5′ 104.0° (111). Default Watson-Crick builds give neither.
- With hydrogens, the cytosine of G·C+ Hoogsteen pairs and C+·G-C triples is N3-protonated and written as `CH`,
  the wwPDB CCD's N3-protonated cytidine (hydrogen `HN3`). MDATK's PDB tools, topology check and preparation
  read `CH`; the Amber build step says when tleap has no `CH` unit (build without hydrogens, or give a library).
  Without hydrogens, and in L builds (the CCD has no L form), it stays plain C with a note (114).

### NBfix19: the paper its values come from is cited

- The NBfix19 Lennard-Jones pairs (`H`–`NB`/`NC` 2.1 Å / 0.63 kcal/mol, `HO`–`OR` 3.03 / 0.01, `HO`–`OP`
  2.73 / 0.01) are those of Mlýnský V., Kührová P., Bussi G., Otyepka M., Šponer J., Banáš P., *J. Chem.
  Theory Comput.* 2026, 22, 9154–9166, doi:10.1021/acs.jctc.6c00924. Since 0.0.2b the citations named only
  Kührová et al. 2019. That paper defines gHBfix19, which NBfix19 replaces; the NBfix values in its
  Supporting Information (Table S4) are an earlier attempt and differ on every pair. The values are unchanged.
- The build script's *Please cite* block and the project's citation list now name the 2026 paper before
  Kührová et al. 2019. The ParmEd input's comment gives the 2026 paper's full reference, and the option's help
  text names both papers.
- New **`docs/NBFIX19.md`**: the values, the sentences of the paper that state them, the atom types and masks
  MDATK uses, and where and when the source was checked (the Supporting Information PDF could not be read).
  `tests/test_nbfix19.py` keeps the document, the ParmEd lines and the citations identical.

## 0.1.2 (2026-11-27)

Fixes of an external bug report on 0.1.1 (MDATK-BUG-001 to 106). Every fix was reproduced first and has a
regression test in one of `tests/test_bugreport_{analysis,gui,readers,render,pdb}.py`. Three items are
behaviour by design (023, 026, 061; see the end), and one half of 071 was not a bug.

### Results that change (cached results are recomputed once)

- **Elements** of an atom no longer depend on the group they are evaluated in (011); of two groups with one
  name, the first is used everywhere (073); `group:` tokens with invalid characters are named (074).
- **RMSD** is computed by SVD and is exact for one or two atoms and for atoms on one line; a degenerate fit and a
  reference frame outside the analysed range are reported (015, 016, 067). Fitted RMSD values change by
  rounding only (at most 3.4e-7 Å on the demo).
- **Pair search** uses exact float64 periodic distances; non-finite coordinates are masked instead of stopping
  the run (017, 029).
- **Selections** are made at the first analysed frame and follow `use_pbc`; `use_pbc` without a periodic cell is
  reported once (018, 027). `mdatk info` and the window's *System info* follow `use_pbc` too.
- **Energy**: exclusions are searched over the whole bond graph, also through atoms of neither group (019);
  virtual sites (EP, LP, M, MW) carry no Lennard-Jones term (020, also in `docs/GENERIC_LJ.md`); the net force at
  a clamped distance keeps its direction (021); a topology without bonds is reported (070).
- **H-bonds** guess donors with periodic distances (022); **stacking** makes rings whole across the box (024);
  **proximity** sets members of the full set to 0 (025).
- **Guessed bonds** use covalent radii + 0.4 Å, so S–S, P–S, C–I and other bonds longer than 1.95 Å are found
  (071).
- **Validation** (`Project.problems()`): ten distance / dielectric settings must be finite and positive, three
  angles between 0 and 180°, the time step override finite and positive, RMSD data keys unique (012–014).
- **Selections**: `prop 6 < x` now means `x > 6` (052); malformed `prop` operators (053), `atom` given keywords
  as arguments (054, `\name` escapes a keyword), negative `around` / `point` distances (055) and incomplete
  `around` / `point` / `prop` (056) are errors; float ranges accept `+`, `E` and `inf`.
- **Heatmap columns** are centred on their frame times, so unevenly spaced frames (chained runs) and the time
  cursor line up (057); the running mean skips frames without a value (058); class matrices with more than five
  classes get one colour per class (059).
- **Videos** are converted with the BT.709 matrix and tagged BT.709 (078); `crf` also sets the quality of the
  mpeg4 and libopenh264 fallback encoders (077).
- **Density fit**: NaN / infinite map voxels are read as no density and counted in the result (091); the
  density shadow and centroid ignore them (060).

### Analysis window: open and save keep a project as it was

- Spin buttons and sliders no longer clamp or round a loaded value (001); optional number fields keep every digit,
  also in the script wizard (002); colours are kept as written (`tab:orange`, `#ff000080`) (003); chart formats
  without a check box are kept and shown as "+ jpg" (004); a choice not in its list is kept as "(unknown)" and
  flagged (005); saving keeps relative paths and *Save as* into another folder rebases them (006).
- Layouts: empty slots are placeholders (*Add a panel*), not saved panels (007); each panel has *Remove this
  panel*; a smaller grid preset deletes no panel, panels without a slot are kept and listed with *Remove* (008);
  a slot's data label follows its analysis' groups (097).
- New, Open, Close and closing the window ask about unsaved settings, and the title bar shows "(modified)"
  (009); closing during a job asks and waits for the job to stop (068).
- Form errors name the field in words (010).
- Keys a project file holds that this version does not know are kept and saved back, with one warning, and a
  newer file's `mdatk_version` is not lowered (086). `--set` still refuses unknown keys.
- `settings.toml` is written in one step; an unreadable one is kept as `settings.toml.unreadable` (069). On
  Windows a save waits briefly while another program holds the file; a failed save leaves no `.tmp` (105).
- *Open video* plays the newest video of the current project's output folder (098); log lines arrive in batches,
  so a chatty job no longer stalls the window (102); dialogs show their whole detail text and the still fits the
  screen (103); after *Run cleaning now* the reference frame is reloaded from the cleaned files (104).
- Also fixed: flagging a problem on a spin-button field raised RuntimeError; the external data `delimiter` was
  dropped by every save.

### Readers and command line: errors that name the file and the problem

- Reader errors are one line naming the file, the format in words and the problem (`ReaderError`); reader
  warnings are logged with the file name (028, 049, 051). Any unexpected error on the command line is one
  `error:` line; `MDATK_DEBUG=1` gives the traceback (028).
- Fixed readers: PDB CONECT records with hybrid-36 serials (039), NetCDF with cell lengths 0 0 0 read as
  non-periodic (041), trajectory chains with different extensions (044), PDB atoms with a blank element get a
  mass from their name (048).
- Clear errors instead of tracebacks or misreads: a one-frame mdcrd without a box line (040), an unknown parm7
  section after POINTERS (042), DCD frame interval 0 (043), GRO coordinates wider than their columns (045) or a
  malformed box line (072), a GROMACS `.top` given as parm7 (050), damaged or truncated density maps (030).
  Warnings: multi-frame GRO (046), one-atom mdcrd (047).
- Unknown analyses and groups are named without quotes (065); `--frames` and `--set` list indices name the bad
  value (066); the empty frame-selection message says `stop=end` (083); external data files are read before the
  analyses (084); PDB export checks every frame before writing (085); `density fit --save` keeps the project's
  paths as written (087); `mdatk demo` refuses impossible arguments (092); NaN / infinite resolutions and
  negative grid spacings are refused (094); `pdb` and `build` name a missing input file (095).
- Cleaning: cancel ends cpptraj and what `conda run` started at once (100); cpptraj output with non-ASCII
  characters is decoded correctly (101).

### Rendering, charts and the layout preview

- A dataset without frames gives "No data: no frames" panels and "no analysed frames to render" (031); the
  structure view is framed by its finite coordinates and names frames with non-finite ones (032); a surface grid
  above 2^26 points is refused and left out of that frame (033); a matrix chart is at most 65 000 px high (034).
- Panel options of the wrong type or value (`ylim`, `smooth`, `max_ticks`, `per_row`, `source` …) are reported by
  the settings check and shown in the panel instead of aborting the render (035, 036, 076); chart formats and
  colours are checked before the run (064); a per-residue matrix named in `output.charts.series` is charted, and
  a residue map named there is reported (063).
- Built-in 3D renderer: unusable views are a ValueError and the 2D trace is drawn (038); fast quality at odd sizes
  fills the last row / column and no longer shifts (080); the glow halo no longer shows the molecule's bounding
  box (081).
- Layout preview: example data of a single strand (037) and of long residue ranges (079).
- The chain legend names the chains ("Chain A") (062); `wrap_degrees` folds only -180 (075); chart titles and
  colour bars follow the theme (082).

### PDB tools, builder and AppImage

- Residue numbers below -999 are refused when writing a PDB (088); `--combine-into` needs a one-character chain
  id (089); `--keep-conect` warns when it drops the CONECT records (090); `build helix` warns when residue
  numbers above 9999 wrap (093); a residue range that ends before it starts (`A:4-1`) is an error (096).
- `build mutate` of a model with hydrogens gives the new base its hydrogens, placed from the monomer's ideal
  geometry (within 0.04 Å of a model built with the new sequence); 0.1.1 dropped the old base's hydrogens and
  left the new base bare (099). A heavy-atom model stays without hydrogens.
- The Linux AppImage adds only the Wayland libraries the host lacks to the library path (106).

### By design

- 023: base pairs ignore periodic images (documented in `mdatk/analysis/basepairs.py`).
- 026: `use_parm7` means "when a parm7 is available".
- 061: the ion selection is documented as Mg²⁺ throughout, so the legend says Mg²⁺.
- 071, second half (chains linked end to end): not a bug. Consecutive residues of two chains are candidates, but
  a bond still needs the atoms within bonding distance, which two separate chain ends are not; chains that are
  covalently joined (O3'–P across a chain break) are drawn joined.

## 0.1.1 (2026-11-25)

### Energy analysis: a documented Lennard-Jones table for topologies without atom types

- The table the *Intermolecular energy* analysis uses when the topology is no parm7 (PDB, GRO, PSF …) is
  replaced. It had been written in 0.0.1 without a record of its sources: one value per element, every hydrogen
  with Amber's `HP` radius (1.1 Å), Na⁺ / K⁺ / Cl⁻ cut to four decimals, and values for Ca²⁺, Mn²⁺ and unknown
  elements that match no published set.
- New rules (`mdatk/analysis/generic_lj.py`):
  - an atom of a molecule takes one Amber atom type of its element, read from `parm10.dat` (C, N, O, P, S, F, Cl,
    Br, I);
  - **a hydrogen takes the type of the atom it is bonded to**: `H` on nitrogen (R\* 0.6 Å), `HO` on oxygen (no
    Lennard-Jones term), `HS` on sulfur, `H1` on carbon and anything else. The bonded atom comes from the
    topology's bonds, or is the nearest heavy atom of the residue within 1.45 Å where there are none;
  - **an atom alone in its residue is an ion** and takes what `leaprc.water.tip3p` loads, at full precision:
    Joung & Cheatham 2008 (Li⁺ Na⁺ K⁺ Rb⁺ Cs⁺ F⁻ Cl⁻ Br⁻ I⁻) and the 12-6 CM set of Li et al. 2013 (Mg²⁺ Ca²⁺ Sr²⁺
    Ba²⁺ Mn²⁺ Fe²⁺ Co²⁺ Ni²⁺ Cu²⁺ Zn²⁺ Cd²⁺). A halogen in a molecule takes its covalent type (chlorine took the
    chloride ion's values);
  - an element in neither table takes carbon's values, and the analysis says so (log, and `lj_default_elements`
    in the result's metadata; before: 1.9 Å / 0.1 kcal/mol, silently).
- **`docs/GENERIC_LJ.md`** is the permanent record: every row with the file it was read from and that file's
  comment, the rules, what one type per element leaves out, where and when the files were read (with checksums
  and cross-checks), the table up to 0.1.0, and the references. `tests/test_generic_lj.py` quotes the source
  files' lines and keeps code, document and those lines identical. A run that uses the table lists its four
  references under *Citations* (resource `generic_lj`).
- Effect: energies from parm7 topologies are unchanged. Without a parm7, van der Waals energies change wherever
  hydrogens, ions or halogens are involved; hydrogen-bonded interfaces are no longer strongly repulsive (demo
  duplex with hydrogens, strand against strand, 12 Å: +145.4 kcal/mol before, -34.1 now; -34.7 with the
  topology's own parm7 parameters). Cached energy results are recomputed once (analysis version 2).
- Changed for Mg²⁺ and Zn²⁺ too: from the parm99 types `MG` (Åqvist) and `Zn` to the Li-Merz set, as Amber's
  current TIP3P defaults.

## 0.1.0 (2026-11-20)

Cluster job scripts with per-user cluster profiles and estimated wall times, an RNA force field choice *None* for
DNA-only Amber builds, and the fixes of a pre-release audit of the whole code base (every fix below was
reproduced first and has a regression test).

### Cluster job scripts, cluster profiles and estimated wall times

- New *Cluster job* section of the Amber MD and GROMACS steps (`cluster`, `job_header`, `job_scope`,
  `job_submit`). A step with a separately run script and a cluster profile (or a job header of its own) also
  writes `<project>_<NN>_job_<stamp>.<ext>` (`.slurm`, `.pbs`, `.lsf`, `.sge` or `.job` by the directives): it
  changes to the folder it was submitted from (and stops if the step's scripts are not there), leaves
  `<job file>.started` the first time, then runs the main script (exit status 75, waiting, goes on), the separate
  script(s) and the main script again, so the step is complete when the job ends; *The separate script(s) only*
  runs just those. The plan writes `<project>_00_submit_<stamp>.sh` beside its master script: it submits every
  step's job from its folder in plan order (Slurm: `sbatch --parsable`, `--dependency=afterok` on the jobs of the
  steps a step reads from, and a job longer than the longest queue as several in a row, `--dependency=afterany`).
- **Cluster profiles**, per user and outside project files (`<config>/mdatk/clusters.toml`; RNAdo's menu > *Cluster
  profiles…*, with *Duplicate* for a similar cluster; `mdatk cluster list`): job header, GPU, queues (wall-time
  limit and the lines that choose each), a 1-20 % cushion, the wall-time line and the submit command, and the run
  speeds learnt from finished pmemd.cuda `.out` files (GPU, atoms, time step, seconds/ns; *Learn from runs…*,
  `mdatk cluster learn`).
- **Estimated wall time** of an Amber pmemd.cuda job: the ns of the stages it runs times the seconds/ns of the
  three nearest earlier runs in size on the profile's GPU (median, scaled by atoms and time step), plus 5 minutes
  and 2 per minimisation, plus the cushion, rounded up to 5 minutes, in the shortest queue that holds it; the job
  file and the planner say how it was worked out. Without the topology, an earlier run on the GPU, or for another
  engine: the longest queue's limit, with a note.
- A step's job file is written again when its main script stops to wait for the separate script (the topology
  exists then). *Write cluster jobs* (RNAdo's menu) / `mdatk workflow jobs` writes the job files and the submit
  script again, nothing else (no completed run moves), after learning the speeds of the runs that came back - only
  the separate script's MD runs at least as new as the step's `.started` note, so runs made elsewhere never count.
- In the job the step's scripts skip their conda lines (`MDATK_JOB=1`), as the separate script already did on a
  cluster (`MDATK_LOCAL`), unless *Conda in the separate script on a cluster too* is ticked. Only the main scripts
  of steps with a cluster job change; without one every script is written as before.

### Amber build: RNA force field *None*

- New choice *None (no RNA in the system)* of the Amber build's *RNA force field* (`rna_ff = "none"`): the tleap
  input sources no `leaprc.RNA.*`, and nothing RNA-only is written (CP library, NBfix19 / 0BPh, the generated
  L-RNA library). The check refuses it for a structure with RNA and with NBfix19 / 0BPh ticked. The default
  (OL3 + CP) and its output are unchanged.

### Fixes: analyses

- **Periodic distances in triclinic boxes.** With *minimum-image distances* on, the vectors of pairs found across
  the boundary of a triclinic box (Amber's truncated octahedron) were not imaged: hydrogen-bond angles, Mg²⁺
  bridge geometry, stacking offsets and the net force of the energy analysis used the un-imaged vector, and such
  hydrogen bonds were dropped. Orthorhombic boxes were not affected.
- **Hydrogen bonds by distance only** (topologies without hydrogens, or the angle switched off) were counted
  twice; each donor-acceptor atom pair counts once. Without topology bonds a nitrogen carrying hydrogen is no
  acceptor either (as with bonds, and as documented).
- **Time step override** (`inputs.dt_ps`) was ignored for trajectories with their own time stamps (NetCDF, XTC,
  TRR): time axes now use frame × override, as the PDB export by time did.
- **Contacts of a group with itself:** per-residue counts include all partners (they held each pair on one residue
  only), and the last residue of one strand and the first of the next are no longer taken for bonded neighbours;
  the series is not labelled *heavy-atom* when hydrogens count.
- A PDB topology whose only CONECT records belong to a ligand no longer turns every residue into its own chain
  (missing backbone in the structure view). A chain-qualified residue tag (`B:12`) tags that chain only.
- Caches: editing a residue group not listed in *Groups shown* no longer reuses a structure trace with its old
  residues; previews no longer use cleaned files made with other cleaning settings in a custom output folder;
  results of the corrected analyses are recomputed once.
- The parm7 reader no longer stops at the format lines of CHAMBER and CMAP topologies (the energy analysis fell
  back to generic Lennard-Jones parameters); the NAMD MDFF helper's reader likewise. Two external data files of
  one name no longer replace each other's series.

### Fixes: Amber, GROMACS and NAMD steps

- **Amber MD:** a temperature ramp in a stage split into segments ran again in every segment (each reset the
  thermostat to the start temperature); it runs in the first segment only. A stage named like another stage's
  segment run or continuation input is an error.
- **Default restraint mask:** the solute residue count behind the MD stages' default positional-restraint mask
  `:1-N` follows the residues as tleap reads them (a duplex with blank chain ids and both strands numbered from 1
  gave half the solute; a Rosetta virtual residue one too many).
- **L-DNA and DNA:** GROMACS position restraints include L-DNA residues (they ran unrestrained); NAMD MDFF
  base-pair restraints work on DNA and L-DNA topologies (the preparation stopped at every A-T pair).
- **NAMD MDFF:** every run has whole cycles of steps: 50000 steps in 3 segments were written as `run 16666`, and
  NAMD takes multiples of `stepspercycle` (10) only. Counts are rounded up, with a note in the planner.
- The titles of the tleap inputs and the build script name the force fields (L-DNA builds printed a Python tuple
  there). The build script finds AmberTools' data also when only the L-DNA helper or the 12-6-4 table of the twin
  types needs it. The planner warns about a chain of a single L-DNA residue, which the chain-end map does not
  cover.
- Hand-picked input files whose path contains spaces are passed to the programs as one argument (Amber build
  preparation, restraint helper, pmemd `-c` / `-ref`, GROMACS conversion and grompp; SimRNA, RNAMake and the
  FARFAR2 models step).
- A secondary-structure file with the dot-bracket only and no sequence typed is an error that says so, in the
  Amber restraints, SimRNA and Phenix steps (it ended with an internal error).

### Fixes: modelling steps

- **Results of an earlier run:** the SimRNA clustering script rebuilt its models from the clusters of an earlier
  run with another RMSD threshold; FARFAR2 models, RNAMake designs and VMD movie frames an earlier run had written
  and the new run did not stayed as outputs. Each script removes them first.
- **SimRNA:** the clustering script stopped without a message with many runs × replicas (`ls | head` under
  `pipefail`); without clustering the step's trajectory output was never written.
- **FARFAR2 and SimRNA run scripts** ended with exit status 0 when every run had failed (or the program was not
  found): they end with an error then. Some failed runs still leave fewer models, now with a warning that counts
  them.
- DSSR annotates every extracted FARFAR2 model, also beyond 99. The Rosetta run audit accepts a pair suffix that
  starts with a hyphen, and a FASTA whose records are only partly chain-tagged.

### Fixes: ensembles, model check, PDB tools, builder

- Residue groups written as `1:40` or `1 - 40` select residues 1-40 in the ensemble, map-score and frame commands
  too (they were read as chain 1, residue 40). Score deciles of the register census are tenths of the scored
  decoys for any count. Nearest-voxel map occupancy reads the edge voxel for atoms within half a voxel of the
  map's edge. A decoy with a NaN score is no longer an arm's best score, and `mdatk pdb qc --order score` ranks
  correctly with one.
- `mdatk pdb clean` no longer gives RNA names to DNA written with CHARMM names (ADE, CYT, GUA) or old PDB names
  (A, C, G): a 2'-deoxy residue is DNA whatever its name says. A nucleotide bonded to a chain-end residue the name
  schemes do not know (a 5'-GTP, a modified nucleotide) keeps its internal name.
- Mutation specs without a chain id read the whole residue number (`15G` is residue 15 of the blank chain, not
  residue 5 of chain 1).

### Fixes: running plans, project files, cluster jobs

- `workflow run` reports a step with errors, does not start the steps that read from it and returns 1 (the step
  was skipped silently and its readers ran on files of an earlier run). *Cancel* and *Stop* also end a program
  that a finished script left running.
- A project whose notes or custom script contain the step-log marker line is no longer corrupted by saving; a
  missing separate log file is started again instead of losing every new log entry.
- Deleting a completed run (instead of moving it aside) no longer removes unrelated empty folders. A setup file
  whose path contains a quote, `$` or a backtick no longer breaks the step's scripts.
- Cluster jobs (new in this release): the submit script chains a Slurm job to the right job when steps share a
  number, never writes an empty `--dependency`, and keeps every step's job when one job file is written again; a
  queue limit such as 1.1 h is not exceeded by a minute; only the wall time leaves a PBS / Grid Engine resource
  list; `${folder}` … in a job header are left to the shell; run speeds take the time step pmemd reports; a
  profiles file edited by hand with odd values still loads.

### Fixes: RNAdo and the analysis window

- **Edits lost or put back:** text typed into a table cell (group residues, trajectory files, external data,
  queue cells) is kept when the cell is left with a click (GTK dropped it without Enter). A step's title and
  number edited in the details pane are no longer put back by its open wizard, nor the project name and time stamp
  between the stand-alone wizard and the naming bar. The details pane's *Title* keeps a typed space and the cursor.
  *Use the plan's files* no longer discards unsaved settings when a field is invalid.
- **Selection and state:** selecting a step no longer counts as an unsaved change. A plan that replaces another has
  no selection left over (Delete could remove a connection of the new plan). A step's open wizard follows
  connections made or deleted in the planner. A previous run is no longer shown (or offered with *Use this run*)
  for a step whose folder changed since the check.
- **Save as** asks before replacing an existing project file when the name was typed without its `.mdatk.toml`
  suffix (the file was overwritten unasked).
- A project file that cannot be opened at start-up is named in the window's log. *Open folder* reports when no file
  manager can be started. *Check* in the PDB clean-up and structure builder windows reports a file that is not
  UTF-8 text. Changing the grid preset with unfinished panel options no longer leaves the slot editors out of step.
- Cluster profiles window (new in this release): a queue cell or cushion still being typed is saved; closing RNAdo
  saves the open window; a profiles file that cannot be read is reported and kept as `clusters.toml.unreadable`
  instead of being replaced; the window fits small screens.

## 0.0.19 (2026-11-13)

### Fix: L-DNA dihedrals across a D/L junction

- The generated L-DNA library (`frcmod.ldna`) gave every dihedral with an L-DNA oxygen the mirrored (L) phase,
  also those with an L and a D oxygen, which occur only across the phosphate of a D/L junction: the zeta
  (C3'-O3'-P-O5') of a D residue before an L one and the alpha (O3'-P-O5'-C5') of a D residue after an L one
  were L terms. A D-p-L junction and its mirror image L-p-D then had different energies, so a chimera was not
  the mirror image of its twin, and a chimera that is its own mirror image (strands swapped) had different
  backbone torsions at its two junctions. Such a dihedral now takes the hand of its inner oxygen, the one
  bonded to the sugar it hangs off (zeta: O3', alpha: O5'): D-p-L and L-p-D get opposite phases, and a D/L
  chimera and its mirror image have the same energy. The torsion parameters were fitted on D-D steps; across a
  heterochiral link this is the mirror-consistent choice, not a refit.
- Affects topologies with a D/L DNA junction built with the generated library (*L-DNA library: Generated /
  Automatic*): rebuild them, and rerun what depends on the junction backbone. All-D, all-L and L-RNA builds are
  unchanged (the L-RNA library twins O5' and O4' only, so its junction dihedrals were already mirror-consistent;
  a test now holds it to that).

## 0.0.18 (2026-11-11)

### Structure builder: D/L chimeras with linked partner strands

- New option of the D/L chimera mode: **link the partner strands** (`mdatk build chimera --link-partners`,
  `link_partners=True` of `mdatk.chimera.build_chimera`, *Link the partner strands* of the planner step's
  *D/L chimera* section and of RNAdo's *Chimera* page). Each segment's partner strand used to be a chain of its
  own, nicked at every junction; with the option the partner strands are joined too, by a phosphodiester at
  every junction, into one continuous chain (two chains in all). For `D-DNA:CTGGCGTCTT 3'-5'
  L-DNA:AAGACGCCAG`: strand 1 `5'-D(CTGGCGTCTT)-p-L(AAGACGCCAG)-3'` (chain A), strand 2
  `5'-L(CTGGCGTCTT)-p-D(AAGACGCCAG)-3'` (chain B, 1-20, no TER inside it). The partner 3' end that faces a
  junction is bonded to the other partner's 5' end, which gets P / OP1 / OP2; the junction residues have
  internal names (three characters, as before: L-DNA LDA ... everywhere, D-DNA DA5 / DA3 only at the free ends).
- The junction fit places the next segment so that both phosphodiesters close at once (O3'-P 1.60 Å, C3'-O3'-P
  119.7°, O3'-P-O5' 104°, both phosphates rebuilt), the γ / β of both P residues turning (RNA ones too: a rigid
  body cannot close two links), with the contacts through either link and the end pairs stacked as well as the
  two backbones allow; every start is fitted with the rigid body alone and with the turns, and the 8 best poses
  are refitted with the contacts. The design and its twin still give exact mirror images. RNA junctions stack as
  without the option (D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC: end pairs 4.59 Å apart); a D/L B-DNA junction cannot stack
  with both backbones closed (the L pair's backbones run on the other side of the pair): its pairs stay coaxial
  but about 6.4-7.5 Å apart (rise about 5.2 Å, offset about 4 Å), which the closure warning names. Minimise.
- A bridging link (3'-3', 5'-5') or a single-strand segment cannot be linked: an error of the design check (the
  planner step shows it on the option) and of the build. `chain_count(design, link_partners=True)` counts the
  two chains, and the chain ids are checked against them.
- The notes and the `REMARK 951 JUNCTION` header give the partners' phosphodiester too (a line of its own,
  ending `PARTNER STRANDS`). With linked partners of one nucleic acid, the planner step's *Secondary structure*
  port carries the duplex pairs (strand 1 and the continuous partner), e.g. for helix restraints.
- Off by default: every build without the option is byte-identical to 0.0.17.

## 0.0.17 (2026-11-11)

### Fix: L-DNA chain ends bonded

- tleap reads three characters of a PDB residue name, so the 4-character L-DNA terminal names (LDG3, LDC5 ...)
  arrived as the internal units LDG / LDC: the residue at each L-DNA chain end got a 5'-phosphate or lost
  its 3'-OH hydrogen and was left unbonded to its neighbour (a separate molecule in the topology). The
  Amber build now maps L-DNA residues at a chain's 5' / 3' end to the terminal units (`addPdbResMap`, as
  leaprc.DNA maps DG to DG5 / DG3). Builds without L-DNA are unchanged. Topologies built with L-DNA
  ends before this fix should be rebuilt.

### Three-character residue names only

- A PDB residue name has three characters (columns 18-20), and tleap reads no more. MDATK no longer writes
  four-character names: L-DNA is LDA / LDC / LDG / LDT at every position, chain ends included, in the
  structure builder's and the PDB tools' `amber` scheme (it was LDA5 / LDA3 / LDAN at the ends, as D-DNA's
  DA5 / DA3 / DAN). The generated L-DNA library keeps its end units LDA5 / LDA3 / LDAN, which tleap picks by
  position (above), but names their residues LDA …, so topologies, and the PDB files cpptraj or tleap write
  from them, carry three-character names only. Files with the old names are still read (and their SEQRES
  written as 0DA …). The embedded PDB tools of the Amber build change accordingly.
- `examples/namd_mdff` regenerated (version in the headers).

## 0.0.16 (2026-11-11)

### Fix: helix restraints on DNA

- The *Amber · helix restraints* step failed on every DNA build: its helper read DNA residue names (DT, DG5,
  L-DNA LDA, LDG3 ...) as RNA names and refused the pairs (`residue 2 is DT in the topology but the secondary
  structure expects U`). It now reads DNA and L-DNA names and matches T with the U of the secondary
  structure; RNA restraints are unchanged.
- `examples/namd_mdff` regenerated (version in the headers).

## 0.0.15 (2026-11-11)

### RNAdo planner: boxes keep apart, outlined connections

- A box dragged onto another stops `TILE_GAP` (20 px) short of it and slides along its edge, first across
  and then up or down, and jumps past once the pointer's place is free; Shift while dragging puts it
  anywhere, as every drag did before. *Duplicate* puts the copy in the nearest free spot (it was 30 px down and right,
  on top of the original); *Arrange* spaces each column by the boxes' heights (rows were 200 px whatever
  their size) and moves a note a box now sits on to the nearest free spot.
- Connections are drawn over a dark outline (2.6 px wider than the wire, round ends): light wires such as
  coordinates (rst7) and text were hard to see on the canvas and on the boxes.

### Missing programs reported before a step runs

- Before MDATK runs a script it checks the programs the script calls (its step declares them: the Amber MD
  engine, its MPI launcher and `cpptraj`; the Amber build's `tleap`, `parmed`, `ambpdb`, `cpptraj`; NAMD MDFF's NAMD, `python3` and, for
  the energy comparison, `sander`) in the
  environment the script gets (conda environment, setup file, setup commands). A missing program stops
  the step before it starts: `… not started: program not found: pmemd.cuda`, with which environment the
  scripts get (a terminal's, or an interactive shell's when MDATK was started from the menu) and how to
  set the program up; the same wording either way. A main script whose stages all run separately does not
  need the engine. A script that exits 127 has the missing command named the same way.
- **Setup file** (Environment, every step that writes scripts): a shell file sourced after the conda
  environment if it exists, skipped with a warning if not; the planner warns when it is missing on this
  computer or not an absolute path. Left empty, the scripts are unchanged. The *Setup commands* help
  explains `module` (a login-profile shell function) for RNAdo started from the menu.

### NAMD MDFF: every restraint of a fit is a plan setting

Three things that needed a `run.sh` editing `<step>_namd-mdff.sh` after every `workflow write` are now
settings of the step, listed by `mdatk workflow check` and the plan summary and stored in the project
file. Steps that use none of them write the same scripts and configurations as before (the embedded
preparation helper carries the new code).

- **Extra distance restraints** (`[[extra_bonds]]`, page *Extra distance restraints*): repeatable
  flat-bottom walls between two atoms given as `residue:atom` (topology number, `16:O3'`) or
  `chain:residue:atom` (as in the fitted model, `A:16:O3'`), with lower and upper wall and force constant,
  e.g. across a chain break the map does not cover. The script resolves the atoms from the topology and
  writes them as NAMD `extraBonds` `wall` lines into their own file (`…_extrabonds_….txt`), applied in the
  stages whose new *Extra distance restraints* box is ticked (the default); a missing atom stops it before
  NAMD runs. The planner checks the syntax and the walls, and resolves the atoms as soon as the topology
  (for chains, the coordinates) exists.
- **Positional restraints on residues** (`positional_residues`, beside *Positional restraints on*):
  `16-17` or `A:16-17, B:3`; only those residues get a non-zero B column in the restraint PDB. Empty holds
  every RNA residue, as before. A range that names no residue is an error in the planner and in the
  script, never a silent all-or-nothing restraint.
- **Continuation steps**: *Outputs for a continuation step* (turned on by connecting either output) writes
  the final coordinates of the whole system as an rst7 with the box (`…_fitted-system_….rst7`, output
  *restart*) and passes the topology on (output *topology*). A second NAMD MDFF step takes them as
  coordinates and topology and the first step's fitted model as its map-frame model, so a two-part fit
  is one plan. The planner reports coordinates connected with another topology as an error, and warns
  when the map-frame model is not the first part's fitted model.

### Other

- README: a wrapped inline code span put `<script>` at the start of a line, which GitHub reads as a raw
  HTML block: the rest of *Running steps* rendered as plain text.
- `examples/namd_mdff` regenerated (version in the headers, the helper's new code, the new option keys).

## 0.0.14 (2026-11-09)

### RNAdo: Cat-proof mode

- **Cat-proof mode**, a check box in RNAdo's header bar: while it is ticked, every key press and release in
  RNAdo's window, tool windows and dialogs is dropped where GDK hands events to GTK, so a cat on the
  keyboard types nothing and triggers no shortcut; the mouse keeps working and unticks it. The log counts
  the ignored keystrokes; the setting is remembered in the user settings file (which now keeps every
  setting when the recent projects list is updated).

### Amber build: DNA force fields and a mirrored L-DNA library

- **DNA force field** (*Force field*): OL24 (default), OL21 or OL15, sourced after the RNA force field when
  the structure has DNA (from the structure builder, whose model data now say `dna` / `l_dna` / `rna`, or
  an existing input PDB). Builds without DNA are unchanged. The naming step renames DNA too (`clean
  --dna`, new): DA5 / DA3 …, L-DNA LDA, LDA5, LDA3, LDAN … (also from the CCD's 0DA …).
- **L-DNA library, generated**: `LDNA.lib` + `frcmod.ldna` from the DNA force field's own library and
  parameter files, by the L-RNA generator with L-DNA settings: O5′ / O4′ / O3′ (OS) typed LS and the
  terminal OH typed LT, every term of their D twins repeated with mirrored dihedral phases (OL15 / OL21 ε
  and ζ, and OL24's δ and τ1, run through O3′ and O4′, so twinning O5′ / O4′ alone, as for L-RNA, would
  leave them unmirrored: up to 38 kcal/mol per residue in OL24). Checked for every unit of OL15, OL21 and
  OL24 (the dihedral energy of an L unit at the mirror coordinates equals its D unit's to 10⁻⁹ kcal/mol);
  with AmberTools installed the tests also compare tleap + sander energies of a D-DNA duplex and its
  mirror image. The former warning that L-DNA needs a library of one's own is gone (an error when no DNA
  force field is chosen).
- **Mg²⁺ terms of the twin types**: microMg / nanoMg pair terms for LS / LT (as OS / OH); for 12-6-4 a
  polarizability table `lj_1264_pol_mdatk.dat` with the twin types, passed to `add12_6_4 … polfile`.
  ParmEd stops on an atom type missing from its table, so **12-6-4 builds of structures with L-RNA failed
  at the ParmEd step** before this (the L-RNA types LD / LH / LE now get their lines too).
- **NBfix19 is kept off DNA**: with DNA in the structure, the ParmEd input gives the DNA atoms of NBfix19's
  types LJ types of their own (`addLJType` on the DNA residues) and its pairs name the RNA atoms only (no
  parentheses in the masks, which ParmEd's argument parser would join with the rest of the line). 0BPh is
  unchanged (on the plain types written for RNA and DNA alike, with a warning). Checked with ParmEd on a
  topology of RNA, D- and L-DNA residues merged into LJ types as tleap does. An own CP frcmod changes the
  DNA's O2 / OS too (a warning).
- **Citations**: OL15 (Zgarbová et al. 2015), OL21 (2021) and OL24 (2025) DNA force fields.
- **Fix**: the L-RNA generator module had its own `__main__` block, which ran before the settings the
  build script writes after it; the generated L-RNA helper was unaffected (it has no settings), the L-DNA
  one would have mirrored with the L-RNA rules.


### Scripts run from an RNAdo started from the applications menu

- **What `~/.bashrc` sets up reaches the scripts.** Started from the applications menu, MDATK has the
  desktop session's environment, which never ran `~/.bashrc`: a step whose *Conda environment* gives
  tleap found it, but `pmemd.cuda` from `source ~/pmemd26/amber.sh` (after the "not interactive: return"
  guard of `~/.bashrc`) was not found, though everything worked with RNAdo started from a terminal. Started
  without a terminal (no `TERM` and no terminal on its standard streams), RNAdo and `mdatk workflow run`
  now read the environment of an interactive bash once (`bash -i`, its output discarded) and run the
  scripts in it, with a line in the log; the variables MDATK sets (`MDATK_LOCAL`, `CUDA_VISIBLE_DEVICES`)
  still come last. When bash cannot give it (it fails or takes more than 30 s), a warning names the
  step's *Setup commands* as the way out. `MDATK_SHELL_ENV=1` / `0` forces it on or off.

## 0.0.13 (2026-11-07)

### Amber MD: per-stage dry trajectories, the production stage unbundled

- ***Production stage* is split into four stage options** (MD stages; those of a minimisation stage are
  ignored), so that a chained protocol can run on the cluster as a whole and still pass on only the frames
  meant for analysis: *Run in the separate script* (`separate`: Auto / Yes / No), *Pass the trajectory on*
  (`export`: Auto / Yes / No), *Dry trajectory label* (`dry`) and *Dry PDB of its last frame* (`dry_pdb`).
  Auto follows *Production stage* as before (the separate script with the step's *Separate production
  script*, the *Trajectory* output, and with *Dry, imaged production trajectory* `dry-prod.nc`); Yes and
  No override it for the stage, Yes also with *Separate production script* off. An annealing cycle in one
  node (heat1 300 → 340 K, hold1 at 340 K, cool1 340 → 300 K, relax1 at 300 K) with *Run in the separate
  script: Yes* on all four stages has its four pmemd runs in the separate script and none in the main
  script; with *Pass the trajectory on* and a dry label on relax1 only, only the 300 K frames go out and are
  dried. With *Separate production script* on and every production stage set to No, an info says that
  everything runs in one script.
- **Dry trajectory labels.** cpptraj images (`autoimage`) the trajectory of a stage with a label and strips
  *Strip mask (trajectory)* into `<project>_<step>_dry-<label>.nc` right after the stage's last segment,
  in the script that runs the stage. Stages that share a label are concatenated in stage order, every
  segment, into one file made after the last of them; each label is an output of its own (`dry_<label>`:
  *Dry trajectory relax1* for the label relax1 of stage relax1, *Dry trajectory relax (relax1, relax2)*
  for a label of two stages; data: its stages and label), and the first dry trajectory of each script
  writes the dry topology (`<project>_<step>_dry.parm7`). The label `prod` joins the step's dry production
  trajectory. A label holds letters, digits, `-` and `_` (`_` becomes `-` in the file name: `relax_1`
  writes `dry-relax-1.nc`, output `dry_relax_1`). Check errors: a label on a stage without trajectory
  frames (ntwx = 0), other characters, the reserved `pdb`, `topology`, `trajectory` and `pdb_…` (the
  names of the step's other dry outputs), a word that reads as true or false (`false`, `no`, `off` …), two
  labels that would write one file (`hot_1` and `hot-1`; `prod_` beside the dry production trajectory) and
  a dry copy that would write a stage's own trajectory (the label `relax` beside a stage named
  `dry-relax`). Labels refused for their characters, as reserved or as true/false words are no labels: no
  dry copy, no output.
- **A dry PDB of any MD stage's last frame**: `<project>_<step>_dry-<stage>.pdb`, stripped of *Strip mask*
  from the stage's final restart right after the stage, with an output of its own (`dry_pdb_<stage>`, *Dry
  PDB of heat1*), e.g. the structure at the top of a heating ramp. It needs no trajectory frames. The
  step's *Dry PDB before production* still strips the last restart of the main script into `dry.pdb`.
- **Stage dry copies are written as `<file>.part` and renamed once complete**, so a copy cut off by the
  stop button or a wall-time limit never counts as made: the main script, whose waiting check also tests
  the dry copies the separate script makes, keeps waiting, and *Check previous runs* calls the run partial.
  The main script's stages before the separate script are not run again once it has finished, so their
  dry copies come after that part, each made when one of its stages' pmemd ran (`STAGES_RAN=1` right after
  pmemd) or when it is missing (asked for later) or older than the output of one of its stages
  (`dry_out_of_date`); a dry production trajectory of such stages is made the same way.
- ***Dry, imaged production trajectory* keeps its meaning**: one `dry-prod.nc` of the production stages
  with a trajectory, now only those without a dry label of their own, plus the stages labelled `prod`.
  Steps that use none of the new options are written as before (`tests/test_golden.py` unchanged; the
  0.0.12 scripts of a `dry_traj` step, with and without the separate script, pinned by hash):
  `dry-prod.nc` and `dry.pdb` keep the lines 0.0.12 wrote where 0.0.12 wrote them, without `.part`.
- **The separately run stages must follow one another.** A stage of the main script between two of them
  is an error, as the later one would start from a restart that the main script writes only after the
  separate script: `stage hold1 runs in the main script between stages of the separate script: stage cool1
  would start from a restart that the main script writes only once the separate script has finished, so
  neither could finish; set 'Run in the separate script' to Yes for it, or move it before or after the
  separately run stages` (a minimisation, which always runs in the main script, can only move). The same
  error now covers *Production stage* on stages that are not next to each other, which 0.0.12 wrote
  without a word, and the production stages of the GROMACS step. A separate script that runs stages other
  than production stages is titled *Amber MD stages run separately*, and its waiting line says "the
  separately run stages".
- **The outputs follow the stage options.** *Trajectory* carries the stages passed on (data `stages`).
  With *Pass the trajectory on* on Auto everywhere and no production stage with frames it carries the last
  MD stage with a trajectory, as before; once a stage says Yes or No, only the stages asked for go out, so
  No on an annealing cycle's relaxation never passes on its cooling ramp instead. Yes on a stage with
  ntwx = 0 is an error, and the warning for a production stage without frames names the stage the
  output carries instead (`stage relax1: production stage without trajectory output (ntwx=0): the
  'Trajectory' output carries stage cool1 instead`, or `the step passes no trajectory on`). With Auto
  everywhere, a warning also says when the last MD stages write no frames and an earlier stage goes out
  in their place (`stage relax1 writes no trajectory frames (ntwx=0), so the 'Trajectory' output
  carries stage cool1 instead`); the scripts are as before. *Dry final PDB* is
  offered only when some stage runs in the main script, *Dry topology* and *Dry trajectory* only when such
  a file is written, so the outputs offered and the files written agree: a step whose every stage runs
  separately no longer offers a dry PDB it never writes. *Final restart* records the temp0 of the last
  stage when that is an MD stage, for the ramp check of the Amber MD step it feeds.
- ***While the separate script has not finished***, a new option of the Amber MD step and of the GROMACS
  step with *Separate production script*: *Exit status 75* (as before) or *Exit 0 + .waiting file*. In
  the second mode the main script writes its WAITING line into `<main script>.waiting` and exits 0, so a
  batch chain (`sbatch --dependency=afterok`) is not cancelled; the file is removed when the script starts
  and when it finishes. RNAdo and `mdatk workflow run` report the step as waiting either way and do not
  start the steps after it (`workflow run` still exits with 75), and the plan's master script stops after
  such a step with exit status 0: `if [ -e "<script>.waiting" ]; then echo "WAITING: <script> waits for
  its separately run script; run that, then this script again" >&2; exit 0; fi`.
- **The main script runs again after its separate scripts.** With *Also run the scripts marked 'run
  separately'* (`--include-separate`) a step's separate scripts run after its main script, and then the
  main script once more for the rest of the step (the stages after the separate ones, the dry copies made
  at its end, the `.waiting` file removed), before the steps that read from it. It does not run again when
  its first run found the separate scripts finished, nor when it was written before the waiting check; a
  line says why.
- **Ramp warnings know the temperature a stage starts from.** The warning for a ramp on a continued run
  compares tempi with the temp0 of the previous MD stage, for the first stage with that of the input
  restart when an Amber MD step wrote it: none when they match (a heating ramp from 300 K after a 300 K
  equilibration, a cooling ramp from the temperature held before it), `stage heat: the ramp starts at tempi
  = 310 K, but stage eq ended at 300 K` (or `… but the input restart ended at 300 K`) when they differ,
  for heating and cooling ramps alike. When that temperature is not known, a heating ramp gets the old
  warning (`a ramp from tempi on a continued run starts below the current temperature`) and a cooling ramp
  none. *MD stages use different temperatures* is not given when every change of temp0 is a ramp from the
  previous stage's temp0 (after an Amber MD step that ended at 300 K, the annealing cycle above checks
  without a warning), and *tempi is ignored when velocities are continued* is no longer given for a ramp,
  which starts at tempi.
- **Project files** save the stage keys `separate`, `export` (`"auto"`, `"yes"`, `"no"`), `dry` and
  `dry_pdb` and the step's `waiting_exit` (`"status"`, `"file"`) with their comments. Written by hand, `dry
  = true` names the label after the stage (`false`: none), and `separate` / `export` = true / false read
  as Yes / No.

### Planner: folder tags, a record of the step folders

- **Folder tags.** A step can carry a folder tag (*Folder tag* in the details pane, after *Title* and
  *Step*; `folder_tag` of a `[[workflow.nodes]]` entry, saved only when set), which is added to its folder
  name: `03_amber-md_model12/` instead of `03_amber-md/`. Parallel branches of one plan no longer write
  into `01_amber-build/`, `04_amber-build/` … with nothing on disk saying which model is which, and a
  branch added later changes the folders of no other branch. The box shows the tag as a badge tinted like
  its header, left of its cores and GPUs; the step's title carries it in logs, messages, the step log, the
  master script, the summary and `workflow status` (`03 · production model12 · model12`), so steps that
  share a number can be told apart. ASCII letters and digits, with `-` only between them: another
  character is a check error that suggests a tag (`folder tag 'model 12': use ASCII letters and digits,
  with '-' only between them (e.g. 'model-12'); it is added to the step's folder name`), and so are two
  steps that would write into one folder (`… would write into the same folder 99_amber-restraints_Model13/
  with the same names: give one of them another folder tag or step number`), also through tags that differ
  only in case (`… would write into 09_amber-md_Model13/ and 09_amber-md_model13/, one folder on a file
  system that ignores case (macOS, Windows): give one of them another folder tag`). A tag on a step that
  writes no files is a warning (the entry, otherwise greyed out for such a step, stays editable so the tag
  can be cleared), and in a plan without step folders an info (the tag then names only the folder its
  completed runs move into, `superseded/03_amber-md_model12/`). File names keep their four parts,
  `<project>_<step>_<tool>_<time>.<ext>`, which the readers of earlier runs, the stamp globs of custom
  scripts and the run audit's `farfar2-rNN` log names rely on. Changing a tag changes the folder the step
  writes into and looks in for earlier runs; files already written stay where they are. Untagged steps
  keep their folders and messages, and a project without tags is saved as before.
- **Steps that write no files have no folder** (existing files, notes, the MDATK analysis box; MDATK never
  created one for them): the details pane says *No folder: this step writes no files*, for the other steps
  *Folder: 03_amber-md_model12/* (*the plan folder (no step folders)* without step folders).
- **Every write records what the folders are.** `mdatk workflow write` and every write of the plan in
  RNAdo (the planner logs `Manifest: <path>`) rewrite `<plan folder>/MANIFEST` from the plan, also when
  only some steps are written: a tab-separated table under the header line `step folder node tool title
  folder_tag inputs holds`, one line per step in plan order (notes left out, `-` for an empty cell):
  number and folder (`-` for a step that writes no files, `.` in a plan without step folders), node id,
  step type, title, folder tag, the input files (`port=path`, joined by `; `; an existing file's line names
  its file) and what the step's folder holds (`this step`, or `this step (node id only)` when only the node
  id says so; the step its `MDATK_step.toml` names instead, e.g. `n4 'production model12' (step 03,
  written 2026-11-07 21:21)`; `unknown (no MDATK_step.toml)`; `-`). Each step folder a
  write puts files into gets `MDATK_step.toml` (format `mdatk-step-folder`, commented): the MDATK version,
  the time of writing, the project, step number, folder, node id, type, title, label, folder tag and time
  stamp. It is not part of the step's runs: it stays when a completed run moves aside, and the run's
  `manifest.toml` keeps what it said under `[written_by]`. The stand-alone wizard (`workflow generate`)
  leaves MANIFEST alone, and a plan without step folders gets no identity files. Neither record is in
  `WriteReport.written` (`WriteReport.manifest`, `.identity`), so the golden test sees the same files; the
  JSON of `workflow write` gains `manifest`, that of `--dry-run` `records`. A record that cannot be written
  gives a warning (`WARNING  MANIFEST / MDATK_step.toml not written: …`, `records_error` in the JSON), not
  a failed write. The namd_mdff example generator leaves both out (this machine's paths, the time of
  writing), so the shipped example regenerates unchanged.
- **`mdatk workflow manifest -p PROJECT [--tree DIR] [--table] [--json]`** (`rnado manifest`) matches the
  plan's steps to the step folders of an output tree (default: the plan folder) and to the runs moved into
  their `superseded/`. A folder belongs to the one step of the plan with the type and folder tag its
  `MDATK_step.toml` names, else to the one with its type, folder tag and title (titles count where both
  have one; another project name means another plan's files). The node id only confirms that, or tells
  apart steps that agree on all of these (*by node id only*, with a note), as a plan made again from
  scratch numbers its ids afresh. A folder without `MDATK_step.toml` belongs to the one step with its type
  and the folder tag in its name. Records that disagree (the identity file and the folder's name, the
  folder tag and the title, the node id and the rest) pick no step. Each step is `this step's`, `not there;
  its files are in 03_amber-md_model12/ (step 03, by folder tag)`, `holds another step's files: …, now 09 ·
  production model12`, `holds files no step can be told for: …` or `there, without MDATK_step.toml`; the
  folders of no step follow, and the exit status is 1 when a step's folder holds another step's files or
  files no step can be told for. `--json` for scripts (per step `state`, `matched_by`, `node_id_agrees`,
  `doubt`, `owner`, `differs`; `conflicts`, `by_node_id_only`); `--table` prints the MANIFEST a write of
  every step would leave. A plan made again with two branches put in front (twelve steps renumbered, node
  ids afresh) finds every old folder: tagged steps by folder tag, untagged ones by title, and the six steps
  that took over the old numbers are reported as writing into folders that hold another step's files.
- **The planner checks the folders before it writes.** Each resolve reads every step folder's
  `MDATK_step.toml`; a step whose folder holds another step's files, or files no step can be told for,
  gets a warning: `03_amber-md/ holds the files of 03 · production model12 (node n4, written …), now 09 ·
  production model12: writing this step puts its files beside them and moves a completed run there aside
  as this step's; give it a folder tag or another step number` (a step renamed since it was written: `…, or,
  if it is that step under a new title, write it again`). *Check previous runs* and `workflow status`
  report such a run as `not this step's run: …` and do not offer it: no tick on the box, *Use this run*
  greyed out, `workflow status --adopt` refuses it with a line (`--json`: `held`). The question before
  runs move aside, the CLI's lines and the step log say whose run it is.
- **Step ids are never given out twice**: a new step's id follows the highest one given out so far, which
  the project file keeps (`[workflow] last_node`, saved once a step is added; old files load and save
  unchanged). Step numbers never change on their own: a new step gets the number after the highest one in
  the plan (the numbers of deleted last steps come back) and a template's steps are numbered after the
  existing ones.
- **`--step` of `workflow write`, `run` and `status`** takes a step number (every step with it), a step
  folder (`03_amber-md_model12`) or a node id (`n4`).
- **Header comments of the TOML files MDATK writes** put each line of a header item on a comment line of
  its own, control characters replaced: a step title with a line break made a moved run's
  `manifest.toml` invalid TOML (and would have done the same to `MDATK_step.toml`).

### RNAdo window

- **Select all steps and Clear selection.** Two new buttons in the plan's tool bar, before *Write all
  files*, tick or untick the box of every step that writes files: the steps *Write selected steps (N)*
  and *Run selected steps (N)* act on, as the canvas menu's *Tick all steps* / *Untick all steps* do.
  *Clear selection* is greyed out while no step is ticked.
- **The tool rows fit a narrower window.** The plan's tool bar and its naming bar (*Project*, *Time
  stamp*, *New stamp*, *Step folders*, *Move completed runs aside*, the folder and *Change…*, *CPU cores*,
  *GPUs*, *At once*) are groups that move onto a further line when the window is narrower than the row
  (`widgets.flow_row`), instead of making the window wider: RNAdo opened 1547 px wide instead of at its
  default size (1400 px), and now goes down to 1065 px (GTK's default theme). The naming bar's entry,
  buttons (*New stamp*, *Change…*), spin buttons and combo box keep their height (34 px): they stretched
  to that of a check-button label wrapped onto two lines (55 px) when the window opened narrower than the
  full row.
- **The Open drop-down shows its items.** In RNAdo and in the analysis window, *Open*'s drop-down (the
  recent projects and *Browse…*; in the analysis window the demo project too) opened as an empty grey box
  (50 × 8 px): GTK pops a menu button's menu up before the button's *toggled* handlers run, and the menu
  was filled there. It is now filled when the window is made, when the pointer reaches or presses the
  button and after it closes (`projectui.keep_open_menu_filled`), so it opens with its items and the
  recent projects of that moment.

### Structure builder: B-form DNA helices

- **`mdatk build helix --na dna`** (`--nucleic-acid`; *Nucleic acid: DNA (B-form)* on the builder
  window's *Ideal helix* page and in the planner step) builds ideal B-form DNA of either hand: Watson-Crick
  duplexes (the complement, or an explicit partner 5′→3′ with mismatches and G·T wobbles) and single
  strands, with the chain, numbering, name, 5′-phosphate and hydrogen options of the RNA helix. Other
  pairings and triplexes stay RNA only (an error for DNA; the window greys them out). U is read as T,
  with a note. RNA builds are unchanged: 705 hashes of RNA helices, renamings, mutations, clean-ups and
  command-line runs are the same before and after.
- **The Arnott B-DNA fibre monomer** (the `$ABDNA` table, "ARNOTT BDNA MONOMER UNIT", of AmberTools'
  `dat/leap/parm/nucgen.dat`, embedded; Arnott & Hukins 1972, new reference `arnott1972dna` and resource
  `arnott-bdna`, cited by every DNA build) on NAB's B-DNA screw, 36.0° and 3.38 Å per residue (10 bp
  per turn), with the axis (z) and dyad of the A-RNA helix: C3′-exo sugars (pseudorotation phase 192°),
  χ −98°, C1′–C1′ 10.9 Å, O3′–P 1.60 Å. The L helix is its exact mirror image. The header (`REMARK 951
  MDATK IDEAL B-FORM DNA …`), the notes and the step-log title (`Ideal B-form L-DNA helix GGCAT`) say
  what was built.
- **Each phosphate turned 6° about O3′–O5′.** As published, the monomer's backbone (ε 155°, ζ −95°) puts
  OP2 of every nucleotide 2.69 Å from C2′ of the one before (1.91 Å from its H2″), a heavy-atom clash of
  the model check at every step. The builder turns P, OP1 and OP2 by 6° (`DNA_PHOSPHATE_TURN`; the table
  stays as published) about the line O3′(i−1)–O5′(i), a crankshaft that keeps O3′–P (1.595 Å), P–O5′,
  the O3′–P–O5′ angle (101.5°) and the PO2 group: C2′(i)–OP2(i+1) 2.88 Å, C3′–O3′–P 123.2° and P–O5′–C5′
  115.9° (published 119.4° / 118.8°; 2.9 and 3.1 standard deviations from the 119.7 ± 1.2° and
  120.9 ± 1.6° of Parkinson et al. 1996), ε 155°, ζ −91°, α −53°, β −143°. 6° is the smallest whole
  turn that keeps every heavy-atom contact of the phosphate 0.05 Å outside the model check's clash
  distance (at 5° C2′–OP2 is 0.37 Å inside van der Waals contact, a clash from 0.4 Å); clearing H2″–OP2
  for the hydrogen check as well (2.24 Å) would take 10°, which makes both angles validation outliers
  (125.8° and 113.8°: 5.1 and 4.4 standard deviations). A note and `REMARK 951 PHOSPHATE TURNED 6 DEG
  ABOUT O3'-O5' (C2'(I)-OP2(I+1) 2.88 A)` say so. The model check finds no heavy-atom clash in
  Watson-Crick duplexes, single strands and G·T wobbles (all 16 neighbour contexts, the G on either
  strand) of either hand; its hydrogen contacts (reported only, as for the A-form RNA) list H2″(i)…OP2(i+1)
  at 2.11 Å, the fibre model's own H1′(i)…H5′(i+1) at 1.84 Å and, before a thymine, its methyl 1.94 Å
  from H2″ and 2.47–2.48 Å from C6 / C8 of the 5′ neighbour.
- **Hydrogens** (`--hydrogens`): the C2′ methylene of the 2′-deoxyribose as IUPAC and Amber's DNA
  libraries name it, H2″ cis to O3′ and to H1′ (2.27 Å from it) and H2′ trans to O3′, and a staggered
  thymine methyl H71–H73 on C7 (C4–C5–C7–H 180°, 60°, −60°).
- **G·T wobbles** of an explicit partner are turned in their plane about C1′ like the A-form's G·U
  (`DNA_WOBBLE_TURN`: G −10.1°, T 3.5°, fitted to keep both bases clear of the sugars and the
  neighbours): G O6–T N3 2.73 Å, G N1–T O2 3.14 Å.
- **Mutations of DNA residues** (`mdatk build mutate`, the *Mutate* page): the base of the B-DNA monomer
  (A, C, G, T; U is read as T, and T on an RNA residue is an error), the name pattern kept (DA5 → DT5,
  0DA → 0DT, LDT3 → LDA3); a compensatory partner gets the DNA complement (`--wobble` keeps a G·T pair),
  and a partner of the other nucleic acid is left as it is, with a note.

### DNA and L-DNA residue names

- **Every scheme names DNA** (`pdbtools.scheme_name(..., sugar="dna")`): D-DNA DA DC DG DT (`amber`:
  DA5 / DA3 at the chain ends, DAN for a single residue, the units of AmberTools' DNA libraries); L-DNA
  the CCD's 2′-deoxy-L-ribonucleotides 0DA 0DC 0DG 0DT (default, `ccd`, `rosetta`; `pdb`: HETATM; the
  CCD has no 5′/3′ variants of DNA) and, in the `amber` scheme, MDATK's own LDA LDC LDG LDT, LDA5 /
  LDA3 / LDAN … in the pattern of Dudek & Trylska's L-RNA names: AmberTools ships no L-DNA library, so
  tleap needs units of these names, which a note says. `standard` writes DA … for both hands, with the
  warning that the names no longer record the hand.
- **0DA and 0DT carry their components' atom names.** The CCD spells some atoms of these two its own
  way: 0DA's adenine N9A, C8A, N7A, C5A, C6A, N6A, N1A, C2A, N3A, C4A (H8A, H2A, HN61, HN62; H2P for a
  protonated OP2) and 0DT's methyl carbon C5M (`pdbtools.CCD_ATOM_NAMES`); 0DC and 0DG use the standard
  names. `write_pdb` writes the component's names for every residue named 0DA / 0DT (builds, mutations,
  chimeras, clean-ups), so that Coot and Phenix find every atom in the dictionary, and `read_pdb` reads
  them back as the standard names (N9, C8 … C7), so every reader of a parsed structure (`Residue.coords`,
  `infer_base`, the model check, LINK matching, mutations, the base-pair engines, interfaces,
  annotation, stacking, the molecule view) finds them where it looks; a file with the standard names
  there is read the same, with a note, and written with the component's. LDA … keep the standard names.
- **`mdatk pdb clean` renames RNA only.** Every DNA name above (0DA …, LDA, LDA5, LDA3, LDAN …) is
  recognised on input, but DNA residues keep their names in every scheme, with a note that counts them
  ("N DNA residue(s) keep their names: the PDB tools rename RNA only …"; a file of DNA alone no longer
  gets "Residue names already follow the … scheme"), so the PDB preparation of the Amber build keeps
  DNA names as before; the builder names DNA itself.

### D/L chimeras

- **`mdatk build chimera --design "…"`** (`mdatk/chimera.py`; the *Chimera* page of the builder window,
  mode *D/L chimera* of the planner step) joins ideal helices of the builder, each of its own hand and
  nucleic acid (A-form RNA, B-form DNA), through strand 1: by a phosphodiester (3′-5′, 5′-3′) or by a
  phosphate that bridges two 3′ or two 5′ ends (3′-3′, 5′-5′). A design is one line, `SEGMENT LINK
  SEGMENT [LINK SEGMENT …]`: a segment `HAND[-NA]:SEQUENCE[/PARTNER]` (HAND D or L, NA RNA or DNA in
  either case, else `--na`; PARTNER `auto` or nothing for the Watson-Crick complement, `none` or `-` for a
  single strand, or the partner 5′→3′ with mismatches and wobbles), a link `3'-5'`, `5'-3'`, `3'-3'` or
  `5'-5'` (also `3-5`, `35`, `3'5'`, typographic primes). A link's first end is the free end of the strand
  built so far: segment 1 is read 5′→3′ unless the first link starts at 5′, and after a link that ends at
  3′ the next segment is read 3′→5′. `D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC` is 5′-D-RNA(6)-p-L-RNA(6)-3′,
  `D-DNA:GGCAT 3'-3' L-DNA:GGCAT` 5′-D-DNA(5)-3′p3′-L-DNA(5)-5′, `D:GAUC/none 5'-5' L-DNA:GATC`
  3′-D-RNA(4)-5′p5′-L-DNA(4)-3′, `D-RNA:GGCC 3'-5' D-DNA:GGCC` an RNA-DNA strand of one hand
  (`chimera.describe`). An error names the token or the segment, and a link at the wrong end the links
  that fit ("link 2 (5'-3') starts at a 5' end, but the free end of segment 2 (L-RNA:GCC, read 5'->3'
  after link 1 3'-5') is its 3' end: use 3'-5' or 3'-3'"). `chimera.check_chimera` reads a design without
  fitting it: the strand, the pairs of every segment, the atom count, the chain ids and a design too long
  for the PDB coordinate columns.
- **The junction fit.** Segment 1 stays as the builder builds it; every next segment is placed as a
  rigid body on the structure built so far: O–P 1.60 Å, C–O–P 119.7° and O–P–O 104° (the targets of the
  builder's backbone closure, Parkinson et al. 1996), the end pairs stacked 3.6 Å apart (a weak wish at
  a bridge, where the ends meet head to head). The residue that carries the P of a phosphodiester gets
  its OP1 / OP2 rebuilt from P, O3′ and O5′ in every step, as the builder builds a phosphate (P–OP
  1.485 Å, OP1–P–OP2 119.6°, so O3′–P–OP about 108°; OP1 named by the residue's hand), so that the O3′
  cannot land on an OP or invert the P; a DNA residue there may turn its γ and β as well, pulled back
  towards the B-form (a prior of 0.3 per radian), an RNA one stays rigid. A 3′-3′ / 5′-5′ link adds a
  free phosphorus bonded to both O3′ (O5′), its OP1 / OP2 built the same way. Contacts are scored for
  pairs four or more bonds apart through the junction, with the segments' hydrogens whether or not they
  are written (the heavy atoms are the same either way): heavy atoms 3.2 Å from every atom already
  placed, 3.0 Å four or five bonds apart (3.2 Å between two DNA residues), never closer than the model
  check's clash distance plus 0.1 Å (C–C 3.1, P–C 3.2 Å); hydrogens 2.1 Å from hydrogens and 2.4 Å from
  heavy atoms; a bridge 2.9 Å from every atom but its two oxygens and their carbons. 18 turns about the
  previous segment's axis × 2 tilts (7 for a turning or bridged link) are fitted to the junction terms
  alone, and the 8 lowest in the full cost, one per pose, are refitted with the contacts. The design and
  its mirror image (every hand flipped) are both fitted and the lower cost is written, as it is or as the
  exact mirror image, so a design and its twin give exact mirror images, hydrogens included. A process
  keeps the fits of the last 64 designs (`chimera._FITS`), so that the RNAdo window builds a design again
  with other names or hydrogens without refitting. With `--phosphate5` a partner strand's 5′ end at a
  junction keeps a 5′-OH (its phosphate would stand in the way of the next segment's end pair), with a
  note.
- **What is written.** Strand 1 is split into chains at the bridges, each written 5′→3′, then the
  partner strands in segment order: chains A, B, C … (`--chains`, one id per chain;
  `chimera.chain_count`), residues numbered from 1 in each. A bridging phosphate is a residue PO2 (P,
  OP1, OP2; HETATM, ATOM in the standard scheme), a TER segment of its own after the run before it with
  that run's chain id and the next number, so that FASTA and SEQRES leave it out; LINK records give its
  two O–P bonds and CONECT records its four bonds. Every residue is named for its hand and nucleic acid
  in the chosen scheme; terminal variants only at the free strand ends (the residues bonded through a
  junction get internal names), OP3 only on free 5′ ends, HO5′ / HO3′ only on free hydroxyl ends. The
  model is centred on its heavy atoms; a design whose segments end to end would leave the PDB coordinate
  columns (2000 Å for a centred model) is refused before any fit. The header names the design, every
  segment and every junction (`REMARK 951 MDATK CHIMERA …`, `SEGMENT`, `JUNCTION` with its bonds and
  angles, `RIGID-BODY JUNCTION: MINIMISE BEFORE PRODUCTION`).
- **Notes and warnings:** per junction its bonds and angles (O3′–P–OP1 / OP2 too), the γ / β turns of a
  DNA residue, the distance of the end pairs, the closest heavy-atom contact between the segments, that
  of a hydrogen (`--hydrogens`) and that of the bridging phosphate; which fit was written (the design's
  own or its twin's mirror image, with both costs); the pairs and wobbles of every segment, the names
  and, with DNA, the turned B-DNA phosphates. A junction of the written model off its targets (an O–P
  bond by more than 0.05 Å, an angle by more than 10°, a phosphodiester's end pairs more than 2.5 Å
  beyond the stacking, a pair more than 0.1 Å inside its contact distance) gets `WARNING: junction k
  (link) did not close: …; fit cost …` (`D:GC 3'-5' L:A 3'-5' D:GC`: its end pairs 6.87 Å apart). These
  are starting models to be minimised.
- **Amber hints.** tleap has no unit for PO2 and does not read LINK records: with `--scheme amber` a
  WARNING says what it needs, a PO2 unit (P, OP1, OP2; MDATK writes none) loaded before `loadpdb` and the
  `bond` commands for the LINK atoms after it, numbered as tleap numbers residues, in file order across
  the chains (`bond m.6.P m.5.O3' (A:6 P - A:5 O3'); bond m.6.P m.11.O3' (A:6 P - B:5 O3')` for
  `D-DNA:GGCAT 3'-3' L-DNA:GGCAT`), and that the residues bonded to a 5′-5′ bridge have internal names
  but no 5′-phosphate of their own, so their units must not add one. L-DNA needs units of MDATK's names
  LDA … (AmberTools has none, nor has the generated L-RNA library), and the Amber build step loads RNA
  force fields only. Its PDB preparation keeps no LINK records but keeps a bridging PO2: *Remove
  5′-terminal phosphates* removes the 5′-phosphates of nucleotides only (before, it removed the PO2 as
  the first residue of its TER segment and tleap built the strands unconnected; now tleap stops at the
  PO2 until a unit is listed). The planner warns that an L-DNA input has no units in the generated
  L-RNA library. The bond commands follow tleap's syntax and were not run with tleap.
- **Command line, planner, RNAdo.** `mdatk build chimera --design D [--na rna|dna] [--scheme S]
  [--no-terminal-names] [--phosphate5] [--hydrogens] [--chains A,B,…] -o OUT [-p PROJECT]`, logged as
  `Chimera <strand>` (the design as typed when it does not parse, so that a failure is logged too) and
  citing the Arnott fibre model of each nucleic acid it uses; the planner step's mode *D/L chimera* and
  the builder window's *Chimera* page are under *Planner and refinement* below.

### Model check: LINK records are bonds

- **LINK records add the bonds the polymer order does not imply** (the PO2 of a chimera's 3′-3′ / 5′-5′
  link): the two atoms of every record that are both in the model (the residue by chain, number,
  insertion code and name, the atom by its standard name, first altloc) are bonded, so the clash and
  hydrogen checks leave out the atoms up to three (hydrogens: four) bonds apart through it and a
  bridge's 1.6 Å bonds are no clashes; an oxygen bonded through one (the bridge's O3′ / O5′) is an ester
  oxygen, no hydroxyl donor. Records after the coordinates count too. Not used, with a note that counts
  them: a record that names an atom the check leaves out or does not find, or an ion (the ion check
  measures metal coordination), and a record to a symmetry mate (its two symmetry operators differ: the
  second atom is in a copy the crystal makes), which the PDB tools still follow by name.
- **The links check measures them** (also `--checks links` alone; `modelcheck.link_record_bonds`): the
  bonds are listed with their lengths in the text (with the clashes, or the backbone without the clash
  check) and the JSON (`clashes.link_bonds` / `links.link_bonds`, `link_records_unused`,
  `link_records_mates`); one longer than `--link-fail` (3.0 Å) is a warning (`2 LINK bond(s) longer than
  3 A (…)`), never a gate, so a model passes or fails as before. Models without LINK records get the
  reports they got.

### PDB tools: LINK records follow the residues

- **LINK records follow their residues** through every operation that renames, renumbers, re-chains or
  removes residues (`pdbtools.follow_links`: `convert_names`, chain restore / split / combine / order,
  renumbering, `--strip-h`, `--drop-virtual`, `--strip-5p`, `to-lrna`, `mdatk build mutate`). Each record
  is resolved once, before the operations, to the first residue in file order with its chain, number,
  insertion code and name that has the atom (as the model check bonds it); afterwards only the residue
  columns of an end whose residue changed are rewritten, in place (the atom names, altlocs, symmetry
  operators and length stay; an atom name changes only for a residue renamed to or from 0DA / 0DT), with
  a note. A record whose residue or atom is gone is dropped, one that never matched is kept as it was,
  each with a note, and a WARNING names an end that now shares its id with an earlier residue (chains
  combined without renumbering). LINK lines after the coordinates are read and followed where they are.
  Models without LINK records give byte-identical output. So `mdatk pdb clean --scheme amber --renumber`
  of a chimera leaves a model in which the model check finds both bonds of the bridge.
- **LINK-bonded chain ends keep internal names.** `convert_names` (clean, to-lrna) names a segment end
  whose O3′, or P / O5′, a LINK record bonds to another residue (not its own 5′-phosphate residue, water,
  an ion or a symmetry mate) as an internal residue, as the builder does, with a note: cleaning a
  3′-3′ / 5′-5′ chimera into `amber` or `ccd` gives the names the builder writes in that scheme (A, LA at
  a 3′-3′ bridge, not A3, LA3). For `amber` a WARNING names the residues bonded through O5′ that have no
  5′-phosphate of their own.
- **`--strip-5p` keeps a LINKed phosphate**: one whose P a LINK record bonds to a residue other than its
  own nucleotide (the 5′-5′ PO2 of a chimera, a strand's phosphate bonded to another strand's O3′) is a
  link, not a 5′ end, and stays, with a note; records on phosphate oxygens (metal coordination) do not
  count.
- **Sequences leave out phosphate-only residues**: FASTA, SEQRES and `pdb check` skip non-polymer
  residues made only of phosphate atoms (a PO2 bridge, a lone 5′-phosphate); they stay in
  `other_residues`.
- **SEQRES names have three characters**: a four-character nucleotide name (MDATK's LDA5, LDG3 …) and
  MDATK's three-character Amber-style L-DNA names (LDA, LDG …: in the CCD, LDA and LDT are other
  compounds) are written as their CCD components (0DA, 0DG …), any other long name as UNK with a
  WARNING, with a note; the residue names themselves stay.
- **A detergent named LDA is no nucleotide.** In the CCD, LDA is lauryldimethylamine N-oxide and LDT a
  ligand without a sugar (as LA, LU and RA are ions): the readers that see the atoms (`nucleotide`, the
  model check, the base-pair engines and analysis, interfaces, the sequence panel through the trace's new
  `backbone` flags) take such a name for a nucleotide only when the residue has a backbone atom (a primed
  name or P), so a detergent LDA stays out of the sequences and the pair search.

### Planner and refinement: the structure builder step

- **Structure builder (MDATK)**, mode *Ideal helix*: *Nucleic acid* (*RNA (A-form)* / *DNA (B-form)*,
  before *Sequence*); for DNA the pairing, triplex and third-strand options are greyed out, the command
  gets `--na dna` (RNA command lines are unchanged), the script is titled *Ideal B-form DNA helix* and the
  box *D-DNA helix GGCAT*, and a Watson-Crick DNA duplex feeds the secondary-structure output (T read as U:
  A·T and G·T have the hydrogen-bond atoms of A·U and G·U that the Amber, NAMD and Phenix restraint
  steps use; the `.secstruct` file keeps the T). New mode *D/L chimera* (section *D/L chimera*: *Design*,
  *Default nucleic acid*, optional *Chain ids*): no inputs, the PDB out, `build chimera --design '…'`
  (the design on one line, quoted for bash: its primes and spaces arrive unchanged), the checks of
  `chimera.check_chimera` (the chain ids too), the box *chimera 5′-D-RNA(6)-p-L-RNA(6)-3′*, the citations
  by nucleic acid. Residue names, terminal names, 5′-phosphate and hydrogens moved to a page of their own,
  *Names & atoms*, shared by both builds (same keys: projects load as they were). Chain ids that start
  with `-` are written as one word, `--chains=-,B`, which argparse would otherwise take for an option.
- **The builder's port data**: the PDB tells the steps it feeds the hand (`chirality`: D, L, or `mixed`
  for a chimera of both hands), whether it has L-RNA (`l_rna`) and what was built (`build`: helix or
  chimera). The refinement steps ask for L-RNA restraint dictionaries (0A5 / 0A3 …) and the Amber build
  generates its L-RNA library only with L-RNA ("the model is L-RNA", "the model has L-RNA residues (a
  D/L chimera)"); L-DNA needs neither. The model check expects the hand of a helix or a one-hand chimera
  ("expected hands from the builder's L chimera: L *"); a D/L chimera has no single hand, so its hands
  are reported, not checked, until its model exists when the plan is written.
- **Refinement knows L-DNA.** 0DA 0DC 0DG 0DT are CCD entries (an info line, no 'not recognised'
  warning; they have no 5′/3′ variants that would need dictionaries). DNA names the CCD lacks (DA5 /
  DA3, LDA …) and L-DNA sugars with D-DNA names get a warning whose fix works: rename them to DA, DC, DG,
  DT (L-DNA: 0DA, 0DC, 0DG, 0DT), since `mdatk pdb clean` renames RNA only, or build them with *Residue
  names: CCD for Coot / Phenix* (`--scheme ccd`).
- **The RNAdo builder window**: *Nucleic acid* on the *Ideal helix* page (DNA greys out *Pairing*,
  *Triplex* and the third strand, showing the Watson-Crick B-form duplex they build, and *Residue names*
  lists the DNA names); a new *Chimera* page after it: the design (its tooltip gives the grammar and three
  examples), the default nucleic acid, optional chain ids, names and atoms, and an output named after the
  design next to the project file (`chimera_D-RNA6_p_L-RNA6_c1e9cc.pdb`: the layout and six hex digits of
  the design, so that two designs of one layout get two files) until you choose your own. *Check* reports
  the design and the chain ids with the words of the command line and the planner; *Write PDB* fits in
  the background with a progress bar, asks before it replaces an existing file it suggested (on the
  *Mutate* and *Fit to map* pages too), and logs the build as the command line does, its summary led by
  the design (`Design: D:GC 3'-3' L:GC (default nucleic acid RNA; chains P,Q,R,S; residue names
  amber)`). *Cancel* stops the chimera fit and the density fit alike: "Cancelled: … nothing was written.",
  logged as *cancelled* (a cancelled density fit was logged as *failed*).

### Output log of each step

- **Every script run leaves `<script>.log` beside it** (`mdatk.workflows.runner.StepLog`): what it
  printed (standard output and error, written as it comes), between a start line with the date and time
  and the command, and a closing line with the date and time and the outcome - `==== Step completed
  successfully - <date> <time> (exit status 0)` when the step completed, else *Step failed*, *Step
  stopped by the user*, *Step waiting* or *Run cancelled*. For RNAdo's runs and `mdatk workflow run`;
  a new run starts a new log, and the log moves aside with its run.

### Separately run (cluster) scripts without conda

- **The production script run separately activates conda only on this computer.** The *Separate
  production script* of the Amber MD and GROMACS steps (meant for a cluster queue) wraps the step's
  *Conda environment* lines in `if [ -n "${MDATK_LOCAL:-}" ]`: they run when MDATK runs the script here
  (RNAdo, `mdatk workflow run --include-separate`; MDATK sets `MDATK_LOCAL=1` for every script it runs),
  and a cluster job skips them, where `conda` is often not available. *Setup commands* (`module load …`)
  still run everywhere, and the main script is unchanged. New option *Conda in the separate script on a
  cluster too* (Environment) for clusters that have conda. Only production scripts of steps with a conda
  environment change (listed as intended in `tests/test_golden.py`).

### Previous runs: delete instead of moving aside

- **Delete them and write.** The question before a step with a completed run is written again (*Write all
  files*, *Write step*, the *Run* actions, the wizard) has a third answer beside *Cancel* and *Move aside
  and write*: it deletes the run - the same files and folders that would move into `superseded/` - so
  broken or trial runs do not fill the disk. A link is removed, never what it points to; a step whose run
  could not be deleted completely is not written. The deletion is in the output log and the project's step
  log ("Deleted the completed run of …"). `mdatk workflow write --delete-old-runs` does the same
  (`mdatk.workflows.supersede.delete`, `Plan.write(discard=True)`; the JSON says `"deleted": true`).

### Running scripts

- **Steps with a conda environment run from RNAdo started from the applications menu.** `conda init`
  puts conda on PATH in `~/.bashrc`, i.e. for interactive shells only; RNAdo started from the menu (and
  every script it runs, a non-interactive bash) had no conda, so a step with a *Conda environment* failed
  at once with "conda: command not found" (exit status 127), although the same script ran in a terminal.
  When a script uses conda and conda is not on PATH, RNAdo and `mdatk workflow run` now find it as MDATK
  finds cpptraj (`$CONDA_EXE`, the usual installation folders, `~/.conda/environments.txt`) and put its
  `condabin` folder first on the script's PATH, with a line in the log
  (`mdatk.workflows.runner.conda_on_path`); found nowhere, the log says so and how to set `CONDA_EXE`.
  The generated scripts are unchanged.

### Planner and dialogs

- **Check marks stay.** A finished step's tick (and a failed step's cross) stays until that step runs
  again; a new run of other steps used to clear every box's mark. RNAdo also looks for finished runs
  quietly when a project is opened and after each run (what *Check previous runs* does, without its
  question): a step with a complete run of the current stamp shows the tick after a restart too, and the
  boxes of complete and partial runs their footer. Writing a step again (its run moves aside) removes
  its tick.
- **Write selected steps.** A toolbar button beside *Write all files* writes the ticked steps' files
  without running them (*Write selected steps (N)*; greyed out while no step is ticked).
- **Long dialogs scroll.** The question before running many steps (*Run ## generated script(s)?*) grew
  past the bottom of the screen; a message dialog's long detail text now scrolls in a box at most half
  the screen tall, so its buttons stay on screen, and the run question lists every script instead of
  the first 20.
- **Moving a connection.** Dragging the end of a connection off its input and dropping it on another
  step's input, or on a step's box, moves the connection there (onto a box: its first free input that
  takes the file). Before, the drag started a new connection, which an input could not take, and nothing
  happened. A new connection dropped on a box also connects to its first free input that fits.
- **Delete connection deletes only the connection.** The right-click menu of a connection left the step
  selected before it selected too (as after a failed attempt to move the connection), and *Delete
  connection* deleted that step, with its connections.
- **Scrolling while dragging.** Dragging a step (or a connection) to the edge of the visible canvas scrolls
  the canvas that way, so a step can be moved a long way in one drag.
- **New steps in view.** *Add step* and *Templates* place the new steps in the visible part of the canvas,
  at the first free spot, instead of below the left-most column of the plan.
- **Close project.** RNAdo (header bar and main menu) and the analysis window (main menu) can close the
  project and return to an empty, unsaved plan / the default settings; RNAdo asks first about unsaved
  changes.
- **Selectable text in dialogs.** The text of every error, question and message dialog of both programs
  can be selected and copied (`mdatk.gui.dialogtext.selectable_text`); the keyboard focus stays on the
  dialog's button, so Enter still answers it.

### Custom scripts

- **Placeholders with real names in the help.** The help of a custom script's *Arguments*, input and output
  *Name* and *Script text* wrote `{in:<name>}` / `$MDATK_IN_<NAME>`, which read as text to type; it now
  shows them with example names (`{in:structure}`, `$MDATK_IN_STRUCTURE`, `{out:result}`).
- **A placeholder that names nothing declared says what to write.** `{in:<name>}` as it stood in the help
  gives "replace '<name>' in {in:<name>} with the input's name: write {in:structure}" (every declared input
  offered), a name in other case "names are case-sensitive: write {in:structure}", and with nothing declared
  yet "declare the input under Input files first"; the README's *Custom scripts* gives an example.

## 0.0.12 (2026-11-02)

### Model checks

- **`mdatk pdb qc MODEL.pdb …`** (`mdatk/modelcheck.py`, standard library only): clashes as overlap inside
  Bondi contact (0.4 Å), N/O pairs with a donor counted as hydrogen bonds from 2.2 to 3.2 Å (donors by
  base, terminal hydroxyls, protonated A⁺ / C⁺ on request; two acceptors never), carbon contacts beside
  an H-bond excused only when no closer than the H-bond, exclusions along bonds (up to three) instead of
  residue numbers, every chain and neighbouring residue checked, waters and ions skipped or (ions)
  checked against first-shell distances, heavy atoms only; O3′–P links within every TER segment
  (1.4–2.0 Å a bond, 2.0–3.0 Å strained, beyond a break) and P–P spacing; loop compaction for typed
  ranges or the residues unpaired in every given dot-bracket; sugar hands from the geometry against
  expected ranges, epimers named; kinks; a decoy table (`--scores`: run, tag, pdb, score terms) for
  report columns, limits and ranking; gates with `--on-fail report|filter|stop`, text, `--tsv` or
  `--json` reports, copies of the passed and best models.
- **Hydrogens stay out of the clash check** (no `--hydrogens`; the step's *Include hydrogens* is gone):
  their positions differ between programs, and the builder's ideal A-form helix has H2′(i)…H6/H8(i+1) at
  1.57–1.70 Å. Checked: the builder places H2′ (and H1′, H3′, H4′) from the sugar's own geometry, along
  the negative sum of the three bond directions, 1.09 Å from C2′ and 4.6° from the exact tetrahedral
  (equal-angle) direction, which would move the contact by under 0.03 Å; the short contact is the Arnott
  fiber's C2′(i)…C8/C6(i+1) of 3.5 Å, so the builder is unchanged and no radius is tuned.
- **Hydrogen contacts on MolProbity's conventions** (`--hydrogen-check`, step option *Report hydrogen
  contacts*; off by default; never a gate or a filter): explicit hydrogens only, Probe's radii (1.17 Å on
  carbon, 1.00 Å polar or aromatic at nuclear positions; 1.22 / 1.05 Å at electron-cloud positions,
  chosen from the median C–H or `--hydrogen-radii`; C 1.70, N 1.55, O 1.40, P 1.80 Å), a clash at an
  overlap of 0.4 Å or more, 0.6 Å allowed to a hydrogen bond, pairs up to four bonds apart left out,
  clashscore per 1000 atoms; its own report section and columns (`h_atoms h_clashes h_worst_overlap
  h_clashscore h_radii`).
- **O3′–P links: warn with a number.** Up to `--link-max` (2.0 Å) a bond; up to `--link-fail` (3.0 Å) a
  strained bond, reported with the strain tleap's bond puts into the first minimisation, E = k(r − r0)²
  (Amber's k: 230 kcal/mol/Å², 1.61 Å, OS–P of parm10.dat: 35 kcal/mol at 2.0 Å, 182 at 2.5, 444 at 3.0)
  in the text, the new columns `warnings`, `strained_links` and `link_strain` and the JSON; beyond, a
  break that fails the links gate. k and r0 from the force field with `--link-params` (tleap input,
  leaprc, parm*.dat, frcmod; `--link-types`, `--amberhome`) or `--link-k` / `--link-r0`
  (`modelcheck.link_bond_from_files`). Step option *Longest O3′–P link before a break*.
- **Kinks** (`--kink-min 60`, step section *Kinks*): the virtual C1′(i−1)–C1′(i)–C1′(i+1) angle per
  residue within each TER segment, flagged below 60° except at allowed positions (`--kink-allow
  RANGES`, or a two-column reactivity file of in-line probing with `--kink-reactivity FILE
  --kink-reactivity-min X [--kink-reactivity-chain C]`); report columns `kinks`, `sharpest_kink`,
  `sharpest_kink_at`; a gate only with `--gate-kinks` (off by default).
- **Filter: up to N, fail only below a minimum.** `--pass N` means up to N slots, `--min-pass M`
  (default 1) the fewest passing models (status 1 only below it; 0: never); slots no passing model fills
  are written as empty-slot files (`REMARK 951 empty slot k of N: only M models passed`, `END`, no
  atoms; `pdbtools.empty_slot_text`, `empty_slot`, `is_empty_slot`), and the report states `M of K models
  passed the gates`. Step options *Models passed on (up to)* and *Fewest passing models*; the step's
  passed models carry `empty_slots` in their port data. Empty slots are skipped with a note by the model
  check, `mdatk decoys` / `pdb interface`, `mdatk ensemble census|compare`, `mdatk frame` and `mdatk map
  score`; `read_pdb` refuses one by name; the PDB preparation of the Amber build says what it is.
- **Planner step *Model check (clashes · backbone · chirality)*** (Structure prediction): models (several),
  optional secondary structures and decoy table in; a report table, the passed models and the best one
  out. Expected hands are measured on the first model when the plan is written (or typed, or none); range
  options take `group:NAME`. The script runs a copy of the PDB tools and the model checks (`python3`
  only) and removes the outputs of an earlier run before it starts.
- **`mdatk pdb check`**: `--expect-l` / `--expect-d RANGES`, `--strict` (status 1 for a residue of the
  other hand, an unmeasurable expected one, or an epimerised, contradicting or flat centre) and `--table`
  (per residue: the three-centre call, the C4′ hand alone, the volumes, the expectation, a note).
- **PDB tools**: `infer_base` (the base from the atom names, for residue names that are not
  recognised) and `nucleotide(..., infer=True)`; `--strip-h`, `--drop-virtual` (Rosetta's VRT / XXX) and
  the scheme `standard` (plain A C G U for both hands, every record ATOM, with a warning that the names no
  longer record the hand), so `mdatk pdb clean --scheme amber --strip-5p --strip-h --drop-virtual`
  turns a Rosetta decoy into a tleap input and `--scheme standard` makes the copy for chirality-blind
  programs; the record policy `atom`; ranges accept `*` for every chain where hands are expected.
- **Amber build**: *Remove Rosetta virtual residues (VRT/XXX)* in the PDB preparation, on by default
  (tleap cannot type them, so only builds that failed change), and *Check O3′–P links before tleap*
  (off, warn or stop; off by default), also measured on an existing input PDB when the plan is written.
  The check warns with the strain from 2.0 Å and stops (stop) only beyond *Longest O3′–P link before a
  break* (3.0 Å), short or unmeasurable links; it reads k and r0 from the force field the first tleap
  input loads (`--link-params` of that input, `$AMBERHOME`; O3′ typed OR for OL3 + CP, else OS), and,
  when on, the PDB is prepared, named and checked first: before the CP, L-RNA library and TIP4P/2005
  helpers and every tleap run, the dry one of a two-pass build included (tested for each). A structure
  that is an empty slot of a model check (its port data say so, or the existing file is one) gets a guard
  as the script's first lines that stops it before any helper or tleap; the PDB preparation names an
  empty slot too. Generated files are unchanged apart from the two helpers that copy library code: the
  PDB tools and the PDB preparation (listed as intended in `tests/test_golden.py`).

### Rosetta: decoy table, validity filters, run audit, frames

- **FARFAR2 decoy table and score filter** (step *Rosetta · FARFAR2 models*, `mdatk rosetta scores`): SCORE
  terms are looked up by column name in the header that applies (`mdatk/workflows/scripts/silent_scores.py`,
  standard library, embedded in the step's folder). New output *scores* (file kind *table*):
  `<project>_<step>_scores_<time>.tsv` with `run` (`rNN` from the silent file's name, `NN-rNN` when two
  FARFAR2 steps feed the step), `tag`, `pdb` (plan-relative, empty when not extracted) and every SCORE term,
  one row per decoy, written with *Write the decoy table*, a filter or *Extract every model*;
  `mdatk.rosetta.read_decoy_table` reads it (TSV or CSV, extra columns kept). Filters: validity before
  clustering, quality after it (see below). *Extract every model of every run*: `models/<run>/<tag>.pdb`,
  each run in a `mktemp` folder of its own, earlier models of the run removed first, and a check that every
  run has one PDB per SCORE line. All new options are off by default; the step's files are unchanged
  without them.
- **Run audit** (`mdatk rosetta audit`, step *Rosetta · run audit*): what each rna_denovo run was given,
  from the command lines in its logs, with `@flags` files expanded recursively, `::` read as `:`, short and
  long flag spellings folded, every command line of a log read (restarts), input files fingerprinted by
  their whole content (same content under MDATK's step-numbered names is no difference), conditions
  compared and checked in pairs (`--pair`, `--pair-suffix`, `--allow`, `--ignore`), and, with
  `--controlled RANGES`, how each condition gives the pairing of those residues (secondary structure,
  obligate pairs, `-s` / `-input_res`, chain by chain). Report (text) and a flags-by-condition table.
- **FARFAR2 models: validity before clustering, quality after it** (the single score filter is replaced; a
  score cut before clustering reshapes the cluster populations a register census counts):
  - *Validity filters (before clustering)*, judged on every decoy and counted in order (decoys -> after
    hands -> after bases -> after closure -> after pairs): sugar hands against expected counts
    (`44 D / 29 L`) and / or ranges (`C:*`, `group:NAME`); base identity against the FARFAR2 step's sequence
    or a typed one; closure by a score term (`linear_chainbreak <= 5`) and / or every O3'-P <= 2.0 Å
    (`mdatk.modelcheck.check_backbone`); the defining pairs of a register (`mdatk.ensemble.parse_register`
    syntax, formed or approached with `mdatk.ensemble`'s distances). They imply *Extract every model*; a
    helper copied into the step folder (`…_validity_….py`: PDB tools, model checks, silent-file scores and
    `mdatk/workflows/scripts/decoy_validity.py`, standard library only) writes `…_validity_….tsv` and the
    report `…_validity_….txt` (new output *validity*), the valid decoys of each run go into
    `…_filtered-rNN_….out` and only those are clustered. The decoy table gets `valid` (1 / 0), `invalid_by`,
    `invalid_reason` and each criterion's columns for every decoy.
  - *Quality filters (after clustering, choosing representatives)*: score limits (`score <= -300,
    elec_dens_fast <= -40`, read with `mdatk.modelcheck.parse_score_limits`) on the ranked cluster centres;
    none by default. *Before clustering (changes cluster populations)* stays as an explicit choice with a
    planner warning; the default is after. Plans with the earlier `filter_term` / `filter_max` get the limit
    `TERM <= MAX`. With no filter (the default) the step's files are unchanged (`tests/test_golden.py`).
  - `silent_scores`: `keep` (the decoys to cluster: valid and within the limits), `filter-ranking --limit`,
    `table --validity`.
- **Run audit: which Rosetta, and the seed of every part**. Provenance comes from the lines before
  `core.init: command:` (`Rosetta version: <package> r<rev> <version> <commit> <repository> <date>`,
  `Rosetta extras`, the `-version` block, `core.init` commit / checkout / branch lines, older
  `… from <repository>` lines), kept raw and parsed tolerantly into `[rosetta version]`, `[rosetta extras]`
  and `[rosetta provenance]`, compared like flags (a pair built with different versions is confounded);
  the report lists every build with its runs and warns when there is more than one. `-constant_seed`,
  `-jran` and `-seed_offset` are a part's identity: the seed Rosetta logs (`real_seed`), else the flags
  (default 1111111), is reported for every run and restart (report, a `[seeds]` row in the flags table,
  `--runs-tsv` / step output *runs*), and two runs or starts with the same seed under `-constant_seed` and
  the same inputs are duplicates: an error in the report and on standard error (`--strict` fails). The same
  seed with other inputs is noted as a matched-seed design. Fully expanded command lines are the normal
  case; `@flags` files are still expanded.
- **Frames of multi-body models** (`mdatk/frames.py`, `mdatk frame check|reframe`, step *MDATK · frame
  check*): fit on one body, measure one or more others (P, C1′, C4′ by default; chain-qualified ranges or
  residue groups; atoms keyed by chain, residue number and insertion code); one frame when the 95th
  percentile of every body stays below 1 Å, models without the fit body listed but not counted; a re-fitted
  reference applied to the models when one rigid transform suffices (carried RMSD ≤ 1 Å), otherwise the
  step fails; moved decoys written as `<run>/<tag>.pdb` with ANISOU rotated, a manifest and a decoy table
  of the moved files; a warning for models sampled with the map in the score. Models come from PDB files
  or a decoy table's `pdb` column.
- Bugs of the user scripts these replace, fixed: runs of MDATK-named silent files collided on the stamp;
  a missing score term crashed the audit; duplicate tags overwrote each other silently; problems went to
  standard error only; extracted decoys of earlier runs stayed beside new ones and failed extractions went
  unnoticed; `::` flags and `@flags` files hid confounds; `-r` could not be switched off; relative paths
  were resolved for the first run only; flag aliases and restarts were missed; directory keys depended on
  the working folder; inputs were sampled, not hashed; atoms and output files were keyed without the chain
  or the run (same-named decoys of different runs overwrote each other or shared a label); a set-wide
  median let models without the fit body into the statistics; unusable models vanished from the table;
  ANISOU records were not rotated.

### Decoy ensembles, map-model scores and statistics

- **Four planner steps** with their commands, written from the user's analysis scripts (register census,
  register comparison, threshold sweep, pilot comparison, Q-score preparation and regions, body hybrids)
  and generalised: every residue range, chain, register, reference sequence and path is an option
  (chain-qualified ranges or project residue groups `group:NAME`), with the scripts' thresholds as defaults.
  - **Register census** (`register-census`, Analysis; `mdatk ensemble census`): which register (a named set
    of defining base pairs, `pres=B:22-B:37, ...`) each decoy formed (Watson-Crick N1/N3 < 3.5 Å) or
    approached (N1-N3 < 6 Å at C1'-C1' 8-13 Å), per folder and per build condition (FORCED / UNFORCED /
    PARTIAL / UNKNOWN per register) read from the Rosetta logs' command lines (`@flags` expanded:
    `-secstruct_file`, `-secstruct`, `-obligate_pair(_explicit)`), a `*.secstruct` beside the decoys or a
    connected secondary structure; never pooled across conditions; matched groups by folder suffix; score
    deciles within one weight set; Mann-Whitney between single-register decoys; L-ribose counts.
  - **Ensemble comparison** (`ensemble-compare`, Analysis; `mdatk ensemble compare`, modes compare / sweep
    / pilot): closure (a score term by name, default `linear_chainbreak < 5`, or every O3'-P < 2.0 Å),
    defining pairs, interface atoms above a contour calibrated on fixed regions (per decoy, or common on
    unmoved regions), Clopper-Pearson / Wilson intervals, Fisher tests, the closure-threshold sweep and the
    rates the second arm would need to be told apart with a given power. Numbers only, no verdict.
  - **Map-model score** (`map-model-score`, Refinement; `mdatk map score`): per-residue Q-score with
    ChimeraX's `qscore` command (below), or MDATK's own per-residue CC; models ranked by named regions
    against a reference region with the regions removed, chain termini left out, NaN counted
    (`mdatk ensemble regions` ranks per-residue tables from elsewhere).
  - **Body hybrids** (`body-hybrids`, Refinement; `mdatk pdb hybrids`): all 2^k old/new combinations of up
    to six bodies over the atoms both models have, coordinates verbatim; with a map, each body's main
    effect.
- **Numbering**: register pairs and ranges are in a reference construct's numbering; each chain of a decoy
  is located in the reference sequence (typed, FASTA, or the plan's FARFAR2 sequence) and the bases of the
  defining residues are checked. Bases from MDATK's residue-name parser, else from a diagnostic atom.
- **Decoy table**: steps take the FARFAR2 models step's `scores` table (`run`, `tag`, `pdb`, SCORE terms
  by name) as an optional input; the commands take `--scores TSV`.
- `mdatk/ensemble_stats.py` (standard library only): two-sided Fisher exact test, Clopper-Pearson in log
  space, Wilson, exact Fisher power and the detectable rates at a power, Mann-Whitney U (exact / normal);
  each checked against SciPy in the tests.
- Bugs of the scripts fixed in the rewrite (regression tests in `tests/test_ensemble.py`): residues keyed by
  number alone (chains merged in compare.py, register_census.py, body_hybrids.py and q_regions.py);
  a register counted only at exactly 3 pairs; a secondary structure called FORCED when its brackets stood at
  the register's positions but paired other residues; `-secstruct_file=` and `@flags` not read; hydrogens
  recognised by the atom name; the Clopper-Pearson fallback overflowing for large n; division by zero for
  an empty arm; decoys without calibration or region atoms dropped silently; score columns read by position;
  the pilot's "POWER" band (a Wilson interval, not a power); scaffold and interface overlapping in the
  region means, NaN averaged and 'whole' keeping the termini; Rosetta's virtual residues scored as atoms;
  overlapping bodies resolved silently.
- **Q-score with ChimeraX** (the user's decision: Phenix has no official per-residue Q-score; its
  cctbx program is `mmtbx.development.qscore`): method `qscore` of `mdatk map score`, `mdatk pdb hybrids`
  and the steps *Map-model score* and *Body hybrids* runs ChimeraX's `qscore` command (the QScore bundle of
  the ChimeraX Toolshed, ChimeraX-QScore by T. I. Croll) as `chimerax --nogui --cmd "open MODEL id 1
  maxModels 1; open MAP id 2; qscore #1 toVolume #2 useGui false logDetails true [options]; exit"`, on the
  model as it is (L names such as LG5 and HETATM records are scored; the Phenix command template and the
  standard-name copy are gone). Options: the ChimeraX executable (`--chimerax`, default `chimerax`),
  further qscore options as keyword value pairs (`--qscore-options 'pointsPerShell 16'`; MDATK's own
  keywords and `;` refused, undeclared keywords warned about), models per ChimeraX run (`--batch`, default
  1: the map opened once, each model opened as #2, scored and closed after a `log text MDATK-QSCORE k`
  marker; a run that stops at a model resumes after it), the column the regions use (`--q-column qavg`,
  `qbb` or `qsc`), a time limit per model. Rosetta's virtual residues are left out of the selection
  (`#1 & ~:VRT`) and of the table. The `logDetails` table is read tolerantly (blank lines, the dashed rule,
  tabs or spaces, `INFO:` lines and `<pre>` tags, insertion codes, `N/A`, warnings such as `Ignored bad PDB
  record`, the `Overall mean Q-Score` line, reported per model). The per-residue table has `qavg`, `qworst`,
  `qbb`, `qsc` and `score`; ChimeraX's log of every run stays in `qscore/`. A model ChimeraX cannot score is
  listed in the report with the reason (e.g. atoms outside the map box, where ChimeraX-QScore 1.2 stops its
  table) and not ranked, and the command ends with status 1 after writing the others; a missing ChimeraX or
  qscore command stops at once. `mdatk ensemble regions` also reads ChimeraX logs (one model per table) and
  qscore's CSV. Citations: UCSF ChimeraX (Meng et al. 2023, Pettersen et al. 2021) and the Q-score paper
  (Pintilie et al. 2020); the pages and authors of the latter are from memory (stated in the data). Tested
  with a stand-in `chimerax` printing the user's log format, not with ChimeraX itself.
- **Ranking on dQ**: `mdatk map score`, `mdatk ensemble regions` and the *Map-model score* step rank by
  default on dQ = Q(first region) − Q(reference), the interface against the scaffold, instead of the first
  region's mean (`--sort NAME` still ranks on the mean); the report heads its columns `dQ:NAME` (`dCC:NAME`
  for the CC), says what it ranked on and gives the spread of every dQ over the models.
- **Planner template *Decoy validation (FARFAR2)*** (`decoy-validation`): FARFAR2 → FARFAR2 models (the
  closure validity filter `linear_chainbreak ≤ 5` before clustering) → model check (clashes) → decoy
  interfaces (segment support) → map-model score (Q-score with an *interface* region, ranked on dQ) and a
  second model check gating on kinks, a map input, and notes on the validity filters left to fill in (hands
  and defining pairs need the construct), the rule "filter on validity before clustering; filter on quality
  after, when choosing representatives" and the kink test (positions that in-line probing shows flexible
  are allowed).

### Decoy interfaces

- **`mdatk/interfaces.py`**: the interface between two sides of every model of an ensemble, without a
  register, construct or numbering built in. Sides are chain-qualified ranges (`A:1-16,B:17-44`), whole
  chains, ranges for every chain or residue groups (`group:NAME`); residues are keyed by chain, number and
  insertion code, read with `pdbtools.read_pdb`; only nucleotides count (L and unknown names get their base
  from the atoms, the hand from the sugar's chiral volumes), never ions, water, virtual residues or
  hydrogens. Rewritten from the user's `interface_census.py`, `interface_clusters.py`, `support_check.py`
  and `dssr_interface.py`:
  - **census**: contacts, stacking, Watson-Crick / G·U / non-canonical pairs (builtin, barnaba or DSSR),
    base-phosphate and 2′-OH-phosphate hydrogen bonds, Mg-bridgeable P–P pairs, residues and the
    chain-qualified contact fingerprint; score filters on a decoy table (`linear_chainbreak <= 5` …);
  - **clusters**: deterministic leader clustering of the fingerprints by Jaccard distance (residues,
    blocks or pairs), exact medoids as representatives (copied as PDB files), reference interfaces typed
    or measured on reference models, scored on both sides and normalised per reference; neutral pattern
    and reference-share summary;
  - **segment support**: what holds each rebuilt residue (partner side, own scaffold, optional base-pair
    credit as its own class, or only its own rebuilt segments), longest unsupported runs, fixed or
    automatic run threshold, per-residue profile.
- **Decoy table reader** for the `scores` output of the FARFAR2 models step (`run`, `tag`, `pdb`, every
  score term by name; extra columns ignored; TSV, CSV or whitespace), matching models by path, file name or
  a tag unique across runs.
- **`mdatk decoys census|clusters|support`** and **`mdatk pdb interface`** (TSV of the pairs, stacks and
  base / 2′-OH to phosphate hydrogen bonds between two sides, with the hand of each partner;
  `--engine builtin|barnaba|dssr`). `-p PROJECT` resolves residue groups and logs the step.
- **Planner step *Decoy interfaces*** (`decoy-interface`, Analysis): inputs models (PDB, several), scores
  (table, optional), reference models (PDB, optional); outputs census, clusters and support (tables) and the
  cluster representatives (PDB, several). Its script calls `python3 -m mdatk decoys …` (or the AppImage);
  groups are written into it as ranges. The rebuilt residues of the support check are the complement of
  FARFAR2's fixed residues when the connected models carry them (`PortValue.data["input_res"]`), or typed.
- **DSSR engine** (`mdatk/dssr.py`; `mdatk pdb annotate --engine dssr`, `annotate(engine="dssr")`):
  x3dna-dssr (licensed separately, never bundled) runs on a copy with canonical names and MDATK's own
  residue numbering in a temporary folder; its JSON (DSSR 1.x layout: `nts`, `pairs`, `stacks`, `hbonds`)
  maps back by residue index, so it no longer depends on DSSR's id grammar; ids are also read tolerantly
  (`1:A.G1`, `AB.G1`, `A.0A/45`, `A.G1^B`, atom ids in either order). Checked against the JSON of DSSR
  2.9.4 (four files of the user's, with and without chain ids): a blank chain gives chain-less ids (`G1`,
  `O6@G1`), now read as the first chain of the copy instead of being dropped.
- **Fixed on the way** (problems of the scripts, each with a regression test):
  - an A·C mismatch and trans Watson-Crick pairs counted as Watson-Crick (one N1/N3 distance);
  - Mg-bridgeable P–P pairs tested only for residue pairs that already had a contact;
  - residues keyed by number, so chains numbered alike merged and sequence separation ignored chains (a
    base-paired residue of a duplex was "unsupported"); ions inside a range counted as residues and as
    partner support; hydrogens named `1H5'` counted as heavy atoms; base letters read from the first
    A/G/C/U character of the residue name;
  - one run's chainbreak applied to another run's decoys (silent-file scores keyed by a part every RNAdo
    run shares); the census score column read from file names;
  - the fingerprint dropped chains and broke on negative residue numbers;
  - reference shares biased toward the reference with more exclusive residues, target side only, scored
    from the representative alone, tallied over the printed clusters only; medoids from a 60-member sample;
    seeding dependent on the input order; a no-reference run printed reference messages for every cluster;
  - pair credit added to the scaffold class (and a bifurcated hydrogen bond counted as a pair);
  - DSSR: interface pairs lost with per-chain numbering, several-letter or blank chains, names with digits
    and insertion codes; every residue renamed (Mg and virtual residues became U); multi-model files
    written without ENDMDL; a flat sugar called L; DSSR's auxiliary files left in the working folder.

### MDATK and RNAdo in the applications menu

- **An RNAdo menu entry from the AppImage, too.** Desktop integration takes one desktop entry from an
  AppImage (MDATK's, with an RNAdo action), so RNAdo had no launcher of its own there. *Add MDATK and
  RNAdo to the applications menu…* (main menu of the analysis window and of RNAdo), `mdatk desktop
  install` or `rnado --install-launchers` (`rnado-gui --install-launchers` too) writes `mdatk.desktop` and
  `rnado.desktop` into `$XDG_DATA_HOME/applications` (`~/.local/share`) and their icons into
  `…/icons/hicolor/<size>/apps` (`mdatk.png`, `rnado.png` in every size, `scalable/apps/rnado.svg`).
  The window lists the files and the commands first, then what it wrote; in the AppImage (and a bundle
  folder) it warns that the entries hold the current path, so moving the file breaks them.
- **The entries start what is running** (`mdatk/launchers.py`, from `mdatk.gui.launch.launch_mode`): the
  AppImage (`"$APPIMAGE" gui %f` / `rnado %f`; without FUSE with `env APPIMAGE_EXTRACT_AND_RUN=1`), the
  programs of a bundle folder (`mdatk gui`, `mdatk-gui` where there is one, `rnado-gui`; an extracted
  AppImage's `AppRun`), the `mdatk-gui` / `rnado-gui` scripts that run this Python (venv `bin`, user
  `bin`, `PATH`; recognised by their `#!` line, pip's `/bin/sh` form included) or `<python> -m mdatk gui`
  / `-m mdatk.gui.rnado`, and a source checkout that is not installed with `env PYTHONPATH=<checkout>`.
  Arguments are quoted as the Desktop Entry Specification asks (tested through GLib, and by launching an
  entry whose program path has a space and a `$`).
- **Only MDATK's own files are touched.** Each file carries `X-MDATK-Installed=<version>` (a desktop-entry
  key, a PNG `tEXt` chunk, an SVG comment); files of the same name without it are left alone and listed
  (`--replace` moves them to `*.bak` first); files are written through a temporary file. `mdatk desktop
  uninstall` (or *Remove them* in the window) removes the marked files of any version and nothing else;
  `mdatk desktop status` shows each file (`installed`, `outdated`, `missing`, `not MDATK's`) and the
  commands. `update-desktop-database` and `gtk-update-icon-cache` (the latter only for a theme folder
  that has a cache) run when installed and never make it fail. On Windows the menu item and the command
  say that the installer made the Start-menu entries, and write nothing.
- **Package data:** the desktop-entry templates moved from `data/` to `mdatk/assets/` (installed and
  bundled with the icons; the AppImage build reads them there), and the MDATK icon is committed as
  `mdatk/assets/mdatk-icon-<size>.png` (16–256 px), drawn by `packaging/make_icon.py --assets`.

### RNAdo: completed runs move aside

- **A step that is written again first moves its completed run aside** (the user's decision: as soon as its
  scripts are written again, even if the step is never run again, scripts included, so the run stays
  repeatable when the step is written with changed settings). When a step is about to be written (*Write
  all files*, *Write step*, the wizard's *Write files*, every *Run* action, `workflow write [--run]`,
  `workflow generate`) and its folder holds a complete run of the plan's current stamp (runstate's
  *done*), that run moves into `<step folder>/superseded/<stamp>_<YYYYMMDD-HHMMSS>/` (`no-stamp_<time>`
  without time stamps; `superseded/<NN>_<tool>/<stamp>_<time>/` in the plan folder without step folders):
  the step's outputs, every file it writes for the stamp (scripts, inputs, helpers), its logs (files with
  closing lines and the other files named `<project>_<NN>_*_<stamp>.*`), stamp-free outputs with their
  completion marker (custom scripts' fixed names), and the stamp-free folders a run fills (`runs/` of
  FARFAR2 and SimRNA, `models/` of the FARFAR2 models step; new `Tool.run_folders`), relative paths kept.
  A `manifest.toml` records what moved, from which step and stamp, when and why; a saved project logs each
  move in its step log (`workflow supersede`). Partial runs, steps that use an earlier run, files of other
  stamps, other steps' and the user's files stay; nothing in `superseded/` is replaced (`…-2`); a step's
  move is all or nothing (on an error the files go back and the step is not written, reported as skipped).
  `runstate` never looks inside `superseded/`. New module `mdatk/workflows/supersede.py`;
  `Plan.write(..., project_path=, supersede=)` and `WriteReport.superseded`.
- RNAdo asks before writing (listing the steps, where their runs go and their files; *Cancel* or *Move
  aside and write*; refused while a step that reads them runs), the output log lists what moved, and the
  naming bar's *Move completed runs aside* is the project option `workflow.supersede_runs` (on by default;
  off: writing replaces as before). `mdatk workflow write` prints the moves on standard error and under
  `superseded` in its JSON, and `--dry-run` lists the files it would write and the runs it would move
  without touching anything. Generated files are unchanged.
- Steps that skip finished stages when run again (Amber MD *Skip finished stages*, NAMD MDFF *Skip
  finished runs*) reuse them from a run left in place: a partial run, or any run with the option off (a
  complete run is moved aside, so the step runs again from the start). `tests/test_namd_mdff_tool.py`
  writes with the option off to test that reuse.

### Running steps: CPU and GPU budgets, stop buttons

- **Two budgets instead of *Parallel*** (the user's decision): the scripts RNAdo and `mdatk workflow run`
  run at the same time share *CPU cores* (default: half of this computer's cores) and *GPUs* (default: the
  GPUs found, `nvidia-smi -L`, or the ids in MDATK's own `CUDA_VISIBLE_DEVICES`, which then limit what
  the scripts may use). A ready step starts when the cores and GPUs it uses are free, in plan order (a
  later, smaller step may start while an earlier one waits for room, but not behind a step that needs
  every core: that one starts once nothing runs, before the steps after it); the scheduling is a pure
  function of the plan order, the needs and the finished steps (`mdatk/workflows/budget.py`: `Slots`,
  `schedule`). Project file: `workflow.cpu_cores` (0: auto), `workflow.gpus` (-1: auto, 0: none); command
  line: `mdatk workflow run / write --run --cores N --gpus N`; RNAdo: *CPU cores* (shown as *auto (N)*),
  *GPUs* (*auto (N)*, *none*, 1, 2, ...) and *At once* in the naming bar.
- **What each step uses** (`Tool.run_resources(settings)` -> `Resources(cores, gpus, pinned)`, one core
  by default): Amber MD with pmemd.cuda 1 core + 1 GPU, pmemd.MPI its MPI processes, pmemd 1 core; NAMD
  MDFF its `+p` cores and one GPU; GROMACS its OpenMP threads (`-ntomp`, times `-ntmpi`, or `-nt`, from the
  extra mdrun flags; without `-ntomp` every core, since mdrun takes them all) + a GPU when offloading;
  FARFAR2 and SimRNA their parallel runs; FARFAR2 models its parallel extractions when it extracts every
  model; Phenix RSR `nproc`; register census and frame check their worker processes; a custom script its
  new section *Cores and GPUs* (*CPU cores*, 0: all; *GPUs*; its run script is unchanged). Planner boxes
  show it as a badge (`8c+1g`), the details pane in words, the run confirmation per script.
- **GPUs handed out:** a step that uses a GPU gets free ones in `CUDA_VISIBLE_DEVICES`, unless it names
  its own (the Amber MD step's *GPU*, NAMD's `+devices`, which counts the GPUs its *Environment* leaves
  visible, or `CUDA_VISIBLE_DEVICES` in the step's *Environment* setup commands): those ids are used as
  named and kept from other steps. Each start line says what the step got (`==== step 04: … - bash
  x.sh (1 core, GPU 1)`), and the step log's command shows the `CUDA_VISIBLE_DEVICES` given.
- **No deadlock, clear warnings:** a step larger than the whole budget runs alone once nothing else runs
  (and holds back the steps after it meanwhile); with no GPU found and none set, the steps that use a
  GPU run one at a time; a named GPU outside the budget is reported. The warnings open the run's output
  (`WARNING: …`, amber in RNAdo's log).
- **`parallel` stays, as a cap** on the scripts at once (*At once*; new default 0: no limit, the budgets
  decide; `--parallel 0` allowed). Project files keep their value, so a project saved with `parallel = 1`
  still runs one script at a time until *At once* is changed; a project file without the key (before
  0.0.7) gets 1, as it did. Without a budget (`run_jobs(budget=None)`, e.g. the wizard's *Write and
  run…*) only the cap counts and the environment is left as it is.
- **Stop scripts** in the planner toolbar (red, sensitive while scripts run) stops every running script,
  as *Cancel* in the status bar does.
- **Stopping one step:** a square stop button in the title bar of every running box, and *Stop this step*
  in a running or queued box's right-click menu, stop that step's script only (`runner.StepStops`; the
  script's process group is terminated, its children too). The step ends as *stopped* (a square marker,
  an amber `==== step 03: … - stopped` line, status `stopped` in the step log), the steps that depend on
  it are not started (`not started (step 03 was stopped)`), the other scripts go on, and the run is not
  reported as failed. The stopped run leaves `<project>_<step>_stopped_<time>.txt` beside the step's
  files, so *Check previous runs* / `mdatk workflow status` call it partial (`partial (stopped)`) until
  the step runs again (the next run removes the note) or a file of the run is written after it.
- Generated files are unchanged (`tests/test_golden.py` passes without new intended changes).

### The full set of decoys on the FARFAR2 box

- **Sets of files in the planner** (`Port(..., collection=True)`): the full set of N files of one kind,
  known only once its step has run, drawn as a large, stacked dot (radius 9 px against 5, a white ring
  inside; hit within 5 px of its edge; its connections thicker). Its output passes a list of the files
  (`PortValue.lists`: plan-relative paths, one per line, and the most it can name), and the scripts of the
  steps that take it read the list when they run (`base.listed_files`; a missing or empty list stops them).
  A set connects only to inputs drawn as large dots, which take files connected one by one as well; onto an
  input that takes a table it connects its step's table (`Port.table`); an output that needs an option of its
  step switches it on when connected (`Port.turns_on`). Hand-written edges of a set into another input are
  an error of the plan.
- **FARFAR2: *Every decoy (PDB)* and *Decoy table*** (section *Decoys*, *Extract every decoy after the runs*,
  off by default and switched on by connecting either output): after the runs the step's script runs
  `<project>_<step>_decoys_<time>.sh`, which extracts every model of every run into `models/<run>/<tag>.pdb`
  (the *Extract every model* machinery of the FARFAR2 models step, shared: a `mktemp` folder per run,
  earlier models removed, one PDB per SCORE line checked), then writes the decoy table
  `<project>_<step>_scores_<time>.tsv` and the list `<project>_<step>_decoys_<time>.txt` (`silent_scores table
  --list`; none listed is an error). It can be run alone to extract again without rna_denovo. The set
  carries FARFAR2's `-input_res` for the segment support of *Decoy interfaces*. Without the option the step's
  files are unchanged (`tests/test_golden.py`); the FARFAR2 models step's copies of `silent_scores` gain
  `--list`.
- **Steps that take the set**: the models of *Model check*, *Decoy interfaces*, *Register census*,
  *Map-model score* and *MDATK · frame check* and both arms of *Ensemble comparison*; their files are
  unchanged without a set. Counts planned from the inputs (passed models, moved models) take at most runs ×
  models per run; the model check's automatic hands are measured on the first listed decoy once it exists.

### Script wizard: the commands a step runs

- **Commands tab** (the script wizard's second tab, stand-alone and in a box's *Edit in wizard…*): what the
  step's run scripts will run, generated from the settings as they are (as the preview is: nothing written,
  no network) and updated with the checks after each change. By default the commands alone, under each
  script's name: the program and helper calls, continued lines joined, here-documents with their command,
  a variable the script sets once to fixed text shown with its value (`$PMEMD` as `pmemd.cuda`). Left out:
  the header and comments, `set`, `cd`, the environment set-up (conda, modules, `source`, `export`),
  assignments, `if` / `for` / `while` structure, checks (`[ … ]`, `command -v`, `grep -q`, the "did not
  write" lines), `rm` / `mkdir` / `mv` / `cp`, `echo` and the error handling after a command
  (`|| { echo "ERROR: …" >&2; exit 1; }`). A script run separately (production) is headed as such.
  *Whole scripts* shows the scripts as written, *Copy* copies what is shown; a step with errors lists its
  errors instead of a preview.
- **`mdatk.workflows.commands.command_lines(script)`**: the commands of a bash script as the tab shows
  them, tested on the generated scripts of the Amber build, Amber MD, FARFAR2, NAMD MDFF and custom script
  steps. Generated files are unchanged.

### Both programs end with their windows

- **A closed RNAdo no longer stays behind as a defunct process.** RNAdo started with *Open in RNAdo…* is
  a child of the analysis window, which looked at it only for its first seconds (to tell whether it
  started): closed while the analysis window stayed open, RNAdo stayed a defunct `mdatk` process (as the
  AppImage names it) until the analysis window ended. The analysis window now reaps it when it ends
  (`mdatk.gui.launch.watch_start` checks it every second).
- **Reported for the AppImage started from the applications menu:** after *Open in RNAdo…*, closing the
  analysis window and then RNAdo left an MDATK process running. Its cause is not confirmed. Reproduced
  with the 0.0.11 code built as an AppImage-like bundle (the PyInstaller bundle and AppRun, a stand-in for
  the AppImage runtime with its FUSE daemon, keepalive pipe and fd 1023, started from a desktop entry),
  that order left no process: both programs and both FUSE daemons ended. The released AppImage itself was
  not run in that test. Two guards are added, neither of which changes what happened in that test:
  - the analysis window and RNAdo quit when their main window closes, so a window attached to the
    application but hidden could never keep the process running (neither program attaches such a window
    today);
  - the programs MDATK starts (RNAdo, the scripts RNAdo runs, `xdg-open`) are started with `close_fds`,
    stated explicitly (it is Python's default on POSIX, so this was already the case), so none inherits
    the AppImage runtime's keepalive pipe or its fd 1023 on the mount; desktop applications opened through
    Gio are spawned by GLib, which closes them too (checked with GLib 2.80). Tests start each of them while
    holding stand-ins of both descriptors.

### Fixes

- **NAMD MDFF**: the fitted PDB's first line is `REMARK 951 MDFF result (NAMD), …` instead of an unnumbered
  `REMARK   MDFF result …`, which ChimeraX ignores as a bad PDB record (example regenerated).
- **Planner file kind *table*** (`.tsv`, `.csv`) for the decoy tables and reports the new steps pass on.

### Fixes from the release review

The 0.0.12 changes were reviewed before the release; what the review found, fixed (each with a
regression test):

**Model checks and Amber builds**

- **Model check: as many passed models as planned, in every mode.** With *Models that fail: report* or
  *stop* the step wrote one passed file per readable model, while the plan names one per connected model
  (counting the empty slots of an earlier filter and the most a FARFAR2 *Every decoy* set can list): with
  a short decoy set or empty slots among its inputs it exited 0 without the last `passed-NN`, the next
  step stopped on "cannot be read" and the check never read as done. The step now passes `--slots N`
  (`mdatk pdb qc --slots N`, report and stop) and writes the slots no model fills as empty slots that say
  why (`empty slot 6 of 6: only 5 models were given`, `only 1 of 3 inputs were models (2 empty slots)`;
  `pdbtools.empty_slot_text` takes the reason, so the Amber build's copy of the PDB tools changes, as
  `tests/test_golden.py` allows); more models than slots is an error. The passed models of a check fed a
  decoy set carry the empty-slot mark.
- **Model check: a filter below its minimum names no files.** It printed `passed on 1 in 3 slot(s),
  slots 2-3 written empty` before `ERROR: 1 of 3 models pass the gates; at least 2 needed`, and wrote
  nothing; the slots are named only when they are written.
- **Empty slots: the help says which steps skip them.** The *Passed models* tooltip, *Models passed on
  (up to)* and the module documentation said that every MDATK step skips an empty slot; they now name
  the readers that do (model check, decoy interfaces, register census, ensemble comparison, frame check,
  map-model score), the Amber build that stops on one, and that a step reading one model takes the first
  slot, which is empty only when a filter with minimum 0 passed none.
- **Amber build: the O3′–P link check quotes its PDB path.** Without *Prepare the PDB* and *Name
  L-nucleotides* a structure path with spaces was split into several arguments: a clean model stopped a
  *stop* build as a break, and a *warn* build skipped the check. Builds without the check are unchanged.
- **Amber build: the shortest O3′–P link must be below the longest unstrained one** (link check on), as
  in the model check: the helper refused the pair at run time, so the script stopped with a false break
  (stop) or built without a check (warn).

**FARFAR2, run audit and frames**

- **Run audit ignores superseded runs**: `mdatk rosetta audit` (and the step *Rosetta · run audit*) no
  longer reads the runs moved aside into a step folder's `superseded/`. A FARFAR2 step run again under
  constant seeds was reported as *DUPLICATE SEEDS* (failing a strict audit), and the old run's flags were
  mixed into the condition's. A superseded run's own folder given as a root is still audited.
- **FARFAR2's extracted decoys move with their run**: with *Extract every decoy after the runs*, writing
  the step again moves `models/` (every decoy and the extraction logs) into `superseded/<stamp>_<time>/`
  together with the decoy list and table that name them, also when the option has been turned off since
  and, in a plan without step folders, the step's own `<project>_<NN>_models/`. It stayed behind, and the next extraction
  deleted it, so the moved list and table named the new run's models.
- **One extraction folder per step without step folders**: in a plan without step folders, FARFAR2
  (*Extract every decoy*) and FARFAR2 models (*Extract every model*, validity filters) extract into
  `<project>_<NN>_models/` instead of a shared `models/`, where two steps removed each other's decoys and
  their decoy lists named the other step's models. Plans with step folders keep `models/`.
- **Base identity numbered by an existing FASTA**: with an empty *Sequence*, the validity filter of the
  FARFAR2 models step reads the FARFAR2 step's *Existing FASTA* with its chain:range tags (`A:1-6`,
  `B:20-25`). The planner renumbered the chains from 1, so every decoy failed and nothing was clustered.
- **FARFAR2's CPU budget counts its extractions**: with *Extract every decoy* the step books the larger
  of its parallel runs and its *Parallel extractions* (at most one per run), which its decoys script runs
  after the runs; it booked only the runs.
- **Frame check reads each decoy once**: with the FARFAR2 set and its decoy table both connected, every
  decoy was measured (and moved) twice and *Decoys of the table* cut only the table's copies. A model
  given that is also a decoy of the table is now that decoy (its run and tag; the cut leaves it out),
  every file is read once, and folders given are never searched inside `superseded/`.
- **Frame check writes every moved model it promises**: `mdatk frame reframe --slots N` writes exactly N
  numbered models, those no model fills as empty slots (no atoms). The step passes the count its output
  *Moved models* lists, so a set with fewer decoys than runs × models per run (or a cut of the table) no
  longer leaves the step *partial*, waiting for files that never appear.
- **Frame check's moved decoys move with their run**: writing the step again moves its folder of moved
  decoys, `<project>_<NN>_reframed_<stamp>/`, into `superseded/` with the manifest and decoy table that
  point into it (with or without step folders). It stayed, and the next run overwrote it.

**Ensembles and map-model scores**

- **Register census: build conditions from rna_denovo logs only.** The `extract_pdbs` logs MDATK writes
  beside extracted decoys (`models/extract-rNN.log`) were read as build logs, so a register the secondary
  structure imposed was reported UNFORCED, or the group UNKNOWN, and 60 of them filled the cap on the
  logs read; the cap now counts rna_denovo logs only.
- **Register census counts each decoy once** when the decoys are connected and *Also count the decoys the
  decoy table lists* is ticked (a relative and an absolute path of one file were counted twice).
- **Ensemble comparison (pilot): seeds as Rosetta used them.** The seed check compared the `-jran` text;
  it now reads seeds as the run audit does (the logged `real_seed`, `-constant_seed`, `-seed_offset`), so
  a run without `-constant_seed` (Rosetta then ignores `-jran`) is reported as random, not matched, and
  another `-seed_offset` as another seed.
- **Matched runs need the decoy table.** `--matched-runs` without the table's `run` column, or with no
  run in both arms, stops with an error instead of comparing 0 decoys, and the planner asks for the decoy
  table.
- **A reference typed as FASTA** in the census and comparison steps is written beside the script and
  passed with `--fasta` (run together into one shell word, it failed with "the reference sequence is
  empty").
- **A matched-groups suffix starting with `-`** (`pres` / `pres-free`) works: the census script passes
  `--pair-suffix=-free`, which argparse no longer takes for an option.
- **Map-model score and body hybrids: `qscore/` moves with a superseded run** (also after the method was
  changed), so the ChimeraX logs its report names stay those of that run; in a plan without step folders
  each step writes them into its own `<project>_<NN>_qscore/` instead of one `qscore/` all steps shared.
- **Model searches skip `superseded/`**: `mdatk ensemble census -r` and the folders given to `mdatk
  decoys` no longer count the decoys of runs RNAdo moved aside with the current ones.
- **The ChimeraX time limit ends ChimeraX behind a launcher**: ChimeraX runs in a process group of its
  own, which the time limit (`--timeout`) ends whole (`xvfb-run -a chimerax` with the ChimeraX it
  started); a SIGTERM or SIGHUP to MDATK (RNAdo's *Stop*) ends that group too.
- **`mdatk ensemble regions` leaves out tables ChimeraX stopped inside** (no `Overall mean Q-Score` line:
  the log of a failed model, which `map score` keeps): they are listed as not ranked and the command ends
  with status 1, so a failed model no longer ranks on its truncated table.
- **`mdatk map score` of empty slots only** says that every input is an empty slot of a model check (it
  failed with a blank reason).

**Decoy interfaces and DSSR**

- **DSSR engine: stacking inside stems.** DSSR's `stacks` list leaves out stacking within stems, so
  `mdatk pdb annotate --engine dssr` wrote no STACK record for any stem (and the refinement's *Stacking
  from the annotation* restrained loops and junctions only). The stacking inside each stem is now read
  from its consecutive pairs (`stems[*].pairs`, neighbours along each strand); checked on DSSR 2.9.4 JSON.
  Cross-strand stacking inside a stem (only in DSSR's `--non-pair` list) is still not reported.
- **DSSR engine: a relative executable path works.** `--dssr-exe bin/x3dna-dssr` or `./x3dna-dssr` (and a
  planner step's path relative to its folder) failed with 'not found' because DSSR runs in a temporary
  folder; the path is now made absolute first.
- **Decoy interfaces: unreadable FARFAR2 fixed residues are a step error.** With *Rebuilt residues: not
  fixed in the FARFAR2 step*, an `-input_res` MDATK cannot read (`A1-6 B:7-8`) passed every check and then
  aborted the whole `workflow write`; the step now reports it and is skipped.
- **Decoy interfaces: score filters keep the typed threshold.** `--filter` and the census log rounded it
  to 6 digits (`score <= -1500.125` ran as `<=-1500.12`); the exact value is written now.
- **`mdatk pdb interface`: models with the same file name stay apart.** Decoys of different runs
  (`r1/S_1.pdb`, `r2/S_1.pdb`) got the same `model` value and overwrote each other's `--keep` files; they
  are named by path where file names repeat, as in the census, and kept as `r1_S_1_dssr.pdb` and so on.
- **Decoy clusters: exact cut and medoid ties.** Fingerprints exactly at the Jaccard cut (e.g. 9 of 10
  shared at 0.1) were split into two clusters, and exact medoid ties could pick a later member instead of
  the seed (float32 rounding); distances are computed in float64 now.
- **Segment support: strands without chain ids.** In files with blank chain ids (Amber / cpptraj frames)
  consecutive residue numbers across a strand break counted as backbone neighbours, so real contacts were
  dropped and segments ran across strands. A strand now ends at a chain change, a TER record, a 5' end
  without its phosphate or an O3'-P gap over 4 Å; such a file gives the same support as with chain ids.

**RNAdo, GROMACS and menu entries**

- **GROMACS steps that name their GPU** with `-gpu_id` or `-gputasks` among the extra mdrun flags get no
  `CUDA_VISIBLE_DEVICES` from RNAdo or `workflow run` any more: the ids count as the step's own GPU
  (among the GPUs its Environment leaves visible, as NAMD's `+devices`), so `-gpu_id 1` on a two-GPU
  workstation runs on GPU 1 as in 0.0.11 instead of stopping mdrun on an invalid device id.
- **A run that completes while RNAdo asks which completed runs move aside** is no longer moved: only the
  runs the question listed move, and a step whose run completed while the question was open is not
  written (the output log and a message say so; write it again), so a step that reads that run keeps its
  inputs.
- **The Commands tab** no longer lists the case patterns of the set-reading loop (`/*) MODELS+=("$f")`,
  `*) MODELS+=("../$f")`) as commands of the steps that take a set of models; it shows their program
  only.
- **Decoy validation template:** the FARFAR2 models step's decoy table is no longer connected to the
  model check and the decoy-interface step. It lists every decoy by its extracted file, not the cluster
  centres those steps check, so their score columns stayed empty and score limits failed every model.
- **Menu entries of a program whose path holds a `%`** (an AppImage in a folder such as `pct 100%`) now
  appear in GNOME-family menus: the program starts through `env` (`sh` when the path also holds a `=`).
  Before, `mdatk desktop install` reported success and GLib dropped both entries.
- **`mdatk --help`** names ChimeraX's Q-score for the `map` command, not Phenix's.

## 0.0.11 (2026-10-31)

### RNAdo, a program of its own

- The workflow planner, until now the *Project Planner* of the analysis window, becomes **RNAdo, MDATK's
  workflow planner**, a program of its own (`mdatk/gui/rnado.py`). The **script wizard**, the **PDB
  clean-up** and the **structure builder** moved with it from the analysis window into its header bar.
- RNAdo's window holds the plan canvas with its toolbar and details pane, the output log panel (below)
  and a status bar with the planner's status line, the progress bar and *Cancel*. Header bar: *Open*
  with the recent projects, *Save*, the three tools; its menu has *New project*, *Open project…*,
  *Save*, *Save as…*, the tools, *Show the output log*, *Project log…* and *About RNAdo*. Shortcuts:
  Ctrl+N, Ctrl+O, Ctrl+S, Ctrl+Shift+S, Ctrl+Shift+W (wizard), Ctrl+L (log panel).
- RNAdo opens, saves and remembers the same project files (`*.mdatk.toml`) as the analysis window and
  runs without it. Closing RNAdo during a run asks first and stops the scripts.
- The planner, the wizard, the PDB clean-up and the builder use only a small host interface
  (`mdatk/gui/host.py`) and no longer know the analysis window. Background jobs and the run
  confirmation (`mdatk/gui/jobs.py`) are shared by both windows; the runner can mark every line with
  its step and pass standard error apart (command-line output unchanged).
- **Output log panel** (`mdatk/gui/logpanel.py`) at the bottom of RNAdo's window: the planner's
  messages (files written, previous runs checked, runs used or dropped) and every line of the scripts
  it runs, each marked with its step (`[03] …`), with start, finished, failed, cancelled, waiting and
  not-started lines. Standard error is red, lines starting with ERROR (and failed steps) bold red,
  lines starting with WAITING (and waiting steps) amber. *Step* filters by step, *Last run* shows the
  stored log of the selected step's last run (from the project's step log); the panel follows new
  lines, copies, saves or clears them, folds away (Ctrl+L) and unfolds for a run. Lines are inserted in
  batches, the panel keeps the last 5 000–6 000 lines, and a script that prints faster than the panel
  can show gets lines skipped, with a note of how many, so the window stays responsive.
- **Starting RNAdo:**
  - `rnado [PROJECT] [--open wizard|pdb|builder]` and `rnado-gui` (the same without a terminal), new
    entry points of the source installation; `rnado ACTION …` is `mdatk workflow ACTION …` (`tools`,
    `check`, `write`, `run`, `status`, `generate`, `template`, `restraints`);
  - `mdatk rnado …` (the same as `rnado …`), `mdatk gui --rnado` (alias `--planner`) and
    `mdatk gui --open TOOL`, `python -m mdatk.gui.rnado`;
  - in the analysis window, the header-bar menu *RNAdo*: *Open in RNAdo…* (Ctrl+P), *Script wizard /
    PDB clean-up / Structure builder: open in RNAdo…* (Ctrl+Shift+W for the wizard). It saves the
    project first when it has unsaved changes (it asks), then starts RNAdo on the project file
    (`mdatk/gui/launch.py`).
- **The plan's files for the analysis:** *Use the plan's files* (analysis window, Input & cleaning;
  *Use the plan's files as inputs* in its *RNAdo* menu) takes the topology and trajectories that the
  plan's MDATK analysis step reads, from the plan saved in the project file; with several analysis
  steps it asks which. *Use for analysis…* on such a step in RNAdo saves the plan for it.
- **Both programs on one project** (`mdatk/gui/projectui.py`): RNAdo writes only the file's plan (the
  `workflow` section, `projectfile.edit_workflow`) and leaves the analysis settings as the file has
  them; the analysis window saves the plan it finds in the file with its own residue-group renames
  applied, and RNAdo follows those renames in its unsaved plan. Each program notices when the other
  saved (focus, file monitor), takes the other's part, reloads its own when it has no unsaved changes
  there, and otherwise asks in a bar above its content.
- Generated workflow files are the same as in 0.0.10, apart from the version in their headers.

### Logo, icons and stand-alone builds

- RNAdo's logo, wordmark banner and icons (`mdatk/assets`: `rnado-logo.png`, `rnado-wordmark.png`,
  `rnado-icon.svg` and PNGs from 16 to 512 px, 0.8 MB in all) are drawn by
  `packaging/make_rnado_art.py` from a real A-form RNA model: the ideal duplex of `mdatk.builder`,
  read back with `pdbtools`, drawn as P-atom ribbons and C4′–C1′–N1/N3 rungs with beads. The helix
  keeps its geometry: 11 bp per turn, right-handed, pairs 5 Å off the axis and inclined, a narrow, deep
  major groove (11.3 Å) and a wide, shallow minor groove (19.6 Å); the tornado funnel only tapers the
  radius (twist, rise and grooves kept). Reds, red-orange highlights, white and black; the wordmark's
  letters are outlines of Inter Black Italic (SIL Open Font License 1.1, no font file shipped). The
  script is seeded and reproducible; the images are committed, so neither the GUI nor the builds draw
  anything. The wordmark heads the README.
- The stand-alone builds have RNAdo as a second program: `rnado-gui` (windowed; `rnado.ico` on Windows)
  from `packaging/entry_rnado.py`, with `mdatk/assets` bundled. AppImage: `AppImage rnado ARGS` and a
  link named `rnado` start it; the MDATK desktop entry has an *RNAdo (workflow planner)* action, and
  `rnado.desktop` and the hicolor icons are in the AppDir. Windows installer: Start-menu entry *RNAdo*,
  an optional desktop shortcut and an optional launch. `data/rnado.desktop` for source installations;
  `assets/*` is package data. `packaging/smoke_test.py --rnado` starts RNAdo, and the release workflow
  runs it on the Linux jobs.

### Fixes from the release review

- Co-editing:
  - the analysis window's *Save* asks its questions first, then re-reads the file, replays its
    residue-group renames on the plan RNAdo saved and writes, all under one file lock (re-entrant
    within the process). A plan RNAdo saves while *Replace them?* is open is kept; when the analysis
    settings change again meanwhile, the question is asked again;
  - RNAdo's save re-reads the file, takes newer analysis settings, writes the plan and records the
    file state under one lock, so the state it keeps is the one it merged with and wrote;
  - *Reload them* in the analysis window's change bar loads the file as it is: the window's pending
    group renames go with its other unsaved edits instead of being replayed on the plan;
  - RNAdo works out the group renames from the old and new group lists when it takes new analysis
    settings, follows them in its unsaved plan, in the plan last read and in the saved one, and reloads
    the forms of open wizards. A plan changed only by those renames is no conflict;
  - *Save* without edits in the analysis window, when another program saved newer analysis settings,
    reloads them ("Nothing to save") instead of writing the older copy back; *Save as* gives the copy
    the newest settings;
  - *Use the plan's files* keeps the file state, the pending change bar and the settings it offers; a
    save after a shown bar replaces those without asking again, newer ones are asked about;
  - opening a script wizard (stand-alone or a step's) and choosing a tool no longer marks the plan as
    changed, although the wizard fills in defaults.
- Launch and runs:
  - scripts and programs that RNAdo runs get **your own `PYTHONPATH`**: *Open in RNAdo…* from a source
    checkout puts MDATK's folder on RNAdo's `PYTHONPATH` only when it is not a site-packages folder and
    records your value (`MDATK_ORIG_PYTHONPATH`), which `frozen.child_env` gives back, so another Python
    a step runs (ParmEd, a conda environment) no longer imports MDATK's packages;
  - the **output log panel is bounded**: a flush inserts at most 2 000 lines, the newest, with a note
    per step of how many were not shown, and a flooding script pauses 1 ms per 2 000 lines. `seq 1
    1000000` run from RNAdo stalls the window for about 0.1 s at most (was 24 s), and *Cancel* is
    handled on time;
  - **AppImage `rnado` actions**: `AppRun` runs `mdatk rnado …` for a first argument `rnado` and for
    links named `rnado*`, so `AppImage rnado write|run|status|tools …` work; the window opens in that
    process with the program name `rnado`, so its WM_CLASS is RNAdo's;
  - **how RNAdo is started** follows how MDATK runs: the AppImage again only when MDATK itself runs
    from it (its executable lies in `$APPDIR`), with `APPIMAGE_EXTRACT_AND_RUN=1` (and `NO_CLEANUP=1`,
    so RNAdo leaves the shared extracted folder in place) when the AppImage runs extracted, without
    FUSE; otherwise the `rnado-gui` next to the program, or `python -m mdatk.gui.rnado`. The start is
    watched for 3 s: an error status is shown in the analysis window instead of "Started RNAdo", and a
    window closed meanwhile is left alone;
  - **run tokens**: the planner gives a run its token only once the run has started, so a refused
    *Run step…* no longer orphans the markers and spinner of the run in progress.
- The analysis window cancels its pending settings check when it is destroyed (Gtk-CRITICAL warnings).
- Tests: the example test (`test_example_generator`) compares the shipped `examples/namd_mdff` without
  the date in script headers, so it **no longer fails on every day after the example was generated**;
  the test of chain reads replaced while running waits for the read to start.
- `examples/namd_mdff` regenerated (version in the headers).
- Help texts, docstrings and project-file comments say RNAdo for the planner: `mdatk workflow` is "the
  plan of RNAdo, MDATK's workflow planner, and its script generators", and the `workflow` key of a
  project file is commented "RNAdo's plan and script wizard".

## 0.0.10 (2026-10-30)

### L-RNA names before tleap; Windows cursor

- With an own L-RNA library, the Amber build script checks the L residue names **before tleap runs**:
  a standard-library helper (`scripts/lrna_names.py`) reads the L names of the renamed PDB, the units of
  every library the tleap input loads before `loadpdb` (a name in leap's search path is looked up in
  `$AMBERHOME/dat/leap`) and its `addPdbResMap` lines (also over several lines, comments ignored), and
  stops on a name that is neither a unit nor mapped, which tleap would read as the lanthanum or
  lutetium ion (LA / LU). A library it cannot read gives a warning. The planner uses the same parser
  and warns about the names even when an earlier step makes the structure.
- These checks come only with an L-RNA set-up: *My own files* under *L-RNA library*, a structure known
  to have L residues (*Force L for*, an L helix, an input PDB with L sugars), or an own library that
  looks like an L-RNA one (atom types LD / LH / LE, or nucleotide units named the L-RNA ways: LA…,
  A0…, 0A…). D builds with, say, a ligand library, and modified-nucleotide D libraries such as
  `all_modrna08.lib`, are written as before (none of AmberTools' 86 libraries triggers the check;
  Dudek & Trylska's `nucleic12_LRNA.lib` does, and passes).
- In the Windows build the mouse pointer no longer disappears over the structure panel: GDK there maps
  only some cursor names to system cursors and the build leaves the cursor theme out, so
  `mdatk/gui/cursors.py` asks for cursor types with Win32 system cursors (elsewhere the named cursors,
  with the type as fallback).

### Previous runs and separately run production

- **Check previous runs** (planner toolbar, right-click menu, details pane, `mdatk workflow status`)
  finds the outputs of a step's earlier run, also under an earlier time stamp (each iteration of a
  project may get a new one), and marks the box **done**, **partial** or **missing**. Only the files
  the step's scripts make count; Amber MD stage outputs must also end with pmemd's closing lines, so a
  run in progress is partial (`mdatk/workflows/runstate.py`).
- A step can then **use those outputs** (*Use this run*; `adopted` in the project file): the steps after
  it read them, and it is not written or run again (the master script and the summary say so). *Stop
  using it* undoes it; *Run selected steps* / *Run all…* ask whether to skip such steps; the planner
  warns when a file of the run disappears. `mdatk workflow status [--step N] [--adopt | --forget]
  [--json]`; `workflow run` skips steps that use an earlier run and says so.
- A step whose production runs in a separate script no longer reports success before that script has
  finished. Before 0.0.10 the main script of an Amber MD step whose stages were all production held
  only the preamble and "succeeded" without running anything. Now the main script runs the stages
  before production (for GROMACS also the conversion) only while production has not finished, and
  **waits** (exit status 75, naming the script to run); the steps after it do not start, and
  `mdatk workflow run` exits with 75. Once production has finished, the stages after it and the dry
  PDB run and the step succeeds. A main script written by an older version is treated as waiting.
- `mdatk workflow run / write --run --include-separate` and a check box in the run confirmation run the
  separate scripts too, each right after its step's main script (not again once finished).

### Residue groups and located errors

- **Residue groups follow their names and the topology.** Renaming a group renames it everywhere the
  project uses it (analysis groups, selections, panels, charts, representations, PDB export, planner
  steps; `group:Older` and `group:Old_2` stay; notes are never rewritten); empty, invalid and taken
  names are refused. Deleting a group that is still used says where. Choosing a topology fills empty
  or untouched default groups with one group per chain (`mdatk/chaingroups.py`), and *Groups from
  chains* adds the chains no group covers yet. `Project.rename_group` and `Project.group_references`.
- **Selection and group errors say exactly where they are.** Every problem names its setting
  ("Analyses › Hydrogen bonds › Group B: unknown residue group 'Tagret' (defined: Aptamer, Target);
  did you mean 'Target'?"), shows MDAnalysis' own message next to the selection as written and as
  expanded, and says which group or part of a selection matched no atoms (`mdatk/problems.py`:
  `Problem`, `SelectionError` with field path, page, location and token; `Project.problems()`).
- The GUI checks the settings as you type: red count badges on the page buttons, flagged fields with
  the message as tooltip, tinted table cells, and a problems list that jumps to the field.
- **Only what is about to run can block it**: a wrong setting is an error if the run uses it and a
  warning otherwise. The structure view's settings are errors only while the view is rendered, so a
  0.0.7 project with a stale proximity set renders charts and PDBs with the video off again. A group's
  own definition is an error only when something about to run selects it; circular definitions are
  reported at every group of the circle; a failing run on a panel's or chart's groups is reported at
  that panel or chart; a PDB atom subset of only commas is a located error instead of a crash.

### Custom scripts

- **Custom scripts as planner steps** (`user-script`, *Custom*): type a bash or Python script into a
  step, or pick a script file, declare the files it reads and writes, and connect them to other steps
  like any program's files. MDATK copies the script into the step folder, passes the file names as
  `MDATK_IN_<NAME>` / `MDATK_OUT_<NAME>` and `{in:…}` / `{out:…}` arguments, and stops the step when a
  declared output is missing (`mdatk/workflows/userscript.py`).
- The run script removes the declared outputs before the script starts and writes a stamped completion
  marker last, so a stale or partial output never passes; a fixed-name output belongs to the stamp
  whose marker is there. Errors for two steps that write the same output file and for an output that is
  one of the step's own inputs; plain file names may not start with `+`; an optional input with
  several connections and no file expands to no word.
- Wizard: taller boxes for multi-line options (`Option.rows`); the *Files* page follows input ports
  that change through a record list.

### Other fixes

- Chain groups: a chain read or topology timer no longer reaches a project loaded since; renames and
  chain fills retitle only panels with automatic titles (default titles such as "RMSD" stay); *Groups
  from chains* only adds groups; group lists with empty items are renamed and found. VMD keeps chain
  qualifiers and translates chain-group selections, so chain groups colour their own chain.
- `examples/namd_mdff` regenerated (headers, `adopted` field).

## 0.0.8 (2026-10-29)

### MDFF in NAMD on the Amber topology

- New planner step **NAMD · MDFF (Amber topology)** (`namd-mdff`, category *Refinement*): MDFF in NAMD
  on the Amber topology. NAMD reads the parm7 as built (`amber on`, `parmfile`, `ambercoor`), so CP,
  NBfix19, 0BPh, the L-RNA types and dihedrals, the Mg²⁺ pair terms and HMR are kept. A sander / NAMD
  energy comparison proves it before fitting; a mismatch stops the script.
- Solvated (periodic, PME, LJ correction, NVT; default) or vacuum (dry topology, optional GBIS) runs;
  stages: minimisation, MD with a ramp of the map coupling, MDFF and a final minimisation with strong
  coupling. Finished runs are skipped while their inputs are unchanged.
- Its chirality and base-pair restraints **keep L-RNA sugars L**; it never uses VMD's D-only
  stereochemistry tools. The secondary-structure dihedral restraints of the MDFF paper (Trabuco et al.
  2008) hold the torsions of base-paired residues; base pairs are flat-bottom `extraBonds` walls. All
  restraint files are NAMD `extraBonds` files.
- Preparation helper `scripts/namd_mdff.py` (standard library only): reads parm7 / rst7, MRC / CCP4 and
  OpenDX maps, finds the map's frame after tleap moved the solute, writes the potential (cropped and
  tested against the periodic cell exactly as NAMD tests it), the coupling PDB, the restraints and the
  cell; the final model returns to the map's frame with the chains and residue numbers of the
  map-frame model.
- Template *Model + map → Amber build → NAMD MDFF* (rectangular box; NAMD fits the potential into a
  truncated octahedron only with a small margin, and the planner warns about one).
  `examples/namd_mdff/` holds a D + L test case.
- Citations: NAMD (Phillips et al. 2020); MDFF (Trabuco et al. 2008) verified from the paper.

### Generated L-RNA library

- The Amber build can **generate the L-RNA library** from the force field in use (OL3 or OL3 + CP;
  option *L-RNA library*: automatic, generated or own files). The D units are mirrored and named LA LC
  LG LU (LA5 / LA3 / LAN …) inside and out, O5′ and O4′ get their own types (LD, LH; LE with CP), and
  every term of their D twins is repeated with dihedral and improper phases mirrored. A D duplex and
  its mirror image are tested to the same energy. The generator refuses odd-phase terms without a
  twinned type and the generated library with an own CP residue library; *Automatic* leaves own L-RNA
  set-ups alone, so 0.0.7 projects build as before.
- The topology check counts the residues carrying the L types against the L residues of the PDB that
  the final tleap read: D units loaded for L residues stop the build (tleap really loaded L units).
- **Lanthanide trap:** a library whose units are named otherwise (A0 / C0 …) and no `addPdbResMap`
  made tleap build LA and LU as lanthanum and lutetium ions without any warning. The planner reads the
  extra libraries' unit names and the map lines and reports every unmapped L name as an error with the
  map lines to add; the topology check stops on a residue named as a nucleotide with fewer than 10
  atoms, now also for dry L-RNA builds.
- `namd-mdff`: *L residues* declares the L residues by topology number for libraries that write D
  names into their units.

### Regression test and examples

- Steps that existed in 0.0.7 write the same files as before: `tests/golden.py` records every file the
  planner writes and every planner message for every template, every step type (each option changed
  one at a time), typed secondary structures and the example projects (193 cases), and
  `tests/test_golden.py` compares them with the 0.0.7 output. Intended changes: the topology check
  (and the dry L-RNA build script that now runs it).
- `examples/rna_plan.mdatk.toml` and `examples/aptamer_target.mdatk.toml` had been committed empty in
  0.0.4 (and shipped empty since); restored from 0.0.3d.

## 0.0.7 (2026-10-25)

- Independent steps can **run at the same time** (*Parallel* in the planner toolbar, 1–64, saved as
  `workflow.parallel`, default 1; `mdatk workflow run / write --run --parallel N`, checked before any
  file is written). Each step starts when the steps it reads from (through the planner's connections)
  have succeeded; plan order otherwise.
- A failure stops the steps that depend on it; independent steps carry on. Cancel or Ctrl-C stops every
  running script; the final error names each failed script and why. An error of the output itself
  (e.g. `| head` closing the pipe) ends the run instead of hanging. Output lines carry the step number
  when scripts run side by side; the command line writes each line in one piece.
- A box shows an **animated marker** while its script runs: a turning arc, a dashed ring while it waits,
  then a tick, a cross or a dash until the next run. Marks of a run started before a project reload, or
  after the planner closed, are ignored.

## 0.0.6 (2026-10-25)

- The Project Planner can **run a selection of steps**: tick the boxes (check box in the title bar,
  Space on the selected box, the right-click menu, *Tick all steps* / *Untick all steps*), then *Run
  selected steps (N)*: it writes the ticked steps' files and runs their main scripts in plan order,
  whatever order they were ticked in. Notes and the MDATK analysis box have no check box; the ticks are
  not saved. *Run…* is renamed *Run all…*.

## 0.0.5.1 (2026-10-25)

- *Separate HO and O2 Lennard-Jones types first* is on by default for new projects: tleap merges HO with
  water HW, so the NBfix19 HO pairs otherwise apply to every water hydrogen. Projects saved earlier keep
  their setting; turned off, the planner warns.
- On AmberTools 26 the `MG` unit carries type `Mg2+` with charge +2 (checked on a built nanoMg / TIP3P
  topology), so earlier versions applied the published ion terms too; tleap's "MG has a charge of 0"
  message is misleading.
- Two-pass builds leave Mg²⁺ lines under extra ParmEd commands out of the dry pass.
- Topology check: solvent is classified by residue, never by atom type name; the log lists the
  Lennard-Jones types shared by solute and water atoms.

## 0.0.5 (2026-10-25)

- The Amber build **checks the finished topology** (*Check the final topology*, on by default) and stops
  when a box meant to be neutral is not, fewer Mg²⁺ than requested are present, a Mg²⁺ does not carry
  +2, or (microMg / nanoMg) the ion lacks its published Lennard-Jones terms or a solute atom type has no
  Mg²⁺ pair term.
- L-RNA and other non-standard atom types get the Mg²⁺ pair terms of their D-RNA twins (*L-RNA atom
  types*: LD and LE as OS, LH as OH; *Extra Mg²⁺ pair types* for any library). Before 0.0.5, with
  microMg / nanoMg, the combination rule bound Mg²⁺ to the oxygens of an L-RNA library several times
  too strongly.
- The microMg / nanoMg frcmod defines the ion's terms for both type names in use (`Mg2+` and `MG`).
- The L-RNA fixes (atom types, NBfix19 / 0BPh and Mg²⁺ pairs) no longer depend on MDATK naming the L
  residues: an input PDB may already have L names.
- The Mg²⁺ block only adds `changeLJPair` lines, so pair terms set earlier under extra ParmEd commands
  are not reset; planner errors and warnings for types without a reference.
- Documentation: the plan for a future C++ version (`docs/ARCHITECTURE_CPP.md`) updated.

## 0.0.4.1 (2026-10-22)

- The Linux AppImage is built on Rocky Linux 9 (glibc 2.34) with Rocky's Python 3.12 and GTK 3; the 0.0.4
  build needed glibc 2.35 and did not start on RHEL 9. The glibc check now fails the build.
- The AppImage carries the Wayland client libraries in `_internal/fallback` and uses them only on hosts
  without them (minimal or server installs).
- Smoke tests on a clean Rocky Linux 9 and on Ubuntu 22.04; the Windows build keeps MDAnalysis' C
  diagnostics as warnings for GCC 14+. Releases get files only when every build and test passed.
- Planner: selecting a step no longer scrolls the canvas back to the top.
- Citation of PDB 4JRD (Safaee et al. 2013) verified against the paper.

## 0.0.4 (2026-10-21)

- The structure builder also makes **parallel and Hoogsteen-paired duplexes and triplexes**:
  reverse Watson-Crick, Hoogsteen and Hoogsteen/Hoogsteen (4JRD-type) parallel duplexes,
  reverse-Hoogsteen antiparallel duplexes, and triplexes with a Hoogsteen (U·A-U, C+·G-C) or
  reverse-Hoogsteen (A·A-U, G·G-C) third strand; D or L, mismatches reported, C+ written as C.
- PDB clean-up: `--strip-5p` (*Remove 5′-terminal phosphates*) for Amber.
- MDATK runs as a **stand-alone AppImage or Windows program** without Python (PyInstaller, with Barnaba
  and FFmpeg bundled; the Windows build is a beta).
- Value fields (spin buttons, drop-downs, sliders) no longer change when the mouse wheel scrolls past
  them; the canvas keeps wheel zoom.

## 0.0.3d (2026-10-20)

- The Amber build declares the L-RNA library's atom types (LD, LH) for tleap and adds the NBfix19 / 0BPh
  pairs for its bridging-oxygen type, as in the validated hand-written L-RNA ParmEd input; ParmEd skips
  them without L residues.
- Citations of Arnott 1972, Phenix 2019, Coot 2010, AceDRG 2017, eLBOW 2009, Afonine 2018, Casañal 2020,
  CCP4 2023, CCD 2015 and PubChem 2023 verified against the papers.
- `docs/ARCHITECTURE_CPP.md` and `LICENSING.md`: the plan for a future C++ version and its licensing.

## 0.0.3c (2026-10-18)

- MDATK **builds starting structures** (`mdatk build`, the structure builder window, a planner step):
  ideal A-form helices of either chirality from the Arnott fibre monomer, base mutations with
  compensatory partners, rigid-body fits into a map.
- It writes **restraint dictionaries** for the L-RNA terminal residues Coot and Phenix do not know
  (acedrg / phenix.elbow from built-in L SMILES, renamed to the model's atom names; `mdatk dict`;
  PubChem SMILES only on explicit request).
- Planner steps for **real-space refinement** with Phenix 1.21 / 2.x and Coot 0.9 / 1.x (batch), with
  checks for names, terminal variants and dictionaries; templates *ideal helix → Amber MD* and *model +
  map → dictionaries → Phenix → Coot*.
- microMg is available with TIP4P-D as well (the authors' parameter-file values; N. Schwierz confirmed
  that the paper tables carry transcription errors).
- `ccd` scheme: a 5′ end that keeps its phosphate keeps the CCD component name (0G).

## 0.0.3b (2026-10-18)

- MDATK finds **base pairs** in every *n*-th frame (builtin canonical-pair detection or the optional
  [Barnaba](https://github.com/srnas/barnaba)) and shows them in a **secondary-structure arc panel**; a
  **sequence panel** spans the width of the video; both glow and colour with the structure view.
- The structure view can be **zoomed and centred** on a residue or the origin, saved in the project
  (mouse-wheel zoom in the GUI).
- `mdatk pdb annotate` writes base pairs, stacking and dot-bracket into a PDB file as REMARK 950
  records.
- The real-frame preview shows real residue names, chain ids and base pairs.

## 0.0.3a (2026-10-18)

- A project is **one commented TOML file** (`*.mdatk.toml`) holding the settings, the planner workflow,
  notes and a log of every step that ran (moved to `<name>.log.toml` beyond 50 MB); JSON presets are no
  longer read. Generated scripts can be run on request, each run logged in the project file.
- MDATK repairs and renames **PDB files** (ChimeraX damage, L-RNA detected from the sugar chirality,
  Amber / CCD / Rosetta names, chain ids, numbering, SEQRES); this replaces `to_lrna.sh` in the Amber
  build.
- Every script, run log and the *About* dialog **cite** the programs, force fields and parameter sets the
  project actually uses (BibTeX export).
- Amber: OL3 + CP retyped residue library; TIP4P/2005 water with microMg / nanoMg and the authors' Cl⁻.
  The default build (CP library, NBfix19, 0BPh, HMR) and a CP + TIP4P/2005 + nanoMg build were run with
  tleap and ParmEd, and the default build was converted to GROMACS and run with grompp / mdrun.
- GUI: icon bar and a permanent 520 px side bar; *Open project* drop-down with recent projects and the
  demo; nothing loaded at start-up; file choosers name their extensions; PDB clean-up window, project
  log, About with the project's citations.

## 0.0.2c (2026-10-16)

- **3D representations** of residue groups: VMD-style cartoon (New Cartoon with base slabs), ribbon,
  tube, licorice, VDW spheres, surface and trace, drawn by a built-in numpy z-buffer renderer (no OpenGL,
  headless too) or the optional VTK renderer; glow, fog and translucency.
- **Density maps** (MRC / CCP4): a simulated map, a rigid-body fit of the model (locally normalised FFT
  search, refinement) and a projected shadow behind the structure view; `mdatk density`.
- Optimised 12-6 Mg²⁺ models **microMg / nanoMg** in the Amber build, carried over to GROMACS.

## 0.0.2b (2026-10-15)

- MDATK also **writes the inputs and scripts that come before the analysis**: a script wizard and a
  free-form **Project Planner** generate consistently named control files for Rosetta FARFAR2, SimRNA,
  RNAMake, Amber (tleap / ParmEd / pmemd), GROMACS and VMD, from sequence to MD ensemble, with logic
  checks (errors, warnings, infos); files are named `<project>_<step>_<tool>_<time>.<ext>`; command
  line `mdatk workflow`.
- Amber defaults reproduce the reference protocol (OL3 + CP, NBfix19 / 0BPh, SPC/E, min1 → production);
  the GROMACS conversion keeps the off-diagonal Lennard-Jones pairs that ParmEd and acpype drop.

## 0.0.2a (2026-10-15)

Package version 0.0.2.

- The main window is the figure: the same panel code as the video, at its aspect ratio, filled with
  example data or the real reference frame; drag panels to swap them, drag the structure to rotate it.
- Data keys may name their own groups (`contacts@Target+Mg/atom_pairs`); C4′ backbone RMSD; whole-number
  ticks for counts; residue-number tags; framing that never zooms on rotation.
- cpptraj inside a conda environment (`--conda-env`); one timestamp per run on output names.

## 0.0.1 (2026-10-12)

- First release: an offline, Linux-native GTK 3 application with a companion command line that analyses
  MD trajectories of RNA systems (cpptraj cleaning; RMSD, contacts, H-bonds, O–Mg–O bridges and Mg
  occupancy, π–π stacking, intermolecular energy in one streaming pass; cached results) and renders
  multi-panel MP4 videos, time charts and selected-frame PDB files; synthetic demo system.
