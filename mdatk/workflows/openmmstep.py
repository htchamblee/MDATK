"""OpenMM MD stages on the Amber build's topology (parm7 + rst7).

OpenMM reads the parm7 itself (``AmberPrmtopFile``), so everything the Amber build put into it is used as
Amber uses it: the OL3 + CP atom types, the NBfix19 / 0BPh off-diagonal Lennard-Jones pairs and the microMg /
nanoMg pair terms (OpenMM switches to a ``CustomNonbondedForce`` with the topology's A / B table when the
table breaks the combining rules), the L-RNA library's types and dihedrals, the 12-6-4 C coefficients
(``LENNARD_JONES_CCOEF``), the extra points of four-site waters (virtual sites) and HMR masses.

The stages mirror the Amber MD step's (min1 -> min2 -> heat -> NPT eq -> NPT eq without positional
restraints -> production, the same temperatures, restraint weights, cutoff and time-step rules): energy
minimisation (L-BFGS), MD with OpenMM's Langevin middle integrator (friction = gamma_ln) and the Monte Carlo
barostat, PME with the same real-space cutoff, bonds to hydrogen constrained and rigid water.  Positional
restraints take an Amber mask and Amber's restraint_wt; the helix distance restraints are read from the
DISANG file of the Amber restraint step and applied with Amber's flat-bottom potential.  A run helper
(scripts/openmm_md.py, copied into the step folder; it needs only Python with OpenMM) runs each stage run,
writes DCD frames, checkpoints (an interrupted run continues from its last one), the final state and an
Amber restart, and logs platform, device, atoms, time step and speed in lines the cluster profiles learn
from.

The system comes from the 'System' section: the Amber topology, or AMOEBA (the polarisable multipole force field
amoeba2018.xml of OpenMM: Tinker's amoebabio18, with AMOEBA03 or AMOEBA14 water) built by the helper from a
PDB with every hydrogen (its 'setup' command): the nucleotides read under OpenMM's standard names (L residues
under the D names, whose parameters describe the mirror image exactly; the helper checks that they do) and
written back under their own, solvated in a truncated octahedron (or a cube or dodecahedron) with NaCl / KCl
and optional Mg2+, mutual polarisation, PME with 7 A real-space electrostatics and 12 A van der Waals cutoffs,
no constraints (1 fs, or 2 fs by multiple time stepping).  Its outputs are a system PDB (the topology for the
analysis), OpenMM states and DCD frames.

Either system can run in implicit solvent ('Solvent'): the Amber topology of a build without water with one of
the generalized Born models of OpenMM's AmberPrmtopFile (HCT, OBC1, OBC2, GBn, GBn2: Amber's igb 1, 2, 5, 7, 8),
AMOEBA with the generalized Kirkwood model of amoeba2018_gk.xml.  Trajectories are DCD or XTC.
"""

from __future__ import annotations

import os
import re
from typing import Any, Dict, List, Tuple

from .. import PROJECT_ABBREV, __version__
from .amber import (DEFAULT_STRIP, DRY_PROD, OUT_OF_DATE_FN, PART_EXT, SOLVENT_MASK, WATERS, AmberMDTool,
                    _stage_list)
from .base import (SEPARATE_CONDA, WAITING_EXIT, PortValue, Tool, env_section, fortran_float, require_file, script_header,
                   separate_check, shell_quote, skip_when_done, waiting_done, waiting_file)
from .budget import ALL_CORES, Resources, env_gpus, gpu_ids, gpu_step
from .cluster import CLUSTER_SECTION
from .namd import topology_facts
from .registry import register
from .schema import ANY, GeneratedFile, Issue, Option, Port, Section
from .scripts import embed
from .scripts import openmm_md as _helper

FINISHED_PATTERN = re.escape(_helper.FINISHED)
FINISHED_FN = ["# a stage run counts as finished when its log ends with the helper's closing line",
               f'finished() {{ [ -s "$1" ] && grep -q "{_helper.FINISHED}" "$1"; }}', ""]
ENERGY_DONE = "MDATK-OpenMM energy check: (passed|OpenMM only)"
IMPORT_CHECK = "# (the OpenMM import check)"  # a placeholder line of the generator, replaced or removed
GPU_PLATFORMS = ("CUDA", "OpenCL")
# file tags of the step's own files: a stage (or segment) run of the same name would overwrite them
RESERVED_TAGS = ("openmm", "openmm-md", "openmm-prod", "energy", "dry", "dry-prod", "final", "job", "setup",
                 "system")
SYSTEM_SOURCES = [("amber", "Amber topology (parm7 + rst7)"),
                  ("amoeba", "AMOEBA (polarisable multipoles, amoeba2018) from a PDB")]
AMBER = {"source": "amber"}
AMOEBA = {"source": "amoeba"}
EXPLICIT = {"solvent": "explicit"}
AMBER_EXPLICIT = {"source": "amber", "solvent": "explicit"}
AMBER_IMPLICIT = {"source": "amber", "solvent": "implicit"}
SOLVATING = {"solvate": True, "solvent": "explicit"}  # the AMOEBA options of the setup's solvation
SOLVENTS = [("explicit", "Explicit water"), ("implicit", "Implicit solvent")]
# OpenMM's generalized Born models (AmberPrmtopFile) with Amber's igb and the radii set the Amber manual recommends
GB_CHOICES = [(m, f"{m} (igb={_helper.GB_MODELS[m][0]}, {_helper.GB_MODELS[m][1]} radii)")
              for m in ("GBn2", "OBC2", "OBC1", "GBn", "HCT")]
GB_RESOURCES = {"HCT": "gb_hct", "OBC1": "gb_obc", "OBC2": "gb_obc", "GBn": "gb_gbn", "GBn2": "gb_gbn2"}
TRAJ_FORMATS = [("dcd", "DCD"), ("xtc", "XTC (OpenMM 8.1 and later)")]
# an AMOEBA system names its water HOH and its ions NA, K, CL, MG (OpenMM's names); the Amber names stay in, so a
# mask written for an Amber system means the same here
AMOEBA_SOLVENT_MASK = "!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+"
AMOEBA_STRIP = ":HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+"
AMOEBA_MASK_IONS = ("NA", "CL", "K", "MG")  # the ions those masks name; others are added when the system has them
# the salts of the AMOEBA section: the cation and anion of amoeba2018.xml (NaCl and KCl first, as before)
SALT_CHOICES = [(k, f"{k} ({_helper.ION_LABELS[c].replace('+', '⁺')}, {_helper.ION_LABELS[a].replace('-', '⁻')})")
                for k, (c, a) in sorted(_helper.SALTS.items(), key=lambda kv: (
                    ("NA", "K", "LI", "RB", "CS").index(kv[1][0]), ("CL", "F", "BR", "I").index(kv[1][1])))]
SALT_CHOICES = ([c for c in SALT_CHOICES if c[0] in ("NaCl", "KCl")]
                + [c for c in SALT_CHOICES if c[0] not in ("NaCl", "KCl")])
DIVALENT_CHOICES = [("MG", "Mg²⁺"), ("CA", "Ca²⁺"), ("ZN", "Zn²⁺"), ("SR", "Sr²⁺ (OpenMM 8.4 and later)"),
                    ("BA", "Ba²⁺ (OpenMM 8.4 and later)")]
# residues (other than nucleotides and single ions) amoeba2018.xml has templates for: amino acids with their
# protonation variants and caps (terminal variants are matched by their atoms), water
AMOEBA_RESIDUES = frozenset({"ALA", "ARG", "ASH", "ASN", "ASP", "CYD", "CYS", "CYX", "GLH", "GLN", "GLU", "GLY",
                             "HID", "HIE", "HIS", "ILE", "LEU", "LYD", "LYS", "MET", "PHE", "PRO", "SER", "THR",
                             "TRP", "TYD", "TYR", "VAL", "ACE", "NME", "HOH", "WAT"})
BOX_SHAPES = [("octahedron", "Truncated octahedron"), ("cube", "Cube"), ("dodecahedron", "Rhombic dodecahedron")]
# OpenMM's largest cutoff as a fraction of the width of a box OpenMM's Modeller makes: half its smallest diagonal
# element (cube w; dodecahedron w, w, w/sqrt(2); octahedron w, 2 sqrt(2) w / 3, sqrt(6) w / 3)
CUTOFF_PER_WIDTH = {"cube": 0.5, "dodecahedron": 0.5 * 2 ** 0.5 / 2, "octahedron": 0.5 * 6 ** 0.5 / 3}

_MD = {"kind": "md"}
_MIN = {"kind": "min"}
_AUTO_YES_NO = [("auto", "Auto"), ("yes", "Yes"), ("no", "No")]

STAGE_OPTIONS = [
    Option("name", "Name", "text", "stage", "Short stage name used in file names (letters, digits, hyphens), "
           "e.g. min1, heat, eq, prod."),
    Option("title", "Title", "text", "", "A free comment, written into the run's log."),
    Option("kind", "Type", "radio", "md", "Energy minimisation (OpenMM's L-BFGS minimiser) or molecular dynamics.",
           choices=[("min", "Minimisation"), ("md", "MD")]),
    # minimisation
    Option("maxcyc", "Iterations (maxcyc)", "int", 2000, "Largest number of L-BFGS iterations (0: until the "
           "tolerance is met). Amber's maxcyc counts cycles of its own minimiser, so the numbers do not match one "
           "to one.", minimum=0, maximum=10_000_000, requires=_MIN),
    Option("min_tol", "Tolerance", "float", 10.0, "The minimisation stops when the root-mean-square force falls "
           "below this (kJ/mol/nm; OpenMM's default 10).", minimum=0.001, maximum=10000.0, step=1.0, digits=3,
           unit="kJ/mol/nm", requires=_MIN),
    # dynamics
    Option("nstlim", "Steps (nstlim)", "int", 50000, "Number of MD steps (of each segment).", minimum=1,
           maximum=10_000_000_000, requires=_MD),
    Option("dt", "Time step (dt)", "float", None, "Time step in ps; empty: the system's own, 0.002 for the Amber "
           "topology (bonds to hydrogen constrained), 0.001 for AMOEBA, 0.002 for AMOEBA with 'Multiple time "
           "stepping'. 0.004 needs hydrogen mass repartitioning in the topology.", minimum=0.0001, maximum=0.01,
           step=0.001, digits=4, unit="ps", optional=True, placeholder="system's (2 fs; AMOEBA 1 fs)",
           requires=_MD),
    Option("restart", "Velocities", "radio", "auto",
           "auto: new velocities (at tempi) after a minimisation or at the start, otherwise continue the previous "
           "stage's.", choices=[("auto", "Auto"), ("new", "New"), ("continue", "Continue")], requires=_MD),
    Option("ensemble", "Ensemble", "radio", "nvt", "Constant volume or constant pressure (Monte Carlo barostat). "
           "Auto: NPT with explicit water, NVT with implicit solvent (which has no box): the equilibration and "
           "production stages are on Auto, so they run with either solvent.",
           choices=[("nvt", "NVT"), ("npt", "NPT"), ("auto", "Auto")], requires=_MD),
    Option("gamma_ln", "Friction (gamma_ln)", "float", 1.0, "Friction coefficient of the Langevin middle "
           "integrator in ps⁻¹ (Amber's gamma_ln).", minimum=0.0, maximum=100.0, step=0.5, digits=2, requires=_MD),
    Option("tempi", "Initial temperature (tempi)", "float", 0.0, "Temperature of new velocities (K); 0: the atoms "
           "start at rest. Unused, and greyed out, when the stage continues the previous stage's velocities "
           "(Velocities: Continue), unless the temperature is ramped: the ramp starts at tempi.", minimum=0.0,
           maximum=1000.0, step=10.0, digits=1, unit="K",
           requires=dict(_MD, **{ANY: ({"restart": ("auto", "new")}, {"ramp": True})})),
    Option("temp0", "Temperature (temp0)", "float", 300.0, "Thermostat temperature (K).", minimum=0.0,
           maximum=1000.0, step=1.0, digits=1, unit="K", requires=_MD),
    Option("ramp", "Ramp the temperature", "bool", False,
           "Raise the thermostat's temperature linearly from tempi to temp0 (every 100 steps) instead of setting "
           "temp0 at once.", requires=_MD),
    Option("ramp_steps", "Ramp length (steps)", "int", 20000, "Steps over which the temperature rises; the rest of "
           "the stage runs at temp0.", minimum=1, maximum=10_000_000_000, requires={"kind": "md", "ramp": True}),
    Option("pres0", "Pressure (pres0)", "float", 1.0, "Reference pressure (bar).", minimum=0.0, maximum=10000.0,
           step=0.1, digits=2, unit="bar", requires={"kind": "md", "ensemble": ("npt", "auto")}),
    Option("mcbarint", "Volume moves every (mcbarint)", "int", 25, "Steps between Monte Carlo volume moves "
           "(OpenMM's default 25; Amber's mcbarint defaults to 100).", minimum=1, maximum=100000, requires={"kind": "md", "ensemble": ("npt", "auto")}),
    Option("ntp", "Pressure scaling (ntp)", "radio", "1", "Isotropic (MonteCarloBarostat) or anisotropic "
           "(MonteCarloAnisotropicBarostat).", choices=[("1", "Isotropic"), ("2", "Anisotropic")],
           requires={"kind": "md", "ensemble": ("npt", "auto")}),
    Option("shake", "Constrain bonds to hydrogen", "bool", True, "HBonds constraints and rigid water (needed for dt > "
           "0.001 ps), as Amber's ntc=2, ntf=2. Minimisations always run without constraints (ntc=1).",
           requires=_MD),
    Option("tol", "Constraint tolerance (tol)", "float", None, "Relative constraint tolerance; empty uses OpenMM's "
           "default (1e-5).", optional=True, digits=8, requires={"kind": "md", "shake": True}),
    Option("ig", "Random seed (ig)", "int", None, "Seed of the thermostat, the barostat and new velocities; empty: "
           "a new seed each run.", optional=True, minimum=-1, maximum=2**31 - 1, requires=_MD),
    # restraints
    Option("posres", "Positional restraints", "bool", False,
           "Harmonic restraints to the reference coordinates, E = weight × |x − x_ref|² as Amber's restraint_wt "
           "(a CustomExternalForce with the periodic distance)."),
    Option("posres_mask", "Restraint mask", "text", "",
           "Amber mask of the restrained atoms (':1-73', '@P,C4\\'', ':1-73&!@H=', '@%OS' ...); empty restrains "
           "the solute (':1-N' when the residue count is known, otherwise everything except water and ions).",
           requires={"posres": True}, placeholder=":1-73"),
    Option("posres_wt", "Restraint weight", "float", 10.0, "restraint_wt in kcal/mol/Å².", minimum=0.0,
           maximum=10000.0, step=1.0, digits=2, requires={"posres": True}),
    Option("distres", "Helix distance restraints", "bool", False,
           "The &rst distance restraints of the step's DISANG input with Amber's flat-bottom potential (harmonic "
           "between r1 and r2 and between r3 and r4, linear beyond)."),
    # output
    Option("ntpr", "Energy report every (ntpr)", "int", 500, "Steps between energy lines in the run's log.",
           minimum=1, maximum=100_000_000),
    Option("ntwx", "Trajectory frame every (ntwx)", "int", 500, "Steps between DCD frames (0: no trajectory).",
           minimum=0, maximum=100_000_000, requires=_MD),
    Option("ntwr", "Checkpoint every (ntwr)", "int", 5000, "Steps between checkpoints: an interrupted run continues "
           "from the last one when the script is run again (with 'Skip finished stages').", minimum=1,
           maximum=1_000_000_000, requires=_MD),
    Option("iwrap", "Wrap into the box (iwrap=1)", "bool", False, "Write the frames with every molecule wrapped "
           "into the primary box.", requires=_MD),
    Option("segments", "Split into segments", "int", 1, "Run this stage as N consecutive runs of nstlim steps each "
           "(e.g. to fit cluster wall-time limits); file names get -001, -002 ...", minimum=1, maximum=1000,
           requires=_MD),
    Option("production", "Production stage", "bool", False, "Shorthand for a production run: the stage goes into "
           "the separate production script (with the step's 'Separate production script'), its trajectory is "
           "passed on to analysis / visualisation steps, and with the step's 'Dry, imaged production trajectory' "
           "it is dried into dry-prod.nc. 'Run in the separate script' and 'Pass the trajectory on' set to Yes or "
           "No override it.", requires=_MD),
    Option("separate", "Run in the separate script", "choice", "auto",
           "Auto: in the step's separately run script (e.g. on a cluster) when it is a 'Production stage' and the "
           "step's 'Separate production script' is on, otherwise in the main script. Yes / No: in the separate / "
           "main script. The separately run stages must follow one another.", choices=_AUTO_YES_NO, requires=_MD),
    Option("export", "Pass the trajectory on", "choice", "auto",
           "Whether the stage's DCD trajectory goes out on the step's 'Trajectory' output. Auto: when it is a "
           "'Production stage' (with Auto on every stage and no production stage with frames, the last MD stage "
           "with a trajectory); Yes / No: always / never. Yes needs trajectory frames (ntwx > 0).",
           choices=_AUTO_YES_NO, requires=_MD),
]

# the Amber MD step's stage templates (amber.py _STAGE_TEMPLATES) with the same values
_STAGE_TEMPLATES = [
    ("min1", "Minimisation, solute restrained", dict(
        name="min1", title="Minimize water/ions, RNA restrained", kind="min", maxcyc=2000, posres=True,
        posres_wt=10.0, ntpr=100)),
    ("min2", "Minimisation, helix pairs held", dict(
        name="min2", title="Unrestrained min, helix pairs held", kind="min", maxcyc=2000, distres=True,
        ntpr=100)),
    ("heat", "Heating (NVT, Langevin)", dict(
        restart="new",
        name="heat", title="Heat 0 -> 300 K, helix pairs held", kind="md", nstlim=25000,
        ensemble="nvt", tempi=0.0, temp0=300.0, tol=1.0e-6, distres=True)),
    ("heat-ramp", "Heating with a temperature ramp", dict(
        restart="new",
        name="heat", title="Heat 0 -> 300 K (ramp), helix pairs held", kind="md", nstlim=25000,
        ensemble="nvt", tempi=0.0, temp0=300.0, ramp=True, ramp_steps=20000, tol=1.0e-6, distres=True)),
    ("eq", "NPT equilibration", dict(
        restart="continue",
        name="eq", title="NPT eq, light restraint", kind="md", nstlim=50000, ensemble="auto", distres=True)),
    ("eq-posres", "NPT equilibration with positional restraints", dict(
        restart="continue",
        name="eq-posres", title="NPT eq, solute restrained", kind="md", nstlim=50000, ensemble="auto", posres=True,
        posres_wt=1.0, distres=True)),
    ("eq-free", "NPT equilibration (no positional restraints)", dict(
        restart="continue",
        name="eq-free", title="Unrestrained NPT eq", kind="md", nstlim=50000, ensemble="auto", distres=True)),
    ("nvt-eq", "NVT equilibration", dict(
        restart="continue",
        name="nvt-eq", title="NVT eq", kind="md", nstlim=50000, ensemble="nvt", distres=True)),
    ("prod", "Production (NPT, helix pairs held)", dict(
        restart="continue",
        name="prod", title="Production, helix pairs held", kind="md", nstlim=150_000_000, ensemble="auto",
        distres=True, ntwx=5000, ntwr=50000, production=True)),
    ("prod-free", "Production (NPT, unrestrained)", dict(
        restart="continue",
        name="prod", title="Production", kind="md", nstlim=150_000_000, ensemble="auto", ntwx=5000, ntwr=50000,
        production=True)),
    ("min-all", "Minimisation, no restraints", dict(name="min", title="Minimisation", kind="min", maxcyc=2000,
                                                    ntpr=100)),
]

_FACTS: Dict[tuple, Dict[str, Any]] = {}


def parm7_facts(path: str) -> Dict[str, Any]:
    """What the planner reads from a topology on disk: four-site water, HMR, octahedral box (as the NAMD step
    reads them), 12-6-4 C coefficients, the box and the atom count.  Cached per file version."""
    try:
        key = (path, os.path.getmtime(path), os.path.getsize(path))
    except OSError:
        return {}
    if key not in _FACTS:
        if len(_FACTS) > 32:
            _FACTS.clear()
        facts = dict(topology_facts(path))
        try:
            flags = set()
            with open(path, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("%FLAG"):
                        flags.add(line[5:].strip())
            s = _helper.read_parm7(path, {"POINTERS", "BOX_DIMENSIONS", "RADIUS_SET", "RESIDUE_LABEL"})
            ptr = s.get("POINTERS", [])
            if len(ptr) < 28:  # not a (complete) topology: nothing to say
                raise ValueError("no POINTERS")
            facts["c4"] = "LENNARD_JONES_CCOEF" in flags
            facts["atoms"] = ptr[0]
            # the generalized Born radii (tleap's PBRadii) and the L nucleotides, for implicit solvent
            facts["pbradii"] = _helper.radius_set(" ".join(s.get("RADIUS_SET", [])))
            facts["l_residues"] = sorted({r for r in s.get("RESIDUE_LABEL", [])
                                          if (_helper.nucleotide_name(r) or ("", "", ""))[2] == "L"})
            ifbox = ptr[27]
            dims = s.get("BOX_DIMENSIONS", [])
            facts["box"] = bool(ifbox)
            if ifbox and len(dims) >= 4:
                beta = dims[0]
                facts["box_dims"] = (dims[1], dims[2], dims[3], beta, beta, beta) if ifbox == 2 or abs(beta - 90) > 0.1 \
                    else (dims[1], dims[2], dims[3], 90.0, beta, 90.0)
        except (OSError, ValueError, IndexError, _helper.RunError):
            pass
        _FACTS[key] = facts
    return dict(_FACTS[key])


_IONS: Dict[tuple, List[str]] = {}


def structure_ions(path: str) -> List[str]:
    """The residue names of the single-ion residues of amoeba2018.xml (NA, CA, BR ...) in a PDB on disk (an AMOEBA
    system another step solvated): the default masks must leave them out of the solute.  Cached per file version."""
    try:
        key = (path, os.path.getmtime(path), os.path.getsize(path))
    except OSError:
        return []
    if key not in _IONS:
        if len(_IONS) > 32:
            _IONS.clear()
        sizes: Dict[tuple, int] = {}
        names: Dict[tuple, str] = {}
        try:
            for atom in _helper.read_pdb_atoms(path):
                sizes[atom["key"]] = sizes.get(atom["key"], 0) + 1
                names[atom["key"]] = atom["resname"].upper()
        except (OSError, _helper.RunError):
            pass
        _IONS[key] = sorted({names[k] for k, n in sizes.items() if n == 1 and names[k] in _helper.ION_CHARGES})
    return list(_IONS[key])


@register
class OpenMMMDTool(Tool):
    name = "openmm-md"
    label = "OpenMM · MD stages"
    category = "OpenMM"
    tag = "openmm-md"
    description = ("OpenMM runs the MD stages (minimisation, heating, equilibration, production) on the Amber "
                   "build's topology, read by OpenMM itself: CP, NBfix19 / 0BPh, L-RNA types and dihedrals, Mg²⁺ "
                   "pair terms, 12-6-4, four-site waters and HMR stay exactly as built; or with the polarisable "
                   "AMOEBA force field on a PDB it solvates itself (D and L RNA).")
    inputs = [Port("topology", "Topology (parm7)", ("parm7",),
                   tooltip="The solvated topology of the Amber build (or another step's topology output)."),
              Port("coordinates", "Coordinates (rst7)", ("rst7",),
                   tooltip="The build's rst7, or the final restart of an Amber or OpenMM MD step (ASCII or NetCDF)."),
              Port("restraints", "Restraints (DISANG)", ("dist",), optional=True,
                   tooltip="Needed by stages with 'Helix distance restraints' (an 'Amber · helix restraints' step).")]
    amoeba_inputs = [
        Port("structure", "Structure (PDB)", ("pdb",),
             tooltip="The structure with every hydrogen (the structure builder with 'Hydrogens', a PDB tools step, a "
                     "file), solvated by the step; or the System PDB of another AMOEBA step ('Solvate and add ions' "
                     "off) with its Final state."),
        Port("state", "Starting state (OpenMM XML)", ("state",), optional=True,
             tooltip="The Final state of another AMOEBA step (positions, velocities, box), with its System PDB as "
                     "the structure: this step continues it."),
        Port("restraints", "Restraints (DISANG)", ("dist",), optional=True,
             tooltip="Needed by stages with 'Helix distance restraints': an 'Amber · helix restraints' file, whose "
                     "atoms are found by the residue numbers and names of its comments.")]
    sections = [
        Section("system", "System", [
            Option("source", "System from", "radio", "amber",
                   "Where the OpenMM system comes from. Amber topology: OpenMM's AmberPrmtopFile reads the parm7 "
                   "and the coordinates of the Amber build, so every modification MDATK applies there is kept "
                   "(fixed-charge force fields). AMOEBA: the polarisable multipole force field of OpenMM's "
                   "amoeba2018.xml (Tinker's amoebabio18: RNA, DNA, proteins, AMOEBA water, ions) on a PDB with "
                   "every hydrogen, solvated by the step (see the AMOEBA section); roughly ten times slower.",
                   choices=SYSTEM_SOURCES),
            Option("solvent", "Solvent", "radio", "explicit",
                   "Explicit water: the solvated system with its periodic box (the Amber build's water box and ions, "
                   "PME; AMOEBA: solvated by the step). Implicit solvent: a continuum instead of water, no box and no "
                   "barostat (NVT only), far fewer atoms. With the Amber topology one of OpenMM's generalized Born "
                   "models (below) on a topology without water and box: an Amber build with the water model 'none' "
                   "(its 'GB radii' should match the model); with AMOEBA the generalized Kirkwood model of OpenMM's "
                   "amoeba2018_gk.xml (Schnieders & Ponder 2007; Corrigan et al. 2021) on the structure as it is, "
                   "not solvated.", choices=SOLVENTS),
            Option("cutoff", "Cutoff (cut)", "float", 10.0, "Real-space cutoff of PME and of the Lennard-Jones "
                   "terms (Å), no switching, with the long-range dispersion correction (as pmemd); 10 Å as the "
                   "Amber MD stages.", minimum=6.0, maximum=30.0, step=0.5, digits=1, unit="Å",
                   requires=AMBER_EXPLICIT),
            Option("ewald_tol", "Ewald error tolerance", "float", 0.0005, "OpenMM's PME accuracy (it chooses the "
                   "grid and the splitting from it; 5e-4 is its default).", minimum=1e-6, maximum=0.01, digits=6,
                   requires=AMBER_EXPLICIT),
            Option("gb_model", "Generalized Born model", "choice", "GBn2",
                   "OpenMM's AmberPrmtopFile models, each Amber's igb with the radii set it was parametrised with "
                   "(the topology's RADII are used as written; the planner compares the parm7's RADIUS_SET): GBn2 = "
                   "igb=8 (GB-Neck2, Nguyen, Roe & Simmerling 2013, mbondi3 radii; nucleotides get the nucleic-acid "
                   "parameters of Nguyen et al. 2015, D and L alike: the helper reads every MDATK nucleotide name "
                   "under its standard one for OpenMM), OBC2 = igb=5 and OBC1 = igb=2 (Onufriev, Bashford & Case "
                   "2004, mbondi2), GBn = igb=7 (GB-Neck, Mongan et al. 2007, bondi), HCT = igb=1 (Hawkins, Cramer & "
                   "Truhlar 1995/1996, mbondi). GBn2 is the one with parameters refined for nucleic acids "
                   "(Nguyen et al. 2015).",
                   choices=GB_CHOICES, requires=AMBER_IMPLICIT),
            Option("gb_salt", "Salt concentration (saltcon)", "float", 0.1,
                   "Monovalent salt of the continuum (M; Debye-Hückel screening of the generalized Born term). The "
                   "screening parameter is computed as sander computes it from saltcon (κ = 0.73 √(0.10806 · "
                   "saltcon) Å⁻¹: 298.15 K, water's dielectric, scaled by 0.73 for the ions' exclusion), so a run "
                   "and Amber's with the same saltcon agree. 0: no salt (sander's default).",
                   minimum=0.0, maximum=5.0, step=0.05, digits=3, unit="M", requires=AMBER_IMPLICIT),
            Option("gb_solute_dielectric", "Solute dielectric (intdiel)", "float", 1.0,
                   "Dielectric constant inside the solute (1: the force field's charges as they are; sander's "
                   "intdiel).",
                   minimum=1.0, maximum=80.0, step=0.5, digits=2, requires=AMBER_IMPLICIT),
            Option("gb_solvent_dielectric", "Solvent dielectric (extdiel)", "float", 78.5,
                   "Dielectric constant of the continuum (78.5: water, sander's extdiel default).", minimum=1.0,
                   maximum=200.0, step=0.5, digits=2, requires=AMBER_IMPLICIT),
            Option("gb_sa", "Nonpolar surface-area term (ACE)", "bool", False,
                   "OpenMM's ACE approximation of the nonpolar solvation energy (Schaefer, Bartels & Karplus 1998) "
                   "on top of the generalized Born term. Off by default, as sander's gbsa=0; Amber's gbsa=1 is "
                   "LCPO, a different surface-area method (OpenMM's AmberPrmtopFile has it only from 8.5 on, not "
                   "in Grace's 8.3.1, so the step does not offer it).",
                   requires=AMBER_IMPLICIT),
            Option("gb_nonbonded", "Non-bonded interactions", "radio", "NoCutoff",
                   "No cutoff: every pair, as Amber's implicit-solvent runs (cut=999); exact, and cheap for one RNA "
                   "of a few thousand atoms. Cutoff (CutoffNonPeriodic): pairs within the cutoff only, also in the "
                   "generalized Born sums; OpenMM then shifts the Coulomb energy to zero at the cutoff (its reaction "
                   "field with dielectric 1). The energy check compares without a cutoff either way.",
                   choices=[("NoCutoff", "No cutoff"), ("CutoffNonPeriodic", "Cutoff")], requires=AMBER_IMPLICIT),
            Option("gb_cutoff", "Cutoff", "float", 20.0, "Cutoff of the non-bonded and generalized Born pairs (Å).",
                   minimum=8.0, maximum=999.0, step=1.0, digits=1, unit="Å",
                   requires=dict(AMBER_IMPLICIT, gb_nonbonded="CutoffNonPeriodic")),
        ], tooltip="Where the system comes from, its solvent and how its non-bonded terms are computed."),
        Section("amoeba", "AMOEBA", [
            Option("amoeba_water", "Water", "radio", "amoeba03",
                   "AMOEBA03 (Ren & Ponder 2003), the water of amoeba2018.xml, with which its ions and nucleic acids "
                   "were parametrised (Zhang et al. 2018); or AMOEBA14 (Laury et al. 2015), the revised water, its "
                   "parameters from Tinker's water14.prm (the ions and the RNA keep theirs).",
                   choices=[("amoeba03", "AMOEBA03"), ("amoeba14", "AMOEBA14")], requires=EXPLICIT),
            Option("solvate", "Solvate and add ions", "bool", True,
                   "Put the structure into a box of water with ions (OpenMM's Modeller). Off: the structure is a "
                   "solvated AMOEBA system with its box (the System PDB of another AMOEBA step, with its state). "
                   "Explicit water only: in implicit solvent the structure is taken as it is.", requires=EXPLICIT),
            Option("box_shape", "Box", "radio", "octahedron", "Truncated octahedron (default; 77 % of a cube's "
                   "volume for the same distances), cube or rhombic dodecahedron (71 %).", choices=BOX_SHAPES,
                   requires=SOLVATING),
            Option("padding", "Padding", "float", 13.0, "Smallest distance from the solute (its bounding sphere) "
                   "to the box faces, as tleap's buffer: periodic images of the solute stay twice this apart "
                   "(OpenMM's Modeller padding is that image distance, 2 × this). 13 Å after Zhang et al. 2018.",
                   minimum=5.0, maximum=50.0, step=0.5, digits=1, unit="Å", requires=SOLVATING),
            Option("salt", "Salt", "choice", "NaCl", "The monovalent cation and anion of amoeba2018.xml for the "
                   "neutralising ions and the salt of the ionic strength (and the anion of the divalent ions): "
                   "Li⁺, Na⁺, K⁺, Rb⁺, Cs⁺ with F⁻, Cl⁻, Br⁻, I⁻. NaCl as Zhang et al. 2018; KCl for "
                   "intracellular conditions. amoeba2018's ions are those of Tinker's amoebabio18, which go with "
                   "AMOEBA03 water.",
                   choices=SALT_CHOICES, requires=SOLVATING),
            Option("ionic_strength", "Ionic strength", "float", 0.1, "Salt concentration (0.1 M NaCl as Zhang et "
                   "al. 2018; 0: neutralising ions only).", minimum=0.0, maximum=5.0, step=0.05, digits=3,
                   unit="M", requires=SOLVATING),
            Option("neutralize", "Neutralise", "bool", True, "Add counter-ions so the system has no net charge.",
                   requires=SOLVATING),
            Option("divalent", "Divalent ion", "radio", "MG", "The divalent ion of 'Divalent ions': Mg²⁺ (RNA's "
                   "own), Ca²⁺, Zn²⁺, or Sr²⁺ / Ba²⁺, which amoeba2018.xml has from OpenMM 8.4 on (Grace's 8.3.1 "
                   "has not: the setup stops, naming the version). Be²⁺ is left out.",
                   choices=DIVALENT_CHOICES, requires=SOLVATING),
            Option("mg_count", "Divalent ions", "int", 0, "Divalent ions ('Divalent ion', Mg²⁺ by default), each "
                   "with two anions of the salt, put in place of waters chosen at random away from the solute and "
                   "from the other ions (before the counter-ions and the salt).", minimum=0, maximum=10000,
                   requires=SOLVATING),
            Option("mg_solute_dist", "Divalent ions / their anions from the solute", "float", 6.0, "Smallest "
                   "distance of an added divalent ion (Mg²⁺ ...) or of its two anions from any solute atom.",
                   minimum=0.0, maximum=50.0, step=0.5, digits=1, unit="Å", requires=SOLVATING),
            Option("ion_dist", "Divalent ions / their anions from other ions", "float", 6.0, "Smallest distance of "
                   "an added divalent ion or of its anions from every other ion.", minimum=0.0, maximum=50.0,
                   step=0.5, digits=1, unit="Å", requires=SOLVATING),
            Option("salt_dist", "Counter-ions / salt from other ions", "float", 5.0, "Smallest distance of a "
                   "counter-ion or salt ion (Na⁺, Cl⁻ ...) from every other ion (5 Å as OpenMM's Modeller since "
                   "8.4; any distance from the solute, as there).", minimum=0.0, maximum=50.0, step=0.5, digits=1,
                   unit="Å", requires=SOLVATING),
            Option("ion_seed", "Ion placement seed", "int", 1, "Seed of the random choice of the waters replaced by "
                   "ions, divalent ions, counter-ions and salt (the same seed and structure place the ions in the "
                   "same places, whatever the OpenMM version). OpenMM adds only the water.", minimum=0,
                   maximum=2**31 - 1, requires=SOLVATING),
            Option("polarization", "Polarisation", "radio", "mutual", "Mutual: the induced dipoles iterated to "
                   "convergence (AMOEBA as parametrised). Extrapolated: OpenMM's OPT extrapolation (faster; an "
                   "approximation of the mutual dipoles, whose energies differ slightly).",
                   choices=[("mutual", "Mutual"), ("extrapolated", "Extrapolated (OPT)")]),
            Option("induced_eps", "Induced-dipole convergence", "float", 1e-5, "OpenMM's mutualInducedTargetEpsilon: "
                   "iterations stop when the RMS change of the induced dipoles falls below this (Debye); 1e-5 is "
                   "OpenMM's default and a tight value for MD (Tinker's default polar-eps is 1e-6).",
                   minimum=1e-8, maximum=1e-2, digits=8, unit="D", requires={"polarization": "mutual"}),
            Option("elec_cutoff", "Electrostatics cutoff", "float", 7.0, "Real-space cutoff of the multipole PME "
                   "(7 Å as Zhang et al. 2018). Implicit solvent has none.", minimum=5.0, maximum=20.0, step=0.5,
                   digits=1, unit="Å", requires=EXPLICIT),
            Option("vdw_cutoff", "van der Waals cutoff", "float", 12.0, "Cutoff of the buffered 14-7 van der "
                   "Waals terms (12 Å as Zhang et al. 2018; tapered over its last 10 %, with the long-range "
                   "correction). Implicit solvent has none.", minimum=6.0, maximum=20.0, step=0.5, digits=1,
                   unit="Å", requires=EXPLICIT),
            Option("amoeba_ewald_tol", "Ewald error tolerance", "float", 1e-4, "OpenMM's PME accuracy for the "
                   "multipoles (1e-4: its default for AMOEBA).", minimum=1e-6, maximum=0.01, digits=6,
                   requires=EXPLICIT),
            Option("mts", "Multiple time stepping (2 fs)", "bool", False, "Lets MD stages run at dt = 0.002 ps (the "
                   "default of stages with an empty time step) with OpenMM's MTSLangevinIntegrator (BAOAB-RESPA): the "
                   "multipole and van der Waals forces (in implicit solvent with generalized Kirkwood and its WCA "
                   "dispersion) once per 2 fs, the valence terms in inner steps. Without it AMOEBA runs at 1 fs (no "
                   "constraints)."),
            Option("mts_inner", "Inner time step", "radio", "0.5", "Time step of the valence terms (bonds, angles, "
                   "torsions; flexible water) inside the 2 fs step.",
                   choices=[("1.0", "1 fs"), ("0.5", "0.5 fs"), ("0.25", "0.25 fs")], requires={"mts": True}),
        ], requires=AMOEBA, tooltip="The AMOEBA system: water, box, ions, polarisation, cutoffs and time step."),
        Section("engine", "Engine", [
            Option("platform", "Platform", "radio", "CUDA", "OpenMM platform: CUDA on NVIDIA GPUs (the clusters' "
                   "OpenMM module is a CUDA build), OpenCL, the CPU, or the slow Reference platform (tests).",
                   choices=[("CUDA", "CUDA"), ("OpenCL", "OpenCL"), ("CPU", "CPU"), ("Reference", "Reference")]),
            Option("precision", "Precision", "radio", "mixed", "GPU precision: mixed (OpenMM's recommendation for "
                   "MD), single or double.", choices=[("mixed", "Mixed"), ("single", "Single"), ("double", "Double")],
                   requires={"platform": GPU_PLATFORMS}),
            Option("gpu", "GPU (CUDA_VISIBLE_DEVICES)", "text", "", "Optional GPU index (exported as "
                   "CUDA_VISIBLE_DEVICES; empty: the GPU MDATK hands out, or the job's).",
                   requires={"platform": GPU_PLATFORMS}, placeholder="0"),
            Option("device_index", "OpenMM device index", "text", "", "OpenMM's DeviceIndex among the visible GPUs "
                   "(e.g. 0,1 to run on two); empty: OpenMM's choice.", requires={"platform": GPU_PLATFORMS},
                   placeholder="0"),
            Option("threads", "CPU threads", "int", 0, "Threads of the CPU platform (0: OpenMM's choice, every core).",
                   minimum=0, maximum=100000, requires={"platform": "CPU"}),
            Option("python", "Python", "text", "python3", "The Python that has OpenMM (after the Environment's "
                   "module load / conda activate).", placeholder="python3"),
            Option("input_velocities", "Input coordinates have velocities", "bool", False,
                   "Tick when the starting rst7 (AMOEBA: the starting state, chosen as a file) is a restart of an "
                   "earlier MD run, so the first MD stage can continue it."),
            Option("restraint_ref", "Positional restraint reference", "radio", "previous",
                   "Coordinates positional restraints hold the atoms to (Amber's -ref).",
                   choices=[("previous", "Previous stage"), ("initial", "Starting coordinates")]),
            Option("traj_format", "Trajectory format", "radio", "dcd",
                   "File format of the MD stages' frames (ntwx). DCD: single-precision coordinates, read by every "
                   "MD program (OpenMM's DCDReporter). XTC: GROMACS' compressed format, about a third of the size "
                   "(coordinates to 0.001 nm), written with OpenMM's XTCFile, which OpenMM has from 8.1 on: the "
                   "step stops at once on an older OpenMM (FASTER's OpenMM/8.0.0 module has none; Grace's 8.3.1 "
                   "has it). Either way a run continued from its checkpoint cuts the frames written after it and "
                   "writes them again, MDATK's analysis, the VMD step and cpptraj read both.",
                   choices=TRAJ_FORMATS),
            Option("separate_production", "Separate production script", "bool", True,
                   "Production stages go into their own script (e.g. to run them on a cluster). A stage's 'Run in "
                   "the separate script' set to Yes or No takes precedence for that stage."),
            WAITING_EXIT,
            Option("resume", "Skip finished stages", "bool", True,
                   "When the script is run again, finished stage runs are skipped and an interrupted one continues "
                   "from its last checkpoint (trajectory frames after it are written again)."),
            Option("energy_check", "Single-point energy check first", "bool", True,
                   "Before the first stage, OpenMM's energy terms of the starting coordinates (bonds, angles, "
                   "dihedrals, van der Waals incl. the NBfix / Mg²⁺ pairs, electrostatics; in implicit solvent the "
                   "generalized Born energy, EGB, with sander's matching igb, saltcon and dielectrics) are logged "
                   "and, where sander is found, compared with sander's for the same topology: a mismatch stops the "
                   "step. (An AMOEBA system's setup always logs the energy of every force.)", requires=AMBER),
            Option("sander", "sander program", "text", "sander", "AmberTools sander for the comparison.",
                   requires={"energy_check": True, "source": "amber"}),
            Option("require_sander", "Stop without sander", "bool", False,
                   "Without sander the check logs OpenMM's energies only; tick to make the comparison a must.",
                   requires={"energy_check": True, "source": "amber"}),
            Option("reference_check", "Check the GPU against the CPU", "bool", True,
                   "AMOEBA: the setup also computes the energy of every force and the forces of the starting "
                   "system with OpenMM's Reference platform (the CPU, double precision; about a minute for 10,000 "
                   "atoms) and stops the step when the GPU's differ by more than the tolerance: a check of the "
                   "GPU code of the OpenMM version the cluster has.", requires={"source": "amoeba",
                                                                              "platform": GPU_PLATFORMS}),
            Option("reference_tol", "Tolerance (relative)", "float", 1e-3,
                   "Largest relative difference allowed: for each force's energy (at least 0.01 kcal/mol), the "
                   "total, and the root-mean-square force difference over the root-mean-square force.",
                   minimum=1e-7, maximum=0.1, digits=7,
                   requires={"source": "amoeba", "platform": GPU_PLATFORMS, "reference_check": True}),
            Option("mirror_system", "Mirror check of the whole system", "bool", False,
                   "AMOEBA in explicit solvent: the setup also reflects the solvated system x -> -x, box and all, "
                   "and stops the step unless the energy of every force that can tell hands apart and the forces "
                   "agree with the system's to 1e-8 relative on OpenMM's Reference platform (the CPU, double "
                   "precision; about a minute per 10,000 atoms). The setup always checks the chains with L "
                   "nucleotides alone, in vacuum; this adds what only the whole system has: PME multipoles, "
                   "polarisation through water and ions, the periodic box. The van der Waals energy, a function of "
                   "distances only, is logged: OpenMM's Reference neighbour list misses pairs in some triclinic "
                   "boxes whose cutoff comes close to half their width (openmm/openmm#5612).",
                   requires={"source": "amoeba", "solvent": "explicit"}),
        ], tooltip="Which OpenMM platform runs the stages and how."),
        Section("stages", "Stages", STAGE_OPTIONS, repeat=True, item_label="name", templates=_STAGE_TEMPLATES,
                default_items=("min1", "min2", "heat", "eq", "eq-free", "prod"),
                tooltip="Stages run in order; each starts from the previous stage's final state."),
        Section("final", "Final structure", [
            Option("dry_pdb", "Dry PDB before production", "bool", True,
                   "The helper strips the strip mask from the last coordinates of the main script (before the "
                   "production script) and writes a PDB - for a visual check of the equilibrated structure."),
            Option("strip_mask", "Strip mask", "text", DEFAULT_STRIP, "Amber mask of the atoms left out of the dry "
                   f"PDB (with AMOEBA, the default stands for {AMOEBA_STRIP}: OpenMM names the ions NA, K, CL, MG)."),
            Option("dry_traj", "Dry, imaged production trajectory", "bool", False,
                   "cpptraj autoimage + strip of the production trajectories (DCD or XTC) and the matching dry "
                   "topology, concatenated into dry-prod.nc; made by the main script once the production has "
                   "finished (it needs cpptraj where the main script runs). Amber topology in explicit water only "
                   "(in implicit solvent there is no water to strip and no box to image).", requires=AMBER_EXPLICIT),
            Option("dry_mask", "Strip mask (trajectory)", "text", DEFAULT_STRIP,
                   "cpptraj mask removed from the dry production trajectory.", requires=AMBER_EXPLICIT),
        ]),
        env_section("module load GCC/13.2.0 OpenMPI/4.1.6 OpenMM/8.3.1-CUDA-12.2.0   (Grace)   or   conda activate "
                    "openmm",
                    [SEPARATE_CONDA]),
        CLUSTER_SECTION,
    ]

    # ----------------------------------------------------------- helpers shared with amber-md
    stage_tag = staticmethod(AmberMDTool.stage_tag)
    _choice = staticmethod(AmberMDTool._choice)
    dry_label = staticmethod(AmberMDTool.dry_label)  # (no per-stage dry labels here: always "")

    def roles(self, s):
        """The Amber MD step's stage roles; an AMOEBA system has no dry, imaged trajectory (cpptraj needs the
        parm7), nor has a system in implicit solvent (no water, no box)."""
        return AmberMDTool.roles(self, dict(s, dry_traj=False) if self.amoeba(s) or self.implicit(s) else s)

    @staticmethod
    def amoeba(s) -> bool:
        return s.get("source") == "amoeba"

    @staticmethod
    def implicit(s) -> bool:
        """Implicit solvent: generalized Born (Amber topology) or generalized Kirkwood (AMOEBA)."""
        return s.get("solvent") == "implicit"

    def engine(self, s) -> str:
        """The engine whose speeds a run of these settings teaches the cluster profiles (and uses): OpenMM with a
        fixed-charge system in explicit water or in generalized Born, AMOEBA in explicit water or in generalized
        Kirkwood: four speeds that differ by orders of magnitude for the same RNA."""
        if self.amoeba(s):
            return "openmm-amoeba-gk" if self.implicit(s) else "openmm-amoeba"
        return "openmm-gb" if self.implicit(s) else "openmm"

    def traj_ext(self, s) -> str:
        return "xtc" if s.get("traj_format") == "xtc" else "dcd"

    @classmethod
    def stage_ensemble(cls, s, st) -> str:
        """An MD stage's ensemble: its own, or (Auto) NPT with explicit water and NVT with implicit solvent."""
        if st.get("ensemble") == "auto":
            return "nvt" if s.get("solvent") == "implicit" else "npt"
        return st.get("ensemble") or "nvt"

    @staticmethod
    def stage_dt(s, st) -> float:
        """An MD stage's time step in ps: its own, or (empty) the system's: 0.002 for the Amber topology, 0.001 for
        AMOEBA, 0.002 for AMOEBA with multiple time stepping."""
        if st.get("dt"):
            return float(st["dt"])
        if s.get("source") == "amoeba":
            return 0.002 if s.get("mts") else 0.001
        return 0.002

    def normalise(self, settings, issues=None):
        """As every step's; a stage's 'Run in the separate script' / 'Pass the trajectory on' written as true /
        false in a project file read as Yes / No (as in the Amber MD step)."""
        settings = dict(settings or {})
        raw = settings.get("stages")
        if isinstance(raw, list):
            records = []
            for rec in raw:
                if isinstance(rec, dict) and any(isinstance(rec.get(k), bool) for k in ("separate", "export")):
                    rec = dict(rec)
                    for key in ("separate", "export"):
                        if isinstance(rec.get(key), bool):
                            rec[key] = "yes" if rec[key] else "no"
                records.append(rec)
            settings["stages"] = records
        return super().normalise(settings, issues)

    def input_ports(self, s):
        return list(self.amoeba_inputs) if self.amoeba(s) else list(self.inputs)

    def topology_data(self, ctx) -> Dict[str, Any]:
        """The topology's port data, completed from the file when it exists (a topology chosen as a file)."""
        data = dict(ctx.data("topology"))
        path = ctx.existing("topology")
        if path:
            for key, value in parm7_facts(path).items():
                data.setdefault(key, value)
        return data

    def _segments(self, s, ctx) -> List[Dict[str, Any]]:
        """The stages expanded into runs (segments), with their files (an AMOEBA run writes no rst7)."""
        runs = []
        amoeba = self.amoeba(s)
        for k, st in enumerate(s["stages"]):
            tag = self.stage_tag(st, k)
            nseg = st["segments"] if st["kind"] == "md" else 1
            for seg in range(1, nseg + 1):
                rtag = f"{tag}-{seg:03d}" if nseg > 1 else tag
                runs.append({"stage": st, "index": k, "seg": seg, "nseg": nseg, "tag": tag, "rtag": rtag,
                             "out": ctx.name(rtag, "out"), "rst": "" if amoeba else ctx.name(rtag, "rst7"),
                             "xml": ctx.name(rtag, "xml"), "chk": ctx.name(rtag, "chk"),
                             "dcd": ctx.name(rtag, self.traj_ext(s)) if st["kind"] == "md" and st["ntwx"] > 0
                             else ""})  # (dcd: the trajectory, DCD or XTC)
        return runs

    def _start_data(self, s, ctx) -> Dict[str, Any]:
        """What the input the first stage starts from says (velocities, temp0): the coordinates, or an AMOEBA
        system's starting state (none: the setup's coordinates, without velocities)."""
        if self.amoeba(s):
            return dict(ctx.data("state"), velocities=ctx.data("state").get("velocities", s["input_velocities"])) \
                if ctx.has("state") else {"velocities": False}
        return dict(ctx.data("coordinates"),
                    velocities=ctx.data("coordinates").get("velocities", s["input_velocities"]))

    def _restart_modes(self, s, ctx) -> List[str]:
        """'new' or 'continue' for every stage ('' for minimisations), as amber-md's (irest, ntx)."""
        has_vel = bool(self._start_data(s, ctx)["velocities"])
        modes = []
        for st in s["stages"]:
            if st["kind"] == "min":
                modes.append("")
                has_vel = False
                continue
            mode = st["restart"]
            if mode == "auto":
                mode = "continue" if has_vel else "new"
            modes.append(mode)
            has_vel = True
        return modes

    def system_ions(self, s, ctx) -> List[str]:
        """The ion residue names of an AMOEBA system beyond those the default masks name (NA, CL, K, MG): the salt's
        and the divalent ion the setup adds, the ions of a structure that has them (its port data, or the file)."""
        if not self.amoeba(s):
            return []
        names = set(ctx.data("structure").get("ions") or ())
        if s.get("solvate") and not self.implicit(s):
            cation, anion = _helper.SALTS.get(s.get("salt") or "NaCl", _helper.SALTS["NaCl"])
            names |= {cation, anion} | ({s.get("divalent") or "MG"} if s.get("mg_count") else set())
        path = "" if getattr(ctx, "preview", False) else ctx.existing("structure")
        if path:
            names |= set(structure_ions(path))
        return [k for k in _helper.AMOEBA_ION_NAMES if k in names and k not in AMOEBA_MASK_IONS]

    def _solute_mask(self, s, ctx) -> str:
        if self.amoeba(s):
            extra = self.system_ions(s, ctx)
            return AMOEBA_SOLVENT_MASK + "".join("," + k for k in extra)
        nres = ctx.data("topology").get("solute_residues")
        return f":1-{nres}" if nres else SOLVENT_MASK

    def posres_mask(self, st, ctx, s=None) -> str:
        return (st.get("posres_mask") or "").strip() or self._solute_mask(s or {}, ctx)

    def strip_mask(self, s, ctx=None) -> str:
        """The dry PDB's strip mask; the default (Amber's names) stands for the AMOEBA names in an AMOEBA system
        (with the ions the system has beyond NA, CL, K, MG)."""
        mask = s["strip_mask"].strip()
        if self.amoeba(s) and mask == DEFAULT_STRIP:
            extra = self.system_ions(s, ctx) if ctx is not None else []
            return AMOEBA_STRIP + "".join("," + k for k in extra)
        return mask

    # ----------------------------------------------------------- ports
    def output_ports(self, s):
        roles = self.roles(s)
        if self.amoeba(s):
            ports = [Port("system", "System (PDB)", ("pdb",),
                          tooltip="The solvated AMOEBA system with the structure's residue names (L residues keep "
                                  "theirs) and box: the topology of the trajectory for MDATK's analysis and VMD, "
                                  "and the structure of another AMOEBA step that continues this one"),
                     Port("state", "Final state (OpenMM XML)", ("state",),
                          tooltip="Positions, velocities (after an MD stage) and box of the last stage: for another "
                                  "AMOEBA step (with the System PDB)"),
                     Port("pdb", "Final structure (PDB)", ("pdb",), tooltip="Every atom of the last stage's final frame")]
        else:
            ports = [Port("topology", "Topology (parm7)", ("parm7",)),
                     Port("restart", "Final restart (rst7)", ("rst7",),
                          tooltip="Coordinates, velocities (after an MD stage) and box of the last stage, as an ASCII "
                                  "Amber restart: for another OpenMM or Amber MD step"),
                     Port("pdb", "Final structure (PDB)", ("pdb",), tooltip="Every atom of the last stage's final frame")]
        if roles.exported:
            ext = self.traj_ext(s)
            ports.append(Port("trajectory", f"Trajectory ({ext.upper()})", (ext,), multiple=True))
        if s.get("dry_pdb") and roles.main:
            ports.append(Port("dry_pdb", "Dry final PDB", ("pdb",)))
        if DRY_PROD in roles.dry:
            ports.append(Port("dry_topology", "Dry topology", ("parm7",)))
            ports.append(Port("dry_trajectory", "Dry trajectory", ("nc",)))
        return ports

    def output_values(self, s, ctx):
        runs = self._segments(s, ctx)
        out: Dict[str, PortValue] = {}
        amoeba = self.amoeba(s)
        # what MDATK knows of the hands of the structure's residues travels on (the names are kept)
        hands = {k: v for k, v in ctx.data("structure").items()
                 if k in ("chirality", "l_rna", "l_dna", "dna", "rna")} if amoeba else {}
        box = not self.implicit(s)
        if amoeba:
            data = dict(hands, amoeba_system=True, box=box)
            extra = self.system_ions(s, ctx)
            if extra:  # ions the default masks do not name: a continuing step leaves them out of the solute too
                data["ions"] = extra
            if self.implicit(s):
                data["implicit"] = "gk"
            out["system"] = PortValue([ctx.own("system", "pdb")], "pdb", data)
        else:
            top = ctx.value("topology")
            if top is not None and top.paths:
                out["topology"] = PortValue(list(top.paths), "parm7", dict(top.data))
        if runs:
            last = runs[-1]["stage"]
            data = {"velocities": last["kind"] == "md", "box": box}
            if last["kind"] == "md":
                data["temp0"] = last["temp0"]
            if amoeba:
                out["state"] = PortValue([ctx.own(runs[-1]["rtag"], "xml")], "state", data)
            else:
                out["restart"] = PortValue([ctx.own(runs[-1]["rtag"], "rst7")], "rst7", data)
            out["pdb"] = PortValue([ctx.own("final", "pdb")], "pdb", dict(hands, box=box))
        roles = self.roles(s)
        tags = [self.stage_tag(st, k) for k, st in enumerate(s["stages"])]
        if roles.exported:
            out["trajectory"] = PortValue([ctx.from_own(r["dcd"]) for r in runs if r["index"] in roles.exported],
                                          self.traj_ext(s), {"stages": [tags[k] for k in roles.exported]})
        if s["dry_pdb"] and roles.main:
            out["dry_pdb"] = PortValue([ctx.own("dry", "pdb")], "pdb", dict(hands))
        if DRY_PROD in roles.dry:
            out["dry_topology"] = PortValue([ctx.own("dry", "parm7")], "parm7", {"box": False})
            out["dry_trajectory"] = PortValue([ctx.own("dry-prod", "nc")], "nc",
                                              {"stages": [tags[k] for k in roles.dry[DRY_PROD]]})
        return out

    # ----------------------------------------------------------- checks
    def check(self, s, ctx):
        out: List[Issue] = []
        stages = s["stages"]
        if not stages:
            return [Issue("error", "add at least one stage", ("stages",))]
        tags = [self.stage_tag(st, k) for k, st in enumerate(stages)]
        for k, st in enumerate(stages):
            if tags.count(tags[k]) > 1:
                out.append(Issue("error", f"stage name '{tags[k]}' is used twice", (f"stages.{k}.name",)))
            if st["name"] and tags[k] != st["name"]:
                out.append(Issue("info", f"stage '{st['name']}' is written as '{tags[k]}' in file names",
                                 (f"stages.{k}.name",)))
        runs = self._segments(s, ctx)
        reserved = sorted({r["rtag"] for r in runs if r["rtag"].lower() in RESERVED_TAGS})
        if reserved:
            out.append(Issue("error", f"stage name{'s' * (len(reserved) > 1)} {', '.join(reserved)} "
                                      f"{'are' if len(reserved) > 1 else 'is'} taken by the step's own files "
                                      f"({', '.join(RESERVED_TAGS)})", ("stages",)))
        rtags = [r["rtag"] for r in runs]
        clash = sorted({t for t in rtags if rtags.count(t) > 1 and tags.count(t) < 2})
        if clash:
            out.append(Issue("error", f"stages would write the same files ({', '.join(clash)}): a stage name matches "
                                      "another stage's segment runs (<stage>-001 ...); rename one", ("stages",)))
        out += self._amoeba_checks(s, ctx, tags) if self.amoeba(s) else self._system_checks(s, ctx)
        needs = [k for k, st in enumerate(stages) if st["distres"]]
        if needs and not ctx.has("restraints"):
            out.append(Issue("error", f"stages {', '.join(tags[k] for k in needs)} use helix distance restraints but "
                                      "no DISANG file is connected or chosen (an 'Amber · helix restraints' step "
                                      "writes one)", tuple(f"stages.{k}.distres" for k in needs) + ("input:restraints",)))
        out += self._stage_checks(s, ctx, tags)
        out += self._mask_checks(s, ctx, tags)
        out += self._engine_checks(s, ctx)
        return out

    def _implicit_checks(self, s, ctx, top) -> List[Issue]:
        """Generalized Born on the Amber topology: a topology without water and box, the radii set the model was
        made for, no barostat."""
        out: List[Issue] = []
        model = s["gb_model"]
        igb, radii = _helper.GB_MODELS[model]
        if top.get("box") or (top.get("water") not in (None, "", "none")):
            out.append(Issue("error", "implicit solvent needs a topology without water and periodic box (an Amber "
                                      "build with the water model 'none'); this one is solvated", ("input:topology",
                                                                                                 "solvent")))
        have = top.get("pbradii") or ""
        known = "the topology's RADIUS_SET" if ctx.existing("topology") else "the Amber build's 'GB radii'"
        if have and have != radii:
            if model == "GBn2" and have == "mbondi2":
                out.append(Issue("info", f"{model} (igb={igb}) with mbondi2 radii ({known}): mbondi3 differs from "
                                         "mbondi2 only for Arg and Asp / Glu atoms, so for nucleic acids they are the "
                                         "same (Nguyen et al. 2015)", ("gb_model",)))
            else:
                out.append(Issue("warning", f"{model} (igb={igb}) was parametrised with {radii} radii, the topology "
                                            f"has {have} ({known}): the solvation energies are not the model's; set "
                                            f"the Amber build's 'GB radii' to {radii} (tleap's PBRadii)",
                                 ("gb_model", "input:topology")))
        elif not have:
            out.append(Issue("info", f"{model} (igb={igb}) is meant for {radii} radii; the topology's radii set is not "
                                     "known yet (the Amber build's 'GB radii' sets it; the runs log OpenMM's note when "
                                     "the radii are not the model's own)", ("gb_model",)))
        npt = [f"stages.{k}.ensemble" for k, st in enumerate(s["stages"])
               if st["kind"] == "md" and self.stage_ensemble(s, st) == "npt"]
        if npt:
            names = [self.stage_tag(st, k) for k, st in enumerate(s["stages"])
                     if st["kind"] == "md" and self.stage_ensemble(s, st) == "npt"]
            out.append(Issue("error", f"{_stage_list(names)}: constant pressure needs a periodic box; implicit "
                                      "solvent has none (no barostat): run at constant volume (NVT)",
                             tuple(npt) + ("solvent",)))
        lnames = top.get("l_residues") or []
        if model == "GBn2" and lnames:
            out.append(Issue("info", f"GBn2 gives nucleotides the nucleic-acid parameters (Nguyen et al. 2015) by their "
                                     f"standard names; the helper reads the L nucleotides ({', '.join(lnames)}) under "
                                     "the D names they mirror, so D and L get the same. sander's igb=8 knows the D "
                                     "names only (it gives L residues the protein parameters), so the energy check "
                                     "does not compare EGB for this topology", ("gb_model", "energy_check")))
        if top.get("c4") or top.get("nbfix") or top.get("mg_pairs"):
            out.append(Issue("info", "the topology's off-diagonal Lennard-Jones pairs / 12-6-4 terms stay a "
                                     "CustomNonbondedForce (no cutoff, or the generalized Born cutoff), beside the "
                                     "generalized Born force, which takes the charges and radii", ("input:topology",)))
        if s["gb_nonbonded"] == "CutoffNonPeriodic":
            out.append(Issue("info", f"a {s['gb_cutoff']:g} Å cutoff in implicit solvent: OpenMM shifts the Coulomb "
                                     "energy to zero at the cutoff (reaction field, dielectric 1) and cuts the "
                                     "generalized Born pairs there; Amber's implicit-solvent runs usually take every "
                                     "pair (no cutoff)", ("gb_nonbonded", "gb_cutoff")))
        wrapped = [f"stages.{k}.iwrap" for k, st in enumerate(s["stages"]) if st["kind"] == "md" and st["iwrap"]]
        if wrapped:
            out.append(Issue("info", "'Wrap into the box' does nothing in implicit solvent (no box)", tuple(wrapped)))
        return out

    def _system_checks(self, s, ctx) -> List[Issue]:
        out: List[Issue] = []
        top = self.topology_data(ctx)
        if self.implicit(s):
            return self._implicit_checks(s, ctx, top)
        if top.get("box") is False:
            out.append(Issue("error", "the topology has no periodic box; these stages need one (PME)",
                             ("input:topology",)))
        dims = top.get("box_dims")
        if dims:
            limit = _helper.largest_cutoff(*dims)
            if s["cutoff"] > limit + 1e-6:
                out.append(Issue("error", f"the cutoff ({s['cutoff']:g} Å) is longer than OpenMM allows for this box "
                                          f"(half its smallest width, {limit:.2f} Å)", ("cutoff",)))
        if top.get("c4"):
            out.append(Issue("info", "the topology carries 12-6-4 C4 terms (LENNARD_JONES_CCOEF): OpenMM's "
                                     "AmberPrmtopFile adds them as a CustomNonbondedForce (−C/r⁴, with the topology's "
                                     "exclusions and the long-range correction)", ("input:topology",)))
        if top.get("nbfix") or top.get("mg_pairs"):
            parts = [p for p, on in (("NBfix19 / 0BPh pairs", top.get("nbfix")),
                                     (f"{top.get('mg_pairs')} Mg²⁺ pair terms", top.get("mg_pairs"))) if on]
            out.append(Issue("info", f"OpenMM reads the {' and '.join(parts)} from the topology's Lennard-Jones table "
                                     "(a CustomNonbondedForce with the A / B table); nothing is converted",
                             ("energy_check",)))
        if top.get("four_site_water"):
            water = (f"{WATERS[top['water']][0]} is a four-site water" if top.get("water") in WATERS
                     else "the topology has four-site water (extra points)")
            out.append(Issue("info", f"{water}: OpenMM makes the extra points (EPW of residue WAT) virtual sites from "
                                     "the topology's bond lengths; the script stops if a massless particle is not "
                                     "one", ("input:topology",)))
        if top.get("hmr"):
            out.append(Issue("info", "the topology has repartitioned hydrogen masses (HMR): OpenMM uses them as "
                                     "written, so 4 fs time steps are possible", ("input:topology",)))
        return out

    def _stage_checks(self, s, ctx, tags) -> List[Issue]:
        out: List[Issue] = []
        stages = s["stages"]
        top = self.topology_data(ctx)
        modes = self._restart_modes(s, ctx)
        prev_kind = None
        temps = []
        jumps = False
        crd = self._start_data(s, ctx)
        prev_temp = crd.get("temp0") if crd["velocities"] else None
        prev_name = "the input state" if self.amoeba(s) else "the input restart"
        amoeba = self.amoeba(s)
        no_frames = []
        for k, st in enumerate(stages):
            key = f"stages.{k}."
            label = f"stage {tags[k]}"
            if st["posres"] and st["posres_wt"] <= 0:
                out.append(Issue("error", f"{label}: positional restraints need a positive weight",
                                 (key + "posres_wt",)))
            if st["kind"] == "min":
                prev_kind, prev_temp = "min", None
                continue
            mode = modes[k]
            if st["restart"] == "continue" and prev_kind == "min":
                out.append(Issue("error", f"{label}: cannot continue velocities after a minimisation (use Auto or New)",
                                 (key + "restart",)))
            if st["restart"] == "continue" and prev_kind is None and not crd["velocities"]:
                out.append(Issue("error", f"{label}: the starting coordinates have no velocities to continue (tick "
                                          "'Input coordinates have velocities' or use New)",
                                 (key + "restart", "input_velocities")))
            dt = self.stage_dt(s, st)
            if amoeba:
                out += self._amoeba_dt(s, st, label, key)
            elif dt > 0.001 and not st["shake"]:
                out.append(Issue("error", f"{label}: dt > 0.001 ps needs the bonds to hydrogen constrained",
                                 (key + "dt", key + "shake")))
            if dt > 0.0025 and not top.get("hmr") and not amoeba:
                lvl = "warning" if top.get("hmr") is None else "error"
                out.append(Issue(lvl, f"{label}: dt = {dt:g} ps needs hydrogen mass repartitioning in the "
                                      "topology" + (" (the script stops if the topology has none)" if lvl == "warning"
                                                    else ""), (key + "dt",)))
            if dt > 0.0045 and not amoeba:
                out.append(Issue("error", f"{label}: dt above 0.004 ps is unstable", (key + "dt",)))
            if st["gamma_ln"] <= 0:
                out.append(Issue("error", f"{label}: the Langevin integrator needs a friction above 0",
                                 (key + "gamma_ln",)))
            if self.stage_ensemble(s, st) == "npt" and mode == "new" and st["tempi"] < 50:
                out.append(Issue("warning", f"{label}: heating from {st['tempi']:g} K at constant pressure can "
                                            "collapse the box; heat in NVT first", (key + "ensemble",)))
            shaped = (s["solvate"] and s["box_shape"] != "cube") if amoeba else (top.get("box_shape") == "oct"
                                                                                  or top.get("octahedral"))
            if self.stage_ensemble(s, st) == "npt" and st["ntp"] == "2" and shaped:
                shape = "rhombic dodecahedron" if amoeba and s["box_shape"] == "dodecahedron" else "truncated octahedron"
                out.append(Issue("warning", f"{label}: anisotropic pressure scaling deforms a {shape} "
                                            "(it scales the box vectors' x, y and z separately); use isotropic",
                                 (key + "ntp",)))
            if st["ramp"]:
                if st["ramp_steps"] > st["nstlim"]:
                    out.append(Issue("error", f"{label}: the ramp is longer than the stage", (key + "ramp_steps",)))
                if mode == "continue" and (st["tempi"] <= st["temp0"] if prev_temp is None
                                           else abs(st["tempi"] - prev_temp) >= 1e-6):
                    if prev_temp is None:
                        out.append(Issue("warning", f"{label}: a ramp from tempi on a continued run starts below the "
                                                    "current temperature", (key + "ramp",)))
                    else:
                        out.append(Issue("warning", f"{label}: the ramp starts at tempi = {st['tempi']:g} K, but "
                                                    f"{prev_name} ended at {prev_temp:g} K", (key + "ramp", key + "tempi")))
            if mode == "continue" and not st["ramp"] and st["tempi"] not in (0.0, st["temp0"]) and st["restart"] != "new":
                out.append(Issue("info", f"{label}: tempi is ignored when velocities are continued", (key + "tempi",)))
            export = self._choice(st, "export")
            if st["ntwx"] == 0 and export == "yes":
                out.append(Issue("error", f"{label}: its trajectory is to be passed on ('Pass the trajectory on': Yes), "
                                          "but it writes none (ntwx=0): set ntwx above 0, or 'Pass the trajectory on' "
                                          "to No", (key + "ntwx", key + "export")))
            elif st["ntwx"] == 0 and export == "auto" and st["production"]:
                no_frames.append(k)
            if st["ntwx"] and st["nstlim"] % st["ntwx"]:
                out.append(Issue("info", f"{label}: nstlim is not a multiple of ntwx", (key + "ntwx",)))
            if st["ntwx"] and st["ntwr"] % st["ntwx"]:
                out.append(Issue("warning", f"{label}: the checkpoint interval (ntwr) is not a multiple of ntwx: a run "
                                            "continued from a checkpoint writes the frames after the last one again, "
                                            "so the frame spacing stays exact only when checkpoints fall on frames",
                                 (key + "ntwr",)))
            if st["ig"] not in (None, -1) and st["segments"] > 1:
                out.append(Issue("warning", f"{label}: a fixed seed repeats the same random forces in every segment "
                                            "(leave it empty)", (key + "ig",)))
            if temps and abs(st["temp0"] - temps[-1][2]) >= 1e-6 and not (
                    st["ramp"] and abs(st["tempi"] - temps[-1][2]) < 1e-6):
                jumps = True
            temps.append((k, tags[k], st["temp0"]))
            prev_kind = "md"
            prev_temp, prev_name = st["temp0"], label
        roles = self.roles(s)
        asked = [j for j in roles.exported if stages[j]["production"] or self._choice(stages[j], "export") == "yes"]
        for k in no_frames:
            instead = ("" if asked else f": the 'Trajectory' output carries stage {tags[roles.exported[0]]} instead"
                       if roles.exported else ": the step passes no trajectory on")
            out.append(Issue("warning", f"stage {tags[k]}: production stage without trajectory output (ntwx=0)"
                             + instead, (f"stages.{k}.ntwx",)))
        seps = [k for k, x in enumerate(roles.separate) if x]
        between = [k for k in range(seps[0], seps[-1] + 1) if not roles.separate[k]] if seps else []
        if between:
            one = len(between) == 1
            later = next(k for k in seps if k > between[0])
            fix = (f"set 'Run in the separate script' to Yes for {'it' if one else 'them'}, or move "
                   f"{'it' if one else 'them'} before or after the separately run stages (a minimisation always runs "
                   "in the main script)")
            out.append(Issue("error", f"{_stage_list([tags[k] for k in between])} {'runs' if one else 'run'} in the "
                                      f"main script between stages of the separate script: stage {tags[later]} would "
                                      "start from coordinates that the main script writes only once the separate "
                                      f"script has finished, so neither could finish; {fix}",
                             tuple(f"stages.{k}.{'kind' if stages[k]['kind'] == 'min' else 'separate'}"
                                   for k in between)))
        if jumps:
            listing = ", ".join(f"{n} {t:g} K" for _k, n, t in temps)
            out.append(Issue("warning", f"MD stages use different temperatures ({listing})",
                             tuple(f"stages.{k}.temp0" for k, _n, _t in temps)))
        if s["separate_production"] and not roles.split:
            if not any(st.get("production") for st in stages if st["kind"] == "md"):
                out.append(Issue("info", "no stage is marked as production; everything runs in one script",
                                 ("separate_production",)))
            else:
                out.append(Issue("info", "every production stage runs in the main script ('Run in the separate "
                                         "script': No); everything runs in one script", ("separate_production",)))
        return out

    def _mask_checks(self, s, ctx, tags) -> List[Issue]:
        """The masks the helper evaluates (positional restraints, the dry PDB's strip mask), with the topology
        when it exists (an AMOEBA system: its structure, before water and ions are added)."""
        out: List[Issue] = []
        amoeba = self.amoeba(s)
        preview = getattr(ctx, "preview", False)
        path = "" if preview else ctx.existing("structure" if amoeba else "topology")
        mtop = None
        if path:
            try:
                mtop = _helper.MaskTopology.from_pdb(path) if amoeba else _helper.MaskTopology.from_parm7(path)
            except (OSError, ValueError, IndexError, _helper.RunError) as exc:
                out.append(Issue("error", f"cannot read the {'structure' if amoeba else 'topology'}: {exc}",
                                 ("input:structure" if amoeba else "input:topology",)))
        masks = [(f"stages.{k}.posres_mask", f"stage {tags[k]}: restraint mask", self.posres_mask(st, ctx, s), True)
                 for k, st in enumerate(s["stages"]) if st["posres"]]
        if s["dry_pdb"] and self.roles(s).main:
            masks.append(("strip_mask", "strip mask", self.strip_mask(s, ctx), False))
        empty = _helper.MaskTopology([], [], [], [], [], typed=not amoeba)
        for key, what, mask, needs_atoms in masks:
            try:
                _helper.mask_select(mask, empty)
            except _helper.RunError as exc:
                out.append(Issue("error", f"{what}: {exc}", (key,)))
                continue
            if mtop is not None:
                try:
                    n = len(_helper.mask_select(mask, mtop))
                except _helper.RunError as exc:
                    out.append(Issue("error", f"{what}: {exc}", (key,)))
                    continue
                if needs_atoms and not n:
                    if amoeba:
                        out.append(Issue("warning", f"{what} {mask} selects no atom of the structure (water and "
                                                    "ions come with the setup: the run stops if it selects none "
                                                    "then)", (key,)))
                    else:
                        out.append(Issue("error", f"{what} {mask} selects no atom of the topology", (key,)))
                elif needs_atoms:
                    out.append(Issue("info", f"{what} {mask}: {n} atoms" + (" of the structure" if amoeba else ""),
                                     (key,)))
        if s["dry_traj"] and DRY_PROD in self.roles(s).dry and not s["dry_mask"].strip():
            out.append(Issue("error", "the dry trajectory needs a strip mask", ("dry_mask",)))
        return out

    # ----------------------------------------------------------- AMOEBA checks
    def _amoeba_dt(self, s, st, label, key) -> List[Issue]:
        """The time step of an AMOEBA MD stage: no constraints and flexible water, so 1 fs; 2 fs with multiple time
        stepping only."""
        dt = self.stage_dt(s, st)
        if dt > 0.0020001:
            return [Issue("error", f"{label}: dt = {dt:g} ps: AMOEBA runs at most 2 fs (0.002 ps, with 'Multiple time "
                                   "stepping'), 1 fs without", (key + "dt",))]
        if dt > 0.0010001 and not s["mts"]:
            return [Issue("error", f"{label}: dt = {dt:g} ps: AMOEBA runs without constraints (flexible water) at "
                                   "0.001 ps; 0.002 ps only with 'Multiple time stepping' (AMOEBA section)",
                          (key + "dt", "mts"))]
        if dt > 0.0010001:
            inner = float(s["mts_inner"])
            n = dt * 1000.0 / inner
            if abs(n - round(n)) > 1e-6:
                return [Issue("error", f"{label}: dt = {dt:g} ps is no multiple of the inner time step ({inner:g} fs)",
                              (key + "dt", "mts_inner"))]
        return []

    def _structure_file(self, s, path) -> List[Issue]:
        """What the AMOEBA setup would refuse in the structure on disk: CH, D/L chimeras, missing hydrogens,
        5'-phosphates, residues without a template, a box too small for the cutoffs."""
        out: List[Issue] = []
        key = ("input:structure",)
        name = os.path.basename(path)
        try:
            atoms = _helper.read_pdb_atoms(path)
            links = _helper.pdb_records(path, ("LINK",))
            cryst = _helper.pdb_records(path, ("CRYST1",))
        except (OSError, _helper.RunError) as exc:
            return [Issue("error", f"cannot read the structure: {exc}", key)]
        if not atoms:
            return [Issue("error", f"{name} has no atoms", key)]
        residues = _helper.structure_residues(atoms)
        for problem in _helper.structure_problems(atoms, residues, links):
            out.append(Issue("error", f"{name}: {problem}", key))
        nts = [r for r in residues if r["nucleotide"]]
        bare = [_helper.residue_label(r) for r in residues if not r["hydrogens"] and len(r["atoms"]) > 1]
        if bare:
            out.append(Issue("error", f"{name}: {len(bare)} residue(s) without hydrogens ({_helper._listing(bare)}): "
                                      "AMOEBA needs every hydrogen (add them with a 'PDB hygiene' or "
                                      "'OpenMM · add hydrogens' step, or MDATK's structure builder's 'Hydrogens')",
                                      key))
        starts = [r for k, r in enumerate(residues) if r["nucleotide"]
                  and (k == 0 or residues[k - 1]["chain"] != r["chain"] or atoms[residues[k - 1]["atoms"][-1]]["ter"])]
        phos = [_helper.residue_label(r) for r in starts if {"P", "OP3"} & {atoms[i]["name"] for i in r["atoms"]}]
        if phos:
            out.append(Issue("error", f"{name}: 5'-phosphate on {_helper._listing(phos)}: amoeba2018's 5' ends "
                                      "(RA5 ...) are 5'-OH (build without the 5'-phosphate)", key))
        unknown = sorted({r["name"] for r in residues if not r["nucleotide"] and len(r["atoms"]) > 1
                          and r["name"].upper() not in AMOEBA_RESIDUES and r["name"].upper() != _helper.PROTONATED_C})
        if unknown:
            out.append(Issue("error", f"{name}: amoeba2018 has no template for residue{'s' * (len(unknown) > 1)} "
                                      f"{', '.join(unknown)}", key))
        hands = {h for r in nts for h in (r["hand"],) if h}
        if "L" in hands:
            out.append(Issue("info", f"{name}: {sum(1 for r in nts if r['hand'] == 'L')} L nucleotides: AMOEBA "
                                     "describes them with the D templates (their parameters are mirror-symmetric; the "
                                     "setup checks it); their names are kept in every output", key))
        waters = sum(1 for r in residues if r["name"].upper() in ("HOH", "WAT"))
        longest = max(s["elec_cutoff"], s["vdw_cutoff"])
        if self.implicit(s):
            if waters:
                out.append(Issue("info", f"{name} has {waters} waters: in generalized Kirkwood implicit solvent they "
                                         "stay, as explicit AMOEBA waters inside the continuum", key))
            if cryst:
                out.append(Issue("info", f"{name} has a box (CRYST1): generalized Kirkwood has none, the setup drops "
                                         "it", key))
        elif s["solvate"]:
            if waters:
                out.append(Issue("info", f"{name} has {waters} waters: they stay, the new water is put around them",
                                 key))
            xyz = [a["xyz"] for a in atoms]
            centre = [0.5 * (min(p[i] for p in xyz) + max(p[i] for p in xyz)) for i in range(3)]
            radius = max(sum((p[i] - centre[i]) ** 2 for i in range(3)) ** 0.5 for p in xyz)
            width = max(2 * radius + 2 * s["padding"], 2 * 2 * s["padding"])
            limit = CUTOFF_PER_WIDTH[s["box_shape"]] * width
            if longest > limit + 1e-6:
                out.append(Issue("error", f"the {s['box_shape']} box of {name} with {s['padding']:g} Å padding takes "
                                          f"cutoffs up to {limit:.1f} Å (half its smallest width), less than "
                                          f"{longest:g} Å: a larger padding or a shorter cutoff",
                                 ("padding", "vdw_cutoff", "elec_cutoff")))
        elif not cryst:
            out.append(Issue("error", f"{name} has no box (CRYST1): tick 'Solvate and add ions', or give the System "
                                      "PDB of an AMOEBA step", key + ("solvate",)))
        else:
            try:
                f = cryst[0]
                dims = [float(f[6:15]), float(f[15:24]), float(f[24:33]), float(f[33:40]), float(f[40:47]),
                        float(f[47:54])]
                limit = _helper.largest_cutoff(*dims)
            except (ValueError, IndexError, ZeroDivisionError):
                limit = None
            if limit is not None and longest > limit + 1e-6:
                out.append(Issue("error", f"the box of {name} takes cutoffs up to {limit:.2f} Å, less than "
                                          f"{longest:g} Å", ("vdw_cutoff", "elec_cutoff")))
        return out

    def _amoeba_restraints(self, s, ctx, tags) -> List[Issue]:
        """Helix distance restraints of an AMOEBA system: the DISANG atom numbers belong to the Amber topology the
        restraint step read; the helper finds the atoms by the residue numbers and names of the file's comments."""
        needs = [k for k, st in enumerate(s["stages"]) if st["distres"]]
        if not needs or not ctx.has("restraints"):
            return []
        keys = tuple(f"stages.{k}.distres" for k in needs) + ("input:restraints",)
        out = [Issue("info", "helix distance restraints with AMOEBA: the atoms are found by the residue numbers and "
                             "atom names of the DISANG comments ('# 1 N1 -- 8 N3', as the Amber restraint step "
                             "writes them), counted in the order of the structure's residues: the Amber topology "
                             "the restraints were made from must list the solute residues in that order (an Amber "
                             "build of the same PDB does)", keys)]
        dist = "" if getattr(ctx, "preview", False) else ctx.existing("restraints")
        if not dist:
            return out
        try:
            restraints = _helper.read_disang(dist)
            idents = _helper.disang_identities(dist)
        except (OSError, _helper.RunError) as exc:
            return out + [Issue("error", f"cannot read the restraints: {exc}", keys)]
        if len(idents) != len(restraints):
            return out + [Issue("error", f"{os.path.basename(dist)}: {len(restraints)} restraints but {len(idents)} "
                                         "'# RES ATOM -- RES ATOM' comments: an AMOEBA system finds the atoms only "
                                         "from those comments (MDATK's restraint step writes one per restraint)",
                                keys)]
        structure = "" if getattr(ctx, "preview", False) else ctx.existing("structure")
        if structure:
            try:
                _helper.map_disang(restraints, idents, _helper.MaskTopology.from_pdb(structure), dist)
            except (OSError, _helper.RunError) as exc:
                out.append(Issue("error", str(exc), keys))
        return out

    def _amoeba_checks(self, s, ctx, tags) -> List[Issue]:
        out: List[Issue] = []
        key = ("input:structure",)
        data = ctx.data("structure")
        if s["mirror_system"] and not self.implicit(s):
            out.append(Issue("info", "mirror check of the whole system: the setup reflects the solvated system "
                                     "and compares every force on the Reference platform (about a minute per 10,000 "
                                     "atoms, on the CPU of the node that runs the setup)", ("mirror_system",)))
        if data.get("build") == "chimera" and data.get("chirality") == "mixed":
            out.append(Issue("error", "the structure is a D/L chimera (D and L residues joined in one chain): out of "
                                      "scope for the AMOEBA source for now", key))
        if data.get("protonated_c"):
            out.append(Issue("error", f"the structure has {data['protonated_c']} N3-protonated cytidine(s) "
                                      f"{_helper.PROTONATED_C} (the C+ of G·C+ Hoogsteen pairs built with hydrogens): "
                                      "amoeba2018 has no template for it (refused for now)", key))
        if data.get("build") and not data.get("hydrogens"):
            out.append(Issue("error", "the structure builder writes no hydrogens with these settings: AMOEBA needs "
                                      "every one (tick its 'Hydrogens', or add an 'OpenMM · add hydrogens' step "
                                      "between them)", key))
        if data.get("phosphate5"):
            out.append(Issue("error", "the structure builder keeps the 5'-phosphates: amoeba2018's 5' ends are 5'-OH "
                                      "(untick its '5'-phosphate')", key))
        gk = self.implicit(s)
        solvate = s["solvate"] and not gk
        if gk:
            out += self._gk_checks(s, ctx, tags)
        elif data.get("amoeba_system") and data.get("implicit"):
            out.append(Issue("error", "the structure is the system of an AMOEBA step in generalized Kirkwood implicit "
                                      "solvent (no water, no box): solvate it ('Solvate and add ions') without its "
                                      "state, or choose implicit solvent here too", key + ("solvent",)))
        if data.get("amoeba_system") and solvate:
            out.append(Issue("error", "the structure is the system of another AMOEBA step, already solvated: untick "
                                      "'Solvate and add ions'", key + ("solvate",)))
        if solvate and ctx.has("state"):
            out.append(Issue("error", "a starting state belongs to a solvated system: untick 'Solvate and add ions' "
                                      "and give that system's PDB as the structure", ("solvate", "input:state")))
        if not solvate and not ctx.has("state") and data.get("amoeba_system"):
            out.append(Issue("info", "no starting state: the stages start from the System PDB's coordinates (3 "
                                     "decimals)", ("input:state",)))
        path = "" if getattr(ctx, "preview", False) else ctx.existing("structure")
        if path:
            out += self._structure_file(s, path)
        elif gk:
            pass
        elif not s["solvate"] and not data.get("amoeba_system"):
            out.append(Issue("warning", "without 'Solvate and add ions' the structure must be a solvated system with "
                                        "its box (CRYST1), e.g. the System PDB of another AMOEBA step", key))
        elif not data.get("build") and not data.get("amoeba_system"):
            out.append(Issue("info", "AMOEBA needs every hydrogen: the setup stops, naming the residue, when no AMOEBA "
                                     "template matches one", key))
        out += self._amoeba_restraints(s, ctx, tags)
        if gk:
            out.append(Issue("info", "AMOEBA in generalized Kirkwood implicit solvent: no water, but every pair of "
                                     "atoms interacts (no cutoff) and the continuum polarises with the induced "
                                     "dipoles, so the cost grows with the square of the atoms: fine for one RNA, slow "
                                     "for large complexes; its speeds are learnt apart (openmm-amoeba-gk)",
                             ("source", "solvent")))
        else:
            out.append(Issue("info", "AMOEBA (amoeba2018.xml: mutual polarisation, multipole PME) is roughly an order "
                                     "of magnitude slower than fixed-charge MD of the same system: plan the stage "
                                     "lengths and wall times accordingly", ("source",)))
        if s["amoeba_water"] == "amoeba14" and not gk:
            out.append(Issue("warning", "AMOEBA14 water with amoeba2018's ions and nucleic acids, which were "
                                        "parametrised with AMOEBA03 water (Zhang et al. 2018): a combination nobody "
                                        "has validated", ("amoeba_water",)))
        if s["polarization"] == "extrapolated":
            out.append(Issue("warning", "extrapolated polarisation (OPT) approximates the mutual induced dipoles: the "
                                        "energies and forces differ slightly from the force field's, and the energy "
                                        "is not the one the dipoles minimise; AMOEBA was parametrised with mutual "
                                        "polarisation", ("polarization",)))
        if s["platform"] in ("CPU", "Reference"):
            out.append(Issue("warning", f"AMOEBA on the {s['platform']} platform is for tests only: OpenMM computes the "
                                        "AMOEBA forces there with its reference code (one thread)", ("platform",)))
        if s["mts"]:
            out.append(Issue("info", "multiple time stepping: stages with dt = 0.002 ps evaluate the multipole and "
                                     "van der Waals forces" + (" (with generalized Kirkwood and its WCA dispersion)"
                                                               if gk else "")
                                     + f" every 2 fs and the valence terms every {s['mts_inner']} "
                                     "fs (OpenMM's MTSLangevinIntegrator); stages with dt = 0.001 ps run the Langevin "
                                     "middle integrator", ("mts", "mts_inner")))
        flexible = [tags[k] for k, st in enumerate(s["stages"]) if st["kind"] == "md" and st["shake"]]
        if flexible:
            out.append(Issue("info", "AMOEBA runs without constraints and with flexible water, as it was "
                                     f"parametrised: 'Constrain bonds to hydrogen' and tol of {_stage_list(flexible)} "
                                     "are not used", tuple(f"stages.{k}.shake" for k, st in enumerate(s["stages"])
                                                           if st["kind"] == "md" and st["shake"])))
        if s["mg_count"] and not s["solvate"] and not gk:
            out.append(Issue("info", "Mg²⁺ ions are added with 'Solvate and add ions' only", ("mg_count",)))
        if solvate and s["mg_count"] and s["divalent"] in ("SR", "BA"):
            label = dict(DIVALENT_CHOICES)[s["divalent"]].split()[0]
            out.append(Issue("info", f"{label}: amoeba2018.xml has it from OpenMM 8.4 on (Grace's OpenMM/8.3.1 and "
                                     "FASTER's 8.0.0 have not): the setup stops at once on an older OpenMM, naming its "
                                     "version", ("divalent",)))
        if solvate and s["divalent"] == "ZN" and s["mg_count"]:
            out.append(Issue("info", "Zn²⁺ as a free ion in water: amoeba2018 has a single-ion template for it, but "
                                     "zinc binds nucleic acids partly covalently (N7, phosphate), which a classical "
                                     "ion does not describe", ("divalent",)))
        if s["elec_cutoff"] > s["vdw_cutoff"] and not gk:
            out.append(Issue("info", "the electrostatics cutoff is longer than the van der Waals one (Zhang et al. 2018: "
                                     "7 and 12 Å)", ("elec_cutoff", "vdw_cutoff")))
        return out

    def _gk_checks(self, s, ctx, tags) -> List[Issue]:
        """AMOEBA in generalized Kirkwood implicit solvent: the structure as it is (no solvation, no box), no
        barostat, no explicit-water system or state as the input."""
        out: List[Issue] = []
        data = ctx.data("structure")
        if data.get("amoeba_system") and not data.get("implicit"):
            out.append(Issue("error", "the structure is the solvated system of another AMOEBA step: generalized "
                                      "Kirkwood takes the solute without its water box (the step's structure input, "
                                      "e.g. the builder's PDB)", ("input:structure", "solvent")))
        if ctx.has("state") and ctx.data("state").get("box"):
            out.append(Issue("error", "the starting state is of a system with a periodic box (explicit water): it "
                                      "cannot start a generalized Kirkwood system", ("input:state", "solvent")))
        npt = [k for k, st in enumerate(s["stages"]) if st["kind"] == "md" and self.stage_ensemble(s, st) == "npt"]
        if npt:
            out.append(Issue("error", f"{_stage_list([tags[k] for k in npt])}: constant pressure needs a periodic box; "
                                      "generalized Kirkwood implicit solvent has none (no barostat): run at constant "
                                      "volume (NVT)", tuple(f"stages.{k}.ensemble" for k in npt) + ("solvent",)))
        out.append(Issue("info", "generalized Kirkwood (amoeba2018_gk.xml: AmoebaGeneralizedKirkwoodForce with the "
                                 "cavity term, solvent dielectric 78.3, and AmoebaWcaDispersionForce) on the structure "
                                 "as it is: no water and no ions are added, no box, no cutoff; the L nucleotides' "
                                 "mirror check covers these forces too", ("solvent",)))
        wrapped = [f"stages.{k}.iwrap" for k, st in enumerate(s["stages"]) if st["kind"] == "md" and st["iwrap"]]
        if wrapped:
            out.append(Issue("info", "'Wrap into the box' does nothing in implicit solvent (no box)", tuple(wrapped)))
        return out

    def _engine_checks(self, s, ctx) -> List[Issue]:
        out: List[Issue] = []
        stages = s["stages"]
        amoeba = self.amoeba(s)
        if s["platform"] == "Reference" and not amoeba:
            out.append(Issue("warning", "the Reference platform is meant for tests: it is far too slow for MD of a "
                                        "solvated system", ("platform",)))
        elif s["platform"] == "CPU" and not amoeba and any(
                st["kind"] == "md" and st["nstlim"] * self.stage_dt(s, st) * st["segments"] > 10_000 for st in stages):
            out.append(Issue("info", "the CPU platform is slow for long runs; consider CUDA", ("platform",)))
        if s["platform"] in GPU_PLATFORMS and s["precision"] == "single":
            out.append(Issue("info", "single precision: OpenMM recommends mixed precision for MD (energy "
                                     "conservation)", ("precision",)))
        for key in ("gpu", "device_index"):
            if s["platform"] in GPU_PLATFORMS and s[key].strip() and not re.fullmatch(r"\d+(\s*,\s*\d+)*",
                                                                                         s[key].strip()):
                out.append(Issue("error", f"{key.replace('_', ' ')}: give GPU numbers such as 0 or 0,1", (key,)))
        if not s["python"].strip():
            out.append(Issue("error", "give the Python that has OpenMM", ("python",)))
        if not s["energy_check"] and not amoeba:
            out.append(Issue("info", "no energy check: nothing compares OpenMM's energies of this topology with "
                                     "sander's before the stages run", ("energy_check",)))
        if not (s.get("conda_env", "").strip() or s.get("env_setup", "").strip() or s.get("env_file", "").strip()):
            out.append(Issue("info", f"no environment setup: {s['python'].strip() or 'python3'} must import OpenMM "
                                     "when the script runs (the script checks it first)", ("env_setup",)))
        if s["dry_traj"] and DRY_PROD in self.roles(s).dry:
            out.append(Issue("info", "the dry production trajectory is made with cpptraj by the main script once "
                                     "production has finished: cpptraj must be found where it runs", ("dry_traj",)))
        if s["traj_format"] == "xtc" and any(r["dcd"] for r in self._segments(s, ctx)):
            out.append(Issue("info", "XTC trajectories need OpenMM 8.1 or later (its XTCFile): Grace's OpenMM/8.3.1 "
                                     "writes them, FASTER's OpenMM/8.0.0 cannot (the step stops at once, before any "
                                     "stage, naming the version found)", ("traj_format",)))
        return out

    def describe(self, s):
        names = [self.stage_tag(st, k) for k, st in enumerate(s.get("stages", []))]
        system = (" AMOEBA" if self.amoeba(s) else "") + (
            (" GK" if self.amoeba(s) else f" {s.get('gb_model')}") if self.implicit(s) else "")
        return f"OpenMM {s.get('platform')}{system}: " + " → ".join(names)

    # ----------------------------------------------------------- resources, programs, cluster
    def resources(self, s):
        out = ["openmm"]
        if self.amoeba(s):
            if self.implicit(s):
                return out + ["amoeba_bio2018", "amoeba_gk"]
            return out + ["amoeba_bio2018", "amoeba_water14" if s.get("amoeba_water") == "amoeba14"
                          else "amoeba_water03"]
        if self.implicit(s):
            out.append(GB_RESOURCES[s.get("gb_model") or "GBn2"])
            if s.get("gb_sa"):
                out.append("gb_ace")
        if s.get("energy_check"):
            out.append("ambertools")
        roles = self.roles(s)
        if s.get("dry_traj") and DRY_PROD in roles.dry:
            out.append("cpptraj")
        return out

    def programs(self, s):
        python = (s.get("python") or "python3").strip().split()[0]
        out = [(python, r'(^|[\s;(&|])"?\$PYTHON"?\s')]
        if self.amoeba(s):
            return out
        if s.get("energy_check") and s.get("require_sander"):
            sander = (s.get("sander") or "sander").strip().split()[0]
            out.append((sander, r'(^|[\s;(&|])"?\$SANDER"?\s+-O\b'))
        if s.get("dry_traj"):
            out.append(("cpptraj", r"(^|[\s;(&|])cpptraj\b"))
        return out

    def cluster_modules(self, s):
        """OpenMM; AmberTools too when the job needs one of its programs: cpptraj for the dry production trajectory,
        sander for an energy check that must compare (without 'Stop without sander' the check runs without it)."""
        if self.amoeba(s):
            return ["openmm"]
        amber = (s.get("dry_traj") and DRY_PROD in self.roles(s).dry) or (s.get("energy_check")
                                                                          and s.get("require_sander"))
        return ["openmm"] + (["amber"] if amber else [])

    def run_resources(self, s):
        if s["platform"] in GPU_PLATFORMS:
            # one core drives the GPUs; OpenMM's device index counts the GPUs left visible (the GPU option, else
            # the Environment's CUDA_VISIBLE_DEVICES), as NAMD's +devices does
            index = gpu_ids(s["device_index"])
            visible = gpu_ids(s["gpu"]) or env_gpus(s) or ()
            pinned: Tuple[str, ...] = gpu_ids(s["gpu"])
            if visible and index and all(d.isdigit() and int(d) < len(visible) for d in index):
                pinned = tuple(visible[int(d)] for d in index)
            return gpu_step(1, len(index) or 1, s, pinned)
        if s["platform"] == "CPU":
            return Resources(int(s["threads"]) if s["threads"] else ALL_CORES)
        return Resources()

    # cluster job scripts (mdatk.workflows.cluster): the input whose file gives the system's atoms
    cluster_atoms_port = "topology"

    def cluster_system_file(self, s, ctx) -> str:
        """The file that holds the whole system, when it is the step's own: an AMOEBA system's PDB, written by
        the setup (its atoms are known once the main script has run it); "" for the Amber topology (the input)."""
        return ctx.own("system", "pdb") if self.amoeba(s) else ""

    def cluster_work(self, s, separate_only: bool):
        """What a cluster job of the step runs, for its wall time: the MD stages as (ns, time step in ps), the
        number of minimisations and the engine whose earlier speeds apply (AMOEBA runs at a tenth of fixed-charge
        speeds or less, implicit solvent at speeds of its own: each its engine); None on a CPU platform."""
        if s.get("platform") not in GPU_PLATFORMS:
            return None
        separate = self.roles(s).separate
        md, minimisations = [], 0
        for k, st in enumerate(s.get("stages", [])):
            if separate_only and not separate[k]:
                continue
            if st.get("kind") == "min":
                minimisations += 1
                continue
            dt = self.stage_dt(s, st)
            md.append((st.get("nstlim", 0) * max(1, int(st.get("segments") or 1)) * dt / 1000.0, dt))
        return md, minimisations, self.engine(s)

    def cluster_outputs(self, s, ctx) -> List[str]:
        """The logs of the MD runs of the separate script: in a cluster job they ran on the cluster, and their
        speeds are learnt for its profile."""
        separate = self.roles(s).separate
        return [r["out"] for r in self._segments(s, ctx) if separate[r["index"]] and r["stage"]["kind"] == "md"]

    def finish_marks(self, s, ctx):
        marks = [(ctx.own(r["rtag"], "out"), FINISHED_PATTERN) for r in self._segments(s, ctx)]
        return ([(ctx.own("setup", "out"), FINISHED_PATTERN)] if self.amoeba(s) else []) + marks

    # ----------------------------------------------------------- files
    def amoeba_settings(self, s, ctx) -> Dict[str, Any]:
        """The AMOEBA part of the helper's settings (in generalized Kirkwood implicit solvent nothing is solvated)."""
        gk = self.implicit(s)
        solvate = bool(s["solvate"]) and not gk
        return {"forcefield": _helper.AMOEBA_FORCEFIELD, "water": s["amoeba_water"],
                "solvent": "gk" if gk else "explicit", "gk_forcefield": _helper.AMOEBA_GK_FORCEFIELD,
                "structure": ctx.inp("structure"), "state": ctx.inp("state"),
                "system_pdb": ctx.name("system", "pdb"), "setup_out": ctx.name("setup", "out"),
                "setup_state": ctx.name("setup", "xml"), "solvate": solvate, "box_shape": s["box_shape"],
                "padding": s["padding"], "salt": s["salt"], "ionic_strength": s["ionic_strength"],
                "neutralize": bool(s["neutralize"]), "mg_count": s["mg_count"] if solvate else 0,
                "divalent": s["divalent"],
                "mg_solute_dist": s["mg_solute_dist"], "ion_dist": s["ion_dist"], "salt_dist": s["salt_dist"],
                "ion_seed": s["ion_seed"],
                "polarization": s["polarization"], "induced_eps": s["induced_eps"], "elec_cutoff": s["elec_cutoff"],
                "vdw_cutoff": s["vdw_cutoff"], "ewald_tol": s["amoeba_ewald_tol"], "mts": bool(s["mts"]),
                "mts_inner": float(s["mts_inner"]),
                "reference_check": bool(s["reference_check"] and s["platform"] in GPU_PLATFORMS),
                "reference_tol": s["reference_tol"],
                "mirror_system": bool(s["mirror_system"]) and not gk}

    def start_file(self, s, ctx) -> str:
        """The coordinates the first stage starts from: the input restart, or an AMOEBA system's starting state
        (the input state, else the setup's)."""
        if self.amoeba(s):
            return ctx.inp("state") or ctx.name("setup", "xml")
        return ctx.inp("coordinates")

    def helper_settings(self, s, ctx) -> Dict[str, Any]:
        """What the run helper reads: the system, the engine and every stage run."""
        runs = self._segments(s, ctx)
        modes = self._restart_modes(s, ctx)
        amoeba = self.amoeba(s)
        crd = self.start_file(s, ctx)
        cfg: Dict[str, Any] = {
            "version": f"{PROJECT_ABBREV} {__version__}", "source": s["source"],
            "topology": ctx.name("system", "pdb") if amoeba else ctx.inp("topology"), "coordinates": crd,
            "disang": ctx.inp("restraints"), "platform": s["platform"], "precision": s["precision"],
            "device_index": ",".join(gpu_ids(s["device_index"])) if s["platform"] in GPU_PLATFORMS else "",
            "threads": int(s["threads"]) if s["platform"] == "CPU" else 0, "cutoff": s["cutoff"],
            "ewald_tol": s["ewald_tol"], "resume": bool(s["resume"]), "strip_mask": self.strip_mask(s, ctx),
            "energy": {"json": ctx.name("energy", "json")}, "solvent": s["solvent"], "runs": []}
        if amoeba:
            cfg["amoeba"] = self.amoeba_settings(s, ctx)
        elif self.implicit(s):
            cfg["gb"] = {"model": s["gb_model"], "salt": s["gb_salt"], "solute_dielectric": s["gb_solute_dielectric"],
                         "solvent_dielectric": s["gb_solvent_dielectric"], "sa": bool(s["gb_sa"]),
                         "nonbonded": s["gb_nonbonded"], "cutoff": s["gb_cutoff"]}
        prev = ""
        for r in runs:
            st = r["stage"]
            md = st["kind"] == "md"
            first_seg = r["seg"] == 1
            velocities = (modes[r["index"]] if first_seg else "continue") if md else ""
            ramp = bool(md and st["ramp"] and first_seg)
            source = prev or crd
            shake = bool(md and st["shake"] and not amoeba)
            cfg["runs"].append({
                "tag": r["rtag"], "title": st["title"] or st["name"] or r["rtag"], "kind": st["kind"],
                "input": source, "ref": crd if s["restraint_ref"] == "initial" else source,
                "out": r["out"], "rst7": r["rst"], "state": r["xml"], "chk": r["chk"], "dcd": r["dcd"],
                "pdb": ctx.name("final", "pdb") if r is runs[-1] else "",
                "steps": st["nstlim"] if md else 0, "dt": self.stage_dt(s, st) if md else 0.0,
                "constraints": shake, "velocities": velocities, "tempi": st["tempi"],
                "temp0": st["temp0"], "ramp": ramp, "ramp_steps": st["ramp_steps"] if ramp else 0,
                "gamma_ln": st["gamma_ln"], "ensemble": self.stage_ensemble(s, st) if md else "", "pres0": st["pres0"],
                "mcbarint": st["mcbarint"], "ntp": st["ntp"], "tol": st["tol"] if shake else None,
                "seed": st["ig"], "posres": bool(st["posres"]), "posres_mask": self.posres_mask(st, ctx, s),
                "posres_wt": st["posres_wt"], "distres": bool(st["distres"]), "ntpr": st["ntpr"],
                "ntwx": st["ntwx"] if md else 0, "ntwr": st["ntwr"] if md else 0, "iwrap": bool(st["iwrap"]),
                "maxcyc": st["maxcyc"], "min_tol": st["min_tol"]})
            prev = r["xml"]
        return cfg

    def _energy_mdin(self, s) -> str:
        """sander's single point: PME with the step's cutoff, or in implicit solvent the generalized Born model of
        the same igb, saltcon and dielectrics, every pair (cut and rgbmax 9999, as OpenMM without a cutoff) and no
        surface-area term (gbsa=0: OpenMM's energy check leaves ACE out)."""
        if self.implicit(s):
            igb = _helper.GB_MODELS[s["gb_model"]][0]
            return "\n".join([
                "Single-point energy for the comparison with OpenMM (MDATK), generalized Born",
                " &cntrl",
                "  imin=1, maxcyc=1, ncyc=1, ntpr=1,",
                f"  ntb=0, igb={igb}, cut=9999.0, rgbmax=9999.0, gbsa=0,",
                f"  saltcon={fortran_float(s['gb_salt'])}, intdiel={fortran_float(s['gb_solute_dielectric'])}, "
                f"extdiel={fortran_float(s['gb_solvent_dielectric'])},",
                "  ntc=1, ntf=1,",
                " /",
                ""])
        cut = s["cutoff"]
        return "\n".join([
            "Single-point energy for the comparison with OpenMM (MDATK)",
            " &cntrl",
            "  imin=1, maxcyc=1, ncyc=1, ntpr=1,",
            f"  ntb=1, cut={fortran_float(cut)}, igb=0,",
            "  ntc=1, ntf=1,",
            " /",
            " &ewald",
            "  vdwmeth=0,",
            " /",
            ""])

    def generate(self, s, ctx):
        n = ctx.name
        files: List[GeneratedFile] = []
        helper = n("openmm", "py")
        amoeba = self.amoeba(s)
        gk = self.implicit(s)  # (implicit solvent: generalized Kirkwood with AMOEBA, generalized Born otherwise)
        files.append(GeneratedFile(helper, embed(
            _helper, {"SETTINGS": self.helper_settings(s, ctx)}, "main(sys.argv[1:], SETTINGS)",
            (f"OpenMM MD stages with AMOEBA - written by {PROJECT_ABBREV} {__version__}.\n\n"
             "Usage: python3 THIS_SCRIPT setup | run TAG | pdb COORDS OUT.pdb | drypdb COORDS OUT.pdb | mask MASK")
            if amoeba else
            (f"OpenMM MD stages on an Amber topology - written by {PROJECT_ABBREV} {__version__}.\n\n"
             "Usage: python3 THIS_SCRIPT run TAG | energy | compare SANDER.mdout | pdb COORDS OUT.pdb | "
             "drypdb COORDS OUT.pdb | mask MASK")), "helper", "runs the stages with OpenMM (needs Python with OpenMM)"))
        if s["energy_check"] and not amoeba:
            files.append(GeneratedFile(n("energy", "mdin"), self._energy_mdin(s), "input",
                                       "sander single point for the energy check"))
        runs = self._segments(s, ctx)
        roles = self.roles(s)
        sep = roles.separate
        prod_split = roles.split
        top = n("system", "pdb") if amoeba else ctx.inp("topology")
        crd = self.start_file(s, ctx)
        python = s["python"].strip() or "python3"
        platform = s["platform"]

        def preamble(title, script, separate=False):
            lines = script_header(title, ctx, s, script, [
                (f"OpenMM with AMOEBA ({_helper.AMOEBA_FORCEFIELD}"
                 + (f" + {_helper.AMOEBA_GK_FORCEFIELD}, generalized Kirkwood implicit solvent" if gk else "")
                 + f"); platform {platform}" if amoeba else
                 "OpenMM on the Amber topology" + (f" in generalized Born implicit solvent ({s['gb_model']}, igb="
                                                   f"{_helper.GB_MODELS[s['gb_model']][0]})" if gk else "")
                 + f"; platform {platform}")
                + (f" ({s['precision']} precision)" if platform in GPU_PLATFORMS else "") + "."], separate=separate)
            if platform in GPU_PLATFORMS and s["gpu"].strip():
                lines += [f"export CUDA_VISIBLE_DEVICES={','.join(gpu_ids(s['gpu']))}", ""]
            lines += [f'PYTHON="{python}"', f"HELPER={helper}", f'TOP="{top}"', "", IMPORT_CHECK]
            lines += FINISHED_FN
            return lines

        def checked(lines: List[str]) -> List[str]:
            """The script without the OpenMM import check when it never calls the helper (a main script that only
            waits for its separately run stages needs no OpenMM where it runs)."""
            k = lines.index(IMPORT_CHECK)
            if any("$HELPER" in ln for ln in lines[k + 1:]):
                return lines[:k] + ['"$PYTHON" -c "import openmm" || { echo "ERROR: $PYTHON cannot import openmm: '
                                    "load its module or activate its conda environment (the step's Environment)\" "
                                    '>&2; exit 1; }', ""] + lines[k + 1:]
            return lines[:k] + lines[k + 1:]

        main_name = n(self.tag, "sh")
        prod_name = n("openmm-prod", "sh")
        what = ("the production stages" if all(st["production"] for k, st in enumerate(s["stages"]) if sep[k])
                else "the separately run stages")
        main = preamble("OpenMM MD stages", main_name)
        prod = preamble("OpenMM production" if what == "the production stages" else "OpenMM MD stages run separately",
                        prod_name, separate=True) if prod_split else main
        flag = waiting_file(main_name) if prod_split and s["waiting_exit"] == "file" else ""
        waiting: List[str] = []
        before: List[str] = []
        after: List[str] = []
        if prod_split:
            tests = [f"finished {r['out']}" for r in runs if sep[r["index"]]]
            head, waiting = separate_check(prod_name, tests, what, flag)
            main += head
        if amoeba:
            energy_lines = self._setup_lines(s, ctx)
        else:
            energy_lines = self._energy_lines(s, ctx, crd) if s["energy_check"] else []
        seen_prod = False
        first = True
        for r in runs:
            st = r["stage"]
            if prod_split and sep[r["index"]]:
                target, seen_prod = prod, True
            else:
                target = (after if seen_prod else before) if prod_split else main
            if first:
                target += energy_lines
                first = False
            seg = f" (segment {r['seg']}/{r['nseg']})" if r["nseg"] > 1 else ""
            cmd = f'"$PYTHON" $HELPER run {r["rtag"]}'
            target.append(f"# {r['rtag']}{seg}: {st['title'] or st['name']}")
            if s["resume"]:
                target += [f"if finished {r['out']}; then", f'  echo "{r["rtag"]}: already finished - skipping"',
                           "else", f"  {cmd}", "fi"]
            else:
                target.append(cmd)
            target += [f'finished {r["out"]} || {{ echo "ERROR: the OpenMM run {r["rtag"]} did not finish; see '
                       f'{r["out"]}" >&2; exit 1; }}', require_file(r["rst"] or r["xml"], f"OpenMM ({r['rtag']})"),
                       ""]
        if prod_split:
            main += skip_when_done(before, what)
            if after:
                main += waiting + after
                waiting = []
        main_runs = [r for r in runs if not (prod_split and sep[r["index"]])]
        if main_runs and s["dry_pdb"]:
            dry = n("dry", "pdb")
            main += [f"# A dry PDB of {main_runs[-1]['rtag']} (without {self.strip_mask(s, ctx)}) for visual checks",
                     f'"$PYTHON" $HELPER drypdb {main_runs[-1]["xml"]} {dry}', require_file(dry, "the helper"), ""]
        prod_group = roles.dry.get(DRY_PROD)
        if prod_group:
            main += waiting
            waiting = []
            dry_mask = re.sub(r"[ ]+", "", s["dry_mask"])
            dcds = [r["dcd"] for r in runs if r["index"] in prod_group]
            nc = n("dry-prod", "nc")
            main += OUT_OF_DATE_FN + [
                "# Dry, imaged copy of the production trajectory (and its topology), made again when a run is newer",
                f"if dry_out_of_date {nc} {' '.join(dcds)}; then",
                "cpptraj << EOF", 'parm "$TOP"', *[f"trajin {d}" for d in dcds], "autoimage",
                f"strip {dry_mask} parmout {n('dry', 'parm7')}", f"trajout {nc}{PART_EXT} netcdf", "run", "EOF",
                require_file(nc + PART_EXT, "cpptraj"), f"mv -f {nc}{PART_EXT} {nc}", "fi", ""]
        main += waiting + waiting_done(flag)
        files.append(GeneratedFile(main_name, "\n".join(checked(main)), "run", "runs the MD stages with OpenMM"))
        if prod_split:
            files.append(GeneratedFile(prod_name, "\n".join(checked(prod)), "run-separate", f"runs {what}"))
        return files

    def _setup_lines(self, s, ctx) -> List[str]:
        """The AMOEBA setup before the first stage: the structure checked, solvated, the system PDB written (once:
        a script run again skips it)."""
        out = ctx.name("setup", "out")
        system = ctx.name("system", "pdb")
        cmd = '"$PYTHON" $HELPER setup'
        lines = ["# AMOEBA system: the structure's templates and hands checked, " + (
            "water and ions added, " if s["solvate"] and not self.implicit(s) else "")
            + ("generalized Kirkwood implicit solvent, " if self.implicit(s) else "")
            + f"the system PDB written ({system})"]
        if s["resume"]:
            lines += [f"if finished {out} && [ -s {system} ]; then", '  echo "setup: already finished - skipping"',
                      "else", f"  {cmd}", "fi"]
        else:
            lines.append(cmd)
        lines += [f'finished {out} || {{ echo "ERROR: the AMOEBA setup did not finish; see {out}" >&2; exit 1; }}',
                  require_file(system, "the AMOEBA setup"), ""]
        return lines

    def _energy_lines(self, s, ctx, crd: str) -> List[str]:
        n = ctx.name
        log = n("energy", "log")
        e = n("energy")
        sander = (s["sander"].strip() or "sander").split()[0]
        compare = [f'SANDER="{sander}"',
                   'if command -v "$SANDER" > /dev/null 2>&1; then',
                   f'  "$SANDER" -O -i {e}.mdin -o {e}.mdout -p "$TOP" -c {shell_quote(crd)} -r {e}.rst7 -inf {e}.mdinfo '
                   f'|| {{ echo "ERROR: sander failed; see {e}.mdout" >&2; exit 1; }}',
                   f'  "$PYTHON" $HELPER compare {e}.mdout | tee -a {log}',
                   "else"]
        if s["require_sander"]:
            compare += ['  echo "ERROR: $SANDER not found: the energy comparison with sander is required" >&2',
                        "  exit 1"]
        else:
            compare += [f'  echo "MDATK-OpenMM energy check: OpenMM only ($SANDER not found: no comparison)" '
                        f'| tee -a {log}']
        compare.append("fi")
        body = [f'"$PYTHON" $HELPER energy | tee {log}'] + compare
        lines = ["# Single-point energy check: OpenMM's energy terms of the starting coordinates, compared with "
                 "sander's", "# where sander is found (a mismatch stops the script)"]
        if s["resume"]:
            lines += [f'if [ -s {log} ] && grep -qE "{ENERGY_DONE}" {log}; then',
                      '  echo "energy check: done before - skipping"', "else"]
            lines += ["  " + ln for ln in body] + ["fi"]
        else:
            lines += body
        return lines + [""]
