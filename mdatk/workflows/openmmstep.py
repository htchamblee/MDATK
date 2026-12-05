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

The system comes from a 'System' section whose only choice is the Amber topology; a polarisable (AMOEBA)
system source is planned as a second choice.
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
from .schema import GeneratedFile, Issue, Option, Port, Section
from .scripts import embed
from .scripts import openmm_md as _helper

FINISHED_PATTERN = re.escape(_helper.FINISHED)
FINISHED_FN = ["# a stage run counts as finished when its log ends with the helper's closing line",
               f'finished() {{ [ -s "$1" ] && grep -q "{_helper.FINISHED}" "$1"; }}', ""]
ENERGY_DONE = "MDATK-OpenMM energy check: (passed|OpenMM only)"
IMPORT_CHECK = "# (the OpenMM import check)"  # a placeholder line of the generator, replaced or removed
GPU_PLATFORMS = ("CUDA", "OpenCL")
# file tags of the step's own files: a stage (or segment) run of the same name would overwrite them
RESERVED_TAGS = ("openmm", "openmm-md", "openmm-prod", "energy", "dry", "dry-prod", "final", "job")
SYSTEM_SOURCES = [("amber", "Amber topology (parm7 + rst7)")]  # a polarisable AMOEBA system: a later choice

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
    Option("dt", "Time step (dt)", "float", 0.002, "Time step in ps (0.002 with bonds to hydrogen constrained; "
           "0.004 needs hydrogen mass repartitioning in the topology).", minimum=0.0001, maximum=0.01, step=0.001,
           digits=4, unit="ps", requires=_MD),
    Option("restart", "Velocities", "radio", "auto",
           "auto: new velocities (at tempi) after a minimisation or at the start, otherwise continue the previous "
           "stage's.", choices=[("auto", "Auto"), ("new", "New"), ("continue", "Continue")], requires=_MD),
    Option("ensemble", "Ensemble", "radio", "nvt", "Constant volume or constant pressure (Monte Carlo barostat).",
           choices=[("nvt", "NVT"), ("npt", "NPT")], requires=_MD),
    Option("gamma_ln", "Friction (gamma_ln)", "float", 1.0, "Friction coefficient of the Langevin middle "
           "integrator in ps⁻¹ (Amber's gamma_ln).", minimum=0.0, maximum=100.0, step=0.5, digits=2, requires=_MD),
    Option("tempi", "Initial temperature (tempi)", "float", 0.0, "Temperature of new velocities (K); 0: the atoms "
           "start at rest.", minimum=0.0, maximum=1000.0, step=10.0, digits=1, unit="K", requires=_MD),
    Option("temp0", "Temperature (temp0)", "float", 300.0, "Thermostat temperature (K).", minimum=0.0,
           maximum=1000.0, step=1.0, digits=1, unit="K", requires=_MD),
    Option("ramp", "Ramp the temperature", "bool", False,
           "Raise the thermostat's temperature linearly from tempi to temp0 (every 100 steps) instead of setting "
           "temp0 at once.", requires=_MD),
    Option("ramp_steps", "Ramp length (steps)", "int", 20000, "Steps over which the temperature rises; the rest of "
           "the stage runs at temp0.", minimum=1, maximum=10_000_000_000, requires={"kind": "md", "ramp": True}),
    Option("pres0", "Pressure (pres0)", "float", 1.0, "Reference pressure (bar).", minimum=0.0, maximum=10000.0,
           step=0.1, digits=2, unit="bar", requires={"kind": "md", "ensemble": "npt"}),
    Option("mcbarint", "Volume moves every (mcbarint)", "int", 25, "Steps between Monte Carlo volume moves "
           "(OpenMM's default 25; Amber's mcbarint defaults to 100).", minimum=1, maximum=100000, requires={"kind": "md", "ensemble": "npt"}),
    Option("ntp", "Pressure scaling (ntp)", "radio", "1", "Isotropic (MonteCarloBarostat) or anisotropic "
           "(MonteCarloAnisotropicBarostat).", choices=[("1", "Isotropic"), ("2", "Anisotropic")],
           requires={"kind": "md", "ensemble": "npt"}),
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
        name="heat", title="Heat 0 -> 300 K, helix pairs held", kind="md", nstlim=25000, dt=0.002,
        ensemble="nvt", tempi=0.0, temp0=300.0, tol=1.0e-6, distres=True)),
    ("heat-ramp", "Heating with a temperature ramp", dict(
        name="heat", title="Heat 0 -> 300 K (ramp), helix pairs held", kind="md", nstlim=25000,
        ensemble="nvt", tempi=0.0, temp0=300.0, ramp=True, ramp_steps=20000, tol=1.0e-6, distres=True)),
    ("eq", "NPT equilibration", dict(
        name="eq", title="NPT eq, light restraint", kind="md", nstlim=50000, ensemble="npt", distres=True)),
    ("eq-posres", "NPT equilibration with positional restraints", dict(
        name="eq-posres", title="NPT eq, solute restrained", kind="md", nstlim=50000, ensemble="npt", posres=True,
        posres_wt=1.0, distres=True)),
    ("eq-free", "NPT equilibration (no positional restraints)", dict(
        name="eq-free", title="Unrestrained NPT eq", kind="md", nstlim=50000, ensemble="npt", distres=True)),
    ("nvt-eq", "NVT equilibration", dict(
        name="nvt-eq", title="NVT eq", kind="md", nstlim=50000, ensemble="nvt", distres=True)),
    ("prod", "Production (NPT, helix pairs held)", dict(
        name="prod", title="Production, helix pairs held", kind="md", nstlim=150_000_000, ensemble="npt",
        distres=True, ntwx=5000, ntwr=50000, production=True)),
    ("prod-free", "Production (NPT, unrestrained)", dict(
        name="prod", title="Production", kind="md", nstlim=150_000_000, ensemble="npt", ntwx=5000, ntwr=50000,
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
            s = _helper.read_parm7(path, {"POINTERS", "BOX_DIMENSIONS"})
            ptr = s.get("POINTERS", [])
            if len(ptr) < 28:  # not a (complete) topology: nothing to say
                raise ValueError("no POINTERS")
            facts["c4"] = "LENNARD_JONES_CCOEF" in flags
            facts["atoms"] = ptr[0]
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


@register
class OpenMMMDTool(Tool):
    name = "openmm-md"
    label = "OpenMM · MD stages"
    category = "OpenMM"
    tag = "openmm-md"
    description = ("OpenMM runs the MD stages (minimisation, heating, equilibration, production) on the Amber "
                   "build's topology, read by OpenMM itself: CP, NBfix19 / 0BPh, L-RNA types and dihedrals, Mg²⁺ "
                   "pair terms, 12-6-4, four-site waters and HMR stay exactly as built.")
    inputs = [Port("topology", "Topology (parm7)", ("parm7",),
                   tooltip="The solvated topology of the Amber build (or another step's topology output)."),
              Port("coordinates", "Coordinates (rst7)", ("rst7",),
                   tooltip="The build's rst7, or the final restart of an Amber or OpenMM MD step (ASCII or NetCDF)."),
              Port("restraints", "Restraints (DISANG)", ("dist",), optional=True,
                   tooltip="Needed by stages with 'Helix distance restraints' (an 'Amber · helix restraints' step).")]
    sections = [
        Section("system", "System", [
            Option("source", "System from", "radio", "amber",
                   "Where the OpenMM system comes from. Amber topology: OpenMM's AmberPrmtopFile reads the parm7 "
                   "and the coordinates of the Amber build, so every modification MDATK applies there is kept "
                   "(fixed-charge force fields).", choices=SYSTEM_SOURCES),
            Option("cutoff", "Cutoff (cut)", "float", 10.0, "Real-space cutoff of PME and of the Lennard-Jones "
                   "terms (Å), no switching, with the long-range dispersion correction (as pmemd); 10 Å as the "
                   "Amber MD stages.", minimum=6.0, maximum=30.0, step=0.5, digits=1, unit="Å"),
            Option("ewald_tol", "Ewald error tolerance", "float", 0.0005, "OpenMM's PME accuracy (it chooses the "
                   "grid and the splitting from it; 5e-4 is its default).", minimum=1e-6, maximum=0.01, digits=6),
        ], tooltip="Where the system comes from and how its non-bonded terms are computed."),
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
                   "Tick when the starting rst7 is a restart of an earlier MD run, so the first MD stage can "
                   "continue it."),
            Option("restraint_ref", "Positional restraint reference", "radio", "previous",
                   "Coordinates positional restraints hold the atoms to (Amber's -ref).",
                   choices=[("previous", "Previous stage"), ("initial", "Starting coordinates")]),
            Option("separate_production", "Separate production script", "bool", True,
                   "Production stages go into their own script (e.g. to run them on a cluster). A stage's 'Run in "
                   "the separate script' set to Yes or No takes precedence for that stage."),
            WAITING_EXIT,
            Option("resume", "Skip finished stages", "bool", True,
                   "When the script is run again, finished stage runs are skipped and an interrupted one continues "
                   "from its last checkpoint (trajectory frames after it are written again)."),
            Option("energy_check", "Single-point energy check first", "bool", True,
                   "Before the first stage, OpenMM's energy terms of the starting coordinates (bonds, angles, "
                   "dihedrals, van der Waals incl. the NBfix / Mg²⁺ pairs, electrostatics) are logged and, where "
                   "sander is found, compared with sander's for the same topology: a mismatch stops the step."),
            Option("sander", "sander program", "text", "sander", "AmberTools sander for the comparison.",
                   requires={"energy_check": True}),
            Option("require_sander", "Stop without sander", "bool", False,
                   "Without sander the check logs OpenMM's energies only; tick to make the comparison a must.",
                   requires={"energy_check": True}),
        ], tooltip="Which OpenMM platform runs the stages and how."),
        Section("stages", "Stages", STAGE_OPTIONS, repeat=True, item_label="name", templates=_STAGE_TEMPLATES,
                default_items=("min1", "min2", "heat", "eq", "eq-free", "prod"),
                tooltip="Stages run in order; each starts from the previous stage's final state."),
        Section("final", "Final structure", [
            Option("dry_pdb", "Dry PDB before production", "bool", True,
                   "The helper strips the strip mask from the last coordinates of the main script (before the "
                   "production script) and writes a PDB - for a visual check of the equilibrated structure."),
            Option("strip_mask", "Strip mask", "text", DEFAULT_STRIP, "Amber mask of the atoms left out of the dry "
                   "PDB."),
            Option("dry_traj", "Dry, imaged production trajectory", "bool", False,
                   "cpptraj autoimage + strip of the production trajectories (DCD) and the matching dry topology, "
                   "concatenated into dry-prod.nc; made by the main script once the production has finished (it "
                   "needs cpptraj where the main script runs)."),
            Option("dry_mask", "Strip mask (trajectory)", "text", DEFAULT_STRIP,
                   "cpptraj mask removed from the dry production trajectory."),
        ]),
        env_section("module load OpenMM/8.2.0-foss-2023a-CUDA-12.1.1   or   conda activate openmm",
                    [SEPARATE_CONDA]),
        CLUSTER_SECTION,
    ]

    # ----------------------------------------------------------- helpers shared with amber-md
    stage_tag = staticmethod(AmberMDTool.stage_tag)
    _choice = staticmethod(AmberMDTool._choice)
    dry_label = staticmethod(AmberMDTool.dry_label)  # (no per-stage dry labels here: always "")
    roles = AmberMDTool.roles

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

    def topology_data(self, ctx) -> Dict[str, Any]:
        """The topology's port data, completed from the file when it exists (a topology chosen as a file)."""
        data = dict(ctx.data("topology"))
        path = ctx.existing("topology")
        if path:
            for key, value in parm7_facts(path).items():
                data.setdefault(key, value)
        return data

    def _segments(self, s, ctx) -> List[Dict[str, Any]]:
        """The stages expanded into runs (segments), with their files."""
        runs = []
        for k, st in enumerate(s["stages"]):
            tag = self.stage_tag(st, k)
            nseg = st["segments"] if st["kind"] == "md" else 1
            for seg in range(1, nseg + 1):
                rtag = f"{tag}-{seg:03d}" if nseg > 1 else tag
                runs.append({"stage": st, "index": k, "seg": seg, "nseg": nseg, "tag": tag, "rtag": rtag,
                             "out": ctx.name(rtag, "out"), "rst": ctx.name(rtag, "rst7"),
                             "xml": ctx.name(rtag, "xml"), "chk": ctx.name(rtag, "chk"),
                             "dcd": ctx.name(rtag, "dcd") if st["kind"] == "md" and st["ntwx"] > 0 else ""})
        return runs

    def _restart_modes(self, s, ctx) -> List[str]:
        """'new' or 'continue' for every stage ('' for minimisations), as amber-md's (irest, ntx)."""
        has_vel = bool(ctx.data("coordinates").get("velocities", s["input_velocities"]))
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

    def _solute_mask(self, ctx) -> str:
        nres = ctx.data("topology").get("solute_residues")
        return f":1-{nres}" if nres else SOLVENT_MASK

    def posres_mask(self, st, ctx) -> str:
        return (st.get("posres_mask") or "").strip() or self._solute_mask(ctx)

    # ----------------------------------------------------------- ports
    def output_ports(self, s):
        roles = self.roles(s)
        ports = [Port("topology", "Topology (parm7)", ("parm7",)),
                 Port("restart", "Final restart (rst7)", ("rst7",),
                      tooltip="Coordinates, velocities (after an MD stage) and box of the last stage, as an ASCII "
                              "Amber restart: for another OpenMM or Amber MD step"),
                 Port("pdb", "Final structure (PDB)", ("pdb",), tooltip="Every atom of the last stage's final frame")]
        if roles.exported:
            ports.append(Port("trajectory", "Trajectory (DCD)", ("dcd",), multiple=True))
        if s.get("dry_pdb") and roles.main:
            ports.append(Port("dry_pdb", "Dry final PDB", ("pdb",)))
        if DRY_PROD in roles.dry:
            ports.append(Port("dry_topology", "Dry topology", ("parm7",)))
            ports.append(Port("dry_trajectory", "Dry trajectory", ("nc",)))
        return ports

    def output_values(self, s, ctx):
        runs = self._segments(s, ctx)
        out: Dict[str, PortValue] = {}
        top = ctx.value("topology")
        if top is not None and top.paths:
            out["topology"] = PortValue(list(top.paths), "parm7", dict(top.data))
        if runs:
            last = runs[-1]["stage"]
            data = {"velocities": last["kind"] == "md", "box": True}
            if last["kind"] == "md":
                data["temp0"] = last["temp0"]
            out["restart"] = PortValue([ctx.own(runs[-1]["rtag"], "rst7")], "rst7", data)
            out["pdb"] = PortValue([ctx.own("final", "pdb")], "pdb", {"box": True})
        roles = self.roles(s)
        tags = [self.stage_tag(st, k) for k, st in enumerate(s["stages"])]
        if roles.exported:
            out["trajectory"] = PortValue([ctx.from_own(r["dcd"]) for r in runs if r["index"] in roles.exported],
                                          "dcd", {"stages": [tags[k] for k in roles.exported]})
        if s["dry_pdb"] and roles.main:
            out["dry_pdb"] = PortValue([ctx.own("dry", "pdb")], "pdb")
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
        out += self._system_checks(s, ctx)
        needs = [k for k, st in enumerate(stages) if st["distres"]]
        if needs and not ctx.has("restraints"):
            out.append(Issue("error", f"stages {', '.join(tags[k] for k in needs)} use helix distance restraints but "
                                      "no DISANG file is connected or chosen (an 'Amber · helix restraints' step "
                                      "writes one)", tuple(f"stages.{k}.distres" for k in needs) + ("input:restraints",)))
        out += self._stage_checks(s, ctx, tags)
        out += self._mask_checks(s, ctx, tags)
        out += self._engine_checks(s, ctx)
        return out

    def _system_checks(self, s, ctx) -> List[Issue]:
        out: List[Issue] = []
        top = self.topology_data(ctx)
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
        crd = ctx.data("coordinates")
        prev_temp = crd.get("temp0") if crd.get("velocities", s["input_velocities"]) else None
        prev_name = "the input restart"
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
            if st["restart"] == "continue" and prev_kind is None and not crd.get("velocities", s["input_velocities"]):
                out.append(Issue("error", f"{label}: the starting coordinates have no velocities to continue (tick "
                                          "'Input coordinates have velocities' or use New)",
                                 (key + "restart", "input_velocities")))
            if st["dt"] > 0.001 and not st["shake"]:
                out.append(Issue("error", f"{label}: dt > 0.001 ps needs the bonds to hydrogen constrained",
                                 (key + "dt", key + "shake")))
            if st["dt"] > 0.0025 and not top.get("hmr"):
                lvl = "warning" if top.get("hmr") is None else "error"
                out.append(Issue(lvl, f"{label}: dt = {st['dt']:g} ps needs hydrogen mass repartitioning in the "
                                      "topology" + (" (the script stops if the topology has none)" if lvl == "warning"
                                                    else ""), (key + "dt",)))
            if st["dt"] > 0.0045:
                out.append(Issue("error", f"{label}: dt above 0.004 ps is unstable", (key + "dt",)))
            if st["gamma_ln"] <= 0:
                out.append(Issue("error", f"{label}: the Langevin integrator needs a friction above 0",
                                 (key + "gamma_ln",)))
            if st["ensemble"] == "npt" and mode == "new" and st["tempi"] < 50:
                out.append(Issue("warning", f"{label}: heating from {st['tempi']:g} K at constant pressure can "
                                            "collapse the box; heat in NVT first", (key + "ensemble",)))
            if st["ensemble"] == "npt" and st["ntp"] == "2" and (top.get("box_shape") == "oct" or top.get("octahedral")):
                out.append(Issue("warning", f"{label}: anisotropic pressure scaling deforms a truncated octahedron "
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
        when it exists."""
        out: List[Issue] = []
        path = ctx.existing("topology") if not getattr(ctx, "preview", False) else ""
        mtop = None
        if path:
            try:
                mtop = _helper.MaskTopology.from_parm7(path)
            except (OSError, ValueError, IndexError, _helper.RunError) as exc:
                out.append(Issue("error", f"cannot read the topology: {exc}", ("input:topology",)))
        masks = [(f"stages.{k}.posres_mask", f"stage {tags[k]}: restraint mask", self.posres_mask(st, ctx), True)
                 for k, st in enumerate(s["stages"]) if st["posres"]]
        if s["dry_pdb"] and self.roles(s).main:
            masks.append(("strip_mask", "strip mask", s["strip_mask"], False))
        for key, what, mask, needs_atoms in masks:
            problem = _helper.mask_problem(mask)
            if problem:
                out.append(Issue("error", f"{what}: {problem}", (key,)))
                continue
            if mtop is not None:
                try:
                    n = len(_helper.mask_select(mask, mtop))
                except _helper.RunError as exc:
                    out.append(Issue("error", f"{what}: {exc}", (key,)))
                    continue
                if needs_atoms and not n:
                    out.append(Issue("error", f"{what} {mask} selects no atom of the topology", (key,)))
                elif needs_atoms:
                    out.append(Issue("info", f"{what} {mask}: {n} atoms", (key,)))
        if s["dry_traj"] and DRY_PROD in self.roles(s).dry and not s["dry_mask"].strip():
            out.append(Issue("error", "the dry trajectory needs a strip mask", ("dry_mask",)))
        return out

    def _engine_checks(self, s, ctx) -> List[Issue]:
        out: List[Issue] = []
        stages = s["stages"]
        if s["platform"] == "Reference":
            out.append(Issue("warning", "the Reference platform is meant for tests: it is far too slow for MD of a "
                                        "solvated system", ("platform",)))
        elif s["platform"] == "CPU" and any(st["kind"] == "md" and st["nstlim"] * st["dt"] * st["segments"] > 10_000
                                            for st in stages):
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
        if not s["energy_check"]:
            out.append(Issue("info", "no energy check: nothing compares OpenMM's energies of this topology with "
                                     "sander's before the stages run", ("energy_check",)))
        if not (s.get("conda_env", "").strip() or s.get("env_setup", "").strip() or s.get("env_file", "").strip()):
            out.append(Issue("info", f"no environment setup: {s['python'].strip() or 'python3'} must import OpenMM "
                                     "when the script runs (the script checks it first)", ("env_setup",)))
        if s["dry_traj"] and DRY_PROD in self.roles(s).dry:
            out.append(Issue("info", "the dry production trajectory is made with cpptraj by the main script once "
                                     "production has finished: cpptraj must be found where it runs", ("dry_traj",)))
        return out

    def describe(self, s):
        names = [self.stage_tag(st, k) for k, st in enumerate(s.get("stages", []))]
        return f"OpenMM {s.get('platform')}: " + " → ".join(names)

    # ----------------------------------------------------------- resources, programs, cluster
    def resources(self, s):
        out = ["openmm"]
        if s.get("energy_check"):
            out.append("ambertools")
        roles = self.roles(s)
        if s.get("dry_traj") and DRY_PROD in roles.dry:
            out.append("cpptraj")
        return out

    def programs(self, s):
        python = (s.get("python") or "python3").strip().split()[0]
        out = [(python, r'(^|[\s;(&|])"?\$PYTHON"?\s')]
        if s.get("energy_check") and s.get("require_sander"):
            sander = (s.get("sander") or "sander").strip().split()[0]
            out.append((sander, r'(^|[\s;(&|])"?\$SANDER"?\s+-O\b'))
        if s.get("dry_traj"):
            out.append(("cpptraj", r"(^|[\s;(&|])cpptraj\b"))
        return out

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

    def cluster_work(self, s, separate_only: bool):
        """What a cluster job of the step runs, for its wall time: the MD stages as (ns, time step in ps), the
        number of minimisations and the engine whose earlier speeds apply; None on a CPU platform."""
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
            dt = float(st.get("dt") or 0.002)
            md.append((st.get("nstlim", 0) * max(1, int(st.get("segments") or 1)) * dt / 1000.0, dt))
        return md, minimisations, "openmm"

    def cluster_outputs(self, s, ctx) -> List[str]:
        """The logs of the MD runs of the separate script: in a cluster job they ran on the cluster, and their
        speeds are learnt for its profile."""
        separate = self.roles(s).separate
        return [r["out"] for r in self._segments(s, ctx) if separate[r["index"]] and r["stage"]["kind"] == "md"]

    def finish_marks(self, s, ctx):
        return [(ctx.own(r["rtag"], "out"), FINISHED_PATTERN) for r in self._segments(s, ctx)]

    # ----------------------------------------------------------- files
    def helper_settings(self, s, ctx) -> Dict[str, Any]:
        """What the run helper reads: the system, the engine and every stage run."""
        runs = self._segments(s, ctx)
        modes = self._restart_modes(s, ctx)
        crd = ctx.inp("coordinates")
        cfg: Dict[str, Any] = {
            "version": f"{PROJECT_ABBREV} {__version__}", "source": s["source"],
            "topology": ctx.inp("topology"), "coordinates": crd, "disang": ctx.inp("restraints"),
            "platform": s["platform"], "precision": s["precision"],
            "device_index": ",".join(gpu_ids(s["device_index"])) if s["platform"] in GPU_PLATFORMS else "",
            "threads": int(s["threads"]) if s["platform"] == "CPU" else 0, "cutoff": s["cutoff"],
            "ewald_tol": s["ewald_tol"], "resume": bool(s["resume"]), "strip_mask": s["strip_mask"].strip(),
            "energy": {"json": ctx.name("energy", "json")}, "runs": []}
        prev = ""
        for r in runs:
            st = r["stage"]
            md = st["kind"] == "md"
            first_seg = r["seg"] == 1
            velocities = (modes[r["index"]] if first_seg else "continue") if md else ""
            ramp = bool(md and st["ramp"] and first_seg)
            source = prev or crd
            cfg["runs"].append({
                "tag": r["rtag"], "title": st["title"] or st["name"] or r["rtag"], "kind": st["kind"],
                "input": source, "ref": crd if s["restraint_ref"] == "initial" else source,
                "out": r["out"], "rst7": r["rst"], "state": r["xml"], "chk": r["chk"], "dcd": r["dcd"],
                "pdb": ctx.name("final", "pdb") if r is runs[-1] else "",
                "steps": st["nstlim"] if md else 0, "dt": st["dt"] if md else 0.0,
                "constraints": bool(md and st["shake"]), "velocities": velocities, "tempi": st["tempi"],
                "temp0": st["temp0"], "ramp": ramp, "ramp_steps": st["ramp_steps"] if ramp else 0,
                "gamma_ln": st["gamma_ln"], "ensemble": st["ensemble"] if md else "", "pres0": st["pres0"],
                "mcbarint": st["mcbarint"], "ntp": st["ntp"], "tol": st["tol"] if md and st["shake"] else None,
                "seed": st["ig"], "posres": bool(st["posres"]), "posres_mask": self.posres_mask(st, ctx),
                "posres_wt": st["posres_wt"], "distres": bool(st["distres"]), "ntpr": st["ntpr"],
                "ntwx": st["ntwx"] if md else 0, "ntwr": st["ntwr"] if md else 0, "iwrap": bool(st["iwrap"]),
                "maxcyc": st["maxcyc"], "min_tol": st["min_tol"]})
            prev = r["xml"]
        return cfg

    def _energy_mdin(self, s) -> str:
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
        files.append(GeneratedFile(helper, embed(
            _helper, {"SETTINGS": self.helper_settings(s, ctx)}, "main(sys.argv[1:], SETTINGS)",
            f"OpenMM MD stages on an Amber topology - written by {PROJECT_ABBREV} {__version__}.\n\n"
            "Usage: python3 THIS_SCRIPT run TAG | energy | compare SANDER.mdout | pdb COORDS OUT.pdb | "
            "drypdb COORDS OUT.pdb | mask MASK"), "helper", "runs the stages with OpenMM (needs Python with OpenMM)"))
        if s["energy_check"]:
            files.append(GeneratedFile(n("energy", "mdin"), self._energy_mdin(s), "input",
                                       "sander single point for the energy check"))
        runs = self._segments(s, ctx)
        roles = self.roles(s)
        sep = roles.separate
        prod_split = roles.split
        top = ctx.inp("topology")
        crd = ctx.inp("coordinates")
        python = s["python"].strip() or "python3"
        platform = s["platform"]

        def preamble(title, script, separate=False):
            lines = script_header(title, ctx, s, script, [
                f"OpenMM on the Amber topology; platform {platform}"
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
                       f'{r["out"]}" >&2; exit 1; }}', require_file(r["rst"], f"OpenMM ({r['rtag']})"), ""]
        if prod_split:
            main += skip_when_done(before, what)
            if after:
                main += waiting + after
                waiting = []
        main_runs = [r for r in runs if not (prod_split and sep[r["index"]])]
        if main_runs and s["dry_pdb"]:
            dry = n("dry", "pdb")
            main += [f"# A dry PDB of {main_runs[-1]['rtag']} (without {s['strip_mask'].strip()}) for visual checks",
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
