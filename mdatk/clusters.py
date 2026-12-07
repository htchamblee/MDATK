"""Cluster profiles: the per-user description of a batch cluster that the steps' cluster job scripts use
(mdatk.workflows.cluster), kept outside project files in ``<config>/mdatk/clusters.toml`` so that every project on
this computer uses them.

A profile holds the job header (the scheduler's directives and what every job runs first), the module lines of each
program family (MODULES: a job loads only those of the programs its step runs), the GPU the jobs ask for, the
cluster's queues (the lines that choose one and its wall-time limit), a cushion and the speeds of earlier runs: GPU,
atoms, time step and seconds/ns read from finished pmemd ``.out`` files, from the ``.out`` logs of the OpenMM step's
GPU runs and from NAMD's logs of GPU runs (:func:`learn`; each speed records its engine, as a GPU runs pmemd.cuda,
OpenMM and NAMD at different speeds). A job's wall time (:func:`estimate`) is the ns of the stages it runs times the
seconds/ns of the nearest earlier runs of its engine on that GPU, scaled to the system's atoms and time step, plus a
few minutes, plus the cushion; the job goes into the shortest queue whose limit holds it.
"""

from __future__ import annotations

import dataclasses
import datetime as _dt
import math
import os
import re
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from . import PROJECT_ABBREV, PROJECT_TITLE, tomlio

CUSHION_RANGE = (1.0, 20.0)  # percent
MAX_BENCHMARKS = 400  # per profile: the newest are kept
OVERHEAD_MIN = 5.0  # minutes per job (start-up, the main script's checks, the dry copies)
PER_MIN_STAGE = 2.0  # minutes per energy minimisation the job runs
ROUND_MIN = 5  # wall times are rounded up to this many minutes
NEAREST = 3  # earlier runs that set a speed (the nearest in size)


@dataclass
class Queue:
    name: str = "gpu"
    max_hours: float = 48.0
    directives: str = ""  # the lines that choose it, e.g. #SBATCH --partition=gpu


# the MD engines whose speeds are learnt: pmemd.cuda, OpenMM on a GPU with a fixed-charge (Amber) system, and OpenMM
# with AMOEBA (polarisable: an order of magnitude slower on the same GPU); each in implicit solvent apart (the Amber
# topology in generalized Born, AMOEBA in generalized Kirkwood: no water, every pair, speeds of their own)
ENGINES = ("pmemd", "openmm", "openmm-amoeba", "namd", "openmm-gb", "openmm-amoeba-gk")
ENGINE_LABELS = {"openmm": "OpenMM", "openmm-amoeba": "OpenMM AMOEBA", "namd": "NAMD", "openmm-gb": "OpenMM GB",
                 "openmm-amoeba-gk": "OpenMM AMOEBA GK"}


@dataclass
class Benchmark:
    gpu: str  # as pmemd / OpenMM name the device, e.g. NVIDIA A100-PCIE-40GB
    atoms: int
    dt: float  # ps
    s_per_ns: float
    when: str = ""  # date of the .out file
    source: str = ""  # its path
    engine: str = "pmemd"  # which program ran (ENGINES): a GPU runs pmemd.cuda and OpenMM at different speeds


@dataclass
class ClusterProfile:
    name: str
    header: str = ""  # directives and module loads, without the wall time and the queue
    gpu: str = ""  # the GPU the jobs ask for, as part of pmemd's device name (e.g. A100); "": any
    queues: List[Queue] = field(default_factory=lambda: [Queue()])
    cushion: float = 10.0  # percent added to the estimate
    time_directive: str = ""  # "": from the scheduler ({time} HH:MM:SS, {hhmm} HH:MM, {minutes})
    submit: str = ""  # "": from the scheduler ({name}, {file})
    benchmarks: List[Benchmark] = field(default_factory=list)
    # the commands that set up each program family, run in the jobs of the steps that use it only (MODULES)
    module_amber: str = ""
    module_openmm: str = ""
    module_gromacs: str = ""
    module_namd: str = ""

    def module_lines(self, key: str) -> List[str]:
        """The setup commands of the program family ``key`` (MODULES), one per line (';'-separated or on lines of
        their own in the file)."""
        text = getattr(self, f"module_{key}", "") or ""
        return [ln.strip() for part in str(text).splitlines() for ln in part.split(";") if ln.strip()]

    def speeds(self, engine: str = "") -> List[Benchmark]:
        """The earlier runs on the profile's GPU (``engine``: of that engine only)."""
        want = self.gpu.strip().lower()
        return [b for b in self.benchmarks if (not want or want in b.gpu.lower()) and (not engine or b.engine == engine)]


# the program families a profile sets up for the steps that use them: (key, label, what the steps run)
MODULES: Sequence[Tuple[str, str, str]] = (
    ("amber", "Amber / AmberTools", "pmemd, sander, cpptraj, ParmEd"),
    ("openmm", "OpenMM", "the OpenMM step's helper"),
    ("gromacs", "GROMACS", "gmx"),
    ("namd", "NAMD", "namd3 / namd2"),
)
MODULE_LABELS = {key: label for key, label, _what in MODULES}
_MODULE_LOAD = re.compile(r"^\s*(module|ml)\s+(load|add|swap)\b|^\s*ml\s+[A-Za-z]", re.I)


def header_module_lines(header: str) -> List[str]:
    """The lines of a job header that load modules (run in every job of the profile)."""
    return [ln.strip() for ln in (header or "").splitlines() if _MODULE_LOAD.match(ln)]


# ---------------------------------------------------------------------------- storage
def profiles_path() -> str:
    root = os.environ.get("XDG_CONFIG_HOME") or os.path.join(os.path.expanduser("~"), ".config")
    return os.path.join(root, PROJECT_ABBREV.lower(), "clusters.toml")


def _from_dict(d: Dict[str, Any]) -> ClusterProfile:
    def pick(cls, data):
        names = {f.name for f in dataclasses.fields(cls)}
        return {k: v for k, v in data.items() if k in names}
    def rows(key):  # a file edited by hand may hold anything
        value = d.get(key, [])
        return [x for x in value if isinstance(x, dict)] if isinstance(value, list) else []

    p = ClusterProfile(**{k: v for k, v in pick(ClusterProfile, d).items() if k not in ("queues", "benchmarks")})
    for f in dataclasses.fields(ClusterProfile):
        if f.type == "str":
            setattr(p, f.name, str(getattr(p, f.name)))
    p.queues = [_queue(pick(Queue, q)) for q in rows("queues")] or [Queue()]
    p.benchmarks = [b for b in (_benchmark(pick(Benchmark, b)) for b in rows("benchmarks")) if b is not None]
    p.cushion = clamp_cushion(p.cushion)
    return p


def _positive(value: Any) -> Optional[float]:
    """``value`` as a finite number above zero, else None."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if not isinstance(value, bool) and math.isfinite(v) and v > 0 else None


def _queue(data: Dict[str, Any]) -> Queue:
    """A queue as read: a limit that is no number above zero is the default one (the estimate divides by it)."""
    q = Queue(**data)
    q.name, q.directives = str(q.name), str(q.directives)
    q.max_hours = _positive(q.max_hours) or Queue().max_hours
    return q


def _benchmark(data: Dict[str, Any]) -> Optional[Benchmark]:
    """A run speed as read; None for one without usable numbers (the estimate scales by them)."""
    atoms, dt, s_per_ns = (_positive(data.get(k)) for k in ("atoms", "dt", "s_per_ns"))
    if "gpu" not in data or not (atoms and dt and s_per_ns) or atoms < 1:
        return None
    engine = str(data.get("engine") or "pmemd")  # speeds learnt before the OpenMM step: pmemd.cuda runs
    return Benchmark(str(data["gpu"]), int(atoms), dt, s_per_ns, str(data.get("when", "")),
                     str(data.get("source", "")), engine if engine in ENGINES else "pmemd")


def load_profiles(path: str = "") -> List[ClusterProfile]:
    try:
        data = tomlio.load(path or profiles_path())
    except (OSError, ValueError):  # ValueError: not TOML, or not UTF-8 text
        return []
    listed = data.get("profile", [])
    if not isinstance(listed, list):  # [profile] written for [[profile]]
        return []
    return [_from_dict(d) for d in listed if isinstance(d, dict) and d.get("name")]


def save_profiles(profiles: Sequence[ClusterProfile], path: str = "") -> None:
    target = path or profiles_path()
    os.makedirs(os.path.dirname(target), exist_ok=True)
    data = {"profile": [dataclasses.asdict(p) for p in profiles]}
    text = tomlio.dumps(data, lambda p, s: None, [
        f"{PROJECT_TITLE} cluster profiles (RNAdo: menu > Cluster profiles…). A step's Cluster job section names",
        "one; its job script takes the header, a queue and a wall time estimated from the speeds below."])
    tmp = target + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(text)
    os.replace(tmp, target)


def find(name: str, profiles: Optional[Sequence[ClusterProfile]] = None) -> Optional[ClusterProfile]:
    name = (name or "").strip()
    for p in (load_profiles() if profiles is None else profiles):
        if p.name == name:
            return p
    return None


def clamp_cushion(value: Any) -> float:
    try:
        v = float(value)
    except (TypeError, ValueError):
        v = 10.0
    if math.isnan(v):  # 'nan' is a TOML number
        v = 10.0
    return min(max(v, CUSHION_RANGE[0]), CUSHION_RANGE[1])


# ---------------------------------------------------------------------------- speeds from pmemd output
_GPU = re.compile(r"CUDA Device Name:\s*(.+)")
_NATOM = re.compile(r"NATOM\s*=\s*(\d+)")
_DT = re.compile(r"\bdt\s*=\s*([0-9.]+(?:[eE][-+]?\d+)?)")
# the time step as pmemd reports it under 'Molecular dynamics:' ("t = 0.00000, dt = 0.00400, vlimit = ..."), not
# as the echoed input file has it: its title line may say 'dt=4fs', its namelist 'dt=2.0d-3'
_DT_RUN = re.compile(r"^\s*t\s*=\s*[-+0-9.]+\s*,\s*dt\s*=\s*([0-9.]+)", re.M)
_ALL =re.compile(r"Average timings for all steps:.*?seconds/ns\s*=\s*([0-9.]+)", re.S)


# the log of a stage run of the OpenMM step (mdatk/workflows/scripts/openmm_md.py writes these lines)
_OPENMM = "MDATK-OpenMM"
_OPENMM_FINISHED = "MDATK-OpenMM: run finished"
_OMM_PLATFORM = re.compile(r"^MDATK-OpenMM platform:\s*(\S+)", re.M)
_OMM_DEVICE = re.compile(r"^MDATK-OpenMM device:\s*(.+?)\s*$", re.M)
_OMM_ATOMS = re.compile(r"^MDATK-OpenMM atoms:\s*(\d+)", re.M)
_OMM_DT = re.compile(r"^MDATK-OpenMM dt_ps:\s*([0-9.]+(?:[eE][-+]?\d+)?)", re.M)
_OMM_SPEED = re.compile(r"^MDATK-OpenMM speed:.*?=\s*([0-9.]+(?:[eE][-+]?\d+)?)\s*s/ns", re.M)
_OMM_AMOEBA = re.compile(r"^MDATK-OpenMM system: AMOEBA", re.M)
_OMM_GK = re.compile(r"^MDATK-OpenMM system: AMOEBA\b.*generalized Kirkwood", re.M)
_OMM_GB = re.compile(r"^MDATK-OpenMM system: .*generalized Born", re.M)
OPENMM_GPU_PLATFORMS = ("CUDA", "OpenCL", "HIP")


def openmm_engine(text: str) -> str:
    """The engine of an OpenMM step's run by the system its log names: 'openmm-amoeba-gk' (AMOEBA in generalized
    Kirkwood implicit solvent), 'openmm-amoeba', 'openmm-gb' (the Amber topology in generalized Born implicit
    solvent), else 'openmm' (logs written before 0.1.4 name no system for the Amber topology)."""
    if _OMM_GK.search(text):
        return "openmm-amoeba-gk"
    if _OMM_AMOEBA.search(text):
        return "openmm-amoeba"
    return "openmm-gb" if _OMM_GB.search(text) else "openmm"


def parse_openmm_log(text: str, path: str) -> Optional[Benchmark]:
    """The speed of a finished MD run of the OpenMM step on a GPU platform (its log); None for anything else (a
    minimisation, a CPU run, a run that has not finished).  A run continued from a checkpoint logs the speed of
    each part: the last one counts.  The engine is the system's (openmm_engine): an AMOEBA system (its log says
    'system: AMOEBA') is 'openmm-amoeba', in generalized Kirkwood 'openmm-amoeba-gk', the Amber topology in
    generalized Born 'openmm-gb'."""
    if _OPENMM_FINISHED not in text:
        return None
    platform, device, atoms, dt, speeds = (_OMM_PLATFORM.search(text), _OMM_DEVICE.search(text),
                                           _OMM_ATOMS.search(text), _OMM_DT.search(text), _OMM_SPEED.findall(text))
    if not (platform and device and atoms and dt and speeds) or platform.group(1) not in OPENMM_GPU_PLATFORMS:
        return None
    try:
        bench = Benchmark(device.group(1), int(atoms.group(1)), float(dt.group(1)), float(speeds[-1]),
                          _dt.date.fromtimestamp(os.path.getmtime(path)).isoformat(), os.path.abspath(path),
                          openmm_engine(text))
    except (ValueError, OSError):
        return None
    return bench if bench.s_per_ns > 0 and bench.atoms > 0 and bench.dt > 0 else None


# the log of a NAMD run (NAMD 2.14 / 3.0 write these lines; the step's runs are NAMD MDFF on the Amber topology)
_NAMD = re.compile(r"^Info: NAMD \d", re.M)
_NAMD_GPU = re.compile(r"binding to CUDA device \d+ on [^:]*:\s*'([^']+)'")
_NAMD_ATOMS = re.compile(r"^Info:\s+(\d+)\s+ATOMS\s*$", re.M)
_NAMD_DT = re.compile(r"^Info:\s+TIMESTEP\s+([0-9.]+(?:[eE][-+]?\d+)?)", re.M)
_NAMD_RUN = re.compile(r"^TCL: Running for (\d+) steps", re.M)
_NAMD_BENCH = re.compile(r"^Info: Benchmark time:.*?([0-9.]+(?:[eE][-+]?\d+)?)\s+days/ns", re.M)
_NAMD_WALL = re.compile(r"^WallClock:\s*([0-9.]+)", re.M)


def parse_namd_log(text: str, path: str) -> Optional[Benchmark]:
    """The speed of a finished NAMD MD run on a GPU (its log): the last 'Benchmark time' (days/ns, NAMD's own
    measure after load balancing), else the wall clock over the ns run; None for anything else (a minimisation, a
    CPU-only run, a run that has not finished).  Engine 'namd'."""
    gpu, atoms, dt, runs, wall = (_NAMD_GPU.search(text), _NAMD_ATOMS.search(text), _NAMD_DT.search(text),
                                  _NAMD_RUN.findall(text), _NAMD_WALL.findall(text))
    if not (gpu and atoms and dt and runs and wall):
        return None
    try:
        dt_ps = float(dt.group(1)) / 1000.0
        bench = _NAMD_BENCH.findall(text)
        if bench:
            s_per_ns = float(bench[-1]) * 86400.0
        else:
            ns = sum(int(n) for n in runs) * dt_ps / 1000.0
            s_per_ns = float(wall[-1]) / ns if ns > 0 else 0.0
        result = Benchmark(gpu.group(1).strip(), int(atoms.group(1)), dt_ps, s_per_ns,
                           _dt.date.fromtimestamp(os.path.getmtime(path)).isoformat(), os.path.abspath(path), "namd")
    except (ValueError, OSError):
        return None
    return result if result.s_per_ns > 0 and result.atoms > 0 and result.dt > 0 else None


def parse_out(path: str) -> Optional[Benchmark]:
    """The speed of a finished pmemd.cuda MD run (its .out file), or of an MD run of the OpenMM step on a GPU (its
    .out log, :func:`parse_openmm_log`); None for anything else (a minimisation, a CPU run, a run that has not
    finished)."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    except OSError:
        return None
    if text.startswith(_OPENMM):
        return parse_openmm_log(text, path)
    if _NAMD.search(text[:20000]):
        return parse_namd_log(text, path)
    gpu, natom, timing = _GPU.search(text), _NATOM.search(text), _ALL.findall(text)
    if not (gpu and natom and timing):
        return None
    dt = _DT_RUN.search(text) or _DT.search(text)
    try:
        s_per_ns = float(timing[-1])
        bench = Benchmark(gpu.group(1).strip(), int(natom.group(1)), float(dt.group(1)) if dt else 0.002, s_per_ns,
                          _dt.date.fromtimestamp(os.path.getmtime(path)).isoformat(), os.path.abspath(path))
    except (ValueError, OSError):
        return None
    return bench if bench.s_per_ns > 0 and bench.atoms > 0 and bench.dt > 0 else None


def out_files(paths: Iterable[str]) -> List[str]:
    found = []
    for p in paths:
        if os.path.isfile(p):
            found.append(p)
        elif os.path.isdir(p):
            for root, dirs, files in os.walk(p):
                dirs[:] = [d for d in dirs if d != "superseded"]
                # .out: pmemd and the OpenMM step; .log: NAMD (the others are read and left out)
                found += [os.path.join(root, f) for f in sorted(files) if f.endswith((".out", ".log"))]
    return found


def learn(profile: ClusterProfile, paths: Iterable[str]) -> List[Benchmark]:
    """Adds the speeds of the finished pmemd.cuda runs, OpenMM GPU runs and NAMD GPU runs in ``paths`` (.out / .log
    files, or folders searched for them) to the profile (a file read before is replaced); returns the new ones -
    not those it already had, unchanged. Not saved: :func:`save_profiles`."""
    added = []
    for path in out_files(paths):
        bench = parse_out(path)
        if bench is None:
            continue
        known = any(b == bench for b in profile.benchmarks)
        profile.benchmarks = [b for b in profile.benchmarks if b.source != bench.source]
        profile.benchmarks.append(bench)
        if not known:
            added.append(bench)
    profile.benchmarks = profile.benchmarks[-MAX_BENCHMARKS:]
    return added


# ---------------------------------------------------------------------------- wall time
@dataclass
class Estimate:
    seconds: float  # the wall time asked for (cushion included, rounded up)
    queue: Queue
    jobs: int  # > 1: longer than the longest queue - that many jobs one after the other
    basis: str  # how it was worked out, for the job file and the planner


def speed(profile: ClusterProfile, atoms: int, dt: float, engine: str = "pmemd"
          ) -> Optional[Tuple[float, List[Benchmark]]]:
    """Seconds per ns of a system of ``atoms`` atoms at time step ``dt`` on the profile's GPU with ``engine``
    (pmemd.cuda or OpenMM): the median of the nearest earlier runs of that engine in size, each scaled by atoms
    and time step; None without one."""
    runs = profile.speeds(engine)
    if not runs or atoms <= 0 or dt <= 0:
        return None
    near = sorted(runs, key=lambda b: abs(math.log(atoms / b.atoms)))[:NEAREST]
    scaled = sorted(b.s_per_ns * (atoms / b.atoms) * (b.dt / dt) for b in near)
    mid = len(scaled) // 2
    value = scaled[mid] if len(scaled) % 2 else (scaled[mid - 1] + scaled[mid]) / 2
    return value, near


def queue_for(profile: ClusterProfile, seconds: float) -> Tuple[Queue, int]:
    queues = sorted(profile.queues, key=lambda q: q.max_hours)
    for q in queues:
        if seconds <= q.max_hours * 3600:
            return q, 1
    longest = queues[-1]
    return longest, max(1, math.ceil(seconds / (longest.max_hours * 3600)))


def estimate(profile: ClusterProfile, atoms: int, md: Sequence[Tuple[float, float]], minimisations: int = 0,
             engine: str = "pmemd") -> Optional[Estimate]:
    """The wall time of a job that runs MD stages ``md`` ((ns, dt in ps) each) and ``minimisations`` energy
    minimisations on a system of ``atoms`` atoms with ``engine`` (pmemd.cuda: "pmemd", OpenMM: "openmm", OpenMM
    with AMOEBA: "openmm-amoeba", in implicit solvent "openmm-gb" / "openmm-amoeba-gk"); None
    without an earlier run of that engine on the profile's GPU."""
    total_ns, md_s, used = 0.0, 0.0, []
    for ns, dt in md:
        got = speed(profile, atoms, dt, engine)
        if got is None:
            return None
        rate, near = got
        md_s += ns * rate
        total_ns += ns
        used = near
    overhead = (OVERHEAD_MIN + PER_MIN_STAGE * minimisations) * 60
    cushion = clamp_cushion(profile.cushion)
    raw = (md_s + overhead) * (1 + cushion / 100)
    seconds = math.ceil(raw / (ROUND_MIN * 60)) * ROUND_MIN * 60
    queue, jobs = queue_for(profile, seconds)
    rate = md_s / total_ns if total_ns else 0.0
    gpu = used[0].gpu if used else profile.gpu
    what = f"{ENGINE_LABELS[engine]} on " if engine in ENGINE_LABELS else ""
    basis = (f"{atoms:,} atoms, {total_ns:g} ns at {rate:.1f} s/ns ({what}{gpu}; from {len(used)} earlier run"
             f"{'s' if len(used) != 1 else ''} of {', '.join(f'{b.atoms:,}' for b in used)} atoms) "
             f"+ {overhead / 60:g} min, + {cushion:g}% = {hms(seconds)}")
    if jobs > 1:
        return Estimate(queue.max_hours * 3600, queue, jobs, basis + f": over the longest queue ({queue.name}, "
                                                                    f"{queue.max_hours:g} h): {jobs} jobs in a row")
    return Estimate(seconds, queue, 1, basis)


def _minutes(seconds: float) -> int:
    """Whole minutes, rounded up; a queue's limit in hours times 3600 may come a hair above its whole seconds
    (1.1 h: 3960.0000000000005), which must not add a minute the queue refuses."""
    return int(math.ceil(round(seconds, 3) / 60))


def hms(seconds: float) -> str:
    minutes = _minutes(seconds)
    return f"{minutes // 60}:{minutes % 60:02d}:00"


def time_line(profile: ClusterProfile, scheduler: str, seconds: float) -> str:
    """The wall-time directive: the profile's own ({time}, {hhmm}, {minutes}) or the scheduler's."""
    minutes = _minutes(seconds)
    values = {"{time}": hms(seconds), "{hhmm}": f"{minutes // 60}:{minutes % 60:02d}", "{minutes}": str(minutes)}
    template = profile.time_directive.strip() or {
        "Slurm": "#SBATCH --time={time}", "PBS / Torque": "#PBS -l walltime={time}", "LSF": "#BSUB -W {hhmm}",
        "Grid Engine": "#$ -l h_rt={time}"}.get(scheduler, "")
    for k, v in values.items():
        template = template.replace(k, v)
    return template


# a wall-time line the header already has: MDATK writes its own
TIME_LINE = re.compile(r"^\s*(#SBATCH\s+(--time[= ]|-t\s*\d)|#PBS\s+-l\s+walltime|#BSUB\s+-W\s|#\$\s+-l\s+h_rt)")


# a PBS / Grid Engine resource list: '#PBS -l nodes=1:ppn=4,walltime=12:00:00', '#$ -l h_rt=12:00:00,gpu=1'
_RESOURCE_LIST = re.compile(r"^(\s*(?:#PBS|#\$)\s+-l\s+)(\S+)\s*$")
_TIME_RESOURCE = re.compile(r"(?:walltime|h_rt)=")


def without_time(lines: Sequence[str]) -> Tuple[List[str], List[str]]:
    """(the lines without their wall time, what was left out): a wall-time line goes, and of a resource list
    that asks for more than the wall time only that entry (the nodes, GPUs ... beside it stay)."""
    keep, dropped = [], []
    for ln in lines:
        m = _RESOURCE_LIST.match(ln)
        items = m.group(2).split(",") if m else []
        times = [x for x in items if _TIME_RESOURCE.match(x)]
        if times and len(times) < len(items):
            keep.append(m.group(1) + ",".join(x for x in items if x not in times))
            dropped.append(f"{','.join(times)} (of {ln.strip()})")
        else:
            (dropped if times or TIME_LINE.match(ln) else keep).append(ln)
    return keep, dropped


def grace_example() -> ClusterProfile:
    """A starting point for a new profile (Slurm, one GPU, a 48 h queue and a longer one), with the module lines
    of TAMU HPRC's Grace (December 2026): Amber 24 (Amber/22.4-AmberTools-22.5-CUDA-11.7.0 is the older one there),
    OpenMM 8.3.1, GROMACS 2024.4 and NAMD 3.0.1 built for CUDA."""
    return ClusterProfile(
        name="New cluster",
        header="#SBATCH --nodes=1\n#SBATCH --ntasks=1\n#SBATCH --mem=8G\n#SBATCH --gres=gpu:a100:1\n"
               "#SBATCH --output={job_name}.%j\n\nmodule purge",
        gpu="A100",
        queues=[Queue("gpu", 48.0, "#SBATCH --partition=gpu"), Queue("long", 168.0, "#SBATCH --partition=long")],
        module_amber="module load GCC/13.2.0 OpenMPI/4.1.6 Amber/24-NCCL-2.20.5-CUDA-12.4.1",
        module_openmm="module load GCC/13.2.0 OpenMPI/4.1.6 OpenMM/8.3.1-CUDA-12.2.0",
        module_gromacs="module load GROMACS/2024.4-CUDA-12.4.1",
        module_namd="module load NAMD/3.0.1-muliticore-CUDA")


def atoms_in(path: str) -> Optional[int]:
    """The atom count of a system file: an Amber topology (POINTERS), a GROMACS .gro, a PDB; None if unknown."""
    try:
        if path.endswith((".parm7", ".prmtop")):
            with open(path, encoding="utf-8", errors="replace") as fh:
                seen = False
                for line in fh:
                    if line.startswith("%FLAG POINTERS"):
                        seen = True
                    elif seen and not line.startswith("%"):
                        return int(line.split()[0])
            return None
        if path.endswith(".gro"):
            with open(path, encoding="utf-8", errors="replace") as fh:
                fh.readline()
                return int(fh.readline().split()[0])
        if path.endswith(".pdb"):
            with open(path, encoding="utf-8", errors="replace") as fh:
                return sum(1 for ln in fh if ln.startswith(("ATOM", "HETATM"))) or None
    except (OSError, ValueError, IndexError):
        return None
    return None
