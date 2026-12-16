"""Running the scripts MDATK generated, when the user asks for it.

Generated scripts are meant to be reviewed and normally run by hand.  On
request, MDATK runs each step's main scripts (role ``run``) with ``bash``, streams
their output to a callback and appends one entry per script to the project file's
step log.  Scripts marked "run separately" (production runs meant for a cluster
queue, long sampling runs) are started only when asked for (``include_separate``),
after their step's main script, which then runs once more for the rest of the step.
The main script of a step that has such a script exits with
:data:`~mdatk.workflows.base.WAITING_STATUS` until that script has finished (or, in the step's
'exit 0' waiting mode, exits 0 leaving ``<script>.waiting`` beside itself): the step
is then *waiting*, which is not a failure, but the steps that depend on it are not
started either.  Steps that use the outputs of an earlier run (``PlanNode.adopted``)
are not run again.

A step starts when every step it reads from (directly or through other steps of the
plan) that is part of the same run has finished and the CPU cores and GPUs it uses
(``Tool.run_resources``) fit in the run's budget (:mod:`mdatk.workflows.budget`), in plan
order otherwise; ``parallel`` caps the number of scripts at once.  A step that uses a GPU
gets free ones in ``CUDA_VISIBLE_DEVICES`` unless it names its own.  A failed script stops
every step that depends on it; independent steps carry on.  One step's script can be stopped
on its own (:class:`StepStops`): its dependents are not started, the other scripts go on, and
the run leaves a note that marks it partial (:func:`mdatk.workflows.runstate.stop_mark`).
"""

from __future__ import annotations

import os
import re
import shutil
import signal
import subprocess
import threading
import time
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Protocol, Sequence, Set, Tuple

from .. import PROJECT_ABBREV
from ..frozen import child_env
from ..progress import Cancelled
from ..projectfile import logged
from . import cluster
from .base import LOCAL_VAR, WAITING_STATUS, env_lines, shell_quote, waiting_file
from .budget import Budget, Grant, Resources, Slots, budget_notes, schedule
from .runstate import stop_mark

LineFn = Callable[[str], None]
# job, queued | running | ok | failed | cancelled | skipped | waiting (for a separately run script)
# | stopped (by the user, on its own)
StateFn = Callable[["ScriptJob", str], None]
# the steps that depend on such a script do not start
STOPPED = ("failed", "cancelled", "skipped", "waiting", "stopped")


class ScriptFailed(RuntimeError):
    """A generated script exited with a non-zero status."""


class ScriptCancelled(Cancelled):
    """The run was cancelled; ``output`` holds what the script printed until then."""

    def __init__(self, message: str, output: str = ""):
        super().__init__(message)
        self.output = output


class Flag(Protocol):
    def is_set(self) -> bool: ...


class StepStops:
    """The steps whose scripts to stop during a run (RNAdo's stop buttons); :meth:`stop` may be called from
    any thread.  The other scripts go on; the steps that depend on a stopped one are not started."""

    def __init__(self) -> None:
        self._ids: Set[str] = set()
        self._lock = threading.Lock()

    def stop(self, node_id: str) -> None:
        with self._lock:
            self._ids.add(node_id)

    def __contains__(self, node_id: object) -> bool:
        with self._lock:
            return node_id in self._ids


class _Halt:
    """Set when the whole run is cancelled or the step is stopped (what run_script watches)."""

    def __init__(self, run: threading.Event, stops: Optional[StepStops], node_id: str):
        self.run, self.stops, self.node_id = run, stops, node_id

    def stopped(self) -> bool:
        return self.stops is not None and bool(self.node_id) and self.node_id in self.stops

    def is_set(self) -> bool:
        return self.run.is_set() or self.stopped()


def runner_problem() -> Optional[str]:
    """Why generated scripts cannot be run on this computer, or None when they can.

    The scripts are bash scripts for Linux (a workstation, a cluster or WSL); on Windows
    MDATK writes them but does not start them."""
    if os.name == "nt":
        return (f"The generated scripts are bash scripts for Linux; {PROJECT_ABBREV} on Windows writes them "
                "but cannot run them. Copy the project folder to a Linux machine or cluster, or open it in "
                "WSL (Windows Subsystem for Linux), and run each script there with: bash <script>")
    if shutil.which("bash") is None:
        return "bash was not found on PATH; the generated scripts need bash (Linux, a cluster or WSL)"
    return None


def _stop(proc) -> None:
    """Terminate the script's process group (the script and the programs it started)."""
    if proc.poll() is None:
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except OSError:
            proc.terminate()
        try:
            proc.wait(10)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                proc.kill()


def _group_alive(pgid: int) -> bool:
    """Whether a process of the process group ``pgid`` still runs.  On Linux from /proc, zombies left out (a
    container whose first process reaps no orphans keeps them, and they never end); elsewhere by signal 0."""
    if os.path.isdir("/proc/self"):
        for entry in os.listdir("/proc"):
            if not entry.isdigit():
                continue
            try:
                with open(f"/proc/{entry}/stat", encoding="ascii", errors="replace") as fh:
                    stat = fh.read()
            except OSError:
                continue
            fields = stat[stat.rfind(")") + 2:].split()  # after the command name, which may hold spaces
            if len(fields) > 2 and fields[2] == str(pgid) and fields[0] not in ("Z", "X"):
                return True
        return False
    try:
        os.killpg(pgid, 0)
        return True
    except (OSError, AttributeError):
        return False


def _signal_group(proc, sig) -> bool:
    """Send ``sig`` to what is left of the script's process group; False when nothing is."""
    try:
        os.killpg(proc.pid, sig)
        return True
    except (OSError, AttributeError):  # no process left in the group (or no killpg: Windows)
        return False


@dataclass
class ScriptJob:
    step: int
    title: str
    path: str  # absolute
    citations: List[str] = field(default_factory=list)
    node_id: str = ""  # the plan step ("" = unknown: waits for every job before it)
    after: List[str] = field(default_factory=list)  # steps (node ids) of this run it must wait for
    # the step's scripts marked 'run separately' (absolute): a main script waits for them to finish
    separate: List[str] = field(default_factory=list)
    role: str = "run"  # "run-separate": one of those, run on request after its step's main script
    resources: Resources = Resources()  # what one run of the step uses (Tool.run_resources)
    stop_mark: str = ""  # the note a stopped run leaves (absolute; runstate.stop_mark; "": none)
    # role "run": the main script once more, after its step's separate scripts (plan_jobs with
    # include_separate), for its part after them and its end; it runs only when its first run waited for them
    again: bool = False
    # checked before the script runs: (program, call pattern) of the step (Tool.programs) and the lines that set
    # up the script's environment (its conda environment, setup file and setup commands; base.env_lines)
    programs: List[Tuple[str, str]] = field(default_factory=list)
    setup: List[str] = field(default_factory=list)
    # called when the main script stops to wait for its separate script (the step's cluster job file is written
    # again, now that its system exists: mdatk.workflows.cluster.refresh); returns lines for the output
    on_wait: Optional[Callable[[], List[str]]] = None

    def waiting_message(self) -> str:
        names = ", ".join(os.path.basename(p) for p in self.separate) or "a separately run script"
        return f"waiting for a separately run script: {names}"


@dataclass
class ScriptResult:
    job: ScriptJob
    status: str  # ok | failed | cancelled | skipped | waiting | stopped
    returncode: Optional[int]
    duration_s: float
    message: str = ""  # why it failed (exit status, script missing, bash missing) or what it waits for


def stale_steps(plan, node_ids: Optional[Sequence[str]] = None) -> Dict[str, str]:
    """The steps of ``node_ids`` (all when None) whose scripts on disk are not the ones their settings write
    now: node id -> why (MDATK-BUG-121).  A step whose main script is missing is not written yet; one whose
    folder's ``MDATK_step.toml`` records other settings (:meth:`Plan.settings_digest`) was written with them.
    Records of MDATK 0.1.4.1 and before have no fingerprint: those steps are taken as they are.  Steps that are
    not run (errors, reading from a step with errors, using an earlier run's outputs) are not listed."""
    from .manifest import read_identity

    out: Dict[str, str] = {}
    memo: Dict[str, str] = {}
    for job in plan_jobs(plan, node_ids):
        nid = job.node_id
        if nid in out:
            continue
        step = plan.steps[nid]
        if not os.path.isfile(job.path):
            out[nid] = "its files are not written yet; write the plan first"
            continue
        record = read_identity(os.path.join(plan.root, step.ctx.folder)) if step.ctx.folder else None
        written = (record or {}).get("settings")
        if written and written != plan.settings_digest(nid, memo):
            out[nid] = "its files on disk were written with other settings; write the plan first"
    return out


def plan_jobs(plan, node_ids: Optional[Sequence[str]] = None,
              include_separate: bool = False) -> List[ScriptJob]:
    """The main scripts of the plan's steps, in plan order (written or not; not those of steps with errors or of
    the steps reading from one, :meth:`Plan.blocked`); with ``include_separate``
    each step's scripts marked 'run separately' follow its main scripts, and then its main scripts once more
    (``ScriptJob.again``: the stages after the separate ones, the dry copies made at the end, the end of the
    'exit 0' waiting mode).  Steps that use the outputs of an earlier run (``PlanNode.adopted``) have no jobs:
    they are not run again."""
    from ..citations import step_citations
    from .plan import safe_generate

    parents: Dict[str, Set[str]] = {}
    for e in plan.workflow.edges:
        parents.setdefault(e.target, set()).add(e.source)

    def ancestors(nid: str) -> Set[str]:
        seen: Set[str] = set()
        todo = list(parents.get(nid, ()))
        while todo:
            n = todo.pop()
            if n not in seen:
                seen.add(n)
                todo += parents.get(n, ())
        return seen

    chosen = [n for n in plan.order if node_ids is None or n in node_ids]
    blocked = plan.blocked()  # reading from a step with errors (selected or not): not run (MDATK-BUG-120)
    jobs: List[ScriptJob] = []
    for nid in chosen:
        step = plan.steps[nid]
        if step.tool is None or not step.tool.generates or not step.ok or step.adopted or nid in blocked:
            continue
        if not step.files:
            safe_generate(step)
            if not step.ok:  # a generator bug (an error of the step now): nothing of it to run
                continue
        path = {f.name: os.path.join(plan.root, step.ctx.from_own(f.name)) for f in step.files}
        separate = [path[f.name] for f in step.files if f.role == "run-separate"]
        after = [a for a in chosen if a in ancestors(nid)]
        try:
            needs = step.tool.run_resources(step.settings)
        except Exception:  # noqa: BLE001 - a generator bug: one core (the planner shows the settings' issues)
            needs = Resources()
        mark = os.path.join(plan.root, stop_mark(step.ctx)) if plan.root and step.ctx is not None else ""
        try:
            programs = list(step.tool.programs(step.settings))
        except Exception:  # noqa: BLE001 - a generator bug: no check (the script still reports what it misses)
            programs = []
        passes = [("run", False)]
        on_wait = None
        if separate and cluster.wants_job(step.settings):
            on_wait = (lambda n=nid: cluster.refresh(plan, [n]))
        if include_separate and separate:  # then its separate scripts, then its main scripts again
            passes += [("run-separate", False), ("run", True)]
        for role, again in passes:
            for f in step.files:
                if f.role == role:
                    jobs.append(ScriptJob(step.node.step, step.label, path[f.name], step_citations(step), nid,
                                          after, separate, role, needs, mark, again, programs,
                                          env_lines(step.settings, separate=role == "run-separate"),
                                          on_wait if role == "run" else None))
    return jobs


def separate_scripts(plan, node_ids: Optional[Sequence[str]] = None) -> List[str]:
    """Scripts the plan marks 'run separately' (listed; started only with ``include_separate``)."""
    out = []
    for nid in plan.order:
        step = plan.steps[nid]
        if (node_ids is None or nid in node_ids) and step.ctx is not None and not step.adopted:
            out += [os.path.join(plan.root, step.ctx.from_own(f.name)) for f in step.files
                    if f.role == "run-separate"]
    return out


def adopted_steps(plan, node_ids: Optional[Sequence[str]] = None) -> List[str]:
    """Steps (node ids, plan order) that use the outputs of an earlier run and are not run again."""
    return [nid for nid in plan.order if (node_ids is None or nid in node_ids) and plan.steps[nid].adopted]


def conda_on_path(environ: Optional[Dict[str, str]], script: str,
                  on_line: Optional[LineFn] = None) -> Optional[Dict[str, str]]:
    """``environ`` with conda on its PATH when the script at ``script`` uses conda (``conda activate``, as
    the steps' *Conda environment* writes) and conda is not on it.

    ``conda init`` puts conda on PATH in ~/.bashrc, i.e. for interactive shells only: a script run by RNAdo
    started from the applications menu (or any non-interactive bash) does not have it and fails with
    "conda: command not found".  conda is found as MDATK finds it for cpptraj (``$CONDA_EXE``, the usual
    install folders, ~/.conda/environments.txt); its ``condabin`` folder (only the conda command) is put
    first on PATH, else the folder of ``bin/conda``.  Unchanged (None stays None) when the script does not
    use conda, conda is already on PATH, or no conda is found (then ``on_line`` gets a hint)."""
    try:
        with open(script, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    except OSError:
        return environ
    if not re.search(r"(?m)^[^#\n]*\bconda\s+(?:activate|shell\.bash|run)\b", text):
        return environ
    env = dict(os.environ if environ is None else environ)
    path = env.get("PATH") or os.defpath
    if shutil.which("conda", path=path):
        return environ
    from ..cleaning.conda import _registered_prefixes, candidate_roots

    found = ""
    exe = env.get("CONDA_EXE", "")
    registered = []  # the installations of the environments conda lists in ~/.conda/environments.txt
    for prefix in _registered_prefixes():
        parent = os.path.dirname(prefix)
        registered.append(os.path.dirname(parent) if os.path.basename(parent) == "envs" else prefix)
    roots = ([os.path.dirname(os.path.dirname(exe))] if exe else []) + candidate_roots() + registered
    for root in roots:
        for rel in ("condabin/conda", "bin/conda"):
            cand = os.path.join(root, rel)
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                found = cand
                break
        if found:
            break
    if not found:
        if on_line is not None:
            on_line("WARNING: the script uses conda, but conda is not on PATH here (conda init sets it up "
                    "for interactive shells only) and was not found in the usual places; set CONDA_EXE to "
                    "the conda program, or start RNAdo from a terminal where conda works")
        return environ
    env["PATH"] = os.path.dirname(found) + os.pathsep + path
    if on_line is not None:
        on_line("conda is not on PATH here (conda init sets it up for interactive shells only): "
                f"using {found}")
    return env


# Started without a terminal (the applications menu), MDATK has the desktop session's environment, which
# never ran ~/.bashrc: what it sets up (e.g. 'source ~/pmemd26/amber.sh' for pmemd.cuda, usually after the
# "not interactive: return" guard at its top) is missing from the scripts MDATK runs, though they work when
# MDATK is started from a terminal.  The scripts then get the environment of an interactive bash instead.
SHELL_ENV_VAR = "MDATK_SHELL_ENV"  # 1: always take the interactive shell's environment; 0: never
_SHELL_ENV_MARK = "__MDATK_SHELL_ENV__"
_SHELL_ENV_DROP = ("PWD", "OLDPWD", "SHLVL", "_", "PS1", "PS2", "PROMPT_COMMAND")  # the shell's own
_shell_env_lock = threading.Lock()
_shell_env_cache: Dict[str, Any] = {}


def started_without_terminal(environ: Dict[str, str]) -> bool:
    """Whether MDATK runs without a terminal, as when started from the applications menu: no TERM (or
    "dumb") and none of standard input, output and error a terminal.  ``MDATK_SHELL_ENV`` = 1 / 0 says
    so instead."""
    flag = environ.get(SHELL_ENV_VAR, "").strip().lower()
    if flag in ("1", "yes", "true", "on"):
        return True
    if flag in ("0", "no", "false", "off"):
        return False
    if environ.get("TERM", "") not in ("", "dumb"):
        return False
    for fd in (0, 1, 2):
        try:
            if os.isatty(fd):
                return False
        except (OSError, ValueError):
            pass
    return True


def interactive_shell_env(environ: Dict[str, str], on_line: Optional[LineFn] = None,
                          timeout: float = 30.0) -> Optional[Dict[str, str]]:
    """The environment of an interactive bash started with ``environ`` (after ~/.bashrc), read once for
    each ``environ``; None when bash cannot give it (a hint goes to ``on_line`` the first time)."""
    key = hash(frozenset(environ.items()))
    with _shell_env_lock:
        if key in _shell_env_cache:
            return _shell_env_cache[key]
        result: Optional[Dict[str, str]] = None
        problem = ""
        bash = shutil.which("bash", path=environ.get("PATH") or os.defpath)
        if bash is None:
            problem = "bash not found"
        else:
            try:  # no terminal: bash -i says it cannot set the terminal's process group (stderr, ignored)
                proc = subprocess.run([bash, "-i", "-c", f"printf '\\0{_SHELL_ENV_MARK}\\0'; env -0"],
                                      env=environ, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                      stderr=subprocess.DEVNULL, timeout=timeout, start_new_session=True,
                                      close_fds=True)
                out = proc.stdout.decode("utf-8", "replace")
                marker = f"\0{_SHELL_ENV_MARK}\0"
                if marker in out:
                    result = {}
                    for item in out.split(marker, 1)[1].split("\0"):
                        name, sep, value = item.partition("=")
                        if sep and name and name not in _SHELL_ENV_DROP:
                            result[name] = value
                else:
                    problem = f"bash -i exited with status {proc.returncode} before printing it"
            except subprocess.TimeoutExpired:
                problem = f"bash -i did not finish within {timeout:g} s"
            except OSError as exc:
                problem = str(exc.strerror or exc)
        if result is None and on_line is not None:
            on_line(f"WARNING: MDATK was started without a terminal, and the environment of an interactive "
                    f"shell (~/.bashrc) could not be read ({problem}); programs set up there may be missing: "
                    "add their set-up to the step's Setup commands, or start RNAdo from a terminal")
        _shell_env_cache[key] = result
        return result


def script_environ(path: str, on_line: LineFn, env: Optional[Dict[str, str]] = None) -> "tuple[Dict[str, str], bool]":
    """The environment MDATK runs the script at ``path`` in, and whether it is that of an interactive shell
    (MDATK started without a terminal): MDATK's own (without a frozen build's settings) or the shell's, then
    MDATK_LOCAL, ``env`` (e.g. CUDA_VISIBLE_DEVICES) and conda on PATH when the script uses it."""
    environ = child_env()
    base = dict(os.environ if environ is None else environ)
    from_shell = False
    if started_without_terminal(base):  # the applications menu: the environment ~/.bashrc sets up
        shell = interactive_shell_env(base, on_line)
        if shell is not None:
            base, from_shell = shell, True
            on_line("MDATK was started without a terminal: the script gets the environment of an "
                    "interactive shell (~/.bashrc), as from a terminal")
    # run here by MDATK: a separately run script activates its conda environment (base.LOCAL_VAR)
    environ = {**base, LOCAL_VAR: "1", **(env or {})}
    return conda_on_path(environ, path, on_line), from_shell


_COMMENT = re.compile(r"^\s*#")
_NOT_FOUND = re.compile(r":\s*([^\s:]+): command not found\s*$")


def called_programs(path: str, programs: Sequence[Tuple[str, str]]) -> List[str]:
    """The programs of ``programs`` (program, call pattern) that the script at ``path`` calls."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = [ln for ln in fh.read().splitlines() if not _COMMENT.match(ln)]
    except OSError:
        return []
    out: List[str] = []
    for prog, pattern in programs:
        if prog and prog not in out and any(re.search(pattern, ln) for ln in lines):
            out.append(prog)
    return out


def program_check(path: str, programs: Sequence[str], setup: Sequence[str],
                  environ: Dict[str, str]) -> "tuple[List[str], List[str], Dict[str, List[str]]]":
    """(programs not found, error lines of the set-up, {program: shared libraries the loader cannot find}) after
    running the script's environment lines ``setup`` with ``environ`` in its folder, as the script will before its
    first program.  The libraries are ldd's 'not found' lines for every program found that is a dynamically
    linked executable (where ldd exists: Linux): such a program is on PATH but cannot start (exit status 127,
    e.g. pmemd.cuda without the CUDA toolkit's libcufft.so.11 on LD_LIBRARY_PATH)."""
    bash = shutil.which("bash", path=environ.get("PATH") or os.defpath) or shutil.which("bash")
    if not programs or bash is None:
        return [], [], {}
    mark, libs_mark = "__MDATK_MISSING__", "__MDATK_LIBS__"
    names = " ".join(shell_quote(p) for p in programs)
    check = "\n".join(list(setup) + [
        f"echo {mark}",
        f"for p in {names}; do",
        '  command -v "$p" >/dev/null 2>&1 || echo "$p"',
        "done",
        f"echo {libs_mark}",
        "if command -v ldd >/dev/null 2>&1; then",
        f"  for p in {names}; do",
        '    f=$(command -v "$p" 2>/dev/null) || continue',
        '    case "$f" in /*) ;; *) continue ;; esac',  # a function or builtin: nothing to load
        '    ldd "$f" 2>/dev/null | while read -r lib arrow rest; do',
        '      [ "$arrow" = "=>" ] && [ "${rest#not found}" != "$rest" ] && printf \'%s\\t%s\\n\' "$p" "$lib"',
        "    done",
        "  done",
        "fi"])
    try:
        res = subprocess.run([bash, "-c", check], cwd=os.path.dirname(path) or ".", env=environ,
                             stdin=subprocess.DEVNULL, capture_output=True, text=True, errors="replace",
                             timeout=120, start_new_session=True, close_fds=True)
    except (OSError, subprocess.TimeoutExpired):
        return [], [], {}
    out = res.stdout.split(mark + "\n", 1)
    missing: List[str] = []
    libraries: Dict[str, List[str]] = {}
    if len(out) == 2:
        found, _, libs = out[1].partition(libs_mark + "\n")
        missing = [ln.strip() for ln in found.splitlines() if ln.strip()]
        for ln in libs.splitlines():
            prog, _, lib = ln.partition("\t")
            if prog and lib and lib not in libraries.setdefault(prog, []):
                libraries[prog].append(lib)
    errors = [ln.strip() for ln in res.stderr.splitlines() if ln.strip()]
    return missing, errors, libraries


def missing_programs(path: str, programs: Sequence[str], setup: Sequence[str],
                     environ: Dict[str, str]) -> "tuple[List[str], List[str]]":
    """(programs not found, error lines of the set-up): :func:`program_check` without the libraries."""
    missing, errors, _libraries = program_check(path, programs, setup, environ)
    return missing, errors


def library_message(libraries: Dict[str, List[str]]) -> str:
    """Why programs that are on PATH cannot start: the shared libraries the loader does not find, and where to point
    it (the CUDA toolkit's for an MD engine built with CUDA)."""
    parts = [f"{prog} cannot start: shared librar{'ies' if len(libs) > 1 else 'y'} not found: {', '.join(libs)}"
             for prog, libs in libraries.items()]
    text = "; ".join(parts) + (". The loader looks in LD_LIBRARY_PATH after the step's Conda environment, Setup file "
                               "and Setup commands: add the folder that holds them in the Setup commands, e.g. "
                               "'export LD_LIBRARY_PATH=/path/to/lib:${LD_LIBRARY_PATH:-}'")
    every = [lib for libs in libraries.values() for lib in libs]
    if any(lib.startswith(("libcu", "libnv")) for lib in every):
        text += (". libcufft, libcublas, libcurand, libcudart … are the CUDA toolkit's runtime libraries, which the "
                 "GPU driver does not include: the folder of the CUDA version the program was built with (e.g. "
                 "/usr/local/cuda-12.4/lib64; libcufft.so.11 is cuFFT of CUDA 12, libcufft.so.10 of CUDA 11), or "
                 "the lib folder of a Conda environment with NVIDIA's libcufft / libcublas / libcurand packages")
    return text


def runs_in_shell_env() -> bool:
    """Whether MDATK runs its scripts in the environment of an interactive shell (started without a
    terminal, and that environment could be read; read once, then cached)."""
    environ = child_env()
    base = dict(os.environ if environ is None else environ)
    return started_without_terminal(base) and interactive_shell_env(base) is not None


def not_found(output: str) -> List[str]:
    """The commands bash reported not found in a script's output ('line 12: pmemd.cuda: command not found')."""
    found: List[str] = []
    for ln in output.splitlines():
        m = _NOT_FOUND.search(ln)
        if m and m.group(1) not in found:
            found.append(m.group(1))
    return found


def program_message(missing: Sequence[str], from_shell: bool, setup_errors: Sequence[str] = ()) -> str:
    """Why programs were not found, the same whether MDATK was started from a terminal or the menu (only the
    sentence on the environment differs)."""
    names = ", ".join(missing)
    text = (f"program{'s' * (len(missing) > 1)} not found: {names}. Not on PATH after the step's Conda "
            "environment, Setup file and Setup commands; ")
    text += ("MDATK runs its scripts in the environment of an interactive shell (~/.bashrc), as it was started "
             "without a terminal (the applications menu): a login profile and /etc/profile.d are not read"
             if from_shell else "MDATK runs its scripts in the environment it was started from (a terminal)")
    text += (". Make them available there, e.g. the step's Setup file (an absolute path such as "
             "/opt/amber26/amber.sh) or 'source /path/to/amber.sh' in its Setup commands")
    if "module" in missing or any("module: command not found" in e for e in setup_errors):
        text += ("; 'module' is a shell function that the login profile defines (/etc/profile.d/modules.sh or "
                 "Lmod's init): source that file in the Setup commands first")
    useful = [e for e in setup_errors if "command not found" in e or "No such file" in e
              or "EnvironmentNameNotFound" in e or "conda" in e.lower()]
    if useful:
        text += ". Set-up said: " + " | ".join(useful[:3])
    return text


STEP_LOG_EXT = ".log"  # <script>.sh.log beside the script: the output of its last run
DONE_FLAG = "Step completed successfully"


def step_log_path(script: str) -> str:
    """The output log of a run of ``script``: ``<script>.log`` beside it (``…_amber-md_<stamp>.sh.log``),
    so it carries the run's name and stamp and moves aside with the run (mdatk.workflows.supersede)."""
    return script + STEP_LOG_EXT


class StepLog:
    """The per-step output log of one script run: a header with the start time, every line the script
    prints (standard output and error) as it comes, and a closing line with the end time and the outcome
    (:data:`DONE_FLAG` when the step completed).  Never fails a run: a log that cannot be written is
    skipped with a note in the output."""

    def __init__(self, script: str, command: str, on_line: Optional[LineFn] = None):
        self.path = step_log_path(script)
        self._lock = threading.Lock()
        self._fh = None
        try:
            self._fh = open(self.path, "w", encoding="utf-8", errors="replace", newline="\n")
            self._fh.write(f"==== {os.path.basename(script)} - started {_now()} by {PROJECT_ABBREV} "
                           f"({command}, in {os.path.dirname(script) or '.'})\n")
            self._fh.flush()
        except OSError as exc:
            self._fh = None
            if on_line is not None:
                on_line(f"WARNING: could not write the step's output log {self.path}: {exc.strerror or exc}")

    def write(self, line: str) -> None:
        if self._fh is None:
            return
        with self._lock:
            try:
                self._fh.write(line + "\n")
                self._fh.flush()  # readable while the script runs (tail -f)
            except (OSError, ValueError):
                pass

    def close(self, outcome: str, code: Optional[int], message: str = "", waits_next: bool = False) -> None:
        if self._fh is None:
            return
        when = _now()
        status = f" (exit status {code})" if code is not None else ""
        text = {"ok": f"{DONE_FLAG} - {when}{status}",
                "failed": f"Step failed - {when}{status}" + (f": {message}" if message else ""),
                "stopped": f"Step stopped by the user - {when}",
                "waiting": f"Step waiting - {when}{status}" + (f": {message}" if message else ""),
                "cancelled": f"Run cancelled - {when}"}.get(outcome, f"Step ended ({outcome}) - {when}")
        if outcome == "ok" and waits_next:
            text = f"Main script finished - {when}{status}; its separately run script runs next"
        self.write(f"==== {text}")
        with self._lock:
            try:
                self._fh.close()
            except OSError:
                pass
            self._fh = None


def _now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def run_script(path: str, on_line: LineFn, cancel: Optional[Flag] = None,
               on_stderr: Optional[LineFn] = None, env: Optional[Dict[str, str]] = None,
               programs: Sequence[Tuple[str, str]] = (), setup: Sequence[str] = ()) -> "tuple[int, str]":
    """Run ``bash path`` in the script's folder; returns (exit status, captured output).

    The script's standard error goes to ``on_line`` with its output, or to ``on_stderr`` when given
    (RNAdo highlights it); the captured output holds both streams in the order their lines arrived.
    ``env``: variables set for the script on top of MDATK's environment (e.g. CUDA_VISIBLE_DEVICES).
    ``programs`` (program, call pattern) and ``setup`` (the script's environment lines): the programs the
    script calls are checked first, in the environment it gets; a missing one, or one whose shared libraries the
    loader cannot find, raises :class:`ScriptFailed` (``.missing`` names them; ``.libraries``: {program: libraries})
    without starting the script."""
    problem = runner_problem()
    if problem:
        raise ScriptFailed(problem)
    bash = shutil.which("bash")
    if not os.path.isfile(path):
        raise ScriptFailed(f"{path} does not exist (write the plan's files first)")
    environ, from_shell = script_environ(path, on_line, env)
    needed = called_programs(path, programs)
    if needed:
        missing, errors, libraries = program_check(path, needed, setup, environ)
        if missing:
            exc = ScriptFailed(f"{os.path.basename(path)} not started: "
                               + program_message(missing, from_shell, errors))
            exc.missing = missing
            raise exc
        if libraries:
            exc = ScriptFailed(f"{os.path.basename(path)} not started: " + library_message(libraries))
            exc.missing = []
            exc.libraries = libraries
            raise exc
        on_line(f"Programs found: {', '.join(needed)}")
    # own process group: cancelling stops its children too; child_env: no bundle settings (frozen build);
    # close_fds (the default, stated): a script started from the AppImage must not inherit its keepalive
    # pipe or its fd 1023 on the mount, which would keep the AppImage mounted for as long as the script (or
    # a program it leaves running) lives; see mdatk.gui.launch.launch_rnado
    proc = subprocess.Popen([bash, path], cwd=os.path.dirname(path) or ".", stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE if on_stderr is not None else subprocess.STDOUT,
                            text=True, errors="replace", bufsize=1, start_new_session=True, env=environ,
                            close_fds=True)
    captured: List[str] = []
    lock = threading.Lock()  # the two streams' readers both capture
    broken: List[BaseException] = []  # an error in on_stderr: re-raised like one of on_line
    stop = threading.Event()

    def watch():
        while not stop.wait(0.2):
            if cancel is not None and cancel.is_set():
                if proc.poll() is None:
                    _stop(proc)
                else:  # the script has ended, but a program it left running keeps its output open (the run
                    _signal_group(proc, signal.SIGTERM)  # goes on until that ends): end it too
                if not stop.wait(10):  # still read: something in the group ignored SIGTERM
                    _signal_group(proc, signal.SIGKILL)
                return

    def read_stderr():
        try:
            assert proc.stderr is not None
            for line in proc.stderr:
                line = line.rstrip("\n")
                with lock:
                    captured.append(line)
                on_stderr(line)
        except BaseException as exc:  # noqa: BLE001 - stop the script; the caller re-raises it
            broken.append(exc)
            _stop(proc)

    watcher = threading.Thread(target=watch, daemon=True)
    watcher.start()
    err_reader = None
    if on_stderr is not None:
        err_reader = threading.Thread(target=read_stderr, name="mdatk-script-stderr", daemon=True)
        err_reader.start()
    try:
        assert proc.stdout is not None
        for line in proc.stdout:
            line = line.rstrip("\n")
            with lock:
                captured.append(line)
            on_line(line)
        code = proc.wait()
        if err_reader is not None:
            err_reader.join()
        if broken:
            raise broken[0]
        # a program the script started in the background with its output redirected (nohup pmemd ... &) runs on in
        # the script's process group: the run, and so the next script, waits for it, and a cancel still ends it
        # (the watcher); programs that leave the group (setsid, daemons) are not followed (MDATK-BUG-137)
        if hasattr(os, "killpg") and _group_alive(proc.pid):
            on_line("Waiting for the programs the script left running to finish (they belong to its run)")
            while _group_alive(proc.pid):
                time.sleep(0.2)
    except BaseException as exc:  # Ctrl-C (KeyboardInterrupt) or an error in on_line / on_stderr
        _stop(proc)  # the script has its own session, so it never sees the terminal's SIGINT
        if err_reader is not None:
            err_reader.join(1.0)
        if isinstance(exc, KeyboardInterrupt):
            raise ScriptCancelled("script run interrupted", "\n".join(captured)) from None
        raise
    finally:
        stop.set()
        watcher.join(1.0)
    if cancel is not None and cancel.is_set():
        raise ScriptCancelled("script run cancelled", "\n".join(captured))
    return code, "\n".join(captured)


def _script_text(path: str) -> str:
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except OSError:
        return ""


def _flags_waiting(text: str, path: str) -> bool:
    """Whether the main script at ``path`` (its text) waits in the 'exit 0' mode: it leaves its
    :func:`~mdatk.workflows.base.waiting_file` instead of exiting with WAITING_STATUS."""
    return os.path.basename(waiting_file(path)) in text


def _checks_separate(path: str) -> bool:
    """Whether a step's main script checks that its separately run scripts have finished (see
    base.separate_check); older ones exit 0 having run only the part before production."""
    text = _script_text(path)
    return f"exit {WAITING_STATUS}" in text or _flags_waiting(text, path)


def _left_waiting(path: str) -> bool:
    """A main script in the 'exit 0' waiting mode that exited 0 left its waiting file: it waits."""
    return os.path.exists(waiting_file(path)) and _flags_waiting(_script_text(path), path)


def _dependencies(jobs: Sequence[ScriptJob]) -> List[Set[int]]:
    """Job index -> indices of the jobs it waits for."""
    deps: List[Set[int]] = []
    for i, job in enumerate(jobs):
        if not job.node_id:
            deps.append(set(range(i)))  # unknown step: strictly after everything before it
            continue
        deps.append({k for k in range(i) if jobs[k].node_id in job.after
                     or jobs[k].node_id == job.node_id or not jobs[k].node_id})
    return deps


def grant_text(grant: Grant) -> str:
    """What a starting script got: '8 cores, GPU 0', '1 core, GPU 1 (named by the step)'."""
    text = f"{grant.cores} core{'s' * (grant.cores != 1)}"
    if grant.gpus:
        text += f", GPU {','.join(grant.gpus)}" + ("" if grant.assigned else " (named by the step)")
    elif grant.uses_gpu:
        text += ", a GPU it finds itself (no GPU known: one such step at a time)"
    return text + (", alone (larger than the budget)" if grant.alone else "")


def _drop_stop_mark(job: ScriptJob) -> None:
    """The step runs again: the note of an earlier stopped run no longer applies."""
    if job.role == "run" and job.stop_mark:
        try:
            os.remove(job.stop_mark)
        except OSError:
            pass


def _leave_stop_mark(job: ScriptJob, line_fn: LineFn) -> None:
    """A note beside the step's files that its run was stopped: 'Check previous runs' counts it partial."""
    if not job.stop_mark:
        return
    try:
        os.makedirs(os.path.dirname(job.stop_mark) or ".", exist_ok=True)
        with open(job.stop_mark, "w", encoding="utf-8") as fh:
            fh.write(f"{PROJECT_ABBREV}: step {job.step:02d} ({job.title}) was stopped by the user on "
                     f"{time.strftime('%Y-%m-%d %H:%M:%S')} while {os.path.basename(job.path)} ran, so its "
                     "output files may be incomplete. The run counts as partial until the step runs again.\n")
    except OSError as exc:
        line_fn(f"WARNING: could not write {job.stop_mark}: {exc}")


def run_jobs(jobs: Sequence[ScriptJob], project_path: Optional[str] = None,
             on_line: LineFn = print, cancel: Optional[threading.Event] = None,
             parallel: int = 1, on_state: Optional[StateFn] = None,
             on_stderr: Optional[LineFn] = None, step_marks: Optional[bool] = None,
             budget: Optional[Budget] = None, stops: Optional[StepStops] = None) -> List[ScriptResult]:
    """Run ``jobs``: each when the jobs it depends on succeeded, at most ``parallel`` at a time (0: no
    limit) and, with a ``budget``, as many as fit in its CPU cores and GPUs (each job's ``resources``; see
    :func:`mdatk.workflows.budget.schedule`), otherwise in the given (plan) order.  A job that uses a GPU
    gets free ones in ``CUDA_VISIBLE_DEVICES`` unless its step names its own.  Without a budget only
    ``parallel`` limits and GPUs are not handed out.  Raises ScriptFailed when a script failed (after the
    independent ones finished) and ScriptCancelled when the run was cancelled.  An error of ``on_line``
    itself (e.g. a closed output pipe) stops every script and is re-raised.

    Each line a script prints starts with its step number (``[03] ``) when ``step_marks`` is true
    (default: when several scripts may run at once); ``on_stderr`` receives the scripts' standard error
    separately (see :func:`run_script`).

    A step in ``stops`` (:meth:`StepStops.stop`, during the run) has its script stopped (process group
    terminated) or, not started yet, never started: result status "stopped", its dependents not started
    ("skipped"), the other jobs go on, and its run leaves the note ``job.stop_mark``.

    A main script that exits with WAITING_STATUS, or exits 0 leaving its ``<script>.waiting`` (the
    step's 'exit 0' waiting mode), leaves its step *waiting* (result status "waiting", not an
    exception) and its dependents not started - unless the step's separate scripts are among
    ``jobs``: they then run next, and then the main script's job with ``again`` (its part after them),
    whose exit decides.  A separate script whose main script found it finished (exit status 0) is not
    run again, and neither is the main script then."""
    limit = max(0, int(parallel))
    marks = (limit != 1 and len(jobs) > 1) if step_marks is None else step_marks
    stop = cancel if cancel is not None else threading.Event()
    deps = _dependencies(jobs)
    status: Dict[int, str] = {}
    results: List[ScriptResult] = []
    fatal: List[BaseException] = []  # an error of on_line / on_state: ends the whole run
    cond = threading.Condition()
    slots = Slots(budget, limit)
    with_main = {j.node_id for j in jobs if j.role == "run" and j.node_id}
    separate_next = {j.node_id for j in jobs if j.role == "run-separate" and j.node_id}
    waited: Set[str] = set()  # steps whose main script waits for their separate scripts (they run next)
    rerun: Set[str] = set()  # ... and that says so (not an older script): it runs again after them

    def state(i: int, value: str) -> None:
        if on_state is not None:
            try:
                on_state(jobs[i], value)
            except Exception:  # a display callback never stops the run
                pass

    def run_one(i: int, grant: Grant) -> None:
        job = jobs[i]
        rel = os.path.basename(job.path)
        prefix = f"[{job.step:02d}] " if marks else ""
        line_fn = (lambda line: on_line(prefix + line)) if prefix else on_line
        err_fn = None
        if on_stderr is not None:
            err_fn = (lambda line: on_stderr(prefix + line)) if prefix else on_stderr
        halt = _Halt(stop, stops, job.node_id)
        env = {"CUDA_VISIBLE_DEVICES": ",".join(grant.gpus)} if grant.assigned else None
        command = (f"CUDA_VISIBLE_DEVICES={env['CUDA_VISIBLE_DEVICES']} " if env else "") + f"bash {rel}"
        t0 = time.monotonic()
        outcome, code, message = "failed", None, ""
        steplog: Optional[StepLog] = None
        try:
            if job.role == "run-separate" and job.node_id in with_main and job.node_id not in waited:
                line_fn(f"{rel} has already finished (its step's main script says so) - not run again")
                outcome = "ok"
                return
            if job.again and job.node_id not in rerun:
                line_fn(f"{rel}: not run again ("
                        + (f"written by an older {PROJECT_ABBREV}, it cannot tell whether its separately run scripts "
                           "have finished)" if job.node_id in waited else
                           "it found its separately run scripts finished and ran to its end)"))
                outcome = "ok"
                return
            _drop_stop_mark(job)
            steplog = StepLog(job.path, command, line_fn)
            shown, shown_err = line_fn, err_fn

            def line_fn(line: str, _show=shown) -> None:  # noqa: F811 - the output log gets every line too
                steplog.write(line)
                _show(line)

            if shown_err is not None:
                def err_fn(line: str, _show=shown_err) -> None:  # noqa: F811
                    steplog.write(line)
                    _show(line)
            with logged(project_path, f"{job.step:02d}", job.title, job.citations) as entry:
                entry.command = command
                entry.folder = os.path.dirname(job.path)
                try:
                    code, output = run_script(job.path, line_fn, halt, on_stderr=err_fn, env=env,
                                              programs=job.programs, setup=job.setup)
                except ScriptCancelled as exc:
                    entry.output = exc.output
                    if stop.is_set() or not halt.stopped():
                        outcome = "cancelled"
                        raise
                    # stopped on its own: logged as such, not an error; the other scripts go on
                    outcome, message = "stopped", "stopped by the user"
                    entry.status, entry.summary = "stopped", message
                else:
                    entry.output = output
                    entry.summary = f"exit status {code}"
                    main = job.role == "run" and bool(job.separate)
                    # the 'exit 0' waiting mode: the script left <script>.waiting
                    flagged = main and code == 0 and _left_waiting(job.path)
                    # a main script written by MDATK 0.0.8 or older "succeeds" whether or not production ran
                    legacy = main and code == 0 and not flagged and not _checks_separate(job.path)
                    if main and (code == WAITING_STATUS or flagged or legacy):
                        if job.node_id in separate_next and not job.again:  # asked for: its separate scripts
                            waited.add(job.node_id)  # run next, then (unless an older script) this one again
                            if not legacy:
                                rerun.add(job.node_id)
                            entry.summary += " (its separately run scripts run next)"
                            outcome = "ok"
                        else:  # not a failure, but the step is not complete
                            message = job.waiting_message() + (
                                f" ({rel} was written by an older {PROJECT_ABBREV} and cannot tell whether "
                                "that script has finished: write the step again)" if legacy else "")
                            entry.status, entry.summary = "waiting", f"exit status {code}: {message}"
                            line_fn(f"==== step {job.step:02d}: {job.title} - {message}")
                            outcome = "waiting"
                            if job.on_wait is not None and not legacy:
                                try:
                                    for note in job.on_wait():
                                        line_fn(f"[{job.step:02d}] cluster job: {note}")
                                except Exception as exc:  # noqa: BLE001 - the run goes on; the job file is old
                                    line_fn(f"[{job.step:02d}] WARNING: the cluster job file was not written "
                                            f"again: {exc}")
                    elif code != 0:
                        message = f"exit status {code}"
                        missing = not_found(output) if code == 127 or "command not found" in output else []
                        why = program_message(missing, runs_in_shell_env()) if missing else ""
                        if why:  # a program the step did not declare, or one its own lines lost
                            message += ": " + why
                        raise ScriptFailed(f"{rel} (step {job.step:02d}) exited with status {code}"
                                           + (": " + why if why else ""))
                    else:
                        outcome = "ok"
            if outcome == "stopped":
                _leave_stop_mark(job, line_fn)
        except ScriptCancelled:
            stop.set()  # interrupted inside the script's thread (Ctrl-C in on_line): cancel the whole run
        except ScriptFailed as exc:  # non-zero exit, or the script / bash missing
            message = message or str(exc)
            try:
                line_fn(f"ERROR: {exc}")
            except BaseException as err:  # noqa: BLE001 - the output itself is broken
                fatal.append(err)
                stop.set()
        except BaseException as exc:  # noqa: BLE001 - on_line raised (run_script already stopped the script)
            fatal.append(exc)
            stop.set()
        finally:
            if steplog is not None:
                steplog.close(outcome, code, message,
                              waits_next=job.role == "run" and not job.again and job.node_id in waited)
            with cond:  # always leave "running", or the scheduler would wait forever
                status[i] = outcome
                slots.give_back(grant)
                results.append(ScriptResult(job, outcome, code, time.monotonic() - t0, message))
                state(i, outcome)  # under the lock: before the next script of this step reports "running"
                cond.notify_all()

    for i in range(len(jobs)):
        state(i, "queued")
    threads: List[threading.Thread] = []
    try:
        for note in budget_notes([(f"step {j.step:02d} ({j.title})", j.resources) for j in jobs], budget):
            on_line(note)
        with cond:
            while True:
                ready = []
                for i in range(len(jobs)):
                    if i in status or stop.is_set():
                        continue
                    bad = [k for k in deps[i] if status.get(k) in STOPPED]
                    if bad:
                        status[i] = "skipped"
                        results.append(ScriptResult(jobs[i], "skipped", None, 0.0))
                        state(i, "skipped")
                        why = {"waiting": "waits for a separately run script",
                               "stopped": "was stopped"}.get(status[bad[0]], "did not succeed")
                        on_line(f"==== step {jobs[i].step:02d}: {jobs[i].title} - not started (step "
                                f"{jobs[bad[0]].step:02d} {why})")
                        continue
                    if stops is not None and jobs[i].node_id and jobs[i].node_id in stops:
                        status[i] = "stopped"  # stopped before it started
                        results.append(ScriptResult(jobs[i], "stopped", None, 0.0,
                                                    "stopped before it started"))
                        state(i, "stopped")
                        continue
                    if all(status.get(k) == "ok" for k in deps[i]):
                        ready.append((i, jobs[i].resources))
                for i, grant in schedule(ready, slots):
                    status[i] = "running"
                    state(i, "running")
                    got = f" ({grant_text(grant)})" if budget is not None else ""
                    on_line(f"==== step {jobs[i].step:02d}: {jobs[i].title} - bash "
                            f"{os.path.basename(jobs[i].path)}{got}")
                    t = threading.Thread(target=run_one, args=(i, grant), name=f"mdatk-script-{i}",
                                         daemon=True)
                    threads.append(t)
                    t.start()
                running = sum(1 for v in status.values() if v == "running")
                if running == 0 and (stop.is_set() or len(status) == len(jobs)):
                    break
                cond.wait(0.2)
    except BaseException as exc:  # Ctrl-C, or on_line failed here: stop every running script first
        stop.set()
        for t in threads:
            t.join()
        if isinstance(exc, KeyboardInterrupt):
            raise ScriptCancelled("script run interrupted") from None
        raise
    for t in threads:
        t.join()
    if fatal:
        raise fatal[0]
    if stop.is_set():
        for i in range(len(jobs)):
            if i not in status:
                state(i, "cancelled")
        raise ScriptCancelled("script run cancelled")
    failed = [r for r in results if r.status == "failed"]
    if failed:
        skipped = sum(1 for r in results if r.status == "skipped")
        names = "; ".join(f"{os.path.basename(r.job.path)} (step {r.job.step:02d}) failed: {r.message}"
                          for r in failed)
        raise ScriptFailed(names + (f"; {skipped} dependent script(s) not started" if skipped else ""))
    return results
