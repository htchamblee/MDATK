"""Planner step 'amber-snapshots': frames of an Amber trajectory as full restarts, for the steps that start from them.

A run that branches from a trajectory (quenches from a hold at high temperature, replicas from an equilibrated
run, umbrella windows) needs some of its frames as restart files of the whole system: no solvent stripped, so
the atom count matches the topology the next steps use.  This step writes them with cpptraj in one pass over the
trajectory, at fixed frames: evenly spaced (frame k * T / (N + 1) of T, k = 1 ... N, none at the ends: 50, 100
and 150 of 200 for N = 3) or the frame numbers given.  Nothing is picked by hand, so the same trajectory always
gives the same restarts.  Each restart is an output of its own (``s1``, ``s2`` ...) to wire into the
coordinates of the next steps; the topology passes through.  The script counts the trajectory's frames when it
runs (``cpptraj -tl``) and writes which frame went where.

The trajectory's files are read in the order they are connected, as one trajectory (frame numbers count on over
the files).  Its NetCDF frames hold coordinates and box but no velocities unless the MD stage wrote them
(``ntwv``): the steps that start from these restarts start with new velocities.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Tuple

from .base import PortValue, Tool, env_section, require_file, script_header, shell_quote
from .budget import Resources
from .registry import register
from .schema import GeneratedFile, Issue, Option, Port, Section

FINISHED = "snapshots written"
MAX_SNAPSHOTS = 100
_LABEL = re.compile(r"^[A-Za-z][A-Za-z0-9]{0,11}$")


def parse_frames(text: str) -> Tuple[List[int], List[str]]:
    """Frame numbers (1-based, as cpptraj counts) from '50, 100 150', and the items that are none."""
    frames, bad = [], []
    for item in re.split(r"[\s,;]+", text.strip()):
        if not item:
            continue
        if item.isdigit() and int(item) > 0:
            frames.append(int(item))
        else:
            bad.append(item)
    return frames, bad


def even_frames(total: int, count: int) -> List[int]:
    """The ``count`` evenly spaced frames of ``total`` (1-based), none at the ends: frame k * total / (count + 1)
    rounded half up, k = 1 ... count (the formula the script computes when it runs)."""
    return [(2 * k * total + count + 1) // (2 * (count + 1)) for k in range(1, count + 1)]


@register
class AmberSnapshotsTool(Tool):
    name = "amber-snapshots"
    label = "Amber · snapshots as restarts"
    category = "Amber"
    tag = "snapshots"
    description = ("Writes frames of a trajectory as full restarts (no solvent stripped) with cpptraj: N evenly "
                   "spaced frames or the frame numbers given, each an output of its own for the steps that start "
                   "from it (quenches, replicas, windows).")
    inputs = [Port("topology", "Topology (parm7)", ("parm7",),
                   tooltip="The topology of the whole system the trajectory was run with (an MD step's topology, "
                           "or its build's): the restarts keep every atom."),
              Port("trajectory", "Trajectory", ("nc",), multiple=True,
                   tooltip="An MD step's trajectory: the stages it passes on, in order, read as one trajectory "
                           "(frame numbers count on over the files). To take the frames of one stage only (a "
                           "hold), pass on that stage alone ('Pass the trajectory on' in its stage).")]
    sections = [
        Section("snapshots", "Snapshots", [
            Option("mode", "Frames", "radio", "even",
                   "Evenly spaced: N frames at k * T / (N + 1) of the trajectory's T frames (k = 1 ... N), none at "
                   "the ends: frames 50, 100 and 150 of 200 for N = 3; the script counts T when it runs. Frame "
                   "numbers: the frames given, counted from 1 over the whole trajectory.",
                   choices=[("even", "Evenly spaced"), ("list", "Frame numbers")]),
            Option("count", "Number of snapshots", "int", 3, "How many evenly spaced frames.", minimum=1,
                   maximum=MAX_SNAPSHOTS, requires={"mode": "even"}),
            Option("frames", "Frame numbers", "text", "50, 100, 150",
                   "The frames to write, counted from 1 over the whole trajectory (as cpptraj counts), "
                   "separated by commas or spaces. A frame beyond the trajectory's end stops the script.",
                   placeholder="50, 100, 150", requires={"mode": "list"}),
            Option("label", "Label", "text", "s",
                   "The snapshots are named <label>1, <label>2 ... in file names and output ports (s1, s2, s3).",
                   placeholder="s"),
        ], tooltip="Which frames become restarts."),
        env_section("module load Amber   or   conda activate AmberTools26"),
    ]

    # ------------------------------------------------------------------ settings
    @staticmethod
    def labels(s: Dict[str, Any]) -> List[str]:
        """The snapshot labels (s1, s2 ...): one per frame; none when the settings name no valid frame."""
        prefix = (s.get("label") or "s").strip() or "s"
        if s.get("mode") == "list":
            n = len(parse_frames(s.get("frames") or "")[0])
        else:
            n = int(s.get("count") or 0)
        n = max(0, min(n, MAX_SNAPSHOTS))
        return [f"{prefix}{k}" for k in range(1, n + 1)]

    def output_ports(self, s):
        ports = [Port("topology", "Topology (parm7)", ("parm7",),
                      tooltip="The input topology, passed on with the restarts.")]
        frames = parse_frames(s.get("frames") or "")[0] if s.get("mode") == "list" else []
        for k, label in enumerate(self.labels(s)):
            where = f"frame {frames[k]}" if frames else f"evenly spaced frame {k + 1} of {len(self.labels(s))}"
            ports.append(Port(f"restart_{label}", f"Restart {label} (rst7)", ("rst7",),
                              tooltip=f"The whole system at {where} of the trajectory."))
        return ports

    def output_values(self, s, ctx):
        out: Dict[str, PortValue] = {}
        top = ctx.value("topology")
        if top is not None and top.paths:
            out["topology"] = PortValue(list(top.paths), "parm7", dict(top.data))
        data = {"snapshot": True, "velocities": False}
        for label in self.labels(s):
            out[f"restart_{label}"] = PortValue([ctx.own(label, "rst7")], "rst7", dict(data, label=label))
        return out

    def describe(self, s):
        labels = self.labels(s)
        if s.get("mode") == "list":
            frames = parse_frames(s.get("frames") or "")[0]
            return f"frames {', '.join(map(str, frames))}" if frames else "no frames"
        return f"{len(labels)} evenly spaced frame{'s' if len(labels) != 1 else ''}"

    def resources(self, s):
        return ["ambertools", "cpptraj"]

    def programs(self, s):
        return [("cpptraj", r"(^|[\s;(&|])cpptraj\s")]

    def cluster_modules(self, s):
        return ["amber"]

    def run_resources(self, s):
        return Resources(1)

    def finish_marks(self, s, ctx):
        return [(ctx.own(self.tag, "txt"), FINISHED)]

    # ------------------------------------------------------------------ checks
    def check(self, s, ctx):
        out: List[Issue] = []
        prefix = (s["label"] or "").strip()
        if not _LABEL.match(prefix or "s"):
            out.append(Issue("error", "the label is letters and digits, starting with a letter (at most 12)",
                             ("label",)))
        if s["mode"] == "list":
            frames, bad = parse_frames(s["frames"])
            if bad:
                out.append(Issue("error", f"not frame numbers (whole numbers from 1): {', '.join(bad)}", ("frames",)))
            if not frames:
                out.append(Issue("error", "give the frame numbers to write", ("frames",)))
            elif len(frames) > MAX_SNAPSHOTS:
                out.append(Issue("error", f"at most {MAX_SNAPSHOTS} frames", ("frames",)))
            dup = sorted({f for f in frames if frames.count(f) > 1})
            if dup:
                out.append(Issue("warning", f"frame(s) {', '.join(map(str, dup))} written more than once",
                                 ("frames",)))
        traj = ctx.value("trajectory")
        if traj is None or not traj.paths:
            out.append(Issue("error", "connect the trajectory", ("input:trajectory",)))
        else:
            stages = ctx.data("trajectory").get("stages") or []
            what = f" of stage{'s' if len(stages) != 1 else ''} {', '.join(stages)}" if stages else ""
            if len(traj.paths) > 1:
                out.append(Issue("info", f"{len(traj.paths)} trajectory files{what}, read in order as one trajectory "
                                         "(frame numbers count on over the files)", ("input:trajectory",)))
            elif what:
                out.append(Issue("info", f"the trajectory{what}", ("input:trajectory",)))
        top = ctx.value("topology")
        if top is None or not top.paths:
            out.append(Issue("error", "connect the topology of the whole system", ("input:topology",)))
        elif top.data.get("box") is False:
            out.append(Issue("error", "the topology is a dry one (solvent stripped): the restarts keep every atom. "
                                      "Connect the topology of the whole system (the MD step's topology)",
                             ("input:topology",)))
        return out

    # ------------------------------------------------------------------ script
    def generate(self, s, ctx):
        n = ctx.name
        script, record = n(self.tag, "sh"), n(self.tag, "txt")
        labels = self.labels(s)
        files = [n(label, "rst7") for label in labels]
        trajs = ctx.inps("trajectory")
        top = ctx.inp("topology")
        notes = ["cpptraj writes frames of the trajectory as restarts of the whole system (no solvent stripped):"]
        if s["mode"] == "list":
            frames = parse_frames(s["frames"])[0][:MAX_SNAPSHOTS]
            notes.append("frames " + ", ".join(f"{f} ({lab})" for f, lab in zip(frames, labels)) + ".")
        else:
            notes.append(f"{len(labels)} evenly spaced frames, k * T / ({len(labels)} + 1) of T (k = 1 ... "
                         f"{len(labels)}), counted when the script runs.")
        sh = script_header("Amber · snapshots as restarts", ctx, s, script, notes)
        sh += [f"TOP={shell_quote(top)}", "TRAJ=("] + [f"  {shell_quote(t)}" for t in trajs] + [")", "",
               'command -v cpptraj >/dev/null 2>&1 || { echo "ERROR: cpptraj not found: load AmberTools (the '
               "step's Environment)\" >&2; exit 1; }",
               '[ -s "$TOP" ] || { echo "ERROR: topology $TOP not found" >&2; exit 1; }',
               'for t in "${TRAJ[@]}"; do [ -s "$t" ] || { echo "ERROR: trajectory $t not found" >&2; exit 1; }; '
               "done", "",
               "# the trajectory's frames (all its files, as one trajectory)",
               'ARGS=(); for t in "${TRAJ[@]}"; do ARGS+=(-y "$t"); done',
               'TOTAL=$(cpptraj -p "$TOP" "${ARGS[@]}" -tl | sed -n \'s/^Frames: *//p\' | tail -n 1)',
               'case "$TOTAL" in ""|*[!0-9]*) echo "ERROR: cpptraj could not count the frames of ${TRAJ[*]}" >&2; '
               "exit 1 ;; esac",
               'echo "trajectory: $TOTAL frames in ${#TRAJ[@]} file(s)"', ""]
        if s["mode"] == "list":
            sh += [f"FRAMES=({' '.join(map(str, frames))})"]
        else:
            count = len(labels)
            sh += [f"N={count}",
                   f'[ "$TOTAL" -gt "$N" ] || {{ echo "ERROR: $TOTAL frames: too few for $N evenly spaced '
                   'snapshots" >&2; exit 1; }',
                   "FRAMES=()",
                   'for k in $(seq 1 "$N"); do FRAMES+=($(( (2 * k * TOTAL + N + 1) / (2 * (N + 1)) ))); done']
        sh += ['for f in "${FRAMES[@]}"; do',
               '  [ "$f" -le "$TOTAL" ] || { echo "ERROR: frame $f is beyond the trajectory\'s $TOTAL frames" >&2; '
               "exit 1; }",
               "done",
               f"OUT=({' '.join(shell_quote(f) for f in files)})",
               f"LABELS=({' '.join(labels)})", "",
               "# one pass over the trajectory, one restart per frame",
               "{",
               '  for t in "${TRAJ[@]}"; do echo "trajin $t"; done',
               '  for i in "${!FRAMES[@]}"; do echo "trajout ${OUT[$i]} restart onlyframes ${FRAMES[$i]}"; done',
               '  echo "run"',
               f'}} | cpptraj -p "$TOP" > {shell_quote(n(self.tag, "out"))} 2>&1 || {{ echo "ERROR: cpptraj failed '
               f'(see {n(self.tag, "out")})" >&2; exit 1; }}', ""]
        sh += [require_file(f, "cpptraj") for f in files]
        sh += ["", f"{{ echo \"# snapshots of ${{TRAJ[*]}} ($TOTAL frames), topology $TOP\"",
               '  for i in "${!FRAMES[@]}"; do echo "${LABELS[$i]} frame ${FRAMES[$i]} ${OUT[$i]}"; done',
               f'  echo "# {FINISHED}"; }} > {shell_quote(record)}',
               f"cat {shell_quote(record)}", ""]
        return [GeneratedFile(script, "\n".join(sh), "run",
                              f"writes {len(files)} restart(s) of the whole system from the trajectory ({record})")]
