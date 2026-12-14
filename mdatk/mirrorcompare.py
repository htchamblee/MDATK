"""D against L: the same nucleic acid simulated as D and as L, compared after mapping L onto D (``mdatk
mirror-compare``).

A mirror-consistent force field gives an L ensemble that is the mirror image of the D ensemble.  The L runs are
mapped onto D by the sign rules of Bao, Xu & Huang (J. Chem. Theory Comput. 2026, doi:10.1021/acs.jctc.6c01864, SI
"Proof of the sign rule"): every torsion negated (phi' = -phi), so the pseudorotation phase computed from the negated
ring torsions is P + 180 degrees.  Mapped, L must look like D: every difference must be within the scatter between
replicas of one hand.  A larger one points to the set-up (names, hydrogens, templates, a parameter that depends on
the hand, the engine), not to sampling.

Per nucleotide and frame: alpha, beta, gamma, delta, epsilon, zeta (linked across residues only where O3'(i) and
P(i+1) are bonded), chi and P (Altona & Sundaralingam).  Per torsion, pooled over the nucleotides: the Jensen-Shannon
divergence (base 2, 0 to 1, 10-degree bins) between D and mapped L, against the largest divergence between two
replicas of one hand; the circular means; the C3'-endo / C2'-endo fractions (P in 0 +/- 90 / 180 +/- 90 degrees,
after mapping).  The hand of every residue is measured (the C4' centre) and a residue of the other hand than its run
is reported.

Replicas: each ``-d`` / ``-l`` value is a list of trajectories (commas or new lines, as a custom script step's
$MDATK_IN_ variables hold them; patterns such as run/*.dcd are expanded, sorted); its files are grouped by folder,
one folder one replica (one MD step), the files of a folder joined in the order given (the segments of a
production run).  The topology of a replica is the
hand's ``--d-top`` / ``--l-top``, else the single ``*_system_*.pdb`` of the folder (an OpenMM AMOEBA step's), else
its single ``.parm7`` / ``.prmtop``.  Needs MDAnalysis.
"""

from __future__ import annotations

import csv
import glob
import math
import os
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

TORSIONS = ("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "chi", "P")
BINS = np.linspace(0.0, 360.0, 37)  # 10-degree bins
O3_P_BOND = 2.0  # A: O3'(i)-P(i+1) of a bonded backbone (1.6 A)
SUGAR = ("C1'", "C2'", "C3'", "C4'", "O4'")


class MirrorCompareError(ValueError):
    """Unusable input (no trajectories, no topology, no nucleotides)."""


# ------------------------------------------------------------------------------------------------ input
def paths(text: str) -> List[str]:
    """The files of a list (commas or new lines); a pattern with * ? [ ] is expanded (sorted), else kept."""
    out: List[str] = []
    for p in (q.strip() for q in text.replace(",", "\n").splitlines()):
        if p:
            out += (sorted(glob.glob(p)) or [p]) if any(c in p for c in "*?[") else [p]
    return out


def replicas(values: Sequence[str]) -> List[List[str]]:
    """The replicas of one hand: each value's trajectories grouped by folder, in the order given."""
    out: List[List[str]] = []
    for value in values:
        groups: Dict[str, List[str]] = {}
        for p in paths(value):
            groups.setdefault(os.path.dirname(os.path.abspath(p)), []).append(p)
        out += list(groups.values())
    return out


def topology_of(trajectory: str, given: str = "") -> str:
    """The topology of a replica: ``given``, else the single *_system_*.pdb of its folder, else its single Amber
    topology."""
    if given:
        if not os.path.isfile(given):
            raise MirrorCompareError(f"topology not found: {given}")
        return given
    folder = os.path.dirname(os.path.abspath(trajectory))
    for pattern in ("*_system_*.pdb", "*.parm7", "*.prmtop"):
        found = sorted(glob.glob(os.path.join(folder, pattern)))
        if len(found) == 1:
            return found[0]
        if len(found) > 1:
            raise MirrorCompareError(f"{folder}: {len(found)} files {pattern}: give the topology (--d-top / --l-top)")
    raise MirrorCompareError(f"{folder}: no topology next to {os.path.basename(trajectory)} (an OpenMM step's "
                             "*_system_*.pdb or an Amber topology): give it with --d-top / --l-top")


# ------------------------------------------------------------------------------------------------ geometry
def dihedral(p0, p1, p2, p3):
    """Dihedral angles (degrees, -180..180) of four (frames, 3) arrays."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - np.sum(b0 * b1n, axis=-1, keepdims=True) * b1n
    w = b2 - np.sum(b2 * b1n, axis=-1, keepdims=True) * b1n
    x = np.sum(v * w, axis=-1)
    y = np.sum(np.cross(b1n, v) * w, axis=-1)
    return np.degrees(np.arctan2(y, x))


def nucleotides(universe) -> List[Tuple[str, int, Dict[str, int]]]:
    """[(label, resid, {atom name: index})] of the residues with a sugar, in the topology's order."""
    out = []
    for res in universe.residues:
        names = {a.name.replace("*", "'"): a.index for a in res.atoms}
        if all(n in names for n in SUGAR):
            atom = res.atoms[0]
            chain = getattr(atom, "chainID", "") if hasattr(atom, "chainID") else ""
            out.append((f"{chain or res.segid}:{res.resid} {res.resname}", int(res.resid), names))
    return out


def residue_torsions(nts, xyz) -> Tuple[Dict[str, np.ndarray], List[int]]:
    """({torsion: (frames, residues) degrees, NaN where undefined; 'nu': the ring torsions per residue}, the hand of
    every residue from the first frame's C4' centre: +1 D, -1 L, 0 unmeasured).  Consecutive residues are linked
    where O3'(i)-P(i+1) is bonded in the first frame."""
    n = len(nts)
    out: Dict[str, object] = {t: np.full((xyz.shape[0], n), np.nan) for t in TORSIONS}
    hands, rings = [], []
    for k, (_label, _resid, a) in enumerate(nts):
        def pos(name, r=a):
            return xyz[:, r[name]]

        def bonded(o3_res, p_res):
            return ("O3'" in o3_res and "P" in p_res
                    and float(np.linalg.norm(xyz[0, o3_res["O3'"]] - xyz[0, p_res["P"]])) < O3_P_BOND)

        prev = nts[k - 1][2] if k > 0 and bonded(nts[k - 1][2], a) else None
        nxt = nts[k + 1][2] if k + 1 < n and bonded(a, nts[k + 1][2]) else None
        if "C5'" in a:
            c4 = xyz[0, a["C4'"]]
            vol = float(np.dot(np.cross(xyz[0, a["O4'"]] - c4, xyz[0, a["C3'"]] - c4), xyz[0, a["C5'"]] - c4))
            hands.append(1 if vol < -0.5 else -1 if vol > 0.5 else 0)
        else:
            hands.append(0)
        if prev is not None and "O5'" in a and "C5'" in a:
            out["alpha"][:, k] = dihedral(xyz[:, prev["O3'"]], pos("P"), pos("O5'"), pos("C5'"))
        if all(x in a for x in ("P", "O5'", "C5'")):
            out["beta"][:, k] = dihedral(pos("P"), pos("O5'"), pos("C5'"), pos("C4'"))
        if all(x in a for x in ("O5'", "C5'")):
            out["gamma"][:, k] = dihedral(pos("O5'"), pos("C5'"), pos("C4'"), pos("C3'"))
        if all(x in a for x in ("C5'", "O3'")):
            out["delta"][:, k] = dihedral(pos("C5'"), pos("C4'"), pos("C3'"), pos("O3'"))
        if nxt is not None:
            out["epsilon"][:, k] = dihedral(pos("C4'"), pos("C3'"), pos("O3'"), xyz[:, nxt["P"]])
            if "O5'" in nxt:
                out["zeta"][:, k] = dihedral(pos("C3'"), pos("O3'"), xyz[:, nxt["P"]], xyz[:, nxt["O5'"]])
        base = ("N9", "C4") if "N9" in a else ("N1", "C2")
        if all(x in a for x in base):
            out["chi"][:, k] = dihedral(pos("O4'"), pos("C1'"), pos(base[0]), pos(base[1]))
        rings.append([dihedral(pos("C4'"), pos("O4'"), pos("C1'"), pos("C2'")),
                      dihedral(pos("O4'"), pos("C1'"), pos("C2'"), pos("C3'")),
                      dihedral(pos("C1'"), pos("C2'"), pos("C3'"), pos("C4'")),
                      dihedral(pos("C2'"), pos("C3'"), pos("C4'"), pos("O4'")),
                      dihedral(pos("C3'"), pos("C4'"), pos("O4'"), pos("C1'"))])
    out["nu"] = rings
    return out, hands


def mapped(torsions, hand: str) -> Dict[str, np.ndarray]:
    """The torsions of one run as D values (0-360): negated for an L run (phi' = -phi); P from the (mapped) ring
    torsions (Altona & Sundaralingam), so an L residue's P comes out as P + 180."""
    sign = 1.0 if hand == "D" else -1.0
    out = {t: (sign * torsions[t]) % 360.0 for t in TORSIONS if t != "P"}
    p = np.full_like(torsions["chi"], np.nan)
    s = math.sin(math.radians(36.0)) + math.sin(math.radians(72.0))
    for k, nu in enumerate(torsions["nu"]):
        v0, v1, v2, v3, v4 = (sign * x for x in nu)
        p[:, k] = np.degrees(np.arctan2((v4 + v1) - (v3 + v0), 2.0 * v2 * s))
    out["P"] = p % 360.0
    return out


def histogram(values) -> np.ndarray:
    v = values[np.isfinite(values)]
    h, _ = np.histogram(v, bins=BINS)
    return h / max(1, h.sum())


def jsd(p, q) -> float:
    """Jensen-Shannon divergence, base 2 (0: the same distribution, 1: disjoint)."""
    m = 0.5 * (p + q)

    def kl(a, b):
        mask = a > 0
        return float(np.sum(a[mask] * np.log2(a[mask] / b[mask])))

    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def circular_mean(values) -> float:
    v = np.radians(values[np.isfinite(values)])
    return math.degrees(math.atan2(np.sin(v).mean(), np.cos(v).mean())) % 360.0 if v.size else float("nan")


# ------------------------------------------------------------------------------------------------ runs
@dataclass
class Replica:
    hand: str
    files: List[str]
    topology: str
    torsions: Dict[str, np.ndarray]
    nucleotides: int
    frames: int
    other_hand: List[str] = field(default_factory=list)  # residues measured with the other hand
    unmeasured: List[str] = field(default_factory=list)

    @property
    def name(self) -> str:
        return self.files[0] if len(self.files) == 1 else \
            f"{os.path.dirname(self.files[0]) or '.'} ({len(self.files)} segments)"


def load(files: Sequence[str], hand: str, topology: str = "", start: int = 0, step: int = 1) -> Replica:
    """One replica: its trajectories joined, the nucleotides' torsions of the frames from ``start`` every ``step``,
    mapped onto D."""
    import MDAnalysis as mda

    top = topology_of(files[0], topology)
    try:
        u = mda.Universe(top, list(files) if len(files) > 1 else files[0])
    except Exception as exc:  # noqa: BLE001 - MDAnalysis raises many kinds for unreadable files
        raise MirrorCompareError(f"cannot read {', '.join(files)} with {top}: {exc}") from exc
    nts = nucleotides(u)
    if not nts:
        raise MirrorCompareError(f"{top}: no nucleotides (residues with C1', C2', C3', C4', O4')")
    idx = sorted({i for _l, _r, a in nts for i in a.values()})
    where = {i: j for j, i in enumerate(idx)}
    nts = [(label, r, {n: where[i] for n, i in a.items()}) for label, r, a in nts]
    sel = u.atoms[idx]
    xyz = np.array([sel.positions.copy() for _ts in u.trajectory[start::step]])
    if not len(xyz):
        raise MirrorCompareError(f"{', '.join(files)}: no frame from frame {start}")
    raw, hands = residue_torsions(nts, xyz)
    expect = 1 if hand == "D" else -1
    return Replica(hand, list(files), top, mapped(raw, hand), len(nts), xyz.shape[0],
                   [label for (label, _r, _a), h in zip(nts, hands) if h == -expect],
                   [label for (label, _r, _a), h in zip(nts, hands) if h == 0])


@dataclass
class Comparison:
    rows: List[Dict[str, object]]
    beyond: List[str]
    lines: List[str]

    @property
    def passed(self) -> bool:
        return not self.beyond


def compare(runs: Dict[str, List[Replica]]) -> Comparison:
    """The verdict per torsion: the D / mapped-L divergence against the largest divergence between two replicas of
    one hand."""
    rows, beyond, lines = [], [], []
    lines.append(f"{'torsion':8s} {'JSD D/L':>8s} {'repl. D':>8s} {'repl. L':>8s} {'mean D':>8s} {'mean L->D':>9s}"
                 "  verdict")
    for t in TORSIONS:
        hists = {h: [histogram(r.torsions[t]) for r in runs[h]] for h in runs}
        pooled = {h: np.concatenate([r.torsions[t].ravel() for r in runs[h]]) for h in runs}
        within = {h: max((jsd(a, b) for i, a in enumerate(hists[h]) for b in hists[h][i + 1:]), default=float("nan"))
                  for h in runs}
        cross = jsd(histogram(pooled["D"]), histogram(pooled["L"]))
        limits = [v for v in within.values() if np.isfinite(v)]
        ok = not limits or cross <= max(limits)
        means = {h: circular_mean(pooled[h]) for h in runs}
        if not ok:
            beyond.append(t)
        lines.append(f"{t:8s} {cross:8.4f} {within['D']:8.4f} {within['L']:8.4f} {means['D']:8.1f} {means['L']:9.1f}"
                     f"  {'within replica scatter' if ok else 'BEYOND replica scatter'}")
        rows.append(dict(torsion=t, jsd_d_l=round(cross, 5), replicas_d=round(within["D"], 5),
                         replicas_l=round(within["L"], 5), mean_d=round(means["D"], 2),
                         mean_l_mapped=round(means["L"], 2), within=ok))
    for h in runs:
        p = np.concatenate([r.torsions["P"].ravel() for r in runs[h]])
        p = p[np.isfinite(p)]
        c3 = float(np.mean((p < 90) | (p >= 270))) if p.size else float("nan")
        lines.append(f"pucker {h}{' (mapped)' if h == 'L' else ''}: C3'-endo {100 * c3:.1f} %, "
                     f"C2'-endo {100 * (1 - c3):.1f} %")
    if any(len(runs[h]) < 2 for h in runs):
        lines.append("note: fewer than two replicas of a hand: no replica scatter to compare with (every torsion "
                     "passes; the divergences are reported)")
    return Comparison(rows, beyond, lines)


# ------------------------------------------------------------------------------------------------ command
def add_arguments(p) -> None:
    p.add_argument("-d", "--d", dest="d", action="append", required=True, metavar="TRAJECTORIES",
                   help="trajectories of D runs (commas or new lines; one folder one replica, its files joined in "
                        "order); repeat for more")
    p.add_argument("-l", "--l", dest="l", action="append", required=True, metavar="TRAJECTORIES",
                   help="trajectories of L runs, as -d")
    p.add_argument("--d-top", default="", help="topology of the D runs (default: the *_system_*.pdb, else the single "
                                               ".parm7 / .prmtop, next to each trajectory)")
    p.add_argument("--l-top", default="", help="topology of the L runs, as --d-top")
    p.add_argument("--start", type=int, default=0, help="first frame of each replica (0-based; leave equilibration "
                                                        "out)")
    p.add_argument("--step", type=int, default=1, help="every n-th frame")
    p.add_argument("-o", "--output", help="the report (text; also printed)")
    p.add_argument("--table", help="the per-torsion table (CSV)")


def run(args, stdout=None, stderr=None) -> Tuple[int, Dict[str, object]]:
    """'mdatk mirror-compare': exit status 0 when every torsion is within the replica scatter, 1 otherwise."""
    stdout = stdout or sys.stdout
    stderr = stderr or sys.stderr
    if args.step < 1 or args.start < 0:
        raise MirrorCompareError("--start must be 0 or more and --step 1 or more")
    runs: Dict[str, List[Replica]] = {"D": [], "L": []}
    lines: List[str] = []
    for hand, values, top in (("D", args.d, args.d_top), ("L", args.l, args.l_top)):
        groups = replicas(values)
        if not groups:
            raise MirrorCompareError(f"no {hand} trajectories")
        for files in groups:
            rep = load(files, hand, top, args.start, args.step)
            runs[hand].append(rep)
            note = ""
            if rep.other_hand:
                note += f"; WARNING: not {hand} by the C4' centre: {', '.join(rep.other_hand[:12])}" + (
                    f" and {len(rep.other_hand) - 12} more" if len(rep.other_hand) > 12 else "")
            if rep.unmeasured:
                note += f"; hand not measured (no C5' or a flat centre): {len(rep.unmeasured)} residue(s)"
            lines.append(f"{hand} {rep.name}: {rep.nucleotides} nucleotides, {rep.frames} frames{note}")
    result = compare(runs)
    lines += [""] + result.lines + [""]
    lines.append("PASSED: D and mapped L agree within the scatter between replicas" if result.passed else
                 "FAILED: beyond the replica scatter: " + ", ".join(result.beyond))
    text = "\n".join(lines) + "\n"
    stdout.write(text)
    files = []
    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            fh.write(text)
        files.append(args.output)
    if args.table:
        with open(args.table, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(result.rows[0]))
            w.writeheader()
            w.writerows(result.rows)
        files.append(args.table)
    wrong = [r.name for h in runs for r in runs[h] if r.other_hand]
    if wrong:
        stderr.write(f"mirror-compare: WARNING: residues of the other hand in {', '.join(wrong)}\n")
    return (0 if result.passed else 1), {"files": files, "passed": result.passed, "beyond": result.beyond,
                                         "summary": lines[-1]}


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(prog="mirror-compare", description=__doc__.split("\n\n")[0])
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return run(args)[0]
    except MirrorCompareError as exc:
        sys.stderr.write(f"error: {exc}\n")
        return 2


if __name__ == "__main__":
    sys.exit(main())
