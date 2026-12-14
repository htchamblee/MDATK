"""DL7 against its NMR data: NOE distances, the L-thymidine's chi, the puckers of t4 and C12, the t4:A11 pair.

The measures are those of Bao, Xu & Huang, J. Chem. Theory Comput. 2026 (main text, Methods and Figure 4; SI Figures
S12-S14, Table S5), so that every arm can be set beside their published numbers:

- NOE: per pair, the effective distance r_eff = <r^-6>^(-1/6) over the frames, its 5-95 % range, the fraction of frames
  within the bounds and the RMS distance outside them (0 inside); over all pairs, the fraction of (pair, frame) values
  within the bounds and their RMS outside (the paper's "satisfied fraction" and "RMS": about 45 % and 0.6-0.7 A for
  DL7 with all three force fields).  A pair naming several protons on a side (the t4 methyl) uses the r^-6 mean of its
  proton pairs in each frame (--group sum: their r^-6 sum).
- H2' / H2'': by default named by their position, the same in every arm: H2'' is the C2' hydrogen cis to O3'
  (dihedral H-C2'-C3'-O3' within +/- 90 deg), as in D-DNA and, mirrored, in MDATK's L residues.  The paper's systems
  give t4 the opposite names (their hydrogens were placed as for a D thymidine); the report lists every residue whose
  topology names are swapped for the analysis.  --h2-names topology keeps the topology's names (the paper's
  convention for its own systems).
- chi of t4 (O4'-C1'-N1-C2, the raw L value) and of G3 / G5 (O4'-C1'-N9-C4): circular mean and the fraction within
  the NMR range (Figure S14: t4 150-183 deg, G3 / G5 238-244 deg).
- C2'-endo fraction of t4 and C12: pseudorotation phase P (Altona & Sundaralingam) in 180 +/- 90 deg for a D sugar,
  0 +/- 90 for an L one (shifted by 180, Table S5).  NMR: t4 100 %, C12 78 %.
- t4 N3 - A11 N1 distance (the Watson-Crick hydrogen bond; the paper's peak is near 2.9 A): median and fraction below
  3.2 A.

Every arm is reported pooled over its replicas and per replica (mean +/- standard deviation across replicas).

Usage: python3 dl7_analysis.py --noe dl7_noe_bounds.csv --arm NAME TOPOLOGY TRAJECTORIES [--arm ...]
       [--start N] [--step N] [--group mean|sum] [-o REPORT] [--table CSV]
TRAJECTORIES: commas or new lines (a custom script step's $MDATK_IN_ variable); one folder is one replica, its files
joined in the order given (the segments of a production run).  Residue numbers are DL7's: G1-G7 on the first strand,
C8-C14 on the second.  Needs MDAnalysis and numpy.
"""

import argparse
import csv
import math
import os
import sys

import numpy as np

T4, G3, G5, A11, C12 = 4, 3, 5, 11, 12
CHI_NMR = {"t4": (150.0, 183.0), "G3": (238.0, 244.0), "G5": (238.0, 244.0)}  # SI Figure S14, dashed lines
PUCKER_NMR = {"t4": 100.0, "C12": 78.0}  # SI Table S5, C2'-endo %
PAPER = {  # the paper's DL7 results with the unflipped force fields (mean +/- s.d. over replicas)
    "NOE satisfied": "about 45 % (C36, OL21, OL24)", "NOE RMS": "0.6-0.7 A",
    "t4 C2'-endo": "C36 99.51, OL21 99.92, OL24 100.00 %", "C12 C2'-endo": "C36 64.47, OL21 95.96, OL24 82.11 %",
    "t4 chi": "about 140-150 deg (C36 near 160)", "t4 N3-A11 N1": "peak near 2.9 A",
}


def paths(text):
    return [p.strip() for p in text.replace(",", "\n").splitlines() if p.strip()]


def replicas(text):
    groups = {}
    for p in paths(text):
        groups.setdefault(os.path.dirname(os.path.abspath(p)), []).append(p)
    return list(groups.values())


def read_noe(path):
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(line for line in fh if not line.startswith("#")):
            rows.append(dict(pair=r["pair"], res1=int(r["res1"]), atoms1=r["atoms1"].split(), res2=int(r["res2"]),
                             atoms2=r["atoms2"].split(), lower=float(r["lower"]), upper=float(r["upper"])))
    return rows


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - np.sum(b0 * b1n, axis=-1, keepdims=True) * b1n
    w = b2 - np.sum(b2 * b1n, axis=-1, keepdims=True) * b1n
    return np.degrees(np.arctan2(np.sum(np.cross(b1n, v) * w, axis=-1), np.sum(v * w, axis=-1)))


def phase(rings):
    """Pseudorotation phase (deg, 0-360) from nu0..nu4 (Altona & Sundaralingam)."""
    v0, v1, v2, v3, v4 = rings
    s = math.sin(math.radians(36.0)) + math.sin(math.radians(72.0))
    return np.degrees(np.arctan2((v4 + v1) - (v3 + v0), 2.0 * v2 * s)) % 360.0


class Replica:
    """The per-frame quantities of one replica."""

    def __init__(self, top, files, noe, start, step, group, h2="geometry"):
        import MDAnalysis as mda

        u = mda.Universe(top, list(files) if len(files) > 1 else files[0])
        self.name = files[0] if len(files) == 1 else f"{os.path.dirname(files[0]) or '.'} ({len(files)} segments)"
        u.trajectory[start]
        self.swapped = []
        rename = {}
        if h2 == "geometry":
            for resid in sorted({n[f"res{k}"] for n in noe for k in (1, 2)
                                 if any(a in ("H2'", "H2''") for a in n[f"atoms{k}"])}):
                got = {name: u.select_atoms(f"resid {resid} and name {name}") for name in
                       ("H2'", "H2''", "C2'", "C3'", "O3'")}
                if any(len(g) != 1 for g in got.values()):
                    continue
                cis = abs(float(dihedral(*(got[n].positions[0] for n in ("H2''", "C2'", "C3'", "O3'"))))) < 90.0
                if not cis:  # the topology's H2'' is trans to O3': the other proton is H2''
                    rename[(resid, "H2'")], rename[(resid, "H2''")] = "H2''", "H2'"
                    self.swapped.append(resid)
        need = {}

        def idx(resid, name):
            name = rename.get((resid, name), name)
            sel = u.select_atoms(f"resid {resid} and name {name}")
            if len(sel) != 1:
                raise SystemExit(f"ERROR: {top}: residue {resid} has {len(sel)} atoms named {name}")
            return need.setdefault((resid, name), len(need))

        pair_idx = []
        for n in noe:
            pair_idx.append([(idx(n["res1"], a), idx(n["res2"], b)) for a in n["atoms1"] for b in n["atoms2"]])
        ring = ("C4'", "O4'", "C1'", "C2'", "C3'")
        sugars = {r: [idx(r, a) for a in ring] for r in (T4, C12)}
        hand_atoms = {r: [idx(r, a) for a in ("C4'", "O4'", "C3'", "C5'")] for r in (T4, C12)}
        chis = {"t4": [idx(T4, a) for a in ("O4'", "C1'", "N1", "C2")],
                "G3": [idx(G3, a) for a in ("O4'", "C1'", "N9", "C4")],
                "G5": [idx(G5, a) for a in ("O4'", "C1'", "N9", "C4")]}
        hb = (idx(T4, "N3"), idx(A11, "N1"))
        order = sorted(need, key=need.get)
        atoms = sum((u.select_atoms(f"resid {r} and name {a}") for r, a in order[1:]),
                    u.select_atoms(f"resid {order[0][0]} and name {order[0][1]}"))
        xyz = np.array([atoms.positions.copy() for _ts in u.trajectory[start::step]])
        if not len(xyz):
            raise SystemExit(f"ERROR: {self.name}: no frame from frame {start}")
        self.frames = len(xyz)
        self.noe = []  # per pair: per-frame distance
        for pairs in pair_idx:
            inv6 = np.array([np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1) ** -6 for i, j in pairs])
            agg = inv6.sum(axis=0) if group == "sum" else inv6.mean(axis=0)
            self.noe.append(agg ** (-1.0 / 6.0))
        self.chi = {k: dihedral(*(xyz[:, i] for i in v)) % 360.0 for k, v in chis.items()}
        self.c2endo = {}
        self.hand = {}
        for r, label in ((T4, "t4"), (C12, "C12")):
            c4, o4, c3, c5 = (xyz[0, i] for i in hand_atoms[r])
            hand = "D" if np.dot(np.cross(o4 - c4, c3 - c4), c5 - c4) < 0 else "L"
            a = [xyz[:, i] for i in sugars[r]]
            rings = [dihedral(a[0], a[1], a[2], a[3]), dihedral(a[1], a[2], a[3], a[4]),
                     dihedral(a[2], a[3], a[4], a[0]), dihedral(a[3], a[4], a[0], a[1]),
                     dihedral(a[4], a[0], a[1], a[2])]
            p = phase(rings)
            south = (p >= 90.0) & (p < 270.0)
            self.c2endo[label] = 100.0 * float(np.mean(south if hand == "D" else ~south))
            self.hand[label] = hand
        self.hbond = np.linalg.norm(xyz[:, hb[0]] - xyz[:, hb[1]], axis=1)


def noe_stats(dist, lower, upper):
    out = np.maximum(lower - dist, 0.0) + np.maximum(dist - upper, 0.0)
    return dict(r_eff=float(np.mean(dist ** -6) ** (-1 / 6)), p5=float(np.percentile(dist, 5)),
                p95=float(np.percentile(dist, 95)), within=100.0 * float(np.mean(out == 0.0)),
                rms_out=float(np.sqrt(np.mean(out ** 2))), below=100.0 * float(np.mean(dist < lower)))


def overall(reps, noe):
    """Satisfied fraction and RMS outside over every (pair, frame) of the replicas."""
    outs = []
    for rep in reps:
        for n, d in zip(noe, rep.noe):
            outs.append(np.maximum(n["lower"] - d, 0.0) + np.maximum(d - n["upper"], 0.0))
    o = np.concatenate(outs)
    return 100.0 * float(np.mean(o == 0.0)), float(np.sqrt(np.mean(o ** 2)))


def circ_mean(values):
    v = np.radians(values)
    return math.degrees(math.atan2(np.sin(v).mean(), np.cos(v).mean())) % 360.0


def spread(values, digits=1):
    v = np.array(values, dtype=float)
    return f"{v.mean():.{digits}f} +/- {v.std(ddof=1):.{digits}f}" if len(v) > 1 else f"{v.mean():.{digits}f}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--noe", required=True, help="the NOE table (dl7_noe_bounds.csv)")
    ap.add_argument("--arm", nargs=3, action="append", required=True, metavar=("NAME", "TOPOLOGY", "TRAJECTORIES"))
    ap.add_argument("--start", type=int, default=0, help="first frame of each replica (0-based)")
    ap.add_argument("--step", type=int, default=1, help="every n-th frame")
    ap.add_argument("--group", choices=("mean", "sum"), default="mean",
                    help="several protons on a side (a methyl): r^-6 mean (default) or sum of the proton pairs")
    ap.add_argument("--h2-names", choices=("geometry", "topology"), default="geometry",
                    help="H2' / H2'' by position (H2'' cis to O3', every arm alike; default) or by the topology's "
                         "names")
    ap.add_argument("-o", "--output", default="dl7_analysis.txt")
    ap.add_argument("--table", default="dl7_noe.csv", help="per arm and pair: r_eff, 5-95 %%, within, RMS outside")
    args = ap.parse_args(argv)
    noe = read_noe(args.noe)
    lines = [f"DL7: {len(noe)} NOE pairs from {args.noe}; frames from {args.start} every {args.step}; "
             f"proton groups: r^-6 {args.group}; H2' / H2'' by {args.h2_names}", ""]
    rows = []
    summary = []
    for name, top, trajs in args.arm:
        reps = [Replica(top, files, noe, args.start, args.step, args.group, args.h2_names)
                for files in replicas(trajs)]
        if not reps:
            raise SystemExit(f"ERROR: arm {name}: no trajectories")
        lines.append(f"== {name}: {top}")
        for rep in reps:
            lines.append(f"   {rep.name}: {rep.frames} frames; hands t4 {rep.hand['t4']}, C12 {rep.hand['C12']}"
                         + (f"; H2' / H2'' names swapped by position in residue(s) {', '.join(map(str, rep.swapped))}"
                            if rep.swapped else ""))
        sat, rms = overall(reps, noe)
        per = [overall([r], noe) for r in reps]
        lines.append(f"   NOE: {sat:.1f} % of (pair, frame) within bounds (replicas {spread([p[0] for p in per])}),"
                     f" RMS outside {rms:.2f} A (replicas {spread([p[1] for p in per], 2)})")
        lines.append(f"   {'pair':16s} {'bounds':>11s} {'r_eff':>6s} {'5-95 %':>11s} {'within':>7s} {'below':>6s} "
                     f"{'RMS out':>7s}")
        for k, n in enumerate(noe):
            s = noe_stats(np.concatenate([r.noe[k] for r in reps]), n["lower"], n["upper"])
            lines.append(f"   {n['pair']:16s} {n['lower']:5.2f}-{n['upper']:<5.2f} {s['r_eff']:6.2f} "
                         f"{s['p5']:5.2f}-{s['p95']:<5.2f} {s['within']:6.1f}% {s['below']:5.1f}% {s['rms_out']:7.2f}")
            rows.append(dict(arm=name, pair=n["pair"], lower=n["lower"], upper=n["upper"],
                             **{k2: round(v, 4) for k2, v in s.items()}))
        chi = {k: np.concatenate([r.chi[k] for r in reps]) for k in CHI_NMR}
        for k, (lo, hi) in CHI_NMR.items():
            inside = 100.0 * float(np.mean((chi[k] >= lo) & (chi[k] <= hi)))
            lines.append(f"   chi {k}: mean {circ_mean(chi[k]):.1f} deg, {inside:.1f} % within the NMR {lo:g}-{hi:g} "
                         f"(replicas {spread([100 * np.mean((r.chi[k] >= lo) & (r.chi[k] <= hi)) for r in reps])} %)")
        for k, exp in PUCKER_NMR.items():
            lines.append(f"   C2'-endo {k}: {spread([r.c2endo[k] for r in reps])} % (NMR {exp:g} %)")
        hb = np.concatenate([r.hbond for r in reps])
        lines.append(f"   t4 N3 - A11 N1: median {np.median(hb):.2f} A, {100 * np.mean(hb < 3.2):.1f} % below 3.2 A")
        lines.append("")
        summary.append((name, sat, rms, circ_mean(chi["t4"]),
                        np.mean([r.c2endo["t4"] for r in reps]), np.mean([r.c2endo["C12"] for r in reps])))
    lines.append(f"{'arm':10s} {'NOE within':>11s} {'RMS out':>8s} {'t4 chi':>7s} {'t4 C2-endo':>11s} "
                 f"{'C12 C2-endo':>12s}")
    for name, sat, rms, chi4, p4, p12 in summary:
        lines.append(f"{name:10s} {sat:10.1f}% {rms:7.2f}A {chi4:6.1f}d {p4:10.1f}% {p12:11.1f}%")
    lines.append(f"{'NMR':10s} {'':>11s} {'':>8s} {'150-183':>7s} {100.0:10.1f}% {78.0:11.1f}%")
    lines.append("")
    lines.append("The paper (unflipped force fields): " + "; ".join(f"{k}: {v}" for k, v in PAPER.items()))
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(args.output, "w") as fh:
        fh.write(text)
    with open(args.table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
