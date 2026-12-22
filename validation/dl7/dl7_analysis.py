"""DL7 against its NMR data (Blommers, Tondelli & Garbesi, Biochemistry 1994): NOEs, non-NOEs, every sugar and every
glycosidic torsion.

- Observed NOEs (Table 4, dl7_noe_bounds.csv kind 'noe', 23 pairs), as Bao, Xu & Huang (J. Chem. Theory Comput.
  2026) evaluate them, so that every arm can be set beside their numbers: per pair the effective distance
  r_eff = <r^-6>^(-1/6) over the frames, its 5-95 % range, the fraction of frames within the bounds and the RMS distance
  outside them; over all pairs, the fraction of (pair, frame) values within the bounds and their RMS outside (theirs:
  about 45 % and 0.6-0.7 A for DL7 with all three force fields).
- Non-NOEs (Table 4, kind 'non-noe'; 41 used): pairs without a cross peak up to 500 ms of mixing, lower bound 4 A.  A
  pair is silent when its r_eff is at least 4 A; also the fraction of frames at 4 A or more.  Rows the table prints
  twice count once; two rows that contradict observed NOEs are left out (the CSV notes them).
- Every residue (Table 3, dl7_residues_nmr.csv): the S-type (C2'-endo) fraction against the NMR's x(S) range, and the
  glycosidic torsion chi (O4'-C1'-N9-C4, O4'-C1'-N1-C2; t4's raw L value) against the NMR range.  The pseudorotation
  phase P (Altona & Sundaralingam) is S-type in 180 +/- 90 deg for a D sugar, 0 +/- 90 for an L one.
- t4 N3 - A11 N1 (the Watson-Crick hydrogen bond): median and fraction below 3.2 A.
- Junction states.  Blommers et al. found the 31P resonances of P4 and P5 (the phosphates on either side of t4) and of
  one partner-strand phosphate about 1 ppm downfield, and read it as one of alpha / zeta trans there instead of the
  gauche(-) of every other phosphate.  Per phosphate: the rotamers of zeta and alpha (gauche(-), gauche(+), trans) and
  how often either is trans; the restraints across each phosphate split by that state; t4's H2' / H2'' restraints
  with the two protons named the other way (a check of that assignment); and a maximum-entropy reweighting of the
  frames to the restraints (all of them, and t4's only) at increasing strength, with the effective sample it leaves,
  the trans populations it implies and, at the strongest reweighting keeping 10 % of the frames, the free-energy
  change each phosphate's trans state would need.  A state the runs never visit cannot be reweighted into them.

A side naming several protons (the t4 methyl) uses the r^-6 mean of its proton pairs in each frame (--group sum: their
sum).  H2' / H2'' are named by position by default, the same in every arm: H2'' is the C2' hydrogen cis to O3'
(dihedral H-C2'-C3'-O3' within +/- 90 deg), as in D-DNA and, mirrored, in MDATK's L residues.  Blommers et al.
identify t4's H2' by its coupling sum (Table 3: 29.2 Hz, the D residues' H2' 28.0-29.7, H2'' 19.8-23.3); couplings do
not change in a mirror image, so their t4 H2' is the mirror image of a D H2'.  The paper's 2026 systems give t4 the
opposite names; the report lists every residue whose topology names are swapped.  --h2-names topology keeps them.

Every arm is reported pooled over its replicas and per replica (mean +/- standard deviation across replicas).

Usage: python3 dl7_analysis.py --arm NAME TOPOLOGY TRAJECTORIES [--arm ...] [--noe CSV] [--residues CSV]
       [--start N] [--step N] [--group mean|sum] [--h2-names geometry|topology] [-o REPORT] [--table CSV]
       [--junction-table CSV] [--maxent-limits L ...] [--no-junction]
TRAJECTORIES: commas or new lines (a custom script step's $MDATK_IN_ variable); one folder is one replica, its files
joined in the order given (the segments of a production run).  Residue numbers are DL7's: G1-G7 on the first strand,
C8-C14 on the second.  Needs MDAnalysis and numpy, and scipy for the junction analysis (--no-junction: without).
"""

import argparse
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
T4, A11 = 4, 11
PAPER = {  # Bao, Xu & Huang 2026, DL7 with the unflipped force fields
    "observed NOEs": "about 45 % within, RMS 0.6-0.7 A (C36, OL21, OL24)",
    "t4 S-type": "C36 99.51, OL21 99.92, OL24 100.00 %", "C12 S-type": "C36 64.47, OL21 95.96, OL24 82.11 %",
    "t4 chi": "about 140-150 deg (C36 near 160)", "t4 N3-A11 N1": "peak near 2.9 A",
}


# ------------------------------------------------------------------------------------------------ input
def paths(text):
    return [p.strip() for p in text.replace(",", "\n").splitlines() if p.strip()]


def replicas(text):
    groups = {}
    for p in paths(text):
        groups.setdefault(os.path.dirname(os.path.abspath(p)), []).append(p)
    return list(groups.values())


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def read_noe(path):
    """The restraints used: observed NOEs and non-NOEs, each pair once, without the rows the table notes as left out."""
    out, seen = [], set()
    for r in read_csv(path):
        if "left out" in (r.get("note") or ""):
            continue
        key = (r["pair"], r.get("kind", "noe"))
        if key in seen:
            continue
        seen.add(key)
        out.append(dict(pair=r["pair"], res1=int(r["res1"]), atoms1=r["atoms1"].split(), res2=int(r["res2"]),
                        atoms2=r["atoms2"].split(), lower=float(r["lower"]),
                        upper=float(r["upper"]) if r.get("upper") else math.inf, kind=r.get("kind", "noe")))
    return out


def read_residues(path):
    return [dict(res=int(r["res"]), name=r["name"],
                 xs=(float(r["xs_lower"]), float(r["xs_upper"])) if r["xs_lower"] else None,
                 chi=(float(r["chi_lower"]), float(r["chi_upper"])) if r["chi_lower"] else None)
            for r in read_csv(path)]


# ------------------------------------------------------------------------------------------------ geometry
def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - np.sum(b0 * b1n, axis=-1, keepdims=True) * b1n
    w = b2 - np.sum(b2 * b1n, axis=-1, keepdims=True) * b1n
    return np.degrees(np.arctan2(np.sum(np.cross(b1n, v) * w, axis=-1), np.sum(v * w, axis=-1)))


def step_torsions(res):
    """The backbone torsions around the phosphate between residue ``res`` and the next one, as (residue, atom)
    quadruples: epsilon and zeta of ``res``, alpha, beta and gamma of the next residue."""
    a, b = res, res + 1
    return {"epsilon": ((a, "C4'"), (a, "C3'"), (a, "O3'"), (b, "P")),
            "zeta": ((a, "C3'"), (a, "O3'"), (b, "P"), (b, "O5'")),
            "alpha": ((a, "O3'"), (b, "P"), (b, "O5'"), (b, "C5'")),
            "beta": ((b, "P"), (b, "O5'"), (b, "C5'"), (b, "C4'")),
            "gamma": ((b, "O5'"), (b, "C5'"), (b, "C4'"), (b, "C3'"))}


def phase(rings):
    """Pseudorotation phase (deg, 0-360) from nu0..nu4 (Altona & Sundaralingam)."""
    v0, v1, v2, v3, v4 = rings
    s = math.sin(math.radians(36.0)) + math.sin(math.radians(72.0))
    return np.degrees(np.arctan2((v4 + v1) - (v3 + v0), 2.0 * v2 * s)) % 360.0


class Replica:
    """The per-frame quantities of one replica."""

    def __init__(self, top, files, noe, residues, start=0, step=1, group="mean", h2="geometry"):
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
                if abs(float(dihedral(*(got[n].positions[0] for n in ("H2''", "C2'", "C3'", "O3'"))))) >= 90.0:
                    rename[(resid, "H2'")], rename[(resid, "H2''")] = "H2''", "H2'"  # its H2'' is trans to O3'
                    self.swapped.append(resid)
        need = {}

        def idx(resid, name):
            name = rename.get((resid, name), name)
            sel = u.select_atoms(f"resid {resid} and name {name}")
            if len(sel) != 1:
                raise SystemExit(f"ERROR: {top}: residue {resid} has {len(sel)} atoms named {name}")
            return need.setdefault((resid, name), len(need))

        pair_idx = [[(idx(n["res1"], a), idx(n["res2"], b)) for a in n["atoms1"] for b in n["atoms2"]] for n in noe]
        # the same restraints with t4's H2' / H2'' named the other way (a check of that assignment)
        other = {"H2'": "H2''", "H2''": "H2'"}

        def alt(res, name):
            return other.get(name, name) if res == T4 else name

        alt_idx = {k: [(idx(n["res1"], alt(n["res1"], a)), idx(n["res2"], alt(n["res2"], b)))
                       for a in n["atoms1"] for b in n["atoms2"]]
                   for k, n in enumerate(noe) if any(n[f"res{side}"] == T4 and set(n[f"atoms{side}"]) & set(other)
                                                     for side in (1, 2))}
        # the backbone torsions around every phosphate between consecutive residues of a strand
        tors_idx = {}
        for res in sorted(r["res"] for r in residues):
            if all(len(u.select_atoms(f"resid {rr} and name {a}")) == 1
                   for rr, a in ((res, "O3'"), (res + 1, "P"), (res + 1, "O5'"), (res + 1, "C5'"))):
                tors_idx[res] = {t: [idx(rr, a) for rr, a in atoms] for t, atoms in step_torsions(res).items()}
        ring = ("C4'", "O4'", "C1'", "C2'", "C3'")
        sugar, chi, hand_atoms = {}, {}, {}
        for r in residues:
            res = r["res"]
            purine = len(u.select_atoms(f"resid {res} and name N9")) == 1
            sugar[res] = [idx(res, a) for a in ring]
            hand_atoms[res] = [idx(res, a) for a in ("C4'", "O4'", "C3'", "C5'")]
            chi[res] = [idx(res, a) for a in (("O4'", "C1'", "N9", "C4") if purine else ("O4'", "C1'", "N1", "C2"))]
        hb = (idx(T4, "N3"), idx(A11, "N1"))
        order = sorted(need, key=need.get)
        atoms = sum((u.select_atoms(f"resid {r} and name {a}") for r, a in order[1:]),
                    u.select_atoms(f"resid {order[0][0]} and name {order[0][1]}"))
        xyz = np.array([atoms.positions.copy() for _ts in u.trajectory[start::step]])
        if not len(xyz):
            raise SystemExit(f"ERROR: {self.name}: no frame from frame {start}")
        self.frames = len(xyz)
        self.noe = []  # per restraint: per-frame distance
        for pairs in pair_idx:
            inv6 = np.array([np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1) ** -6 for i, j in pairs])
            self.noe.append((inv6.sum(axis=0) if group == "sum" else inv6.mean(axis=0)) ** (-1.0 / 6.0))
        self.chi = {res: dihedral(*(xyz[:, i] for i in v)) % 360.0 for res, v in chi.items()}
        self.south, self.hand = {}, {}
        for res, at in sugar.items():
            c4, o4, c3, c5 = (xyz[0, i] for i in hand_atoms[res])
            self.hand[res] = "D" if np.dot(np.cross(o4 - c4, c3 - c4), c5 - c4) < 0 else "L"
            a = [xyz[:, i] for i in at]
            p = phase([dihedral(a[0], a[1], a[2], a[3]), dihedral(a[1], a[2], a[3], a[4]),
                       dihedral(a[2], a[3], a[4], a[0]), dihedral(a[3], a[4], a[0], a[1]),
                       dihedral(a[4], a[0], a[1], a[2])])
            south = (p >= 90.0) & (p < 270.0)
            self.south[res] = south if self.hand[res] == "D" else ~south  # S-type of an L sugar: P shifted by 180
        self.hbond = np.linalg.norm(xyz[:, hb[0]] - xyz[:, hb[1]], axis=1)
        self.noe_alt = {}
        for k, pairs in alt_idx.items():
            inv6 = np.array([np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1) ** -6 for i, j in pairs])
            self.noe_alt[k] = (inv6.sum(axis=0) if group == "sum" else inv6.mean(axis=0)) ** (-1.0 / 6.0)
        self.torsions = {res: {t: dihedral(*(xyz[:, i] for i in v)) for t, v in tors.items()}
                         for res, tors in tors_idx.items()}


# ------------------------------------------------------------------------------------------------ measures
def outside(dist, lower, upper):
    return np.maximum(lower - dist, 0.0) + np.maximum(dist - upper, 0.0)


def noe_stats(dist, lower, upper=math.inf):
    out = outside(dist, lower, upper)
    return dict(r_eff=float(np.mean(dist ** -6) ** (-1 / 6)), p5=float(np.percentile(dist, 5)),
                p95=float(np.percentile(dist, 95)), within=100.0 * float(np.mean(out == 0.0)),
                rms_out=float(np.sqrt(np.mean(out ** 2))), below=100.0 * float(np.mean(dist < lower)))


def pooled(reps, noe, kind):
    """(fraction of (pair, frame) values within the bounds, RMS outside) over the restraints of a kind."""
    o = np.concatenate([outside(d, n["lower"], n["upper"]) for rep in reps for n, d in zip(noe, rep.noe)
                        if n["kind"] == kind])
    return 100.0 * float(np.mean(o == 0.0)), float(np.sqrt(np.mean(o ** 2)))


def silent(reps, noe):
    """Non-NOEs whose r_eff (all replicas) is at least their lower bound: (count, of)."""
    k = [i for i, n in enumerate(noe) if n["kind"] == "non-noe"]
    ok = sum(noe_stats(np.concatenate([r.noe[i] for r in reps]), noe[i]["lower"])["r_eff"] >= noe[i]["lower"]
             for i in k)
    return ok, len(k)


def circ_mean(values):
    v = np.radians(values)
    return math.degrees(math.atan2(np.sin(v).mean(), np.cos(v).mean())) % 360.0


def spread(values, digits=1):
    v = np.array(values, dtype=float)
    return f"{v.mean():.{digits}f} +/- {v.std(ddof=1):.{digits}f}" if len(v) > 1 else f"{v.mean():.{digits}f}"


def in_range(values, lo, hi):
    return 100.0 * float(np.mean((values >= lo) & (values <= hi)))


# ------------------------------------------------------------------------------------------------ junction
KT = 0.0019872 * 298.0  # kcal/mol at the runs' 298 K
# The phosphates Blommers et al. found about 1 ppm downfield (one of alpha / zeta trans instead of gauche(-)):
# P4 and P5, around the L residue, and one on the partner strand, which the text names once as C10-A11 and once
# as C12-G13 (both flagged).  Key: the residue before the phosphate.
NMR_TRANS = {3: "P4: NMR alpha or zeta trans", 4: "P5: NMR alpha or zeta trans",
             10: "P11: named in the text (C10-A11)", 12: "P13: named in the text (C12-G13)"}


def rotamer(phi):
    """gauche(+) [0, 120), trans (|phi| >= 120), gauche(-) (-120, 0): the raw value (an L residue's own torsions
    read mirrored: its gauche(-) is the mirror image of a D residue's gauche(+))."""
    phi = np.asarray(phi)
    return np.where(np.abs(phi) >= 120.0, "t", np.where(phi >= 0.0, "g+", "g-"))


def junction_state(tors):
    """Per frame: alpha or zeta of the phosphate trans (the state the NMR's 31P shifts indicate at P4 and P5)."""
    return (np.abs(tors["alpha"]) >= 120.0) | (np.abs(tors["zeta"]) >= 120.0)


def maxent(dists, noe, prior=None, limit=10.0):
    """Maximum-entropy weights of the frames (least change from ``prior``, uniform when None) under which every
    restraint's r^-6 average lies within its bounds: an observed NOE's <d^-6>^(-1/6) between its bounds, a non-NOE's
    at least its lower bound.  The dual problem with each Lagrange multiplier in [0, limit]: a restraint that no
    reweighting can meet stays violated instead of the weights collapsing onto a few frames.  Returns (weights,
    multipliers); needs scipy."""
    from scipy.optimize import minimize

    cols, bound = [], []
    for d, n in zip(dists, noe):
        s = np.asarray(d, dtype=float) ** -6
        if n["lower"] > 0:  # <d^-6> <= lower^-6
            cols.append(s * n["lower"] ** 6)
            bound.append(1.0)
        if math.isfinite(n["upper"]):  # <d^-6> >= upper^-6
            cols.append(-s * n["upper"] ** 6)
            bound.append(-1.0)
    h, b = np.array(cols).T, np.array(bound)
    frames = h.shape[0]
    logw0 = np.log(prior / prior.sum()) if prior is not None else np.full(frames, -math.log(frames))

    def dual(lam):
        a = logw0 - h @ lam
        top = a.max()
        z = np.exp(a - top)
        w = z / z.sum()
        return top + math.log(z.sum()) + lam @ b, b - h.T @ w

    fit = minimize(dual, np.zeros(len(b)), jac=True, method="L-BFGS-B", bounds=[(0.0, limit)] * len(b))
    a = logw0 - h @ fit.x
    w = np.exp(a - a.max())
    return w / w.sum(), fit.x


def weighted_stats(dist, w, lower, upper=math.inf):
    r_eff = float(np.sum(w * dist ** -6) ** (-1 / 6))
    out = outside(dist, lower, upper)
    return dict(r_eff=r_eff, within=100.0 * float(np.sum(w * (out == 0.0))))


def ess(w):
    """Kish effective sample size as a fraction of the frames."""
    return float(1.0 / np.sum(w ** 2) / len(w))


MIN_FRAMES = 10  # frames each state needs in the runs before a free-energy change is estimated
QUOTE_ESS = 0.10  # the free-energy changes are quoted at the strongest reweighting keeping this much of the frames


def ddg(p0, p1, frames, effective):
    """The free-energy change (kcal/mol) that turns a state's population ``p0`` in the runs (``frames`` frames) into
    ``p1`` after reweighting (``effective`` frames' worth): negative when the state must be lower in free energy.
    Returns (value or None, text).  Fewer than MIN_FRAMES frames in either state, or fewer effective frames after
    reweighting: no estimate.  A reweighted
    population closer to 0 or 1 than one effective frame is a bound (the reweighting emptied the state)."""
    if frames * p0 < MIN_FRAMES or frames * (1.0 - p0) < MIN_FRAMES:
        return None, ("never visited" if p0 == 0.0 else "always" if p0 == 1.0 else "too few frames")
    if effective < MIN_FRAMES:
        return None, "too few left"  # the reweighting rests on a handful of frames
    floor = 1.0 / effective
    bound = ""
    if p1 < floor:
        p1, bound = floor, ">"
    elif p1 > 1.0 - floor:
        p1, bound = 1.0 - floor, "<"
    value = -KT * math.log((p1 / (1.0 - p1)) / (p0 / (1.0 - p0)))
    return value, f"{bound}{value:+.2f}"


def junction_report(name, reps, noe, residues, limits):
    """Lines and table rows of the junction analysis of one arm."""
    names = {r["res"]: r["name"] for r in residues}
    steps = sorted(set.intersection(*(set(rep.torsions) for rep in reps)))
    lines, rows = ["   -- junction states (raw torsions; an L residue's own torsions read mirrored). NMR (31P shifts, "
                   "Blommers et al.): one of alpha / zeta trans at P4 and P5 and one partner-strand phosphate, both "
                   "trans being high in energy; gauche(-) at every other phosphate"], []
    lines.append(f"   {'phosphate':11s} {'zeta g-/g+/t %':>16s} {'alpha g-/g+/t %':>16s} {'both t %':>8s} "
                 f"{'eps t %':>7s} {'gamma g+/g-/t %':>16s} {'a or z trans %':>15s}  NMR")
    state = {}
    for res in steps:
        tors = {t: np.concatenate([rep.torsions[res][t] for rep in reps]) for t in reps[0].torsions[res]}
        st = junction_state(tors)
        state[res] = st
        per = [100.0 * float(np.mean(junction_state(rep.torsions[res]))) for rep in reps]

        def pct(t, order):
            c = rotamer(tors[t])
            return "/".join(f"{100.0 * float(np.mean(c == k)):.0f}" for k in order)

        label = f"{names[res]}-{names[res + 1]}"
        both = 100.0 * float(np.mean((np.abs(tors["alpha"]) >= 120.0) & (np.abs(tors["zeta"]) >= 120.0)))
        lines.append(f"   {label:11s} {pct('zeta', ('g-', 'g+', 't')):>16s} {pct('alpha', ('g-', 'g+', 't')):>16s} "
                     f"{both:8.0f} {100.0 * float(np.mean(rotamer(tors['epsilon']) == 't')):7.0f} "
                     f"{pct('gamma', ('g+', 'g-', 't')):>16s} {spread(per):>15s}  {NMR_TRANS.get(res, '')}")
        rows.append(dict(arm=name, item=f"{label} alpha or zeta trans", md=round(float(np.mean(st)) * 100, 3),
                         replicas=spread(per), reweighted="", ddg_kcal="", note=NMR_TRANS.get(res, "")))
    # the restraints across a phosphate, split by its state
    lines.append(f"   {'restraint':16s} {'kind':7s} {'across':>11s} {'trans frames':>12s} "
                 f"{'r_eff trans':>11s} {'within':>7s} {'r_eff other':>11s} {'within':>7s}")
    for k, n in enumerate(noe):
        lo, hi = sorted((n["res1"], n["res2"]))
        if hi != lo + 1 or lo not in state:
            continue
        d = np.concatenate([rep.noe[k] for rep in reps])
        st = state[lo]
        cells = []
        for sel in (st, ~st):
            if sel.any():
                s = noe_stats(d[sel], n["lower"], n["upper"])
                cells.append(f"{s['r_eff']:11.2f} {s['within']:6.1f}%")
            else:
                cells.append(f"{'-':>11s} {'-':>7s}")
        lines.append(f"   {n['pair']:16s} {n['kind']:7s} {names[lo] + '-' + names[hi]:>11s} "
                     f"{100.0 * float(np.mean(st)):11.1f}% {cells[0]} {cells[1]}")
    # t4's H2' / H2'' the other way round
    if reps[0].noe_alt:
        lines.append(f"   t4 H2' / H2'' named the other way: {'restraint':16s} {'r_eff as named':>14s} "
                     f"{'within':>7s} {'swapped':>8s} {'within':>7s}")
        for k in sorted(reps[0].noe_alt):
            n = noe[k]
            a = noe_stats(np.concatenate([rep.noe[k] for rep in reps]), n["lower"], n["upper"])
            b = noe_stats(np.concatenate([rep.noe_alt[k] for rep in reps]), n["lower"], n["upper"])
            lines.append(f"      {n['pair']:16s} ({n['kind']:7s}) {a['r_eff']:14.2f} {a['within']:6.1f}% "
                         f"{b['r_eff']:8.2f} {b['within']:6.1f}%")
    # maximum-entropy reweighting, at increasing strength, to every restraint and to t4's only
    dists = [np.concatenate([rep.noe[k] for rep in reps]) for k in range(len(noe))]
    obs = [k for k, n in enumerate(noe) if n["kind"] == "noe"]
    flagged = [res for res in steps if res in NMR_TRANS]
    sets = (("all", list(range(len(noe)))), ("t4", [k for k, n in enumerate(noe) if T4 in (n["res1"], n["res2"])]))
    chosen = {}
    for set_name, keys in sets:
        lines.append(f"   maximum-entropy reweighting to {'all ' if set_name == 'all' else ''}{len(keys)} restraints"
                     f"{' with t4' if set_name == 't4' else ''} (effective sample: frames' worth left; outside: "
                     f"restraints whose r^-6 mean is still out of bounds)")
        lines.append(f"   {'limit':>6s} {'eff. sample':>11s} {'NOE within':>10s} {'outside':>8s} "
                     + " ".join(f"{'trans ' + names[r] + '-' + names[r + 1]:>13s}" for r in flagged))
        md_cells = " ".join(f"{100.0 * float(np.mean(state[r])):12.1f}%" for r in flagged)
        md_within = np.mean([noe_stats(dists[k], noe[k]["lower"], noe[k]["upper"])["within"] for k in obs])
        md_out = sum(not noe[k]["lower"] <= noe_stats(dists[k], noe[k]["lower"])["r_eff"] <= noe[k]["upper"]
                     for k in keys)
        lines.append(f"   {'MD':>6s} {100.0:10.1f}% {md_within:9.1f}% {md_out:8d} {md_cells}")
        for lim in limits:
            w, _lam = maxent([dists[k] for k in keys], [noe[k] for k in keys], limit=lim)
            within = np.mean([weighted_stats(dists[k], w, noe[k]["lower"], noe[k]["upper"])["within"] for k in obs])
            out = sum(not noe[k]["lower"] * 0.995 <= weighted_stats(dists[k], w, noe[k]["lower"])["r_eff"]
                      <= noe[k]["upper"] * 1.005 for k in keys)
            cells = " ".join(f"{100.0 * float(np.sum(w * state[r])):12.1f}%" for r in flagged)
            lines.append(f"   {lim:6g} {100.0 * ess(w):10.1f}% {within:9.1f}% {out:8d} {cells}")
            if ess(w) >= QUOTE_ESS:
                chosen[set_name] = (lim, w, keys)
    # the free-energy changes at the strongest reweighting to t4's restraints that keeps QUOTE_ESS of the frames
    if "t4" not in chosen:
        lines.append(f"   no reweighting to t4's restraints keeps {100 * QUOTE_ESS:.0f} % of the frames: the runs do not "
                     "hold the ensemble the NMR describes (no free-energy estimate)")
        return lines, rows
    lim, w, keys = chosen["t4"]
    per = [maxent([rep.noe[k] for k in keys], [noe[k] for k in keys], limit=lim)[0] for rep in reps]
    lines.append(f"   at limit {lim:g} (the strongest reweighting to t4's restraints keeping {100 * QUOTE_ESS:.0f} % "
                 f"of the frames):")
    lines.append(f"   {'phosphate':11s} {'a or z trans: MD':>17s} {'reweighted':>11s} {'replicas':>15s} "
                 f"{'ddG (kcal/mol)':>15s}")
    for res in steps:
        p0 = float(np.mean(state[res]))
        p1 = float(np.sum(w * state[res]))
        reps_p1 = [100.0 * float(np.sum(wr * junction_state(r.torsions[res]))) for wr, r in zip(per, reps)]
        g, gtxt = ddg(p0, p1, len(w), ess(w) * len(w))
        label = f"{names[res]}-{names[res + 1]}"
        lines.append(f"   {label:11s} {100.0 * p0:16.1f}% {100.0 * p1:10.1f}% {spread(reps_p1):>15s} {gtxt:>15s}"
                     + (f"  {NMR_TRANS[res]}" if res in NMR_TRANS else ""))
        rows.append(dict(arm=name, item=f"{label} alpha or zeta trans (reweighted to t4, limit {lim:g})",
                         md=round(100.0 * p0, 3), replicas=spread(reps_p1), reweighted=round(100.0 * p1, 3),
                         ddg_kcal=round(g, 3) if g is not None else "", note=NMR_TRANS.get(res, "")))
    return lines, rows


# ------------------------------------------------------------------------------------------------ report
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--arm", nargs=3, action="append", required=True, metavar=("NAME", "TOPOLOGY", "TRAJECTORIES"))
    ap.add_argument("--noe", default=os.path.join(HERE, "dl7_noe_bounds.csv"), help="Table 4 (dl7_noe_bounds.csv)")
    ap.add_argument("--residues", default=os.path.join(HERE, "dl7_residues_nmr.csv"),
                    help="Table 3 (dl7_residues_nmr.csv)")
    ap.add_argument("--start", type=int, default=0, help="first frame of each replica (0-based)")
    ap.add_argument("--step", type=int, default=1, help="every n-th frame")
    ap.add_argument("--group", choices=("mean", "sum"), default="mean",
                    help="several protons on a side (a methyl): r^-6 mean (default) or sum of the proton pairs")
    ap.add_argument("--h2-names", choices=("geometry", "topology"), default="geometry",
                    help="H2' / H2'' by position (H2'' cis to O3', every arm alike; default) or by the topology's "
                         "names")
    ap.add_argument("-o", "--output", default="dl7_analysis.txt")
    ap.add_argument("--table", default="dl7_noe.csv", help="per arm and restraint: r_eff, 5-95 %%, within, RMS outside")
    ap.add_argument("--junction-table", default="dl7_junction.csv",
                    help="per arm and phosphate: alpha or zeta trans in the runs and reweighted, and the free-energy "
                         "change that would take")
    ap.add_argument("--maxent-limits", type=float, nargs="+", default=[0.1, 0.3, 1.0, 3.0, 10.0],
                    help="the strengths of the maximum-entropy reweighting: the largest Lagrange multiplier of each "
                         "(default 0.1 0.3 1 3 10)")
    ap.add_argument("--no-junction", action="store_true", help="leave out the junction analysis (needs scipy)")
    args = ap.parse_args(argv)
    noe = read_noe(args.noe)
    residues = read_residues(args.residues)
    n_obs = sum(n["kind"] == "noe" for n in noe)
    lines = [f"DL7 (Blommers, Tondelli & Garbesi 1994): {n_obs} observed NOEs and {len(noe) - n_obs} non-NOEs "
             f"(Table 4), {len(residues)} residues (Table 3); frames from {args.start} every {args.step}; proton "
             f"groups: r^-6 {args.group}; H2' / H2'' by {args.h2_names}", ""]
    rows, summary, junction_rows = [], [], []
    for name, top, trajs in args.arm:
        reps = [Replica(top, files, noe, residues, args.start, args.step, args.group, args.h2_names)
                for files in replicas(trajs)]
        if not reps:
            raise SystemExit(f"ERROR: arm {name}: no trajectories")
        lines.append(f"== {name}: {top}")
        for rep in reps:
            hands = "".join(rep.hand[r["res"]] for r in residues)
            lines.append(f"   {rep.name}: {rep.frames} frames; hands {hands}"
                         + (f"; H2' / H2'' names swapped by position in residue(s) {', '.join(map(str, rep.swapped))}"
                            if rep.swapped else ""))
        sat, rms = pooled(reps, noe, "noe")
        per = [pooled([r], noe, "noe") for r in reps]
        lines.append(f"   observed NOEs: {sat:.1f} % of (pair, frame) within bounds (replicas "
                     f"{spread([p[0] for p in per])}), RMS outside {rms:.2f} A "
                     f"(replicas {spread([p[1] for p in per], 2)})")
        quiet, of = silent(reps, noe)
        nsat, nrms = pooled(reps, noe, "non-noe")
        lines.append(f"   non-NOEs: {quiet} of {of} silent (r_eff >= 4 A); {nsat:.1f} % of (pair, frame) at 4 A or "
                     f"more, RMS below {nrms:.2f} A")
        lines.append(f"   {'restraint':16s} {'kind':7s} {'bounds':>11s} {'r_eff':>6s} {'5-95 %':>11s} {'within':>7s} "
                     f"{'below':>6s} {'RMS out':>7s}")
        for k, n in enumerate(noe):
            s = noe_stats(np.concatenate([r.noe[k] for r in reps]), n["lower"], n["upper"])
            bounds = f"{n['lower']:5.2f}-{n['upper']:<5.2f}" if math.isfinite(n["upper"]) else f">= {n['lower']:.2f}  "
            flag = "" if n["kind"] == "noe" or s["r_eff"] >= n["lower"] else "  <- would show a cross peak"
            lines.append(f"   {n['pair']:16s} {n['kind']:7s} {bounds:>11s} {s['r_eff']:6.2f} "
                         f"{s['p5']:5.2f}-{s['p95']:<5.2f} {s['within']:6.1f}% {s['below']:5.1f}% {s['rms_out']:7.2f}"
                         f"{flag}")
            rows.append(dict(arm=name, restraint=n["pair"], kind=n["kind"], lower=n["lower"],
                             upper=n["upper"] if math.isfinite(n["upper"]) else "",
                             **{k2: round(v, 4) for k2, v in s.items()}))
        lines.append(f"   {'residue':8s} {'hand':4s} {'S-type MD':>16s} {'NMR x(S)':>10s} {'chi mean':>8s} "
                     f"{'chi in NMR':>11s} {'NMR chi':>9s}")
        res_stats = {}
        for r in residues:
            res = r["res"]
            s_md = [100.0 * float(np.mean(rep.south[res])) for rep in reps]
            chi_all = np.concatenate([rep.chi[res] for rep in reps])
            chi_in = in_range(chi_all, *r["chi"]) if r["chi"] else float("nan")
            res_stats[r["name"]] = (float(np.mean(s_md)), chi_in, circ_mean(chi_all))
            xs = f"{100 * r['xs'][0]:.0f}-{100 * r['xs'][1]:.0f} %" if r["xs"] else ""
            nmr_chi = f"{r['chi'][0]:.0f}-{r['chi'][1]:.0f}" if r["chi"] else ""
            lines.append(f"   {r['name']:8s} {reps[0].hand[res]:4s} {spread(s_md) + ' %':>16s} {xs:>10s} "
                         f"{circ_mean(chi_all):8.1f} {chi_in:10.1f}% {nmr_chi:>9s}")
            rows.append(dict(arm=name, restraint=f"{r['name']} S-type / chi", kind="residue", lower="", upper="",
                             r_eff="", p5="", p95="", within=round(chi_in, 2), rms_out="",
                             below=round(float(np.mean(s_md)), 2)))
        hb = np.concatenate([r.hbond for r in reps])
        lines.append(f"   t4 N3 - A11 N1: median {np.median(hb):.2f} A, {100 * np.mean(hb < 3.2):.1f} % below 3.2 A")
        if not args.no_junction:
            jl, jr = junction_report(name, reps, noe, residues, args.maxent_limits)
            lines += jl
            junction_rows += jr
        lines.append("")
        summary.append((name, sat, rms, quiet, of, res_stats["t4"], res_stats["C12"]))
    lines.append(f"{'arm':10s} {'NOE within':>11s} {'RMS out':>8s} {'non-NOEs':>9s} {'t4 chi':>7s} {'t4 chi NMR':>11s} "
                 f"{'t4 S':>6s} {'C12 S':>6s}")
    for name, sat, rms, quiet, of, t4, c12 in summary:
        lines.append(f"{name:10s} {sat:10.1f}% {rms:7.2f}A {quiet:4d}/{of:<4d} {t4[2]:6.1f}d {t4[1]:10.1f}% "
                     f"{t4[0]:5.1f}% {c12[0]:5.1f}%")
    t4n = next(r for r in residues if r["name"] == "t4")
    c12n = next(r for r in residues if r["name"] == "C12")
    lines.append(f"{'NMR':10s} {'':>11s} {'':>8s} {'silent':>9s} {t4n['chi'][0]:3.0f}-{t4n['chi'][1]:<3.0f} {'':>11s} "
                 f"{100 * t4n['xs'][0]:.0f}-{100 * t4n['xs'][1]:.0f} "
                 f"{100 * c12n['xs'][0]:.0f}-{100 * c12n['xs'][1]:.0f}")
    lines.append("")
    lines.append("Bao, Xu & Huang 2026 (unflipped force fields): " + "; ".join(f"{k}: {v}" for k, v in PAPER.items()))
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(args.output, "w") as fh:
        fh.write(text)
    with open(args.table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    if junction_rows:
        with open(args.junction_table, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(junction_rows[0]))
            w.writeheader()
            w.writerows(junction_rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
