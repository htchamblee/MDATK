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
- H2' / H2'' named the other way, for t4 and for A11: each restraint either way, and every observed NOE and non-NOE
  pooled with that residue's names swapped.  A11's H2' / H2'' have no coupling sums in Table 3, so Blommers et al.
  could not tell them apart from couplings, and their intensities to C12 run opposite to B-DNA's (A11H2'-C12H6
  0.014, A11H2''-C12H6 0.001).  An assignment question, reported beside the scores as named, never instead of them.
- Couplings.  Every sugar's coupling sums (Table 3: Sigma 1' = J1'2' + J1'2'', Sigma 2' = J1'2' + J2'3' + |J2'2''|,
  Sigma 2'' = J1'2'' + J2''3' + |J2'2''|; Blommers et al.: +/- 1 Hz) from the frames: the four vicinal couplings by
  the Haasnoot-Altona Karplus relation (electronegativities and orientations of the substituents; |J2'2''| 14 Hz),
  averaged over the frames.  A test of t4's sugar and of the N / S mixtures of the others.
- 31P.  Each phosphate's downfield offset from its alpha-or-zeta-trans population (about 1.6 ppm for the whole
  population, Gorenstein's correlation as Heddi et al. 2006 calibrate it for BI -> BII; approximate), relative to the
  median of the phosphates Blommers et al. find in the narrow bulk; theirs: P4 at 1.4 ppm against about 0.4, P4, P5
  and the C10-A11 phosphate 0.6-1.0 ppm downfield (P5 and the C12-G13 phosphate overlap).
- Junction phosphates by rotamer pair.  Blommers et al. left two pairs of zeta / alpha open at each of P4 and P5 (one of
  the two trans).  The frames of each pair the runs visit are scored on their own (NOEs, t4's NOEs, t4's chi, R6 of all
  intensities and of t4's), so that the data can say which pair fits; the pair of the crystal structure 36LL is marked.
  Epsilon of t4 is compared with the NMR's trans.
- The junction rule.  The hand of the four zeta and alpha terms across P4 and P5 is read from the arm's parm7 (MDATK:
  zeta by the O3' side's sugar, alpha by the O5' side's; the paper: all D), and the runs are reweighted to the other
  rules with the energy difference of those four terms (the hand of the C3'-O3'-P-OP1 / OP2 terms, 0.04 kcal/mol at
  most, is left out): the effective sample, the pairs, P5's trans state, t4's epsilon and chi, the NOE scores and R6.
  It isolates the rule from t4's own (mirrored or not) torsions.
- Reweighting to the couplings.  Maximum-entropy weights of the frames under which every coupling sum lies within
  1 Hz of Table 3, alone and with every NOE restraint: how far the sugars' S fractions, the trans populations at
  P4-P6 and t4's chi must move, and the free-energy changes that implies, at the strongest reweighting that keeps
  10 % of the frames.
- Sugar pucker and phosphate state.  Each phosphate's alpha-or-zeta-trans population split by the pucker of the
  sugar on its 5' side (N, east 90-135, S 135-270, as a D sugar's phase; BII-type zeta trans needs a high delta),
  and the correlation of S with trans for the 5' and 3' sugars: whether an over-rigid S sugar (G5, Table 3's
  x(S) 0.65-1.0, nearly pure S in the runs) lets the trans state sit at P6, where the NMR has gauche.
- Intensities.  Table 4 also gives each NOE's intensity in the 200 ms NOESY (500 MHz, 25 C, D2O; scaled with the
  cytidine H5-H6 cross peaks).  The bounds are those intensities turned into distances (NOEFIT, -10 % / +25 %), and
  in every arm most misses are on the lower bounds.  The intensities themselves are compared with the full
  relaxation matrix of every non-exchangeable proton (spin diffusion included; rigid isotropic tumbling, the r^-6 of
  each pair averaged over the frames), with one fitted scale, at several correlation times (Blommers et al. used
  1.5 ns): R6 = sum |I_obs^(1/6) - (s I_calc)^(1/6)| / sum I_obs^(1/6), the sixth-root R of CORMA / MARDIGRAS, the
  linear R, and the correlation of the logarithms; with A11's H2' / H2'' as named and swapped; per NOE at the first
  correlation time; and the non-NOEs, computed at 500 ms on the same scale, against Table 4's weakest NOE (0.001).
  H2' / H2'' that resonate together (Table 2: A11 2.90 / 2.90, G3 2.62 / 2.69, G9, C14) make overlapping cross
  peaks whose split is not measured: 'degenerate' also scores each such pair of NOEs as one summed peak.
  No leakage term, and internal motion is taken as fast against tumbling: lower R6 is better, but the absolute value
  is a model's.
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
       [--junction-table CSV] [--maxent-limits L ...] [--no-junction] [--tau-c NS ...] [--detection I]
       [--intensity-table CSV] [--h2-table CSV] [--no-intensities] [--blocks N] [--blocks-table CSV]
TRAJECTORIES: commas or new lines (a custom script step's $MDATK_IN_ variable); one folder is one replica, its files
joined in the order given (the segments of a production run).  Residue numbers are DL7's: G1-G7 on the first strand,
C8-C14 on the second.  Needs MDAnalysis and numpy, and scipy for the junction analysis and the intensities
(--no-junction --no-intensities: without).
"""

import argparse
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
T4, A11 = 4, 11
N_RES = 14
# H2' / H2'' scored both ways: t4 (the L residue) and A11, whose H2' / H2'' have no coupling sums in Table 3 (so no
# stereospecific assignment from couplings) and whose intensities to C12 run opposite to B-DNA's
ALT_H2 = (T4, A11)
H2_SWAP = {"H2'": "H2''", "H2''": "H2'"}
# protons that exchange with the solvent: deuterated in the D2O NOESY of Table 4's non-exchangeable NOEs
EXCHANGEABLE = {"H1", "H3", "H21", "H22", "H41", "H42", "H61", "H62", "H5T", "H3T"}
# Blommers et al.: NOESY at 500 MHz, 25 C, 200 ms (Table 4's intensities, scaled with the cytidine H5-H6 cross
# peaks), non-NOEs: no cross peak up to 500 ms; their relaxation matrix used a correlation time of 1.5 ns
NMR_MHZ, MIX_NOE, MIX_LONGEST, TAU_C_PAPER = 500.0, 0.200, 0.500, 1.5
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
                        upper=float(r["upper"]) if r.get("upper") else math.inf, kind=r.get("kind", "noe"),
                        intensity=float(r["noe"]) if r.get("noe") else None))
    return out


def read_residues(path):
    return [dict(res=int(r["res"]), name=r["name"],
                 xs=(float(r["xs_lower"]), float(r["xs_upper"])) if r["xs_lower"] else None,
                 chi=(float(r["chi_lower"]), float(r["chi_upper"])) if r["chi_lower"] else None,
                 sums={k: float(r[c]) for k, c in (("1'", "sum1"), ("2'", "sum2"), ("2''", "sum2pp"))
                       if r.get(c)})
            for r in read_csv(path)]


def swap_h2(res, name, which):
    """``name`` of residue ``res`` with H2' / H2'' exchanged when ``res`` is ``which``."""
    return H2_SWAP.get(name, name) if res == which else name


def names_h2(n, which):
    """Whether restraint ``n`` names an H2' or H2'' of residue ``which``."""
    return any(n[f"res{side}"] == which and set(n[f"atoms{side}"]) & set(H2_SWAP) for side in (1, 2))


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


def read_dihedrals(path):
    """The dihedral terms of an Amber parm7 by atoms: {((residue, atom) x 4): [(k, periodicity, phase in degrees)]}
    for the first residues of the file (DL7's 14); None for another kind of topology."""
    with open(path, errors="replace") as fh:
        if not fh.readline().startswith("%VERSION"):
            return None
        data, name, width, kind = {}, None, 0, str
        for line in fh:
            if line.startswith("%FLAG"):
                name = line[5:].strip()
                name = name if name in ("ATOM_NAME", "RESIDUE_POINTER", "DIHEDRAL_FORCE_CONSTANT",
                                        "DIHEDRAL_PERIODICITY", "DIHEDRAL_PHASE", "DIHEDRALS_INC_HYDROGEN",
                                        "DIHEDRALS_WITHOUT_HYDROGEN") else None
                if name:
                    data[name] = []
            elif line.startswith("%FORMAT"):
                fmt = line[line.index("(") + 1:line.index(")")]
                letter = next(c for c in fmt if c.isalpha())
                width = int(fmt[fmt.index(letter) + 1:].split(".")[0])
                kind = {"a": str, "I": int, "i": int}.get(letter, float)
            elif name and not line.startswith("%"):
                text = line.rstrip("\n")
                data[name] += [kind(text[i:i + width]) for i in range(0, len(text), width) if text[i:i + width].strip()]
    first = data["RESIDUE_POINTER"][:N_RES + 1]
    last = first[N_RES] - 1 if len(first) > N_RES else len(data["ATOM_NAME"])
    key = [(sum(q <= i for q in first), data["ATOM_NAME"][i - 1].strip()) for i in range(1, last + 1)]
    terms = {}
    for flag in ("DIHEDRALS_INC_HYDROGEN", "DIHEDRALS_WITHOUT_HYDROGEN"):
        rows = data[flag]
        for r in range(0, len(rows), 5):
            i, j, k, m = (abs(v) // 3 for v in rows[r:r + 4])
            if rows[r + 3] < 0 or max(i, j, k, m) >= last:
                continue  # an improper, or beyond DL7
            t = rows[r + 4] - 1
            term = (data["DIHEDRAL_FORCE_CONSTANT"][t], int(round(data["DIHEDRAL_PERIODICITY"][t])),
                    math.degrees(data["DIHEDRAL_PHASE"][t]) % 360.0)
            atoms = tuple(key[a] for a in (i, j, k, m))
            terms.setdefault(min(atoms, atoms[::-1]), []).append(term)
    return terms


def mirrored(series):
    """A torsion series of the other hand: every phase negated."""
    return [(k, n, (-ph) % 360.0) for k, n, ph in series]


def same_series(a, b):
    a, b = (sorted((n, round(k, 4), round(ph % 360.0, 1) % 360.0) for k, n, ph in x if k) for x in (a, b))
    return len(a) == len(b) and all(p[0] == q[0] and abs(p[1] - q[1]) < 2e-3
                                    and abs((p[2] - q[2] + 180.0) % 360.0 - 180.0) < 0.2 for p, q in zip(a, b))


def torsion_energy(series, phi):
    """sum k (1 + cos(n phi - phase)), phi in degrees."""
    return sum(k * (1.0 + np.cos(np.radians(n * phi - ph))) for k, n, ph in series)


# The rules a force field can follow for the terms across the two junction phosphates of an L residue: the hand of
# (zeta, alpha) at G3-t4 (D -> L) and at t4-G5 (L -> D).  MDATK takes each term's hand from its inner oxygen's
# sugar: zeta from the O3' side, alpha from the O5' side.
JUNCTIONS = (T4 - 1, T4)
RULE_ORDER = tuple((res, t) for res in JUNCTIONS for t in ("zeta", "alpha"))
RULES = {"zeta by O3', alpha by O5' (MDATK)": ("D", "L", "L", "D"),
         "zeta by O5', alpha by O3' (the opposite)": ("L", "D", "D", "L"),
         "all D (the paper's typing)": ("D", "D", "D", "D"), "all L": ("L", "L", "L", "L")}


def junction_terms(terms):
    """The zeta and alpha terms at the two junction phosphates: {(residue, torsion): (own, D-hand, L-hand series)}, and
    the hands they have now.  The D-hand series is that of the D-D steps (all alike); None when the topology's
    junction terms are neither hand's (no rule can be named)."""
    out, hands = {}, []

    def series(res, t):
        atoms = step_torsions(res)[t]
        return terms.get(min(atoms, atoms[::-1]), [])

    for t in ("zeta", "alpha"):
        ref = [series(res, t) for res in range(1, N_RES) if res not in JUNCTIONS and series(res, t)]
        if not ref or any(not same_series(r, ref[0]) for r in ref):
            return None, None
        for res in JUNCTIONS:
            out[(res, t)] = (series(res, t), ref[0], mirrored(ref[0]))
    for res in JUNCTIONS:
        for t in ("zeta", "alpha"):
            own, d, l_ = out[(res, t)]
            hands.append("D" if same_series(own, d) else "L" if same_series(own, l_) else "?")
    return (None, None) if "?" in hands else (out, tuple(hands))


def phase(rings):
    """Pseudorotation phase (deg, 0-360) from nu0..nu4 (Altona & Sundaralingam)."""
    v0, v1, v2, v3, v4 = rings
    s = math.sin(math.radians(36.0)) + math.sin(math.radians(72.0))
    return np.degrees(np.arctan2((v4 + v1) - (v3 + v0), 2.0 * v2 * s)) % 360.0


class Replica:
    """The per-frame quantities of one replica."""

    def __init__(self, top, files, noe, residues, start=0, step=1, group="mean", h2="geometry", relax=True,
                 blocks=1, junction=None):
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
        # the same restraints with t4's, or A11's, H2' / H2'' named the other way (a check of those assignments)
        alt_idx = {res: {k: [(idx(n["res1"], swap_h2(n["res1"], a, res)), idx(n["res2"], swap_h2(n["res2"], b, res)))
                             for a in n["atoms1"] for b in n["atoms2"]]
                         for k, n in enumerate(noe) if names_h2(n, res)}
                   for res in ALT_H2}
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
        # the sugar's vicinal H-H couplings (Haasnoot-Altona): the four H-C-C-H fragments and their substituents
        coup_idx = {}
        for r in residues:
            res = r["res"]
            names = ("H1'", "H2'", "H2''", "H3'", "C1'", "C2'", "C3'", "C4'", "O3'", "O4'")
            if all(len(u.select_atoms(f"resid {res} and name {rename.get((res, n), n)}")) == 1 for n in names):
                glyco = "N9" if len(u.select_atoms(f"resid {res} and name N9")) == 1 else "N1"
                coup_idx[res] = {n: idx(res, n) for n in names + (glyco,)}
                coup_idx[res]["N"] = coup_idx[res][glyco]
        order = sorted(need, key=need.get)
        atoms = sum((u.select_atoms(f"resid {r} and name {a}") for r, a in order[1:]),
                    u.select_atoms(f"resid {order[0][0]} and name {order[0][1]}"))
        # every non-exchangeable proton, for the relaxation matrix: <r^-6> of each pair over the frames
        # DL7's own residues only: a solvated topology's water hydrogens (TIP3P H1 / H2) would make millions of pairs
        dl7 = " ".join(str(r["res"]) for r in residues)
        protons = u.select_atoms(f"resid {dl7} and name H*") if relax else None
        if protons is not None:
            protons = protons[[a.name not in EXCHANGEABLE and not a.name.startswith("HO") for a in protons]]
            self.rm_keys = [(int(a.resid), rename.get((int(a.resid), a.name), a.name)) for a in protons]
            iu = np.triu_indices(len(protons), 1)
        n_total = len(u.trajectory[start::step])
        nb = max(1, min(blocks, n_total))
        acc = np.zeros((nb, len(iu[0]))) if protons is not None else None  # per block: the sum of r^-6
        frames = []
        # the junction phosphates' rotamer pairs, and the weights of each frame under the other rules for their terms
        self.rm_pairs = {res: {} for res in JUNCTIONS if res in tors_idx}
        self.rule_dv = {r: [] for r in RULES} if junction else {}
        rule_acc = {r: np.zeros(len(iu[0])) for r in self.rule_dv} if protons is not None else {}
        quads = {(res, t): tors_idx[res][t] for res in self.rm_pairs for t in ("zeta", "alpha")}
        report = max(1, n_total // 10)
        print(f"{self.name}: reading {n_total} frames" + (f" ({len(protons)} protons)" if protons is not None else ""),
              file=sys.stderr, flush=True)
        for f, _ts in enumerate(u.trajectory[start::step]):
            if f and f % report == 0:
                print(f"   {self.name}: {f} / {n_total} frames", file=sys.stderr, flush=True)
            frames.append(atoms.positions.copy())
            here = {q: float(dihedral(*(frames[-1][i].astype(float) for i in v))) for q, v in quads.items()}
            if junction:  # each term's energy as run, in the D hand and in the L hand
                e = {q: [float(torsion_energy(series, here[q])) for series in junction[q]] for q in RULE_ORDER}
                for r, hands in RULES.items():
                    self.rule_dv[r].append(sum(e[q][1 if hand == "D" else 2] - e[q][0]
                                               for q, hand in zip(RULE_ORDER, hands)))
            if protons is not None:
                x = protons.positions
                inv6 = np.linalg.norm(x[iu[0]] - x[iu[1]], axis=1) ** -6
                acc[f * nb // n_total] += inv6
                for res, table in self.rm_pairs.items():
                    pair = (str(rotamer(here[(res, "zeta")])), str(rotamer(here[(res, "alpha")])))
                    cell = table.setdefault(pair, [np.zeros(len(iu[0])), 0])
                    cell[0] += inv6
                    cell[1] += 1
                for r, total in rule_acc.items():
                    total += math.exp(-self.rule_dv[r][-1] / KT) * inv6
        xyz = np.array(frames)
        if not len(xyz):
            raise SystemExit(f"ERROR: {self.name}: no frame from frame {start}")
        self.rm_s, self.rm_keys, self.rm_blocks = None, getattr(self, "rm_keys", None), []
        self.block_of = (np.arange(len(xyz)) * nb // len(xyz)) if len(xyz) else np.zeros(0, int)
        if protons is not None:
            def square(v):
                m = np.zeros((len(protons), len(protons)))
                m[iu] = v
                return m + m.T

            self.rm_pairs = {res: {pair: (square(m), n) for pair, (m, n) in table.items()}
                             for res, table in self.rm_pairs.items()}
            self.rm_rules = {r: square(m) for r, m in rule_acc.items()}  # sums of w r^-6; the weights: rule_dv
            counts = np.bincount(self.block_of, minlength=nb)
            self.rm_s = square(acc.sum(axis=0) / len(xyz))
            self.rm_blocks = [square(acc[b] / counts[b]) for b in range(nb)]
        self.frames = len(xyz)
        self.rule_dv = {r: np.array(v) for r, v in self.rule_dv.items()}
        self.noe = []  # per restraint: per-frame distance
        for pairs in pair_idx:
            inv6 = np.array([np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1) ** -6 for i, j in pairs])
            self.noe.append((inv6.sum(axis=0) if group == "sum" else inv6.mean(axis=0)) ** (-1.0 / 6.0))
        self.chi = {res: dihedral(*(xyz[:, i] for i in v)) % 360.0 for res, v in chi.items()}
        self.south, self.hand, self.phase = {}, {}, {}
        for res, at in sugar.items():
            c4, o4, c3, c5 = (xyz[0, i] for i in hand_atoms[res])
            self.hand[res] = "D" if np.dot(np.cross(o4 - c4, c3 - c4), c5 - c4) < 0 else "L"
            a = [xyz[:, i] for i in at]
            p = phase([dihedral(a[0], a[1], a[2], a[3]), dihedral(a[1], a[2], a[3], a[4]),
                       dihedral(a[2], a[3], a[4], a[0]), dihedral(a[3], a[4], a[0], a[1]),
                       dihedral(a[4], a[0], a[1], a[2])])
            south = (p >= 90.0) & (p < 270.0)
            self.south[res] = south if self.hand[res] == "D" else ~south  # S-type of an L sugar: P shifted by 180
            self.phase[res] = p if self.hand[res] == "D" else (p + 180.0) % 360.0  # as a D sugar's
        self.hbond = np.linalg.norm(xyz[:, hb[0]] - xyz[:, hb[1]], axis=1)
        self.couplings = {res: sugar_couplings({n: xyz[:, i] for n, i in at.items()}) for res, at in coup_idx.items()}
        self.noe_alt = {res: {} for res in alt_idx}  # residue -> restraint -> per-frame distance
        for res, table in alt_idx.items():
            for k, pairs in table.items():
                inv6 = np.array([np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1) ** -6 for i, j in pairs])
                self.noe_alt[res][k] = (inv6.sum(axis=0) if group == "sum" else inv6.mean(axis=0)) ** (-1.0 / 6.0)
        self.torsions = {res: {t: dihedral(*(xyz[:, i] for i in v)) for t, v in tors.items()}
                         for res, tors in tors_idx.items()}


# ------------------------------------------------------------------------------------------------ couplings
# Haasnoot, de Leeuw & Altona (Tetrahedron 1980) for an H-C-C-H fragment with three non-hydrogen substituents:
# J = P1 cos^2(phi) + P2 cos(phi) + P3 + sum_i dchi_i (P4 + P5 cos^2(xi_i phi + P6 |dchi_i|))
KARPLUS = (13.70, -0.73, 0.00, 0.56, -2.47, 16.9)
# Huggins electronegativity differences to H, each less 0.14 times those of its own (beta) substituents
DCHI = {"O4'": 1.3 - 0.14 * 0.4, "N": 0.85 - 0.14 * 0.8, "C3'": 0.4 - 0.14 * 1.7, "C1'": 0.4 - 0.14 * 2.15,
        "O3'": 1.3, "C4'": 0.4 - 0.14 * 1.7}
GEMINAL = 14.0  # Hz, |J(H2',H2'')|: part of the sums Sigma 2' and Sigma 2'' (as Altona's sums are written)


def karplus(phi, subs):
    """J (Hz) per frame from the H-C-C-H torsion ``phi`` (degrees) and substituents [(dchi, xi per frame)].  xi is
    -1 for a substituent at +120 degrees from the coupled proton on its own carbon (seen from that carbon), +1 at
    -120: the sign that gives the C2'-endo pattern of Altona (J1'2' about 10, J1'2'' 6, J2'3' 6, J2''3' 1 Hz) and the
    same couplings for a mirror image."""
    c = np.cos(np.radians(phi))
    out = KARPLUS[0] * c ** 2 + KARPLUS[1] * c + KARPLUS[2]
    for dchi, xi in subs:
        out = out + dchi * (KARPLUS[3] + KARPLUS[4] * np.cos(np.radians(xi * phi + KARPLUS[5] * abs(dchi))) ** 2)
    return out


def _xi(subst, own, other, h_other, phi):
    psi = dihedral(subst, own, other, h_other)
    return np.where(((psi - phi + 180.0) % 360.0 - 180.0) > 0, -1.0, 1.0)


def sugar_couplings(a):
    """The four vicinal couplings of a 2'-deoxyribose per frame (atoms by name: per-frame coordinates; 'N' the
    glycosidic N): J1'2', J1'2'', J2'3', J2''3' (Hz)."""
    out = {}
    for h2 in ("H2'", "H2''"):
        phi = dihedral(a["H1'"], a["C1'"], a["C2'"], a[h2])
        subs = [(DCHI["O4'"], _xi(a["O4'"], a["C1'"], a["C2'"], a[h2], phi)),
                (DCHI["N"], _xi(a["N"], a["C1'"], a["C2'"], a[h2], phi)),
                (DCHI["C3'"], _xi(a["C3'"], a["C2'"], a["C1'"], a["H1'"], phi))]
        out[f"1'{h2[1:]}"] = karplus(phi, subs)
        phi = dihedral(a[h2], a["C2'"], a["C3'"], a["H3'"])
        subs = [(DCHI["C1'"], _xi(a["C1'"], a["C2'"], a["C3'"], a["H3'"], phi)),
                (DCHI["O3'"], _xi(a["O3'"], a["C3'"], a["C2'"], a[h2], phi)),
                (DCHI["C4'"], _xi(a["C4'"], a["C3'"], a["C2'"], a[h2], phi))]
        out[f"{h2[1:]}3'"] = karplus(phi, subs)
    return out


def coupling_sums(j):
    """Altona's sums (Hz): Sigma 1' = J1'2' + J1'2'', Sigma 2' = J1'2' + J2'3' + |J2'2''|, Sigma 2'' = J1'2'' +
    J2''3' + |J2'2''|, from the frames' mean couplings (couplings average linearly)."""
    m = {k: float(np.mean(v)) for k, v in j.items()}
    return {"1'": m["1'2'"] + m["1'2''"], "2'": m["1'2'"] + m["2'3'"] + GEMINAL,
            "2''": m["1'2''"] + m["2''3'"] + GEMINAL}


SUM_ERROR = 1.0  # Hz, Blommers et al.'s error of a sum


def frame_sums(j):
    """Per-frame coupling sums (Hz) from per-frame couplings: Sigma 1', 2', 2''."""
    return {"1'": j["1'2'"] + j["1'2''"], "2'": j["1'2'"] + j["2'3'"] + GEMINAL,
            "2''": j["1'2''"] + j["2''3'"] + GEMINAL}


REWEIGHT_SUGARS = ("G1", "G5", "G7", "G13", "C6", "C10", "t4")  # the sugars the couplings question


def coupling_reweighting_report(name, reps, noe, residues, limits):
    """Maximum-entropy reweighting of the frames to the coupling sums (each within Table 3's 1 Hz), alone and with
    every NOE restraint: the effective sample, how many sums and NOEs then fit, the S fractions of the sugars the
    couplings question, the trans populations at P4, P5 and P6, and t4's chi in the NMR range.  At the strongest
    reweighting keeping 10 % of the frames, the free-energy changes those shifts imply.  A state the runs hardly
    visit cannot be reweighted into them."""
    names = {r["res"]: r["name"] for r in residues}
    sums = []  # (label, per-frame values, NMR value)
    for r in residues:
        res = r["res"]
        if res not in reps[0].couplings:
            continue
        per_frame = frame_sums({k: np.concatenate([rep.couplings[res][k] for rep in reps]) for k in
                                reps[0].couplings[res]})
        for k, nmr in r["sums"].items():
            sums.append((f"{r['name']} {k}", per_frame[k], nmr))
    if not sums:
        return [], []
    linear = [(v, nmr - SUM_ERROR, nmr + SUM_ERROR) for _l, v, nmr in sums]
    dists = [np.concatenate([rep.noe[k] for rep in reps]) for k in range(len(noe))]
    obs = [k for k, n in enumerate(noe) if n["kind"] == "noe"]
    south = {names[res]: np.concatenate([rep.south[res] for rep in reps]) for res in reps[0].south}
    state = {res: np.concatenate([junction_state(rep.torsions[res]) for rep in reps]) for res in (3, 4, 5)
             if res in reps[0].torsions}
    t4 = next((r for r in residues if r["name"] == "t4"), None)
    chi_in = (np.concatenate([(rep.chi[T4] >= t4["chi"][0]) & (rep.chi[T4] <= t4["chi"][1]) for rep in reps])
              if t4 and t4["chi"] else None)
    sugars = [s_ for s_ in REWEIGHT_SUGARS if s_ in south]
    trans_cols = [f"P{res + 1}" for res in state]

    def measures(w):
        fit = [abs(float(np.sum(w * v)) - nmr) for _l, v, nmr in sums]
        within = int(sum(d <= SUM_ERROR for d in fit))
        rms = float(np.sqrt(np.mean(np.square(fit))))
        noe_within = float(np.mean([weighted_stats(dists[k], w, noe[k]["lower"], noe[k]["upper"])["within"]
                                    for k in obs]))
        s_pct = [100.0 * float(np.sum(w * south[s_])) for s_ in sugars]
        tr = [100.0 * float(np.sum(w * state[res])) for res in state]
        chi = 100.0 * float(np.sum(w * chi_in)) if chi_in is not None else float("nan")
        return within, rms, noe_within, s_pct, tr, chi

    head = (f"   {'limit':>6s} {'eff.':>6s} {'sums ok':>7s} {'RMS Hz':>6s} {'NOE in':>6s} "
            + " ".join(f"{s_ + ' S':>6s}" for s_ in sugars) + " " + " ".join(f"{c + ' t':>6s}" for c in trans_cols)
            + f" {'t4 chi':>6s}")

    def row(label, w):
        within, rms, nw, s_pct, tr, chi = measures(w)
        return (f"   {label:>6s} {100.0 * ess(w):5.1f}% {within:3d}/{len(sums):<3d} {rms:6.2f} {nw:5.1f}% "
                + " ".join(f"{v:5.1f}%" for v in s_pct) + " " + " ".join(f"{v:5.1f}%" for v in tr) + f" {chi:5.1f}%")

    frames = len(dists[0])
    uniform = np.full(frames, 1.0 / frames)
    lines = [f"   -- maximum-entropy reweighting to the {len(sums)} coupling sums (each within {SUM_ERROR:g} Hz of "
             "Table 3), alone and with every NOE restraint: effective sample, sums within 1 Hz, NOE within, S "
             "fractions, alpha-or-zeta trans at P4-P6 (NMR: P4 and P5 trans, P6 gauche), t4's chi in the NMR range"]
    rows, chosen = [], {}
    for set_name, use_noe in (("couplings", False), ("couplings + NOEs", True)):
        lines.append(f"   to the {set_name}:")
        lines.append(head)
        lines.append(row("MD", uniform))
        for lim in limits:
            w, _lam = maxent(dists if use_noe else [], noe if use_noe else [], limit=lim, linear=linear)
            lines.append(row(f"{lim:g}", w))
            if ess(w) >= QUOTE_ESS:
                chosen[set_name] = (lim, w)
    for set_name, (lim, w) in chosen.items():
        within, rms, nw, s_pct, tr, chi = measures(w)
        _w0, _r0, _n0, s0, t0, c0 = measures(uniform)
        parts = []
        for label, p0, p1 in list(zip([s_ + " S" for s_ in sugars], s0, s_pct)) + list(zip(trans_cols, t0, tr)):
            g, text = ddg(p0 / 100.0, p1 / 100.0, frames, ess(w) * frames)
            parts.append(f"{label} {p0:.1f} -> {p1:.1f} % ({text})")
            rows.append(dict(arm=name, item=f"{label} (reweighted to the {set_name}, limit {lim:g})",
                             md=round(p0, 3), replicas="", reweighted=round(p1, 3),
                             ddg_kcal=round(g, 3) if g is not None else "", note="couplings"))
        lines.append(f"   to the {set_name}, limit {lim:g} (the strongest keeping {100 * QUOTE_ESS:.0f} % of the "
                     f"frames): " + "; ".join(parts))
    return lines, rows


def couplings_report(name, reps, residues):
    """Every residue's coupling sums from the frames against Table 3 (Blommers et al.: +/- 1 Hz)."""
    lines = [f"   -- sugar couplings (Haasnoot-Altona, |J2'2''| {GEMINAL:g} Hz): Sigma 1' / 2' / 2'' (Hz), MD against "
             f"Table 3 (+/- {SUM_ERROR:g} Hz)",
             f"   {'residue':8s} {'MD 1-prime':>11s} {'NMR':>5s} {'MD 2-prime':>11s} {'NMR':>5s} {'MD 2-dprime':>12s} "
             f"{'NMR':>5s}"]
    rows, dev = [], []
    for r in residues:
        res = r["res"]
        if res not in reps[0].couplings:
            continue
        pooled_j = {k: np.concatenate([rep.couplings[res][k] for rep in reps]) for k in reps[0].couplings[res]}
        md = coupling_sums(pooled_j)
        per = {k: [coupling_sums(rep.couplings[res])[k] for rep in reps] for k in md}
        cells = []
        for k in ("1'", "2'", "2''"):
            nmr = r["sums"].get(k)
            flag = "" if nmr is None or abs(md[k] - nmr) <= SUM_ERROR else "*"
            cells.append(f"{spread(per[k]) + flag:>11s} {(f'{nmr:.1f}' if nmr is not None else '-'):>5s}")
            if nmr is not None:
                dev.append(md[k] - nmr)
            rows.append(dict(arm=name, restraint=f"{r['name']} sum {k}", kind="coupling",
                             lower=round(nmr - SUM_ERROR, 2) if nmr is not None else "",
                             upper=round(nmr + SUM_ERROR, 2) if nmr is not None else "", r_eff=round(md[k], 3),
                             p5="", p95="", within="", rms_out="", below=""))
        lines.append(f"   {r['name']:8s} " + " ".join(cells))
    if dev:
        dev = np.array(dev)
        lines.append(f"   {int(np.sum(np.abs(dev) <= SUM_ERROR))} of {len(dev)} sums within {SUM_ERROR:g} Hz; RMS "
                     f"deviation {np.sqrt(np.mean(dev ** 2)):.2f} Hz, mean {dev.mean():+.2f} Hz (* outside)")
    return lines, rows, (int(np.sum(np.abs(dev) <= SUM_ERROR)), len(dev), float(np.sqrt(np.mean(dev ** 2)))) if len(
        dev) else None


# ------------------------------------------------------------------------------------------------ phosphorus
# 31P: a phosphate with alpha or zeta trans resonates downfield of one with both gauche(-) (Gorenstein); about 1.6 ppm
# for the whole population (BI -> BII, Heddi et al. 2006), here applied to either torsion trans: an approximate,
# one-parameter model, for the pattern rather than the values.  Blommers et al.: most resonances near 0.4 ppm, P4 at
# 1.4, P4, P5 and the C10-A11 phosphate 0.6-1.0 ppm downfield (P5 and the C12-G13 phosphate overlap)
P_TRANS_PPM = 1.6
P_DOWNFIELD = {3: "P4 (1.4 ppm: +1.0)", 4: "P5 (+0.6-1.0, or P13)", 10: "P11 (+0.6-1.0)"}


def phosphorus_report(name, reps, residues):
    """Each phosphate's predicted downfield offset from its alpha-or-zeta-trans population, relative to the median
    of the phosphates the NMR puts in the narrow bulk."""
    names = {r["res"]: r["name"] for r in residues}
    steps = [res for res in sorted(reps[0].torsions)]
    if not steps:
        return [], [], None
    trans = {res: float(np.mean(np.concatenate([junction_state(rep.torsions[res]) for rep in reps]))) for res in steps}
    bulk = [res for res in steps if res not in P_DOWNFIELD and res != 12]
    ref = float(np.median([P_TRANS_PPM * trans[res] for res in bulk]))
    lines = [f"   -- 31P (approximate: {P_TRANS_PPM:g} ppm x the alpha-or-zeta-trans population, relative to the "
             "median of the bulk phosphates; NMR: the bulk in a narrow band near 0.4 ppm, P4 +1.0, P5 or P13 and "
             "P11 +0.6-1.0)",
             f"   {'phosphate':11s} {'trans %':>8s} {'offset ppm':>10s}  NMR"]
    rows = []
    for res in steps:
        off = P_TRANS_PPM * trans[res] - ref
        nmr = P_DOWNFIELD.get(res, "P13: overlaps P5" if res == 12 else "bulk")
        lines.append(f"   {names[res] + '-' + names[res + 1]:11s} {100 * trans[res]:7.1f}% {off:+10.2f}  {nmr}")
        rows.append(dict(arm=name, restraint=f"P{res + 1} ({names[res]}-{names[res + 1]}) 31P offset", kind="31P",
                         lower="", upper="", r_eff=round(off, 3), p5="", p95="", within=round(100 * trans[res], 2),
                         rms_out="", below=""))
    spread_bulk = max(P_TRANS_PPM * trans[r] for r in bulk) - min(P_TRANS_PPM * trans[r] for r in bulk)
    lines.append(f"   the bulk phosphates span {spread_bulk:.2f} ppm (NMR: a narrow band); P4 "
                 f"{P_TRANS_PPM * trans[3] - ref:+.2f}, P5 {P_TRANS_PPM * trans[4] - ref:+.2f}, P11 "
                 f"{P_TRANS_PPM * trans[10] - ref:+.2f} ppm")
    return lines, rows, (spread_bulk, P_TRANS_PPM * trans[3] - ref, P_TRANS_PPM * trans[4] - ref,
                         P_TRANS_PPM * trans[10] - ref)


# ------------------------------------------------------------------------------------------------ sugar and phosphate
# pseudorotation classes of a sugar (its phase as a D sugar's): N (C3'-endo side), east (O4'-endo / C1'-exo,
# 90-135), S (C2'-endo side, 135-270)
PUCKER_BINS = (("N", lambda p: (p < 90.0) | (p >= 270.0)), ("east", lambda p: (p >= 90.0) & (p < 135.0)),
               ("S", lambda p: (p >= 135.0) & (p < 270.0)))
MIN_BIN = 200  # frames: fewer in a class, and its trans population is not quoted


def pucker_phosphate_report(name, reps, residues):
    """Each phosphate's alpha-or-zeta-trans population split by the pucker of the sugar on its 5' side (the sugar
    whose delta and epsilon lead into it: BII-type zeta trans needs a high delta), and the 3' side for comparison;
    with the phi correlation of 'S' and 'trans' over the frames.  Does an over-rigid S sugar let the trans state
    sit where the NMR has gauche (G5 -> P6)?"""
    names = {r["res"]: r["name"] for r in residues}
    steps = [res for res in sorted(reps[0].torsions) if res in reps[0].phase and res + 1 in reps[0].phase]
    if not steps:
        return [], []
    lines = [f"   -- sugar pucker and phosphate state: alpha or zeta trans by the pucker of the 5' sugar (N, east "
             f"90-135, S 135-270, as a D sugar's phase); '-' where a class has fewer than {MIN_BIN} frames; 5S % "
             "and phi (the correlation of the 5' and 3' sugar's S with trans over the frames) take S as 90-270, "
             "east included, as the rest of the report does",
             f"   {'phosphate':11s} {'5S %':>6s} {'N frames':>8s} {'trans|N':>8s} {'trans|east':>10s} "
             f"{'trans|S':>8s} {'phi 5':>6s} {'phi 3':>6s} {'5 phase':>8s}"]
    rows = []
    for res in steps:
        trans = np.concatenate([junction_state(rep.torsions[res]) for rep in reps])
        p5 = np.concatenate([rep.phase[res] for rep in reps])
        p3 = np.concatenate([rep.phase[res + 1] for rep in reps])
        cells, out = [], {}
        for label, test in PUCKER_BINS:
            sel = test(p5)
            out[label] = (100.0 * float(np.mean(trans[sel])) if sel.sum() >= MIN_BIN else None, int(sel.sum()))
            cells.append(f"{out[label][0]:.1f}%" if out[label][0] is not None else "-")

        def phi(sugar):
            south = ((sugar >= 90.0) & (sugar < 270.0)).astype(float)
            t = trans.astype(float)
            return float(np.corrcoef(south, t)[0, 1]) if south.std() > 0 and t.std() > 0 else float("nan")

        label = f"{names[res]}-{names[res + 1]}"
        s_pct = 100.0 * float(np.mean((p5 >= 90.0) & (p5 < 270.0)))
        lines.append(f"   {label:11s} {s_pct:5.1f}% {out['N'][1]:8d} {cells[0]:>8s} {cells[1]:>10s} {cells[2]:>8s} "
                     f"{phi(p5):+6.2f} {phi(p3):+6.2f} {circ_mean(p5):7.1f}d")
        phi5 = phi(p5)
        rows.append(dict(arm=name, restraint=f"P{res + 1} ({label}) trans by 5' pucker", kind="pucker-phosphate",
                         lower="", upper="", r_eff=round(phi5, 4) if math.isfinite(phi5) else "",
                         p5=round(s_pct, 2), p95=out["N"][1],
                         within=round(out["S"][0], 2) if out["S"][0] is not None else "", rms_out="",
                         below=round(out["N"][0], 2) if out["N"][0] is not None else ""))
    return lines, rows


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


def h2_report(name, reps, noe):
    """t4's and A11's H2' / H2'' named the other way: each restraint either way, and the observed NOEs and
    non-NOEs pooled with that residue's names swapped."""
    lines, rows = [], []
    for res in ALT_H2:
        alt = reps[0].noe_alt.get(res) or {}
        if not alt:
            continue
        label = "t4" if res == T4 else "A11"
        lines.append(f"   {label} H2' / H2'' named the other way: {'restraint':16s} {'r_eff as named':>14s} "
                     f"{'within':>7s} {'swapped':>8s} {'within':>7s}")
        for k in sorted(alt):
            n = noe[k]
            a = noe_stats(np.concatenate([rep.noe[k] for rep in reps]), n["lower"], n["upper"])
            b = noe_stats(np.concatenate([rep.noe_alt[res][k] for rep in reps]), n["lower"], n["upper"])
            lines.append(f"      {n['pair']:16s} ({n['kind']:7s}) {a['r_eff']:14.2f} {a['within']:6.1f}% "
                         f"{b['r_eff']:8.2f} {b['within']:6.1f}%")
        swapped = [_SwappedReplica(rep, res) for rep in reps]
        for kind in ("noe", "non-noe"):
            sat0, rms0 = pooled(reps, noe, kind)
            sat1, rms1 = pooled(swapped, noe, kind)
            what = "observed NOEs" if kind == "noe" else "non-NOEs"
            lines.append(f"      {what} with {label}'s swapped: {sat1:.1f} % within (as named {sat0:.1f} %), "
                         f"RMS outside {rms1:.2f} A (as named {rms0:.2f} A)")
            rows.append(dict(arm=name, item=f"{what}, {label} H2'/H2'' swapped", as_named=round(sat0, 2),
                             swapped=round(sat1, 2), rms_as_named=round(rms0, 3), rms_swapped=round(rms1, 3)))
    return lines, rows


class _SwappedReplica:
    """A replica's restraint distances with one residue's H2' / H2'' names exchanged."""

    def __init__(self, rep, res):
        self.noe = [rep.noe_alt[res].get(k, d) for k, d in enumerate(rep.noe)]


# ------------------------------------------------------------------------------------------------ relaxation matrix
def noesy(s, tau_c, tau_m, mhz=NMR_MHZ):
    """NOESY intensities (fractions of each proton's equilibrium magnetisation) at mixing time ``tau_m`` (s) of the
    protons whose mean r^-6 (Å^-6) matrix is ``s``: the full relaxation matrix (spin diffusion included) of rigid
    isotropic tumbling with correlation time ``tau_c`` (s), the r^-6 averaged over the frames (internal motion fast
    against tumbling).  No leakage term: the protons' own relaxation by other nuclei is left out."""
    from scipy.linalg import expm

    gamma, hbar, mu = 2.6752e8, 1.0546e-34, 1e-7
    w = 2.0 * math.pi * mhz * 1e6
    q = 0.1 * mu ** 2 * gamma ** 4 * hbar ** 2 * s * 1e60  # Å^-6 -> m^-6
    j0, j1, j2 = tau_c, 1.5 * tau_c / (1 + (w * tau_c) ** 2), 6.0 * tau_c / (1 + 4 * (w * tau_c) ** 2)
    r = q * (j2 - j0)
    np.fill_diagonal(r, (q * (j0 + 2 * j1 + j2)).sum(axis=1))
    return expm(-r * tau_m)


def intensity_rows(noe):
    """The observed NOEs of Table 4 between non-exchangeable protons, with their intensities (Table 4's 'NOE')."""
    return [(k, n) for k, n in enumerate(noe) if n["kind"] == "noe" and n.get("intensity") is not None
            and not set(n["atoms1"] + n["atoms2"]) & EXCHANGEABLE]


def calc_intensity(a, index, n, swap=None, group="mean"):
    """Computed cross-peak intensity of restraint ``n``: over its proton pairs, the mean (``group`` 'mean': per proton,
    as a normalised volume) or the sum ('sum': a methyl's three protons in one peak); None when a proton is missing."""
    total, count = 0.0, 0
    for x in n["atoms1"]:
        for y in n["atoms2"]:
            i = index.get((n["res1"], swap_h2(n["res1"], x, swap) if swap else x))
            j = index.get((n["res2"], swap_h2(n["res2"], y, swap) if swap else y))
            if i is None or j is None:
                return None
            total += a[i, j]
            count += 1
    return total / count if group == "mean" else total


def r_factors(obs, calc):
    """With one fitted scale s (the geometric mean of observed / computed): (R^(1/6) = sum |I_obs^(1/6) -
    (s I_calc)^(1/6)| / sum I_obs^(1/6), the sixth-root R of CORMA / MARDIGRAS that weighs errors like distances;
    the linear R = sum |I_obs - s I_calc| / sum I_obs; s; the correlation of the logarithms; the linear R on Table
    4's own scale, s = 1)."""
    obs, calc = np.asarray(obs), np.maximum(np.asarray(calc), 1e-12)
    scale = float(np.exp(np.mean(np.log(obs) - np.log(calc))))
    r6 = float(np.sum(np.abs(obs ** (1 / 6) - (scale * calc) ** (1 / 6))) / np.sum(obs ** (1 / 6)))
    r_lin = float(np.sum(np.abs(obs - scale * calc)) / np.sum(obs))
    corr = float(np.corrcoef(np.log(obs), np.log(calc))[0, 1]) if len(obs) > 2 else float("nan")
    return dict(r6=r6, r=r_lin, scale=scale, corr=corr, r_table=float(np.sum(np.abs(obs - calc)) / np.sum(obs)))


BLANK = dict(r6="", r6_replicas="", r="", scale="", log_corr="", r_table_scale="", r6_degenerate="",
             log_corr_degenerate="", r6_a11_swapped="", r_a11_swapped="", log_corr_a11_swapped="")
# H2' / H2'' that resonate together (Blommers et al., Table 2; within 0.1 ppm): their cross peaks overlap, so the split
# of an intensity between the two is not measured.  Scored as one peak: the observed sum against the computed sum.
DEGENERATE_H2 = {3: (2.62, 2.69), 9: (2.62, 2.62), 11: (2.90, 2.90), 14: (2.19, 2.19)}


def degenerate_items(items):
    """The intensity rows with every pair of rows that differ only in a degenerate H2' / H2'' merged into one:
    [(label, [rows])]."""
    out, done = [], set()
    for k, n in items:
        if k in done:
            continue
        group = [n]
        for side in (1, 2):
            res, atoms = n[f"res{side}"], n[f"atoms{side}"]
            if res in DEGENERATE_H2 and len(atoms) == 1 and atoms[0] in H2_SWAP:
                twin = next(((k2, m) for k2, m in items if k2 != k and m[f"res{side}"] == res
                             and m[f"atoms{side}"] == [H2_SWAP[atoms[0]]]
                             and m[f"res{3 - side}"] == n[f"res{3 - side}"]
                             and m[f"atoms{3 - side}"] == n[f"atoms{3 - side}"]), None)
                if twin:
                    group.append(twin[1])
                    done.add(twin[0])
        done.add(k)
        label = n["pair"] if len(group) == 1 else n["pair"].replace("H2''", "H2'").replace("H2'", "H2'+H2''", 1)
        out.append((label, group))
    return out


def intensity_report(name, reps, noe, tau_cs, detection, group="mean"):
    """Table 4's 200 ms intensities against the full relaxation matrix of the frames' mean r^-6 (pooled, and per
    replica), for each correlation time, with A11's H2' / H2'' as named and swapped; per restraint at the first
    correlation time; and the non-NOEs at 500 ms, on the fitted scale, against ``detection``."""
    if reps[0].rm_s is None:
        return [], []
    lines, rows = [], []
    index = {key: i for i, key in enumerate(reps[0].rm_keys)}
    pooled_s = sum(rep.rm_s * rep.frames for rep in reps) / sum(rep.frames for rep in reps)
    items = intensity_rows(noe)

    def score(a, swap=None):
        pairs = [(n["intensity"], calc_intensity(a, index, n, swap, group)) for _k, n in items]
        return r_factors(*zip(*[(o, c) for o, c in pairs if c is not None]))

    merged = degenerate_items(items)

    def score_degenerate(a):
        pairs = []
        for _label, rows_ in merged:
            calc = [calc_intensity(a, index, n, None, group) for n in rows_]
            if None not in calc:
                pairs.append((sum(n["intensity"] for n in rows_), sum(calc)))
        return r_factors(*zip(*pairs))

    lines.append(f"   -- intensities: the full relaxation matrix ({NMR_MHZ:.0f} MHz, {1000 * MIX_NOE:.0f} ms, every "
                 f"non-exchangeable proton, <r^-6> over the frames, spin diffusion included) against Table 4's "
                 f"{len(items)} NOEs between non-exchangeable protons, with one fitted scale s (Table 4's own scale, "
                 f"set by the cytidine H5-H6 peaks, is not absolute). R6 = sum |I_obs^(1/6) - (s I_calc)^(1/6)| / "
                 f"sum I_obs^(1/6) (0: a perfect fit; weighs errors like distances); R: the linear R")
    names = {1: "G1", 2: "C2", 3: "G3", 4: "t4", 5: "G5", 6: "C6", 7: "G7", 8: "C8", 9: "G9", 10: "C10", 11: "A11",
             12: "C12", 13: "G13", 14: "C14"}
    lines.append("    (H2' / H2'' resonating together, Table 2: "
                 + ", ".join(f"{names.get(n, n)} {a:.2f}/{b:.2f} ppm" for n, (a, b) in DEGENERATE_H2.items())
                 + f"; 'degenerate' scores their {len(items) - len(merged)} overlapping pairs of NOEs as summed peaks)")
    lines.append(f"    tau_c  {'R6':>6s} {'per replica':>14s} {'R':>6s} {'s':>5s} {'log corr':>8s}"
                 f" {'degenerate: R6':>15s} {'log corr':>8s} {'A11 swapped: R6':>16s} {'R':>6s} {'log corr':>8s}")
    first = None
    for tau in tau_cs:
        a = noesy(pooled_s, tau * 1e-9, MIX_NOE)
        r0, r1, rd = score(a), score(a, A11), score_degenerate(a)
        per = [score(noesy(rep.rm_s, tau * 1e-9, MIX_NOE))["r6"] for rep in reps]
        lines.append(f"   {tau:5.1f} ns {r0['r6']:6.3f} {spread(per, 3):>14s} {r0['r']:6.3f} {r0['scale']:5.2f} "
                     f"{r0['corr']:8.3f} {rd['r6']:15.3f} {rd['corr']:8.3f} {r1['r6']:16.3f} {r1['r']:6.3f} "
                     f"{r1['corr']:8.3f}")
        rows.append(dict(arm=name, tau_c_ns=tau, restraint="(all)", observed="", calculated="",
                         calculated_a11_swapped="",
                         r6=round(r0["r6"], 4), r6_replicas=spread(per, 3), r=round(r0["r"], 4),
                         scale=round(r0["scale"], 4), log_corr=round(r0["corr"], 4),
                         r_table_scale=round(r0["r_table"], 4), r6_degenerate=round(rd["r6"], 4),
                         log_corr_degenerate=round(rd["corr"], 4), r6_a11_swapped=round(r1["r6"], 4),
                         r_a11_swapped=round(r1["r"], 4), log_corr_a11_swapped=round(r1["corr"], 4)))
        if first is None:
            first = (tau, a, r0["scale"])
    tau, a, scale = first
    lines.append(f"   at tau_c {tau:g} ns, s {scale:.2f}: {'restraint':16s} {'observed':>8s} {'s I_calc':>9s} "
                 f"{'ratio':>6s} {'A11 swapped':>11s}")
    for _k, n in items:
        c = calc_intensity(a, index, n, None, group)
        c2 = calc_intensity(a, index, n, A11, group) if names_h2(n, A11) else None
        if c is None:
            continue
        lines.append(f"      {n['pair']:16s} {n['intensity']:8.3f} {scale * c:9.4f} {scale * c / n['intensity']:6.2f} "
                     + (f"{scale * c2:11.4f}" if c2 is not None else ""))
        rows.append(dict(arm=name, tau_c_ns=tau, restraint=n["pair"], observed=n["intensity"],
                         calculated=round(scale * c, 5),
                         calculated_a11_swapped=round(scale * c2, 5) if c2 is not None else "",
                         **dict(BLANK, scale=round(scale, 4))))
    # the non-NOEs: no cross peak up to 500 ms (on the scale fitted at 200 ms)
    a500 = noesy(pooled_s, tau * 1e-9, MIX_LONGEST)
    loud = []
    nons = [n for n in noe if n["kind"] == "non-noe" and not set(n["atoms1"] + n["atoms2"]) & EXCHANGEABLE]
    for n in nons:
        c = calc_intensity(a500, index, n, None, group)
        if c is not None and scale * c >= detection:
            loud.append(f"{n['pair']} {scale * c:.4f}")
    lines.append(f"   non-NOEs at {1000 * MIX_LONGEST:.0f} ms (spin diffusion included, scale s): "
                 f"{len(nons) - len(loud)} of {len(nons)} below {detection:g} (Table 4's weakest NOE)"
                 + (f"; above: {', '.join(loud)}" if loud else ""))
    rows.append(dict(arm=name, tau_c_ns=tau, restraint=f"(non-NOEs below {detection:g} at 500 ms)",
                     observed=len(nons), calculated=len(nons) - len(loud), calculated_a11_swapped="",
                     **dict(BLANK, scale=round(scale, 4))))
    return lines, rows


def blocks_report(name, reps, noe, residues, tau_c, group="mean"):
    """The run in consecutive blocks (each replica cut alike; block b pools block b of every replica): observed NOEs
    within, non-NOEs silent, alpha or zeta trans at P4, P5 and P6, t4 chi, and R6 of the intensities at ``tau_c``.
    How a state that the run starts in (a model built in the NMR's junction state) holds or decays."""
    nb = len(reps[0].rm_blocks) if reps[0].rm_blocks else int(reps[0].block_of.max()) + 1
    if nb < 2:
        return [], []
    names = {r["res"]: r["name"] for r in residues}
    t4 = next(r for r in residues if r["name"] == "t4")
    steps = [res for res in (3, 4, 5) if res in reps[0].torsions]
    index = {key: i for i, key in enumerate(reps[0].rm_keys)} if reps[0].rm_keys else {}
    items = intensity_rows(noe)
    lines = [f"   -- the run in {nb} blocks (block b: block b of every replica; P4 = {names[3]}-{names[4]}, "
             f"P5 = {names[4]}-{names[5]}, P6 = {names[5]}-{names[6]}: alpha or zeta trans)",
             f"   {'block':>5s} {'NOE within':>10s} {'non-NOEs':>8s} "
             + " ".join(f"{'P' + str(res + 1):>6s}" for res in steps)
             + f" {'t4 chi':>7s} {'in NMR':>7s}" + (f" {'R6':>6s}" if index else "")]
    rows = []
    for b in range(nb):
        sel = [rep.block_of == b for rep in reps]
        part = [_Block(rep, m) for rep, m in zip(reps, sel)]
        sat, _rms = pooled(part, noe, "noe")
        quiet, of = silent(part, noe)
        trans = [100.0 * float(np.mean(np.concatenate([junction_state({t: v[m] for t, v in rep.torsions[res].items()})
                                                       for rep, m in zip(reps, sel)]))) for res in steps]
        chi = np.concatenate([rep.chi[T4][m] for rep, m in zip(reps, sel)])
        chi_in = in_range(chi, *t4["chi"]) if t4["chi"] else float("nan")
        r6 = None
        if index:
            frames = [int(m.sum()) for m in sel]
            s_b = sum(rep.rm_blocks[b] * f for rep, f in zip(reps, frames)) / max(sum(frames), 1)
            a = noesy(s_b, tau_c * 1e-9, MIX_NOE)
            pairs = [(n["intensity"], calc_intensity(a, index, n, None, group)) for _k, n in items]
            r6 = r_factors(*zip(*[(o, c) for o, c in pairs if c is not None]))["r6"]
        lines.append(f"   {b + 1:5d} {sat:9.1f}% {quiet:4d}/{of:<3d} " + " ".join(f"{t:5.1f}%" for t in trans)
                     + f" {circ_mean(chi):6.1f}d {chi_in:6.1f}%" + (f" {r6:6.3f}" if r6 is not None else ""))
        rows.append(dict(arm=name, block=b + 1, noe_within=round(sat, 2), non_noes_silent=quiet, non_noes=of,
                         **{f"P{res + 1}_trans": round(t, 2) for res, t in zip(steps, trans)},
                         t4_chi=round(circ_mean(chi), 2), t4_chi_in_nmr=round(chi_in, 2),
                         r6=round(r6, 4) if r6 is not None else ""))
    return lines, rows


class _Block:
    """The restraint distances of one block of a replica's frames."""

    def __init__(self, rep, mask):
        self.noe = [d[mask] for d in rep.noe]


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


def maxent(dists, noe, prior=None, limit=10.0, linear=()):
    """Maximum-entropy weights of the frames (least change from ``prior``, uniform when None) under which every
    restraint's r^-6 average lies within its bounds: an observed NOE's <d^-6>^(-1/6) between its bounds, a non-NOE's
    at least its lower bound.  The dual problem with each Lagrange multiplier in [0, limit]: a restraint that no
    reweighting can meet stays violated instead of the weights collapsing onto a few frames.  ``linear``: further
    constraints on plain averages, [(per-frame values, lower, upper)] (a coupling sum within its error).  Returns
    (weights, multipliers); needs scipy."""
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
    for values, lower, upper in linear:  # lower <= <x> <= upper, each side scaled to 1
        x = np.asarray(values, dtype=float)
        cols.append(x / upper)
        bound.append(1.0)
        cols.append(-x / lower)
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


# Blommers et al.'s two rotamer pairs (zeta, alpha; raw values) of each junction phosphate, one of the two torsions
# trans in each, which their data left open; and the pair of the only crystal structure of a duplex with an L
# nucleotide inside (PDB 36LL, RNA, 1.35 A: zeta -85 / alpha -163 into its L-uridine, -152 / +76 out of it)
NMR_PAIRS = {3: (("g-", "t"), ("t", "g+")), 4: (("g+", "t"), ("t", "g-"))}
CRYSTAL_PAIRS = {3: ("g-", "t"), 4: ("t", "g+")}


def _t4_scores(a, index, noe, group):
    """R6 of Table 4's NOE intensities, all of them and t4's, from a computed NOESY ``a`` (None: no matrix)."""
    if a is None:
        return float("nan"), float("nan")
    out = []
    for only in (False, True):
        got = [(n["intensity"], calc_intensity(a, index, n, None, group)) for _k, n in intensity_rows(noe)
               if not only or T4 in (n["res1"], n["res2"])]
        got = [(o, c) for o, c in got if c is not None]
        out.append(r_factors(*zip(*got))["r6"] if got else float("nan"))
    return tuple(out)


def _frame_scores(reps, noe, residues, w):
    """The frames' scores under the weights ``w`` (sum 1): NOEs within bounds (all, t4's) and t4's chi in the NMR
    range, in %."""
    t4 = next(r for r in residues if r["res"] == T4)
    obs = [k for k, n in enumerate(noe) if n["kind"] == "noe"]
    within = {k: 100.0 * float(np.sum(w * (outside(np.concatenate([r.noe[k] for r in reps]), noe[k]["lower"],
                                                   noe[k]["upper"]) == 0.0))) for k in obs}
    chi = np.concatenate([r.chi[T4] for r in reps])
    inside = 100.0 * float(np.sum(w * ((chi >= t4["chi"][0]) & (chi <= t4["chi"][1])))) if t4["chi"] else float("nan")
    return (float(np.mean([within[k] for k in obs])),
            float(np.mean([within[k] for k in obs if T4 in (noe[k]["res1"], noe[k]["res2"])])), inside)


def junction_pairs_report(name, reps, noe, residues, tau_c, group="mean"):
    """The two junction phosphates by rotamer pair (zeta, alpha), the frames of each pair scored on their own against
    the NOEs: which of the two pairs Blommers et al. left open fits, and how often the runs are in it.  Then t4's
    epsilon, trans in the NMR."""
    names = {r["res"]: r["name"] for r in residues}
    total = sum(r.frames for r in reps)
    lines = ["   -- junction phosphates by rotamer pair (zeta/alpha, raw values: an L residue's own gauche(-) reads "
             "g+), the frames of each pair scored on their own (R6: Table 4's intensities; t4: those with t4). NMR: "
             "the two pairs Blommers et al. left open; 36LL: the crystal structure of an RNA duplex with an L-uridine",
             f"   {'phosphate':9s} {'zeta/alpha':>10s} {'frames':>7s} {'replicas':>15s} {'NOE within':>10s} "
             f"{'t4 NOEs':>8s} {'t4 chi NMR':>10s} {'R6':>6s} {'R6 t4':>6s}"]
    rows = []
    for res in JUNCTIONS:
        if any(res not in r.torsions for r in reps):
            continue
        codes = [np.char.add(np.char.add(rotamer(r.torsions[res]["zeta"]), "/"), rotamer(r.torsions[res]["alpha"]))
                 for r in reps]
        code = np.concatenate(codes)
        marks = {"/".join(p): "NMR" for p in NMR_PAIRS[res]}
        crystal = "/".join(CRYSTAL_PAIRS[res])
        marks[crystal] = ", ".join(filter(None, (marks.get(crystal), "36LL")))
        found, count = np.unique(code, return_counts=True)
        for c in sorted(set(found) | set(marks), key=lambda c: -int(count[found == c].sum())):
            n = int(count[found == c].sum())
            if n < MIN_BIN and c not in marks:
                continue
            share = [100.0 * float(np.mean(x == c)) for x in codes]
            cells = f"{'-':>10s} {'-':>8s} {'-':>10s} {'-':>6s} {'-':>6s}"
            scores = (float("nan"),) * 5
            if n >= MIN_BIN:
                w = (code == c) / n
                pair = tuple(c.split("/"))
                got = [r.rm_pairs[res][pair] for r in reps if pair in r.rm_pairs.get(res, {})]
                a = (noesy(sum(m for m, _n in got) / sum(k for _m, k in got), tau_c * 1e-9, MIX_NOE)
                     if got and reps[0].rm_s is not None else None)
                index = {key: i for i, key in enumerate(reps[0].rm_keys)} if a is not None else {}
                scores = _frame_scores(reps, noe, residues, w) + _t4_scores(a, index, noe, group)
                cells = f"{scores[0]:9.1f}% {scores[1]:7.1f}% {scores[2]:9.1f}% {scores[3]:6.3f} {scores[4]:6.3f}"
            label = f"{names[res]}-{names[res + 1]}"
            lines.append(f"   {label:9s} {c:>10s} {100.0 * n / total:6.1f}% {spread(share):>15s} {cells}"
                         f"  {marks.get(c, '')}".rstrip())
            rows.append(dict(arm=name, item=f"{label} zeta/alpha {c}", md=round(100.0 * n / total, 3),
                             replicas=spread(share), reweighted="", ddg_kcal="",
                             note="; ".join(filter(None, (marks.get(c), "" if math.isnan(scores[4]) else
                                                          f"R6 {scores[3]:.3f}, t4 {scores[4]:.3f}")))))
    if all(T4 in r.torsions for r in reps):
        eps = np.concatenate([r.torsions[T4]["epsilon"] for r in reps])
        pct = {k: 100.0 * float(np.mean(rotamer(eps) == k)) for k in ("t", "g-", "g+")}
        lines.append(f"   epsilon of t4 (raw): trans {pct['t']:.1f} %, g- {pct['g-']:.1f} %, g+ {pct['g+']:.1f} %, "
                     f"mean {(circ_mean(eps) + 180.0) % 360.0 - 180.0:.0f}. NMR: trans (Blommers et al.: no "
                     "E.COSY-type H2'-H3' cross peak, no J(H3',P) near 23 Hz); 36LL's L-uridine: +83")
        rows.append(dict(arm=name, item="t4 epsilon trans", md=round(pct["t"], 3), reweighted="", ddg_kcal="",
                         replicas=spread([100.0 * float(np.mean(rotamer(r.torsions[T4]["epsilon"]) == "t"))
                                          for r in reps]), note="NMR: trans"))
    return lines, rows


def rules_report(name, reps, noe, residues, hands, tau_c, group="mean"):
    """The runs reweighted to the other rules for the hand of the zeta and alpha terms across the two junction
    phosphates, everything else as run: whether DL7's data can tell the rules apart.  The weights are
    exp(-dV/kT) per frame; the effective sample says how far to trust them."""
    own = next((r for r, h in RULES.items() if h == hands), f"zeta {hands[0]}, alpha {hands[1]} at G3-t4; zeta "
               f"{hands[2]}, alpha {hands[3]} at t4-G5")
    lines = [f"   -- the junction rule: this topology's terms across G3-t4 and t4-G5 follow '{own}'. The runs "
             "reweighted to the other rules (these four terms only; t4's own torsions stay as run)",
             f"   {'rule':42s} {'sample':>7s} {'P4 g-/t':>8s} {'P4 t/g+':>8s} {'P5 a/z t':>8s} {'t4 eps t':>8s} "
             f"{'t4 chi':>7s} {'NOE in':>7s} {'t4 NOEs':>8s} {'R6':>6s} {'R6 t4':>6s}"]
    rows = []
    frames = sum(r.frames for r in reps)
    tors = {res: {t: np.concatenate([r.torsions[res][t] for r in reps]) for t in ("zeta", "alpha", "epsilon")}
            for res in JUNCTIONS}
    z4, a4 = rotamer(tors[3]["zeta"]), rotamer(tors[3]["alpha"])
    states = (("G3-t4 zeta/alpha g-/t", (z4 == "g-") & (a4 == "t")),
              ("G3-t4 zeta/alpha t/g+", (z4 == "t") & (a4 == "g+")),
              ("t4-G5 alpha or zeta trans", junction_state(tors[4])),
              ("t4 epsilon trans", rotamer(tors[4]["epsilon"]) == "t"))
    base = [float(np.mean(st)) for _n, st in states]
    index = {key: i for i, key in enumerate(reps[0].rm_keys)} if reps[0].rm_s is not None else {}
    for rule in [None] + [r for r in RULES if r != own]:
        if rule is None:
            w, m = np.full(frames, 1.0 / frames), None
            if reps[0].rm_s is not None:
                m = sum(r.rm_s * r.frames for r in reps) / frames
        else:
            raw = [np.exp(-r.rule_dv[rule] / KT) for r in reps]
            norm = sum(float(x.sum()) for x in raw)
            w, m = np.concatenate(raw) / norm, None
            if reps[0].rm_s is not None:
                m = sum(r.rm_rules[rule] for r in reps) / norm
        a = noesy(m, tau_c * 1e-9, MIX_NOE) if m is not None else None
        pop = [float(np.sum(w * st)) for _n, st in states]
        got = _frame_scores(reps, noe, residues, w) + _t4_scores(a, index, noe, group)
        lines.append(f"   {rule or 'as run':42s} {100.0 * ess(w):6.1f}% " + " ".join(f"{100.0 * v:7.1f}%" for v in pop)
                     + f" {got[2]:6.1f}% {got[0]:6.1f}% {got[1]:7.1f}% {got[3]:6.3f} {got[4]:6.3f}")
        if rule is None:
            continue
        for (item, _st), p0, p1 in zip(states, base, pop):
            g, _text = ddg(p0, p1, frames, ess(w) * frames)
            rows.append(dict(arm=name, item=f"{item} (rule: {rule})", md=round(100.0 * p0, 3), replicas="",
                             reweighted=round(100.0 * p1, 3), ddg_kcal=round(g, 3) if g is not None else "",
                             note=f"effective sample {100.0 * ess(w):.1f} %"))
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
    ap.add_argument("--tau-c", type=float, nargs="+", default=[TAU_C_PAPER, 2.5, 3.5],
                    help="rotational correlation times (ns) of the relaxation matrix; the first is reported per "
                         "restraint (default 1.5 2.5 3.5: Blommers et al.'s 1.5 first)")
    ap.add_argument("--detection", type=float, default=0.001,
                    help="the intensity below which a non-NOE shows no cross peak at 500 ms (default 0.001: Table "
                         "4's weakest NOE)")
    ap.add_argument("--intensity-table", default="dl7_intensities.csv",
                    help="per arm: R at each correlation time, and each NOE's observed and computed intensity")
    ap.add_argument("--h2-table", default="dl7_h2_swap.csv",
                    help="per arm: the observed NOEs and non-NOEs with t4's and A11's H2' / H2'' as named and swapped")
    ap.add_argument("--blocks", type=int, default=1,
                    help="cut every replica into this many consecutive blocks and report each (junction states, t4 "
                         "chi, NOE scores, R6): how a starting state holds (default 1: none)")
    ap.add_argument("--blocks-table", default="dl7_blocks.csv", help="per arm and block (with --blocks)")
    ap.add_argument("--no-intensities", action="store_true",
                    help="leave out the relaxation-matrix intensities (needs scipy)")
    args = ap.parse_args(argv)
    noe = read_noe(args.noe)
    residues = read_residues(args.residues)
    n_obs = sum(n["kind"] == "noe" for n in noe)
    lines = [f"DL7 (Blommers, Tondelli & Garbesi 1994): {n_obs} observed NOEs and {len(noe) - n_obs} non-NOEs "
             f"(Table 4), {len(residues)} residues (Table 3); frames from {args.start} every {args.step}; proton "
             f"groups: r^-6 {args.group}; H2' / H2'' by {args.h2_names}", ""]
    rows, summary, junction_rows, h2_rows, intensity_rows_out, block_rows = [], [], [], [], [], []
    for name, top, trajs in args.arm:
        terms = read_dihedrals(top)
        junction, rule_hands = junction_terms(terms) if terms else (None, None)
        reps = [Replica(top, files, noe, residues, args.start, args.step, args.group, args.h2_names,
                        relax=not args.no_intensities, blocks=args.blocks, junction=junction)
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
        cl, cr, coup = couplings_report(name, reps, residues)
        lines += cl
        rows += cr
        pl, pr, phos = phosphorus_report(name, reps, residues)
        lines += pl
        rows += pr
        ul, ur = pucker_phosphate_report(name, reps, residues)
        lines += ul
        rows += ur
        hl, hr = h2_report(name, reps, noe)
        lines += hl
        h2_rows += hr
        intensity = None
        if not args.no_intensities:
            il, ir = intensity_report(name, reps, noe, args.tau_c, args.detection, args.group)
            lines += il
            intensity_rows_out += ir
            intensity = next((r for r in ir if r["restraint"] == "(all)"), None)
        if args.blocks > 1:
            bl, br = blocks_report(name, reps, noe, residues, args.tau_c[0], args.group)
            lines += bl
            block_rows += br
        if not args.no_junction:
            jl, jr = junction_report(name, reps, noe, residues, args.maxent_limits)
            lines += jl
            junction_rows += jr
            sl, sr = junction_pairs_report(name, reps, noe, residues, args.tau_c[0], args.group)
            lines += sl
            junction_rows += sr
            if junction:
                rl, rr = rules_report(name, reps, noe, residues, rule_hands, args.tau_c[0], args.group)
                lines += rl
                junction_rows += rr
            else:
                lines.append("   -- the junction rule: not reweighted (needs the arm's parm7, with the same zeta and "
                             "alpha terms at every D-D step)")
            kl, kr = coupling_reweighting_report(name, reps, noe, residues, args.maxent_limits)
            lines += kl
            junction_rows += kr
        lines.append("")
        pair = eps = float("nan")
        if all(set(JUNCTIONS) <= set(r.torsions) for r in reps):
            pair, eps = (100.0 * float(np.mean(np.concatenate(x))) for x in (
                [(rotamer(r.torsions[3]["zeta"]) == "g-") & (rotamer(r.torsions[3]["alpha"]) == "t") for r in reps],
                [rotamer(r.torsions[T4]["epsilon"]) == "t" for r in reps]))
        summary.append((name, sat, rms, quiet, of, res_stats["t4"], res_stats["C12"], intensity, coup, phos, pair, eps))
    lines.append(f"{'arm':10s} {'NOE within':>11s} {'RMS out':>8s} {'non-NOEs':>9s} {'t4 chi':>7s} {'t4 chi NMR':>11s} "
                 f"{'t4 S':>6s} {'C12 S':>6s} {'R6':>6s} {'R6 deg':>6s} {'J sums':>7s} {'31P P4':>6s} {'bulk':>5s} "
                 f"{'P4 g-/t':>8s} {'eps t':>6s}")
    for name, sat, rms, quiet, of, t4, c12, inten, coup, phos, pair, eps in summary:
        ri = f"{inten['r6']:6.3f} {inten['r6_degenerate']:6.3f}" if inten else f"{'':6s} {'':6s}"
        ci = f"{coup[0]:3d}/{coup[1]:<3d}" if coup else f"{'':7s}"
        pi = f"{phos[1]:+6.2f} {phos[0]:5.2f}" if phos else f"{'':12s}"
        lines.append(f"{name:10s} {sat:10.1f}% {rms:7.2f}A {quiet:4d}/{of:<4d} {t4[2]:6.1f}d {t4[1]:10.1f}% "
                     f"{t4[0]:5.1f}% {c12[0]:5.1f}% {ri} {ci} {pi} {pair:7.1f}% {eps:5.1f}%")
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
    if block_rows:
        with open(args.blocks_table, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(block_rows[0]))
            w.writeheader()
            w.writerows(block_rows)
    if h2_rows:
        with open(args.h2_table, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(h2_rows[0]))
            w.writeheader()
            w.writerows(h2_rows)
    if intensity_rows_out:
        with open(args.intensity_table, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(intensity_rows_out[0]))
            w.writeheader()
            w.writerows(intensity_rows_out)
    if junction_rows:
        with open(args.junction_table, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(junction_rows[0]))
            w.writeheader()
            w.writerows(junction_rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
