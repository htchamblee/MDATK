"""Derive the Watson-Crick A-RNA repeat unit of mdatk.builder from high-resolution RNA duplex crystal structures.

MDATK-BUG-115: the Arnott A-RNA fiber monomer on its 11-fold screw (twist 32.7 degrees, rise 2.81 Å) puts C6 / C8 of
nucleotide i+1 0.3 Å closer to C2' of nucleotide i than crystal A-RNA does (C2'(i)-C6/C8(i+1) 3.47-3.61 Å against
3.85 +- 0.17 Å), and so H2'(i)-H6/H8(i+1) at 1.57-1.70 Å against 2.25 +- 0.21 Å.  This script replaces the unit by
one derived from experiment, in the form the builder uses (one nucleotide in the helix frame; strand 1 is the
screw of it, strand 2 its two-fold image about x):

1. Every Watson-Crick paired, stacked step (i, i+1 on one strand; their partners consecutive on the other strand,
   symmetry mates included; no chain-terminal, modified or alternate-conformation nucleotides) of the entries in
   ``ENTRIES`` gives a unit of four nucleotides (the two pairs of the step).
2. The unit is a mean nucleotide M (backbone atoms; bases per type) on a screw (twist, rise) and the dyad: every
   unit is superposed on its model unit and its four nucleotides are mapped back into the monomer frame; M is their
   mean (iterated), and twist and rise minimise the sum of the squared deviations.
3. The bases are the Arnott bases (exactly: the builder moves the Arnott base table rigidly, so the base geometry
   and the glycosidic frame used by mutate stay as they are), placed by one rigid move (C1' and all base atoms of
   the four mean bases, least squares).
4. The unit is regularised (least squares, the screw fixed): the sugar-phosphate atoms and the rigid base move,
   every atom near its mean position, at the mean bond lengths and angles of the same experimental nucleotides
   (the O3'-P link to the next nucleotide on the screw closed at the experimental mean geometry) and at the mean
   C2'(i)-C6/C8(i+1), C1'-C1' and Watson-Crick H-bond distances of the steps and pairs.

Run (downloads the entries from files.rcsb.org into ``--cache`` once; the builder itself never downloads):
    python tools/derive_arna_unit.py --cache ~/.cache/mdatk-arna --json tools/arna_unit.json
It prints the constants for mdatk/builder.py (TWIST, RISE, _WC_BASE_TURN, _WC_BASE_SHIFT, _WC_BACKBONE) and writes
the entries / residues used and the experimental means and SDs to ``--json``.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import re
import sys
import urllib.request

import numpy as np
from scipy.optimize import least_squares, minimize

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mdatk import builder as B  # noqa: E402
from mdatk.spatial import kabsch  # noqa: E402

# RNA-only crystal structures at 0.95-1.2 Å with Watson-Crick duplex regions (RCSB search, November 2026: no protein,
# no DNA; the sarcin-ricin loop entries, twinned 466D and 4RBQ, an earlier deposition of the 5DA6 crystal, left out)
ENTRIES = ("1QCU", "2V7R", "2VUQ", "3GVN", "3NJ6", "434D", "5AY3", "5DA6", "6XUR", "7QUA", "8PFQ", "9EN6", "9YDI")
RNA = ("A", "C", "G", "U")
PUR = ("A", "G")
BACKBONE = ("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'")
BASE = {b: B.BASE_NAMES[b] for b in RNA}
GLYCO_N = {"A": "N9", "G": "N9", "C": "N1", "U": "N1"}
FREE = ("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'")  # regularised atoms
# covalent geometry of the backbone ('N': the glycosidic N; '+': of the next nucleotide, '-': of the previous)
BONDS = (("P", "OP1"), ("P", "OP2"), ("P", "O5'"), ("O5'", "C5'"), ("C5'", "C4'"), ("C4'", "O4'"), ("C4'", "C3'"),
         ("C3'", "O3'"), ("C3'", "C2'"), ("C2'", "O2'"), ("C2'", "C1'"), ("O4'", "C1'"), ("O3'", "+P"))
ANGLES = (("OP1", "P", "OP2"), ("OP1", "P", "O5'"), ("OP2", "P", "O5'"), ("-O3'", "P", "O5'"), ("-O3'", "P", "OP1"),
          ("-O3'", "P", "OP2"), ("P", "O5'", "C5'"), ("O5'", "C5'", "C4'"), ("C5'", "C4'", "O4'"),
          ("C5'", "C4'", "C3'"), ("O4'", "C4'", "C3'"), ("C4'", "C3'", "O3'"), ("C4'", "C3'", "C2'"),
          ("O3'", "C3'", "C2'"), ("C3'", "O3'", "+P"), ("C3'", "C2'", "O2'"), ("C3'", "C2'", "C1'"),
          ("O2'", "C2'", "C1'"), ("C4'", "O4'", "C1'"), ("O4'", "C1'", "C2'"), ("O4'", "C1'", "N"),
          ("C2'", "C1'", "N"))
SIGMA_BOND, SIGMA_ANGLE, SIGMA_POS, SIGMA_INTER = 0.005, 0.5, 0.15, 0.02  # Å, degrees, Å, Å of the regularisation
TORSIONS = {"alpha": ("-O3'", "P", "O5'", "C5'"), "beta": ("P", "O5'", "C5'", "C4'"),
            "gamma": ("O5'", "C5'", "C4'", "C3'"), "delta": ("C5'", "C4'", "C3'", "O3'"),
            "epsilon": ("C4'", "C3'", "O3'", "+P"), "zeta": ("C3'", "O3'", "+P", "+O5'")}


# --- reading -----------------------------------------------------------------------------------------------

def fetch(entry: str, cache: str) -> str:
    os.makedirs(cache, exist_ok=True)
    cif = os.path.join(cache, entry + ".cif")
    smtry = os.path.join(cache, entry + ".smtry")
    if not os.path.exists(cif):
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{entry}.cif", cif)
    if not os.path.exists(smtry):
        with urllib.request.urlopen(f"https://files.rcsb.org/header/{entry}.pdb", timeout=60) as fh:
            lines = [ln for ln in fh.read().decode().splitlines() if ln.startswith("REMARK 290   SMTRY")]
        with open(smtry, "w") as fh:
            fh.write("\n".join(lines) + ("\n" if lines else ""))
    return cif


_TOKEN = re.compile(r"""'(?:[^']|'(?=\S))*'(?=\s|$)|"(?:[^"]|"(?=\S))*"(?=\s|$)|\S+""")


def tokens(line: str):
    """The values of an mmCIF data line (a quote starts a quoted value only at the start of a token: C1')."""
    out = []
    for t in _TOKEN.findall(line):
        out.append(t[1:-1] if len(t) > 1 and t[0] == t[-1] and t[0] in "'\"" else t)
    return out


def read(cif: str):
    """Cell, Cartesian symmetry operators (REMARK 290 SMTRY) and the nucleotides (model 1, conformer A)."""
    lines = open(cif).read().splitlines()
    cell, cols, rows = {}, [], []
    i = 0
    while i < len(lines):
        f = lines[i].split()
        if f and f[0] in ("_cell.length_a", "_cell.length_b", "_cell.length_c", "_cell.angle_alpha",
                          "_cell.angle_beta", "_cell.angle_gamma"):
            cell[f[0].split(".")[1]] = float(f[1])
        if lines[i].startswith("loop_"):
            j, hdr = i + 1, []
            while j < len(lines) and lines[j].startswith("_"):
                hdr.append(lines[j].strip())
                j += 1
            if hdr and hdr[0].startswith("_atom_site."):
                cols = [h.split(".")[1] for h in hdr]
                while j < len(lines) and lines[j].startswith(("ATOM", "HETATM")):
                    rows.append(tokens(lines[j]))
                    j += 1
            i = j
            continue
        i += 1
    c = {n: k for k, n in enumerate(cols)}
    res, order = {}, []
    for r in rows:
        if r[c["pdbx_PDB_model_num"]] != "1" or r[c["type_symbol"]] in ("H", "D"):
            continue
        alt = r[c["label_alt_id"]]
        key = (r[c["auth_asym_id"]], int(r[c["auth_seq_id"]]), r[c["pdbx_PDB_ins_code"]].replace("?", ""))
        if key not in res:
            res[key] = {"comp": r[c["auth_comp_id"]], "atoms": {}, "alt": False}
            order.append(key)
        if alt not in (".", "?"):
            res[key]["alt"] = True
            if alt != "A":
                continue
        res[key]["atoms"][r[c["auth_atom_id"]]] = np.array([float(r[c[k]]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")])
    a, b_, c_ = cell["length_a"], cell["length_b"], cell["length_c"]
    al, be, ga = (math.radians(cell[k]) for k in ("angle_alpha", "angle_beta", "angle_gamma"))
    v = math.sqrt(1 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
                  + 2 * math.cos(al) * math.cos(be) * math.cos(ga))
    frac = np.array([[a, b_ * math.cos(ga), c_ * math.cos(be)],
                     [0, b_ * math.sin(ga), c_ * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)],
                     [0, 0, c_ * v / math.sin(ga)]])
    smt = [list(map(float, ln.split()[4:8])) for ln in open(cif[:-4] + ".smtry") if ln.strip()]
    ops = []
    for n in range(0, len(smt), 3):
        rt = np.array(smt[n:n + 3])
        for t in itertools.product((-1, 0, 1), repeat=3):
            if np.allclose(rt[:, :3], np.eye(3)) and np.allclose(rt[:, 3], 0) and t == (0, 0, 0):
                continue
            ops.append((n // 3, t, rt[:, :3], rt[:, 3] + frac @ np.array(t, float)))
    return ops, res, order


def wc_pair(p, y) -> bool:
    """Watson-Crick pair of a purine (base, atoms) and a pyrimidine."""
    (bp, ap), (by, ay) = p, y
    if bp + by not in ("GC", "AU"):
        return False
    d = lambda u, v: float(np.linalg.norm(ap[u] - ay[v]))  # noqa: E731
    try:
        if not 2.55 < d("N1", "N3") < 3.15 or not 9.8 < d("C1'", "C1'") < 11.3:
            return False
        if bp == "G":
            return 2.5 < d("O6", "N4") < 3.25 and 2.5 < d("N2", "O2") < 3.25
        return 2.5 < d("N6", "O4") < 3.3
    except KeyError:
        return False


def units(entry: str, cache: str):
    """The Watson-Crick paired stacked steps of an entry: (labels, [(base, atoms)] of i, i+1, partner of i+1,
    partner of i), the partners possibly a symmetry mate."""
    ops, res, order = read(fetch(entry, cache))
    need = set(BACKBONE) - {"P", "OP1", "OP2"}
    nts = [k for k in order if res[k]["comp"] in RNA and need | set(BASE[res[k]["comp"]]) <= set(res[k]["atoms"])]

    def complete(k):
        return set(BACKBONE) <= set(res[k]["atoms"])

    def linked(k1, k2):
        a1, a2 = res[k1]["atoms"], res[k2]["atoms"]
        return k1[0] == k2[0] and "P" in a2 and np.linalg.norm(a1["O3'"] - a2["P"]) < 1.8

    nxt = {k1: k2 for k1, k2 in zip(nts, nts[1:]) if linked(k1, k2)}
    prv = {v: k for k, v in nxt.items()}
    images = [(None, np.eye(3), np.zeros(3))] + [((o, t), r, s) for o, t, r, s in ops]
    pair = {}
    for k in nts:
        bk, ak = res[k]["comp"], res[k]["atoms"]
        for img, rot, shift in images:
            for k2 in nts:
                if img is None and k2 == k:
                    continue
                c1 = res[k2]["atoms"]["C1'"] @ rot.T + shift
                if np.linalg.norm(c1 - ak["C1'"]) > 11.5:
                    continue
                a2 = {n: x @ rot.T + shift for n, x in res[k2]["atoms"].items()}
                b2 = res[k2]["comp"]
                ok = wc_pair((bk, ak), (b2, a2)) if bk in PUR else wc_pair((b2, a2), (bk, ak))
                if ok:
                    pair[k] = (img, k2, a2)
    out = []
    for k1, k2 in nxt.items():
        if k1 not in pair or k2 not in pair or k1 not in prv or k2 not in nxt:
            continue
        (img1, p1, a1), (img2, p2, a2) = pair[k1], pair[k2]
        if img1 != img2 or prv.get(p1) != p2 or p1 not in prv or p2 not in prv or p1 not in nxt:
            continue
        if any(res[k]["alt"] or not complete(k) for k in (k1, k2, p1, p2)):
            continue
        lab = lambda k, img: f"{k[0]}:{k[1]}{k[2]}" + ("" if img is None else f"@{img[0]}{img[1]}")  # noqa: E731
        out.append(((lab(k1, None), lab(k2, None), lab(p2, img2), lab(p1, img1)),
                    [(res[k1]["comp"], res[k1]["atoms"]), (res[k2]["comp"], res[k2]["atoms"]),
                     (res[p2]["comp"], a2), (res[p1]["comp"], a1)]))
    return out


# --- geometry ------------------------------------------------------------------------------------------------

def screw(x: np.ndarray, level: int, twist: float, rise: float) -> np.ndarray:
    return B._screw(x, level, twist, rise)


def dyad(x: np.ndarray) -> np.ndarray:
    return B._dyad(x)


# the model operator of the four nucleotides of a unit: level, partner strand
UNIT_OPS = ((0, False), (1, False), (1, True), (0, True))


def apply(x, level, partner, twist, rise):
    return screw(dyad(x) if partner else x, level, twist, rise)


def unapply(x, level, partner, twist, rise):
    y = screw(x, -level, twist, rise)
    return dyad(y) if partner else y


def nucleotide_names(base):
    return BACKBONE + BASE[base]


def model_coords(mean, mbase, base):
    return np.array([mean[n] for n in BACKBONE] + [mbase[base][n] for n in BASE[base]])


def fit_mean(data, twist, rise, mean, mbase, rounds=60):
    """Iterated mean nucleotide for a screw; returns (mean, base means, rms, samples)."""
    for _ in range(rounds):
        samples = {n: [] for n in BACKBONE}
        bsamples = {b: {n: [] for n in BASE[b]} for b in RNA}
        sq, count = 0.0, 0
        for _labels, nts in data:
            model = np.vstack([apply(model_coords(mean, mbase, b), lv, pt, twist, rise)
                               for (b, _a), (lv, pt) in zip(nts, UNIT_OPS)])
            exp = np.vstack([np.array([a[n] for n in nucleotide_names(b)]) for b, a in nts])
            rot, mc, rc = kabsch(exp, model)  # experiment onto the model unit
            moved = (exp - mc) @ rot.T + rc
            sq += float(((moved - model) ** 2).sum())
            count += len(model)
            k = 0
            for (b, _a), (lv, pt) in zip(nts, UNIT_OPS):
                names = nucleotide_names(b)
                local = unapply(moved[k:k + len(names)], lv, pt, twist, rise)
                for n, x in zip(names, local):
                    (samples[n] if n in samples else bsamples[b][n]).append(x)
                k += len(names)
        new = {n: np.mean(v, axis=0) for n, v in samples.items()}
        newb = {b: {n: np.mean(v, axis=0) for n, v in d.items()} for b, d in bsamples.items()}
        shift = max(np.linalg.norm(new[n] - mean[n]) for n in BACKBONE)
        mean, mbase = new, newb
        if shift < 1e-6:
            break
    return mean, mbase, math.sqrt(sq / count), samples, bsamples


def arnott():
    t = {n: B._cartesian(r, p, z) for n, r, p, z in B._BACKBONE}
    bases = {b: {n: B._cartesian(r, p, z) for n, r, p, z in B._BASES[b]} for b in RNA}
    return t, bases


def angle(a, b, c):
    u, v = a - b, c - b
    return math.degrees(math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return math.degrees(math.atan2(np.cross(b1, v) @ w, v @ w))


def pucker(a):
    nu = [dihedral(a["C4'"], a["O4'"], a["C1'"], a["C2'"]), dihedral(a["O4'"], a["C1'"], a["C2'"], a["C3'"]),
          dihedral(a["C1'"], a["C2'"], a["C3'"], a["C4'"]), dihedral(a["C2'"], a["C3'"], a["C4'"], a["O4'"]),
          dihedral(a["C3'"], a["C4'"], a["O4'"], a["C1'"])]
    s36, s72 = math.sin(math.radians(36)), math.sin(math.radians(72))
    p = math.degrees(math.atan(((nu[4] + nu[1]) - (nu[3] + nu[0])) / (2 * nu[2] * (s36 + s72))))
    p = (p + (180 if nu[2] < 0 else 0)) % 360
    return p, nu[2] / math.cos(math.radians(p))


def resolve(name, cur, prev, nxt, glyco):
    if name == "N":
        return glyco
    if name.startswith("+"):
        return nxt[name[1:]]
    if name.startswith("-"):
        return prev[name[1:]]
    return cur[name]


def geometry_targets(data):
    """Means and SDs of the backbone bonds, angles and torsions of the unit's strand-1 step (i -> i+1) and of the
    partner strand step, measured on the experimental nucleotides."""
    vals = {k: [] for k in BONDS + ANGLES}
    tors = {k: [] for k in TORSIONS}
    for _labels, nts in data:
        # strand 1: i (0) -> i+1 (1); strand 2: partner of i+1 (2) -> partner of i (3)
        for cur_i, nxt_i in ((0, 1), (2, 3)):
            (bc, cur), (_bn, nxt) = nts[cur_i], nts[nxt_i]
            for k in BONDS:
                if k[1].startswith("+"):
                    vals[k].append(float(np.linalg.norm(cur[k[0]] - nxt[k[1][1:]])))
                else:
                    vals[k].append(float(np.linalg.norm(cur[k[0]] - cur[k[1]])))
            for k in ANGLES:
                if any(n.startswith("-") for n in k):  # the angles at P: of the next nucleotide, O3' of this one
                    prev, at = cur, nxt
                    vals[k].append(angle(*(resolve(n, at, prev, None, at[GLYCO_N[_bn]]) for n in k)))
                else:
                    vals[k].append(angle(*(resolve(n, cur, None, nxt, cur[GLYCO_N[bc]]) for n in k)))
            for k, names in TORSIONS.items():
                if names[0].startswith("-"):  # alpha of the next nucleotide
                    tors[k].append(dihedral(*(resolve(n, nxt, cur, None, None) for n in names)))
                else:
                    tors[k].append(dihedral(*(resolve(n, cur, None, nxt, None) for n in names)))
    return ({k: (float(np.mean(v)), float(np.std(v, ddof=1))) for k, v in vals.items()},
            {k: circular(v) for k, v in tors.items()})


def circular(values):
    """Circular mean and SD (degrees) of torsions."""
    z = np.exp(1j * np.radians(values))
    m = z.mean()
    return float(np.degrees(np.angle(m))), float(np.degrees(math.sqrt(-2 * math.log(abs(m)))))


def rotation(v):
    """Rotation matrix of a rotation vector (radians)."""
    t = float(np.linalg.norm(v))
    return np.eye(3) if t < 1e-15 else B._turn_matrix(v, math.degrees(t))


def regularise(mean, mbase, a_back, a_bases, rot0, shift0, twist, rise, targets, steps, pairs):
    """The unit near the mean (every atom: ``SIGMA_POS``) at the experimental mean geometry: the backbone atoms
    ``FREE`` and one rigid move of the Arnott bases with C1' (refining ``rot0``, ``shift0``), restrained to the mean
    bond lengths and angles ``targets`` (O3'-P to the next nucleotide on the screw included) and to the mean
    distances between nucleotides of the steps and pairs (``steps``, ``pairs``: C2'(i)-C6/C8(i+1), the Watson-Crick
    H-bonds, C1'-C1', ``SIGMA_INTER``).  Returns (backbone, rotation, shift)."""
    x0 = np.concatenate([mean[n] for n in FREE] + [np.zeros(6)])
    nf = 3 * len(FREE)
    pos_ref = np.array([mean[n] for n in FREE] + [mean["C1'"]] + [mbase[b][n] for b in RNA for n in BASE[b]])
    hbonds = {"GC": (("G O6-C N4", "O6", "N4"), ("G N1-C N3", "N1", "N3"), ("G N2-C O2", "N2", "O2")),
              "AU": (("A N6-U O4", "N6", "O4"), ("A N1-U N3", "N1", "N3"))}

    def move(x):
        rot = rotation(x[nf:nf + 3]) @ rot0
        return rot, np.asarray(shift0) + x[nf + 3:nf + 6]

    def coords(x):
        rot, shift = move(x)
        cur = {n: x[3 * k:3 * k + 3] for k, n in enumerate(FREE)}
        cur["C1'"] = a_back["C1'"] @ rot.T + shift
        bases = {b: {n: a_bases[b][n] @ rot.T + shift for n in BASE[b]} for b in RNA}
        nxt = {n: screw(cur[n], 1, twist, rise) for n in ("P", "O5'")}
        prev = {n: screw(cur[n], -1, twist, rise) for n in ("O3'",)}
        return cur, prev, nxt, bases

    def residuals(x):
        cur, prev, nxt, bases = coords(x)
        glyco = bases["A"]["N9"]
        res = []
        for k in BONDS:
            a, b = resolve(k[0], cur, prev, nxt, glyco), resolve(k[1], cur, prev, nxt, glyco)
            res.append((np.linalg.norm(a - b) - targets[k][0]) / SIGMA_BOND)
        for k in ANGLES:
            res.append((angle(*(resolve(n, cur, prev, nxt, glyco) for n in k)) - targets[k][0]) / SIGMA_ANGLE)
        for b, cx in (("A", "C8"), ("G", "C8"), ("C", "C6"), ("U", "C6")):
            d = np.linalg.norm(cur["C2'"] - screw(bases[b][cx], 1, twist, rise))
            res.append((d - steps[f"C2'-{cx}"]["mean"]) / SIGMA_INTER)
        res.append((np.linalg.norm(cur["C1'"] - dyad(cur["C1'"])) - pairs["C1'-C1'"]["mean"]) / SIGMA_INTER)
        for (p, y), bonds in (("GC", hbonds["GC"]), ("AU", hbonds["AU"])):
            for key, u, v in bonds:  # the purine at strand 1, the pyrimidine its dyad image, and the reverse
                for first, second, a1, a2 in ((p, y, u, v), (y, p, v, u)):
                    d = np.linalg.norm(bases[first][a1] - dyad(bases[second][a2]))
                    res.append((d - pairs[key]["mean"]) / SIGMA_INTER)
        pos = np.array([cur[n] for n in FREE] + [cur["C1'"]] + [bases[b][n] for b in RNA for n in BASE[b]])
        res += list(((pos - pos_ref) / SIGMA_POS).ravel())
        return np.array(res)

    sol = least_squares(residuals, x0, xtol=1e-12, ftol=1e-12, gtol=1e-12)
    cur, _prev, _nxt, _bases = coords(sol.x)
    rot, shift = move(sol.x)
    return {n: cur[n] for n in FREE}, rot, shift


# --- the measures of MDATK-BUG-115 ---------------------------------------------------------------------------

def normal(a, b):
    n, p1, p2 = B.GLYCOSIDIC[b]
    return B._unit(np.cross(a[p1] - a[n], a[p2] - a[n]))


def pair_measures(p, q):
    """C1'-C1', Watson-Crick H-bond donor-acceptor distances, propeller (degrees: the torsion of the base normals
    about C1'-C1') of a pair ((base, atoms), (base, atoms))."""
    (b1, x), (b2, y) = p, q
    out = {"C1'-C1'": float(np.linalg.norm(x["C1'"] - y["C1'"]))}
    if b1 + b2 in ("GC", "CG"):
        g, c = (x, y) if b1 == "G" else (y, x)
        out.update({"G O6-C N4": np.linalg.norm(g["O6"] - c["N4"]), "G N1-C N3": np.linalg.norm(g["N1"] - c["N3"]),
                    "G N2-C O2": np.linalg.norm(g["N2"] - c["O2"])})
    else:
        r, u = (x, y) if b1 == "A" else (y, x)
        out.update({"A N6-U O4": np.linalg.norm(r["N6"] - u["O4"]), "A N1-U N3": np.linalg.norm(r["N1"] - u["N3"])})
    ax = B._unit(y["C1'"] - x["C1'"])
    n1, n2 = normal(x, b1), -normal(y, b2)
    u1, u2 = n1 - (n1 @ ax) * ax, n2 - (n2 @ ax) * ax
    out["propeller"] = math.degrees(math.atan2(np.cross(u1, u2) @ ax, u1 @ u2))
    return {k: float(v) for k, v in out.items()}


def step_measures(p, q):
    """C2'(i)-C6/C8(i+1) and H2'(i)-H6/H8(i+1) (hydrogens of mdatk.builder._hydrogens on the heavy atoms), the
    sugar pucker (phase, amplitude) and chi of i."""
    (b1, x), (b2, y) = p, q
    cx, hx = ("C8", "H8") if b2 in PUR else ("C6", "H6")
    h1, h2 = B._hydrogens(dict(x), b1), B._hydrogens(dict(y), b2)
    phase, amp = pucker(x)
    n, c = ("N9", "C4") if b1 in PUR else ("N1", "C2")
    return {f"C2'-{cx}": float(np.linalg.norm(x["C2'"] - y[cx])),
            f"H2'-{hx}": float(np.linalg.norm(h1["H2'"] - h2[hx])),
            "pucker phase": phase, "pucker amplitude": amp, "chi": dihedral(x["O4'"], x["C1'"], x[n], x[c])}


def summary(rows):
    keys = sorted({k for r in rows for k in r})
    out = {}
    for k in keys:
        v = np.array([r[k] for r in rows if k in r])
        out[k] = {"mean": float(v.mean()), "sd": float(v.std(ddof=1)) if len(v) > 1 else 0.0, "min": float(v.min()),
                  "max": float(v.max()), "n": int(len(v))}
    return out


def experiment_measures(data):
    """Over the units: every strand step once (i -> i+1 of each unit; the units hold both strands), every pair once."""
    steps, pairs, seen = [], [], set()
    for labels, nts in data:
        steps.append(step_measures(nts[0], nts[1]))
        for a, b in ((0, 3), (1, 2)):
            key = frozenset((labels[a], labels[b]))
            if key not in seen:
                seen.add(key)
                pairs.append(pair_measures(nts[a], nts[b]))
    return summary(steps), summary(pairs)


def model_measures(heavy, bases, twist, rise):
    """The same measures on the derived unit (strand 1 level 0 -> 1; the pair of level 0 with its dyad image)."""
    def nt(b, level=0, partner=False):
        a = dict(heavy)
        a.update(bases[b])
        return b, {n: apply(x, level, partner, twist, rise) for n, x in a.items()}

    steps = [step_measures(nt(b1), nt(b2, 1)) for b1 in RNA for b2 in RNA]
    pairs = [pair_measures(nt(b1), nt(b2, 0, True)) for b1, b2 in ("GC", "CG", "AU", "UA")]
    return summary(steps), summary(pairs)


# --- the unit as the builder builds it -----------------------------------------------------------------------

def rotvec_deg(rot):
    """Axis (unit) and angle (degrees) of a rotation matrix."""
    ang = math.degrees(math.acos(np.clip((np.trace(rot) - 1) / 2, -1, 1)))
    ax = np.array([rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]])
    return ax / np.linalg.norm(ax), ang


def cylindrical(x):
    r = math.hypot(x[0], x[1])
    return r, math.degrees(math.atan2(x[1], x[0])), x[2]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache", default=os.path.expanduser("~/.cache/mdatk-arna"))
    ap.add_argument("--json", default=None, help="write the derivation (entries, residues, means, SDs) here")
    args = ap.parse_args(argv)
    data, used = [], {}
    for e in ENTRIES:
        u = units(e, args.cache)
        used[e] = [labels for labels, _n in u]
        data += [(labels, nts) for labels, nts in u]
    print(f"{len(data)} units (paired stacked steps) from {len(ENTRIES)} entries", file=sys.stderr)
    a_back, a_bases = arnott()
    mean0 = dict(a_back)
    state = {"mean": mean0, "mbase": {b: dict(v) for b, v in a_bases.items()}}

    def loss(p):
        mean, mbase, rms, _s, _b = fit_mean(data, p[0], p[1], state["mean"], state["mbase"])
        state["mean"], state["mbase"] = mean, mbase
        return rms

    opt = minimize(loss, np.array([32.7, 2.81]), method="Nelder-Mead",
                   options={"xatol": 1e-4, "fatol": 1e-7})
    twist, rise = (float(v) for v in opt.x)
    mean, mbase, rms, samples, bsamples = fit_mean(data, twist, rise, state["mean"], state["mbase"], rounds=200)
    print(f"screw twist {twist:.4f} rise {rise:.4f}, rms {rms:.4f} Å", file=sys.stderr)
    # the Arnott bases (and C1'), one rigid move onto the mean C1' and mean bases
    mob = np.array([a_back["C1'"]] + [a_bases[b][n] for b in RNA for n in BASE[b]])
    ref = np.array([mean["C1'"]] + [mbase[b][n] for b in RNA for n in BASE[b]])
    rot0, mc, rc = kabsch(mob, ref)
    targets, torsions = geometry_targets(data)
    exp_steps, exp_pairs = experiment_measures(data)
    twist_r, rise_r = round(twist, 2), round(rise, 3)
    reg, rot, shift = regularise(mean, mbase, a_back, a_bases, rot0, rc - mc @ rot0.T, twist_r, rise_r, targets,
                                 exp_steps, exp_pairs)
    axis, deg = rotvec_deg(rot)
    axis, deg = tuple(round(float(v), 6) for v in axis), round(deg, 4)
    rot = B._turn_matrix(np.array(axis), deg)
    shift = tuple(round(float(v), 4) for v in shift)
    c1 = a_back["C1'"] @ rot.T + np.array(shift)
    base_rms = float(np.sqrt((((mob @ rot.T + np.array(shift)) - ref) ** 2).sum(1).mean()))
    table = tuple((n,) + tuple(round(v, d) for v, d in zip(cylindrical(reg[n]), (3, 2, 3))) for n in FREE)
    model_heavy = {n: B._cartesian(*row[1:]) for n, row in zip(FREE, table)}
    model_heavy["C1'"] = c1
    model_bases = {b: {n: a_bases[b][n] @ rot.T + np.array(shift) for n in BASE[b]} for b in RNA}
    mod_steps, mod_pairs = model_measures(model_heavy, model_bases, twist_r, rise_r)
    for what, e, m in (("step", exp_steps, mod_steps), ("pair", exp_pairs, mod_pairs)):
        for k in e:
            print(f"{what} {k}: experiment {e[k]['mean']:.3f} +- {e[k]['sd']:.3f} (n={e[k]['n']}), "
                  f"unit {m[k]['mean']:.3f} [{m[k]['min']:.3f}, {m[k]['max']:.3f}]", file=sys.stderr)
    print("TWIST = %.2f\nRISE = %.3f" % (twist_r, rise_r))
    print("_WC_BASE_TURN = ((%.6f, %.6f, %.6f), %.4f)" % (axis + (deg,)))
    print("_WC_BASE_SHIFT = (%.4f, %.4f, %.4f)" % shift)
    print("_WC_BACKBONE = (" + ",\n                ".join(
        '("%s", %.3f, %.2f, %.3f)' % row for row in table) + ")")
    if args.json:
        out = {"entries": list(ENTRIES), "units": {e: [list(x) for x in v] for e, v in used.items()},
               "n_units": len(data), "screw": {"twist": twist, "rise": rise, "unit_rms": rms},
               "base_move_rms": base_rms,
               "targets": {"-".join(k): v for k, v in targets.items()},
               "torsions": torsions,
               "mean_spread": {n: float(np.sqrt(((np.array(samples[n]) - mean[n]) ** 2).sum(1).mean()))
                               for n in BACKBONE},
               "regularised_shift": {n: float(np.linalg.norm(reg[n] - mean[n])) for n in FREE},
               "experiment_steps": exp_steps, "experiment_pairs": exp_pairs,
               "unit_steps": mod_steps, "unit_pairs": mod_pairs,
               "constants": {"TWIST": twist_r, "RISE": rise_r, "_WC_BASE_TURN": [list(axis), deg],
                             "_WC_BASE_SHIFT": list(shift), "_WC_BACKBONE": [list(r) for r in table]}}
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=1)
            fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
