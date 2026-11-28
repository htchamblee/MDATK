"""Experimental geometry of Hoogsteen-paired RNA helices for the MDATK helix builder (MDATK-BUG-107).

Derives, from RNA crystal structures of the wwPDB (entries are CC0), the stacked levels of

* the pyrimidine-motif triplex (``build_helix(..., triplex="hoogsteen")``, kind ``triplex-hoogsteen``):
  U·A-U and C+·G-C triples, the purine strand (strand 1), its Watson-Crick partner (strand 2, antiparallel)
  and the Hoogsteen third strand (strand 3, parallel to strand 1);
* the Hoogsteen duplex (``pairing="hoogsteen"``): the purine strand and its Hoogsteen partner of the same
  triples (the cis WC/Hoogsteen A·U and G·C+ pairs; no RNA crystal structure has a long parallel Hoogsteen
  duplex without the Watson-Crick strand);
* the trans Hoogsteen/Hoogsteen A·A duplex of PDB 4JRD (``pairing="hh"``), as a check of the measures.

Entries: 3P22 (KSHV PAN ENE + A9), 4PLX (MALAT1 ENE + A-rich tract), 6SVS (U·A-U-rich triple helix),
7JNH (double ENE + poly(A) 28-mer).  Pairs are found from their H-bond donor-acceptor distances (at most
``HB_CUT`` Å) in the first model (alternate locations: the first); a triple is a purine with a
Watson-Crick and a Hoogsteen partner; a step joins two triples whose three strands are linked (O3'-P below
2 Å: purine and Hoogsteen strand 5'->3', the Watson-Crick strand 3'->5').  All chains of the asymmetric
unit are used.

Measures (the bug report's): one level is one base pair or triple; TWIST and RISE are the screw that maps
level i onto level i+1 (rigid fit of the base atoms and C1' of every strand of the level); STACKING is the
separation of consecutive level base planes (plane fitted through the base heavy atoms of each level, the
distance of the two centroids along the mean normal).

The builder's constants (``_EXPERIMENT_*`` in mdatk/builder.py) are the output of::

    python3 tools/derive_hoogsteen_geometry.py DIR      # DIR: the mmCIF files <ID>.cif

(files from https://files.rcsb.org/download/<ID>.cif), and the precomputed helix fits (the
``EXPERIMENTAL_KINDS`` entries of ``_HELIX_START``) of::

    python3 tools/derive_hoogsteen_geometry.py --fit

(the builder's own fit, builder._solve_fit, from several starts, with the constants in builder.py).

Result of the run for MDATK 0.1.3 (3.5 Å H-bond cut-off): 67 levels (62 U·A-U, 5 C+·G-C), 47 steps --
3P22 chains A/B, C/D, E/F, G/H: 20 triples; 4PLX chains A, B, C: 24; 6SVS chains A, B: 15; 7JNH chains
A/B: 8 (A9 / poly(A) purine strands with the U-rich ENE strands).  The triples (third strand / purine /
Watson-Crick strand, chain and residue numbers; the script prints them):
3P22 A:U8-12/B:A5-9/A:U31-27, C:U8-12/D:A4-8/C:U31-27, E:U8-12/F:A5-9/E:U31-27, G:U8-12/H:A4-8/G:U31-27;
4PLX A:U7-11,C12,U13,U15/A:A66-70,G71,A73,A75/A:U47-43,C42,U40,U38,
     B:U8-11,C12,U13-15/B:A67-70,G71,A73-75/B:U46-43,C42,U40-38,
     C:U8-11,C12,U13,U14,U16/C:A67-70,G71,A73-75/C:U46-43,C42,U40,U39,U38;
6SVS A:U7-11,C12,U13,U16/A:A69-73,G74,A75,A78/A:U50-46,C45,U44,U41,
     B:U7,U9,U11,C12,U13,U14,U17/B:A69,A71,A73,G74,A75,A76,A78/B:U50,U48,U46,C45,U44,U43,U41;
7JNH B:U10-13,U26-29/A:A11-14,A25-28/B:U78-75,U63-60.
Pyrimidine-motif triplex: twist 30.65 ± 1.91°, rise 3.03 ± 0.19 Å, stacking 3.27 ± 0.08 Å; Hoogsteen pairs
(purine + Hoogsteen strand): twist 30.70 ± 3.02°, rise 2.94 ± 0.25 Å, stacking 3.28 ± 0.08 Å (n 47 each);
H-bonds 2.95 ± 0.22 Å (U·A-U), 2.85 ± 0.17 Å (C+·G-C).  4JRD (hh, 9 steps): twist 40.95 ± 3.42°, rise
3.71 ± 0.14 Å, stacking 3.73 ± 0.10 Å.  Levels are expressed in the frame of the MDATK
strand-1 nucleoside (``builder._core``: the Arnott base on the 4JRD nucleotide), fitted on the base atoms
and C1' of each experimental strand-1 purine; the pose of each partner is the MDATK nucleoside fitted on the
mean base atoms and C1' of that strand; the step screw is the mean of the per-step screws in that frame.
"""
from __future__ import annotations

import math
import os
import shlex
import sys
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from mdatk import builder as B  # noqa: E402
from mdatk.spatial import kabsch  # noqa: E402

ENTRIES = ("3P22", "4PLX", "6SVS", "7JNH")
HB_CUT = 3.5  # Å, donor-acceptor distance of a base-base H-bond
LINK_CUT = 2.0  # Å, O3'-P of linked residues
BASE_HEAVY = {b: tuple(n for n in B.BASE_NAMES[b]) for b in "ACGU"}
# H-bonds (purine atom, pyrimidine atom) that identify the pairs; all must be within HB_CUT
WC = {("A", "U"): (("N1", "N3"), ("N6", "O4")), ("G", "C"): (("N1", "N3"), ("O6", "N4"), ("N2", "O2"))}
HOOG = {("A", "U"): (("N7", "N3"), ("N6", "O4")), ("G", "C"): (("N7", "N3"), ("O6", "N4"))}
HH = (("N6", "N7"), ("N7", "N6"))


def read_cif(path: str):
    """Residues (chain, number, insertion code, name, {atom: xyz}) of the first model, in file order."""
    with open(path) as f:
        lines = f.read().splitlines()
    cols, rows, i = [], [], 0
    while i < len(lines):
        if lines[i].startswith("_atom_site."):
            while lines[i].startswith("_atom_site."):
                cols.append(lines[i].split(".", 1)[1].strip())
                i += 1
            while i < len(lines) and not lines[i].startswith(("#", "loop_", "_")):
                rows.append(shlex.split(lines[i]))
                i += 1
            break
        i += 1
    c = {k: n for n, k in enumerate(cols)}
    out: Dict[Tuple, Dict] = {}
    order: List[Tuple] = []
    model = None
    for r in rows:
        if model is None:
            model = r[c["pdbx_PDB_model_num"]]
        if r[c["pdbx_PDB_model_num"]] != model:
            continue
        alt = r[c["label_alt_id"]]
        name = r[c["auth_comp_id"]]
        if name not in ("A", "C", "G", "U"):
            continue
        key = (r[c["auth_asym_id"]], int(r[c["auth_seq_id"]]), r[c["pdbx_PDB_ins_code"]].replace("?", ""), name)
        if key not in out:
            out[key] = {}
            order.append(key)
        atom = r[c["auth_atom_id"]]
        if atom in out[key] or alt not in (".", "A", "?"):
            continue
        out[key][atom] = np.array([float(r[c["Cartn_x"]]), float(r[c["Cartn_y"]]), float(r[c["Cartn_z"]])])
    return [(k, out[k]) for k in order]


def links(residues) -> Dict[int, int]:
    """index -> index of the 3' neighbour (O3'-P below LINK_CUT)."""
    nxt = {}
    for i, ((ch, *_), a) in enumerate(residues):
        if i + 1 < len(residues) and residues[i + 1][0][0] == ch:
            b = residues[i + 1][1]
            if "O3'" in a and "P" in b and np.linalg.norm(a["O3'"] - b["P"]) < LINK_CUT:
                nxt[i] = i + 1
    return nxt


def bonded(a, b, bonds) -> bool:
    return all(x in a and y in b and np.linalg.norm(a[x] - b[y]) <= HB_CUT for x, y in bonds)


# atoms of a step fit: the ring atoms, C1' and the exocyclic atoms common to A/G (purines: N6 / O6 at C6)
# and to C/U (pyrimidines: O2, O4 / N4 at C4), so that steps between unlike levels are measured alike
STEP_ATOMS = {"A": ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4", "C1'"),
              "G": ("N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N3", "C4", "C1'"),
              "U": ("N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6", "C1'"),
              "C": ("N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6", "C1'")}


def step_atoms(residues, members) -> np.ndarray:
    return np.array([residues[i][1][n] for i in members for n in STEP_ATOMS[residues[i][0][3]]])


def level_atoms(residues, members) -> np.ndarray:
    rows = []
    for i in members:
        (_k, atoms) = residues[i]
        base = residues[i][0][3]
        rows += [atoms[n] for n in BASE_HEAVY[base] + ("C1'",)]
    return np.array(rows)


def complete(residues, i) -> bool:
    base = residues[i][0][3]
    return all(n in residues[i][1] for n in BASE_HEAVY[base] + ("C1'",) + B._SUGAR)


def worst(a, b, bonds) -> float:
    """Longest donor-acceptor distance of ``bonds`` (inf: an atom missing)."""
    return max((np.linalg.norm(a[x] - b[y]) if x in a and y in b else math.inf) for x, y in bonds)


def triples(residues):
    """(purine, Watson-Crick partner, Hoogsteen partner) index triples: the partner with the shortest
    longest H-bond of each edge, all H-bonds within HB_CUT."""
    pur = [i for i, (k, _a) in enumerate(residues) if k[3] in "AG" and complete(residues, i)]
    pyr = [i for i, (k, _a) in enumerate(residues) if k[3] in "CU" and complete(residues, i)]
    out = []
    for p in pur:
        a, pb = residues[p][1], residues[p][0][3]
        best = []
        for table in (WC, HOOG):
            cand = [(worst(a, residues[q][1], table[(pb, residues[q][0][3])]), q) for q in pyr
                    if (pb, residues[q][0][3]) in table]
            cand = [c for c in cand if c[0] <= HB_CUT]
            best.append(min(cand)[1] if cand else None)
        if None not in best and best[0] != best[1]:
            out.append((p, best[0], best[1]))
    return out


def hh_pairs(residues):
    a_res = [i for i, (k, _a) in enumerate(residues) if k[3] == "A" and complete(residues, i)]
    out = []
    for i in a_res:
        for j in a_res:
            if residues[i][0][0] < residues[j][0][0] and bonded(residues[i][1], residues[j][1], HH):
                out.append((i, j))
    return out


def screw_of(rot: np.ndarray, mc: np.ndarray, rc: np.ndarray) -> Tuple[float, float, np.ndarray, np.ndarray]:
    """(twist degrees, rise Å, unit axis, point on the axis) of x -> (x - mc) R^T + rc."""
    t = rc - mc @ rot.T
    angle = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(rot) - 1) / 2))))
    w = np.array([rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]])
    u = w / np.linalg.norm(w)
    rise = float(t @ u)
    # point on the axis: (I - R) p = t - rise u (least squares)
    p = np.linalg.lstsq(np.eye(3) - rot, t - rise * u, rcond=None)[0]
    return angle, rise, u, p


def step_screw(x0: np.ndarray, x1: np.ndarray):
    return screw_of(*kabsch(x0, x1))


def plane(x: np.ndarray):
    c = x.mean(axis=0)
    return c, np.linalg.svd(x - c)[2][2]


def stacking(b0: np.ndarray, b1: np.ndarray) -> float:
    c0, n0 = plane(b0)
    c1, n1 = plane(b1)
    if n0 @ n1 < 0:
        n1 = -n1
    n = (n0 + n1) / np.linalg.norm(n0 + n1)
    return float(abs((c1 - c0) @ n))


def base_only(residues, members) -> np.ndarray:
    rows = []
    for i in members:
        base = residues[i][0][3]
        rows += [residues[i][1][n] for n in BASE_HEAVY[base]]
    return np.array(rows)


def core_xyz(base: str) -> np.ndarray:
    c = B._core(base)
    return np.array([c[n] for n in BASE_HEAVY[base] + ("C1'",)])


def to_core_frame(residues, purine: int):
    """(rot, mc, rc) mapping crystal coordinates into the frame of the MDATK strand-1 nucleoside."""
    base = residues[purine][0][3]
    x = level_atoms(residues, [purine])
    return kabsch(x, core_xyz(base))


def mean_rotation(rots: List[np.ndarray]) -> np.ndarray:
    m = np.sum(rots, axis=0)
    u, _s, vt = np.linalg.svd(m)
    return u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt


def rotvec(rot: np.ndarray) -> np.ndarray:
    angle = math.acos(max(-1.0, min(1.0, (np.trace(rot) - 1) / 2)))
    if angle < 1e-12:
        return np.zeros(3)
    w = np.array([rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]])
    return w / np.linalg.norm(w) * angle


def chi(atoms, base) -> float:
    n, c = B.GLYCOSIDIC[base][0], B.GLYCOSIDIC[base][1]
    return float(B._dihedral(atoms["O4'"], atoms["C1'"], atoms[n], atoms[c]))


def stats(v) -> Tuple[float, float, int]:
    v = np.asarray(v, dtype=float)
    return float(v.mean()), float(v.std(ddof=1)) if len(v) > 1 else 0.0, len(v)


def circular(v) -> Tuple[float, float, int]:
    """Circular mean and standard deviation (degrees) of angles."""
    a = np.radians(np.asarray(v, dtype=float))
    m = math.atan2(np.sin(a).mean(), np.cos(a).mean())
    d = (a - m + math.pi) % (2 * math.pi) - math.pi
    return math.degrees(m), float(np.degrees(d).std(ddof=1)) if len(d) > 1 else 0.0, len(d)


def fmt(name, v, unit="", angles=False) -> str:
    m, s, n = (circular if angles else stats)(v)
    return f"{name}: {m:.2f} ± {s:.2f}{unit} (n {n})"


def derive(directory: str):
    levels = {"th": [], "hoogsteen": []}  # (entry, residues, members, kind of level)
    steps = {"th": [], "hoogsteen": []}
    used = defaultdict(list)
    for entry in ENTRIES:
        res = read_cif(os.path.join(directory, entry + ".cif"))
        nxt = links(res)
        prv = {b: a for a, b in nxt.items()}
        found = triples(res)
        by_purine = {p: (p, w, h) for p, w, h in found}
        for p, w, h in found:
            label = res[h][0][3] + res[p][0][3] + res[w][0][3]  # third·purine-WC partner
            levels["th"].append((entry, res, (p, w, h), label))
            levels["hoogsteen"].append((entry, res, (p, h), label[:2]))
            used[entry].append(tuple(f"{res[i][0][0]}{res[i][0][3]}{res[i][0][1]}{res[i][0][2]}" for i in (h, p, w)))
            q = nxt.get(p)
            if q in by_purine:
                _q, w2, h2 = by_purine[q]
                if nxt.get(h) == h2:
                    steps["hoogsteen"].append((entry, res, (p, h), (q, h2)))
                    if prv.get(w) == w2:
                        steps["th"].append((entry, res, (p, w, h), (q, w2, h2)))
    return levels, steps, used


def hh_reference(directory: str):
    res = read_cif(os.path.join(directory, "4JRD.cif"))
    nxt = links(res)
    pairs = hh_pairs(res)
    by = {i: (i, j) for i, j in pairs}
    st = []
    for i, j in pairs:
        if nxt.get(i) in by and by[nxt[i]][1] == nxt.get(j):
            st.append((res, (i, j), by[nxt[i]]))
    return st


def rms(v) -> float:
    return float(np.sqrt(np.mean(np.square(v))))


def report(directory: str) -> dict:
    """Print the levels, steps and measures; return the builder's constants (``_EXPERIMENT``)."""
    levels, steps, used = derive(directory)
    print("# entries and triples (third strand / purine strand / Watson-Crick strand: chain, base, number)")
    for entry, rows in used.items():
        print(f"#  {entry}: {len(rows)} triples: " + " ".join("/".join(r) for r in rows))
    out = {}
    for kind, name in (("th", "triplex-hoogsteen"), ("hoogsteen", "hoogsteen")):
        lv, st = levels[kind], steps[kind]
        types = defaultdict(int)
        for *_x, label in lv:
            types[label] += 1
        print(f"\n## {name}: {len(lv)} levels {dict(types)}, {len(st)} steps (all strands linked)")
        twist, rise, stack = [], [], []
        rel = []  # step screws in the frame of the strand-1 nucleoside of level i
        for entry, res, m0, m1 in st:
            tw, ri, _u, _p = step_screw(step_atoms(res, m0), step_atoms(res, m1))
            twist.append(tw)
            rise.append(ri)
            stack.append(stacking(base_only(res, m0), base_only(res, m1)))
            r0, a0, b0 = to_core_frame(res, m0[0])  # the step in the frame of the strand-1 nucleoside of level i
            rot, mc, rc = kabsch((step_atoms(res, m0) - a0) @ r0.T + b0, (step_atoms(res, m1) - a0) @ r0.T + b0)
            rel.append((rot, rc - mc @ rot.T))  # x -> x rot^T + shift
        print(fmt("twist", twist, "°"), "|", fmt("rise", rise, " Å"), "|", fmt("stacking", stack, " Å"))
        rot = mean_rotation([r for r, _s in rel])
        shift = np.mean([s for _r, s in rel], axis=0)
        tw, ri, u, p = screw_of(rot, np.zeros(3), shift)
        dev_rot = [math.degrees(np.linalg.norm(rotvec(r @ rot.T))) for r, _s in rel]
        dev_shift = [float(np.linalg.norm(s - shift)) for _r, s in rel]
        print(f"mean step (strand-1 frame): twist {tw:.2f}° rise {ri:.2f} Å; steps about it: rms "
              f"{rms(dev_rot):.2f}° and {rms(dev_shift):.2f} Å")
        const = {"twist": stats(twist), "rise": stats(rise), "stacking": stats(stack),
                 "step": (tuple(rotvec(rot)), tuple(shift)), "step_spread": (rms(dev_rot), rms(dev_shift))}
        # poses of the partner strands per level type, in the frame of the strand-1 nucleoside
        poses, pose_rot, pose_shift, pair_angles = {}, [], [], {}
        for label in sorted(types):
            sel = [x for x in lv if x[3] == label]
            purine = label[1]
            partners = ((1, label[2]), (2, label[0])) if kind == "th" else ((1, label[0]),)
            for slot, base in partners:
                xs, chis = [], []
                for entry, res, members, _l in sel:
                    r, mc, rc = to_core_frame(res, members[0])
                    xs.append((level_atoms(res, [members[slot]]) - mc) @ r.T + rc)
                    chis.append(chi(res[members[slot]][1], base))
                mean = np.mean(xs, axis=0)
                rp, mp, rcp = kabsch(core_xyz(base), mean)
                rots = [math.degrees(np.linalg.norm(rotvec(kabsch(core_xyz(base), x)[0] @ rp.T))) for x in xs]
                shifts = [float(np.linalg.norm(x.mean(axis=0) - mean.mean(axis=0))) for x in xs]
                pose_rot += rots
                pose_shift += shifts
                poses[(slot, purine, base)] = (tuple(rotvec(rp)), tuple(rcp - mp @ rp.T))
                # angle of the base planes of the pair (propeller and buckle)
                tilt = [math.degrees(math.acos(min(1.0, abs(plane(base_only(res, [m[0]]))[1]
                                                            @ plane(base_only(res, [m[slot]]))[1]))))
                        for _e, res, m, _l in sel]
                pair_angles[(slot, purine, base)] = stats(tilt)[:2]
                print(f"pose {label} strand {slot + 1} ({base}): n {len(xs)}, about the mean: rms {rms(rots):.1f}° "
                      f"{rms(shifts):.2f} Å; " + fmt("chi", chis, "°", True) + "; "
                      + fmt("base-plane angle", tilt, "°"))
            first = [chi(res[m[0]][1], purine) for _e, res, m, _l in sel]
            print(f"  strand 1 ({purine}) " + fmt("chi", first, "°", True))
            hb = []
            for entry, res, members, _l in sel:
                a = res[members[0]][1]
                for slot, base in partners:
                    table = WC if (kind == "th" and slot == 1) else HOOG
                    hb += [np.linalg.norm(a[x] - res[members[slot]][1][y]) for x, y in table[(purine, base)][:2]]
            print("  " + fmt("H-bonds (donor-acceptor)", hb, " Å"))
        const["poses"] = poses
        const["pose_spread"] = (rms(pose_rot), rms(pose_shift))
        const["pair_angles"] = pair_angles
        # sugar of each strand: the 4JRD sugar of builder._core turned about C1' onto the mean experimental
        # sugar, in the glycosidic frame (C1' and the glycosidic N, C4 / C2, C8 / C6 of builder.GLYCOSIDIC)
        sugars = []
        for slot in range(len(lv[0][2])):
            xs = []
            for entry, res, members, _l in lv:
                i = members[slot]
                base = res[i][0][3]
                frame = ("C1'",) + B.GLYCOSIDIC[base]
                core = B._core(base)
                r, mc, rc = kabsch(np.array([res[i][1][n] for n in frame]), np.array([core[n] for n in frame]),
                                   np.array([2.0, 2.0, 1.0, 1.0]))
                xs.append((np.array([res[i][1][n] for n in B._SUGAR]) - mc) @ r.T + rc)
            mean = np.mean(xs, axis=0)
            core = B._core("A")  # the same 4JRD sugar for every base
            c1 = core["C1'"]
            ref = np.array([core[n] for n in B._SUGAR]) - c1
            u, _s, vt = np.linalg.svd(ref.T @ (mean - c1))
            rot = (u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt).T
            fit = float(np.sqrt(((ref @ rot.T + c1 - mean) ** 2).sum(-1).mean()))
            spread = [float(np.sqrt(((x - mean) ** 2).sum(-1).mean())) for x in xs]
            sugars.append(tuple(rotvec(rot)))
            print(f"sugar strand {slot + 1}: 4JRD sugar turned {math.degrees(np.linalg.norm(rotvec(rot))):.1f}° "
                  f"about C1' (rmsd to the mean sugar {fit:.2f} Å; "
                  + fmt("nucleotides to the mean", spread, " Å") + ")")
        const["sugars"] = tuple(sugars)
        out[name] = const
    hh = hh_reference(directory)
    tw, ri, sk = [], [], []
    for res, m0, m1 in hh:
        a, b, *_x = step_screw(step_atoms(res, m0), step_atoms(res, m1))
        tw.append(a)
        ri.append(b)
        sk.append(stacking(base_only(res, m0), base_only(res, m1)))
    print(f"\n## hh (4JRD, chains A/B): {len(hh)} steps", fmt("twist", tw, "°"), "|", fmt("rise", ri, " Å"), "|",
          fmt("stacking", sk, " Å"))
    out["hh"] = {"twist": stats(tw), "rise": stats(ri), "stacking": stats(sk)}
    return out


def literal(value, digits=5):
    """Python source of the constants (floats rounded)."""
    if isinstance(value, dict):
        return "{" + ", ".join(f"{literal(k)}: {literal(v, digits)}" for k, v in value.items()) + "}"
    if isinstance(value, (tuple, list)):
        inner = ", ".join(literal(v, digits) for v in value)
        return "(" + inner + ("," if len(value) == 1 else "") + ")"
    if isinstance(value, (float, np.floating)):
        return repr(round(float(value), digits))
    return repr(value)


def refit(kind: str, rounds: int = 40) -> Tuple[float, ...]:
    """The builder's helix fit of ``kind`` (builder._solve_fit with the constants now in builder.py) from
    several starts (the stored _HELIX_START, the experimental helix with A-form and with trans-gamma
    strand-1 backbones), each repeated until it no longer moves; the parameters of the lowest cost."""
    n_s = len(B._HELICES[kind])
    starts = [np.array(B._HELIX_START[kind], dtype=float)]
    for gamma in (58.0, 100.0, 180.0):
        starts.append(np.concatenate([np.zeros(6 * n_s), [0.0, gamma, 174.0] + [0.0, 58.0, 174.0] * (n_s - 1)]))
    best = None
    for k, p in enumerate(starts):
        cost = math.inf
        for _ in range(rounds):
            new, c = B._solve_fit(kind, p)
            done = np.abs(new - p).max() < 1e-4
            p, cost = new, c
            if done:
                break
        screw = B._unpack_fit(kind, p)[0]
        print(f"# {kind} start {k}: cost {cost:.4f}, twist {screw.twist:.2f}°, rise {screw.rise:.3f} Å")
        if best is None or cost < best[0] - 1e-6:
            best = (cost, p)
    return tuple(round(float(v), 4) for v in best[1])


if __name__ == "__main__":
    if "--fit" in sys.argv:  # the helix fits of builder.EXPERIMENTAL_KINDS (from the constants in builder.py)
        for kind in B.EXPERIMENTAL_KINDS:
            print(f"    {kind!r}: {refit(kind)},")
        sys.exit(0)
    constants = report(sys.argv[1] if len(sys.argv) > 1 else ".")
    print("\n_EXPERIMENT = {")
    for kind, v in constants.items():
        print(f"    {kind!r}: {{")
        for k, val in v.items():
            print(f"        {k!r}: {literal(val)},")
        print("    },")
    print("}")
