"""Whose hand do zeta and alpha follow across a D/L junction?  A test without a force field, a base or an NMR spectrum
(docs/VALIDATION_DL7.md, *The junction rule*).

At a phosphate that joins a D and an L nucleotide a force field must choose the hand of its zeta and alpha terms.
MDATK gives each term the hand of its inner oxygen's sugar: zeta (C3'-O3'-P-O5') that of the O3' side, alpha
(O3'-P-O5'-C5') that of the O5' side.  This script measures the choice on the smallest molecule that has it, a
sugar-phosphate-sugar with each base replaced by a hydrogen (37 atoms, charge -1), in two versions:

  DD   both sugars D
  DL   the 5' sugar D, the 3' sugar L (the LD junction is its mirror image, so it adds nothing)

Both are scanned over zeta and alpha with an energy model that gives a molecule and its mirror image the same energy,
so that nothing in it knows a convention.  The part of the energy that is odd in a torsion (V(x) - V(-x)) is its
handedness.  Going from DD to DL, the odd part that comes from the 5' (O3'-side) sugar stays and the part that comes
from the 3' (O5'-side) sugar changes sign, so the two follow from the sum and the difference:

  O3' side = (odd DD + odd DL) / 2        O5' side = (odd DD - odd DL) / 2

These are whole energies.  The rest of a force field (charges, radii, angles) has part of their handedness already and
needs no rule for it; its zeta and alpha terms supply what is missing.  ``amber`` puts the same question to that part:
it runs the grid in Amber without any term across the two P-O bonds, and ``fit`` then also splits what is left of each
energy after subtracting it.

Why without the bases, and without Amber's own terms: a scan of whole dinucleotides against QM fails its own control.
For an ordinary D-D step it does not return the hand the force field has, because Amber and QM differ by 1.4-2 kcal/mol
over such a scan and the terms in question are worth 0.3 (zeta) and 1 (alpha) kcal/mol; and OL21's alpha / gamma terms
are a compromise between B- and Z-DNA (Zgarbova et al. 2021), not a QM profile.

Commands
  scan  [--engine aimnet2|gfn2] [--form b|a] [--step 20] [--jobs 4] [--out DIR]
        the relaxed zeta/alpha grids (both ways round, the lower energy kept), every other backbone torsion held at its
        B-DNA (or, form a, A-RNA) value, mirrored in the L sugar; then the energies of every installed engine
  orca  [--every 60] [--nprocs 8] [--method "..."] [--out DIR]
        ORCA single points on every 60 degrees of the scan's grid (72 points), and orca/run_orca.sh: a DFT check
  amber [--ff OL21] [--jobs 2] [--out DIR]
        the scan's grid in Amber without its zeta and alpha terms (needs AmberTools: tleap, ParmEd, sander's Python)
  fit   [--out DIR]
        the handedness of each torsion from each side, for every energy the scan has; once ORCA has run, for its
        energies and for each scan corrected to them; after ``amber``, for what is left for the terms
  all   scan, then fit

Needs numpy, scipy and an energy model: AIMNet2 (``pip install "aimnet[hf]"``; wB97M-D3 level; Anstine, Zubatyuk &
Isayev 2025; downloads its weights once) or GFN2-xTB (``pip install tblite``; Bannwarth et al. 2019), better both.
About 15 minutes on four cores.
"""

import argparse
import glob
import importlib.util
import json
import math
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

HARTREE, EV, BOHR = 627.5095, 23.060548, 1.8897259886  # kcal/mol, kcal/mol, 1 / Angstrom
KB = 0.0019872
NUMBER = {"H": 1, "C": 6, "O": 8, "P": 15}
# D-p-D at the B-DNA values (AIMNet2 geometry); HB is the hydrogen in the base's place
MODEL = (
    (1, "HO5'", -3.386, 2.870, 3.341), (1, "O5'", -2.827, 2.239, 2.890), (1, "C5'", -1.660, 2.041, 3.680),
    (1, "H5'", -1.922, 1.647, 4.668), (1, "H5''", -1.114, 2.983, 3.808), (1, "C4'", -0.747, 1.042, 2.988),
    (1, "H4'", 0.154, 0.934, 3.594), (1, "O4'", -1.401, -0.222, 2.908), (1, "C1'", -1.274, -0.716, 1.573),
    (1, "H1'", -0.365, -1.314, 1.472), (1, "HB", -2.129, -1.358, 1.371), (1, "C3'", -0.338, 1.450, 1.561),
    (1, "H3'", -0.557, 2.496, 1.355), (1, "C2'", -1.197, 0.524, 0.701), (1, "H2'", -2.185, 0.966, 0.571),
    (1, "H2''", -0.734, 0.365, -0.267), (1, "O3'", 1.065, 1.251, 1.443), (2, "P", 1.800, 1.736, 0.045),
    (2, "OP1", 3.256, 1.712, 0.303), (2, "OP2", 1.054, 2.894, -0.502), (2, "O5'", 1.432, 0.450, -0.934),
    (2, "C5'", 1.908, -0.816, -0.540), (2, "H5'", 1.642, -1.043, 0.494), (2, "H5''", 2.998, -0.854, -0.631),
    (2, "C4'", 1.302, -1.870, -1.449), (2, "H4'", 1.772, -2.834, -1.251), (2, "O4'", -0.093, -2.005, -1.192),
    (2, "C1'", -0.839, -1.660, -2.357), (2, "H1'", -1.175, -2.576, -2.850), (2, "HB", -1.712, -1.084, -2.059),
    (2, "C3'", 1.455, -1.515, -2.923), (2, "H3'", 2.291, -0.832, -3.066), (2, "C2'", 0.113, -0.879, -3.252),
    (2, "H2'", 0.137, 0.163, -2.952), (2, "H2''", -0.134, -0.963, -4.310), (2, "O3'", 1.659, -2.732, -3.654),
    (2, "HO3'", 1.752, -2.493, -4.578))
KEYS = tuple((r, a) for r, a, *_ in MODEL)
QUADS = {"zeta": ((1, "C3'"), (1, "O3'"), (2, "P"), (2, "O5'")),
         "alpha": ((1, "O3'"), (2, "P"), (2, "O5'"), (2, "C5'")),
         "epsilon": ((1, "C4'"), (1, "C3'"), (1, "O3'"), (2, "P")),
         "beta": ((2, "P"), (2, "O5'"), (2, "C5'"), (2, "C4'")),
         "gamma": ((2, "O5'"), (2, "C5'"), (2, "C4'"), (2, "C3'")),
         "nu2 1": ((1, "C1'"), (1, "C2'"), (1, "C3'"), (1, "C4'")),
         "nu2 2": ((2, "C1'"), (2, "C2'"), (2, "C3'"), (2, "C4'")),
         "HO5'": ((1, "HO5'"), (1, "O5'"), (1, "C5'"), (1, "C4'")),
         "HO3'": ((2, "HO3'"), (2, "O3'"), (2, "C3'"), (2, "C4'"))}
# the held torsions of a D sugar (degrees): B-DNA (C2'-endo) and A-RNA (C3'-endo); an L sugar's are mirrored
FORMS = {"b": {"epsilon": -175.0, "beta": 172.0, "gamma": 50.0, "nu2": -33.0, "HO5'": 180.0, "HO3'": 180.0},
         "a": {"epsilon": -152.0, "beta": 175.0, "gamma": 54.0, "nu2": 37.0, "HO5'": 180.0, "HO3'": 180.0}}
SIDE = {"epsilon": 0, "HO5'": 0, "nu2 1": 0, "beta": 1, "gamma": 1, "nu2 2": 1, "HO3'": 1}  # whose sugar holds it
HANDS = {"DD": ("D", "D"), "DL": ("D", "L")}
START = {"b": (-80, -60), "a": (-80, -60)}  # zeta, alpha of the D helix, where a scan begins (alpha mirrored for DL)
HOLD = 600.0  # kcal/mol: the held torsions' k (1 - cos)
WINDOW, WEIGHT_T, HARMONICS = 12.0, 1200.0, 3  # the fit: points within 12 kcal/mol, Boltzmann weights at 1200 K


# ------------------------------------------------------------------------------------------------ geometry
def numbers():
    return np.array([NUMBER["P" if a == "P" else a[0]] for _r, a in KEYS])


def quads():
    index = {k: i for i, k in enumerate(KEYS)}
    return {n: tuple(index[k] for k in q) for n, q in QUADS.items()}


def dihedral_gradient(x, q):
    """A torsion (radians) of the atoms ``q`` and its gradient on each of them."""
    i, j, k, m = (x[n] for n in q)
    f, g, h = i - j, j - k, m - k
    a, b = np.cross(f, g), np.cross(h, g)
    lg, a2, b2 = np.linalg.norm(g), a @ a, b @ b
    phi = math.atan2(np.cross(b, a) @ g / lg, a @ b)
    fg, hg = f @ g, h @ g
    di, dm = -lg / a2 * a, lg / b2 * b
    dj = lg / a2 * a + fg / (a2 * lg) * a - hg / (b2 * lg) * b
    dk = -fg / (a2 * lg) * a + hg / (b2 * lg) * b - lg / b2 * b
    return phi, (di, dj, dk, dm)


def dihedral(x, q):
    return math.degrees(dihedral_gradient(np.asarray(x, dtype=float), q)[0])


def bonds(x):
    """The covalent bonds of the 37 atoms by distance: a set of index pairs."""
    r = {1: 0.38, 6: 0.80, 8: 0.74, 15: 1.12}
    z = numbers()
    return {(i, j) for i in range(len(z)) for j in range(i)
            if not (z[i] == z[j] == 1) and np.linalg.norm(x[i] - x[j]) < r[z[i]] + r[z[j]] + 0.12}


def neighbours():
    """The bonded atoms of each atom, from the D-p-D model (the same molecule in both versions)."""
    out = [set() for _ in KEYS]
    for i, j in bonds(model("DD")):
        out[i].add(j)
        out[j].add(i)
    return out


def turn(x, q, target):
    """``x`` with the torsion ``q`` turned to ``target`` (degrees) about its middle bond."""
    a, b = q[1], q[2]
    links = neighbours()
    side, todo = {b}, [b]
    while todo:
        for j in links[todo.pop()] - side - {a}:
            side.add(j)
            todo.append(j)
    side = sorted(side)
    u = (x[b] - x[a]) / np.linalg.norm(x[b] - x[a])
    cross = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    t = math.radians(target - dihedral(x, q))
    rot = np.eye(3) + math.sin(t) * cross + (1 - math.cos(t)) * cross @ cross
    y = x.copy()
    y[side] = (x[side] - x[b]) @ rot.T + x[b]
    return y


def model(kind):
    """Coordinates of DD, or of DL: DD with everything beyond its phosphorus on the 3' side from its mirror image."""
    x = np.array([v for _r, _a, *v in MODEL])
    if kind == "DD":
        return x
    index = {k: i for i, k in enumerate(KEYS)}
    image = x * np.array([-1.0, 1.0, 1.0])
    # the phosphate groups on each other; a mirror image has OP1 and OP2 exchanged
    here = [index[k] for k in ((1, "O3'"), (2, "P"), (2, "OP1"), (2, "OP2"), (2, "O5'"))]
    there = [index[k] for k in ((1, "O3'"), (2, "P"), (2, "OP2"), (2, "OP1"), (2, "O5'"))]
    p, q = image[there], x[here]
    cp, cq = p.mean(axis=0), q.mean(axis=0)
    u, _s, vt = np.linalg.svd((p - cp).T @ (q - cq))
    rot = vt.T @ np.diag([1.0, 1.0, np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
    image = (image - cp) @ rot.T + cq
    y = x.copy()
    for i, (r, a) in enumerate(KEYS):
        if r == 2 and a not in ("P", "OP1", "OP2", "O5'"):
            y[i] = image[i]
    return y


def springs():
    """An energy without chemistry, to untangle a starting model: springs on the bonds and 1-3 distances of the D-p-D
    model (a mirror image has the same) and a push between atoms further apart in the molecule."""
    x0, links = model("DD"), neighbours()
    near, far = [], []
    for i in range(len(KEYS)):
        one = links[i]
        two = {k for j in one for k in links[j]} - one - {i}
        three = {k for j in two for k in links[j]} - two - one - {i}
        for j in range(i):
            if j in one or j in two:
                near.append((i, j, float(np.linalg.norm(x0[i] - x0[j])), 400.0 if j in one else 100.0))
            elif j not in three:
                h = (KEYS[i][1][0] == "H") + (KEYS[j][1][0] == "H")
                far.append((i, j, (3.1, 2.6, 2.2)[h], 50.0))
    (i1, j1, d1, k1), (i2, j2, d2, k2) = (tuple(np.array(c) for c in zip(*t)) for t in (near, far))

    def energy(x):
        g, e = np.zeros_like(x), 0.0
        for i, j, d0, k, only_close in ((i1, j1, d1, k1, False), (i2, j2, d2, k2, True)):
            v = x[i] - x[j]
            d = np.maximum(np.linalg.norm(v, axis=1), 1e-6)
            off = np.minimum(d - d0, 0.0) if only_close else d - d0
            e += float(np.sum(k * off ** 2))
            f = (2.0 * k * off / d)[:, None] * v
            np.add.at(g, i, f)
            np.add.at(g, j, -f)
        return e, g

    return energy


def hand(x, res):
    """'D' or 'L' of a sugar, from C4' (O4', C3', C5')."""
    at = {a: x[i] for i, (r, a) in enumerate(KEYS) if r == res}
    v = np.dot(np.cross(at["O4'"] - at["C4'"], at["C3'"] - at["C4'"]), at["C5'"] - at["C4'"])
    return "D" if v < 0 else "L"


def held(kind, form):
    """The held torsions and their values (degrees) in this model."""
    out = {}
    for n, side in SIDE.items():
        v = FORMS[form][n.split(" ")[0]]
        out[n] = v if HANDS[kind][side] == "D" else -v
    return out


# ------------------------------------------------------------------------------------------------ energy models
class Aimnet2:
    name = "aimnet2"

    def __init__(self):
        from aimnet.calculators import AIMNet2Calculator
        import torch

        self.torch, self.calc, self.z = torch, AIMNet2Calculator("isayevlab/aimnet2-wb97m-d3"), numbers()

    def __call__(self, x):
        r = self.calc({"coord": self.torch.tensor(np.asarray(x), dtype=self.torch.float32),
                       "numbers": self.torch.tensor(self.z), "charge": -1.0}, forces=True)
        return float(r["energy"].detach()) * EV, -r["forces"].detach().cpu().numpy().astype(float).reshape(-1, 3) * EV


class Gfn2:
    name = "gfn2"

    def __init__(self, water=False):
        from tblite.interface import Calculator

        self.make, self.z, self.water = Calculator, numbers(), water

    def __call__(self, x):
        c = self.make("GFN2-xTB", self.z, np.asarray(x) * BOHR, charge=-1)
        c.set("verbosity", 0)
        if self.water:
            c.add("alpb-solvation", "water")
        r = c.singlepoint()
        return r.get("energy") * HARTREE, r.get("gradient") * HARTREE * BOHR


def engine(name):
    try:
        return Aimnet2() if name == "aimnet2" else Gfn2()
    except ImportError as exc:
        what = 'pip install "aimnet[hf]"' if name == "aimnet2" else "pip install tblite"
        raise SystemExit(f"ERROR: the energy model {name} is not installed ({exc}): {what}") from None


def mirror_check(energy, x):
    """The energy difference (kcal/mol) between a geometry and its mirror image: zero for a model without a hand."""
    return abs(energy(x)[0] - energy(x * np.array([-1.0, 1.0, 1.0]))[0])


# ------------------------------------------------------------------------------------------------ the scan
def wrap(v):
    return int((v + 180) % 360 - 180)


def relax(energy, x, targets, steps, zero=0.0):
    """Minimise with the torsions ``targets`` (name -> degrees) held; returns (coordinates, energy + restraint)."""
    from scipy.optimize import minimize

    q = quads()

    def fun(v):
        y = v.reshape(-1, 3)
        e, g = energy(y)
        g = g.copy()
        for n, t in targets.items():
            phi, grad = dihedral_gradient(y, q[n])
            d = phi - math.radians(t)
            e += HOLD * (1.0 - math.cos(d))
            for i, gi in zip(q[n], grad):
                g[i] += HOLD * math.sin(d) * gi
        return e - zero, g.ravel()

    r = minimize(fun, np.asarray(x).ravel(), jac=True, method="L-BFGS-B",
                 options=dict(maxiter=steps, maxfun=2 * steps, ftol=1e-10, gtol=0.03))
    return r.x.reshape(-1, 3), float(r.fun) + zero


def starting(kind, form, z, a):
    """The model at zeta ``z`` and alpha ``a`` with its held torsions set, untangled by :func:`springs`."""
    q, fixed = quads(), held(kind, form)
    x = model(kind)
    for n in ("HO5'", "epsilon", "beta", "gamma", "HO3'"):
        x = turn(x, q[n], fixed[n])
    x = turn(turn(x, q["zeta"], z), q["alpha"], a)
    return relax(springs(), x, {**fixed, "zeta": z, "alpha": a}, 2000)[0]


def scan_one(job):
    """One model scanned one way round: {"zeta,alpha": point}."""
    kind, form, name, step, sign, out = job
    energy = engine(name)
    q, fixed = quads(), held(kind, form)
    zero = energy(model("DD"))[0]
    z0, a0 = START[form]
    a0 = a0 if HANDS[kind][1] == "D" else -a0
    first = bonds(model("DD"))
    x = starting(kind, form, z0, a0)
    x, _f = relax(energy, x, {**fixed, "zeta": z0, "alpha": a0}, 250, zero)
    points, t0 = {}, time.time()
    for i in range(0, 360, step):
        z = z0 + sign * i
        x, _f = relax(energy, turn(x, q["zeta"], z), {**fixed, "zeta": z, "alpha": a0}, 60, zero)
        y = x
        for j in range(0, 360, step):
            a = a0 + sign * j
            y, f = relax(energy, turn(y, q["alpha"], a), {**fixed, "zeta": z, "alpha": a}, 45, zero)
            points[f"{wrap(z)},{wrap(a)}"] = dict(total=f, intact=bonds(y) == first, xyz=np.round(y, 5).tolist(),
                                                  energies={name: energy(y)[0]})
        print(f"   {kind} {'+' if sign > 0 else '-'}: zeta {wrap(z)} done, {time.time() - t0:.0f} s", file=sys.stderr,
              flush=True)
    with open(os.path.join(out, f"part_{kind}_{'up' if sign > 0 else 'down'}.json"), "w") as fh:
        json.dump(points, fh)
    return kind, len(points), sum(not p["intact"] for p in points.values())


def best_points(parts):
    """The lower of the two ways round at every point, without those whose bonds changed."""
    out = {}
    for points in parts:
        for k, p in points.items():
            if p["intact"] and (k not in out or p["total"] < out[k]["total"]):
                out[k] = p
    return out


def cmd_scan(args):
    if 360 % args.step or any((v - 180) % args.step for v in START[args.form]):
        raise SystemExit(f"ERROR: --step {args.step}: a divisor of 360 that has 180 on its grid (10 or 20)")
    os.makedirs(args.out, exist_ok=True)
    energy = engine(args.engine)
    print(f"{args.engine}: a molecule and its mirror image differ by {mirror_check(energy, model('DL')):.1e} kcal/mol")
    jobs = [(kind, args.form, args.engine, args.step, sign, args.out) for kind in HANDS for sign in (1, -1)]
    if args.jobs > 1:
        for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ[v] = "1"  # one thread per process: read when a worker starts
        with multiprocessing.get_context("spawn").Pool(min(args.jobs, len(jobs))) as pool:
            done = pool.map(scan_one, jobs, chunksize=1)
    else:
        done = [scan_one(j) for j in jobs]
    extra = []
    for cls, kw, key in ((Aimnet2, {}, "aimnet2"), (Gfn2, {}, "gfn2"), (Gfn2, {"water": True}, "gfn2_water")):
        try:
            extra.append((key, cls(**kw)))
        except ImportError:
            print(f"   ({key}: not installed, left out)")
    for kind in HANDS:
        parts = []
        for way in ("up", "down"):
            with open(os.path.join(args.out, f"part_{kind}_{way}.json")) as fh:
                parts.append(json.load(fh))
        points = best_points(parts)
        for p in points.values():
            for key, model_ in extra:
                if key not in p["energies"]:
                    p["energies"][key] = model_(np.array(p["xyz"]))[0]
        with open(os.path.join(args.out, f"scan_{kind}.json"), "w") as fh:
            json.dump(dict(kind=kind, form=args.form, step=args.step, engine=args.engine, points=points), fh)
        broken = sum(b for k, _n, b in done if k == kind)
        print(f"wrote {os.path.join(args.out, f'scan_{kind}.json')}: {len(points)} points"
              + (f" ({broken} dropped: bonds changed)" if broken else ""))


# ------------------------------------------------------------------------------------------------ ORCA
def cmd_orca(args):
    folder = os.path.join(args.out, "orca")
    os.makedirs(folder, exist_ok=True)
    jobs = []
    for kind in HANDS:
        scan = read_scan(args.out, kind)
        for k, p in sorted(scan["points"].items()):
            z, a = (int(v) for v in k.split(","))
            if (z - 180) % args.every or (a - 180) % args.every:
                continue
            name = f"{kind}_{z}_{a}"
            atoms = "\n".join(f"{'P' if at == 'P' else at[0]:2s} {x:12.6f} {y:12.6f} {w:12.6f}"
                              for (_r, at), (x, y, w) in zip(KEYS, p["xyz"]))
            with open(os.path.join(folder, f"{name}.inp"), "w") as fh:
                fh.write(f"! {args.method}\n%pal nprocs {args.nprocs} end\n* xyz -1 1\n{atoms}\n*\n")
            jobs.append(name)
    with open(os.path.join(folder, "run_orca.sh"), "w") as fh:
        fh.write("#!/bin/bash\n# finished points are skipped, so it can be started again\ncd \"$(dirname \"$0\")\"\n"
                 "ORCA=${ORCA:-$(command -v orca)}  # ORCA wants its full path to run in parallel\n"
                 "for i in *.inp; do\n  n=${i%.inp}\n  grep -q 'ORCA TERMINATED NORMALLY' \"$n.out\" 2>/dev/null || "
                 "\"$ORCA\" \"$i\" > \"$n.out\"\ndone\n")
    print(f"wrote {len(jobs)} ORCA inputs and {folder}/run_orca.sh; then: python3 junction_hand.py fit "
          f"--out {args.out}")


def orca_energies(folder, kind):
    """{"zeta,alpha": kcal/mol} of the finished ORCA single points."""
    out = {}
    for path in glob.glob(os.path.join(folder, "orca", f"{kind}_*.out")):
        with open(path, errors="replace") as fh:
            text = fh.read()
        found = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
        if found and "ORCA TERMINATED NORMALLY" in text:
            z, a = os.path.basename(path)[len(kind) + 1:-4].split("_")
            out[f"{z},{a}"] = float(found[-1]) * HARTREE
    return out


def orca_in_water(folder):
    """Whether ORCA's inputs name a solvent model."""
    for path in glob.glob(os.path.join(folder, "orca", "*.inp"))[:1]:
        with open(path) as fh:
            return bool(re.search("CPCM|SMD|COSMO|ALPB", fh.read(), re.IGNORECASE))
    return False


# ------------------------------------------------------------------------------------------------ Amber
THYMINE = ("C6", "H6", "C5", "C7", "H71", "H72", "H73", "C4", "O4", "N3", "H3", "C2", "O2")  # all but N1


def amber_without_terms(path, hands, ff):
    """Write ``path`` (parm7): the model in Amber with no torsion term across its two P-O bonds, zeta's and alpha's.
    From tleap's d(TT): N1 becomes the hydrogen, with the base's charge, and the handed terms inside a sugar whose hand
    is L are mirrored, as MDATK's L-DNA library has them."""
    import parmed
    from parmed import tools
    from parmed.topologyobjects import DihedralType

    folder = os.path.dirname(path)
    with open(os.path.join(folder, "dtt.leap"), "w") as fh:
        fh.write(f"source leaprc.DNA.{ff}\nx = sequence {{ DT5 DT3 }}\nsaveamberparm x dtt.parm7 dtt.rst7\nquit\n")
    if subprocess.run(["tleap", "-f", "dtt.leap"], cwd=folder, stdout=subprocess.DEVNULL).returncode:
        raise SystemExit(f"ERROR: tleap failed: see {os.path.join(folder, 'leap.log')}")
    p = parmed.load_file(os.path.join(folder, "dtt.parm7"))
    for r in p.residues:
        n1 = next(a for a in r.atoms if a.name == "N1")
        n1.charge += sum(a.charge for a in r.atoms if a.name in THYMINE)
    p.remake_parm()
    p.strip("@" + ",".join(THYMINE))
    for mask in ("@N1", "@H1'"):  # Amber's H1: a hydrogen on a carbon with one oxygen
        tools.addLJType(p, mask, radius=1.3870, epsilon=0.0157).execute()
    for i in (1, 2):
        c1, h = f":{i}@C1'", f":{i}@N1"
        tools.setBond(p, c1, h, 340.0, 1.09).execute()
        for other, k in (("O4'", 50.0), ("C2'", 50.0), ("H1'", 35.0)):
            tools.setAngle(p, f":{i}@{other}", c1, h, k, 109.5).execute()
    for d in p.dihedrals:
        t, k, phase = d.type, d.type.phi_k, d.type.phase
        if {d.atom2.name, d.atom3.name} in ({"O3'", "P"}, {"P", "O5'"}):
            k = 0.0  # the 1-4 interactions stay
        elif hands[d.atom2.residue.idx] == "L":
            phase = -phase % 360.0
        if (k, phase) != (t.phi_k, t.phase):
            d.type = DihedralType(k, t.per, phase, t.scee, t.scnb, p.dihedral_types)
            p.dihedral_types.append(d.type)
    tools.changeRadii(p, "mbondi3").execute()
    p.remake_parm()
    p.save(path, overwrite=True)


class Amber:
    """Energy and gradient (kcal/mol, Angstrom) from sander for a topology of :func:`amber_without_terms`, in the gas
    phase or in GB water (igb 8).  One at a time in a process."""

    def __init__(self, path, water=False):
        import parmed
        import sander

        self.sander = sander
        at = {(a.residue.idx + 1, "HB" if a.name == "N1" else a.name): a.idx for a in parmed.load_file(path).atoms}
        self.order = np.array([at[k] for k in KEYS])
        options = sander.gas_input(8 if water else 6)
        options.cut = options.rgbmax = 999.0
        x = np.zeros((len(KEYS), 3))
        x[self.order] = model("DD")
        sander.setup(path, x.ravel(), None, options)

    def __call__(self, x):
        y = np.zeros((len(KEYS), 3))
        y[self.order] = x
        self.sander.set_positions(y.ravel())
        e, f = self.sander.energy_forces()
        return e.tot, -np.array(f).reshape(-1, 3)[self.order]

    def close(self):
        self.sander.cleanup()


def amber_one(job):
    """One model's grid in Amber without the terms, relaxed from the scan's geometries with the same torsions held."""
    kind, ff, out = job
    scan = read_scan(out, kind)
    fixed, path = held(kind, scan["form"]), os.path.join(out, "amber", f"{kind}.parm7")
    points, xyz = {}, {}
    gas = Amber(path)
    for k, p in scan["points"].items():
        z, a = (int(v) for v in k.split(","))
        xyz[k], _f = relax(gas, np.array(p["xyz"]), {**fixed, "zeta": z, "alpha": a}, 400)
        points[k] = dict(gas=gas(xyz[k])[0])
    gas.close()
    water = Amber(path, water=True)
    for k, x in xyz.items():
        points[k]["water"] = water(x)[0]
    water.close()
    with open(os.path.join(out, f"amber_{kind}.json"), "w") as fh:
        json.dump(dict(kind=kind, ff=ff, form=scan["form"], points=points), fh)
    return kind, len(points)


def cmd_amber(args):
    missing = [m for m in ("parmed", "sander") if importlib.util.find_spec(m) is None]
    if missing or not shutil.which("tleap"):
        raise SystemExit(f"ERROR: {', '.join(missing) or 'tleap'} not found: load AmberTools and run this command with "
                         "its Python")
    folder = os.path.join(args.out, "amber")
    os.makedirs(folder, exist_ok=True)
    for name, hands in {**HANDS, "LL": ("L", "L")}.items():
        amber_without_terms(os.path.join(folder, f"{name}.parm7"), hands, args.ff)
    both = []
    for name, sign in (("DD", 1.0), ("LL", -1.0)):
        energy = Amber(os.path.join(folder, f"{name}.parm7"))
        both.append(energy(model("DD") * np.array([sign, 1.0, 1.0]))[0])
        energy.close()
    print(f"Amber {args.ff} without its zeta and alpha terms: DD and its mirror image, typed L, differ by "
          f"{abs(both[0] - both[1]):.1e} kcal/mol")
    jobs = [(kind, args.ff, args.out) for kind in HANDS]
    if args.jobs > 1:
        with multiprocessing.get_context("spawn").Pool(len(jobs)) as pool:  # sander holds one topology per process
            done = pool.map(amber_one, jobs, chunksize=1)
    else:
        done = [amber_one(j) for j in jobs]
    for kind, n in done:
        print(f"wrote {os.path.join(args.out, f'amber_{kind}.json')}: {n} points")


# ------------------------------------------------------------------------------------------------ the fit
def read_scan(folder, kind):
    path = os.path.join(folder, f"scan_{kind}.json")
    if not os.path.exists(path):
        raise SystemExit(f"ERROR: no {path}: run the scan first")
    with open(path) as fh:
        return json.load(fh)


PHI = np.arange(-180.0, 180.0, 5.0)


def additive_fit(angles, values, e, harmonics):
    """The fit values = c + f(zeta) + g(alpha), two Fourier series, over the points within ``WINDOW``, weighted by their
    energies ``e``: those points, and a function of any choice of them (a bootstrap sample) that gives V(x) - V(-x) of
    zeta and of alpha over ``PHI``."""
    e, values = np.asarray(e, dtype=float), np.asarray(values, dtype=float)
    use = np.nonzero(e < WINDOW)[0]
    if len(use) < 4 * harmonics + 2:
        harmonics = 2
    if len(use) < 4 * harmonics + 2:
        raise SystemExit(f"ERROR: {len(use)} points within {WINDOW:g} kcal/mol: too few for the fit")
    w = np.sqrt(np.exp(-e / (KB * WEIGHT_T)))
    z, a = np.radians(np.asarray(angles, dtype=float)).T
    design = np.array([np.ones_like(z)] + [f(n * t) for t in (z, a) for n in range(1, harmonics + 1)
                                           for f in (np.cos, np.sin)]).T

    def odd(rows):
        c, *_ = np.linalg.lstsq(design[rows] * w[rows, None], values[rows] * w[rows], rcond=None)
        return np.array([2.0 * sum(c[k + 2 * (n - 1) + 1] * np.sin(np.radians(n * PHI))
                                   for n in range(1, harmonics + 1)) for k in (1, 1 + 2 * harmonics)])

    return use, odd


def odd_parts(angles, energy, correction=None, less=None, resamples=0, seed=1):
    """V(x) - V(-x) of zeta and of alpha over ``PHI`` from the additive fit of the energies; with ``resamples``, those
    of as many bootstrap samples of the points as well.  ``correction``: (angles, a better method's energy minus this
    one's) at some of the points, whose own fit is added: the difference varies less than the energy, so a few points
    of the better method go further than on their own.  ``less``: energies to subtract, at the same points."""
    e = np.asarray(energy, dtype=float) - np.min(energy)
    fits = [additive_fit(angles, e - (0.0 if less is None else less), e, HARMONICS)]
    if correction:
        at = {tuple(v): x for v, x in zip(angles, e)}
        fits.append(additive_fit(*correction, [at[tuple(v)] for v in correction[0]], 2))
    rng = np.random.default_rng(seed)
    return (sum(odd(use) for use, odd in fits),
            [sum(odd(rng.choice(use, len(use))) for use, odd in fits) for _ in range(resamples)])


def rms(v):
    return float(np.sqrt(np.mean(np.square(v))))


def error(v):
    """Half the width of the middle 68 % of the resamples: a standard error that the odd resample of a few points with
    too little to fit (nearly singular) does not blow up."""
    return float(np.subtract(*np.percentile(v, (84.13, 15.87)))) / 2 if len(v) else 0.0


def sides(dd, dl, resamples=300):
    """How large the handedness of each torsion is (r.m.s. over the turn, kcal/mol) from the O3' side's sugar and from
    the O5' side's: {torsion: (O3', its error, O5', its error, share of resamples in which the larger stays larger)}.
    ``dd``, ``dl``: the first arguments of ``odd_parts``."""
    (o1, b1), (o2, b2) = (odd_parts(*x, resamples=resamples) for x in (dd, dl))
    out = {}
    for i, t in enumerate(("zeta", "alpha")):
        o3, o5 = rms((o1[i] + o2[i]) / 2), rms((o1[i] - o2[i]) / 2)
        r3 = np.array([rms((p[i] + q[i]) / 2) for p, q in zip(b1, b2)])
        r5 = np.array([rms((p[i] - q[i]) / 2) for p, q in zip(b1, b2)])
        sure = float(np.mean((r3 > r5) == (o3 > o5))) if resamples else float("nan")
        out[t] = (o3, error(r3), o5, error(r5), sure)
    return out


def energy_sets(folder):
    """The energies to fit: {label: {kind: (angles, energies)}}."""
    scans = {kind: read_scan(folder, kind)["points"] for kind in HANDS}
    get = {"AIMNet2, gas": lambda e: e["aimnet2"], "GFN2-xTB, gas": lambda e: e["gfn2"],
           "AIMNet2 + water (ALPB of GFN2)": lambda e: e["aimnet2"] + e["gfn2_water"] - e["gfn2"],
           "GFN2-xTB, water (ALPB)": lambda e: e["gfn2_water"]}
    out = {}
    for label, f in get.items():
        try:
            out[label] = {kind: ([[int(v) for v in k.split(",")] for k in pts],
                                 [f(p["energies"]) for p in pts.values()]) for kind, pts in scans.items()}
        except KeyError:
            continue
    orca = {kind: orca_energies(folder, kind) for kind in HANDS}
    if all(len(v) >= 10 for v in orca.values()):
        out["ORCA"] = {kind: ([[int(x) for x in k.split(",")] for k in v], list(v.values()))
                       for kind, v in orca.items()}
    return out


def in_water(label, orca):
    """Whether the energies ``label`` are in water; ``orca``: whether ORCA's are."""
    return orca if "ORCA" in label else "water" in label


def corrected(sets, orca):
    """The scans of ``energy_sets`` in ORCA's phase (``orca``: water) corrected to ORCA's energies, if there are any
    (``odd_parts``)."""
    out = {}
    for label, scan in sets.items() if "ORCA" in sets else ():
        if label == "ORCA" or in_water(label, orca) != orca:
            continue
        out[f"{label} -> ORCA"] = {}
        for kind, (angles, energies) in scan.items():
            at = {tuple(v): x for v, x in zip(angles, energies)}
            points = [(v, x - at[tuple(v)]) for v, x in zip(*sets["ORCA"][kind]) if tuple(v) in at]
            out[f"{label} -> ORCA"][kind] = (angles, energies, tuple(zip(*points)))
    return out


def left_for_terms(sets, folder, orca):
    """``sets`` minus Amber without its zeta and alpha terms (in the same phase), and the force field; ({}, None)
    without ``cmd_amber``'s files, or when they belong to another scan."""
    paths = {kind: os.path.join(folder, f"amber_{kind}.json") for kind in HANDS}
    if not all(os.path.exists(p) for p in paths.values()):
        return {}, None
    amber = {}
    for kind, path in paths.items():
        with open(path) as fh:
            amber[kind] = json.load(fh)
        scan = read_scan(folder, kind)
        if amber[kind]["form"] != scan["form"] or set(scan["points"]) - set(amber[kind]["points"]):
            print(f"   ({path} is from another scan, left out: run amber again)")
            return {}, None
    out = {}
    for label, scan in sets.items():
        phase = "water" if in_water(label, orca) else "gas"
        out[label] = {kind: (x[0], x[1], x[2] if len(x) > 2 else None,
                             np.array([amber[kind]["points"][f"{z},{a}"][phase] for z, a in x[0]]))
                      for kind, x in scan.items()}
    return out, amber["DD"]["ff"]


def fit_table(sets_by_label, verdicts):
    """The lines of the fits; (follows the rule, share of resamples) of each goes to ``verdicts``."""
    lines = [f"{'energy':38s} {'points':>9s}  {'zeta: O3 side':>15s} {'O5 side':>15s}  {'alpha: O3 side':>15s} "
             f"{'O5 side':>15s}  follows"]
    for label, sets in sets_by_label.items():
        r = sides(sets["DD"], sets["DL"])
        ok = {t: (v[0] > v[2]) == (t == "zeta") for t, v in r.items()}
        sure = min(v[4] for v in r.values())
        verdicts.append((all(ok.values()), sure))
        text = ("MDATK's rule" if all(ok.values()) else ", ".join(
            f"{t} the {'O3' if v[0] > v[2] else 'O5'} side" for t, v in r.items())) + (
                f" ({100 * sure:.0f} % of resamples)")
        n = f"{len(sets['DD'][1])}+{len(sets['DL'][1])}"
        cells = [f"{v[i]:.2f} +/- {v[i + 1]:.2f}" for v in (r["zeta"], r["alpha"]) for i in (0, 2)]
        lines.append(f"{label:38s} {n:>9s}  {cells[0]:>15s} {cells[1]:>15s}  {cells[2]:>15s} {cells[3]:>15s}  {text}")
    return lines


def cmd_fit(args):
    plain, orca, verdicts = energy_sets(args.out), orca_in_water(args.out), []
    better = corrected(plain, orca)
    lines = ["Handedness of zeta and alpha at a D/L junction by the sugar it comes from (base-free sugar-phosphate-"
             "sugar; r.m.s. of V(x) - V(-x) over the turn, kcal/mol)",
             "MDATK's rule: zeta takes the hand of the O3' side, alpha that of the O5' side", "",
             *fit_table({**plain, **better}, verdicts)]
    if better:
        lines.append("X -> ORCA: the scan of X plus the fit of ORCA's differences from it, which needs fewer points "
                     "than ORCA's energies on their own")
    left, ff = left_for_terms({**plain, **better}, args.out, orca)
    if left:
        lines += ["", f"What is left for the force field's zeta and alpha terms: the same energies minus Amber ({ff}) "
                  "without any term across the two P-O bonds", *fit_table(left, verdicts)]
    # the same without a fit: the other torsion at 180 degrees, its own mirror image
    lines += ["", "Without a fit: E(+x) - E(-x) with the other torsion at 180 degrees (from the O3' side: DD and DL "
              "alike; from the O5' side: opposite signs)"]
    for label, sets in plain.items():
        for i, t in enumerate(("zeta", "alpha")):
            table = {}
            for kind, (ang, e) in sets.items():
                at = {tuple(v): x for v, x in zip(map(tuple, ang), e)}
                table[kind] = {}
                for x in sorted({abs(v[i]) for v in at}):
                    p, q = ((x, -180), (-x, -180)) if i == 0 else ((-180, x), (-180, -x))
                    if 0 < x < 180 and p in at and q in at:
                        table[kind][x] = at[p] - at[q]
            common = sorted(set(table["DD"]) & set(table["DL"]))
            if common:
                lines.append(f"{label:32s} {t:5s} at {', '.join(map(str, common))}: " + "; ".join(
                    f"{kind} " + " ".join(f"{table[kind][x]:+.1f}" for x in common) for kind in HANDS))
    least = min((sure for _ok, sure in verdicts), default=0.0)
    if not all(ok for ok, _sure in verdicts):
        end = "They do not all follow MDATK's rule: see the table."
    elif least >= 0.95:
        end = "All of them follow MDATK's rule."
    else:
        end = f"All of them point to MDATK's rule, the least certain in {100 * least:.0f} % of the resamples."
    lines += ["", end]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(os.path.join(args.out, "junction_hand.txt"), "w") as fh:
        fh.write(text)


def cmd_all(args):
    cmd_scan(args)
    cmd_fit(args)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    for name, func in (("scan", cmd_scan), ("orca", cmd_orca), ("amber", cmd_amber), ("fit", cmd_fit),
                       ("all", cmd_all)):
        p = sub.add_parser(name)
        p.set_defaults(func=func)
        p.add_argument("--out", default="junction_hand", help="folder of the results (default junction_hand)")
        if name in ("scan", "all"):
            p.add_argument("--engine", choices=("aimnet2", "gfn2"), default="aimnet2", help="relaxes the grid")
            p.add_argument("--form", choices=tuple(FORMS), default="b", help="b: B-DNA (C2'-endo); a: A-RNA (C3'-endo)")
            p.add_argument("--step", type=int, default=20, help="degrees (default 20)")
            p.add_argument("--jobs", type=int, default=4, help="processes (default 4: two models, two ways round)")
        if name == "amber":
            p.add_argument("--ff", choices=("OL21", "OL24", "OL15"), default="OL21", help="default OL21")
            p.add_argument("--jobs", type=int, default=2, help="processes (default 2: one per model)")
        if name == "orca":
            p.add_argument("--every", type=int, default=60, help="degrees between the ORCA points (default 60)")
            p.add_argument("--nprocs", type=int, default=8)
            p.add_argument("--method", default="r2SCAN-3c CPCM(water) TightSCF")
    args = ap.parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
