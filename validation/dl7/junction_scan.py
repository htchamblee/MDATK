"""Torsion scans across a D/L-DNA junction: MM under two conventions against QM (docs/VALIDATION_DL7.md, *Torsion
scans of the junction*).

MDATK types a torsion across a junction phosphate by the hand of its inner oxygen (zeta with O3', alpha with O5';
the L oxygens get the types LS / LT with mirrored torsion terms).  The paper's systems type the L nucleotide as D.
The question no NMR data answers directly: which reproduces the energy of turning zeta and alpha at a heterochiral
junction?  A dinucleoside monophosphate of each junction (d(G-(L)T): D->L, as P4 of DL7; d((L)T-G): L->D, as P5),
built by MDATK, is scanned in zeta and alpha of its phosphate, every 15 degrees, with the neighbouring torsions held
(epsilon, beta, gamma, both chi, both sugars' nu2, the two terminal hydroxyls and the other of alpha / zeta).

Commands (each prints what it wrote):
  topologies  MDATK_PARM7 MDATK_RST7 --ff ol21 --out DIR
              the all-D topology of the same fragment (the paper's typing; tleap with leaprc.DNA.<ff>), beside
              MDATK's own (the Amber build step's, water none)
  mm-scan     PARM7 RST7 --torsion zeta|alpha --out CSV [--igb 5]
              a relaxed MM scan with sander (minimised at each angle with the torsions held by restraints)
  qm-inputs   PARM7 RST7 --torsion zeta|alpha --out DIR [--nprocs 8]
              ORCA inputs: a relaxed scan (r2SCAN-3c, CPCM water) with the same torsions held, and a script that
              writes DLPNO-CCSD(T)/def2-TZVPP single points (CPCM water) on its geometries
  mm-on-qm    PARM7 --qm DIR --torsion zeta|alpha --out CSV [--igb 5]
              MM single points (sander) on the QM scan's geometries, with the QM energies beside them
  compare     CSV [CSV ...]
              relative profiles (each from its own minimum): RMS difference from the QM column, trans - gauche(-)
  all         MDATK_PARM7 MDATK_RST7 --ff ol21 --out DIR
              topologies, then mm-scan of zeta and alpha with both topologies and qm-inputs of both, in DIR (the
              planner step of make_junction_scan_plan.py), and the MM comparison in DIR/mm_scans.txt

Atoms by residue number and name (residue 1 the 5' nucleotide, 2 the 3' one), so the two topologies of a fragment
may order their atoms differently.  Needs AmberTools (tleap, sander) on the PATH for topologies, mm-scan and mm-on-qm;
ORCA (5 or 6) for the QM inputs, wherever it runs.
"""

import argparse
import csv
import glob
import math
import os
import re
import subprocess
import sys

import numpy as np

SECTIONS = ("ATOM_NAME", "RESIDUE_LABEL", "RESIDUE_POINTER")


def read_parm7(path):
    """Atom names, residue labels and 1-based residue pointers of an Amber parm7 file (self-contained: the planner's
    script step copies this file alone)."""
    data, current, width = {}, None, 4
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                name = line[5:].strip()
                current = name if name in SECTIONS else None
                if current:
                    data[current] = []
                continue
            if line.startswith("%FORMAT"):
                fmt = line[line.index("(") + 1:line.index(")")]
                pos = next(i for i, c in enumerate(fmt) if c.isalpha())
                width = int(fmt[pos + 1:].split(".")[0])
                continue
            if current is None or line.startswith("%"):
                continue
            text = line.rstrip("\n")
            if current == "RESIDUE_POINTER":
                data[current] += [int(v) for v in text.split()]
            else:
                data[current] += [text[i:i + width].strip() for i in range(0, len(text), width)]
    return data["ATOM_NAME"], data["RESIDUE_LABEL"], data["RESIDUE_POINTER"]


KCAL_PER_HARTREE = 627.5095
ANGLES = list(range(-180, 180, 15))
HOLD_K = 200.0  # kcal/mol/rad^2: the held torsions and the scanned one in the MM scans
# the scanned torsions and the held ones, as (residue, atom) quadruples; residue 1 is the 5' nucleotide
TORSIONS = {
    "zeta": ((1, "C3'"), (1, "O3'"), (2, "P"), (2, "O5'")),
    "alpha": ((1, "O3'"), (2, "P"), (2, "O5'"), (2, "C5'")),
}
HELD = {
    "epsilon": ((1, "C4'"), (1, "C3'"), (1, "O3'"), (2, "P")),
    "beta": ((2, "P"), (2, "O5'"), (2, "C5'"), (2, "C4'")),
    "gamma": ((2, "O5'"), (2, "C5'"), (2, "C4'"), (2, "C3'")),
    "nu2 1": ((1, "C1'"), (1, "C2'"), (1, "C3'"), (1, "C4'")),
    "nu2 2": ((2, "C1'"), (2, "C2'"), (2, "C3'"), (2, "C4'")),
    "HO5'": ((1, "HO5'"), (1, "O5'"), (1, "C5'"), (1, "C4'")),
    "HO3'": ((2, "HO3'"), (2, "O3'"), (2, "C3'"), (2, "C4'")),
}


def chi_atoms(labels, res):
    purine = labels[res - 1].lstrip("L0D")[:1] in ("A", "G") or labels[res - 1][-1:] in ("A", "G")
    return ((res, "O4'"), (res, "C1'"), (res, "N9" if purine else "N1"), (res, "C4" if purine else "C2"))


def held(labels, scanned):
    out = dict(HELD)
    out["chi 1"], out["chi 2"] = chi_atoms(labels, 1), chi_atoms(labels, 2)
    out["alpha" if scanned == "zeta" else "zeta"] = TORSIONS["alpha" if scanned == "zeta" else "zeta"]
    return out


# ------------------------------------------------------------------------------------------------ files
def read_rst7(path, n):
    with open(path) as fh:
        fh.readline()
        fh.readline()
        vals = [float(line[i:i + 12]) for line in fh for i in range(0, len(line.rstrip("\n")), 12)
                if line[i:i + 12].strip()]
    return np.array(vals[:3 * n]).reshape(n, 3)


def write_rst7(path, xyz, title="junction_scan"):
    flat = [f"{v:12.7f}" for v in np.asarray(xyz).ravel()]
    with open(path, "w") as fh:
        fh.write(title + "\n" + f"{len(xyz):6d}\n")
        for i in range(0, len(flat), 6):
            fh.write("".join(flat[i:i + 6]) + "\n")


class Topology:
    def __init__(self, path):
        self.path = path
        self.names, self.labels, self.pointers = read_parm7(path)
        self.n = len(self.names)
        self.key = []
        for res in range(len(self.labels)):
            end = self.pointers[res + 1] - 1 if res + 1 < len(self.pointers) else self.n
            self.key += [(res + 1, self.names[i]) for i in range(self.pointers[res] - 1, end)]
        self.index = {k: i for i, k in enumerate(self.key)}

    def atoms(self, quad):
        try:
            return [self.index[k] for k in quad]
        except KeyError as exc:
            raise SystemExit(f"ERROR: {self.path}: no atom {exc.args[0]}") from None


def dihedral(x, quad):
    a, b, c, d = (x[i] for i in quad)
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - np.dot(b0, b1) * b1, b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def element(name):
    return name.lstrip("0123456789")[0]


# ------------------------------------------------------------------------------------------------ topologies
def topologies(args):
    top = Topology(args.parm7)
    xyz = read_rst7(args.rst7, top.n)
    os.makedirs(args.out, exist_ok=True)
    pdb = os.path.join(args.out, "all_d.pdb")
    with open(pdb, "w") as fh:
        for i, (res, name) in enumerate(top.key):
            label = top.labels[res - 1]
            d_label = label[1:] if label.startswith("LD") else label  # LDT -> DT: the L nucleotide typed as D
            end = "5" if res == 1 else "3" if res == len(top.labels) else ""
            if end and not d_label.endswith(end):  # the terminal units (DT3, DG5): MDATK's L labels have no suffix
                d_label = d_label[:3] + end
            fh.write(f"ATOM  {i + 1:5d} {name:<4s} {d_label:<4s}A{res:4d}    "
                     f"{xyz[i, 0]:8.3f}{xyz[i, 1]:8.3f}{xyz[i, 2]:8.3f}  1.00  0.00\n")
        fh.write("END\n")
    leap = os.path.join(args.out, "all_d.leap")
    with open(leap, "w") as fh:
        fh.write(f"source leaprc.DNA.{args.ff.upper() if args.ff.lower().startswith('ol') else args.ff}\n"
                 "mol = loadpdb all_d.pdb\ncheck mol\nsaveamberparm mol all_d.parm7 all_d.rst7\nquit\n")
    if os.path.exists(os.path.join(args.out, "leap.log")):  # tleap appends to it
        os.remove(os.path.join(args.out, "leap.log"))
    subprocess.run(["tleap", "-f", "all_d.leap"], cwd=args.out, check=True, stdout=subprocess.DEVNULL)
    print(f"wrote {os.path.join(args.out, 'all_d.parm7')} (the L nucleotide typed as D, {args.ff}) beside "
          f"MDATK's {args.parm7}")


# ------------------------------------------------------------------------------------------------ MM
def disang(top, labels, scanned, target, start):
    lines = []
    for name, quad in [(scanned, TORSIONS[scanned])] + list(held(labels, scanned).items()):
        idx = top.atoms(quad)
        phi = target if name == scanned else dihedral(start, idx)
        lines += [f"# {name}", "&rst", f" iat={','.join(str(i + 1) for i in idx)},",
                  f" r1={phi - 90:.3f}, r2={phi:.3f}, r3={phi:.3f}, r4={phi + 90:.3f}, rk2={HOLD_K}, rk3={HOLD_K},",
                  "&end"]
    return "\n".join(lines) + "\n"


def sander(parm7, rst7, mdin_text, work, tag):
    work, parm7, rst7 = os.path.abspath(work), os.path.abspath(parm7), os.path.abspath(rst7)
    mdin, out, rst = (os.path.join(work, f"{tag}.{e}") for e in ("in", "out", "rst7"))
    with open(mdin, "w") as fh:
        fh.write(mdin_text)
    subprocess.run(["sander", "-O", "-i", mdin, "-p", parm7, "-c", rst7, "-o", out, "-r", rst], check=True,
                   cwd=work, stdout=subprocess.DEVNULL)
    text = open(out).read()
    blocks = re.findall(r"NSTEP\s+ENERGY.*?\n\s*\d+\s+(\S+).*?RESTRAINT\s+=\s+(\S+)", text, re.S)
    if not blocks:
        raise SystemExit(f"ERROR: no energy in {out}")
    energy, restraint = (float(v) for v in blocks[-1])
    return energy, restraint, rst


def mm_scan(args):
    top = Topology(args.parm7)
    start = read_rst7(args.rst7, top.n)
    work = os.path.splitext(args.out)[0] + "_work"
    os.makedirs(work, exist_ok=True)
    scan_idx = top.atoms(TORSIONS[args.torsion])
    phi0 = dihedral(start, scan_idx)
    gb = f"igb={args.igb}, saltcon=0.15," if args.igb else ""
    mdin = ("relaxed scan point\n&cntrl\n imin=1, maxcyc=3000, ncyc=500, ntb=0, cut=999.0, ntpr=500, ntxo=1, "
            f"nmropt=1, {gb}\n/\n&wt type='END' /\nDISANG=hold.dist\n")
    best = {}
    forward = sorted(ANGLES, key=lambda a: ((a - phi0) % 360))  # once round from the start, then back the other way
    for direction, angles in (("f", forward), ("b", [forward[0]] + forward[:0:-1])):
        current = args.rst7
        for k, angle in enumerate(angles):
            with open(os.path.join(work, "hold.dist"), "w") as fh:
                fh.write(disang(top, top.labels, args.torsion, angle, start))
            energy, restraint, rst = sander(args.parm7, current, mdin, work, f"{direction}{k:02d}")
            x = read_rst7(rst, top.n)
            row = (angle, energy - restraint, restraint, dihedral(x, scan_idx))
            if angle not in best or row[1] < best[angle][1]:  # the lower of the two passes (no hysteresis)
                best[angle] = row
            current = rst
    rows = sorted(best.values())
    e_min = min(r[1] for r in rows)
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["angle", "mm_kcal", "relative_kcal", "restraint_kcal", "reached"])
        for angle, e, rest, reached in rows:
            w.writerow([angle, round(e, 4), round(e - e_min, 4), round(rest, 4), round(reached, 2)])
    print(f"wrote {args.out}: {len(rows)} points of {args.torsion} ({os.path.basename(args.parm7)}, igb {args.igb})")


# ------------------------------------------------------------------------------------------------ QM
def qm_inputs(args):
    top = Topology(args.parm7)
    xyz = read_rst7(args.rst7, top.n)
    os.makedirs(args.out, exist_ok=True)
    base = f"{args.torsion}_scan"
    with open(os.path.join(args.out, f"{base}.xyz"), "w") as fh:
        fh.write(f"{top.n}\n{os.path.basename(args.parm7)} order, residue 1 5'\n")
        for (res, name), x in zip(top.key, xyz):
            fh.write(f"{element(name):2s} {x[0]:12.6f} {x[1]:12.6f} {x[2]:12.6f}\n")
    scan = top.atoms(TORSIONS[args.torsion])
    first = 15 * round(dihedral(xyz, scan) / 15.0)  # from the fragment's own angle, once round in 15-degree steps
    cons = ["    { D " + " ".join(map(str, top.atoms(q))) + " C }" for q in held(top.labels, args.torsion).values()]
    with open(os.path.join(args.out, f"{base}.inp"), "w") as fh:
        fh.write(f"# {args.torsion} of the junction phosphate, {len(ANGLES)} points from {first} by 15 degrees; held: "
                 + ", ".join(held(top.labels, args.torsion)) + "\n"
                 f"! r2SCAN-3c CPCM(water) Opt\n%pal nprocs {args.nprocs} end\n%maxcore {args.maxcore}\n%geom\n"
                 f"  Scan\n    D {' '.join(map(str, scan))} = {first}, {first + 15 * (len(ANGLES) - 1)}, "
                 f"{len(ANGLES)}\n"
                 "  end\n  Constraints\n"
                 + "\n".join(cons) + "\n  end\nend\n"
                 f"* xyzfile -1 1 {base}.xyz\n")
    with open(os.path.join(args.out, f"{base}_singlepoints.sh"), "w") as fh:
        fh.write("#!/bin/bash\n# after the scan: DLPNO-CCSD(T) single points (CPCM water) on each scan geometry\n"
                 f"for x in {base}.[0-9][0-9][0-9].xyz; do\n  n=${{x%.xyz}}\n  cat > $n.sp.inp <<EOF\n"
                 "! DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C CPCM(water) TightPNO\n"
                 f"%pal nprocs {args.nprocs} end\n%maxcore {args.maxcore}\n* xyzfile -1 1 $x\nEOF\n"
                 "  orca $n.sp.inp > $n.sp.out\ndone\n")
    print(f"wrote {args.out}/{base}.inp ({base}.xyz; {len(cons)} torsions held) and {base}_singlepoints.sh: run "
          f"'orca {base}.inp > {base}.out', then the single points")


def qm_energies(qm_dir, torsion):
    """{scan index: (geometry, energy kcal/mol)}: DLPNO single points where present, else the scan's own."""
    base = f"{torsion}_scan"
    out = {}
    for x in sorted(glob.glob(os.path.join(qm_dir, f"{base}.[0-9][0-9][0-9].xyz"))):
        k = int(x.rsplit(".", 2)[1])
        sp = x[:-4] + ".sp.out"
        energy = None
        if os.path.exists(sp):
            hits = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", open(sp).read())
            energy = float(hits[-1]) * KCAL_PER_HARTREE if hits else None
        if energy is None:
            line = open(x).read().splitlines()[1]
            m = re.search(r"E\s+(-?\d+\.\d+)", line)
            energy = float(m.group(1)) * KCAL_PER_HARTREE if m else None
        out[k] = (x, energy)
    return out


def mm_on_qm(args):
    top = Topology(args.parm7)
    qm = qm_energies(args.qm, args.torsion)
    if not qm:
        raise SystemExit(f"ERROR: no {args.torsion}_scan.NNN.xyz in {args.qm}")
    ref = Topology(args.qm_parm7) if args.qm_parm7 else top
    order = [ref.index[k] for k in top.key]  # the QM geometries are in the order of the topology they came from
    work = os.path.splitext(args.out)[0] + "_work"
    os.makedirs(work, exist_ok=True)
    rows = []
    for k, (x, e_qm) in sorted(qm.items()):
        lines = open(x).read().splitlines()[2:2 + ref.n]
        xyz = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines])[order]
        write_rst7(os.path.join(work, "geom.rst7"), xyz)
        gb = f"igb={args.igb}, saltcon=0.15," if args.igb else ""
        e_mm, _r, _rst = sander(args.parm7, os.path.join(work, "geom.rst7"),
                               f"single point\n&cntrl\n imin=1, maxcyc=0, ntb=0, cut=999.0, ntpr=1, ntxo=1, {gb}\n/\n",
                               work, f"sp{k:03d}")
        rows.append((dihedral(xyz, top.atoms(TORSIONS[args.torsion])), e_mm, e_qm))
    rows.sort()
    m0 = min(r[1] for r in rows)
    q0 = min(r[2] for r in rows if r[2] is not None) if any(r[2] is not None for r in rows) else None
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["angle", "mm_kcal", "relative_kcal", "qm_relative_kcal"])
        for angle, e_mm, e_qm in rows:
            w.writerow([round(angle, 2), round(e_mm, 4), round(e_mm - m0, 4),
                        round(e_qm - q0, 4) if e_qm is not None and q0 is not None else ""])
    print(f"wrote {args.out}: {len(rows)} QM geometries of {args.torsion}, MM with {os.path.basename(args.parm7)}")


def profile(path):
    rows = list(csv.DictReader(open(path)))
    angle = np.array([float(r["angle"]) for r in rows])
    rel = np.array([float(r["relative_kcal"]) for r in rows])
    qm = np.array([float(r["qm_relative_kcal"]) for r in rows]) if rows and rows[0].get("qm_relative_kcal") else None
    return angle, rel, qm


def compare(args):
    print(f"{'profile':40s} {'RMS vs QM':>9s} {'trans-g(-)':>10s} {'QM trans-g(-)':>13s}")
    for path in args.csv:
        angle, rel, qm = profile(path)

        def at(values, target):
            return float(values[np.argmin(np.abs(((angle - target + 180) % 360) - 180))])

        trans, gauche = at(rel, 180.0), min(at(rel, -60.0), at(rel, -75.0))
        rms = qtg = ""
        if qm is not None:
            rms = f"{float(np.sqrt(np.mean((rel - qm) ** 2))):9.2f}"
            qtg = f"{at(qm, 180.0) - min(at(qm, -60.0), at(qm, -75.0)):13.2f}"
        print(f"{os.path.basename(path):40s} {rms:>9s} {trans - gauche:10.2f} {qtg:>13s}")


def run_all(args):
    os.makedirs(args.out, exist_ok=True)
    topologies(argparse.Namespace(parm7=args.parm7, rst7=args.rst7, ff=args.ff, out=os.path.join(args.out, "all_d")))
    tops = {"mdatk": (args.parm7, args.rst7),
            "all_d": (os.path.join(args.out, "all_d", "all_d.parm7"), os.path.join(args.out, "all_d", "all_d.rst7"))}
    for torsion in ("zeta", "alpha"):
        for name, (parm7, rst7) in tops.items():
            out = os.path.join(args.out, f"mm_{name}_{torsion}.csv")
            mm_scan(argparse.Namespace(parm7=parm7, rst7=rst7, torsion=torsion, out=out, igb=args.igb))
        qm_inputs(argparse.Namespace(parm7=args.parm7, rst7=args.rst7, torsion=torsion,
                                     out=os.path.join(args.out, f"qm_{torsion}"), nprocs=args.nprocs,
                                     maxcore=args.maxcore))
    lines = [f"MM relaxed scans of {os.path.basename(args.parm7)} ({args.ff}, igb {args.igb}; each angle the lower of "
             "a scan each way round): MDATK's typing against the L nucleotide typed as D, kcal/mol from each "
             "profile's own minimum.  Raw torsions: an L nucleotide's natural gauche is the mirror image of a D "
             "one's.  Relaxed scans let the two topologies relax differently (an L sugar under D sugar terms, OL24); "
             "the decisive comparison is MM on the QM geometries (mm-on-qm).", ""]
    for torsion in ("zeta", "alpha"):
        a, b = (profile(os.path.join(args.out, f"mm_{n}_{torsion}.csv")) for n in ("mdatk", "all_d"))
        lines.append(f"{torsion}: angle, MDATK, all-D, MDATK - all-D")
        lines += [f"  {ang:6.0f} {ea:6.2f} {eb:6.2f} {ea - eb:+6.2f}" for ang, ea, eb in zip(a[0], a[1], b[1])]
        lines.append("")
    text = "\n".join(lines)
    with open(os.path.join(args.out, "mm_scans.txt"), "w") as fh:
        fh.write(text + "\n")
    print(text)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("topologies")
    t.add_argument("parm7")
    t.add_argument("rst7")
    t.add_argument("--ff", default="ol21")
    t.add_argument("--out", required=True)
    m = sub.add_parser("mm-scan")
    m.add_argument("parm7")
    m.add_argument("rst7")
    m.add_argument("--torsion", choices=sorted(TORSIONS), required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--igb", type=int, default=5, help="sander's generalized Born (0: vacuum; default 5)")
    q = sub.add_parser("qm-inputs")
    q.add_argument("parm7")
    q.add_argument("rst7")
    q.add_argument("--torsion", choices=sorted(TORSIONS), required=True)
    q.add_argument("--out", required=True)
    q.add_argument("--nprocs", type=int, default=8)
    q.add_argument("--maxcore", type=int, default=3000)
    s = sub.add_parser("mm-on-qm")
    s.add_argument("parm7")
    s.add_argument("--qm", required=True, help="the folder of the ORCA scan (and single points)")
    s.add_argument("--qm-parm7", help="the topology the QM inputs were written from, if not this one")
    s.add_argument("--torsion", choices=sorted(TORSIONS), required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--igb", type=int, default=5)
    c = sub.add_parser("compare")
    c.add_argument("csv", nargs="+")
    a = sub.add_parser("all")
    a.add_argument("parm7")
    a.add_argument("rst7")
    a.add_argument("--ff", default="ol21")
    a.add_argument("--out", required=True)
    a.add_argument("--igb", type=int, default=5)
    a.add_argument("--nprocs", type=int, default=8)
    a.add_argument("--maxcore", type=int, default=3000)
    args = ap.parse_args(argv)
    {"topologies": topologies, "mm-scan": mm_scan, "qm-inputs": qm_inputs, "mm-on-qm": mm_on_qm,
     "compare": compare, "all": run_all}[args.cmd](args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
