"""Small Amber topologies for the OpenMM MD step's tests.

- ``rna_tip3p``: a 2-bp RNA duplex (5'-GC-3' / 5'-GC-3', built by MDATK's helix builder) in TIP3P water with
  Na+, 1798 atoms, in tests/data/openmm (gzipped).  AmberTools is not available where these tests were
  written, so it was made with OpenMM's own Amber force-field files (amber14/RNA.OL3.xml, tip3p.xml) and
  written by ParmEd 4.3 (``parmed.openmm.load_topology``), then given what tleap writes and ParmEd does not:
  Amber atom types (the force field's atom classes; OW / HW / Na+), tleap's residue and atom names (WAT,
  Na+) and the H1-H2 "bond" of every water (HW-HW 553 kcal/mol/A^2, 1.5136 A) that makes Amber waters rigid.
  OpenMM's energy of the parm7 equals that of the original OpenMM system (checked when it was made).
- ``rna_gb``: the same duplex without water and ions, for implicit solvent (128 atoms, no box), made from
  ``rna_tip3p`` with ParmEd 4.3: ``strip(':WAT,Na+')``, ``box = None``, ``changeRadii mbondi3`` (its RADII and
  RADIUS_SET 'ArgH and AspGluO modified Bondi2 radii (mbondi3)', as tleap writes them after ``set default
  PBRadii mbondi3``).
- :func:`tip4pew_box`: TIP4P-Ew water written by MDATK's parm7 writer the way tleap writes it (residue WAT,
  atoms O H1 H2 EPW, extra point of mass 0 bonded to O at 0.125 A, the HW-HW bond, exclusions within each
  water): what OpenMM must turn into virtual sites.
- :func:`two_atoms`: two atoms of two types whose off-diagonal Lennard-Jones pair breaks the combining rules
  (an NBfix-like pair), optionally with a 12-6-4 C coefficient (LENNARD_JONES_CCOEF).
- :func:`rewrite` / :func:`repartition`: edit sections of a parm7 (e.g. hydrogen mass repartitioning).
"""

from __future__ import annotations

import gzip
import math
import os
import re
import shutil
from typing import Dict, List, Optional, Sequence, Tuple

from mdatk.io.parm7 import AMBER_CHARGE_FACTOR, _format_values, write_parm7

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "openmm")
_FMT = re.compile(r"\(\s*(\d*)\s*\(?\s*([aAiIeEfF])\s*(\d+)")
_KIND_FORMAT = {"a": "20a4", "i": "10I8", "e": "5E16.8"}


def fixture(name: str, folder: str) -> Tuple[str, str]:
    """``name``.parm7 and .rst7 of tests/data/openmm unpacked into ``folder``: (parm7, rst7)."""
    out = []
    for ext in ("parm7", "rst7"):
        target = os.path.join(str(folder), f"{name}.{ext}")
        with gzip.open(os.path.join(DATA, f"{name}.{ext}.gz"), "rb") as src, open(target, "wb") as dst:
            shutil.copyfileobj(src, dst)
        out.append(target)
    return out[0], out[1]


# ---------------------------------------------------------------------------------------------- editing
def read_raw(path: str) -> Tuple[List[str], List[Tuple[str, str, List[str]]]]:
    """(lines before the first %FLAG, [(flag, format line, data lines)]) of a parm7, in file order."""
    head: List[str] = []
    sections: List[Tuple[str, str, List[str]]] = []
    with open(path, encoding="ascii") as fh:
        lines = fh.read().splitlines()
    k = 0
    while k < len(lines) and not lines[k].startswith("%FLAG"):
        head.append(lines[k])
        k += 1
    while k < len(lines):
        flag = lines[k][5:].strip()
        k += 1
        fmt = ""
        data: List[str] = []
        while k < len(lines) and not lines[k].startswith("%FLAG"):
            if lines[k].startswith("%FORMAT"):
                fmt = lines[k]
            elif not lines[k].startswith("%COMMENT"):
                data.append(lines[k])
            k += 1
        sections.append((flag, fmt, data))
    return head, sections


def values(section: Tuple[str, str, List[str]]):
    flag, fmt, data = section
    m = _FMT.search(fmt)
    kind, width = m.group(2).lower(), int(m.group(3))
    out = []
    for line in data:
        for j in range(0, len(line), width):
            chunk = line[j:j + width]
            if kind == "a":
                out.append(chunk.strip())
            elif chunk.strip():
                out.append(int(chunk) if kind == "i" else float(chunk))
    return out


def sections_of(path: str) -> Dict[str, list]:
    return {flag: values((flag, fmt, data)) for flag, fmt, data in read_raw(path)[1]}


def rewrite(src: str, dst: str, changes: Dict[str, Tuple[str, Sequence]]) -> None:
    """``src`` with the sections in ``changes`` ({flag: (kind a/i/e, values)}) replaced, or appended when
    ``src`` has none, written to ``dst``."""
    head, sections = read_raw(src)
    done = set()
    out = list(head)
    for flag, fmt, data in sections:
        if flag in done:
            continue  # a repeated section (ParmEd 4.3 writes IPOL twice): once
        done.add(flag)
        if flag in changes:
            kind, vals = changes[flag]
            out += [f"%FLAG {flag}", f"%FORMAT({_KIND_FORMAT[kind]})"] + _format_values(kind, vals)
        else:
            out += [f"%FLAG {flag}", fmt] + data
    for flag, (kind, vals) in changes.items():
        if flag not in done:
            out += [f"%FLAG {flag}", f"%FORMAT({_KIND_FORMAT[kind]})"] + _format_values(kind, vals)
    with open(dst, "w", encoding="ascii") as fh:
        fh.write("\n".join(out) + "\n")


def repartition(src: str, dst: str, h_mass: float = 3.024) -> int:
    """Hydrogen mass repartitioning as ParmEd's HMassRepartition does it: every hydrogen of the solute gets
    ``h_mass`` and its bonded heavy atom loses what it gained (water is left alone).  Returns the number of
    hydrogens changed."""
    s = sections_of(src)
    mass = list(s["MASS"])
    labels, pointers = s["RESIDUE_LABEL"], s["RESIDUE_POINTER"]
    natom = s["POINTERS"][0]
    residue = [0] * natom
    bounds = list(pointers) + [natom + 1]
    for r in range(len(labels)):
        for i in range(bounds[r] - 1, bounds[r + 1] - 1):
            residue[i] = r
    bonds = s["BONDS_INC_HYDROGEN"]
    changed = 0
    for k in range(0, len(bonds), 3):
        a, b = bonds[k] // 3, bonds[k + 1] // 3
        if labels[residue[a]] == "WAT":
            continue
        h, heavy = (a, b) if s["ATOMIC_NUMBER"][a] == 1 else (b, a)
        if s["ATOMIC_NUMBER"][h] != 1 or s["ATOMIC_NUMBER"][heavy] == 1:
            continue
        mass[heavy] -= h_mass - mass[h]
        mass[h] = h_mass
        changed += 1
    rewrite(src, dst, {"MASS": ("e", mass)})
    return changed


def lj_pair(path: str, type_a: int, type_b: int) -> Tuple[float, float]:
    """(A, B) of the Lennard-Jones table for two atom types (1-based)."""
    s = sections_of(path)
    nt = s["POINTERS"][1]
    idx = s["NONBONDED_PARM_INDEX"][nt * (type_a - 1) + type_b - 1] - 1
    return s["LENNARD_JONES_ACOEF"][idx], s["LENNARD_JONES_BCOEF"][idx]


def set_lj_pair(src: str, dst: str, type_a: int, type_b: int, rmin: float, eps: float,
                ccoef: Optional[float] = None) -> Tuple[float, float]:
    """An off-diagonal pair set to (Rmin_ij, epsilon_ij) as ParmEd's changeLJPair does (A = eps Rmin^12,
    B = 2 eps Rmin^6), optionally with a 12-6-4 C coefficient for that pair (other pairs 0).  Returns (A, B)."""
    s = sections_of(src)
    nt = s["POINTERS"][1]
    idx = s["NONBONDED_PARM_INDEX"][nt * (type_a - 1) + type_b - 1] - 1
    acoef, bcoef = list(s["LENNARD_JONES_ACOEF"]), list(s["LENNARD_JONES_BCOEF"])
    acoef[idx], bcoef[idx] = eps * rmin ** 12, 2.0 * eps * rmin ** 6
    changes = {"LENNARD_JONES_ACOEF": ("e", acoef), "LENNARD_JONES_BCOEF": ("e", bcoef)}
    if ccoef is not None:
        c = [0.0] * len(acoef)
        c[idx] = ccoef
        changes["LENNARD_JONES_CCOEF"] = ("e", c)
    rewrite(src, dst, changes)
    return acoef[idx], bcoef[idx]


# ---------------------------------------------------------------------------------------------- systems
def two_atoms(path: str, nbfix: Tuple[float, float] = (3.2, 0.5), ccoef: Optional[float] = None
              ) -> Dict[str, float]:
    """Two atoms (types X: Rmin/2 1.9 A, eps 0.1; Y: Rmin/2 1.6 A, eps 0.2), no bonds, no charges, no box;
    the X-Y pair set to ``nbfix`` (Rmin_ij, eps_ij), which the combining rules (3.5 A, 0.1414) do not give.
    Returns the pair's A, B (and C)."""
    types = [(1.9, 0.1), (1.6, 0.2)]
    acoef, bcoef = [], []
    for i in range(2):
        for j in range(i + 1):
            r = types[i][0] + types[j][0]
            e = math.sqrt(types[i][1] * types[j][1])
            if (i, j) == (1, 0):
                r, e = nbfix
            acoef.append(e * r ** 12)
            bcoef.append(2.0 * e * r ** 6)
    nb_index = [1, 2, 2, 3]  # (X,X) (X,Y) (Y,X) (Y,Y)
    pointers = [2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0]
    sections = [
        ("POINTERS", "i", pointers), ("ATOM_NAME", "a", ["X1", "Y1"]), ("CHARGE", "e", [0.0, 0.0]),
        ("ATOMIC_NUMBER", "i", [18, 18]), ("MASS", "e", [39.9, 39.9]), ("ATOM_TYPE_INDEX", "i", [1, 2]),
        ("NUMBER_EXCLUDED_ATOMS", "i", [1, 1]), ("NONBONDED_PARM_INDEX", "i", nb_index),
        ("RESIDUE_LABEL", "a", ["XX", "YY"]), ("RESIDUE_POINTER", "i", [1, 2]),
        ("BOND_FORCE_CONSTANT", "e", []), ("BOND_EQUIL_VALUE", "e", []), ("ANGLE_FORCE_CONSTANT", "e", []),
        ("ANGLE_EQUIL_VALUE", "e", []), ("DIHEDRAL_FORCE_CONSTANT", "e", []), ("DIHEDRAL_PERIODICITY", "e", []),
        ("DIHEDRAL_PHASE", "e", []), ("SCEE_SCALE_FACTOR", "e", []), ("SCNB_SCALE_FACTOR", "e", []),
        ("SOLTY", "e", [0.0, 0.0]), ("LENNARD_JONES_ACOEF", "e", acoef), ("LENNARD_JONES_BCOEF", "e", bcoef),
        ("BONDS_INC_HYDROGEN", "i", []), ("BONDS_WITHOUT_HYDROGEN", "i", []), ("ANGLES_INC_HYDROGEN", "i", []),
        ("ANGLES_WITHOUT_HYDROGEN", "i", []), ("DIHEDRALS_INC_HYDROGEN", "i", []),
        ("DIHEDRALS_WITHOUT_HYDROGEN", "i", []), ("EXCLUDED_ATOMS_LIST", "i", [0, 0]), ("HBOND_ACOEF", "e", []),
        ("HBOND_BCOEF", "e", []), ("HBCUT", "e", []), ("AMBER_ATOM_TYPE", "a", ["X", "Y"]),
        ("TREE_CHAIN_CLASSIFICATION", "a", ["BLA", "BLA"]), ("JOIN_ARRAY", "i", [0, 0]), ("IROTAT", "i", [0, 0]),
        ("RADIUS_SET", "s", ["modified Bondi radii (mbondi2)"]), ("RADII", "e", [1.5, 1.5]),
        ("SCREEN", "e", [0.8, 0.8]), ("IPOL", "i", [0]),
    ]
    if ccoef is not None:
        sections.insert(22, ("LENNARD_JONES_CCOEF", "e", [0.0, ccoef, 0.0]))
    write_parm7(path, sections, title="MDATK test: two atoms with an off-diagonal LJ pair")
    return {"A": acoef[1], "B": bcoef[1], "C": ccoef or 0.0}


# TIP4P-Ew (Horn et al. 2004) as Amber's leaprc.water.tip4pew has it
TIP4PEW = {"r_oh": 0.9572, "hoh": 104.52, "r_om": 0.125, "q_h": 0.52422, "rmin_o": 1.775931,
           "eps_o": 0.16275}


def tip4pew_box(parm7: str, rst7: str, n: int = 7, spacing: float = 3.12, ions: int = 0) -> int:
    """``n``³ TIP4P-Ew waters on a grid (box n * spacing Å), written as tleap writes them; ``ions`` Na+ / Cl-
    pairs replace waters.  Returns the atom count."""
    w = TIP4PEW
    half = math.radians(w["hoh"] / 2)
    h1 = (w["r_oh"] * math.sin(half), 0.0, w["r_oh"] * math.cos(half))
    h2 = (-h1[0], 0.0, h1[2])
    ep = (0.0, 0.0, w["r_om"])
    r_hh = 2 * w["r_oh"] * math.sin(half)
    xyz: List[Tuple[float, float, float]] = []
    names, types, charges, masses, numbers, labels, pointers = [], [], [], [], [], [], []
    bonds_h, bonds_a, angles_h, excl_n, excl = [], [], [], [], []
    mol_sizes = []
    sites = [(n_ * spacing + 0.5 * spacing, m * spacing + 0.5 * spacing, k * spacing + 0.5 * spacing)
             for n_ in range(n) for m in range(n) for k in range(n)]
    ion_sites = sites[:2 * ions]
    for k, (x, y, z) in enumerate(sites):
        start = len(names)
        pointers.append(start + 1)
        if k < 2 * ions:
            na = k % 2 == 0
            labels.append("Na+" if na else "Cl-")
            names.append("Na+" if na else "Cl-")
            types.append("Na+" if na else "Cl-")
            charges.append(1.0 if na else -1.0)
            masses.append(22.99 if na else 35.45)
            numbers.append(11 if na else 17)
            xyz.append((x, y, z))
            excl_n.append(1)
            excl.append(0)
            mol_sizes.append(1)
            continue
        labels.append("WAT")
        for name, typ, q, mass, z_, off in (("O", "OW", 0.0, 16.0, 8, (0, 0, 0)),
                                            ("H1", "HW", w["q_h"], 1.008, 1, h1),
                                            ("H2", "HW", w["q_h"], 1.008, 1, h2),
                                            ("EPW", "EP", -2 * w["q_h"], 0.0, 0, ep)):
            names.append(name)
            types.append(typ)
            charges.append(q)
            masses.append(mass)
            numbers.append(z_)
            xyz.append((x + off[0], y + off[1], z + off[2]))
        o, a, b, e = start, start + 1, start + 2, start + 3
        bonds_h += [3 * o, 3 * a, 1, 3 * o, 3 * b, 1, 3 * a, 3 * b, 2]
        bonds_a += [3 * o, 3 * e, 3]
        excl_n += [3, 2, 1, 1]
        excl += [a + 1, b + 1, e + 1, b + 1, e + 1, e + 1, 0]
        mol_sizes.append(4)
    del ion_sites
    natom = len(names)
    type_names = ["OW", "HW", "EP"] + (["Na+", "Cl-"] if ions else [])
    lj = {"OW": (w["rmin_o"], w["eps_o"]), "HW": (0.0, 0.0), "EP": (0.0, 0.0), "Na+": (1.369, 0.0874393),
          "Cl-": (2.513, 0.0355910)}
    nt = len(type_names)
    acoef, bcoef, nb_index = [], [], [0] * (nt * nt)
    for i in range(nt):
        for j in range(i + 1):
            r = lj[type_names[i]][0] + lj[type_names[j]][0]
            e = math.sqrt(lj[type_names[i]][1] * lj[type_names[j]][1])
            acoef.append(e * r ** 12)
            bcoef.append(2 * e * r ** 6)
            nb_index[nt * i + j] = nb_index[nt * j + i] = len(acoef)
    tindex = [type_names.index(t) + 1 for t in types]
    nbonh, mbona = len(bonds_h) // 3, len(bonds_a) // 3
    box = n * spacing
    pointers_ = [natom, nt, nbonh, mbona, 0, 0, 0, 0, 0, 0, len(excl), len(labels), mbona, 0, 0, 3, 0, 0, nt, 0, 0,
                 0, 0, 0, 0, 0, 0, 1, 4, 0, sum(1 for t in types if t == "EP")]
    sections = [
        ("POINTERS", "i", pointers_), ("ATOM_NAME", "a", names),
        ("CHARGE", "e", [q * AMBER_CHARGE_FACTOR for q in charges]), ("ATOMIC_NUMBER", "i", numbers),
        ("MASS", "e", masses), ("ATOM_TYPE_INDEX", "i", tindex), ("NUMBER_EXCLUDED_ATOMS", "i", excl_n),
        ("NONBONDED_PARM_INDEX", "i", nb_index), ("RESIDUE_LABEL", "a", labels), ("RESIDUE_POINTER", "i", pointers),
        ("BOND_FORCE_CONSTANT", "e", [553.0, 553.0, 553.0]), ("BOND_EQUIL_VALUE", "e", [w["r_oh"], r_hh, w["r_om"]]),
        ("ANGLE_FORCE_CONSTANT", "e", []), ("ANGLE_EQUIL_VALUE", "e", []), ("DIHEDRAL_FORCE_CONSTANT", "e", []),
        ("DIHEDRAL_PERIODICITY", "e", []), ("DIHEDRAL_PHASE", "e", []), ("SCEE_SCALE_FACTOR", "e", []),
        ("SCNB_SCALE_FACTOR", "e", []), ("SOLTY", "e", [0.0] * nt), ("LENNARD_JONES_ACOEF", "e", acoef),
        ("LENNARD_JONES_BCOEF", "e", bcoef), ("BONDS_INC_HYDROGEN", "i", bonds_h),
        ("BONDS_WITHOUT_HYDROGEN", "i", bonds_a), ("ANGLES_INC_HYDROGEN", "i", angles_h),
        ("ANGLES_WITHOUT_HYDROGEN", "i", []), ("DIHEDRALS_INC_HYDROGEN", "i", []),
        ("DIHEDRALS_WITHOUT_HYDROGEN", "i", []), ("EXCLUDED_ATOMS_LIST", "i", excl), ("HBOND_ACOEF", "e", []),
        ("HBOND_BCOEF", "e", []), ("HBCUT", "e", []), ("AMBER_ATOM_TYPE", "a", types),
        ("TREE_CHAIN_CLASSIFICATION", "a", ["BLA"] * natom), ("JOIN_ARRAY", "i", [0] * natom),
        ("IROTAT", "i", [0] * natom), ("SOLVENT_POINTERS", "i", [0, len(mol_sizes), 1]),
        ("ATOMS_PER_MOLECULE", "i", mol_sizes), ("BOX_DIMENSIONS", "e", [90.0, box, box, box]),
        ("RADIUS_SET", "s", ["modified Bondi radii (mbondi2)"]), ("RADII", "e", [1.5] * natom),
        ("SCREEN", "e", [0.8] * natom), ("IPOL", "i", [0]),
    ]
    write_parm7(parm7, sections, title="MDATK test: TIP4P-Ew box as tleap writes it")
    write_rst7(rst7, xyz, (box, box, box, 90.0, 90.0, 90.0))
    return natom


def write_rst7(path: str, xyz, box=None, title: str = "MDATK test") -> None:
    flat = [c for p in xyz for c in p]
    with open(path, "w", encoding="ascii") as fh:
        fh.write(f"{title}\n{len(xyz):6d}\n")
        for k in range(0, len(flat), 6):
            fh.write("".join(f"{v:12.7f}" for v in flat[k:k + 6]) + "\n")
        if box:
            fh.write("".join(f"{v:12.7f}" for v in box) + "\n")
