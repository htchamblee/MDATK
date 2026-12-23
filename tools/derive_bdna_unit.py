"""Derive the B-DNA repeat unit of mdatk.builder from high-resolution DNA duplex crystal structures.

The Arnott B-DNA fiber monomer (Arnott & Hukins 1972; nucgen.dat's $ABDNA) has a low-anti glycosidic torsion (chi
-98 degrees), a C3'-exo sugar (phase 192) and epsilon +155, beta -143: not the BI backbone of B-DNA in crystals and in
solution (chi about -110, C2'-endo, epsilon about -175, beta about 175).  Its H1'(i)-H6/H8(i+1) is 2.72 Å, where
B-DNA has about 3.5 Å, and the NOE lower bounds of DNA in solution (DL7, Blommers et al. 1994) put it at 3.2 Å or
more.  This script replaces the unit by one derived from experiment, in the form the builder uses (one nucleotide in
the helix frame; strand 1 is the screw of it, strand 2 its two-fold image about x), exactly as
tools/derive_arna_unit.py does for A-RNA (MDATK-BUG-115):

1. Every Watson-Crick paired, stacked step (i, i+1 on one strand; their partners consecutive on the other strand,
   symmetry mates included; no chain-terminal, modified or alternate-conformation nucleotides) of the entries in
   ``ENTRIES`` whose four nucleotides are BI-like (S-type sugar: delta 115-165 degrees; anti: chi -160 to -80) gives
   a unit of four nucleotides.  ``ENTRIES``: every DNA-only X-ray entry at 1.6 Å or better (RCSB search, December
   2026) without a bound organic ligand (solvent, buffers and polyamines allowed: ``ALLOWED_HET``); A-DNA, Z-DNA,
   quadruplexes and mismatched steps drop out by the pair and step tests.
2. The unit is a mean nucleotide M (backbone atoms; bases per type) on a screw (twist, rise) and the dyad: every
   unit is superposed on its model unit and its four nucleotides are mapped back into the monomer frame; M is their
   mean (iterated), and twist and rise minimise the sum of the squared deviations.
3. The bases are the Arnott bases (the builder moves the Arnott base table rigidly, so the base geometry and the
   glycosidic frame used by mutate stay as they are), placed by one rigid move (C1' and all base atoms of the four
   mean bases, least squares).
4. The unit is regularised (least squares, the screw fixed): the sugar-phosphate atoms and the rigid base move,
   every atom near its mean position, at the mean bond lengths and angles of the same experimental nucleotides
   (the O3'-P link to the next nucleotide on the screw closed at the experimental mean geometry), at the circular
   means of their backbone torsions alpha to zeta (``SIGMA_TORSION``) and at the mean C1'(i)- and C2'(i)-C6/C8(i+1),
   C1'-C1', Watson-Crick H-bond distances and propeller (``SIGMA_PROPELLER``) of the steps and pairs.

Run (downloads the entries from files.rcsb.org into ``--cache`` once; the builder itself never downloads):
    python tools/derive_bdna_unit.py --cache ~/.cache/mdatk-bdna --json tools/bdna_unit.json --twist 36 --rise 3.38
The builder keeps its 10-fold screw (NAB's B-DNA: twist 36, rise 3.38; --twist / --rise): the screw these steps fit
best is 37.82 degrees and 3.277 Å, 9.5 base pairs per turn, more overwound than B-DNA in solution (about 10.5), from
the many GC-rich crystal duplexes; on the builder's screw the unit fits the steps nearly as well (0.643 against 0.634 Å
r.m.s. per atom: the json's unit_rms) and keeps every helix-level length of the builder's DNA, chimeras included.
It prints the constants for mdatk/builder.py (DNA_TWIST, DNA_RISE, _BDNA_BASE_TURN, _BDNA_BASE_SHIFT,
_BDNA_BACKBONE) and writes the entries / steps used and the experimental means and SDs to ``--json``.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import re
import sys
import urllib.error
import urllib.request

import numpy as np
from scipy.optimize import least_squares, minimize

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mdatk import builder as B  # noqa: E402
from mdatk.spatial import kabsch  # noqa: E402

# DNA-only X-ray entries at 1.6 Å or better (RCSB search, December 2026: DNA polymer entities only, no protein, RNA or
# hybrid; 467 entries); an entry with a bound organic ligand is skipped when read, and only BI-like Watson-Crick steps
# of standard nucleotides count
ENTRIES = ("131D", "145D", "151D", "152D", "181D", "183D", "191D", "1BD1", "1CW9", "1D10", "1D11", "1D14", "1D15",
           "1D23", "1D33", "1D35", "1D36", "1D39", "1D40", "1D41", "1D48", "1D49", "1D53", "1D54", "1D61", "1D67",
           "1D76", "1D78", "1D79", "1D8G", "1D8X", "1D9R", "1DA0", "1DC0", "1DCG", "1DCR", "1DJ6", "1DL8", "1DN4",
           "1DN5", "1DN8", "1DNF", "1DNZ", "1DPL", "1DPN", "1EDR", "1EI4", "1EM0", "1EN3", "1EN8", "1EN9", "1ENE",
           "1ENN", "1FD5", "1FDG", "1FN1", "1FN2", "1FQ2", "1G75", "1G8N", "1I0F", "1I0G", "1I0J", "1I0K", "1I0M",
           "1I0N", "1I0P", "1I0Q", "1I0T", "1I3T", "1I5W", "1ICK", "1IH6", "1IKK", "1IMR", "1IMS", "1J8L", "1JES",
           "1JGR", "1JPQ", "1JUX", "1K9G", "1KGK", "1L6B", "1M69", "1M6R", "1M77", "1MA8", "1MF5", "1MLX", "1N1O",
           "1NVY", "1NZG", "1O0K", "1O55", "1O56", "1OMK", "1P20", "1PUY", "1PWF", "1QDA", "1QYK", "1QYL", "1R3G",
           "1R68", "1RQY", "1S23", "1S2R", "1SGS", "1SK5", "1UB8", "1UE2", "1VRO", "1VTH", "1VTR", "1VTT", "1VTV",
           "1VTW", "1VTY", "1WOE", "1XCS", "1XUW", "1XUX", "1Y7F", "1Y84", "1Y8L", "1Y8V", "1Y9F", "1Y9S", "1Z3F",
           "1Z5T", "1Z7I", "1ZF0", "1ZF1", "1ZF5", "1ZF6", "1ZF7", "1ZF8", "1ZF9", "1ZFA", "1ZFF", "1ZNA", "1ZPI",
           "210D", "211D", "213D", "21MK", "224D", "232D", "244D", "245D", "258D", "284D", "292D", "293D", "295D",
           "2AVH", "2B2B", "2B3E", "2D34", "2DCG", "2DES", "2DLJ", "2DP7", "2DPB", "2DPC", "2DYW", "2DZ7", "2ELG",
           "2F8W", "2FIH", "2FII", "2FIJ", "2GPX", "2GW0", "2H0N", "2HBN", "2HC7", "2HTO", "2IE1", "2NSK", "2O1I",
           "2O4F", "2OBZ", "2PKV", "2PLB", "2PLO", "2QEF", "2QEG", "306D", "308D", "336D", "340D", "344D", "352D",
           "355D", "362D", "366D", "367D", "368D", "385D", "388D", "389D", "3BSE", "3DNB", "3EY2", "3EY3", "3FA1",
           "3FL6", "3FT6", "3GGI", "3GGK", "3GSK", "3HG8", "3HGD", "3I5E", "3I5L", "3IFI", "3IJK", "3IKI", "3K18",
           "3KQ8", "3LTR", "3LTU", "3MBS", "3NYP", "3NZ7", "3OMJ", "3OPI", "3OZ3", "3OZ4", "3OZ5", "3P4J", "3PA0",
           "3Q61", "3QBA", "3QRN", "3TVB", "3U05", "3U08", "3U0U", "3U2N", "3U89", "3UKB", "3UKC", "3UYB", "3V06",
           "3V07", "3WBO", "403D", "410D", "417D", "423D", "427D", "431D", "436D", "440D", "441D", "442D", "443D",
           "452D", "454D", "455D", "456D", "460D", "461D", "463D", "465D", "473D", "476D", "481D", "482D", "4AGZ",
           "4AH0", "4AH1", "4C5X", "4C63", "4C64", "4E1U", "4E8S", "4EZ2", "4F2X", "4F2Y", "4F3U", "4F4N", "4FP6",
           "4FS5", "4FS6", "4GJU", "4H5A", "4HIF", "4HIG", "4I1G", "4I9V", "4III", "4IJ0", "4JD8", "4KW0", "4KWX",
           "4L25", "4L26", "4LTF", "4LTG", "4LTH", "4LTI", "4LTK", "4MJ9", "4MKW", "4MNB", "4O5W", "4O5X", "4OCB",
           "4P1D", "4QIO", "4QKK", "4R15", "4R49", "4R4A", "4R4D", "4R8J", "4U5M", "4U8A", "4U8B", "4U8C", "4U92",
           "4X18", "4X1A", "4XSN", "5AXE", "5AXF", "5CH0", "5CJY", "5DNB", "5DSB", "5E36", "5ET2", "5GSK", "5IHD",
           "5IX7", "5JEU", "5JEV", "5JZQ", "5LFW", "5LFX", "5LIT", "5MVK", "5MVL", "5NBE", "5T3L", "5W1Z", "5W20",
           "5WSP", "5WSQ", "5WSR", "5WSS", "5WV7", "5XJZ", "5XK0", "5XK1", "5ZAS", "5ZAT", "6A85", "6AQT", "6AQV",
           "6AQW", "6AQX", "6BST", "6CQ3", "6D4L", "6DWT", "6DY5", "6GIM", "6GLD", "6IP3", "6IP7", "6JJE", "6JJF",
           "6JKN", "6JV5", "6L75", "6LBW", "6M2P", "6M4T", "6M5B", "6MC2", "6MC3", "6N4G", "6N65", "6NIZ", "6S7D",
           "6X5D", "6XT7", "7ATG", "7BSE", "7BSF", "7BSH", "7D31", "7D5D", "7D5E", "7ECF", "7JLH", "7JY2", "7KLP",
           "7KU4", "7KW4", "7KWK", "7MOO", "7OTB", "7OW0", "7RQT", "7SB8", "7XLV", "7ZQM", "7ZQN", "7ZUR", "8A71",
           "8ASO", "8BAE", "8BAF", "8BAG", "8C63", "8CE2", "8CMM", "8CRY", "8CRZ", "8EDB", "8F27", "8F2W", "8F5C",
           "8F94", "8FB4", "8FDQ", "8FDR", "8G2N", "8HU5", "8I50", "8K0U", "8K0W", "8OE3", "8OE7", "8OE8", "8OE9",
           "8OEA", "8OEX", "8RER", "8RI3", "8RI5", "8RMH", "8TAA", "8V4T", "8V5J", "8VIU", "8W7W", "8WQ7", "9EHC",
           "9KHW", "9PLB", "9PLC", "9U3I", "9URQ", "9URT", "9URU", "9URV", "9URW", "9V89", "9XLA", "9XMP")
# solvent, cryoprotectants, buffers and polyamines allowed beside the DNA; any other non-polymer component of more than
# one atom (a drug, a dye, a crosslinker) puts the entry out.  Single ions are allowed, and modified nucleotides in the
# chains too (a step through one is not a step of standard nucleotides)
ALLOWED_HET = {"HOH", "DOD", "NA", "K", "MG", "CA", "SR", "BA", "MN", "CO", "NI", "ZN", "CU", "CD", "RB", "CS", "TL",
               "LI", "NH4", "CL", "BR", "IOD", "SO4", "PO4", "ACT", "MPD", "MRD", "GOL", "EDO", "PEG", "PG4", "1PE",
               "SPM", "SPK", "SPD", "PUT", "NCO", "TRS", "EPE", "FMT", "IPA", "DIO", "BEZ"}
RNA = ("A", "C", "G", "T")  # the bases (named RNA to keep the A-RNA tool's code)
COMP = {"DA": "A", "DC": "C", "DG": "G", "DT": "T"}
PUR = ("A", "G")
BACKBONE = ("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'")
BASE = {b: B.DNA_BASE_NAMES[b] for b in RNA}
GLYCO_N = {"A": "N9", "G": "N9", "C": "N1", "T": "N1"}
FREE = ("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'")  # regularised atoms
DELTA_BI, CHI_ANTI = (115.0, 165.0), (-160.0, -80.0)  # degrees: a BI-like nucleotide
# covalent geometry of the backbone ('N': the glycosidic N; '+': of the next nucleotide, '-': of the previous)
BONDS = (("P", "OP1"), ("P", "OP2"), ("P", "O5'"), ("O5'", "C5'"), ("C5'", "C4'"), ("C4'", "O4'"), ("C4'", "C3'"),
         ("C3'", "O3'"), ("C3'", "C2'"), ("C2'", "C1'"), ("O4'", "C1'"), ("O3'", "+P"))
ANGLES = (("OP1", "P", "OP2"), ("OP1", "P", "O5'"), ("OP2", "P", "O5'"), ("-O3'", "P", "O5'"), ("-O3'", "P", "OP1"),
          ("-O3'", "P", "OP2"), ("P", "O5'", "C5'"), ("O5'", "C5'", "C4'"), ("C5'", "C4'", "O4'"),
          ("C5'", "C4'", "C3'"), ("O4'", "C4'", "C3'"), ("C4'", "C3'", "O3'"), ("C4'", "C3'", "C2'"),
          ("O3'", "C3'", "C2'"), ("C3'", "O3'", "+P"), ("C3'", "C2'", "C1'"), ("C4'", "O4'", "C1'"),
          ("O4'", "C1'", "C2'"), ("O4'", "C1'", "N"), ("C2'", "C1'", "N"))
SIGMA_BOND, SIGMA_ANGLE, SIGMA_POS, SIGMA_INTER = 0.005, 0.5, 0.15, 0.02  # Å, degrees, Å, Å of the regularisation
# degrees: the backbone torsions held at the experimental circular means (alpha ... zeta).  Without them the mean
# positions of steps with mixed alpha / gamma crankshafts give alpha -28 and gamma 31 (experiment -59 +- 12 and
# 49 +- 15), and zeta -125 (-111 +- 36), on the trans side of 120 degrees
SIGMA_TORSION = 2.0
# degrees: the propeller of every pair held at the crystal mean (-11.0 +- 7.4).  Without it the rigid Arnott pairs
# keep about -16, and two adenines across a TpA step come 2.95 Å apart at C2, a heavy-atom clash of the model check
SIGMA_PROPELLER = 0.5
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
        try:
            with urllib.request.urlopen(f"https://files.rcsb.org/header/{entry}.pdb", timeout=60) as fh:
                lines = [ln for ln in fh.read().decode().splitlines() if ln.startswith("REMARK 290   SMTRY")]
        except urllib.error.HTTPError:  # an entry without a PDB-format file (its mmCIF names the space group only)
            print(f"{entry}: no PDB-format header, so no symmetry operators: pairs within the asymmetric unit only",
                  file=sys.stderr)
            lines = []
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
            comp = r[c["auth_comp_id"]]
            res[key] = {"comp": COMP.get(comp, comp), "atoms": {}, "alt": False, "het": comp,
                        "polymer": r[c["label_seq_id"]] not in (".", "?")}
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
    if bp + by not in ("GC", "AT"):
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


def bi_like(atoms, base) -> bool:
    """A BI-like nucleotide: S-type sugar (delta in DELTA_BI) and anti (chi in CHI_ANTI)."""
    n, c = ("N9", "C4") if base in PUR else ("N1", "C2")
    delta = dihedral(atoms["C5'"], atoms["C4'"], atoms["C3'"], atoms["O3'"])
    chi = dihedral(atoms["O4'"], atoms["C1'"], atoms[n], atoms[c])
    return DELTA_BI[0] <= delta <= DELTA_BI[1] and CHI_ANTI[0] <= chi <= CHI_ANTI[1]


def units(entry: str, cache: str):
    """The BI-like Watson-Crick paired stacked steps of an entry: (labels, [(base, atoms)] of i, i+1, partner of i+1,
    partner of i), the partners possibly a symmetry mate; none for an entry with a ligand outside ALLOWED_HET."""
    ops, res, order = read(fetch(entry, cache))
    ligands = {r["het"] for r in res.values()
               if not r["polymer"] and r["het"] not in ALLOWED_HET and len(r["atoms"]) > 1}
    if ligands:
        print(f"{entry}: skipped (ligand {', '.join(sorted(ligands))})", file=sys.stderr)
        return []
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
        if not all(bi_like(a, b) for b, a in ((res[k1]["comp"], res[k1]["atoms"]), (res[k2]["comp"], res[k2]["atoms"]),
                                             (res[p2]["comp"], a2), (res[p1]["comp"], a1))):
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
    t = {n: B._cartesian(r, p, z) for n, r, p, z in B._DNA_BACKBONE}
    bases = {b: {n: B._cartesian(r, p, z) for n, r, p, z in B._DNA_BASES[b]} for b in RNA}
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


def regularise(mean, mbase, a_back, a_bases, rot0, shift0, twist, rise, targets, steps, pairs, torsions=None):
    """The unit near the mean (every atom: ``SIGMA_POS``) at the experimental mean geometry: the backbone atoms
    ``FREE`` and one rigid move of the Arnott bases with C1' (refining ``rot0``, ``shift0``), restrained to the mean
    bond lengths and angles ``targets`` (O3'-P to the next nucleotide on the screw included) and to the mean
    distances between nucleotides of the steps and pairs (``steps``, ``pairs``: C2'(i)-C6/C8(i+1), the Watson-Crick
    H-bonds, C1'-C1', ``SIGMA_INTER``).  Returns (backbone, rotation, shift)."""
    x0 = np.concatenate([mean[n] for n in FREE] + [np.zeros(6)])
    nf = 3 * len(FREE)
    pos_ref = np.array([mean[n] for n in FREE] + [mean["C1'"]] + [mbase[b][n] for b in RNA for n in BASE[b]])
    hbonds = {"GC": (("G O6-C N4", "O6", "N4"), ("G N1-C N3", "N1", "N3"), ("G N2-C O2", "N2", "O2")),
              "AT": (("A N6-T O4", "N6", "O4"), ("A N1-T N3", "N1", "N3"))}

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
        for b, cx in (("A", "C8"), ("G", "C8"), ("C", "C6"), ("T", "C6")):
            for sugar in ("C2'", "C1'"):
                d = np.linalg.norm(cur[sugar] - screw(bases[b][cx], 1, twist, rise))
                res.append((d - steps[f"{sugar}-{cx}"]["mean"]) / SIGMA_INTER)
        res.append((np.linalg.norm(cur["C1'"] - dyad(cur["C1'"])) - pairs["C1'-C1'"]["mean"]) / SIGMA_INTER)
        for (p, y), bonds in (("GC", hbonds["GC"]), ("AT", hbonds["AT"])):
            for key, u, v in bonds:  # the purine at strand 1, the pyrimidine its dyad image, and the reverse
                for first, second, a1, a2 in ((p, y, u, v), (y, p, v, u)):
                    d = np.linalg.norm(bases[first][a1] - dyad(bases[second][a2]))
                    res.append((d - pairs[key]["mean"]) / SIGMA_INTER)
        for p_, y_ in (("G", "C"), ("C", "G"), ("A", "T"), ("T", "A")):  # propeller of the pairs at the crystal mean
            a = dict(cur, **bases[p_])
            b = {n: dyad(v) for n, v in dict(cur, **bases[y_]).items()}
            res.append((pair_measures((p_, a), (y_, b))["propeller"] - pairs["propeller"]["mean"]) / SIGMA_PROPELLER)
        for k, names in (TORSIONS.items() if torsions else ()):  # '-O3'': the previous nucleotide, '+': the next
            phi = dihedral(*(resolve(n, cur, prev, nxt, glyco) for n in names))
            d = (phi - torsions[k][0] + 180.0) % 360.0 - 180.0
            res.append(d / SIGMA_TORSION)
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
        out.update({"A N6-T O4": np.linalg.norm(r["N6"] - u["O4"]), "A N1-T N3": np.linalg.norm(r["N1"] - u["N3"])})
    ax = B._unit(y["C1'"] - x["C1'"])
    n1, n2 = normal(x, b1), -normal(y, b2)
    u1, u2 = n1 - (n1 @ ax) * ax, n2 - (n2 @ ax) * ax
    out["propeller"] = math.degrees(math.atan2(np.cross(u1, u2) @ ax, u1 @ u2))
    return {k: float(v) for k, v in out.items()}


def step_measures(p, q):
    """C1'(i)- and C2'(i)-C6/C8(i+1); H1'(i)-, H2'(i)- and H2''(i)-H6/H8(i+1) and H2'(i)-H6/H8(i) (hydrogens of
    mdatk.builder._hydrogens on the heavy atoms), the sugar pucker (phase, amplitude) and chi of i."""
    (b1, x), (b2, y) = p, q
    cx, hx = ("C8", "H8") if b2 in PUR else ("C6", "H6")
    ix = "H8" if b1 in PUR else "H6"
    h1, h2 = B._hydrogens(dict(x), b1, "dna"), B._hydrogens(dict(y), b2, "dna")
    phase, amp = pucker(x)
    n, c = ("N9", "C4") if b1 in PUR else ("N1", "C2")
    return {f"C2'-{cx}": float(np.linalg.norm(x["C2'"] - y[cx])), f"C1'-{cx}": float(np.linalg.norm(x["C1'"] - y[cx])),
            "H1'-H6/H8 (i+1)": float(np.linalg.norm(h1["H1'"] - h2[hx])),
            "H2'-H6/H8 (i+1)": float(np.linalg.norm(h1["H2'"] - h2[hx])),
            "H2''-H6/H8 (i+1)": float(np.linalg.norm(h1["H2''"] - h2[hx])),
            "H2'-H6/H8 (i)": float(np.linalg.norm(h1["H2'"] - h1[ix])),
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
    pairs = [pair_measures(nt(b1), nt(b2, 0, True)) for b1, b2 in ("GC", "CG", "AT", "TA")]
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
    ap.add_argument("--cache", default=os.path.expanduser("~/.cache/mdatk-bdna"))
    ap.add_argument("--json", default=None, help="write the derivation (entries, residues, means, SDs) here")
    ap.add_argument("--twist", type=float, default=None,
                    help="hold the screw at this twist (degrees; with --rise) instead of fitting it")
    ap.add_argument("--rise", type=float, default=None, help="hold the screw at this rise (Å; with --twist)")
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

    if args.twist is not None and args.rise is not None:
        twist, rise = args.twist, args.rise
    else:
        opt = minimize(loss, np.array([B.DNA_TWIST, B.DNA_RISE]), method="Nelder-Mead",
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
                                 exp_steps, exp_pairs, torsions)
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
    print("DNA_TWIST = %.2f\nDNA_RISE = %.3f" % (twist_r, rise_r))
    print("_BDNA_BASE_TURN = ((%.6f, %.6f, %.6f), %.4f)" % (axis + (deg,)))
    print("_BDNA_BASE_SHIFT = (%.4f, %.4f, %.4f)" % shift)
    print("_BDNA_BACKBONE = (" + ",\n                  ".join(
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
               "constants": {"DNA_TWIST": twist_r, "DNA_RISE": rise_r, "_BDNA_BASE_TURN": [list(axis), deg],
                             "_BDNA_BASE_SHIFT": list(shift), "_BDNA_BACKBONE": [list(r) for r in table]}}
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=1)
            fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
