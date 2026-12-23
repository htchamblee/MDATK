"""In-house starting-structure builder: ideal A-form RNA and B-form DNA helices (D and L), base mutations
that keep the glycosidic frame, and rigid-body fitting of a model into a density map.

Ideal helices (:func:`build_helix`)
    Every nucleotide is an A-RNA repeat unit derived from high-resolution crystal structures
    (``tools/derive_arna_unit.py``: the 95 Watson-Crick paired, stacked steps of 13 RNA duplexes at
    0.95-1.2 A; the mean nucleotide on the screw that fits them best, regularised to their mean bond
    geometry), embedded below in cylindrical coordinates (r, phi, z, ``_WC_BACKBONE``) with the bases
    of the Arnott A-RNA fiber monomer (Arnott, Hukins & Dover 1972; the ``$ARNA`` "ARNOTT ARNA MONOMER
    UNIT" of AmberTools' ``dat/leap/parm/nucgen.dat``) moved rigidly onto it: C3'-endo sugars
    (pseudorotation phase about 13 degrees, amplitude 44), chi about -160 degrees, 10.8 residues per
    turn (twist 33.25 degrees, rise 2.655 A).  Residue k of a strand is the monomer turned by -k * 33.25
    degrees about the helix axis (z) and moved by -k * 2.655 A, so strand 1 runs 5'->3' towards -z; the
    partner strand is the two-fold image about the x axis (the dyad), which gives Watson-Crick pairs with
    C1'-C1' 10.63 A (propeller about -16 degrees) and O3'-P links of 1.60 A on both strands, and
    C2'(i)-C6/C8(i+1) 3.79 / 3.91 A, H2'(i)-H6/H8(i+1) 2.18 / 2.33 A as in the crystal structures
    (3.80 +- 0.12 / 3.90 +- 0.19, 2.23 +- 0.15 / 2.30 +- 0.23 A).  The Arnott fiber's own sugar-phosphate
    backbone and 11-fold screw (twist 32.7 degrees, rise 2.81 A, C1'-C1' 10.9 A) put C6 / C8 of the next
    nucleotide 0.3 A too close to C2' (H2'-H6/H8 1.57-1.70 A, MDATK-BUG-115).  The unit has no
    hydrogens; with ``hydrogens=True`` every hydrogen is placed from ideal
    bond geometry (the amino and imino hydrogens too, with the PDB v3 / Amber names).  G-U pairs of
    an explicit partner get a wobble geometry fitted to crystal G-U pairs (each nucleotide turned in
    its base plane, about its glycosidic bond and about its P-P line, see ``WOBBLE_TURNS``); other mismatches keep the Watson-Crick frame and are reported when
    their bases collide.  An L helix is the mirror image (x -> -x) of the D helix, a left-handed
    duplex of L-nucleotides with L residue names from :mod:`mdatk.pdbtools`.

    DNA (``na='dna'``) is the Arnott B-DNA fiber monomer (Arnott & Hukins 1972; the ``$ABDNA`` "ARNOTT
    BDNA MONOMER UNIT" of the same nucgen.dat) on the same screw and dyad with NAB's B-DNA helix (twist
    36.0 degrees, rise 3.38 A, 10 residues per turn): C3'-exo sugars (pseudorotation phase about 192
    degrees, S-type), chi about -98 degrees, Watson-Crick pairs with C1'-C1' 10.9 A and O3'-P links of
    1.60 A.  As published, its backbone (epsilon 155, zeta -95 degrees) puts OP2 2.69 A from C2' of the
    previous nucleotide (and 1.91 A from its H2''), a heavy-atom clash of a model check; so the phosphate (P,
    OP1, OP2) is turned 6 degrees about the line O3'(i-1)-O5'(i) (``DNA_PHOSPHATE_TURN``), a crankshaft
    that keeps both bridge bonds, the O3'-P-O5' angle and the PO2 group: C2'(i)-OP2(i+1) 2.88 A, C3'-O3'-P
    123.2 and P-O5'-C5' 115.9 degrees (published 119.4 / 118.8; 2.9 and 3.1 standard deviations from the
    targets of Parkinson et al. 1996, where the 10 degrees that would also clear H2'' make both validation
    outliers), epsilon 155, zeta -91, alpha -53, beta -143.  The model check then finds no heavy-atom
    clash in Watson-Crick and G-T helices; its hydrogen contacts (reported only, as for the A-form RNA)
    list H2''(i)-OP2(i+1) at 2.11 A, the fiber model's own H1'(i)-H5'(i+1) of 1.84 A and, before a thymine,
    the methyl 1.94 A from H2'' and 2.47-2.48 A from C6 / C8 of the 5' neighbour.  The 2'-deoxyribose
    carries the methylene H2' / H2'' (H2'' cis to O3' and H1', H2' trans to O3', as IUPAC, Amber's DNA
    libraries, the CCD's model coordinates and its L-DNA components name them) and thymine the methyl
    H71-H73, staggered on C5-C7.  G-T pairs of an explicit partner get the wobble turns ``DNA_WOBBLE_TURN``
    (fitted as ``WOBBLE_TURN``, kept clear of the sugars).  DNA is built as Watson-Crick B-form duplexes and
    single strands only (no other pairings, no triplexes); residue names DA DC DG DT, L: the CCD's 0DA 0DC 0DG
    0DT, written with the components' own atom names (0DA: N9A, C8A ... HN61, HN62; 0DT: C5M;
    ``mdatk.pdbtools.CCD_ATOM_NAMES``) (Amber: DA5 / DA3 / DAN, L: MDATK's LDA ..., standard atom names; see
    :func:`mdatk.pdbtools.scheme_name`).  The L helix is the mirror image, as for RNA.

Other pairings and triplexes (``build_helix(pairing=..., triplex=...)``)
    'reverse-wc' (trans WC/WC), 'hoogsteen' (cis WC/Hoogsteen: A·U, G·C+ on the Hoogsteen edge of the
    strand-1 purines) and 'hh' (trans Hoogsteen/Hoogsteen A·A, as the poly(rA) duplex PDB 4JRD) give
    parallel duplexes, 'reverse-hoogsteen' (trans WC/Hoogsteen) an antiparallel one; a triplex adds a
    third strand on the Hoogsteen edge of the strand-1 purines of a Watson-Crick duplex ('hoogsteen':
    pyrimidine motif, parallel; 'reverse-hoogsteen': purine motif, antiparallel).  Every nucleotide is
    the C3'-endo / anti nucleotide of PDB 4JRD (embedded, CC0) carrying the Arnott base; partner bases are
    placed coplanar on the H-bond donors / acceptors of the two edges (``HBOND``, :func:`_pair_fit`).  The
    helix is the screw that repeats a reference level (A·U, A·A for hh; A·U-U / A·U-A for triplexes) with
    closed O3'-P links and no close contacts, hydrogens included (``CONTACT_FIT``; :func:`_helix_fit`; hh:
    the 4JRD screw itself); chi stays in the C3'-endo anti range (``CHI_RANGE``).  Mismatches start from
    the reference pair and are moved off the bases they would hit (:func:`_level_pose`).  A helix whose
    levels differ (other pairs, mismatches) is closed jointly: every level moves as a rigid body (the pairs
    keep their H-bonds and coplanar bases) and every nucleotide gets its own torsions
    (:func:`_close_levels`).  The notes report link gaps, H-bond distances, mismatches, close contacts
    (``CONTACT_REPORT``, hydrogens included even for a heavy-atom model) and the backbone torsions.  C+ is
    written as plain C.  These are starting models to be minimised.

Mutations (:func:`mutate`)
    The new base is superposed on the old glycosidic frame (C1', the glycosidic N and the two ring
    atoms bonded to it: purine N9/C4/C8 <-> pyrimidine N1/C2/C6); sugar and backbone atoms are kept
    verbatim, the residue name keeps its scheme, chirality and terminal variant (LG5 -> LC5, 0G -> 0C,
    G5 -> C5; DNA: DA5 -> DT5, 0DA -> 0DT, LDA3 -> LDT3).  A DNA residue gets the base of the B-DNA
    monomer (A, C, G, T; U is read as T).  Compensatory mutations change the Watson-Crick / G-U (DNA:
    G-T) partner of every mutated base (found with :class:`mdatk.secstruct.PairDetector`) to the
    complement unless the partner is mutated explicitly; an RNA base and a DNA partner (or the reverse)
    are left alone.  LINK records (a chimera's junctions) follow the renamed residues.

Rigid-body fit (:func:`fit_to_map`)
    The global (rotations x FFT translations, then local refinement) or local search of
    :mod:`mdatk.density` ('mdatk density fit'); only the coordinates of the written file change.

D/L chimeras (:mod:`mdatk.chimera`, 'mdatk build chimera')
    Helices of this module, of either hand and nucleic acid, joined through strand 1 by 3'-5', 5'-3', 3'-3' or
    5'-5' links (a bridging phosphate PO2 with LINK records for the last two).

Everything runs locally; nothing here calls an external program.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field, replace
from functools import lru_cache
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import pdbtools
from .pdbtools import Atom, PDBError, Residue, Structure

# the Watson-Crick A-RNA screw, from high-resolution crystal structures (see _WC_BACKBONE; the Arnott fiber's 11-fold
# screw was 32.7 degrees, 2.81 Å)
TWIST = 33.25  # degrees per residue (10.8 residues per turn)
RISE = 2.655  # Å per residue
NUCLEIC_ACIDS = ("rna", "dna")  # A-form RNA (every pairing) or B-form DNA (Watson-Crick duplexes, single strands)
DNA_TWIST = 36.0  # degrees per residue: 10-fold B-DNA (NAB's B-DNA helix)
DNA_RISE = 3.38  # Å per residue
SCHEMES = pdbtools.SCHEMES
PARTNER_MODES = ("auto", "none")  # or an explicit partner sequence
# names without a chosen scheme: A/C/G/U (D) and the CCD components 0A/0C/0G/0U (L), all ATOM records,
# no terminal variants; DNA: DA/DC/DG/DT and 0DA/0DC/0DG/0DT
DEFAULT_SCHEME = "rosetta"
SEARCHES = ("global", "local")


class BuildError(PDBError):
    """Invalid sequence, mutation or fit request."""


# --- templates ----------------------------------------------------------------------------------------

# Arnott A-RNA monomer unit in cylindrical coordinates (name, r Å, phi degrees, z Å), copied from the
# $ARNA block of AmberTools dat/leap/parm/nucgen.dat; names in PDB v3 form (OA/OB -> OP1/OP2 by the
# D-sugar chirality at P, O1' -> O4').  Base hydrogens of the table are not used (see _hydrogens).  Its bases
# (with C1') are the bases of every RNA nucleotide the builder makes; the Watson-Crick helix moves them rigidly
# (_WC_BASE_TURN, _WC_BASE_SHIFT) onto the crystal-derived backbone _WC_BACKBONE, which replaces the fiber's
# sugar-phosphate backbone (MDATK-BUG-115).
_BACKBONE = (("P", 8.71, 70.5, -3.75), ("OP1", 9.59, 71.2, -4.94), ("OP2", 7.50, 76.6, -3.80),
             ("O5'", 8.49, 60.1, -3.48), ("C5'", 9.75, 55.8, -3.35), ("C4'", 9.68, 46.9, -3.10),
             ("O4'", 9.15, 45.3, -1.77), ("C3'", 8.86, 41.4, -4.02), ("O3'", 9.54, 40.1, -5.25),
             ("C2'", 8.82, 33.2, -3.17), ("O2'", 10.15, 30.2, -3.14), ("C1'", 8.55, 36.9, -1.77))
_BASES = {
    "A": (("N9", 7.12, 37.2, -1.39), ("C8", 6.39, 47.0, -1.33), ("N7", 5.15, 46.2, -0.95),
          ("C5", 5.14, 30.9, -0.75), ("C6", 4.39, 17.4, -0.34), ("N6", 3.08, 15.6, -0.05),
          ("N1", 5.28, 5.5, -0.24), ("C2", 6.54, 8.7, -0.54), ("N3", 7.15, 18.0, -0.93),
          ("C4", 6.44, 27.6, -1.01)),
    "G": (("N9", 7.12, 37.2, -1.39), ("C8", 6.36, 47.0, -1.32), ("N7", 5.11, 46.0, -0.94),
          ("C5", 5.13, 30.5, -0.74), ("C6", 4.34, 17.1, -0.33), ("O6", 3.16, 13.9, -0.04),
          ("N1", 5.35, 5.5, -0.26), ("C2", 6.67, 8.5, -0.55), ("N2", 7.58, 0.7, -0.42),
          ("N3", 7.20, 18.0, -0.94), ("C4", 6.44, 27.5, -1.01)),
    "C": (("N1", 7.12, 37.2, -1.39), ("C2", 6.61, 26.8, -1.04), ("O2", 7.51, 19.9, -1.06),
          ("N3", 5.32, 24.4, -0.68), ("C4", 4.50, 36.8, -0.67), ("N4", 3.23, 36.1, -0.31),
          ("C5", 5.26, 50.6, -1.03), ("C6", 6.53, 47.6, -1.38)),
    "U": (("N1", 7.12, 37.2, -1.39), ("C2", 6.63, 26.9, -1.04), ("O2", 7.46, 19.6, -1.04),
          ("N3", 5.31, 25.2, -0.69), ("C4", 4.42, 37.8, -0.66), ("O4", 3.24, 37.1, -0.32),
          ("C5", 5.28, 50.8, -1.04), ("C6", 6.54, 47.7, -1.38)),
}
BACKBONE_NAMES = tuple(n for n, *_ in _BACKBONE)
BASE_NAMES = {b: tuple(n for n, *_ in atoms) for b, atoms in _BASES.items()}
# The Watson-Crick A-RNA repeat unit (MDATK-BUG-115).  On the Arnott fiber screw C6 / C8 of nucleotide i+1 came 0.3 Å
# closer to C2' of nucleotide i than in crystal A-RNA (C2'(i)-C6/C8(i+1) 3.47-3.61 Å, H2'(i)-H6/H8(i+1) 1.57-1.70 Å;
# crystal 3.85 +- 0.17 and 2.25 +- 0.21 Å).  tools/derive_arna_unit.py derives this unit from the 95 Watson-Crick
# paired, stacked steps (both strands) of 13 RNA duplex crystal structures at 0.95-1.2 Å (tools/arna_unit.json: the
# entries, residues, means and SDs): the mean nucleotide on the screw (TWIST, RISE) and the dyad that fits the
# steps best (0.29 Å per atom), then regularised: the Arnott bases with C1' moved rigidly (rotation: axis, degrees;
# then shift, Å) and the sugar-phosphate backbone (cylindrical coordinates as _BACKBONE), all within 0.08 Å of the
# mean, at the mean bond lengths and angles of the same nucleotides (O3'-P to the next nucleotide included) and the
# mean C2'(i)-C6/C8(i+1), C1'-C1' and Watson-Crick H-bond distances
_WC_BASE_TURN = ((-0.104326, -0.988617, 0.108405), 15.2699)
_WC_BASE_SHIFT = (-0.4180, -0.1386, -1.1506)
_WC_BACKBONE = (("P", 9.063, 70.82, -3.307), ("OP1", 10.172, 71.03, -4.288), ("OP2", 7.865, 76.41, -3.562),
                ("O5'", 8.728, 60.90, -3.063), ("C5'", 9.902, 55.99, -2.891), ("C4'", 9.670, 47.60, -2.498),
                ("O4'", 8.937, 46.92, -1.250), ("C3'", 8.922, 41.81, -3.434), ("O3'", 9.727, 40.23, -4.571),
                ("C2'", 8.835, 34.01, -2.512), ("O2'", 10.164, 31.36, -2.300))
# hydrogens: (name, parent, rule, reference atoms) - see _hydrogens
_H_RULES = {
    "sugar": (("H5'", "C5'", "ch2", ("O5'", "C4'")), ("H5''", "C5'", "ch2", ("O5'", "C4'")),
              ("H4'", "C4'", "ch", ("C5'", "O4'", "C3'")), ("H3'", "C3'", "ch", ("C4'", "O3'", "C2'")),
              ("H2'", "C2'", "ch", ("C3'", "O2'", "C1'")), ("HO2'", "O2'", "oh", ("C2'", "C3'")),
              ("H1'", "C1'", "ch", ("O4'", "C2'", "N"))),
    "A": (("H8", "C8", "sp2", ("N7", "N9")), ("H61", "N6", "nh2", ("C6", "C5")),
          ("H62", "N6", "nh2", ("C6", "N1")), ("H2", "C2", "sp2", ("N1", "N3"))),
    "G": (("H8", "C8", "sp2", ("N7", "N9")), ("H1", "N1", "nh", ("C2", "C6")),
          ("H21", "N2", "nh2", ("C2", "N3")), ("H22", "N2", "nh2", ("C2", "N1"))),
    "C": (("H41", "N4", "nh2", ("C4", "C5")), ("H42", "N4", "nh2", ("C4", "N3")),
          ("H5", "C5", "sp2", ("C4", "C6")), ("H6", "C6", "sp2", ("C5", "N1"))),
    "U": (("H3", "N3", "nh", ("C2", "C4")), ("H5", "C5", "sp2", ("C4", "C6")),
          ("H6", "C6", "sp2", ("C5", "N1"))),
}
BOND_H = {"ch": 1.09, "ch2": 1.09, "sp2": 1.08, "nh": 1.01, "nh2": 1.01, "oh": 0.96, "ch3": 1.09}
HO2_TORSION = 180.0  # C3'-C2'-O2'-HO2' (degrees), the hydroxyl hydrogen pointing away from O3'
METHYL_TORSIONS = {"H71": 180.0, "H72": 60.0, "H73": -60.0}  # C4-C5-C7-H (degrees): staggered thymine methyl
P_OP3 = 1.48  # Å, P-OP3 of a 5'-phosphate (along the bond to the missing previous O3')
# G-U wobble in the Watson-Crick helix frame (MDATK-BUG-132).  0.1.4.1 turned both bases in their plane about C1' only
# (G -11.8, U 8.7 degrees), which turned the U against its own sugar: O4'-C1'-N1 100.4 degrees (crystal 106-109),
# C6-O5' 2.87 Å and H6-O5' 1.84 Å wherever the pair is.  Now each wobble nucleotide gets three turns (degrees),
# fitted to the 6 G·U pairs of the 13 crystal structures of the A-RNA unit (MDBridge's tools/derive_arna_unit.py,
# fit_wobble, MDATK 0.1.3's fit ported): in its plane about C1' (axis: the base normal N->C4 x N->C8 / N->C2 x
# N->C6), about the glycosidic bond (axis C1'->N9 / N1) and, the whole nucleotide, about its P-P line (axis: its P
# to the next residue's P), which keeps both O3'-P links.  Result (tests/test_bugreport3_builder.py): G O6-U N3
# 2.78 Å (crystal 2.80 ± 0.08), G N1-U O2 2.89 Å (2.88 ± 0.08), U C6-O5' 3.05 Å (crystal 3.14-3.31), H6-O5' 2.02 Å,
# U O4'-C1'-N1 104.5 degrees, and no close contact beside any neighbour, at either end, with or without a
# 5'-phosphate.
WOBBLE_TURNS = {"G": (-9.3, -7.8, -1.7), "U": (4.4, -0.1, 2.3)}
WOBBLE_TURN = {b: t[0] for b, t in WOBBLE_TURNS.items()}  # the in-plane parts (as named before)
GLYCOSIDIC = {"A": ("N9", "C4", "C8"), "G": ("N9", "C4", "C8"), "C": ("N1", "C2", "C6"),
              "U": ("N1", "C2", "C6"), "T": ("N1", "C2", "C6")}
COMPLEMENT = {"A": "U", "U": "A", "G": "C", "C": "G"}
WATSON_CRICK_PAIRS = frozenset({"AU", "UA", "GC", "CG"})
WOBBLE_PAIRS = frozenset({"GU", "UG"})
CLASH = 2.5  # Å, closest allowed heavy-atom distance between the bases of a mismatched pair

# Arnott B-DNA monomer unit in cylindrical coordinates (name, r Å, phi degrees, z Å), copied from the $ABDNA
# block ("ARNOTT BDNA MONOMER UNIT") of AmberTools dat/leap/parm/nucgen.dat; names in PDB v3 form (OA/OB ->
# OP1/OP2: the same chiral volume at P as $ARNA, -2.42 against -2.46; O1' -> O4').  The table's two
# placeholder H rows at P and its base hydrogens are not used (see _hydrogens); thymine in the PDB atom order.
_DNA_BACKBONE = (("P", 8.91, 95.2, 2.08), ("OP1", 10.20, 91.1, 1.86), ("OP2", 8.82, 103.3, 1.29),
                 ("O5'", 7.73, 88.0, 1.83), ("C5'", 7.70, 79.8, 2.77), ("C4'", 7.59, 69.9, 2.04),
                 ("O4'", 6.22, 66.0, 1.83), ("C3'", 8.20, 69.9, 0.64), ("O3'", 8.75, 61.4, 0.25),
                 ("C2'", 7.04, 73.2, -0.24), ("C1'", 5.86, 67.4, 0.47))
_DNA_BASES = {
    "A": (("N9", 4.63, 76.6, 0.42), ("C8", 4.84, 93.0, 0.50), ("N7", 3.95, 105.4, 0.43),
          ("C5", 2.74, 94.0, 0.28), ("C6", 1.41, 107.2, 0.15), ("N6", 1.83, 154.0, 0.14),
          ("N1", 0.86, 40.1, 0.03), ("C2", 2.17, 30.6, 0.04), ("N3", 3.24, 47.0, 0.16),
          ("C4", 3.33, 70.5, 0.28)),
    "G": (("N9", 4.63, 76.6, 0.42), ("C8", 4.82, 93.2, 0.50), ("N7", 3.92, 105.7, 0.42),
          ("C5", 2.70, 94.0, 0.28), ("C6", 1.39, 109.3, 0.15), ("O6", 1.71, 154.6, 0.13),
          ("N1", 0.92, 37.9, 0.03), ("C2", 2.28, 28.7, 0.03), ("N2", 3.01, 4.2, -0.10),
          ("N3", 3.29, 46.7, 0.16), ("C4", 3.33, 70.3, 0.28)),
    "C": (("N1", 4.63, 76.6, 0.42), ("C2", 3.40, 67.4, 0.27), ("O2", 3.69, 47.9, 0.18),
          ("N3", 2.31, 83.9, 0.22), ("C4", 2.94, 110.0, 0.32), ("N4", 2.76, 136.6, 0.27),
          ("C5", 4.35, 107.0, 0.47), ("C6", 4.99, 92.2, 0.52)),
    "T": (("N1", 4.63, 76.6, 0.42), ("C2", 3.42, 67.3, 0.27), ("O2", 3.64, 47.8, 0.18),
          ("N3", 2.36, 85.2, 0.23), ("C4", 2.98, 111.9, 0.32), ("O4", 2.82, 136.3, 0.27),
          ("C5", 4.38, 106.9, 0.47), ("C7", 5.40, 119.8, 0.58), ("C6", 5.01, 92.3, 0.52)),
}
DNA_BACKBONE_NAMES = tuple(n for n, *_ in _DNA_BACKBONE)
DNA_BASE_NAMES = {b: tuple(n for n, *_ in atoms) for b, atoms in _DNA_BASES.items()}
# The phosphate (P, OP1, OP2) of the B-DNA monomer is turned by this many degrees about the line O3'(i-1)-O5'(i), a
# crankshaft (see _dna_phosphate): O3'-P, P-O5', the angle O3'-P-O5' and the PO2 group stay as published, only
# C3'-O3'-P, P-O5'-C5' and epsilon, zeta, alpha, beta change.  As published (epsilon 155, zeta -95) OP2 is 2.69 Å
# from C2' of the previous nucleotide (and 1.91 Å from its H2'', cis to O3'), a heavy-atom clash of the model check.
# 6 is the smallest whole turn that keeps every heavy-atom contact of the phosphate 0.05 Å outside the clash
# distance (C2'-OP2 2.88 Å), with C3'-O3'-P 123.2 and P-O5'-C5' 115.9 degrees (published 119.4 / 118.8; Parkinson
# et al. 1996: 119.7 +- 1.2 and 120.9 +- 1.6, so 2.9 and 3.1 standard deviations).  Clearing H2''-OP2 for the
# hydrogen check as well (2.24 Å) would take 10, which makes both angles validation outliers (5.1 and 4.4
# standard deviations, beyond the usual 4); the hydrogen check lists H2''-OP2 (2.11 Å) with the fiber model's
# other hydrogen contacts instead
DNA_PHOSPHATE_TURN = 6.0
# hydrogens of a 2'-deoxynucleotide: the C2' methylene instead of H2' / O2' / HO2' (H2'' is the hydrogen cis to O3'
# and to H1', about 2.3 Å from H1' in every pucker, H2' the one trans to O3': a positive volume C2'(C1', C3', H2')
# in a D sugar, the pro-S hydrogen.  So IUPAC and NMR practice, Amber's DNA libraries (DNA.OL15, OL21, OL24) and
# the wwPDB CCD name them, in the model coordinates of DA DC DG DT and in the L-DNA components 0DA 0DC 0DG 0DT;
# only the CCD's ideal coordinates of DA / DC / DG and the CCP4 dictionaries DA / DT put H2' cis to O3'),
# thymine's imino H3, H6 and methyl
_DNA_H_RULES = {
    "sugar": (("H5'", "C5'", "ch2", ("O5'", "C4'")), ("H5''", "C5'", "ch2", ("O5'", "C4'")),
              ("H4'", "C4'", "ch", ("C5'", "O4'", "C3'")), ("H3'", "C3'", "ch", ("C4'", "O3'", "C2'")),
              ("H2'", "C2'", "ch2", ("C1'", "C3'")), ("H2''", "C2'", "ch2", ("C1'", "C3'")),
              ("H1'", "C1'", "ch", ("O4'", "C2'", "N"))),
    "A": _H_RULES["A"], "G": _H_RULES["G"], "C": _H_RULES["C"],
    "T": (("H3", "N3", "nh", ("C2", "C4")), ("H71", "C7", "ch3", ("C5", "C4")), ("H72", "C7", "ch3", ("C5", "C4")),
          ("H73", "C7", "ch3", ("C5", "C4")), ("H6", "C6", "sp2", ("C5", "N1"))),
}
# G-T wobble on the B-DNA template: the least squares of WOBBLE_TURN (G O6-T N3 and G N1-T O2 to 2.85 Å, in-plane
# turns about C1').  On its own it gives G -13.5, T 11.5 (2.82 / 3.06 Å), which turns the T onto its own sugar
# (chi -98: C6-O5' 2.60 Å) and onto C2' of its 5' neighbour (C7 2.67 Å), clashes of a model check.  So the fit
# also keeps the heavy atoms of both bases 0.05 Å outside the model check's clash distance (van der Waals contact
# - 0.4 Å) from their own sugar-phosphate, the neighbours on both strands and the partner backbone, phosphates as
# built (DNA_PHOSPHATE_TURN; the A-form's WOBBLE_TURN is fitted the same way): G O6-T N3 2.73 Å, G N1-T O2
# 3.14 Å, at most 0.29 Å off
DNA_WOBBLE_TURN = {"G": -10.1, "T": 3.5}
DNA_COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}
DNA_WATSON_CRICK_PAIRS = frozenset({"AT", "TA", "GC", "CG"})
DNA_WOBBLE_PAIRS = frozenset({"GT", "TG"})


def _cartesian(r: float, phi: float, z: float) -> np.ndarray:
    p = math.radians(phi)
    return np.array([r * math.cos(p), r * math.sin(p), z])


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def _place(a: np.ndarray, b: np.ndarray, c: np.ndarray, bond: float, angle: float, torsion: float
           ) -> np.ndarray:
    """Atom d bonded to c with angle b-c-d and torsion a-b-c-d (degrees)."""
    bc = _unit(c - b)
    n = _unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    th, ph = math.radians(angle), math.radians(torsion)
    d2 = np.array([-bond * math.cos(th), bond * math.sin(th) * math.cos(ph), bond * math.sin(th) * math.sin(ph)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def _turn_matrix(axis: np.ndarray, degrees: float) -> np.ndarray:
    k = _unit(axis)
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    t = math.radians(degrees)
    return np.eye(3) + math.sin(t) * kx + (1 - math.cos(t)) * (kx @ kx)


def _hydrogens(heavy: Dict[str, np.ndarray], base: str, na: str = "rna") -> Dict[str, np.ndarray]:
    """Hydrogens of a D-nucleotide from ideal geometry (sp3 C-H along the negative sum of the bond
    vectors, sp2 C-H / N-H on the external bisector, amino H parallel to the opposite ring bond, the two
    hydrogens of a methylene on the tetrahedral positions, a methyl staggered); ``na`` 'dna': of a
    2'-deoxynucleotide (``_DNA_H_RULES``)."""
    out: Dict[str, np.ndarray] = {}
    glyco = GLYCOSIDIC[base][0]
    rules = _DNA_H_RULES if na == "dna" else _H_RULES
    for name, parent, rule, refs in rules["sugar"] + rules[base]:
        c = heavy[parent]
        refs = [glyco if r == "N" else r for r in refs]
        d = BOND_H[rule]
        if rule in ("ch", "sp2", "nh"):
            out[name] = c - d * _unit(sum(_unit(heavy[r] - c) for r in refs))
        elif rule == "nh2":  # parallel to the ring bond refs[1] -> refs[0]: cis to the other ring neighbour
            x, other = heavy[refs[0]], heavy[refs[1]]
            out[name] = c + d * _unit(x - other)
        elif rule == "oh":
            out[name] = _place(heavy[refs[1]], heavy[refs[0]], c, d, 109.5, HO2_TORSION)
        elif rule == "ch3":  # C4-C5-C7-H of the thymine methyl
            out[name] = _place(heavy[refs[1]], heavy[refs[0]], c, d, 109.5, METHYL_TORSIONS[name])
        elif rule == "ch2" and name not in out:
            # both hydrogens of the methylene at once: this rule's name and the other ch2 rule of the parent
            twin = next(h for h, p, r, _x in rules["sugar"] + rules[base] if r == "ch2" and p == parent and h != name)
            u1, u2 = _unit(heavy[refs[0]] - c), _unit(heavy[refs[1]] - c)
            bis, perp = -_unit(u1 + u2), _unit(np.cross(u1, u2))
            half = math.radians(109.5 / 2)
            h1 = c + d * (math.cos(half) * bis + math.sin(half) * perp)
            h2 = c + d * (math.cos(half) * bis - math.sin(half) * perp)
            # PDB v3 names of a D sugar: the first name of the pair gives a positive volume parent(refs, H):
            # H5' of C5'(O5', C4', H5'), H2' of C2'(C1', C3', H2') (2'-deoxyribose: trans to O3', H2'' cis)
            if pdbtools.chiral_volume(c, heavy[refs[0]], heavy[refs[1]], h1) < 0:
                h1, h2 = h2, h1
            out[name], out[twin] = h1, h2
    return out


@lru_cache(maxsize=None)
def _dna_phosphate() -> Tuple[Tuple[str, Tuple[float, float, float]], ...]:
    """P, OP1 and OP2 of the B-DNA monomer (helix frame, cached) turned by ``DNA_PHOSPHATE_TURN`` about the line
    from O3' of the previous nucleotide (the monomer one step back on the screw, where the builder puts it) to
    O5': both ends of the axis stay where they are, so the bridge bonds, the O3'-P-O5' angle and the PO2 group
    keep the published geometry and a 5'-phosphate's OP3 still points at the previous O3'.  The table itself
    stays as published; a positive turn moves OP2 away from the previous C2'."""
    xyz = {n: _cartesian(r, p, z) for n, r, p, z in _DNA_BACKBONE}
    o3 = _screw(xyz["O3'"], -1, DNA_TWIST, DNA_RISE)
    turn = _turn_matrix(xyz["O5'"] - o3, DNA_PHOSPHATE_TURN)
    return tuple((n, tuple((xyz[n] - o3) @ turn.T + o3)) for n in ("P", "OP1", "OP2"))


@lru_cache(maxsize=None)
def _template(base: str, na: str = "rna") -> Tuple[Tuple[str, Tuple[float, float, float]], ...]:
    """The monomer of ``base`` in the helix frame: heavy atoms, then hydrogens (cached, read-only); RNA the
    Watson-Crick A-RNA unit (``_WC_BACKBONE``), DNA with the turned phosphate of :func:`_dna_phosphate`."""
    if na == "dna":
        heavy = {n: _cartesian(r, p, z) for n, r, p, z in _DNA_BACKBONE + _DNA_BASES[base]}
        heavy.update((n, np.array(x)) for n, x in _dna_phosphate())
    else:  # the crystal-derived backbone and the Arnott base (with C1') moved onto it
        turn, shift = _turn_matrix(np.array(_WC_BASE_TURN[0]), _WC_BASE_TURN[1]), np.array(_WC_BASE_SHIFT)
        arnott = {n: _cartesian(r, p, z) @ turn.T + shift for n, r, p, z in _BACKBONE[-1:] + _BASES[base]}
        backbone = {n: _cartesian(r, p, z) for n, r, p, z in _WC_BACKBONE}
        heavy = {n: backbone[n] if n in backbone else arnott[n] for n in BACKBONE_NAMES + BASE_NAMES[base]}
    hyd = _hydrogens(heavy, base, na)
    return tuple((n, tuple(x)) for n, x in list(heavy.items()) + list(hyd.items()))


def template(base: str, hydrogens: bool = True, na: str = "rna") -> Dict[str, np.ndarray]:
    """Atom name -> coordinates of the A-form monomer (helix frame, D sugar, strand 1, level 0); ``na``
    'dna': of the B-DNA monomer (bases A, C, G, T; the phosphate turned by ``DNA_PHOSPHATE_TURN``)."""
    base = base.upper()
    if check_na(na) == "dna":
        if base not in _DNA_BASES:
            raise BuildError(f"no DNA template for base {base!r} (A, C, G, T)")
        return {n: np.array(x) for n, x in _template(base, "dna") if hydrogens or not n.startswith("H")}
    if base not in _BASES:
        raise BuildError(f"no template for base {base!r} (A, C, G, U)")
    return {n: np.array(x) for n, x in _template(base) if hydrogens or not n.startswith("H")}


def _dna_link_geometry() -> Tuple[float, float, float]:
    """C2'(i)-OP2(i+1) (Å), C3'-O3'-P and P-O5'-C5' (degrees) of the B-DNA helix as built, for its notes."""
    t = template("A", hydrogens=False, na="dna")
    prev = {n: _screw(t[n], -1, DNA_TWIST, DNA_RISE) for n in ("C2'", "C3'", "O3'")}
    return (float(np.linalg.norm(t["OP2"] - prev["C2'"])), float(_angle(prev["C3'"], prev["O3'"], t["P"])),
            float(_angle(t["P"], t["O5'"], t["C5'"])))


def _base_atoms(base: str, hydrogens: bool, na: str = "rna") -> List[str]:
    names = list((DNA_BASE_NAMES if na == "dna" else BASE_NAMES)[base])
    if hydrogens:
        names += [h for h, *_ in (_DNA_H_RULES if na == "dna" else _H_RULES)[base]]
    return names


def _base_normal(coords: Dict[str, np.ndarray], base: str) -> np.ndarray:
    n, a, b = GLYCOSIDIC[base]
    return _unit(np.cross(coords[a] - coords[n], coords[b] - coords[n]))


def _turn_base(coords: Dict[str, np.ndarray], base: str, degrees: float, hydrogens: bool, na: str = "rna") -> None:
    """Turn the base (in place) in its plane about C1'."""
    if not degrees:
        return
    r = _turn_matrix(_base_normal(coords, base), degrees)
    c1 = coords["C1'"]
    for name in _base_atoms(base, hydrogens, na):
        if name in coords:
            coords[name] = (coords[name] - c1) @ r.T + c1


def _wobble_turns(coords: Dict[str, np.ndarray], base: str, hydrogens: bool,
                  screw: Tuple[float, float] = (TWIST, RISE)) -> None:
    """The three turns of a G·U wobble nucleotide (``WOBBLE_TURNS``), in place, in the helix frame of level 0."""
    in_plane, glycosidic, whole = WOBBLE_TURNS[base]
    _turn_base(coords, base, in_plane, hydrogens)
    c1 = coords["C1'"]
    r = _turn_matrix(coords[GLYCOSIDIC[base][0]] - c1, glycosidic)
    for name in _base_atoms(base, hydrogens):
        if name in coords:
            coords[name] = (coords[name] - c1) @ r.T + c1
    p = coords["P"]
    r = _turn_matrix(_screw(p, 1, *screw) - p, whole)
    for name in list(coords):
        coords[name] = (coords[name] - p) @ r.T + p


def _screw(xyz: np.ndarray, level: float, twist: float = TWIST, rise: float = RISE) -> np.ndarray:
    """Residue ``level`` of the helix: turned by -twist * level degrees about z, moved by -rise * level."""
    t = math.radians(-twist * level)
    rot = np.array([[math.cos(t), -math.sin(t), 0.0], [math.sin(t), math.cos(t), 0.0], [0.0, 0.0, 1.0]])
    return np.asarray(xyz) @ rot.T + np.array([0.0, 0.0, -rise * level])


def _dyad(xyz: np.ndarray) -> np.ndarray:
    return np.asarray(xyz) * np.array([1.0, -1.0, -1.0])


# --- sequences ----------------------------------------------------------------------------------------

def check_na(na: Optional[str]) -> str:
    """Normalised nucleic acid (``NUCLEIC_ACIDS``; None / '' -> 'rna'); raises :class:`BuildError` otherwise."""
    value = (na or "rna").strip().lower()
    if value not in NUCLEIC_ACIDS:
        raise BuildError(f"unknown nucleic acid {na!r} (choose from {', '.join(NUCLEIC_ACIDS)})")
    return value


def _dna_only(pairing: str, motif: Optional[str]) -> str:
    """The error for a DNA build with another pairing or a triplex (B-DNA: Watson-Crick duplexes only)."""
    what = "triplexes are" if motif and pairing == "wc" else f"the {pairing} pairing is"
    return f"DNA is built as a Watson-Crick B-form duplex or a single strand: {what} built for RNA only"


# Forms RNA is not known to adopt: the RNA builds of these pairings / triplex motifs are refused (MDATK-BUG-108).
# Their tables and helix fits stay (they may come back for DNA), but no public entry point reaches them.
RNA_UNKNOWN_PAIRINGS = {
    "reverse-wc": "parallel reverse Watson-Crick (trans WC/WC) duplexes (Pallan et al. 2007; Habibian et al. "
                  "2018)",
    "reverse-hoogsteen": "the antiparallel reverse-Hoogsteen (trans WC/Hoogsteen) duplex (no RNA structure of "
                         "one is known)",
}
RNA_UNKNOWN_TRIPLEXES = {
    "reverse-hoogsteen": "the purine-motif (reverse-Hoogsteen) triplex, which forms only when all three strands "
                         "are DNA (Semerad & Maher 1994)",
}


def rna_unknown(pairing: Optional[str] = "wc", triplex: Optional[str] = None) -> Optional[str]:
    """Why an RNA helix of ``pairing`` / ``triplex`` is not built (a form RNA is not known to adopt), or None
    when it is built.  The message names the pairing or triplex: "RNA is not known to form ...: the reverse-wc
    pairing is not built"."""
    pairing, motif = check_pairing(pairing), check_triplex(triplex)
    if motif in RNA_UNKNOWN_TRIPLEXES:
        return f"RNA is not known to form {RNA_UNKNOWN_TRIPLEXES[motif]}: the {motif} triplex is not built"
    if pairing in RNA_UNKNOWN_PAIRINGS:
        return f"RNA is not known to form {RNA_UNKNOWN_PAIRINGS[pairing]}: the {pairing} pairing is not built"
    return None


def _positions(items: Sequence[str], limit: int = 8) -> str:
    return ", ".join(items[:limit]) + (" ..." if len(items) > limit else "")


def _level_refusal(seq: str, other: Optional[str], third: str, pairing: str, motif: Optional[str]) -> Optional[str]:
    """Why the levels of an RNA build cannot be built, or None: hh pairs are A·A only (the parallel poly(rA)
    duplex of PDB 4JRD; MDATK-BUG-112); the hoogsteen duplex and the hoogsteen (pyrimidine-motif) triplex pair
    with the Hoogsteen edge of the strand-1 base, which only a purine has (MDATK-BUG-113)."""
    if other is None:
        return None
    if pairing == "hh":  # parallel: level k pairs seq[k] with other[k]
        bad = [f"strand {s} position {k + 1} is {b}" for k in range(len(seq))
               for s, b in ((1, seq[k]), (2, other[k])) if b != "A"]
        if bad:
            return ("hh (trans Hoogsteen/Hoogsteen) pairs are built for A·A only (the parallel poly(rA) duplex of "
                    "PDB 4JRD; other bases have no H-bond in its frame and open the helix): " + _positions(bad))
    hoog = pairing == "hoogsteen" or (pairing == "wc" and motif == "hoogsteen")
    if hoog:
        bad = [f"strand 1 position {k + 1} is {b}" for k, b in enumerate(seq) if b not in "AG"]
        if bad:
            what = ("a hoogsteen pair uses" if pairing == "hoogsteen"
                    else "the hoogsteen (pyrimidine-motif) triplex pairs its third strand with")
            return (f"{what} the Hoogsteen edge of the strand-1 base, which only a purine (A, G) has: strand 1 "
                    "must be the purine strand (a pyrimidine there has no H-bond and distorts the helix): "
                    + _positions(bad))
    return None


def _refused(seq: str, other: Optional[str], third: str, pairing: str, motif: Optional[str],
             na: str = "rna") -> Optional[str]:
    """The one gate of the public entry points (:func:`build_helix`, :func:`check_helix`): why this RNA build is
    refused (:func:`rna_unknown`, :func:`_level_refusal`), or None.  The code of the refused forms stays
    (tests of their geometry replace this function)."""
    if na == "dna":
        return None
    return rna_unknown(pairing, motif) or _level_refusal(seq, other, third, pairing, motif)


def parse_sequence(text: str, what: str = "sequence", na: str = "rna") -> Tuple[str, List[str]]:
    """Clean an RNA sequence: whitespace, '5'-'/'-3'' and '-' are ignored, T is read as U (``na`` 'dna': a
    DNA sequence, U read as T).

    Returns the sequence and notes; raises :class:`BuildError` for anything else."""
    dna = check_na(na) == "dna"
    raw = (text or "").strip()
    seq = re.sub(r"^5'?-?|-?3'?$", "", raw.upper().replace("’", "'")) if raw else ""
    seq = re.sub(r"[\s\-]", "", seq)
    notes = []
    if dna and "U" in seq:
        seq = seq.replace("U", "T")
        notes.append(f"{what}: U read as T (DNA)")
    elif not dna and "T" in seq:
        seq = seq.replace("T", "U")
        notes.append(f"{what}: T read as U (RNA)")
    bad = sorted(set(seq) - set("ACGT" if dna else "ACGU"))
    if bad:
        raise BuildError(f"{what}: invalid letter(s) {', '.join(bad)} "
                         + ("(DNA: A, C, G, T)" if dna else "(RNA: A, C, G, U)"))
    if not seq:
        raise BuildError(f"{what} is empty")
    return seq, notes


def _hand_marks(sequence: str, partner: Optional[str]):
    """The hand marks of strand 1 and of an explicit partner strand (None for 'auto' / 'none'):
    :func:`mdatk.handswap.parse_marks`."""
    from . import handswap

    marks1 = handswap.parse_marks(sequence)
    mode = "auto" if partner is None else partner.strip()
    marks2 = handswap.parse_marks(mode, "partner") if mode and mode.lower() not in ("auto", "none") else None
    return marks1, marks2


def marked_hands(sequence: str, partner: Optional[str] = "auto") -> set:
    """The hands named by the marks of ``sequence`` and an explicit ``partner`` ({'L'} for ``GCG(L)TGCG``; empty
    for plain sequences and for marks that do not parse, which the build reports)."""
    try:
        marks1, marks2 = _hand_marks(sequence, partner)
    except BuildError:
        return set()
    return set(marks1.positions.values()) | (set(marks2.positions.values()) if marks2 is not None else set())


def complement(seq: str, na: str = "rna") -> str:
    """Watson-Crick complement, 5'->3' (reverse complement); ``na`` 'dna': the DNA complement."""
    table = DNA_COMPLEMENT if check_na(na) == "dna" else COMPLEMENT
    return "".join(table[b] for b in reversed(seq))


def helix_kind(pairing: Optional[str] = "wc", triplex: Optional[str] = None, na: str = "rna") -> str:
    """Short description of a helix build for titles: 'A-form', 'parallel tHH', 'A-form + hoogsteen triplex';
    DNA: 'B-form' (other pairings of DNA are refused by the build: described as for RNA)."""
    pairing = check_pairing(pairing)
    motif = check_triplex(triplex)
    if check_na(na) == "dna" and pairing == "wc" and not motif:
        return "B-form"
    if motif:
        return f"{motif} triplex"
    if pairing == "wc":
        return "A-form"
    return f"{'parallel' if PARALLEL[pairing] else 'antiparallel'} {PAIRING_LW[pairing]}"


def check_pairing(pairing: Optional[str]) -> str:
    """Normalised pairing name (None / '' -> 'wc'); raises :class:`BuildError` for unknown names."""
    value = (pairing or "wc").strip().lower()
    if value not in PAIRINGS:
        raise BuildError(f"unknown pairing {pairing!r} (choose from {', '.join(PAIRINGS)})")
    return value


def check_triplex(triplex: Optional[str]) -> Optional[str]:
    """Normalised triplex motif (None / '' / 'none' -> None)."""
    value = (triplex or "").strip().lower()
    if value in ("", "none", "no"):
        return None
    if value not in TRIPLEX_MOTIFS:
        raise BuildError(f"unknown triplex motif {triplex!r} (choose from none, {', '.join(TRIPLEX_MOTIFS)})")
    return value


def auto_partner(seq: str, pairing: str = "wc", na: str = "rna") -> str:
    """The partner strand (5'->3') of 'auto' for ``pairing``: the Watson-Crick complement for wc, the
    canonical partners (``AUTO_PARTNER``) running with strand 1 for parallel pairings (DNA: wc only)."""
    if check_na(na) == "dna":
        if pairing != "wc":
            raise BuildError(_dna_only(pairing, None))
        return complement(seq, "dna")
    mapped = "".join(AUTO_PARTNER[pairing][b] for b in seq)
    return mapped if PARALLEL[pairing] else mapped[::-1]


def resolve_partner(sequence: str, partner: str = "auto", pairing: str = "wc", na: str = "rna"
                    ) -> Tuple[str, Optional[str], List[str]]:
    """(sequence, partner sequence 5'->3' or None, notes) for ``partner`` 'auto', 'none' or a sequence;
    ``na`` 'dna': DNA sequences (pairing wc only).  Hand marks (``GCG(L)TGCG``, :mod:`mdatk.handswap`) are
    dropped: the sequences returned are plain."""
    pairing = check_pairing(pairing)
    na = check_na(na)
    if na == "dna" and pairing != "wc":
        raise BuildError(_dna_only(pairing, None))
    marks1, marks2 = _hand_marks(sequence, partner)
    sequence = marks1.text
    if marks2 is not None:
        partner = marks2.text
    seq, notes = parse_sequence(sequence, na=na)
    mode = "auto" if partner is None else partner.strip()
    if not mode:
        raise BuildError("type the partner sequence (5'->3'), or choose the Watson-Crick complement or a "
                         "single strand")
    if mode.lower() == "none":
        return seq, None, notes
    if mode.lower() == "auto":
        if pairing == "wc":
            return seq, complement(seq, na), notes + ["partner strand: Watson-Crick complement"]
        return seq, auto_partner(seq, pairing), notes + [
            f"partner strand: {PAIRING_LW[pairing]} partners of strand 1 ("
            + ", ".join(f"{a}·{b}" for a, b in AUTO_PARTNER[pairing].items()) + "), "
            + ("parallel" if PARALLEL[pairing] else "antiparallel")]
    other, more = parse_sequence(mode, "partner", na=na)
    notes += more
    if len(other) != len(seq):
        raise BuildError(f"the partner has {len(other)} nucleotides but the sequence has {len(seq)}; "
                         "an explicit partner must have the same length (5'->3')")
    return seq, other, notes


def pair_types(seq: str, partner: str, na: str = "rna") -> List[str]:
    """'wc', 'wobble' or 'mismatch' for the pairs (seq[i], partner[n-1-i]); ``na`` 'dna': A·T, G·C and the
    G·T wobble."""
    wc, wobble = ((DNA_WATSON_CRICK_PAIRS, DNA_WOBBLE_PAIRS) if check_na(na) == "dna"
                  else (WATSON_CRICK_PAIRS, WOBBLE_PAIRS))
    out = []
    for a, b in zip(seq, reversed(partner)):
        pair = a + b
        out.append("wc" if pair in wc else "wobble" if pair in wobble else "mismatch")
    return out


def _canonical(rule: str, a: str, b: str) -> bool:
    """Is ``a`` (strand 1 / the duplex purine) · ``b`` a canonical pair of ``rule``?  The Hoogsteen rules
    need the purine (its Hoogsteen edge) on strand 1."""
    return (rule, a, b) in _PAIR_HBONDS and (rule not in ("hoogsteen", "reverse-hoogsteen") or a in "AG")


def pairing_kinds(seq: str, other: str, pairing: str = "wc", na: str = "rna") -> List[Tuple[str, str, str]]:
    """(strand-1 base, partner base, kind) per level.  wc: kinds of :func:`pair_types`; other pairings:
    'canonical' or 'mismatch' (for the Hoogsteen pairings every strand-1 pyrimidine: the pairs use the
    Hoogsteen edge of a strand-1 purine).  Parallel pairings pair seq[i] with partner[i], antiparallel
    ones with partner[n-1-i].  ``na`` 'dna': wc only."""
    pairing = check_pairing(pairing)
    if check_na(na) == "dna" and pairing != "wc":
        raise BuildError(_dna_only(pairing, None))
    n = len(seq)
    partners = other if PARALLEL[pairing] else other[::-1]
    if pairing == "wc":
        return [(a, b, k) for a, b, k in zip(seq, partners, pair_types(seq, other, na))]
    out = [(a, b, "canonical" if _canonical(pairing, a, b) else "mismatch") for a, b in zip(seq, partners)]
    assert len(out) == n
    return out


def resolve_third(seq: str, third: str = "auto", motif: str = "hoogsteen") -> Tuple[str, List[str]]:
    """Third-strand sequence (5'->3') of a triplex and notes; 'auto' gives the canonical motif base for
    each strand-1 purine (``AUTO_THIRD``)."""
    mode = (third or "auto").strip()
    parallel = motif == "hoogsteen"
    if mode.lower() == "auto":
        mapped = "".join(AUTO_THIRD[motif][b] for b in seq)
        return (mapped if parallel else mapped[::-1]), [
            "third strand: " + ("U·A, C+·G" if parallel else "A·A, G·G") + " on the strand-1 purines, "
            + ("parallel" if parallel else "antiparallel") + " to strand 1"]
    other, notes = parse_sequence(mode, "third strand")
    if len(other) != len(seq):
        raise BuildError(f"the third strand has {len(other)} nucleotides but the sequence has {len(seq)}; "
                         "it must have the same length (5'->3')")
    return other, notes


def triplex_kinds(seq: str, third: str, motif: str) -> List[Tuple[str, str, str]]:
    """(strand-1 base, third-strand base, 'canonical' | 'mismatch') per level."""
    partners = third if motif == "hoogsteen" else third[::-1]
    return [(a, b, "canonical" if _canonical(motif, a, b) else "mismatch") for a, b in zip(seq, partners)]


def _pairing_messages(seq: str, other: str, pairing: str) -> List[Tuple[str, str]]:
    kinds = pairing_kinds(seq, other, pairing)
    lw = PAIRING_LW[pairing]
    out = [("info", f"{PAIRING_LABELS[pairing]}: {len(seq)} pairs, "
                    f"{sum(k != 'mismatch' for *_x, k in kinds)} canonical {lw}, "
                    f"{sum(k == 'mismatch' for *_x, k in kinds)} mismatched")]
    mism = [f"{i + 1}:{a}·{b}" for i, (a, b, k) in enumerate(kinds) if k == "mismatch"]
    if mism:
        out.append(("warning", f"mismatched pairs (no {lw} pair) start from the reference "
                               f"{'·'.join(REFERENCE_PAIR[pairing])} pair, are moved off the bases they would hit "
                               "and are reported: " + ", ".join(mism[:8])
                    + (" ..." if len(mism) > 8 else "")))
    pyr = [f"{i + 1}:{a}·{b}" for i, (a, b, k) in enumerate(kinds) if a in "CU"]
    if pairing in ("hoogsteen", "reverse-hoogsteen") and pyr:
        out.append(("warning", "strand 1 must be the purine strand: a Hoogsteen pair needs the Hoogsteen edge of a "
                               "strand-1 purine, so these pairs are built as mismatches: " + ", ".join(pyr[:8])
                    + (" ..." if len(pyr) > 8 else "")))
    if any(a + b in ("GC", "CG") for a, b, k in kinds if k != "mismatch" and pairing == "hoogsteen"):
        out.append(("info", _PLUS_NOTE.format("G·C+ Hoogsteen pairs need N3-protonated cytosine (C+)")))
    return out


_PLUS_NOTE = ("{}: with hydrogens (D) written as CH, the CCD's N3-protonated cytidine (which the Amber RNA "
              "libraries do not have); without hydrogens, or L, as plain C (protonate or restrain for the simulation)")


def protonated_cytosines(sequence: str, partner: str = "auto", pairing: str = "wc", triplex: Optional[str] = None,
                         third: str = "auto", chirality: str = "D", hydrogens: bool = False, na: str = "rna") -> int:
    """How many N3-protonated cytidines (CH) :func:`build_helix` writes for these settings: the cytosines of the
    canonical G·C+ Hoogsteen pairs (hoogsteen duplex) and C+·G-C triples (hoogsteen triplex) of a D-RNA model
    with hydrogens; 0 for every other build, and for settings the build refuses."""
    try:
        if not hydrogens or (chirality or "D").strip().upper() != "D" or check_na(na) == "dna":
            return 0
        pairing, motif = check_pairing(pairing), check_triplex(triplex)
        seq, other, _notes = resolve_partner(sequence, partner, pairing)
        if other is None or (motif and pairing != "wc"):
            return 0
        third_seq = resolve_third(seq, third, motif)[0] if motif else ""
        if _refused(seq, other, third_seq, pairing, motif):
            return 0
    except BuildError:
        return 0
    if pairing == "hoogsteen":
        return sum(1 for a, b, k in pairing_kinds(seq, other, pairing) if (a, b, k) == ("G", "C", "canonical"))
    if motif == "hoogsteen":
        return sum(1 for a, b, k in triplex_kinds(seq, third_seq, motif) if (a, b, k) == ("G", "C", "canonical"))
    return 0


def check_helix(sequence: str, partner: str = "auto", pairing: str = "wc", triplex: Optional[str] = None,
                third: str = "auto", na: str = "rna", chirality: Optional[str] = None) -> List[Tuple[str, str]]:
    """Sequence-level messages [(level, text)] (levels 'error', 'warning', 'info'); ``na`` 'dna': a B-form
    DNA helix (Watson-Crick duplex or single strand).  Hand marks (``GCG(L)TGCG``, :mod:`mdatk.handswap`) are
    checked against ``chirality`` when it is given."""
    from . import handswap

    hand_notes: List[str] = []
    try:
        marks1, marks2 = _hand_marks(sequence, partner)
        sequence = marks1.text
        if marks2 is not None:
            partner = marks2.text
        if (marks1.positions or (marks2 is not None and marks2.positions)) and (
                check_pairing(pairing) != "wc" or check_triplex(triplex)):
            raise BuildError("nucleotides of the other hand are built in Watson-Crick duplexes and single strands "
                             "only")
        pairing = check_pairing(pairing)
        motif = check_triplex(triplex)
        dna = check_na(na) == "dna"
        if dna and (pairing != "wc" or motif):
            raise BuildError(_dna_only(pairing, motif))
        seq, other, notes = resolve_partner(sequence, partner, pairing, na=na)
        if other is None and (pairing != "wc" or motif):
            raise BuildError("a single strand has no pairing: choose a partner strand (or pairing wc)"
                             if not motif else "a triplex needs the Watson-Crick duplex: choose a partner strand")
        if motif and pairing != "wc":
            raise BuildError("a triplex is built on the Watson-Crick duplex: choose pairing wc")
        third_seq, third_notes = resolve_third(seq, third, motif) if motif else ("", [])
        refused = _refused(seq, other, third_seq, pairing, motif, "dna" if dna else "rna")
        if refused:
            raise BuildError(refused)
        hand = (chirality or "D").strip().upper()
        hand_notes += handswap.check_marks(marks1, hand, len(seq)) if chirality else []
        if marks2 is not None and chirality:
            hand_notes += handswap.check_marks(marks2, hand, len(seq), "partner")
        if not chirality and (marks1.positions or (marks2 is not None and marks2.positions)):
            hand_notes.append("nucleotide(s) of the other hand marked: the mirrored monomer on the base, its "
                              "phosphodiesters fitted closed and the backbone around it relaxed (a starting model: "
                              "minimise before production)")
    except BuildError as exc:
        return [("error", str(exc))]
    out = [("info", n) for n in notes + hand_notes]
    if other is None:
        out.append(("info", f"single strand of {len(seq)} nucleotides in the {'B' if dna else 'A'}-form helix "
                            "geometry"))
        return out
    if pairing != "wc":
        out += _pairing_messages(seq, other, pairing)
        if (partner or "auto").strip().lower() not in ("auto", "none") and other == auto_partner(seq, pairing):
            out.append(("info", f"the explicit partner is the {PAIRING_LW[pairing]} partner strand of 'auto'"))
        return out
    if motif:
        out += [("info", n) for n in third_notes]
        kinds = triplex_kinds(seq, third_seq, motif)
        good = sum(k == "canonical" for *_x, k in kinds)
        out.append(("info", f"triplex ({TRIPLEX_LABELS[motif]}): {good} canonical base triple(s), "
                            f"{len(kinds) - good} mismatched"))
        mism = [f"{i + 1}:{b}·{a}" for i, (a, b, k) in enumerate(kinds) if k == "mismatch"]
        if mism:
            out.append(("warning", "third-strand mismatches (no Hoogsteen-edge pair) start from the reference "
                                   "triple, are moved off the bases they would hit and are reported: "
                        + ", ".join(mism[:8]) + (" ..." if len(mism) > 8 else "")))
        if motif == "hoogsteen" and any(a == "G" and b == "C" for a, b, k in kinds if k == "canonical"):
            out.append(("info", _PLUS_NOTE.format("C+·G-C triples need N3-protonated cytosine (C+) in the third "
                                                  "strand")))
    kinds = pair_types(seq, other, na)
    n_wc, n_wob = kinds.count("wc"), kinds.count("wobble")
    mism = [f"{k + 1}:{seq[k]}·{other[len(seq) - 1 - k]}" for k, t in enumerate(kinds) if t == "mismatch"]
    out.append(("info", f"{len(seq)} base pairs: {n_wc} Watson-Crick, {n_wob} G·{'T' if dna else 'U'} wobble, "
                        f"{len(mism)} mismatched"))
    if (partner or "auto").strip().lower() not in ("auto", "none") and other == complement(seq, na):
        out.append(("info", "the explicit partner is the Watson-Crick complement"))
    if mism:
        out.append(("warning", "mismatched pairs keep the Watson-Crick frame (bases may collide; minimise "
                               "or remodel): " + ", ".join(mism[:8]) + (" ..." if len(mism) > 8 else "")))
    return out


# --- ideal helices ------------------------------------------------------------------------------------

def _tail(xyz: Sequence[float], occupancy: float = 1.0, bfactor: float = 0.0) -> str:
    x, y, z = (float(v) for v in xyz)
    if max(abs(x), abs(y), abs(z)) >= 9999.9995 or min(x, y, z) <= -999.9995:
        raise BuildError("coordinates do not fit the PDB columns")
    return f"   {x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{bfactor:6.2f}".ljust(49)


def _element(name: str) -> str:
    return name.lstrip("0123456789")[:1]


def _strand_residue(base: str, level: int, partner: bool, five: bool, three: bool, phosphate5: bool,
                    hydrogens: bool, wobble: bool, na: str = "rna") -> List[Tuple[str, np.ndarray]]:
    """Atoms of one nucleotide in the helix frame (before mirroring); ``na`` 'dna': the B-DNA monomer on the
    B-DNA screw."""
    dna = na == "dna"
    screw = (DNA_TWIST, DNA_RISE) if dna else (TWIST, RISE)
    t = template(base, hydrogens, na)
    if wobble and dna:
        _turn_base(t, base, DNA_WOBBLE_TURN[base], hydrogens, na)
    elif wobble:
        _wobble_turns(t, base, hydrogens, screw)
    extra_first: List[Tuple[str, np.ndarray]] = []
    extra_last: List[Tuple[str, np.ndarray]] = []
    if five:
        if phosphate5:  # OP3 towards the O3' the previous residue would have
            prev_o3 = _screw(t["O3'"], -1, *screw)
            extra_first.append(("OP3", t["P"] + P_OP3 * _unit(prev_o3 - t["P"])))
        else:
            if hydrogens:
                extra_last.append(("HO5'", _place(t["C4'"], t["C5'"], t["O5'"], BOND_H["oh"], 109.5, 180.0)))
            for name in ("P", "OP1", "OP2"):
                del t[name]
    if three and hydrogens:
        extra_last.append(("HO3'", _place(t["C4'"], t["C3'"], t["O3'"], BOND_H["oh"], 109.5, 180.0)))
    names = DNA_BACKBONE_NAMES + DNA_BASE_NAMES[base] if dna else BACKBONE_NAMES + BASE_NAMES[base]
    atoms = extra_first + [(n, t[n]) for n in names if n in t]
    if hydrogens:
        rules = _DNA_H_RULES if dna else _H_RULES
        atoms += [(n, t[n]) for n, *_ in rules["sugar"] + rules[base]]
    atoms += extra_last
    out = []
    for name, xyz in atoms:
        if partner:
            xyz = _dyad(xyz)
        out.append((name, _screw(xyz, level, *screw)))
    return out


def _parse_pair(value, kind=str) -> Tuple:
    if isinstance(value, str):
        parts = [p.strip() for p in value.split(",")]
    elif isinstance(value, (int, float)):
        parts = [value]
    else:
        parts = list(value)
    if len(parts) == 1:
        parts = parts * 2
    if len(parts) != 2:
        raise BuildError(f"expected two values (strand 1, strand 2), got {value!r}")
    try:
        return tuple(kind(p) for p in parts)
    except ValueError:
        raise BuildError(f"cannot read {value!r}") from None


def _parse_ids(value, count: int, kind=str) -> Tuple:
    """Two values as :func:`_parse_pair`, or three for a triplex (a missing third: next free chain id /
    residue 1)."""
    if count == 2:
        return _parse_pair(value, kind)
    parts = [p.strip() for p in value.split(",")] if isinstance(value, str) else (
        [value] if isinstance(value, (int, float)) else list(value))
    if len(parts) == 3:
        try:
            return tuple(kind(p) for p in parts)
        except ValueError:
            raise BuildError(f"cannot read {value!r}") from None
    if len(parts) > 3:
        raise BuildError(f"expected three values (strand 1, 2, 3), got {value!r}")
    two = _parse_pair(parts if len(parts) == 2 else parts[0], kind)
    if kind is str:
        return two + (next(c for c in "CDEFGHIJKLMNOPQRSTUVWXYZ" if c not in two),)
    return two + (kind(1),)


def build_helix(sequence: str, partner: str = "auto", chirality: str = "D", chains=("A", "B"),
                start=(1, 1), scheme: Optional[str] = None, terminals: bool = True,
                hydrogens: bool = False, phosphate5: bool = False, center: bool = True,
                notes: Optional[List[str]] = None, pairing: str = "wc", triplex: Optional[str] = None,
                third: str = "auto", na: str = "rna") -> str:
    """PDB text of an ideal RNA helix: one strand (``partner='none'``), a duplex or a triplex.

    ``partner``: 'auto' (the partners of ``pairing``: the Watson-Crick complement for wc), 'none' or the
    partner sequence 5'->3' (same length; mismatches and G·U wobbles allowed).  ``pairing`` (``PAIRINGS``):
    'wc' (default) the antiparallel A-form duplex (crystal-derived unit); 'hoogsteen' (cis WC/Hoogsteen,
    strand 1 the purine strand: A, G only) and 'hh' (trans Hoogsteen/Hoogsteen A·A as PDB 4JRD: A·A only) are parallel duplexes;
    see :func:`_helix_strands`.  ``triplex`` 'hoogsteen' adds a third strand (``third``: 'auto' or 5'->3') on
    the Hoogsteen edge of the strand-1 purines of the Watson-Crick duplex.  Forms RNA is not known to adopt
    are refused with a :class:`BuildError` (:func:`rna_unknown`: the 'reverse-wc' and 'reverse-hoogsteen'
    pairings, the 'reverse-hoogsteen' triplex), as are hh levels other than A·A and strand-1 pyrimidines of the
    Hoogsteen kinds (:func:`_level_refusal`).  With ``hydrogens`` (D) the cytosines of G·C+ Hoogsteen pairs and
    C+·G-C triples are N3-protonated, CH (the CCD's N3-protonated cytidine, hydrogen HN3).
    Every build with a partner reports base pairs without a base-base H-bond, every build strained O3'-P link
    angles (``LINK_ANGLES``).
    ``chirality`` 'D' (right-handed) or 'L' (the mirror image).
    ``chains`` / ``start``: chain ids and first residue numbers of strand 1 and 2 (and 3: also 'A,B,C' /
    '1,1,1').  ``scheme``: residue names as in :mod:`mdatk.pdbtools` (None: ``DEFAULT_SCHEME``);
    ``terminals``: 5'/3' variants for the schemes that have them (amber, ccd).  ``phosphate5`` keeps a
    5'-phosphate (P, OP1, OP2, OP3) on each strand; by default chains start with a 5'-OH.
    ``hydrogens`` adds all hydrogens; ``center`` puts the helix centre at the origin (axis along z).
    ``notes`` (a list) receives the build notes.
    ``na`` 'dna': an ideal B-form DNA helix (the Arnott B-DNA monomer; G·T wobbles, U read as T) with the
    same options; pairing wc only, no triplex.  Names DA ... / L: 0DA ... (amber: DA5 ..., L: LDA ...).
    """
    from . import handswap

    pairing = check_pairing(pairing)
    motif = check_triplex(triplex)
    na = check_na(na)
    dna = na == "dna"
    if dna and (pairing != "wc" or motif):
        raise BuildError(_dna_only(pairing, motif))
    marks1, marks2 = _hand_marks(sequence, partner)
    seq, other, msgs = resolve_partner(sequence, partner, pairing, na=na)
    chirality = (chirality or "D").strip().upper()
    if chirality not in ("D", "L"):
        raise BuildError(f"chirality must be D or L, got {chirality!r}")
    other_hand = "L" if chirality == "D" else "D"
    sites = [(0, p) for p in sorted(marks1.positions)]  # (strand, position) of the nucleotides of the other hand
    if marks2 is not None:
        sites += [(1, p) for p in sorted(marks2.positions)]
    if sites:
        if pairing != "wc" or motif:
            raise BuildError("nucleotides of the other hand are built in Watson-Crick duplexes and single strands "
                             "only")
        msgs += handswap.check_marks(marks1, chirality, len(seq))
        if marks2 is not None:
            msgs += handswap.check_marks(marks2, chirality, len(seq), "partner")
        if phosphate5 and any(p == 0 for _s, p in sites):
            raise BuildError("a nucleotide of the other hand at a 5' end is built without the 5'-phosphate: turn "
                             "off the 5'-phosphate (or move the mark)")
    if other is None and pairing != "wc":
        raise BuildError("a single strand has no pairing: choose a partner strand (or pairing wc)")
    if motif and (other is None or pairing != "wc"):
        raise BuildError("a triplex is built on the Watson-Crick duplex: choose a partner strand and pairing wc")
    third_seq, third_msgs = resolve_third(seq, third, motif) if motif else ("", [])
    msgs += third_msgs
    refused = _refused(seq, other, third_seq, pairing, motif, na)
    if refused:
        raise BuildError(refused)
    ids = _parse_ids(chains, 3 if motif else 2)
    firsts = _parse_ids(start, 3 if motif else 2, int)
    chain1, chain2, first1, first2 = ids[0], ids[1], firsts[0], firsts[1]
    if any(len(c) > 1 for c in ids):
        raise BuildError("chain ids must be single characters")
    if other is not None and chain1 == chain2:
        raise BuildError("the two strands need different chain ids")
    if motif and ids[2] in (chain1, chain2):
        raise BuildError("the three strands need different chain ids")
    chosen = scheme or None
    scheme = scheme or DEFAULT_SCHEME
    if scheme not in SCHEMES:
        raise BuildError(f"unknown residue name scheme {scheme!r} (choose from {', '.join(SCHEMES)})")
    n = len(seq)
    kinds = pair_types(seq, other, na) if other is not None and pairing == "wc" else ["none"] * n
    # per strand: (chain, first residue number, [(base, atoms)]) 5'->3'
    built: List[Tuple[str, int, List[Tuple[str, List[Tuple[str, np.ndarray]]]]]] = []
    rebuilt = pairing != "wc" or motif is not None
    swapped: list = []  # the fits of the nucleotides of the other hand (mdatk.handswap)
    plus: List[Tuple[int, int]] = []  # (strand, residue) of the C+ of canonical G·C+ Hoogsteen pairs
    protonated: set = set()  # those written N3-protonated (CH)
    if not rebuilt:
        # (base, helix level, partner strand, 5' end, 3' end, wobble) per residue, 5'->3'
        strands = [(chain1, first1, [(b, k, False, k == 0, k == n - 1, kinds[k] == "wobble")
                                     for k, b in enumerate(seq)])]
        if other is not None:  # strand 2 pairs residue n-1-j of strand 1 at the same level
            strands.append((chain2, first2, [(b, n - 1 - j, True, j == 0, j == n - 1,
                                              kinds[n - 1 - j] == "wobble") for j, b in enumerate(other)]))
        for chain, first, residues in strands:
            built.append((chain, first, [(b, _strand_residue(b, level, is_partner, five, three, phosphate5,
                                                             hydrogens, wob, na))
                                         for b, level, is_partner, five, three, wob in residues]))
        swapped = handswap.swap_hands(built, sites, na, hydrogens) if sites else []
    else:
        kind = pairing if pairing != "wc" else "triplex-" + motif
        sequences = [seq, other] + ([third_seq] if motif else [])
        heavy, levels, fit = _helix_strands(kind, sequences)
        for chain, first, bases, strand in zip(ids, firsts, sequences, heavy):
            built.append((chain, first, [(b, _residue_atoms(h, b, j == 0, j == n - 1, phosphate5, hydrogens))
                                         for j, (b, h) in enumerate(zip(bases, strand))]))
        if hydrogens:
            _turn_terminal_hydroxyls(built)
        plus = _protonated_sites(kind, levels, n)
        if hydrogens and chirality == "D":  # (L: the CCD has no N3-protonated L-cytidine)
            protonated = _protonate(built, plus)
    s = Structure()
    coords: List[np.ndarray] = []
    for si, (chain, first, residues) in enumerate(built):
        seg = []
        for k, (b, atoms) in enumerate(residues):
            name = PROTONATED_C if (si, k) in protonated else "D" + b if dna else b  # DNA: named by the scheme
            res = Residue(name, chain, first + k, chirality=other_hand if (si, k) in sites else chirality)
            for name, xyz in atoms:
                res.atoms.append(Atom("ATOM", name, "", "", _element(name)))
                coords.append(xyz)
            seg.append(res)
        s.segments.append(seg)
    xyz = np.array(coords, dtype=np.float64)
    if rebuilt:  # helix axis along z through the origin
        rot, shift = _axis_frame(fit.screw)
        xyz = xyz @ rot.T + shift
    if chirality == "L":
        xyz[:, 0] *= -1.0  # the mirror image: left-handed helix of L-nucleotides
    if center:
        xyz -= np.array([0.0, 0.0, 0.5 * (xyz[:, 2].min() + xyz[:, 2].max())])
    for atom, x in zip((a for r in s.residues() for a in r.atoms), xyz):
        atom.tail = _tail(x)
    geometry = _model_notes(s, levels, kind, protonated=bool(protonated), hydrogens=hydrogens) if rebuilt else []
    out_notes = list(msgs)
    renamed = [n_ for n_ in pdbtools.convert_names(s, scheme, terminals=terminals, dna=dna)
               if not n_.startswith("WARNING: 5'-terminal")]
    if chosen is None:
        if dna:
            names = "DA, DC, DG, DT" if chirality == "D" else "0DA, 0DC, 0DG, 0DT (the CCD L-deoxyribonucleotides)"
        else:
            names = "A, C, G, U" if chirality == "D" else "0A, 0C, 0G, 0U (the CCD L-ribonucleotides)"
            if protonated:
                names += f", {PROTONATED_C} (the CCD's N3-protonated cytidine, C+)"
        renamed = ["Residue names " + names + ", ATOM records"]
    out_notes += renamed
    if any(r.name in pdbtools.CCD_ATOM_NAMES for r in s.residues()):
        out_notes.append("0DA / 0DT are written with their CCD components' own atom names (0DA: N9A, C8A ... HN61, "
                         "HN62; 0DT: C5M), the names Coot / Phenix look up; MDATK reads them as N9, C8 ... C7")
    if scheme == "pdb":
        out_notes += pdbtools.set_records(s, "pdb")
    if phosphate5 and scheme == "amber":
        out_notes.append("WARNING: the Amber 5' units have no 5'-phosphate (tleap cannot type P/OP1/OP2/OP3 "
                         f"of {'DA5 / LDA (L-DNA 5 prime end)' if dna else 'A5/LA5'} ...); build without the 5'-phosphate for tleap")
    hand = "right-handed, D" if chirality == "D" else "left-handed, L: mirror image"
    what = f"duplex of {n} base pairs" if other is not None else f"single strand of {n} nucleotides"
    if motif:
        what = f"triplex of {n} base triples"
    phosphates = dna and (n > 1 or phosphate5)  # the model has B-DNA phosphates (turned: DNA_PHOSPHATE_TURN)
    if phosphates:
        c2_op2, c3_o3_p, p_o5_c5 = _dna_link_geometry()
    if dna:
        s.header = [f"REMARK 951 MDATK IDEAL B-FORM DNA ({hand}), {what}",
                    f"REMARK 951 ARNOTT B-DNA FIBER MONOMER, TWIST {DNA_TWIST:.1f} DEG, RISE {DNA_RISE:.2f} A, "
                    "HELIX AXIS Z"]
        if phosphates:
            s.header.append(f"REMARK 951 PHOSPHATE TURNED {DNA_PHOSPHATE_TURN:g} DEG ABOUT O3'-O5' "
                            f"(C2'(I)-OP2(I+1) {c2_op2:.2f} A)")
        s.header.append(f"REMARK 951 STRAND {chain1} {seq}")
    elif not rebuilt:
        s.header = [f"REMARK 951 MDATK IDEAL A-FORM RNA ({hand}), {what}",
                    f"REMARK 951 CRYSTAL A-RNA MONOMER, TWIST {TWIST:.2f} DEG, RISE {RISE:.3f} A, "
                    f"HELIX AXIS Z",
                    f"REMARK 951 STRAND {chain1} {seq}"]
    else:
        form = (f"PAIRING {PAIRING_LW[pairing]} ({'PARALLEL' if PARALLEL[pairing] else 'ANTIPARALLEL'} STRANDS)"
                if not motif else f"WATSON-CRICK DUPLEX + {motif.upper()} THIRD STRAND")
        s.header = [f"REMARK 951 MDATK IDEAL RNA ({hand}), {what}, {form}",
                    f"REMARK 951 NUCLEOTIDE OF PDB 4JRD, TWIST {fit.screw.twist:.1f} DEG, RISE {fit.screw.rise:.2f} "
                    "A, HELIX AXIS Z",
                    f"REMARK 951 STRAND {chain1} {seq}"]
    if other is not None:
        s.header.append(f"REMARK 951 STRAND {chain2} {other}")
        if not rebuilt:
            out_notes += _mismatch_notes(s, seq, other, kinds, na)
            if kinds.count("wobble"):
                out_notes.append(f"{kinds.count('wobble')} G·{'T' if dna else 'U'} pair(s) built with an approximate "
                                 + ("wobble geometry (bases turned in their plane about C1')" if dna else
                                    "wobble geometry (each nucleotide turned as fitted to crystal G·U pairs)")
                                 + "; minimise before production")
    if phosphates:
        out_notes.append(f"Phosphates turned {DNA_PHOSPHATE_TURN:g}° about O3'-O5' from the Arnott B-DNA fiber model "
                         f"to clear C2'(i)-OP2(i+1): {c2_op2:.2f} Å, C3'-O3'-P {c3_o3_p:.1f}°, P-O5'-C5' "
                         f"{p_o5_c5:.1f}°")
    if motif:
        s.header.append(f"REMARK 951 STRAND {ids[2]} {third_seq} (THIRD STRAND, "
                        f"{'PARALLEL' if motif == 'hoogsteen' else 'ANTIPARALLEL'} TO STRAND {chain1})")
    if rebuilt:
        which = (f"Pairing {pairing}: {PAIRING_LABELS[pairing]}" if not motif else
                 f"Triplex, {TRIPLEX_LABELS[motif]}; the Watson-Crick duplex and the third strand are fitted "
                 "together (the Arnott A-form duplex leaves no room for a third strand)")
        out_notes.append(f"{which}; helix twist {fit.screw.twist:.1f}°, rise {fit.screw.rise:.2f} Å, nucleotides "
                         "(C3'-endo, anti) from PDB 4JRD with backbone torsions fitted to close the O3'-P links "
                         f"(reference helix: fit residual {fit.cost:.2f}, closest contacts {fit.contact:.2f} Å heavy "
                         f"atoms, {fit.contact_h:.2f} Å H-H)")
    out_notes += geometry
    if other is not None:  # every base pair: the duplex levels and the third-strand pairs of a triplex
        segs, pairs = s.segments, []
        steps = [st.step for st in _HELICES[kind][1:]] if rebuilt else [-1]
        for t_, (step, bases) in enumerate(zip(steps, ([other, third_seq] if motif else [other])), start=1):
            for k in range(n):
                j = k if step > 0 else n - 1 - k
                pairs.append((segs[0][k], seq[k], segs[t_][j], bases[j]))
        out_notes += _hbond_notes(pairs)
    out_notes += _link_angle_notes(s)
    for rep in swapped:
        out_notes.append(rep.note(other_hand))
        s.header.append(f"REMARK 951 {other_hand}-NUCLEOTIDE {rep.label}: MIRRORED MONOMER ON THE BASE, JUNCTIONS "
                        f"FITTED; MINIMISE BEFORE PRODUCTION")
    atoms_note = f"{sum(len(r.atoms) for r in s.residues())} atoms" + (
        ", hydrogens included" if hydrogens else ", heavy atoms only")
    if not rebuilt:
        out_notes.append(f"Built an ideal {'B-form DNA' if dna else 'A-form RNA'} {what} ({hand}): {atoms_note}")
    else:
        kind_text = f"with {PAIRING_LW[pairing]} pairs" if not motif else f"with a {motif} third strand"
        out_notes.append(f"Built an RNA {what} {kind_text} ({hand}): {atoms_note}; a starting model: "
                         "minimise before production")
    if max(r.resseq for r in s.residues()) > 9999:  # as pdbtools.renumber_residues says
        out_notes.append("WARNING: residue numbers above 9999 wrap in the PDB columns")
    if notes is not None:
        notes.extend(out_notes)
    return pdbtools.write_pdb(s)


def _turn_terminal_hydroxyls(built) -> None:
    """HO5' / HO3' of the strand ends of a rebuilt model (``build_helix``'s per-strand residue atom lists):
    the staggered position (C-C-O-H 180, 60 or -60 degrees) farthest from the other atoms (in place)."""
    from scipy.spatial import cKDTree

    owners, rows = [], []
    for si, (_chain, _first, residues) in enumerate(built):
        for ri, (_b, atoms) in enumerate(residues):
            for name, xyz in atoms:
                owners.append((si, ri, name))
                rows.append(xyz)
    tree = cKDTree(np.array(rows))
    for si, (_chain, _first, residues) in enumerate(built):
        for ri, (_b, atoms) in enumerate(residues):
            index = {name: k for k, (name, _x) in enumerate(atoms)}
            xyz = dict(atoms)
            for h, (a, b, o) in (("HO5'", ("C4'", "C5'", "O5'")), ("HO3'", ("C4'", "C3'", "O3'"))):
                if h not in index:
                    continue
                best = None
                for torsion in (180.0, 60.0, -60.0):
                    pos = _place(xyz[a], xyz[b], xyz[o], BOND_H["oh"], 109.5, torsion)
                    near = [np.linalg.norm(pos - rows[i]) for i in tree.query_ball_point(pos, 3.0)
                            if owners[i] not in ((si, ri, h), (si, ri, o), (si, ri, b))]
                    clear = min(near, default=9.0)
                    if best is None or clear > best[0] + 1e-6:
                        best = (clear, pos)
                atoms[index[h]] = (h, best[1])


PROTONATED_C = pdbtools.PROTONATED_C  # 'CH', the wwPDB CCD's N3-protonated cytidine (C+)


def _protonated_sites(kind: str, levels: Sequence[Sequence[_Level]], n: int) -> List[Tuple[int, int]]:
    """(strand, residue index 5'->3') of the cytosines of the canonical G·C+ Hoogsteen pairs of a rebuilt helix:
    the partner C of the hoogsteen duplex, the third-strand C of the C+·G-C triples."""
    out = []
    for t, (st, lvls) in enumerate(zip(_HELICES[kind][1:], levels), start=1):
        if st.rule != "hoogsteen":
            continue
        out += [(t, lv.level if st.step > 0 else n - 1 - lv.level) for lv in lvls
                if lv.canonical and lv.bases == "GC"]
    return out


def _protonate(built, sites: Sequence[Tuple[int, int]]) -> set:
    """Give the cytosines at ``sites`` (:func:`_protonated_sites`) their N3 proton (in place, in
    :func:`build_helix`'s per-strand residue atom lists of a model with hydrogens): HN3, the name of the CCD's
    CH, in the base plane on the external bisector of C2-N3-C4, N-H ``BOND_H['nh']``, before H41 as in CH.
    Returns the sites."""
    for t, j in sites:
        _b, atoms = built[t][2][j]
        c = dict(atoms)
        n3 = c["N3"]
        h = n3 - BOND_H["nh"] * _unit(_unit(c["C2"] - n3) + _unit(c["C4"] - n3))
        at = next((i for i, (name, _x) in enumerate(atoms) if name == "H41"), len(atoms))
        atoms.insert(at, ("HN3", h))
    return set(sites)


def _model_notes(s: Structure, levels: Sequence[Sequence[_Level]], kind: str, protonated: bool = False,
                 hydrogens: bool = False) -> List[str]:
    """Geometry report (:func:`_geometry_notes`) of a rebuilt duplex or triplex; ``protonated``: the C+ of
    the G·C+ Hoogsteen pairs carry their N3 proton (CH), ``hydrogens``: the model has hydrogens."""
    residues = list(s.residues())
    labels = [f"{r.chain}:{r.resseq}" for r in residues]
    bases = [pdbtools.parse_residue_name(r.name).base for r in residues]
    res_atoms = []
    for r, base in zip(residues, bases):
        atoms = [(a.name, np.array(a.xyz)) for a in r.atoms]
        if not any(name.startswith("H") for name, _x in atoms):  # heavy-atom model: hydrogens for the check
            atoms += list(_hydrogens(dict(atoms), base).items())
        res_atoms.append(atoms)
    offsets, k = [], 0
    for seg in s.segments:
        offsets.append(k)
        k += len(seg)
    segments = [list(range(o, o + len(seg))) for o, seg in zip(offsets, s.segments)]
    n = len(s.segments[0])
    spec = _HELICES[kind]
    pairs = []
    for strand, (st, lvls) in enumerate(zip(spec[1:], levels), start=1):
        ref = spec[0].base + "·" + st.base
        if st.rule in TRIPLEX_MOTIFS and kind.startswith("triplex"):
            what = "no {} third-strand pair of {} on {}{}; placed from the " + ref + " reference triple"
        elif st.rule == "wc":
            what = "no Watson-Crick pair{3}; placed from the " + ref + " reference pair"
        else:
            what = f"no {PAIRING_LW[st.rule]} pair" + "{3}; placed from the " + ref + " reference pair"
        for lv in lvls:
            j = lv.level if st.step > 0 else n - 1 - lv.level
            hoog = st.rule in ("hoogsteen", "reverse-hoogsteen") and lv.bases[0] in "CU"
            note = what.format(st.rule, lv.bases[1], lv.bases[0],
                               " (a strand-1 pyrimidine has no purine Hoogsteen edge)" if hoog else "")
            pairs.append((offsets[0] + lv.level, offsets[strand] + j, lv.hbonds, note))
    out = _geometry_notes(labels, res_atoms, segments, pairs, bases)
    out.append(_torsion_note(s))
    plus = [lv for st, lvls in zip(spec[1:], levels) for lv in lvls
            if st.rule == "hoogsteen" and lv.canonical and lv.bases in ("GC", "CG")]
    if plus and protonated:
        out.append(f"{len(plus)} G·C+ Hoogsteen pair(s): the cytosine is N3-protonated (C+), written as "
                   f"{PROTONATED_C}, the wwPDB CCD's N3-protonated cytidine, with its N3 hydrogen HN3 from ideal "
                   "geometry (at neutral pH the pair is weak: restrain it if it must stay). The Amber RNA "
                   f"libraries have no {PROTONATED_C} unit; without hydrogens the cytosine is written as plain C")
    elif plus:
        why = ("the CCD has no N3-protonated L-cytidine: CH is D" if hydrogens else
               f"build with hydrogens for {PROTONATED_C}, the CCD's N3-protonated cytidine")
        out.append(f"{len(plus)} G·C+ Hoogsteen pair(s): the cytosine is written as plain C (N3 unprotonated; "
                   f"{why}); protonate N3 (C+) for the force field or restrain the pair (at neutral pH it is weak)")
    return out


def _torsion_note(s: Structure) -> str:
    """Circular means of the backbone torsions per strand (degrees), with the 4JRD (A-form) values."""
    parts = []
    for seg in s.segments:
        c = [{k: np.array(v) for k, v in r.coords().items()} for r in seg]
        values: Dict[str, List[float]] = {k: [] for k in ("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "chi")}
        for j, r in enumerate(c):
            base = pdbtools.parse_residue_name(seg[j].name).base
            n, x = GLYCOSIDIC[base][0], GLYCOSIDIC[base][1]
            values["chi"].append(float(_dihedral(r["O4'"], r["C1'"], r[n], r[x])))
            values["delta"].append(float(_dihedral(r["C5'"], r["C4'"], r["C3'"], r["O3'"])))
            if "P" in r:
                values["beta"].append(float(_dihedral(r["P"], r["O5'"], r["C5'"], r["C4'"])))
            values["gamma"].append(float(_dihedral(r["O5'"], r["C5'"], r["C4'"], r["C3'"])))
            if j:
                p = c[j - 1]
                values["alpha"].append(float(_dihedral(p["O3'"], r["P"], r["O5'"], r["C5'"])))
                values["epsilon"].append(float(_dihedral(p["C4'"], p["C3'"], p["O3'"], r["P"])))
                values["zeta"].append(float(_dihedral(p["C3'"], p["O3'"], r["P"], r["O5'"])))
        means = []
        for k, v in values.items():
            if v:
                a = np.radians(v)
                means.append(f"{k} {math.degrees(math.atan2(np.sin(a).mean(), np.cos(a).mean())):.0f}")
        parts.append(f"{seg[0].chain or '_'}: " + " ".join(means))
    return ("Backbone torsions (means, degrees; PDB 4JRD A-form: alpha -62 beta 174 gamma 58 delta 80 epsilon -146 "
            "zeta -66 chi -175): " + "; ".join(parts))


def _mismatch_notes(s: Structure, seq: str, other: str, kinds: Sequence[str], na: str = "rna") -> List[str]:
    segs = s.segments
    out = []
    n = len(seq)
    names = DNA_BASE_NAMES if na == "dna" else BASE_NAMES
    for k, kind in enumerate(kinds):
        if kind != "mismatch":
            continue
        r1, r2 = segs[0][k], segs[1][n - 1 - k]
        b1 = [a for a in r1.atoms if a.name in names[seq[k]]]
        b2 = [a for a in r2.atoms if a.name in names[other[n - 1 - k]]]
        d = min(np.linalg.norm(np.subtract(a.xyz, b.xyz)) for a in b1 for b in b2)
        if d < CLASH:
            out.append(f"WARNING: mismatch {r1.chain}:{r1.resseq} {seq[k]} · {r2.chain}:{r2.resseq} "
                       f"{other[n - 1 - k]}: the bases collide (closest heavy atoms {d:.1f} Å)")
    return out


# --- geometry checks of every build with links or pairs (MDATK-BUG-111) ---
HBOND_REPORT = 3.5  # Å: a base pair without an N/O donor-acceptor pair this close has no base-base H-bond
HBOND_DONORS = {"A": ("N6",), "G": ("N1", "N2"), "C": ("N4",), "U": ("N3",), "T": ("N3",)}  # base N-H / O-H
HBOND_ACCEPTORS = {"A": ("N1", "N3", "N7"), "G": ("O6", "N3", "N7"), "C": ("O2", "N3"), "U": ("O2", "O4"),
                   "T": ("O2", "O4")}
# bond angles of the O3'-P links: (name, ideal, tolerance in degrees).  C3'-O3'-P: 119.7 ± 1.1 degrees in
# experiment (Parkinson et al. 1996); O3'-P-O5': 104.0 degrees, the ideal of the rebuilt backbone.  The tolerance
# is wide enough for the ideal helices (A-form RNA 119.4 / 102.0, B-form DNA with its turned phosphates 123.2 /
# 101.5 degrees) and catches backbones strained to close a link.
LINK_ANGLES = (("C3'-O3'-P", 119.7, 5.0), ("O3'-P-O5'", 104.0, 5.0))


def _base_edges(res: Residue, base: str) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """(donor, acceptor) coordinates of the base of ``res``; an N3-protonated cytosine (C+, its N3 hydrogen
    HN3 present) has N3 as a donor."""
    c = {k: np.asarray(v) for k, v in res.coords().items()}
    donors, acceptors = list(HBOND_DONORS[base]), list(HBOND_ACCEPTORS[base])
    if base == "C" and "HN3" in c:
        donors.append("N3")
        acceptors.remove("N3")
    return [c[x] for x in donors if x in c], [c[x] for x in acceptors if x in c]


def _hbond_notes(pairs: Sequence[Tuple[Residue, str, Residue, str]]) -> List[str]:
    """A warning naming the base pairs (residue, base, partner residue, base) whose bases have no N/O
    donor-acceptor pair within ``HBOND_REPORT``: no base-base H-bond."""
    missing = []
    for r1, b1, r2, b2 in pairs:
        d1, a1 = _base_edges(r1, b1)
        d2, a2 = _base_edges(r2, b2)
        d = min([float(np.linalg.norm(x - y)) for x in d1 for y in a2]
                + [float(np.linalg.norm(x - y)) for x in a1 for y in d2], default=float("inf"))
        if d > HBOND_REPORT:
            missing.append(f"{r1.chain}:{r1.resseq} {b1}·{r2.chain}:{r2.resseq} {b2}"
                           + (f" ({d:.1f} Å)" if d < 99 else ""))
    if not missing:
        return []
    return [f"WARNING: {len(missing)} base pair(s) without a base-base H-bond (no N/O donor-acceptor pair within "
            f"{HBOND_REPORT} Å; closest in brackets): " + _positions(missing)]


def _link_angle_notes(s: Structure) -> List[str]:
    """A warning naming the O3'-P links whose C3'-O3'-P or O3'-P-O5' angle is outside ``LINK_ANGLES``."""
    bad = []
    for seg in s.segments:
        for r1, r2 in zip(seg, seg[1:]):
            c1 = {k: np.asarray(v) for k, v in r1.coords().items()}
            c2 = {k: np.asarray(v) for k, v in r2.coords().items()}
            if not all(x in c1 for x in ("C3'", "O3'")) or not all(x in c2 for x in ("P", "O5'")):
                continue
            values = {"C3'-O3'-P": _angle(c1["C3'"], c1["O3'"], c2["P"]),
                      "O3'-P-O5'": _angle(c1["O3'"], c2["P"], c2["O5'"])}
            for name, ideal, tol in LINK_ANGLES:
                if abs(float(values[name]) - ideal) > tol:
                    bad.append(f"{r1.chain}:{r1.resseq}-{r2.chain}:{r2.resseq} {name} {float(values[name]):.1f}°")
    if not bad:
        return []
    limits = ", ".join(f"{name} {ideal:g} ± {tol:g}°" for name, ideal, tol in LINK_ANGLES)
    return [f"WARNING: {len(bad)} strained link angle(s) outside {limits} (experiment: C3'-O3'-P 119.7 ± 1.1°; the "
            "backbone is strained to close the link; minimise before use): " + _positions(bad)]


# --- other pairings: parallel duplexes, (reverse) Hoogsteen pairs, triplexes -------------------------

# The 4JRD nucleotide: chain A residue 10 of PDB 4JRD (poly(rA) parallel duplex, trans Hoogsteen/
# Hoogsteen A·A pairs; PDB entries are CC0), in the helix frame of the duplex: the screw that maps the
# duplex onto itself one level on (fitted to residues A3-A11 / B2-B10) has its axis along z, strand 1
# runs 5'->3' towards -z and the A·A pair is the two-fold rotation about z.  Cylindrical coordinates
# (name, r Å, phi degrees, z Å, z relative to C1').  Its backbone is A-form (alpha -62, beta 174, gamma
# 58, delta 80, epsilon -146, zeta -66, chi -175 degrees, means over the duplex).
JRD_TWIST = 41.75  # degrees per residue, PDB 4JRD (right-handed, 8.6 residues per turn)
JRD_RISE = 3.79  # Å per residue, PDB 4JRD
_JRD_NUCLEOTIDE = (
    ("P", 5.948, -140.91, -1.014), ("OP1", 6.933, -140.76, -2.139), ("OP2", 4.963, -129.29, -0.941),
    ("O5'", 5.454, -156.26, -0.936), ("C5'", 6.651, -164.00, -0.910), ("C4'", 6.524, -177.05, -0.866),
    ("O4'", 5.857, 177.97, 0.304), ("C3'", 5.846, 175.91, -2.008), ("O3'", 6.635, 176.76, -3.173),
    ("C2'", 5.981, 162.32, -1.435), ("O2'", 7.393, 160.78, -1.394), ("C1'", 5.466, 164.59, 0.000),
    ("N9", 4.036, 160.84, 0.078), ("C8", 3.057, 176.48, 0.099), ("N7", 1.812, 166.39, 0.014),
    ("C5", 2.462, 132.68, -0.065), ("C6", 2.746, 102.37, -0.241), ("N6", 2.372, 73.42, -0.327),
    ("N1", 4.088, 101.76, -0.349), ("C2", 4.880, 115.60, -0.274), ("N3", 4.884, 131.20, -0.123),
    ("C4", 3.764, 140.93, -0.034))
PAIRINGS = ("wc", "reverse-wc", "hoogsteen", "reverse-hoogsteen", "hh")
# Leontis-Westhof class of the pair as (strand-1 edge, partner edge) / strand orientation
PAIRING_LW = {"wc": "cWW", "reverse-wc": "tWW", "hoogsteen": "cHW", "reverse-hoogsteen": "tHW", "hh": "tHH"}
PARALLEL = {"wc": False, "reverse-wc": True, "hoogsteen": True, "reverse-hoogsteen": False, "hh": True}
PAIRING_LABELS = {
    "wc": "Watson-Crick (cis WC/WC), antiparallel A-form",
    "reverse-wc": "reverse Watson-Crick (trans WC/WC), parallel",
    "hoogsteen": "Hoogsteen (cis WC/Hoogsteen: A·U, G·C+), parallel",
    "reverse-hoogsteen": "reverse Hoogsteen (trans WC/Hoogsteen: A·U, A·A, G·G), antiparallel",
    "hh": "trans Hoogsteen/Hoogsteen A·A (as PDB 4JRD), parallel",
}
TRIPLEX_MOTIFS = ("hoogsteen", "reverse-hoogsteen")
TRIPLEX_LABELS = {
    "hoogsteen": "pyrimidine motif: Hoogsteen third strand parallel to the purine strand (U·A-U, C+·G-C)",
    "reverse-hoogsteen": "purine motif: reverse-Hoogsteen third strand antiparallel to the purine strand "
                         "(A·A-U, G·G-C, also U·A-U)",
}
# canonical pairs: (atom of the strand-1 / duplex base, atom of the partner, donor 1|2, hydrogen of the donor);
# 'H3+' is the N3 proton of C+ (written as plain C)
_PAIR_HBONDS = {
    ("wc", "A", "U"): (("N1", "N3", 2, "H3"), ("N6", "O4", 1, "H61")),  # the duplex of a triplex
    ("wc", "G", "C"): (("N1", "N3", 1, "H1"), ("N2", "O2", 1, "H21"), ("O6", "N4", 2, "H41")),
    ("wc", "G", "U"): (("O6", "N3", 2, "H3"), ("N1", "O2", 1, "H1")),
    ("reverse-wc", "A", "U"): (("N1", "N3", 2, "H3"), ("N6", "O2", 1, "H61")),
    ("reverse-wc", "G", "C"): (("N1", "O2", 1, "H1"), ("N2", "N3", 1, "H21")),
    ("hoogsteen", "A", "U"): (("N7", "N3", 2, "H3"), ("N6", "O4", 1, "H62")),
    ("hoogsteen", "G", "C"): (("N7", "N3", 2, "H3+"), ("O6", "N4", 2, "H41")),
    ("reverse-hoogsteen", "A", "U"): (("N7", "N3", 2, "H3"), ("N6", "O2", 1, "H62")),
    ("reverse-hoogsteen", "A", "A"): (("N7", "N6", 2, "H61"), ("N6", "N1", 1, "H62")),
    ("reverse-hoogsteen", "G", "G"): (("N7", "N1", 2, "H1"), ("O6", "N2", 2, "H21")),
    ("hh", "A", "A"): (("N6", "N7", 1, "H62"), ("N7", "N6", 2, "H62")),
}
for (_p, _a, _b), _bonds in list(_PAIR_HBONDS.items()):  # the same pairs with the strands swapped
    if _a != _b:
        _PAIR_HBONDS.setdefault((_p, _b, _a), tuple((y, x, 3 - side, h) for x, y, side, h in _bonds))
REFERENCE_PAIR = {"reverse-wc": "AU", "hoogsteen": "AU", "reverse-hoogsteen": "AU", "hh": "AA"}
# partner of each strand-1 base for partner='auto' / third strand 'auto' (purine strand = strand 1)
AUTO_PARTNER = {"wc": COMPLEMENT, "reverse-wc": COMPLEMENT, "hoogsteen": COMPLEMENT,
                "reverse-hoogsteen": {"A": "U", "G": "G", "U": "A", "C": "G"},
                "hh": {"A": "A", "C": "C", "G": "G", "U": "U"}}
AUTO_THIRD = {"hoogsteen": {"A": "U", "G": "C", "U": "U", "C": "C"},
              "reverse-hoogsteen": {"A": "A", "G": "G", "U": "A", "C": "G"}}
HBOND = 2.9  # Å, donor-acceptor distance of the built pairs
LINK = 1.607  # Å, O3'-P
LINK_RANGE = (1.5, 1.7)  # Å, O3'-P links outside are reported as gaps
CLASH_NB = 2.4  # Å, closest allowed distance of heavy atoms three bonds apart (1-4; farther: CONTACT_REPORT)
_SUGAR = ("C2'", "O2'", "C3'", "O3'", "C4'", "O4'", "C5'")
_SUGAR_H = ("H1'", "H2'", "H3'", "H4'", "HO2'")  # hydrogens fixed by the sugar ring (H5'/H5'' follow O5')
_RIGID = _SUGAR + _SUGAR_H
_JRD_CHI = -170.0  # degrees, chi of the nucleosides of _core (dchi 0)
# bond geometry of the rebuilt backbone (Parkinson et al. 1996 / PDB 4JRD means)
_GEOM = {"C5'-O5'": 1.443, "C4'-C5'-O5'": 109.9, "O5'-P": 1.592, "C5'-O5'-P": 119.6, "C3'-O3'-P": 119.7,
         "O3'-P-O5'": 104.0, "P-OP": 1.485, "OP-P-OP": 119.6}
# backbone torsions of the 4JRD duplex (degrees), the targets of the backbone closure
_TORSIONS = {"alpha": -62.0, "beta": 174.0, "gamma": 58.0, "epsilon": -146.0, "zeta": -66.0}
# Experimental geometry of the Hoogsteen helices (MDATK-BUG-107), the output of
# tools/derive_hoogsteen_geometry.py: the stacked U·A-U and C+·G-C triples of the RNA triplexes PDB 3P22
# (KSHV PAN ENE + A9: chains A/B, C/D, E/F, G/H), 4PLX (MALAT1 ENE + A-rich tract: chains A, B, C), 6SVS
# (U·A-U-rich triple helix: chains A, B) and 7JNH (double ENE + poly(A): chains A/B), wwPDB entries (CC0).
# 67 levels (62 U·A-U, 5 C+·G-C; every base-base H-bond within 3.5 Å), 47 steps whose three strands are
# all linked.  "hoogsteen": the purine strand and its Hoogsteen partner of the same triples (the cis
# WC/Hoogsteen A·U and G·C+ pairs).  TWIST / RISE: the screw mapping level i onto level i+1 (rigid fit of
# the base atoms and C1' of every strand of the level); STACKING: separation of the base planes of
# consecutive levels (mean, standard deviation, n).  In the frame of the strand-1 nucleoside (_core of the
# purine fitted on its base atoms and C1'): "step" the mean step screw (rotation vector in radians, shift Å:
# x -> R x + t), "poses" the mean pose (rotation vector, shift) of each partner nucleoside by (strand,
# strand-1 base, partner base), "step_spread" / "pose_spread" the rms deviations (degrees, Å) of the single
# steps and levels from these means, "pair_angles" the angle of the base planes of each pair (degrees: mean,
# standard deviation), "sugars" per strand the 4JRD sugar turned about C1' onto the mean sugar (rotation
# vector).  hh: PDB 4JRD chains A/B (the measures only; its helix is the 4JRD screw).
_EXPERIMENT = {
    "triplex-hoogsteen": {
        "twist": (30.64935, 1.90515, 47),
        "rise": (3.03332, 0.19021, 47),
        "stacking": (3.27031, 0.08491, 47),
        "step": ((0.03266, -0.08731, -0.52515), (0.10068, 1.56023, -3.32803)),
        "step_spread": (3.0341, 0.45929),
        "poses": {(1, "G", "C"): ((-2.31752, 1.89601, -0.35383), (3.79382, 4.61821, 0.74568)),
                  (2, "G", "C"): ((0.1431, 0.0125, 1.1006), (2.97891, -1.12533, -0.28514)),
                  (1, "A", "U"): ((-2.35865, 1.85048, -0.28317), (3.78623, 4.86302, 0.77393)),
                  (2, "A", "U"): ((0.08784, 0.11207, 1.12109), (2.69725, -1.217, -0.20825))},
        "pose_spread": (11.15765, 0.70646),
        "pair_angles": {(1, "G", "C"): (10.46879, 1.4873), (2, "G", "C"): (11.90341, 6.03118),
                        (1, "A", "U"): (12.09034, 4.71979), (2, "A", "U"): (9.36986, 5.41397)},
        "sugars": ((0.07271, 0.16488, -0.14621), (-0.03325, 0.11551, -0.08251), (-0.03976, 0.08034, -0.09095)),
    },
    "hoogsteen": {
        "twist": (30.70172, 3.02381, 47),
        "rise": (2.94304, 0.25128, 47),
        "stacking": (3.28218, 0.08277, 47),
        "step": ((0.04473, -0.10027, -0.52114), (0.10235, 1.57166, -3.3072)),
        "step_spread": (4.55309, 0.50321),
        "poses": {(1, "G", "C"): ((0.1431, 0.0125, 1.1006), (2.97891, -1.12533, -0.28514)),
                  (1, "A", "U"): ((0.08784, 0.11207, 1.12109), (2.69725, -1.217, -0.20825))},
        "pose_spread": (11.99354, 0.85977),
        "pair_angles": {(1, "G", "C"): (11.90341, 6.03118), (1, "A", "U"): (9.36986, 5.41397)},
        "sugars": ((0.07271, 0.16488, -0.14621), (-0.03976, 0.08034, -0.09095)),
    },
    "hh": {
        "twist": (40.94722, 3.42377, 9),
        "rise": (3.71453, 0.14002, 9),
        "stacking": (3.73106, 0.09779, 9),
    },
}
# helices fitted to _EXPERIMENT: the A·U / U·A-U reference helices and (":G") the uniform G·C+ / C+·G-C ones
EXPERIMENTAL_KINDS = ("hoogsteen", "triplex-hoogsteen", "hoogsteen:G", "triplex-hoogsteen:G")


def _experiment_of(kind: str) -> dict:
    """``_EXPERIMENT`` of a helix kind (the ":G" kinds: that of their pairing)."""
    return _EXPERIMENT[kind.split(":")[0]]


def _level_kind(kind: str, purine: str) -> str:
    """The fitted helix whose level poses a level with the strand-1 base ``purine`` takes: G levels of
    ``EXPERIMENTAL_KINDS`` the ":G" helix, others the reference helix."""
    base = kind.split(":")[0]
    return base + ":G" if purine == "G" and base + ":G" in _HELICES else base
# starting values of the helix fits (see _helix_fit), refined when first used.  hh: the 4JRD helix itself,
# the backbone (chi change, gamma, beta in degrees) of both strands.  EXPERIMENTAL_KINDS: the change of the
# step screw from the experimental one (rotation vector in degrees, shift Å), per partner strand the change
# of its pose (rotation vector in degrees about the centre of its base, shift Å), then per strand the
# backbone.  Other kinds: axis offset x, y (Å, in the plane of the strand-1 base from the mean C1' of the
# reference level), axis tilts (degrees), twist (degrees), rise (Å), then per strand the backbone.
_HELIX_START = {
    "hh": (1.00, 53.39, 172.39),
    "hoogsteen": (4.7352, 2.133, 1.1857, -0.2436, -0.0282, -0.1116, 0.7579, -8.5084, 9.8802, 0.4828, 0.0464, 0.3579,
                  2.1625, 74.6812, 171.887, 5.2508, 52.5815, 172.4),
    "triplex-hoogsteen": (3.8131, 1.2657, -0.1469, -0.1321, -0.0868, -0.145, 0.5078, -8.6507, -5.1044, -0, 0.1302,
                          -0.0743, -1.0596, -7.7525, 8.8832, 0.4449, -0.0006, 0.1099, -1.3479, 84.4323, 170.135,
                          5.7317, 53.5485, 170.837, 3.5843, 53.6947, 172.713),
    "hoogsteen:G": (4.8907, 2.7672, 1.0658, -0.2355, -0.0074, -0.1302, -6.8068, -7.5389, 9.5907, 0.3217, -0.04,
                    0.5472, 1.6656, 74.2368, 171.921, 2.888, 56.0096, 172.382),
    "triplex-hoogsteen:G": (3.9308, 3.2441, -0.6793, -0.1703, 0.0291, -0.0772, 1.2338, -1.6146, -2.3486, -0.0529,
                            0.3426, 0.128, -5.8846, -5.2797, 10.4016, 0.3357, -0.0741, 0.0354, -2.5529, 80.5175,
                            173.606, -2.4923, 67.3472, 170.684, 2.4576, 55.0533, 172.254),
    "reverse-wc": (-10.46, -4.59, 54.04, 27.20, 22.08, 4.18, 27.75, 73.75, 121.99, 25.10, 99.98, 163.60),
    "reverse-hoogsteen": (-4.56, 0.76, 15.30, -16.81, 48.08, 4.39, -15.06, 162.79, 152.69, 20.07, 105.73, 215.23),
    "triplex-reverse-hoogsteen": (-0.44, -4.42, -26.00, 5.62, 21.95, 5.06, 8.96, 155.86, 157.34, -4.39, 52.09,
                                  168.87, 18.85, 98.76, 116.35),
}
# twist (degrees) and rise (Å) the fits of the other kinds are pulled towards (the first fitted helices)
_SCREW_PRIOR = {"reverse-wc": (20.66, 3.77), "reverse-hoogsteen": (45.7, 4.21),
                "triplex-reverse-hoogsteen": (27.27, 4.18)}
FIT_LEVELS = 12  # levels of the uniform helix scored for contacts by the helix fits (MDATK-BUG-109)
_FIT_PAIR_CUTOFF = 6.0  # Å, atom pairs scored by the helix fits (refreshed between solves)


def _wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def _cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Cross product over the last axis (broadcasting; faster than np.cross for many small arrays)."""
    a0, a1, a2 = a[..., 0], a[..., 1], a[..., 2]
    b0, b1, b2 = b[..., 0], b[..., 1], b[..., 2]
    return np.stack([a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0], axis=-1)


def _dihedral(a, b, c, d) -> np.ndarray:
    """Dihedral angles (degrees) of point arrays (..., 3)."""
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    return np.degrees(np.arctan2((_cross(b1, v) * w).sum(-1), (v * w).sum(-1)))


def _angle(a, b, c) -> np.ndarray:
    u, v = a - b, c - b
    cos = (u * v).sum(-1) / (np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1))
    return np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))


def _place_many(a, b, c, bond: float, angle: float, torsion) -> np.ndarray:
    """:func:`_place` for arrays of atoms (n, 3) and torsions (n,)."""
    bc = c - b
    bc = bc / np.linalg.norm(bc, axis=-1, keepdims=True)
    n = _cross(b - a, bc)
    n = n / np.linalg.norm(n, axis=-1, keepdims=True)
    m = _cross(n, bc)
    th, ph = math.radians(angle), np.radians(torsion)[..., None]
    return c + bond * (-math.cos(th) * bc + math.sin(th) * np.cos(ph) * m + math.sin(th) * np.sin(ph) * n)


def _rotvecs(v: np.ndarray) -> np.ndarray:
    """Rotation matrices (..., 3, 3) of rotation vectors (..., 3) in radians (Rodrigues)."""
    th = np.linalg.norm(v, axis=-1)
    k = v / np.where(th > 1e-12, th, 1.0)[..., None]
    kx = np.zeros(v.shape[:-1] + (3, 3))
    kx[..., 0, 1], kx[..., 0, 2], kx[..., 1, 2] = -k[..., 2], k[..., 1], -k[..., 0]
    kx[..., 1, 0], kx[..., 2, 0], kx[..., 2, 1] = k[..., 2], -k[..., 1], k[..., 0]
    s, c = np.sin(th)[..., None, None], np.cos(th)[..., None, None]
    return np.eye(3) + s * kx + (1 - c) * kx @ kx


def _rotvec(v: np.ndarray) -> np.ndarray:
    th = float(np.linalg.norm(v))
    return np.eye(3) if th < 1e-12 else _turn_matrix(v / th, math.degrees(th))


@dataclass(frozen=True)
class _Screw:
    """Helical screw: turn by -twist degrees about ``axis`` (through ``origin``) and move -rise along it
    per level (right-handed; strand 1 runs 5'->3' towards -axis)."""
    origin: Tuple[float, float, float]
    axis: Tuple[float, float, float]
    twist: float
    rise: float

    def apply(self, xyz, level: float = 1) -> np.ndarray:
        o, u = np.array(self.origin), _unit(np.array(self.axis))
        rot = _turn_matrix(u, -self.twist * level)
        return (np.asarray(xyz, dtype=np.float64) - o) @ rot.T + o - self.rise * level * u


@lru_cache(maxsize=None)
def _core_template(base: str) -> Tuple[Tuple[str, Tuple[float, float, float]], ...]:
    """Nucleoside of ``base`` on the 4JRD nucleotide (4JRD helix frame): the 4JRD sugar and backbone with
    the Arnott base superposed on the 4JRD glycosidic frame; base hydrogens and the sugar hydrogens that
    move with the sugar ring (``_SUGAR_H``) included (C: also 'H3+', the N3 proton of C+)."""
    from .spatial import kabsch

    jrd = {n: _cartesian(r, p, z) for n, r, p, z in _JRD_NUCLEOTIDE}
    # the Arnott base (and C1') from the unchanged fiber tables, not template(): the non-WC kinds use the Arnott
    # base on the 4JRD nucleotide, independent of the Watson-Crick A-RNA repeat unit (whose rigidly moved base
    # differs from it by rounding only, which their fits would carry into every coordinate)
    arn = {n: _cartesian(r, p, z) for n, r, p, z in _BACKBONE + _BASES[base]}
    old, new = ["C1'"] + list(GLYCOSIDIC["A"]), ["C1'"] + list(GLYCOSIDIC[base])
    rot, mc, rc = kabsch(np.array([arn[a] for a in new]), np.array([jrd[a] for a in old]),
                         np.array([2.0, 2.0, 1.0, 1.0]))
    heavy = {n: x for n, x in jrd.items() if n not in BASE_NAMES["A"]}
    heavy.update({n: (arn[n] - mc) @ rot.T + rc for n in BASE_NAMES[base]})
    keep = {h for h, *_ in _H_RULES[base]} | set(_SUGAR_H)
    hyd = {n: x for n, x in _hydrogens(heavy, base).items() if n in keep}
    if base == "C":
        n3 = heavy["N3"]
        hyd["H3+"] = n3 - BOND_H["nh"] * _unit(_unit(heavy["C2"] - n3) + _unit(heavy["C4"] - n3))
    return tuple((n, tuple(x)) for n, x in list(heavy.items()) + list(hyd.items()))


def _core(base: str) -> Dict[str, np.ndarray]:
    return {n: np.array(x) for n, x in _core_template(base)}


def _moved(coords: Dict[str, np.ndarray], rot: np.ndarray, shift: np.ndarray) -> Dict[str, np.ndarray]:
    return {n: x @ rot.T + shift for n, x in coords.items()}


def _base_plane(coords: Dict[str, np.ndarray], base: str) -> Tuple[np.ndarray, np.ndarray]:
    p = np.array([coords[n] for n in BASE_NAMES[base]])
    c = p.mean(axis=0)
    return c, np.linalg.svd(p - c)[2][2]


@lru_cache(maxsize=None)
def _pair_fit(pairing: str, b1: str, b2: str) -> Tuple[np.ndarray, np.ndarray]:
    """(rotation, shift) placing the nucleoside of ``b2`` (:func:`_core`) in the ``pairing`` pair with
    the nucleoside of ``b1``: the H-bond donors and acceptors of the two edges ``HBOND`` apart, the
    donor hydrogens on the donor-acceptor lines and the partner base coplanar (least squares from two
    starts, the partner on either face).  The 4JRD A·A pair is the two-fold about the helix axis."""
    from scipy.optimize import least_squares

    from .spatial import kabsch

    if (pairing, b1, b2) == ("hh", "A", "A"):
        return np.diag([-1.0, -1.0, 1.0]), np.zeros(3)
    bonds = _PAIR_HBONDS[(pairing, b1, b2)]
    t1, t2 = _core(b1), _core(b2)
    ring1, n1 = _base_plane(t1, b1)
    ring2, n2 = _base_plane(t2, b2)
    a = np.array([t1[x] for x, *_ in bonds])
    b = np.array([t2[y] for _x, y, *_ in bonds])
    out = _unit(np.cross(n1, a[-1] - a[0]))
    if np.dot(out, a.mean(axis=0) - ring1) < 0:
        out = -out
    targets = a + HBOND * out
    centre = targets.mean(axis=0) + out * np.linalg.norm(b.mean(axis=0) - ring2)
    names1 = list(BASE_NAMES[b1]) + ["C1'"] + list(_SUGAR)
    names2 = list(BASE_NAMES[b2]) + ["C1'"] + list(_SUGAR)
    fixed = np.array([t1[n] for n in names1])
    mobile = np.array([t2[n] for n in names2])
    hbonded = {(x, y) for x, y, *_ in bonds}
    free = np.array([[(x, y) not in hbonded for y in names2] for x in names1])
    planar = np.array([t2[n] for n in BASE_NAMES[b2]])
    best = None
    for sign in (1.0, -1.0):
        r0, cs, cd = kabsch(np.vstack([b, ring2, ring2 + n2]), np.vstack([targets, centre, centre + sign * n1]),
                            np.array([10.0] * len(b) + [1.0, 1.0]))

        def move(p, x, r0=r0, cs=cs, cd=cd):
            return (x - cs) @ (_rotvec(p[:3]) @ r0).T + cd + p[3:]

        def residuals(p, move=move):
            res = []
            for x, y, side, h in bonds:
                acc, don = (move(p, t2[y]), t1[x]) if side == 1 else (t1[x], move(p, t2[y]))
                hyd = t1[h] if side == 1 else move(p, t2[h])
                d = np.linalg.norm(don - acc)
                res += [(d - HBOND) * 4.0, (d - np.linalg.norm(hyd - acc) - BOND_H["nh"]) * 3.0]
            res += list((move(p, planar) - ring1) @ n1)
            dist = np.linalg.norm(fixed[:, None] - move(p, mobile)[None], axis=-1)
            res += list((np.clip(3.1 - dist, 0.0, None) * free).ravel() * 3.0)
            return np.array(res)

        sol = least_squares(residuals, np.zeros(6))
        if best is None or sol.cost < best[0]:
            rot = _rotvec(sol.x[:3]) @ r0
            best = (sol.cost, rot, cd + sol.x[3:] - cs @ rot.T)
    return best[1], best[2]


def _nucleotides(c1: np.ndarray, glyco: np.ndarray, sugar: np.ndarray, dchi, gamma, beta) -> Dict[str, np.ndarray]:
    """Sugar, O5' and P of nucleosides given by C1' (n, 3), the glycosidic N (n, 3) and the sugar atoms
    ``_SUGAR`` (n, 7, 3) or ``_RIGID`` (n, 12, 3: with the ring hydrogens; H5'/H5'' are then placed too):
    the sugar turned by ``dchi`` about the glycosidic bond, O5' and P placed from gamma and beta (degrees,
    arrays (n,)); leading batch axes are allowed."""
    k = _unit_rows(c1 - glyco)[..., None, :]
    t = np.radians(np.asarray(dchi, dtype=np.float64))[..., None, None]
    p = sugar - c1[..., None, :]
    sugar = (p * np.cos(t) + _cross(k, p) * np.sin(t) + k * (k * p).sum(-1, keepdims=True) * (1 - np.cos(t))
             + c1[..., None, :])
    out = {n: sugar[..., i, :] for i, n in enumerate(_RIGID[:sugar.shape[-2]])}
    out["C1'"] = c1
    out["O5'"] = _place_many(out["C3'"], out["C4'"], out["C5'"], _GEOM["C5'-O5'"], _GEOM["C4'-C5'-O5'"], gamma)
    out["P"] = _place_many(out["C4'"], out["C5'"], out["O5'"], _GEOM["O5'-P"], _GEOM["C5'-O5'-P"], beta)
    if sugar.shape[-2] > len(_SUGAR):
        out["H5'"], out["H5''"] = _methylene_h(out["C5'"], out["O5'"], out["C4'"])
    return out


def _methylene_h(c: np.ndarray, a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The two hydrogens of CH2 groups (n, 3) bonded to ``a`` and ``b`` as in :func:`_hydrogens` (the
    first with a positive chiral volume c(a, b, H): H5' of a D-ribose for c, a, b = C5', O5', C4')."""
    u1, u2 = _unit_rows(a - c), _unit_rows(b - c)
    bis, perp = -_unit_rows(u1 + u2), _unit_rows(_cross(u1, u2))
    half = math.radians(109.5 / 2)
    h1 = c + BOND_H["ch2"] * (math.cos(half) * bis + math.sin(half) * perp)
    h2 = c + BOND_H["ch2"] * (math.cos(half) * bis - math.sin(half) * perp)
    swap = ((a - c) * _cross(b - c, h1 - c)).sum(-1) < 0
    return np.where(swap[..., None], h2, h1), np.where(swap[..., None], h1, h2)


def _core_arrays(placed: Sequence[Dict[str, np.ndarray]], bases: str, hydrogens: bool = False
                 ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    names = _RIGID if hydrogens else _SUGAR
    return (np.array([c["C1'"] for c in placed]), np.array([c[GLYCOSIDIC[b][0]] for c, b in zip(placed, bases)]),
            np.array([[c[s] for s in names] for c in placed]).reshape(len(placed), len(names), 3))


def _unit_rows(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _pull(theta, ref, scale: float, smooth: bool) -> np.ndarray:
    """Residuals pulling torsions ``theta`` towards ``ref`` (degrees; ``scale`` degrees per unit near ref).
    ``smooth``: (1 - cos d, sin d) * 180 / (pi scale), smooth and periodic in d = theta - ref (the
    wrapped difference jumps at ref + 180 degrees)."""
    if not smooth:
        return _wrap(np.asarray(theta) - ref) / scale
    d = np.radians(np.asarray(theta) - ref)
    c = 180.0 / math.pi / scale
    return np.concatenate([(1.0 - np.cos(d)) * c, np.sin(d) * c], axis=-1)


def _link_residuals(a: Dict[str, np.ndarray], b: Dict[str, np.ndarray], smooth: bool = False) -> np.ndarray:
    """Closure of the O3'(a)-P(b) links: bond length and angles (hard), epsilon / zeta / alpha (staggered,
    near the 4JRD values; ``smooth``: see :func:`_pull`)."""
    def torsion(theta, ref):
        stagger = (1 + np.cos(np.radians(3 * theta))) * 1.5
        pull = _pull(theta, ref, 120.0, smooth)
        return np.concatenate([stagger, pull], axis=-1) if smooth else stagger + pull

    eps = _dihedral(a["C4'"], a["C3'"], a["O3'"], b["P"])
    eps_range = np.clip(np.abs(_wrap(eps + 120.0)) - 60.0, 0.0, None) / 10.0
    eps_terms = torsion(eps, _TORSIONS["epsilon"])
    return np.concatenate([
        (np.linalg.norm(a["O3'"] - b["P"], axis=-1) - LINK) / 0.01,
        (_angle(a["C3'"], a["O3'"], b["P"]) - _GEOM["C3'-O3'-P"]) / 1.5,
        (_angle(a["O3'"], b["P"], b["O5'"]) - _GEOM["O3'-P-O5'"]) / 1.5,
        np.concatenate([eps_terms, eps_range], axis=-1) if smooth else eps_terms + eps_range,
        torsion(_dihedral(a["C3'"], a["O3'"], b["P"], b["O5'"]), _TORSIONS["zeta"]),
        torsion(_dihedral(a["O3'"], b["P"], b["O5'"], b["C5'"]), _TORSIONS["alpha"])], axis=-1)


def _torsion_priors(dchi, gamma, beta, smooth: bool = False) -> np.ndarray:
    """Backbone torsions near the 4JRD values; chi (4JRD -175 + dchi) kept in the C3'-endo anti range
    (``CHI_RANGE``: outside it the base turns onto its own sugar, C6/C8 against C3')."""
    dchi = np.asarray(dchi)
    lo, hi = CHI_RANGE[0] - _JRD_CHI, CHI_RANGE[1] - _JRD_CHI
    return np.concatenate([dchi / 20.0, (np.clip(lo - dchi, 0.0, None) + np.clip(dchi - hi, 0.0, None)) / 1.0,
                           _pull(gamma, _TORSIONS["gamma"], 25.0, smooth),
                           _pull(beta, _TORSIONS["beta"], 25.0, smooth)], axis=-1)


@dataclass(frozen=True)
class _Strand:
    """A strand of a fitted helix: reference base, pairing rule that places it on the strand-1 base of
    its level (None: strand 1 itself) and its direction (+1 with strand 1, -1 against it)."""
    base: str
    rule: Optional[str]
    step: int


# the helices built here: the strands of the reference level (strand 1 always A)
_HELICES = {
    "reverse-wc": (_Strand("A", None, 1), _Strand("U", "reverse-wc", 1)),
    "hoogsteen": (_Strand("A", None, 1), _Strand("U", "hoogsteen", 1)),
    "reverse-hoogsteen": (_Strand("A", None, 1), _Strand("U", "reverse-hoogsteen", -1)),
    "hh": (_Strand("A", None, 1), _Strand("A", "hh", 1)),
    "triplex-hoogsteen": (_Strand("A", None, 1), _Strand("U", "wc", -1), _Strand("U", "hoogsteen", 1)),
    "triplex-reverse-hoogsteen": (_Strand("A", None, 1), _Strand("U", "wc", -1),
                                  _Strand("A", "reverse-hoogsteen", -1)),
    "hoogsteen:G": (_Strand("G", None, 1), _Strand("C", "hoogsteen", 1)),
    "triplex-hoogsteen:G": (_Strand("G", None, 1), _Strand("C", "wc", -1), _Strand("C", "hoogsteen", 1)),
}
# --- contacts of the rebuilt helices (hydrogens included) ---
# Atom classes: 0 carbon, phosphorus, glycosidic N; 1 N-H donor; 2 acceptor (O, N without H); 3 hydroxyl O
# (donor and acceptor); 4 polar hydrogen (N-H, O-H); 5 hydrogen on carbon; 6 no contacts (the virtual C+ proton
# 'H3+', padding); 7 atom H-bonded to the partner base (strand closure).
_POLAR_H = frozenset({"H1", "H3", "H21", "H22", "H41", "H42", "H61", "H62", "HO2'", "HO5'", "HO3'",
                      "HN3"})  # (HN3: the N3 proton of CH, the C+ of a G·C+ Hoogsteen pair)
_DONOR_N = {"A": ("N6",), "G": ("N1", "N2"), "C": ("N4",), "U": ("N3",)}
_ACCEPTOR_N = {"A": ("N1", "N3", "N7"), "G": ("N3", "N7"), "C": ("N3",), "U": ()}
# closest distances (Å) of atoms four or more bonds apart: heavy atoms, N/O pairs that can form an H-bond
# (donor-acceptor), H-H, polar H - acceptor (an H-bond), other H-heavy
CONTACT_FIT = {"heavy": 3.1, "hbond": 2.7, "hh": 2.1, "polar": 1.8, "hx": 2.4}  # targets of the fits
CONTACT_REPORT = {"heavy": 3.0, "hbond": 2.6, "hh": 2.0, "polar": 1.6, "hx": 1.9}  # reported as contacts
CHI_RANGE = (-185.0, -145.0)  # degrees, chi of the rebuilt nucleotides (C3'-endo anti; 4JRD about -170)


def _atom_class(base: str, name: str) -> int:
    if not name or name == "H3+":
        return 6
    if name.startswith("H"):
        return 4 if name in _POLAR_H else 5
    if name == "O2'" or name in ("HO5'", "HO3'"):
        return 3
    if name.startswith("O") or name in _ACCEPTOR_N[base]:
        return 2
    return 1 if name in _DONOR_N[base] else 0


def _limit_matrix(table: Dict[str, float]) -> np.ndarray:
    """Closest allowed distance of two atom classes (``_atom_class``) from a ``CONTACT_FIT``-style table."""
    out = np.zeros((8, 8))
    hyd = (4, 5)
    for a in range(8):
        for b in range(8):
            if 6 in (a, b):
                continue
            if a in hyd and b in hyd:
                out[a, b] = table["hh"]
            elif a in hyd or b in hyd:
                h, x = (a, b) if a in hyd else (b, a)
                out[a, b] = table["polar"] if h == 4 and x in (2, 3, 7) else table["hx"]
            elif 7 in (a, b) or ({a, b} <= {1, 2, 3} and {a, b} not in ({1}, {2})):
                out[a, b] = table["hbond"]
            else:
                out[a, b] = table["heavy"]
    return out


_FIT_LIMITS = _limit_matrix(CONTACT_FIT)
_FIT_CONTACT_WEIGHT = 0.03  # Å per unit residual of the contact terms of the helix fits
_REPORT_LIMITS = _limit_matrix(CONTACT_REPORT)


@lru_cache(maxsize=None)
def _residue_graph(base: str) -> Tuple[Dict[str, int], np.ndarray]:
    """Atom index and bond-path lengths (99: none) of a nucleotide with its hydrogens (the template's bonds)."""
    t = template(base, hydrogens=True)
    names = list(t)
    xyz = np.array([t[n] for n in names])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    is_h = np.array([n.startswith("H") for n in names])
    bond = (d < 1.75) & ~np.eye(len(names), dtype=bool) & ~(is_h[:, None] & is_h[None])
    bond &= ~((is_h[:, None] | is_h[None]) & (d > 1.25))
    dist = np.where(np.eye(len(names), dtype=bool), 0, 99)
    reach = np.eye(len(names), dtype=bool)
    for k in range(1, 16):
        reach = reach | ((reach.astype(int) @ bond.astype(int)) > 0)
        dist[(dist == 99) & reach] = k
    return {n: i for i, n in enumerate(names)}, dist


def _bond_path(base: str, a: str, b: str) -> int:
    index, dist = _residue_graph(base)
    return int(dist[index[a], index[b]]) if a in index and b in index else 99


def _link_path(base1: str, a: str, base2: str, b: str) -> int:
    """Bond-path length from atom ``a`` of a nucleotide to atom ``b`` of the next one (O3'-P link)."""
    return _bond_path(base1, a, "O3'") + 1 + _bond_path(base2, "P", b)


def _base_slots(base: str) -> Tuple[str, ...]:
    """Base atoms moved with the base: heavy atoms, hydrogens, C: the virtual 'H3+' (H-bonds of C+ only)."""
    return BASE_NAMES[base] + tuple(h for h, *_ in _H_RULES[base]) + (("H3+",) if base == "C" else ())


@dataclass(frozen=True)
class _HelixFit:
    screw: _Screw
    torsions: Tuple[Tuple[float, float, float], ...]  # per strand: chi change, gamma, beta
    cost: float
    contact: float  # closest heavy-atom distance (four or more bonds apart) between the atoms of the levels
    contact_h: float  # closest H-H distance (four or more bonds apart)
    # EXPERIMENTAL_KINDS: per partner strand the change of the experimental pose (rotation vector in degrees
    # about the centre of the partner base, shift Å)
    deltas: Tuple[Tuple[float, ...], ...] = ()
    params: Tuple[float, ...] = ()  # the fitted parameters (the format of _HELIX_START)


@lru_cache(maxsize=None)
def _strand_template(kind: str, strand: int, base: str) -> Tuple[Tuple[str, Tuple[float, float, float]], ...]:
    """Nucleoside of ``base`` on strand ``strand`` of the helix ``kind``: :func:`_core`; for
    ``EXPERIMENTAL_KINDS`` with the sugar (``_RIGID``) turned about C1' onto the mean experimental sugar of
    that strand (``_EXPERIMENT``)."""
    core = _core(base)
    if kind in EXPERIMENTAL_KINDS:
        rot = _rotvec(np.array(_experiment_of(kind)["sugars"][strand]))
        c1 = core["C1'"]
        for n in _RIGID:
            core[n] = (core[n] - c1) @ rot.T + c1
    return tuple((n, tuple(x)) for n, x in core.items())


def _strand_core(kind: str, strand: int, base: str) -> Dict[str, np.ndarray]:
    return {n: np.array(x) for n, x in _strand_template(kind, strand, base)}


def _experimental_pose(kind: str, strand: int, a: str, b: str) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """Mean experimental (rotation, shift) of the strand-``strand`` nucleoside of ``b`` on the strand-1
    nucleoside of ``a`` (:func:`_strand_core`), None if ``_EXPERIMENT`` has no such level."""
    pose = _experiment_of(kind)["poses"].get((strand, a, b)) if kind in EXPERIMENTAL_KINDS else None
    return None if pose is None else (_rotvec(np.array(pose[0])), np.array(pose[1]))


def _changed_pose(kind: str, strand: int, base: str, rot: np.ndarray, shift: np.ndarray, delta
                  ) -> Tuple[np.ndarray, np.ndarray]:
    """The pose (rotation, shift) of a partner nucleoside changed by ``delta`` (rotation vector in degrees
    about the centre of the posed base, shift Å)."""
    core = _strand_core(kind, strand, base)
    centre = np.mean([core[n] for n in BASE_NAMES[base]], axis=0) @ rot.T + shift
    turn = _rotvec(np.radians(np.asarray(delta[:3], dtype=np.float64)))
    return turn @ rot, (shift - centre) @ turn.T + centre + np.asarray(delta[3:6], dtype=np.float64)


@lru_cache(maxsize=None)
def _pose(kind: str, strand: int, a: str, b: str) -> Tuple[np.ndarray, np.ndarray]:
    """(rotation, shift) placing the strand-``strand`` nucleoside of ``b`` (:func:`_strand_core`) on the
    strand-1 nucleoside of ``a`` in the canonical pair of the strand's rule: ``EXPERIMENTAL_KINDS``: the
    experimental pose as changed by the helix fit (:func:`_helix_fit`), otherwise (and for pairs without an
    experimental level) :func:`_pair_fit` (cached: do not modify)."""
    exp = _experimental_pose(kind, strand, a, b)
    if exp is None:
        return _pair_fit(_HELICES[kind][strand].rule, a, b)
    return _changed_pose(kind, strand, b, *exp, _helix_fit(_level_kind(kind, a)).deltas[strand - 1])


@lru_cache(maxsize=None)
def _reference_level(kind: str):
    """Placed nucleosides (with their hydrogens) of the reference level (4JRD frame; ``EXPERIMENTAL_KINDS``:
    the experimental poses before the fit) and the axis basis of strand 1 (cached: do not modify)."""
    strands = _HELICES[kind]
    t1 = _strand_core(kind, 0, strands[0].base)
    placed = [t1]
    for s, st in enumerate(strands[1:], start=1):
        pose = _experimental_pose(kind, s, strands[0].base, st.base)
        rot, shift = pose if pose is not None else _pair_fit(st.rule, strands[0].base, st.base)
        placed.append(_moved(_strand_core(kind, s, st.base), rot, shift))
    n = -_base_normal(t1, strands[0].base)  # strand 1 runs 5'->3' against its glycosidic normal
    e1 = _unit(np.cross(n, [1.0, 0.0, 0.0]))
    centre = np.mean([p["C1'"] for p in placed], axis=0)
    return placed, centre, n, e1, np.cross(n, e1)


def _level_atoms(placed, strands, q, screw):
    """Atoms (names, strand index, xyz) of one level of the uniform helix, phosphate oxygens and hydrogens
    included."""
    names, owner, rows = [], [], []
    for s, (core, st) in enumerate(zip(placed, strands)):
        nt = _nucleotides(*_core_arrays([core], st.base, True), *[np.array([v]) for v in q[s]])
        prev_o3 = screw.apply(nt["O3'"][0], -st.step)
        op1, op2 = _phosphate_oxygens(nt["P"][0], prev_o3, nt["O5'"][0])
        atoms = {n: x[0] for n, x in nt.items()}
        atoms.update({"OP1": op1, "OP2": op2})
        atoms.update({n: core[n] for n in _base_slots(st.base) if n != "H3+"})
        for n, x in atoms.items():
            names.append(n)
            owner.append(s)
            rows.append(x)
    return names, np.array(owner), np.array(rows)


@lru_cache(maxsize=None)
def _contact_pairs(kind: str) -> Tuple[np.ndarray, ...]:
    """Atom pairs of the uniform helix scored for contacts: (atom i of level 0, atom j, level of j (0 ..
    ``FIT_LEVELS`` - 1), closest allowed distance, both heavy?, both hydrogens?).  Pairs four or more bonds
    apart within a nucleotide and across the O3'-P link, all pairs between strands and with the levels
    farther on (pairs with the levels before are the same by the screw); the H-bonded atoms of the paired
    bases are left out."""
    strands = _HELICES[kind]
    placed = _reference_level(kind)[0]
    q = [(0.0, 58.0, 174.0)] * len(strands)
    names, owner, _ = _level_atoms(placed, strands, q, _Screw((0, 0, 0), (0, 0, 1), 30.0, 3.0))
    bases = [strands[s].base for s in owner]
    cls = np.array([_atom_class(b, a) for a, b in zip(names, bases)])
    hbonded = set()
    for s, st in enumerate(strands[1:], start=1):
        for x, y, *_ in _PAIR_HBONDS.get((st.rule, strands[0].base, st.base), ()):
            hbonded |= {((0, x), (s, y)), ((s, y), (0, x))}
    rows = []
    for i, (a, s) in enumerate(zip(names, owner)):
        for j, (b, t) in enumerate(zip(names, owner)):
            for level in (0, 1):
                if level == 0 and j <= i:
                    continue
                if s == t and level == 0:
                    path = _bond_path(bases[i], a, b)
                elif s == t and level == 1:  # O3'(level 0) -> P(level 1) or O3'(level 1) -> P(level 0)
                    path = (_link_path(bases[i], a, bases[j], b) if strands[s].step > 0
                            else _link_path(bases[j], b, bases[i], a))
                else:
                    path = 99
                if path < 4 or (level == 0 and ((s, a), (t, b)) in hbonded):
                    continue
                limit = _FIT_LIMITS[cls[i], cls[j]]
                if limit > 0:
                    rows.append((i, j, level, limit, cls[i] < 4 and cls[j] < 4, cls[i] in (4, 5) and cls[j] in (4, 5)))
    i, j, level, limit, heavy, hh = (np.array(c) for c in zip(*rows))
    far_i, far_j = np.nonzero(_FIT_LIMITS[cls[:, None], cls[None, :]] > 0)  # levels 2 ..: every pair
    far = FIT_LEVELS - 2
    hyd = np.isin(cls, (4, 5))
    return (np.concatenate([i, np.tile(far_i, far)]).astype(int), np.concatenate([j, np.tile(far_j, far)]).astype(int),
            np.concatenate([level, np.repeat(np.arange(2, FIT_LEVELS), len(far_i))]).astype(int),
            np.concatenate([limit, np.tile(_FIT_LIMITS[cls[far_i], cls[far_j]], far)]).astype(float),
            np.concatenate([heavy, np.tile((cls[far_i] < 4) & (cls[far_j] < 4), far)]).astype(bool),
            np.concatenate([hh, np.tile(hyd[far_i] & hyd[far_j], far)]).astype(bool))


def _level_distances(kind: str, placed, strands, q, screw, select: Optional[np.ndarray] = None
                     ) -> Tuple[np.ndarray, Tuple[np.ndarray, ...]]:
    """Distances of the pairs of :func:`_contact_pairs` (``select``: a mask of them) and those pairs."""
    pairs = _contact_pairs(kind)
    if select is not None:
        pairs = tuple(a[select] for a in pairs)
    i, j, level = pairs[:3]
    xyz = _level_atoms(placed, strands, q, screw)[2]
    levels = np.stack([screw.apply(xyz, k) for k in range(FIT_LEVELS)])
    return np.linalg.norm(xyz[i] - levels[level, j], axis=-1), pairs


def _restraint(value, spread: float, soft: float = 2.0) -> np.ndarray:
    """Residuals of deviations from an experimental mean: soft within ``soft`` times ``spread``, steeper
    beyond (quadratically, so that the squares are smooth)."""
    v = np.atleast_1d(np.asarray(value, dtype=np.float64)) / spread
    return 0.5 * v + np.sign(v) * np.clip(np.abs(v) - soft, 0.0, None) ** 2 * 2.5


def _level_planes(xyz: np.ndarray, mask: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Centres (..., n, 3) and unit normals (..., n, 3) of the planes through the points ``xyz`` (..., n, m,
    3) where ``mask`` (n, m) holds."""
    w = mask[..., None].astype(np.float64)
    centre = (xyz * w).sum(axis=-2) / w.sum(axis=-2)
    d = (xyz - centre[..., None, :]) * w
    normal = np.linalg.eigh(np.einsum("...mi,...mj->...ij", d, d))[1][..., 0]
    return centre, normal


def _stacking(c0: np.ndarray, n0: np.ndarray, c1: np.ndarray, n1: np.ndarray) -> np.ndarray:
    """Separation of consecutive level base planes: the centres' distance along the mean normal."""
    n1 = np.where(((n0 * n1).sum(-1) < 0)[..., None], -n1, n1)
    return np.abs(((c1 - c0) * _unit_rows(n0 + n1)).sum(-1))


def _pair_residuals(kind: str, strand: int, a: str, b: str, rot: np.ndarray, shift: np.ndarray) -> np.ndarray:
    """H-bonds of the canonical pair (rule of the strand) of ``b`` posed by (rot, shift) on ``a``:
    donor-acceptor ``HBOND`` and the donor hydrogen on the donor-acceptor line; the angle of the base planes
    within its experimental standard deviation."""
    t1 = _strand_core(kind, 0, a)
    t2 = _moved(_strand_core(kind, strand, b), rot, shift)
    n1, n2 = _base_plane(t1, a)[1], _base_plane(t2, b)[1]
    mean, sd = _experiment_of(kind)["pair_angles"][(strand, a, b)]
    tilt = math.degrees(math.atan2(np.linalg.norm(np.cross(n1, n2)), abs(float(n1 @ n2))))
    out = [_restraint(tilt - mean, sd, 1.0)]
    for x, y, side, h in _PAIR_HBONDS[(_HELICES[kind][strand].rule, a, b)]:
        don, acc, hyd = (t1[x], t2[y], t1[h]) if side == 1 else (t2[y], t1[x], t2[h])
        d = np.linalg.norm(don - acc)
        out += [_restraint(d - HBOND, 0.05), (d - np.linalg.norm(hyd - acc) - BOND_H["nh"]) / 0.05]
    return np.concatenate([np.atleast_1d(r) for r in out])


def _experiment_residuals(kind: str, p: np.ndarray, screw: _Screw, placed) -> List[np.ndarray]:
    """Restraints of an ``EXPERIMENTAL_KINDS`` fit to ``_EXPERIMENT``: the change of the step screw and of
    the poses within twice their spreads, twist, rise and stacking within their standard deviations, the
    H-bonds of every experimental level type with the fitted pose changes."""
    e = _experiment_of(kind)
    strands = _HELICES[kind]
    out = [_restraint(p[0:3], e["step_spread"][0]), _restraint(p[3:6], e["step_spread"][1]),
           _restraint(screw.twist - e["twist"][0], e["twist"][1], 1.0),
           _restraint(screw.rise - e["rise"][0], e["rise"][1], 1.0)]
    for s in range(1, len(strands)):
        delta = p[6 * s:6 * s + 6]
        out += [_restraint(delta[:3], e["pose_spread"][0]), _restraint(delta[3:], e["pose_spread"][1])]
        for (strand, a, b) in e["poses"]:
            if strand == s and a == strands[0].base:  # the level type of this helix
                out.append(_pair_residuals(kind, s, a, b, *_changed_pose(kind, s, b, *_experimental_pose(kind, s, a, b),
                                                                            delta)))
    base = np.array([c[n] for c, st in zip(placed, strands) for n in BASE_NAMES[st.base]])
    c, n = _level_planes(np.stack([base, screw.apply(base, 1)]), np.ones((2, len(base)), dtype=bool))
    out.append(_restraint(_stacking(c[:1], n[:1], c[1:], n[1:]) - e["stacking"][0], e["stacking"][1], 1.0))
    return out


def _fit_residuals(kind: str, p: np.ndarray, select: Optional[np.ndarray] = None) -> np.ndarray:
    """Residuals of the helix fit (:func:`_helix_fit`); ``select``: the contact pairs scored (a mask of
    :func:`_contact_pairs`, None: all)."""
    strands = _HELICES[kind]
    screw, q, placed = _unpack_fit(kind, p)
    smooth = kind in EXPERIMENTAL_KINDS or kind == "hh"
    out = []
    for core, st, qs in zip(placed, strands, q):
        here = _nucleotides(*_core_arrays([core], st.base), *[np.array([v]) for v in qs])
        names = list(here)
        moved = screw.apply(np.concatenate([here[k] for k in names]), st.step)
        there = {k: moved[i:i + 1] for i, k in enumerate(names)}
        out += [_link_residuals(here, there, smooth), _torsion_priors(*[np.array([v]) for v in qs], smooth=smooth)]
    if kind in EXPERIMENTAL_KINDS:
        out += _experiment_residuals(kind, p, screw, placed)
    elif kind != "hh":
        twist, rise = _SCREW_PRIOR[kind]
        out.append(np.array([p[2] / 25.0, p[3] / 25.0, (p[4] - twist) / 12.0, (p[5] - rise) / 0.3]))
    d, (_i, _j, _lv, limit, *_x) = _level_distances(kind, placed, strands, q, screw, select)
    out.append(np.clip(limit - d, 0.0, None) / _FIT_CONTACT_WEIGHT)
    return np.concatenate(out)


def _screw_of(rot: np.ndarray, shift: np.ndarray) -> _Screw:
    """The screw of the rigid move x -> rot x + shift (``_Screw`` turns by -twist about its axis)."""
    w = np.array([rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]])
    u = _unit(w)
    twist = math.degrees(math.atan2(0.5 * float(np.linalg.norm(w)), 0.5 * (float(np.trace(rot)) - 1.0)))
    rise = float(shift @ u)
    origin = np.linalg.lstsq(np.eye(3) - rot, shift - rise * u, rcond=None)[0]
    origin = origin - (origin @ u) * u  # the point of the axis nearest the origin of the frame
    return _Screw(tuple(float(v) for v in origin), tuple(float(v) for v in -u), twist, rise)


def _unpack_fit(kind: str, p: np.ndarray):
    """(screw, torsions per strand, placed nucleosides of the reference level) of fit parameters ``p``."""
    if kind == "hh":  # the 4JRD helix: axis z through the origin of the 4JRD frame
        return (_Screw((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), JRD_TWIST, JRD_RISE), [p[0:3], p[0:3]],
                _reference_level(kind)[0])
    strands = _HELICES[kind]
    placed, centre, n, e1, e2 = _reference_level(kind)
    if kind in EXPERIMENTAL_KINDS:
        rot, shift = _experiment_of(kind)["step"]
        screw = _screw_of(_rotvec(np.radians(p[:3])) @ _rotvec(np.array(rot)), np.array(shift) + p[3:6])
        placed = [placed[0]] + [_moved(_strand_core(kind, s, st.base), *_changed_pose(
            kind, s, st.base, *_experimental_pose(kind, s, strands[0].base, st.base), p[6 * s:6 * s + 6]))
            for s, st in enumerate(strands[1:], start=1)]
        first = 6 * len(strands)
        return screw, [p[first + 3 * s:first + 3 + 3 * s] for s in range(len(strands))], placed
    x, y, tx, ty, tw, rise = p[:6]
    axis = _turn_matrix(e1, tx) @ _turn_matrix(e2, ty) @ n
    q = [p[6 + 3 * s:9 + 3 * s] for s in range(len(strands))]
    return _Screw(tuple(centre + x * e1 + y * e2), tuple(axis), float(tw), float(rise)), q, placed


def _fit_distances(kind: str, p: np.ndarray) -> Tuple[np.ndarray, Tuple[np.ndarray, ...]]:
    screw, q, placed = _unpack_fit(kind, p)
    return _level_distances(kind, placed, _HELICES[kind], q, screw)


def _closest_contact(kind: str, p: np.ndarray) -> Tuple[float, float]:
    """(closest heavy-atom distance, closest H-H distance) of the scored pairs of the reference helix
    (``FIT_LEVELS`` levels)."""
    d, (_i, _j, _lv, _limit, heavy, hh) = _fit_distances(kind, p)
    return float(d[heavy].min()), float(d[hh].min())


def _solve_fit(kind: str, p, rounds: int = 6) -> Tuple[np.ndarray, float]:
    """Least squares of the helix fit from ``p`` (the contact pairs within ``_FIT_PAIR_CUTOFF`` over
    ``FIT_LEVELS`` levels, refreshed between solves): (parameters, cost)."""
    from scipy.optimize import least_squares

    p = np.array(p, dtype=np.float64)
    tight = 1e-10 if kind in EXPERIMENTAL_KINDS or kind == "hh" else 1e-8
    for _round in range(rounds):
        select = _fit_distances(kind, p)[0] < _FIT_PAIR_CUTOFF
        sol = least_squares(lambda x: _fit_residuals(kind, x, select), p, x_scale=_fit_scale(kind), ftol=tight,
                            xtol=tight, gtol=tight)
        p = sol.x
        d, pairs = _fit_distances(kind, p)
        if not (~select & (d < pairs[3] + 1.0)).any():  # no unscored pair near contact
            break
    return p, float(sol.cost)


@lru_cache(maxsize=None)
def _helix_fit(kind: str) -> _HelixFit:
    """Uniform helix of ``kind`` (``_HELICES``): the screw and per-strand backbone torsions that close the
    O3'-P links of the reference level repeated by the screw, without contacts (``CONTACT_FIT``, hydrogens
    included) within a nucleotide, between levels or strands over ``FIT_LEVELS`` levels (MDATK-BUG-109);
    least squares (:func:`_solve_fit`) from ``_HELIX_START`` (hh: the 4JRD screw, torsions only).
    ``EXPERIMENTAL_KINDS``: the experimental step screw, partner poses and sugars (``_EXPERIMENT``),
    restrained to their spreads, with the pairs' H-bonds and the stacking of the levels; their fits are
    precomputed (``_HELIX_START``, from ``tools/derive_hoogsteen_geometry.py --fit``: the same model on
    every machine, no solve at run time)."""
    if kind in EXPERIMENTAL_KINDS:
        p = np.array(_HELIX_START[kind], dtype=np.float64)
        r = _fit_residuals(kind, p, _fit_distances(kind, p)[0] < _FIT_PAIR_CUTOFF)
        cost = 0.5 * float(r @ r)
    else:
        p, cost = _solve_fit(kind, _HELIX_START[kind])
    screw, q, _placed = _unpack_fit(kind, p)
    n_s = len(_HELICES[kind])
    deltas = (tuple(tuple(float(v) for v in p[6 * s:6 * s + 6]) for s in range(1, n_s))
              if kind in EXPERIMENTAL_KINDS else ())
    return _HelixFit(screw, tuple(tuple(float(v) for v in qs) for qs in q), cost,
                     *_closest_contact(kind, p), deltas, tuple(float(v) for v in p))


def _fit_scale(kind: str) -> np.ndarray:
    if kind == "hh":
        return np.array([10.0, 10.0, 10.0])
    n_s = len(_HELICES[kind])
    if kind in EXPERIMENTAL_KINDS:
        return np.array([2.0, 2.0, 2.0, 0.3, 0.3, 0.3] * n_s + [10.0] * 3 * n_s)
    return np.array([1.0, 1.0, 5.0, 5.0, 5.0, 0.3] + [10.0] * 3 * n_s)


_STRAND_NAMES = ("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'") + _SUGAR_H + (
    "H5'", "H5''")
_BASE_SLOTS = 15  # most base atoms with hydrogens (G)
_BASE_CODE = {"A": 0, "C": 1, "G": 2, "U": 3}
LEVEL_MOVE = (10.0, 0.8)  # degrees, Å: scale of the rigid level moves of the strand closure
_CLOSE_CUTOFF = 3.8  # Å, atom pairs scored for contacts by the closure (refreshed between passes)
# continuation stages of the closure (weight of the link terms, contact weight Å per unit), each solved to
# convergence (_CLOSE_TOL, at most _CLOSE_EVALUATIONS evaluations) with the contact pairs refreshed
_CLOSE_STAGES = ((1.0, 0.01),)
_CLOSE_TOL = 1e-9
_CLOSE_REPORT_RAMP, _CLOSE_REPORT_STIFF = 0.03, 2e-4  # Å, Å^2: the steeper contact term near the reported limits
_CLOSE_SOLVER = "lsmr"  # trust-region subproblems: "exact" (dense) or "lsmr"
_FD_STEP = 1e-7  # relative forward-difference step of the closure Jacobian
_CLOSE_SCALE = (3.0, 0.2, 10.0)  # degrees, Å, degrees: variable scales of the closure (level turn, shift, torsions)
_CLOSE_EVALUATIONS = 400
_CLOSE_LSMR = {"atol": 1e-10, "btol": 1e-10}  # trust-region subproblem tolerances
# the closure of the other kinds (_close_levels_legacy, MDATK 0.1.2): passes (contact weight, evaluations), the
# contact pairs refreshed before each pass, passes after the second only while contacts or link gaps remain
_CLOSE_PASSES = ((0.02, 40), (0.02, 40), (0.01, 40), (0.01, 40))
_LEGACY_LSMR = {"atol": 1e-5, "btol": 1e-5}


def _phosphate_oxygens_many(p: np.ndarray, o3: np.ndarray, o5: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """:func:`_phosphate_oxygens` for arrays (n, 3)."""
    u1, u2 = _unit_rows(o3 - p), _unit_rows(o5 - p)
    bis, perp = -_unit_rows(u1 + u2), _unit_rows(_cross(u1, u2))
    half = math.radians(_GEOM["OP-P-OP"] / 2)
    a = p + _GEOM["P-OP"] * (math.cos(half) * bis + math.sin(half) * perp)
    b = p + _GEOM["P-OP"] * (math.cos(half) * bis - math.sin(half) * perp)
    swap = (_cross(a - p, b - p) * (o5 - p)).sum(-1) > 0  # chiral volume (P; O5', a, b) > 0
    a2 = np.where(swap[..., None], b, a)
    b2 = np.where(swap[..., None], a, b)
    return a2, b2


@lru_cache(maxsize=None)
def _slot_table(base: str) -> Tuple[Tuple[str, ...], np.ndarray, np.ndarray]:
    """Atom slots of a nucleotide in :func:`_close_levels` (``_STRAND_NAMES``, then the base slots padded
    with ''), their atom classes and the pairs scored within the nucleotide (symmetric): four or more bonds
    apart and not both on the sugar ring or both on the base (rigid)."""
    names = _STRAND_NAMES + _base_slots(base)
    names += ("",) * (len(_STRAND_NAMES) + _BASE_SLOTS - len(names))
    cls = np.array([_atom_class(base, n) for n in names])
    rigid, ring = set(_RIGID) | {"C1'"}, set(_base_slots(base))
    inside = np.zeros((len(names), len(names)), dtype=bool)
    for i, a in enumerate(names):
        for k in range(i + 1, len(names)):
            b = names[k]
            if 6 in (cls[i], cls[k]) or {a, b} <= rigid or {a, b} <= ring:
                continue
            inside[i, k] = inside[k, i] = _bond_path(base, a, b) >= 4
    return names, cls, inside


@lru_cache(maxsize=None)
def _contact_tables() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """By base (``_BASE_CODE``): slot classes (4, m), slot pairs scored within a nucleotide (4, m, m) and
    across the O3'-P link of two consecutive nucleotides, 5' one first (4, 4, m, m: four or more bonds apart)."""
    tables = [_slot_table(b) for b in "ACGU"]
    link = np.zeros((4, 4) + tables[0][2].shape, dtype=bool)
    for x, b1 in enumerate("ACGU"):
        for y, b2 in enumerate("ACGU"):
            n1, c1, _ = tables[x]
            n2, c2, _ = tables[y]
            link[x, y] = [[c1[i] != 6 and c2[k] != 6 and _link_path(b1, a, b2, b) >= 4 for k, b in enumerate(n2)]
                          for i, a in enumerate(n1)]
    return np.array([t[1] for t in tables]), np.array([t[2] for t in tables]), link


def _span_pattern(lo: np.ndarray, hi: np.ndarray, block: int) -> Tuple[np.ndarray, np.ndarray]:
    """(rows, columns) of the Jacobian entries of residuals that depend on the variable blocks lo..hi."""
    lo, hi = np.asarray(lo, dtype=int), np.asarray(hi, dtype=int)
    width = (hi - lo + 1) * block
    rows = np.repeat(np.arange(len(lo)), width)
    cols = np.repeat(lo * block, width) + np.arange(width.sum()) - np.repeat(np.cumsum(width) - width, width)
    return rows, cols


def _span_sparsity(lo: np.ndarray, hi: np.ndarray, block: int, levels: int):
    """Jacobian sparsity of residuals that depend on the variable blocks lo..hi (inclusive)."""
    from scipy.sparse import csr_matrix

    rows, cols = _span_pattern(lo, hi, block)
    return csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(len(lo), levels * block))


def _banded_jacobian(batch: Callable[[np.ndarray], np.ndarray], x: np.ndarray, r0: np.ndarray, lo: np.ndarray,
                     hi: np.ndarray, block: int):
    """Forward-difference Jacobian (sparse) of residuals that depend on the variable blocks lo..hi: the
    variables of blocks ``span`` apart are stepped together, all in one call of ``batch`` (rows of
    parameter vectors -> rows of residuals)."""
    from scipy.sparse import csr_matrix

    levels = len(x) // block
    span = int((np.asarray(hi) - np.asarray(lo)).max(initial=0)) + 1
    col_level = np.arange(len(x)) // block
    group = (col_level % span) * block + np.arange(len(x)) % block
    groups = min(span, levels) * block
    h = _FD_STEP * np.maximum(1.0, np.abs(x))
    steps = np.tile(x, (groups, 1))
    steps[group, np.arange(len(x))] += h
    h = (x + h) - x  # the steps as represented
    diff = batch(steps) - r0[None]
    rows, cols = _span_pattern(lo, hi, block)
    return csr_matrix((diff[group[cols], rows] / h[cols], (rows, cols)), shape=(len(r0), len(x)))


def _close_levels(placed: Sequence[Sequence[Dict[str, np.ndarray]]], bases: Sequence[str], steps: Sequence[int],
                  start: Sequence[np.ndarray], stacking: Optional[Tuple[float, float]] = None
                  ) -> Tuple[List[np.ndarray], List[List[Dict[str, np.ndarray]]]]:
    """Backbones of the strands of a helix whose levels are not all alike (other pairs, mismatches).

    ``placed[s][k]``: nucleoside (with hydrogens) of strand s at level k, posed on the strand-1 nucleoside of
    its level (:func:`_level_pose`); ``bases[s]``: the bases of strand s by level; ``steps[s]``: +1 for a
    strand running 5'->3' with the levels, -1 against them; ``start[s]``: torsions (n, 3) by level (chi
    change, gamma, beta).  Every level moves as one rigid body, so the pairs keep their H-bonds and
    coplanar bases, and every nucleotide gets its own torsions.  Least squares over the level moves and the
    torsions: O3'-P link geometry and staggered epsilon / zeta / alpha of every strand (smooth torsion
    terms, :func:`_pull`), torsions near the 4JRD values with chi in ``CHI_RANGE``, small level moves
    (``LEVEL_MOVE``), contacts (``CONTACT_FIT``, hydrogens included) within nucleotides, between strands and
    between levels and, with ``stacking`` (mean, standard deviation Å), the separation of the base planes
    of consecutive levels (MDATK-BUG-107).  A continuation (MDATK-BUG-110): from the uniform helix the link
    terms are switched on in stages (``_CLOSE_STAGES``), each solved to convergence with the contact pairs
    refreshed; every term is smooth and the Jacobian is a fixed forward difference, so that the result is
    a smooth function of the start, reproducible across machines and linear-algebra kernels.  Sparse: each
    term couples a few neighbouring levels.  Returns (torsions per strand by level, moved nucleosides per
    strand by level)."""
    from scipy.optimize import least_squares
    from scipy.spatial import cKDTree

    n_s, n = len(placed), len(placed[0])
    width = 6 + 3 * n_s  # variables per level: rotation (degrees), shift (Å), torsions of each strand
    arrays = [_core_arrays(p, b, True) for p, b in zip(placed, bases)]
    base_xyz = np.full((n_s, n, _BASE_SLOTS, 3), 1e4)
    heavy_base = np.zeros((n_s, n, _BASE_SLOTS), dtype=bool)
    for s in range(n_s):
        for k, (core, b) in enumerate(zip(placed[s], bases[s])):
            base_xyz[s, k, :len(_base_slots(b))] = [core[x] for x in _base_slots(b)]
            heavy_base[s, k, :len(BASE_NAMES[b])] = True
    plane_mask = heavy_base.transpose(1, 0, 2).reshape(n, -1)  # base heavy atoms of each level
    centre = np.mean([a[0] for a in arrays], axis=0)  # mean C1' of each level
    order = [np.arange(n) if st > 0 else np.arange(n)[::-1] for st in steps]
    codes = np.array([[_BASE_CODE[b] for b in bs] for bs in bases])
    cls_tab, inside_tab, link_tab = _contact_tables()
    n_atoms = len(_STRAND_NAMES) + _BASE_SLOTS
    cls = cls_tab[codes].ravel()
    atom_s, atom_k, atom_i = np.unravel_index(np.arange(n_s * n * n_atoms), (n_s, n, n_atoms))
    step_of = np.asarray(steps)

    def build(x):
        """Nucleotides, all atoms (..., N, 3) and the base atoms by level (..., n, m, 3) of parameter
        vectors x (..., n * width)."""
        v = x.reshape(x.shape[:-1] + (n, width))
        rot = _rotvecs(np.radians(v[..., 0:3]))
        shift = centre + v[..., 3:6]

        def move(y):  # y (n, m, 3), one level per row
            return np.einsum("...nij,nmj->...nmi", rot, y - centre[:, None]) + shift[..., None, :]

        nts, atoms, moved_bases = [], [], []
        for s, (c1, glyco, sugar) in enumerate(arrays):
            q = v[..., 6 + 3 * s:9 + 3 * s]
            nt = _nucleotides(move(c1[:, None])[..., 0, :], move(glyco[:, None])[..., 0, :], move(sugar),
                              q[..., 0], q[..., 1], q[..., 2])
            o = order[s]
            prev = np.empty(nt["O3'"].shape)
            prev[..., o[1:], :] = nt["O3'"][..., o[:-1], :]
            prev[..., o[0], :] = _place_many(nt["C5'"][..., o[0], :], nt["O5'"][..., o[0], :], nt["P"][..., o[0], :],
                                             LINK, _GEOM["O3'-P-O5'"], np.full(x.shape[:-1], _TORSIONS["alpha"]))
            nt["OP1"], nt["OP2"] = _phosphate_oxygens_many(nt["P"], prev, nt["O5'"])
            nts.append(nt)
            moved_bases.append(move(base_xyz[s]))
            atoms.append(np.concatenate([np.stack([nt[a] for a in _STRAND_NAMES], axis=-2), moved_bases[-1]],
                                        axis=-2))
        xyz = np.stack(atoms, axis=-4).reshape(x.shape[:-1] + (-1, 3))
        level_bases = np.stack(moved_bases, axis=-3).reshape(x.shape[:-1] + (n, -1, 3))
        return nts, xyz, level_bases

    pairs: Dict[str, np.ndarray] = {}

    def candidates(x, cutoff):
        """Atom pairs within ``cutoff``: not in the same rigid part, four or more bonds apart."""
        xyz = build(x)[1]
        real = np.nonzero(cls != 6)[0]
        found = cKDTree(xyz[real]).query_pairs(cutoff, output_type="ndarray")
        p, q = real[found[:, 0]], real[found[:, 1]]
        sp, kp, ip, sq, kq, iq = atom_s[p], atom_k[p], atom_i[p], atom_s[q], atom_k[q], atom_i[q]
        keep = (kp != kq) | (sp != sq) & ((ip < len(_STRAND_NAMES)) | (iq < len(_STRAND_NAMES)))
        same = (sp == sq) & (kp == kq)
        keep[same] = inside_tab[codes[sp[same], kp[same]], ip[same], iq[same]]
        linked = (sp == sq) & (kq - kp == step_of[sp])  # q follows p on its strand
        keep[linked] = link_tab[codes[sp[linked], kp[linked]], codes[sq[linked], kq[linked]], ip[linked], iq[linked]]
        linked = (sp == sq) & (kp - kq == step_of[sp])  # p follows q
        keep[linked] = link_tab[codes[sq[linked], kq[linked]], codes[sp[linked], kp[linked]], iq[linked], ip[linked]]
        limit = _FIT_LIMITS[cls[p], cls[q]]
        keep &= limit > 0
        # levels each pair depends on: its two atoms, and the previous O3' for the phosphate oxygens
        ext_p = np.clip(np.where((ip == 1) | (ip == 2), kp - step_of[sp], kp), 0, n - 1)
        ext_q = np.clip(np.where((iq == 1) | (iq == 2), kq - step_of[sq], kq), 0, n - 1)
        lo = np.minimum(np.minimum(kp, kq), np.minimum(ext_p, ext_q))
        hi = np.maximum(np.maximum(kp, kq), np.maximum(ext_p, ext_q))
        margin = limit - _REPORT_LIMITS[cls[p], cls[q]]
        return dict(p=p[keep], q=q[keep], limit=limit[keep], margin=margin[keep], lo=lo[keep], hi=hi[keep])

    def violations(xyz, found):
        d = xyz[..., found["p"], :] - xyz[..., found["q"], :]
        return found["limit"] - np.sqrt((d * d).sum(-1))

    def residuals(x, link_weight, contact_weight):
        v = x.reshape(x.shape[:-1] + (n, width))
        nts, xyz, level_bases = build(x)
        out = [link_weight * _link_residuals({k: a[..., o[:-1], :] for k, a in nt.items()},
                                             {k: a[..., o[1:], :] for k, a in nt.items()}, smooth=True)
               for nt, o in zip(nts, order)]
        out += [_torsion_priors(v[..., 6 + 3 * s], v[..., 7 + 3 * s], v[..., 8 + 3 * s], smooth=True)
                for s in range(n_s)]
        over = violations(xyz, pairs)
        # contacts: linear in the overlap with the fit limit, and steeply (quadratically, smooth) from
        # _CLOSE_REPORT_RAMP Å before the reported limit on
        out += [(v[..., 0:3] / LEVEL_MOVE[0]).reshape(x.shape[:-1] + (-1,)),
                (v[..., 3:6] / LEVEL_MOVE[1]).reshape(x.shape[:-1] + (-1,)),
                np.clip(over, 0.0, None) / contact_weight
                + np.clip(over - pairs["margin"] + _CLOSE_REPORT_RAMP, 0.0, None) ** 2 / _CLOSE_REPORT_STIFF]
        if stacking is not None and n > 1:
            c, normal = _level_planes(level_bases, plane_mask)
            out.append(_restraint(_stacking(c[..., :-1, :], normal[..., :-1, :], c[..., 1:, :], normal[..., 1:, :])
                                  - stacking[0], stacking[1]))
        return np.concatenate(out, axis=-1)

    # level span of every residual (the Jacobian pattern): link terms (13 per link), torsion priors (6 per
    # nucleotide), level moves (6 per level), contacts (refreshed), stacking (per step)
    link_lo, link_hi = [], []
    for o in order:
        a, b = np.minimum(o[:-1], o[1:]), np.maximum(o[:-1], o[1:])
        link_lo += list(a) * 13
        link_hi += list(b) * 13
    fixed_lo = link_lo + list(range(n)) * 6 * n_s + list(np.repeat(np.arange(n), 3)) * 2
    fixed_hi = link_hi + list(range(n)) * 6 * n_s + list(np.repeat(np.arange(n), 3)) * 2
    stack_lo, stack_hi = (list(range(n - 1)), list(range(1, n))) if stacking is not None and n > 1 else ([], [])
    scale = np.tile([_CLOSE_SCALE[0]] * 3 + [_CLOSE_SCALE[1]] * 3 + [_CLOSE_SCALE[2]] * 3 * n_s, n)

    def solve(x, link_weight, contact_weight):
        lo = np.array(fixed_lo + list(pairs["lo"]) + stack_lo, dtype=int)
        hi = np.array(fixed_hi + list(pairs["hi"]) + stack_hi, dtype=int)

        exact = _CLOSE_SOLVER == "exact"

        def jac(y, *args):
            j = _banded_jacobian(lambda ys: residuals(ys, *args), y, residuals(y, *args), lo, hi, width)
            return j.toarray() if exact else j

        return least_squares(residuals, x, jac=jac, max_nfev=_CLOSE_EVALUATIONS, ftol=_CLOSE_TOL, xtol=_CLOSE_TOL,
                             gtol=_CLOSE_TOL, x_scale=scale, args=(link_weight, contact_weight),
                             tr_solver=_CLOSE_SOLVER, tr_options={} if exact else _CLOSE_LSMR).x

    x = np.concatenate([np.zeros((n, 6))] + [np.asarray(q, dtype=np.float64).reshape(n, 3) for q in start],
                       axis=1).ravel()
    for link_weight, contact_weight in _CLOSE_STAGES:
        pairs.update(candidates(x, _CLOSE_CUTOFF))
        for _round in range(4):  # until no pair outside the scored ones comes near contact
            x = solve(x, link_weight, contact_weight)
            found = candidates(x, _CLOSE_CUTOFF)
            known = set(zip(pairs["p"].tolist(), pairs["q"].tolist()))
            new = np.array([(a, b) not in known for a, b in zip(found["p"].tolist(), found["q"].tolist())], dtype=bool)
            near = violations(build(x)[1], found) > -0.5
            pairs.update(found)
            if not (new & near).any():
                break
    v = x.reshape(n, width)
    rot = _rotvecs(np.radians(v[:, 0:3]))
    moved = [[{a: (y - centre[k]) @ rot[k].T + centre[k] + v[k, 3:6] for a, y in core.items()}
              for k, core in enumerate(strand)] for strand in placed]
    return [v[:, 6 + 3 * s:9 + 3 * s] for s in range(n_s)], moved


def _close_levels_legacy(placed: Sequence[Sequence[Dict[str, np.ndarray]]], bases: Sequence[str], steps: Sequence[int],
                  start: Sequence[np.ndarray]) -> Tuple[List[np.ndarray], List[List[Dict[str, np.ndarray]]]]:
    """The strand closure of MDATK 0.1.2, kept unchanged for the kinds outside ``EXPERIMENTAL_KINDS`` and hh
    (reverse-wc, reverse-hoogsteen, the purine-motif triplex), whose converged closures (:func:`_close_levels`)
    trade contacts against link gaps in some mixed sequences.  Passes of at most 40 evaluations: not
    converged, so its results depend on the arithmetic (MDATK-BUG-110).

    Backbones of the strands of a helix whose levels are not all alike (other pairs, mismatches).

    ``placed[s][k]``: nucleoside (with hydrogens) of strand s at level k, posed on the strand-1 nucleoside of
    its level (:func:`_level_pose`); ``bases[s]``: the bases of strand s by level; ``steps[s]``: +1 for a
    strand running 5'->3' with the levels, -1 against them; ``start[s]``: torsions (n, 3) by level (chi
    change, gamma, beta).  Every level moves as one rigid body, so the pairs keep their H-bonds and
    coplanar bases, and every nucleotide gets its own torsions.  Least squares over the level moves and the
    torsions: O3'-P link geometry and staggered epsilon / zeta / alpha of every strand, torsions near the
    4JRD values with chi in ``CHI_RANGE``, small level moves (``LEVEL_MOVE``) and contacts (``CONTACT_FIT``,
    hydrogens included) within nucleotides, between strands and between levels.  Sparse: each term couples
    at most four neighbouring levels.  Returns (torsions per strand by level, moved nucleosides per strand
    by level)."""
    from scipy.optimize import least_squares
    from scipy.spatial import cKDTree

    n_s, n = len(placed), len(placed[0])
    width = 6 + 3 * n_s  # variables per level: rotation (degrees), shift (Å), torsions of each strand
    arrays = [_core_arrays(p, b, True) for p, b in zip(placed, bases)]
    base_xyz = np.full((n_s, n, _BASE_SLOTS, 3), 1e4)
    for s in range(n_s):
        for k, (core, b) in enumerate(zip(placed[s], bases[s])):
            base_xyz[s, k, :len(_base_slots(b))] = [core[x] for x in _base_slots(b)]
    centre = np.mean([a[0] for a in arrays], axis=0)  # mean C1' of each level
    order = [np.arange(n) if st > 0 else np.arange(n)[::-1] for st in steps]
    codes = np.array([[_BASE_CODE[b] for b in bs] for bs in bases])
    cls_tab, inside_tab, link_tab = _contact_tables()
    n_atoms = len(_STRAND_NAMES) + _BASE_SLOTS
    cls = cls_tab[codes].ravel()
    atom_s, atom_k, atom_i = np.unravel_index(np.arange(n_s * n * n_atoms), (n_s, n, n_atoms))
    step_of = np.asarray(steps)

    def build(x):
        v = x.reshape(n, width)
        rot = _rotvecs(np.radians(v[:, 0:3]))

        def move(y):
            return np.einsum("nij,nmj->nmi", rot, y - centre[:, None]) + centre[:, None] + v[:, None, 3:6]

        nts, atoms = [], []
        for s, (c1, glyco, sugar) in enumerate(arrays):
            q = v[:, 6 + 3 * s:9 + 3 * s]
            nt = _nucleotides(move(c1[:, None])[:, 0], move(glyco[:, None])[:, 0], move(sugar), q[:, 0], q[:, 1],
                              q[:, 2])
            o = order[s]
            prev = np.empty((n, 3))
            prev[o[1:]] = nt["O3'"][o[:-1]]
            prev[o[0]] = _place(nt["C5'"][o[0]], nt["O5'"][o[0]], nt["P"][o[0]], LINK, _GEOM["O3'-P-O5'"],
                                _TORSIONS["alpha"])
            nt["OP1"], nt["OP2"] = _phosphate_oxygens_many(nt["P"], prev, nt["O5'"])
            nts.append(nt)
            atoms.append(np.concatenate([np.stack([nt[a] for a in _STRAND_NAMES], axis=1), move(base_xyz[s])], axis=1))
        return nts, np.array(atoms).reshape(-1, 3)

    pairs: Dict[str, np.ndarray] = {}

    def candidates(x, cutoff):
        """Atom pairs within ``cutoff``: not in the same rigid part, four or more bonds apart."""
        xyz = build(x)[1]
        real = np.nonzero(cls != 6)[0]
        found = cKDTree(xyz[real]).query_pairs(cutoff, output_type="ndarray")
        p, q = real[found[:, 0]], real[found[:, 1]]
        sp, kp, ip, sq, kq, iq = atom_s[p], atom_k[p], atom_i[p], atom_s[q], atom_k[q], atom_i[q]
        keep = (kp != kq) | (sp != sq) & ((ip < len(_STRAND_NAMES)) | (iq < len(_STRAND_NAMES)))
        same = (sp == sq) & (kp == kq)
        keep[same] = inside_tab[codes[sp[same], kp[same]], ip[same], iq[same]]
        linked = (sp == sq) & (kq - kp == step_of[sp])  # q follows p on its strand
        keep[linked] = link_tab[codes[sp[linked], kp[linked]], codes[sq[linked], kq[linked]], ip[linked], iq[linked]]
        linked = (sp == sq) & (kp - kq == step_of[sp])  # p follows q
        keep[linked] = link_tab[codes[sq[linked], kq[linked]], codes[sp[linked], kp[linked]], iq[linked], ip[linked]]
        limit = _FIT_LIMITS[cls[p], cls[q]]
        keep &= limit > 0
        # levels each pair depends on: its two atoms, and the previous O3' for the phosphate oxygens
        ext_p = np.clip(np.where((ip == 1) | (ip == 2), kp - step_of[sp], kp), 0, n - 1)
        ext_q = np.clip(np.where((iq == 1) | (iq == 2), kq - step_of[sq], kq), 0, n - 1)
        lo = np.minimum(np.minimum(kp, kq), np.minimum(ext_p, ext_q))
        hi = np.maximum(np.maximum(kp, kq), np.maximum(ext_p, ext_q))
        pairs.update(p=p[keep], q=q[keep], limit=limit[keep], lo=lo[keep], hi=hi[keep])

    def violations(xyz):
        return pairs["limit"] - np.linalg.norm(xyz[pairs["p"]] - xyz[pairs["q"]], axis=-1)

    def residuals(x, weight):
        v = x.reshape(n, width)
        nts, xyz = build(x)
        out = [_link_residuals({k: a[o[:-1]] for k, a in nt.items()}, {k: a[o[1:]] for k, a in nt.items()})
               for nt, o in zip(nts, order)]
        out += [_torsion_priors(v[:, 6 + 3 * s], v[:, 7 + 3 * s], v[:, 8 + 3 * s]) for s in range(n_s)]
        out += [(v[:, 0:3] / LEVEL_MOVE[0]).ravel(), (v[:, 3:6] / LEVEL_MOVE[1]).ravel(),
                np.clip(violations(xyz), 0.0, None) / weight]
        return np.concatenate(out)

    def solve(x, weight, evaluations):
        lo, hi = [], []  # level span of every residual
        for o in order:
            a, b = np.minimum(o[:-1], o[1:]), np.maximum(o[:-1], o[1:])
            lo += list(a) * 6
            hi += list(b) * 6
        lo += list(range(n)) * 4 * n_s
        hi += list(range(n)) * 4 * n_s
        lo += list(np.repeat(np.arange(n), 3)) * 2
        hi += list(np.repeat(np.arange(n), 3)) * 2
        lo += list(pairs["lo"])
        hi += list(pairs["hi"])
        scale = np.tile([3.0, 3.0, 3.0, 0.2, 0.2, 0.2] + [10.0] * 3 * n_s, n)
        return least_squares(residuals, x, jac_sparsity=_span_sparsity(lo, hi, width, n), max_nfev=evaluations,
                             ftol=1e-6, x_scale=scale, args=(weight,), tr_options=_LEGACY_LSMR).x

    x0 = np.concatenate([np.zeros((n, 6))] + [np.asarray(q, dtype=np.float64).reshape(n, 3) for q in start],
                        axis=1).ravel()
    # contacts within _CLOSE_CUTOFF are scored; short passes with fresh pairs keep atoms from passing
    # through each other, later ones weigh contacts more
    def done(x):
        nts, xyz = build(x)
        gaps = [np.abs(np.linalg.norm(nt["O3'"][o[:-1]] - nt["P"][o[1:]], axis=-1) - LINK) for nt, o in zip(nts, order)]
        return violations(xyz).max(initial=-1.0) <= 0.05 and np.concatenate(gaps).max(initial=0.0) <= 0.05

    x = x0
    for k, (weight, evaluations) in enumerate(_CLOSE_PASSES):
        candidates(x, _CLOSE_CUTOFF)
        if k >= 2 and done(x):
            break
        x = solve(x, weight, evaluations)
    v = x.reshape(n, width)
    rot = _rotvecs(np.radians(v[:, 0:3]))
    moved = [[{a: (y - centre[k]) @ rot[k].T + centre[k] + v[k, 3:6] for a, y in core.items()}
              for k, core in enumerate(strand)] for strand in placed]
    return [v[:, 6 + 3 * s:9 + 3 * s] for s in range(n_s)], moved




def _phosphate_oxygens(p: np.ndarray, o3: np.ndarray, o5: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """OP1, OP2 on the bisector plane of O3'-P-O5' (prochiral names of a D-nucleotide as in wwPDB)."""
    u1, u2 = _unit(o3 - p), _unit(o5 - p)
    bis, perp = -_unit(u1 + u2), _unit(np.cross(u1, u2))
    half = math.radians(_GEOM["OP-P-OP"] / 2)
    a = p + _GEOM["P-OP"] * (math.cos(half) * bis + math.sin(half) * perp)
    b = p + _GEOM["P-OP"] * (math.cos(half) * bis - math.sin(half) * perp)
    if pdbtools.chiral_volume(p, o5, a, b) > 0:
        a, b = b, a
    return a, b


def _strand_heavy(placed: Sequence[Dict[str, np.ndarray]], bases: str, q: np.ndarray
                  ) -> List[Dict[str, np.ndarray]]:
    """Atoms of a strand (5'->3', hydrogens included) from placed nucleosides and backbone torsions; the 5'
    residue gets P/OP1/OP2 towards a virtual O3' (used for a 5'-phosphate) stored as '_prev'."""
    nt = _nucleotides(*_core_arrays(placed, bases, True), q[:, 0], q[:, 1], q[:, 2])
    out: List[Dict[str, np.ndarray]] = []
    for j, (core, base) in enumerate(zip(placed, bases)):
        heavy = {n: core[n] for n in _base_slots(base) if n != "H3+"}
        heavy.update({n: x[j] for n, x in nt.items()})
        prev = out[-1]["O3'"] if out else _place(heavy["C5'"], heavy["O5'"], heavy["P"], LINK,
                                                   _GEOM["O3'-P-O5'"], _TORSIONS["alpha"])
        heavy["OP1"], heavy["OP2"] = _phosphate_oxygens(heavy["P"], prev, heavy["O5'"])
        heavy["_prev"] = prev
        out.append(heavy)
    return out


@dataclass
class _Level:
    """One pair of a strand with strand 1 in a rebuilt helix: strand-1 level, bases (strand 1 + partner),
    canonical?, the H-bonds of the canonical pair."""
    level: int
    bases: str
    canonical: bool
    hbonds: Tuple = ()


@lru_cache(maxsize=None)
def _level_pose(kind: str, strand: int, level: Tuple[str, ...]) -> Tuple[np.ndarray, np.ndarray]:
    """(rotation, shift) placing the nucleoside of ``level[strand]`` (:func:`_strand_core`) on strand ``strand``
    of the helix ``kind`` at a level with the bases ``level`` (strands 0 .. ``strand``, 4JRD frame of the
    strand-1 nucleoside): the pair of its rule with ``level[0]`` when canonical (:func:`_pose`); a mismatch
    starts from the reference partner (:func:`_pose` of the reference level) and is moved, coplanar with the
    strand-1 base and as little as possible, off the nucleosides of the strands before it (``CONTACT_FIT``,
    hydrogens included)."""
    from scipy.optimize import least_squares

    spec = _HELICES[kind]
    rule, a, b = spec[strand].rule, level[0], level[strand]
    if _canonical(rule, a, b):
        return _pose(kind, strand, a, b)
    rot0, shift0 = _pose(kind, strand, spec[0].base, spec[strand].base)
    others = [_strand_core(kind, 0, a)] + [_moved(_strand_core(kind, t, level[t]), *_level_pose(kind, t, level[:t + 1]))
                                           for t in range(1, strand)]
    keep = set(_RIGID) | {"C1'"}

    def atoms(coords, base):
        names = [x for x in coords if x in keep or (x in _base_slots(base) and x != "H3+")]
        return np.array([coords[x] for x in names]), np.array([_atom_class(base, x) for x in names])

    fixed = [atoms(c, base) for c, base in zip(others, level)]
    fixed_xyz = np.vstack([f[0] for f in fixed])
    fixed_cls = np.concatenate([f[1] for f in fixed])
    start = _moved(_strand_core(kind, strand, b), rot0, shift0)
    mobile, mobile_cls = atoms(start, b)
    limit = _FIT_LIMITS[mobile_cls[:, None], fixed_cls[None, :]]
    planar = np.array([start[x] for x in BASE_NAMES[b]])
    ring1, n1 = _base_plane(others[0], a)
    centre = start["C1'"]

    def move(p, x):
        return (x - centre) @ _rotvec(np.radians(p[:3])).T + centre + p[3:]

    def residuals(p):
        d = np.linalg.norm(move(p, mobile)[:, None] - fixed_xyz[None], axis=-1)
        return np.concatenate([p[:3] / 10.0, p[3:] / 0.5, ((move(p, planar) - ring1) @ n1) / 0.25,
                               (np.clip(limit - d, 0.0, None) / 0.05).ravel()])

    best = None
    for turn in (0.0, 25.0, -25.0, 50.0, -50.0):  # in-plane turns about C1' as starts
        sol = least_squares(residuals, np.concatenate([np.degrees(n1 * math.radians(turn)), np.zeros(3)]))
        if best is None or sol.cost < best.cost - 1e-9:
            best = sol
    r = _rotvec(np.radians(best.x[:3]))
    return r @ rot0, (shift0 - centre) @ r.T + centre + best.x[3:]


def _helix_strands(kind: str, sequences: Sequence[str]):
    """Strands (atom dicts with hydrogens, 5'->3', 4JRD frame) of the helix ``kind`` for ``sequences``
    (5'->3', strand 1 first; a strand running against strand 1 pairs its residue n-1-k with level k).
    Every level is posed by :func:`_level_pose` (canonical pairs; mismatches moved off the bases they would
    hit); a helix whose levels are not all the reference level is closed by :func:`_close_levels`.  Returns
    (strands, levels per partner strand, fit).  ``EXPERIMENTAL_KINDS``: a helix of G·C+ / C+·G-C levels only
    is the fitted ":G" helix."""
    g_kind = kind + ":G"
    if g_kind in _HELICES and all(set(s) == {st.base} for s, st in zip(sequences, _HELICES[g_kind])):
        kind = g_kind
    fit = _helix_fit(kind)
    spec = _HELICES[kind]
    screw = fit.screw
    seq = sequences[0]
    n = len(seq)
    placed = [[{x: screw.apply(v, k) for x, v in _strand_core(kind, 0, a).items()} for k, a in enumerate(seq)]]
    level_bases = [seq]
    at_level = [(a,) for a in seq]  # bases of the strands placed so far, per level
    levels, uniform = [], True
    for s, (st, other) in enumerate(zip(spec[1:], sequences[1:]), start=1):
        ref = _pose(kind, s, spec[0].base, st.base)
        strand, lvls = [], []
        for k, a in enumerate(seq):
            b = other[k] if st.step > 0 else other[n - 1 - k]
            at_level[k] += (b,)
            canonical = _canonical(st.rule, a, b)
            rot, shift = _level_pose(kind, s, at_level[k])
            uniform = (uniform and (a, b) == (spec[0].base, st.base) and np.allclose(rot, ref[0], atol=1e-6)
                       and np.allclose(shift, ref[1], atol=1e-6))
            strand.append({x: screw.apply(v, k) for x, v in _moved(_strand_core(kind, s, b), rot, shift).items()})
            lvls.append(_Level(k, a + b, canonical, _PAIR_HBONDS[(st.rule, a, b)] if canonical else ()))
        placed.append(strand)
        level_bases.append("".join(lv.bases[1] for lv in lvls))
        levels.append(lvls)
    torsions = [np.tile(q, (n, 1)) for q in fit.torsions]
    if not uniform:  # also a single level: the torsions of the other bases
        stacking = _experiment_of(kind)["stacking"][:2] if kind in EXPERIMENTAL_KINDS else None
        if kind in EXPERIMENTAL_KINDS or kind == "hh":
            torsions, placed = _close_levels(placed, level_bases, [st.step for st in spec], torsions, stacking)
        else:
            torsions, placed = _close_levels_legacy(placed, level_bases, [st.step for st in spec], torsions)
    strands = []
    for st, nucleosides, bases, q in zip(spec, placed, level_bases, torsions):
        o = slice(None) if st.step > 0 else slice(None, None, -1)
        strands.append(_strand_heavy(list(nucleosides)[o], bases[o], np.asarray(q)[o]))
    return strands, levels, fit


def _residue_atoms(heavy: Dict[str, np.ndarray], base: str, five: bool, three: bool, phosphate5: bool,
                   hydrogens: bool) -> List[Tuple[str, np.ndarray]]:
    """Atoms of one rebuilt nucleotide in the order of :func:`_strand_residue`."""
    t = dict(heavy)
    first: List[Tuple[str, np.ndarray]] = []
    last: List[Tuple[str, np.ndarray]] = []
    if five:
        if phosphate5:
            first.append(("OP3", t["P"] + P_OP3 * _unit(t["_prev"] - t["P"])))
        else:
            if hydrogens:
                last.append(("HO5'", _place(t["C4'"], t["C5'"], t["O5'"], BOND_H["oh"], 109.5, 180.0)))
            for name in ("P", "OP1", "OP2"):
                del t[name]
    if three and hydrogens:
        last.append(("HO3'", _place(t["C4'"], t["C3'"], t["O3'"], BOND_H["oh"], 109.5, 180.0)))
    atoms = first + [(n, t[n]) for n in BACKBONE_NAMES + BASE_NAMES[base] if n in t]
    if hydrogens:
        hyd = _hydrogens(heavy, base)
        atoms += [(n, hyd[n]) for n, *_ in _H_RULES["sugar"] + _H_RULES[base]]
    return atoms + last


def _axis_frame(screw: _Screw) -> Tuple[np.ndarray, np.ndarray]:
    """(rotation, shift) taking the screw axis to z through the origin (direction kept)."""
    u = _unit(np.array(screw.axis))
    z = np.array([0.0, 0.0, 1.0])
    c = float(u @ z)
    v = np.cross(u, z)
    s = float(np.linalg.norm(v))
    rot = np.eye(3) if s < 1e-12 else _turn_matrix(v, math.degrees(math.atan2(s, c)))
    return rot, -np.array(screw.origin) @ rot.T


def _bonded_within(res_atoms: List[List[Tuple[str, np.ndarray]]], segments: List[List[int]]
                   ) -> Tuple[np.ndarray, List[Tuple[int, str]], List[Tuple[int, int]]]:
    """Atoms (xyz, hydrogens included), their (residue index, name) and the bond list: bonds within
    residues by distance (heavy atoms < 1.75 Å, hydrogens < 1.25 Å) and the O3'-P links of consecutive
    residues of a segment."""
    xyz, owner, bonds = [], [], []
    index: Dict[Tuple[int, str], int] = {}
    for r, atoms in enumerate(res_atoms):
        start = len(xyz)
        hyd = []
        for name, x in atoms:
            index[(r, name)] = len(xyz)
            xyz.append(np.asarray(x, dtype=np.float64))
            owner.append((r, name))
            hyd.append(name.lstrip("0123456789").startswith("H"))
        block = np.array(xyz[start:]).reshape(-1, 3)
        hyd = np.array(hyd, dtype=bool)
        d = np.linalg.norm(block[:, None] - block[None], axis=-1)
        cut = np.where(hyd[:, None] | hyd[None], 1.25, 1.75)
        bonded = np.triu(d < cut, 1) & ~(hyd[:, None] & hyd[None])
        bonds += [(start + i, start + j) for i, j in zip(*np.nonzero(bonded))]
    for seg in segments:
        for a, b in zip(seg, seg[1:]):
            if (a, "O3'") in index and (b, "P") in index:
                bonds.append((index[(a, "O3'")], index[(b, "P")]))
    return np.array(xyz).reshape(-1, 3), owner, bonds


def _close_contacts(res_atoms: List[List[Tuple[str, np.ndarray]]], segments: List[List[int]], bases: Sequence[str],
                    hbonds: Sequence[Tuple[int, str, int, str]] = ()) -> List[Tuple[float, str, Tuple, Tuple]]:
    """Close contacts of a model: (distance, what, (residue, atom), (residue, atom)) for heavy atoms three
    bonds apart closer than ``CLASH_NB`` and atoms four or more bonds apart (or not bonded) closer than
    ``CONTACT_REPORT`` (by atom class: heavy atoms, N/O pairs that can H-bond, H-H, polar H - acceptor,
    other H-heavy).  ``hbonds``: the H-bonded donor / acceptor pairs (residue, atom, residue, atom) of the
    canonical pairs, left out."""
    from scipy.spatial import cKDTree

    xyz, owner, bonds = _bonded_within(res_atoms, segments)
    if not len(xyz):
        return []
    cls = np.array([_atom_class(bases[r], name.lstrip("0123456789")) for r, name in owner])
    neighbours: List[set] = [set() for _ in owner]
    for a, b in bonds:
        neighbours[a].add(b)
        neighbours[b].add(a)
    shells: Dict[int, Tuple[set, set]] = {}

    def within(a):  # atoms two and three bonds from a
        if a not in shells:
            two = set().union(*(neighbours[c] for c in neighbours[a])) if neighbours[a] else set()
            three = set().union(*(neighbours[c] for c in two)) if two else set()
            shells[a] = (two, three)
        return shells[a]

    index = {k: i for i, k in enumerate(owner)}
    skip = {frozenset((index[(i, x)], index[(j, y)])) for i, x, j, y in hbonds if (i, x) in index and (j, y) in index}
    out = []
    for a, b in cKDTree(xyz).query_pairs(max(CONTACT_REPORT.values())):
        if b in neighbours[a]:
            continue
        two, three = within(a)
        if b in two:
            continue
        d = float(np.linalg.norm(xyz[a] - xyz[b]))
        hyd = cls[a] in (4, 5) or cls[b] in (4, 5)
        if b in three:  # 1-4 pairs: heavy atoms only
            if not hyd and d < CLASH_NB:
                out.append((d, f"heavy, 3 bonds, < {CLASH_NB}", owner[a], owner[b]))
            continue
        if frozenset((a, b)) in skip:
            continue
        limit = _REPORT_LIMITS[cls[a], cls[b]]
        if d < limit:
            if cls[a] in (4, 5) and cls[b] in (4, 5):
                what = "H-H"
            elif hyd:
                what = "H-bond H" if limit == CONTACT_REPORT["polar"] else "H-heavy"
            else:
                what = "N/O" if limit == CONTACT_REPORT["hbond"] else "heavy"
            out.append((d, f"{what} < {limit:.1f}", owner[a], owner[b]))
    out.sort(key=lambda c: c[0])
    return out


def _geometry_notes(labels: List[str], res_atoms: List[List[Tuple[str, np.ndarray]]], segments: List[List[int]],
                    pairs: List[Tuple[int, int, Tuple, str]], bases: Optional[Sequence[str]] = None) -> List[str]:
    """Link, H-bond, mismatch and close-contact report of a rebuilt model.

    ``labels``: residue labels; ``res_atoms``: atoms per residue (with hydrogens for an honest contact
    check); ``segments``: residue indices of each strand (5'->3'); ``pairs``: (residue i, residue j,
    H-bonds of the canonical pair or (), description); ``bases``: base letter per residue (None: 'A',
    which only matters for the N/O donor / acceptor classes)."""
    coords = [{n: np.asarray(x) for n, x in atoms} for atoms in res_atoms]
    out = []
    links = [(a, b, float(np.linalg.norm(coords[a]["O3'"] - coords[b]["P"]))) for seg in segments
             for a, b in zip(seg, seg[1:]) if "O3'" in coords[a] and "P" in coords[b]]
    if links:
        d = [x for *_, x in links]
        out.append(f"O3'-P links: {min(d):.2f}-{max(d):.2f} Å over {len(d)} links (ideal {LINK:.2f} Å)")
        gaps = [f"{labels[a]}-{labels[b]} {x:.2f} Å" for a, b, x in links if not LINK_RANGE[0] <= x <= LINK_RANGE[1]]
        if gaps:
            out.append(f"WARNING: {len(gaps)} O3'-P link(s) outside {LINK_RANGE[0]}-{LINK_RANGE[1]} Å (the backbone "
                       "could not be closed there; minimise before use): " + ", ".join(gaps[:8])
                       + (" ..." if len(gaps) > 8 else ""))
    hb = [float(np.linalg.norm(coords[i][x] - coords[j][y])) for i, j, bonds, _ in pairs for x, y, *_ in bonds]
    if hb:
        out.append(f"H-bonds of the {sum(1 for p in pairs if p[2])} canonical pair(s): donor-acceptor "
                   f"{min(hb):.2f}-{max(hb):.2f} Å")
    for i, j, bonds, what in pairs:
        if bonds:
            continue
        bi = [x for n, x in coords[i].items() if n in _ALL_BASE_NAMES and not n.startswith("H")]
        bj = [x for n, x in coords[j].items() if n in _ALL_BASE_NAMES and not n.startswith("H")]
        d = min(np.linalg.norm(x - y) for x in bi for y in bj)
        out.append(f"WARNING: mismatch {labels[i]} · {labels[j]}: {what} (closest base heavy atoms {d:.1f} Å"
                   + (", the bases collide" if d < CLASH else "") + ")")
    bases = list(bases) if bases is not None else ["A"] * len(res_atoms)
    contacts = _close_contacts(res_atoms, segments, bases,
                               [(i, x, j, y) for i, j, bonds, _ in pairs for x, y, *_ in bonds])
    limits = (f"heavy atoms < {CONTACT_REPORT['heavy']:.1f} Å (N/O pairs that can H-bond < "
              f"{CONTACT_REPORT['hbond']:.1f} Å; three bonds apart < {CLASH_NB} Å), "
              f"H-H < {CONTACT_REPORT['hh']:.1f} Å, "
              f"H-heavy < {CONTACT_REPORT['hx']:.1f} Å (H-bonded H < {CONTACT_REPORT['polar']:.1f} Å); atoms four or "
              "more bonds apart, hydrogens included")
    if contacts:
        text = [f"{labels[a[0]]} {a[1]} - {labels[b[0]]} {b[1]} {d:.2f} Å ({what})" for d, what, a, b in contacts[:6]]
        out.append(f"WARNING: {len(contacts)} close contact(s) ({limits}; minimise before use): " + ", ".join(text)
                   + (" ..." if len(contacts) > 6 else ""))
    else:
        out.append(f"No close contacts ({limits})")
    return out


# --- mutations ----------------------------------------------------------------------------------------

# chain id (with its colon, or a letter without one: a digit or '-' there starts the residue number), residue
# number, insertion code, new base (T: DNA residues)
_MUTATION_RE = re.compile(r"^(?:([^:\s]?):|([^:\s\d\-]?))(-?\d+)([A-Za-z]?)(?:>|:|->)?([ACGTUacgtu])$")
_ALIASES = {"A": "ADE", "C": "CYT", "G": "GUA", "U": "URA"}
_SUGAR_EXTRA = frozenset({"P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P", "HOP2", "HOP3", "H5T", "H3T"})
_ALL_BASE_NAMES = frozenset(n for names in BASE_NAMES.values() for n in names) | frozenset(
    h for b in "ACGU" for h, *_ in _H_RULES[b]) | {"H62", "H22", "H42", "C7", "H71", "H72", "H73", "HN3"}


@dataclass
class Mutation:
    chain: str
    resseq: int
    icode: str
    base: str
    explicit: bool = True
    reason: str = ""

    @property
    def where(self) -> str:
        return f"{self.chain or '_'}:{self.resseq}{self.icode}"


def parse_mutations(spec) -> List[Mutation]:
    """'A:5G, B:20C' (also 'A:5>G', ':5G' for a blank chain, a list of such strings) -> mutations (new bases
    A, C, G, U and, for DNA residues, T; :func:`mutate` checks the base against the residue)."""
    items = re.split(r"[,;\s]+", spec.strip()) if isinstance(spec, str) else list(spec)
    out: List[Mutation] = []
    for item in items:
        if not item:
            continue
        m = _MUTATION_RE.match(item.strip())
        if not m:
            raise BuildError(f"cannot read mutation {item!r} (expected e.g. A:5G - chain, residue number, "
                             "new base)")
        with_colon, bare, num, icode, base = m.groups()
        mut = Mutation(with_colon or bare or "", int(num), icode, base.upper())
        if any((o.chain, o.resseq, o.icode) == (mut.chain, mut.resseq, mut.icode) for o in out):
            raise BuildError(f"residue {mut.where} is mutated twice")
        out.append(mut)
    if not out:
        raise BuildError("no mutations given (e.g. A:5G, B:20C)")
    return out


def mutated_name(name: str, base: str) -> str:
    """Residue name for ``base`` in the scheme, chirality and terminal state of ``name`` (DNA: DA5 -> DT5,
    0DA -> 0DT, LDA3 -> LDT3; a DNA name without the D prefix, such as T or THY, becomes DA ...)."""
    up = name.strip().upper()
    if up in _ALIASES.values() or up == "URI":
        return _ALIASES[base]
    if up == pdbtools.PROTONATED_C:  # the CCD's N3-protonated cytidine: the new base is a plain D-RNA one
        return base
    m = re.match(r"^([RL0]?)([ACGU])([53N]?)$", up)
    if m:
        return m.group(1) + base + m.group(3)
    if up == "THY":
        return "D" + base
    m = re.match(r"^(D|0D|LD)?([ACGTU])([53N]?)$", up)
    if not m:
        raise BuildError(f"cannot rename residue {name!r} (RNA or DNA nucleotides only)")
    return (m.group(1) or "D") + base + m.group(3)


def _nucleotide(res: Residue) -> Optional[pdbtools.ResidueName]:
    """Name-based nucleotide recognition guarded by backbone atoms (a lanthanum ion 'LA' is no RNA)."""
    info = pdbtools.parse_residue_name(res.name)
    if info is None or not any("'" in a.name or "*" in a.name or a.name == "P" for a in res.atoms):
        return None
    return info


def _residue_index(s: Structure) -> Tuple[List[Residue], List[Dict[str, int]], np.ndarray]:
    residues = list(s.residues())
    index, rows, n = [], [], 0
    for res in residues:
        coords = res.coords()
        index.append({name: n + k for k, name in enumerate(coords)})
        rows.append(np.array(list(coords.values()), dtype=np.float64).reshape(-1, 3))
        n += len(coords)
    xyz = np.concatenate(rows) if rows else np.zeros((0, 3))
    return residues, index, xyz


def _partners(s: Structure, cutoff: float = 3.5) -> Dict[int, Tuple[int, int]]:
    """id(residue) -> (index of the partner residue, pair kind) for canonical pairs in ``s``."""
    from .secstruct import PairDetector

    residues, index, xyz = _residue_index(s)
    names = [r.name if _nucleotide(r) else "" for r in residues]
    pairs = PairDetector(names, index, cutoff=cutoff, wobble=True).detect(xyz)
    out = {}
    for i, j, kind in pairs:
        out[id(residues[i])] = (int(j), int(kind))
        out[id(residues[j])] = (int(i), int(kind))
    return out


def _swap_base(res: Residue, base: str) -> Tuple[List[str], float]:
    """Replace the base of ``res`` in place; returns notes and the RMS of the glycosidic-frame fit.  A DNA
    residue gets the base of the B-DNA monomer; a residue with hydrogens also gets the new base's hydrogens."""
    from .spatial import kabsch

    info = pdbtools.parse_residue_name(res.name)
    old = info.base
    coords = res.coords()
    old_frame = ["C1'"] + list(GLYCOSIDIC[old])
    missing = [a for a in old_frame if a not in coords]
    if missing:
        raise BuildError(f"{res.label}: missing atom(s) {', '.join(missing)} of the glycosidic frame")
    before, _ = pdbtools.sugar_chirality(coords, old)
    dna = info.sugar == "dna"
    na = "dna" if dna else "rna"
    # a residue with hydrogens (an all-atom model) gets the hydrogens of the new base, placed rigidly with it from
    # the monomer's ideal geometry; a heavy-atom residue gets heavy atoms only
    with_h = any(pdbtools.standard_atom_name(res.name, a.name.replace("*", "'")).lstrip("0123456789")
                 .startswith("H") for a in res.atoms)
    t = template(base, hydrogens=with_h, na=na)
    new_frame = ["C1'"] + list(GLYCOSIDIC[base])
    mob = np.array([t[a] for a in new_frame])
    ref = np.array([coords[a] for a in old_frame])
    weights = np.array([2.0, 2.0, 1.0, 1.0])  # the glycosidic bond itself counts double
    rot, mc, rc = kabsch(mob, ref, weights)
    rms = float(np.sqrt((((mob - mc) @ rot.T + rc - ref) ** 2).sum(axis=1).mean()))
    # record, B-factor and segid of the new base atoms come from the C1' the fit used (coords() takes the
    # first alternate location); the new base is one conformer with full occupancy
    template_c1 = next((a for a in res.atoms if a.name.replace("*", "'") == "C1'"), res.atoms[0])
    altlocs = sorted({a.alt for a in res.atoms if a.alt})
    keep, dropped_h, unknown = [], [], []
    insert_at = None
    base_names = DNA_BASE_NAMES if dna else BASE_NAMES
    for a in res.atoms:
        name = pdbtools.standard_atom_name(res.name, a.name.replace("*", "'"))  # (N9A of a 0DA is its N9)
        is_sugar = "'" in name or name in _SUGAR_EXTRA
        if is_sugar:
            keep.append(a)
        elif name in _ALL_BASE_NAMES or name in base_names.get(old, ()):
            if insert_at is None:
                insert_at = len(keep)
            if name.lstrip("0123456789").startswith("H"):
                dropped_h.append(name)
        else:
            unknown.append(name)
            keep.append(a)
    if insert_at is None:
        insert_at = len(keep)
    record = template_c1.record
    new_atoms = []
    for name in _base_atoms(base, with_h, na):
        xyz = (t[name] - mc) @ rot.T + rc
        tail = template_c1.tail[:3] + _tail(xyz)[3:33] + template_c1.tail[33:]  # occupancy 1.00, C1' B-factor
        new_atoms.append(Atom(record, name, "", tail, _element(name)))
    res.atoms = keep[:insert_at] + new_atoms + keep[insert_at:]
    old_name = res.name
    res.name = mutated_name(res.name, base)
    after, vols = pdbtools.sugar_chirality(res.coords(), base)
    if before is not None and after != before:
        raise BuildError(f"{res.label}: the base swap changed the sugar chirality call ({before} -> {after}, "
                         f"{vols})")
    notes = [f"{res.chain or '_'}:{res.resseq}{res.icode} {old}->{base} ({old_name} -> {res.name}, "
             f"glycosidic-frame fit {rms:.2f} Å)"]
    if with_h:
        added = [n for n in _base_atoms(base, True, na) if n not in base_names[base]]
        notes.append(f"{res.chain or '_'}:{res.resseq}{res.icode}: replaced {len(dropped_h)} hydrogen(s) of the old "
                     f"base ({' '.join(dropped_h) or 'none'}) with {len(added)} of the new base ({' '.join(added)}), "
                     "placed from ideal geometry")
    if unknown:
        notes.append(f"WARNING: {res.label}: kept unrecognised atom(s) {' '.join(unknown)}")
    if altlocs:
        notes.append(f"{res.chain or '_'}:{res.resseq}{res.icode}: alternate locations {','.join(altlocs)}; the new "
                     f"base is fitted on {template_c1.alt or altlocs[0]} and written as one conformer with "
                     "occupancy 1.00")
    return notes, rms


def _new_partner_base(new: str, current: str, wobble: bool, na: str = "rna") -> str:
    if wobble and new + current in (DNA_WOBBLE_PAIRS if na == "dna" else WOBBLE_PAIRS):
        return current
    return (DNA_COMPLEMENT if na == "dna" else COMPLEMENT)[new]


def mutate(source, mutations, compensatory: bool = True, wobble: bool = False, cutoff: float = 3.5
           ) -> Tuple[str, List[str]]:
    """Swap bases keeping the glycosidic frame; returns (PDB text, notes).

    ``mutations``: 'A:5G, B:20C' (or :class:`Mutation` objects).  ``compensatory``: also change the
    Watson-Crick / G·U partner (detected in the input) of every mutated base to the complement
    (G<->C, A<->U; with ``wobble`` a G·U pair is kept where the new base allows it) unless the
    partner is mutated explicitly.  DNA residues take A, C, G, T (U is read as T) on the B-DNA base
    geometry, with the DNA complement (A<->T) and G·T for the partners; a partner of the other kind (an RNA
    base paired with DNA) is not changed.  LINK records (a chimera's 3'-3' / 5'-5' junctions) follow the new
    residue names (:func:`mdatk.pdbtools.follow_links`); one that names an atom of a replaced base the new
    base does not have is dropped, with a note.
    """
    s = pdbtools.read_pdb(source)
    notes = list(s.notes)
    muts = list(mutations) if not isinstance(mutations, str) else parse_mutations(mutations)
    chir_notes = pdbtools.assign_chirality(s, detect=True)
    by_key = {(r.chain, r.resseq, r.icode): r for r in s.residues()}
    targets: List[Tuple[Residue, Mutation]] = []
    for m in muts:
        res = by_key.get((m.chain, m.resseq, m.icode))
        if res is None:
            raise BuildError(f"residue {m.where} not found")
        info = _nucleotide(res)
        if info is None:
            raise BuildError(f"{res.label} is not an RNA or DNA nucleotide")
        if info.sugar == "dna" and m.base == "U":
            notes.append(f"{m.where}: U read as T (DNA)")
            m = replace(m, base="T")
        elif info.sugar == "rna" and m.base == "T":
            raise BuildError(f"{res.label} is an RNA nucleotide: T is a DNA base (RNA: A, C, G, U)")
        targets.append((res, m))
    if compensatory:
        partner_of = _partners(s, cutoff)
        residues = list(s.residues())
        explicit = {id(r) for r, _ in targets}
        for res, m in list(targets):
            na = _nucleotide(res).sugar
            wobble_label = "G·T" if na == "dna" else "G·U"
            hit = partner_of.get(id(res))
            if hit is None:
                notes.append(f"{m.where}: no Watson-Crick / {wobble_label} partner in the input; no compensatory "
                             "change")
                continue
            other = residues[hit[0]]
            other_info = _nucleotide(other)
            if other_info is None or other_info.sugar != na:
                notes.append(f"{m.where}: its partner {other.chain}:{other.resseq} {other.name} is not "
                             f"{'a DNA' if na == 'dna' else 'an RNA'} nucleotide; no compensatory change")
                continue
            other_base = other_info.base
            wc_pairs, wobble_pairs = ((DNA_WATSON_CRICK_PAIRS, DNA_WOBBLE_PAIRS) if na == "dna"
                                      else (WATSON_CRICK_PAIRS, WOBBLE_PAIRS))
            if id(other) in explicit:
                new_other = next(mm.base for rr, mm in targets if rr is other)
                pair = m.base + new_other
                if pair not in wc_pairs and pair not in wobble_pairs:
                    notes.append(f"WARNING: {m.where} {m.base} and its partner {other.chain}:{other.resseq} "
                                 f"{new_other} (both mutated explicitly) do not pair canonically")
                continue
            new_base = _new_partner_base(m.base, other_base, wobble, na)
            if new_base == other_base:
                kind = f"{wobble_label} wobble" if m.base + other_base in wobble_pairs else "Watson-Crick"
                notes.append(f"{m.where} {m.base}: partner {other.chain}:{other.resseq} {other_base} already "
                             f"pairs ({kind})")
                continue
            comp = Mutation(other.chain, other.resseq, other.icode, new_base, explicit=False,
                            reason=f"compensates {m.where} {m.base}")
            targets.append((other, comp))
            explicit.add(id(other))
    done = 0
    with pdbtools.follow_links(s) as link_notes:  # LINK records (a chimera's junctions) follow the new names
        for res, m in targets:
            old = pdbtools.parse_residue_name(res.name).base
            if old == m.base:
                notes.append(f"{m.where}: already {m.base}; unchanged")
                continue
            change, _rms = _swap_base(res, m.base)
            if not m.explicit:
                change[0] += f" - compensatory, {m.reason}"
            notes += change
            done += 1
    notes += link_notes
    stale = [line for line in s.header if line.startswith("REMARK 950")]
    if stale:
        s.header = [line for line in s.header if not line.startswith("REMARK 950")]
        notes.append(f"Dropped {len(stale)} REMARK 950 base-pair annotation lines (they describe the old bases)")
    if s.conect:
        notes.append(f"Stripped {len(s.conect)} CONECT records")
    notes.append(f"Mutated {done} residue(s)")
    notes += [n for n in chir_notes if n.startswith("WARNING")]
    return pdbtools.write_pdb(s), notes


# --- rigid-body fit -----------------------------------------------------------------------------------

def _atom_element(atom: Atom, resname: str) -> str:
    """Element of an atom: the element column, else the name (an ion named after its residue keeps both
    letters, e.g. MG)."""
    if atom.element:
        return atom.element
    bare = re.sub(r"[\d+\-']", "", atom.name).upper()
    if len(bare) == 2 and bare == re.sub(r"[\d+\-]", "", resname).upper():
        return bare
    return bare[:1]


def model_atoms(structure: Structure, heavy_only: bool = True) -> Tuple[np.ndarray, List[str]]:
    """Coordinates and elements of the atoms used for fitting (first alternate location only)."""
    xyz, elements = [], []
    for res in structure.residues():
        for atom in res.atoms:
            if atom.alt not in ("", "A", "1"):
                continue
            el = _atom_element(atom, res.name).upper()
            if heavy_only and el in ("H", "D"):
                continue
            xyz.append(atom.xyz)
            elements.append(el)
    return np.array(xyz, dtype=np.float64).reshape(-1, 3), elements


def _transform_anisou(line: str, rot: np.ndarray) -> str:
    try:
        u = [int(line[28 + 7 * k:35 + 7 * k]) for k in range(6)]
    except ValueError:
        return line
    m = np.array([[u[0], u[3], u[4]], [u[3], u[1], u[5]], [u[4], u[5], u[2]]], dtype=np.float64)
    m = rot @ m @ rot.T
    vals = [m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2]]
    return line[:28] + "".join(f"{int(round(v)):7d}" for v in vals) + line[70:]


def transform_pdb_text(text: str, rotation: np.ndarray, translation: np.ndarray) -> Optional[str]:
    """Apply x' = R x + t to every ATOM/HETATM (and rotate ANISOU) line; all other text is kept.

    Returns None when an ATOM/HETATM line has no fixed-column coordinates (damaged file)."""
    rot = np.asarray(rotation, dtype=np.float64)
    t = np.asarray(translation, dtype=np.float64)
    out = []
    for line in text.splitlines(keepends=True):
        rec = line[:6]
        if rec in ("ATOM  ", "HETATM"):
            body = line.rstrip("\r\n")
            try:
                xyz = np.array([float(body[30:38]), float(body[38:46]), float(body[46:54])])
            except ValueError:
                return None
            new = rot @ xyz + t
            if new.min() <= -999.9995 or new.max() >= 9999.9995:
                raise BuildError("the fitted coordinates do not fit the PDB columns")
            end = line[len(body):]
            line = body[:30] + f"{new[0]:8.3f}{new[1]:8.3f}{new[2]:8.3f}" + body[54:] + end
        elif rec == "ANISOU":
            end = line[len(line.rstrip("\r\n")):]
            line = _transform_anisou(line.rstrip("\r\n").ljust(70), rot).rstrip() + end
        out.append(line)
    return "".join(out)


def fit_to_map(source, map_path: str, resolution: float, search: str = "global", angular_step: float = 30.0,
               heavy_only: bool = True, progress: Optional[Callable[[float, str], None]] = None,
               cancelled: Optional[Callable[[], bool]] = None) -> Tuple[str, float, List[str]]:
    """Rigid-body fit of a model into a density map; returns (PDB text, correlation, notes).

    ``search``: 'global' (exhaustive rotations x FFT translations, then local refinement - as 'mdatk
    density fit') or 'local' (refine the model as placed).  Only coordinates change: the written text
    is the input with transformed ATOM/HETATM (and ANISOU) records, every other line verbatim.  An ideal
    self-complementary duplex is two-fold symmetric: the global search may return its strand-swapped pose.
    """
    from .density import FitError, fit_model, load_map_cached, rotation_angle
    from .io.mrc import MapError

    if search not in SEARCHES:
        raise BuildError(f"search must be one of {', '.join(SEARCHES)}")
    if not resolution or resolution <= 0:
        raise BuildError("enter the map resolution (Å)")
    if not math.isfinite(resolution):
        raise BuildError("the map resolution must be a positive number of Å")
    if isinstance(source, os.PathLike) or (isinstance(source, str) and "\n" not in source
                                           and os.path.isfile(source)):
        with open(source, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    else:
        text = str(source)
    s = pdbtools.read_pdb(text)
    xyz, elements = model_atoms(s, heavy_only)
    if len(xyz) < 3:
        raise BuildError("the model has fewer than three atoms to fit")
    try:
        dmap = load_map_cached(map_path)
    except (OSError, MapError) as exc:
        raise BuildError(f"density map: {exc}") from exc
    notes = list(s.notes)
    centre = xyz.mean(axis=0)
    inside = np.all(centre >= dmap.origin) and np.all(centre <= dmap.extent)
    if search == "local" and not inside:
        notes.append("WARNING: the model centre lies outside the map box; a local fit needs a rough "
                     "placement first (use the global search)")
    try:
        res = fit_model(dmap, xyz, elements, resolution, start=None,
                        search="global" if search == "global" else "manual", angular_step=angular_step,
                        progress=progress, cancelled=cancelled)
    except FitError as exc:
        raise BuildError(f"density fit: {exc}") from exc
    rot, trans = res.transform.rotation, res.transform.translation
    new_text = transform_pdb_text(text, rot, trans)
    if new_text is None:  # columns damaged (e.g. ChimeraX): rewrite through pdbtools
        moved = res.transform.apply(np.array([a.xyz for r in s.residues() for a in r.atoms]))
        k = 0
        for r in s.residues():
            for a in r.atoms:
                a.tail = a.tail[:3] + _tail(moved[k])[3:27] + a.tail[27:]
                a.anisou = ""
                k += 1
        new_text = pdbtools.write_pdb(s, strip_conect=False)
        notes.append("Rewrote the file in standard PDB columns (the input had damaged ATOM records); "
                     "ANISOU records dropped")
    shift = float(np.linalg.norm(res.transform.apply(centre[None, :])[0] - centre))
    label = "global search" if search == "global" else "local refinement"
    notes.append(f"Density fit ({label}) into {os.path.basename(map_path)} at {resolution:g} Å, "
                 f"{len(xyz)} atoms: CC {res.cc:.3f}" + (f" ({res.message})" if res.message else ""))
    notes.append(f"Model moved by a {rotation_angle(rot):.1f}° rotation and a {shift:.1f} Å shift of its centre")
    if any(line.startswith("CRYST1") for line in text.splitlines()):
        notes.append("CRYST1 / SCALE records kept as they were (they may not describe the map's cell)")
    return new_text, float(res.cc), notes


# --- command line ('mdatk build') ---------------------------------------------------------------------

@dataclass
class BuildOutcome:
    text: str
    notes: List[str] = field(default_factory=list)
    cc: Optional[float] = None


def add_commands(sub) -> list:
    """Register 'helix', 'chimera', 'mutate' and 'fit' on an argparse sub-parser collection (returns the
    parsers)."""
    from .chimera import add_command as chimera_command

    h = sub.add_parser("helix", help="ideal helix (D or L), single strand or duplex: A-form RNA (also other "
                                     "pairings and triplexes) or B-form DNA")
    h.add_argument("--seq", "--sequence", dest="seq", required=True,
                   help="strand 1, 5'->3' (e.g. GGCAU); (L) before a base puts an L nucleotide in a D helix "
                   "(GCG(L)TGCG, as DL7), (D) a D one in an L helix")
    h.add_argument("--partner", default="auto", help="auto (Watson-Crick complement), none (single strand) or "
                   "the partner sequence 5'->3' (same length; mismatches / G·U, DNA: G·T allowed)")
    h.add_argument("--na", "--nucleic-acid", dest="na", choices=NUCLEIC_ACIDS, default="rna",
                   help="rna: the A-form (default; crystal-derived unit); dna: the Arnott B-form (Watson-Crick "
                        "duplex or single strand; U is read as T)")
    h.add_argument("--chirality", choices=("D", "L"), default="D", help="D (right-handed) or L (mirror image)")
    h.add_argument("--pairing", choices=PAIRINGS, default="wc", help="wc: antiparallel Watson-Crick A-form "
                   "(default; DNA: B-form, its only pairing); hoogsteen (cis WC/Hoogsteen, parallel; strand 1 the "
                   "purine strand: A and G only) and hh (trans Hoogsteen/Hoogsteen, parallel, as PDB 4JRD: A·A "
                   "only). reverse-wc (trans WC/WC, parallel) and reverse-hoogsteen (trans WC/Hoogsteen, "
                   "antiparallel) are not built: RNA is not known to form them")
    h.add_argument("--triplex", choices=("none",) + TRIPLEX_MOTIFS, default="none",
                   help="add a third strand on the Hoogsteen edge of the strand-1 purines (strand 1: A and G only): "
                        "hoogsteen (pyrimidine motif, parallel); needs --pairing wc. reverse-hoogsteen (the purine "
                        "motif) is not built: it forms only when all three strands are DNA")
    h.add_argument("--third-strand", "--third", dest="third", default="auto",
                   help="third strand 5'->3' (same length) or auto (the canonical motif bases)")
    h.add_argument("--chains", default="A,B", help="chain ids of strand 1 and 2 (and 3 of a triplex; default "
                   "A,B / A,B,C)")
    h.add_argument("--start", default="1,1", help="first residue numbers of strand 1 and 2 (and 3; default 1,1; "
                                                  "write negative numbers as --start=-5,1)")
    h.add_argument("--scheme", choices=SCHEMES, help="residue names (default: A/C/G/U and 0A/0C/0G/0U, DNA: "
                   "DA/DC/DG/DT and 0DA/0DC/0DG/0DT, no terminal variants)")
    h.add_argument("--no-terminal-names", action="store_true", help="no 5'/3' residue name variants")
    h.add_argument("--phosphate5", action="store_true", help="keep a 5'-phosphate (P, OP1, OP2, OP3)")
    h.add_argument("--hydrogens", action="store_true", help="add all hydrogens (default: heavy atoms only)")
    h.add_argument("--output", "-o", required=True, help="output PDB")
    c = chimera_command(sub)
    m = sub.add_parser("mutate", help="swap bases keeping the glycosidic frame (with compensatory partners)")
    m.add_argument("input", help="PDB file")
    m.add_argument("mutations", help="e.g. 'A:5G, B:20C'")
    m.add_argument("--no-compensatory", action="store_true", help="do not change the paired partners")
    m.add_argument("--wobble", action="store_true", help="keep G·U (DNA: G·T) pairs where the new base allows "
                                                         "them")
    m.add_argument("--output", "-o", required=True, help="output PDB")
    f = sub.add_parser("fit", help="rigid-body fit of a model into a density map (MRC / CCP4)")
    f.add_argument("input", help="model PDB")
    f.add_argument("map", help="density map")
    f.add_argument("--resolution", type=float, required=True, help="map resolution in Å")
    f.add_argument("--search", choices=SEARCHES, default="global", help="global search (default) or local "
                   "refinement of the model as placed")
    f.add_argument("--step", type=float, default=30.0, help="angular step of the global search (degrees)")
    f.add_argument("--output", "-o", required=True, help="output PDB")
    return [h, c, m, f]


def run(args, progress: Optional[Callable[[float, str], None]] = None) -> BuildOutcome:
    """Execute a parsed 'helix' / 'chimera' / 'mutate' / 'fit' command and write its output file."""
    cmd = args.build_command
    if cmd == "helix":
        notes: List[str] = []
        text = build_helix(args.seq, args.partner, args.chirality, args.chains, args.start,
                           args.scheme or None, not args.no_terminal_names, args.hydrogens, args.phosphate5,
                           notes=notes, pairing=getattr(args, "pairing", "wc"),
                           triplex=getattr(args, "triplex", None), third=getattr(args, "third", "auto"),
                           na=getattr(args, "na", "rna"))
        out = BuildOutcome(text, notes)
    elif cmd == "chimera":
        from .chimera import run_command
        text, notes = run_command(args, progress)
        out = BuildOutcome(text, notes)
    elif cmd == "mutate":
        text, notes = mutate(args.input, args.mutations, compensatory=not args.no_compensatory,
                             wobble=args.wobble)
        out = BuildOutcome(text, notes)
    elif cmd == "fit":
        text, cc, notes = fit_to_map(args.input, args.map, args.resolution, args.search, args.step,
                                     progress=progress)
        out = BuildOutcome(text, notes, cc)
    else:
        raise BuildError(f"unknown build command {cmd!r}")
    with open(args.output, "w", encoding="utf-8") as fh:
        fh.write(out.text)
    return out
