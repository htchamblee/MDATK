"""PDB hygiene: an experimental or modelled structure made fit for the program that reads it next.

Crystal, cryo-EM and NMR entries and the models of FARFAR2, SimRNA, Phenix, Coot and other programs carry what
the next program refuses: several models, alternate locations, waters, ions and ligands, modified nucleotides,
missing atoms, hydrogens with old or foreign names, residue names of another scheme, 5'-phosphates, LINK
records.  :func:`prepare` applies a set of operations (:data:`DEFAULTS`; the planner step ``pdb-hygiene``
chooses them for the step it feeds) to a PDB and reports every change residue by residue.  The operations, in
the order they run:

model, altlocs
    Model ``model`` of a multi-model file (NMR ensembles; MDATK's readers keep the first).  Alternate locations:
    ``occupancy`` keeps, per residue, the conformer with the highest summed occupancy (ties: the first label,
    atoms without a label always; an atom only present under another label keeps its most occupied copy), and
    of two residues that share a number but differ in name (microheterogeneity) the more occupied one;
    ``first`` the first label; ``keep`` leaves them.  Coordinates, occupancies and B-factors stay as they are.
chains, waters, ions, ligands
    ``chains`` keeps the chains listed.  Waters (HOH, WAT ...), ions (a residue of one heavy atom of a metal or
    halide; ``ions_allowed`` limits the elements a target accepts) and ligands (every other residue that is
    neither polymer, a modified nucleotide in a chain, nor a phosphate of the chain such as a chimera's PO2
    bridge) are removed or kept; ``keep_residues`` names residues that always stay.  Rosetta's virtual
    residues (VRT, XXX) always go.
modified nucleotides
    ``convert`` turns the modifications of :data:`MODIFIED` into their parent component of the wwPDB Chemical
    Component Dictionary: the atoms the parent does not have are deleted (methyl groups, side chains,
    halogens), nothing is invented; pseudouridine (PSU) is relabelled atom by atom onto uridine's ring (its C5
    is bonded to C1', in the place of uridine's N1); 4-thiouridine's S4 becomes O4 on the C4-S4 bond at 1.23 Å;
    the hydrogens of a converted residue are removed.  A modified nucleotide that the table does not know (or
    one it refuses: C-glycosides other than PSU, arabinose sugars) is refused, as is every other conversion
    when ``modified`` is ``keep``.  The CCD's N3-protonated cytidine CH (C+) becomes C (its HN3 removed) with
    ``protonated_c`` ``convert``.
atom names
    PDB v2 and program-specific spellings of nucleotide atoms become the PDB v3 names (O1P -> OP1, C1* -> C1',
    1H5' / H5'1 -> H5', 2H5' -> H5'', H5T -> HO5', thymine C5M -> C7 ...); the two C5' hydrogens (C2' of DNA) are
    named by their side for the residue's own hand, as MDATK's structure builder and hydrogen step name them.
hydrogens
    ``strip`` removes them, ``keep`` keeps them; ``rebuild`` removes them for the OpenMM pass of the planner
    step that adds every one, ``add`` keeps them for it.
missing heavy atoms
    ``rebuild`` places, for nucleotides, what can be placed for the residue's own hand: base atoms by a rigid
    fit of MDATK's base template (the structure builder's, mirrored for an L residue) on the base atoms that
    are there (at least three, RMSD at most :data:`FIT_RMSD`); O2' and O3' on their tetrahedral carbon and OP1 /
    OP2 on a phosphorus bonded to O5' and to the O3' before it, each on the side the measured hand gives (the
    signs of the builder's templates, the opposite for L).  A residue whose hand cannot be measured, and every
    other missing atom (sugar ring, C5', O5', the phosphorus, amino acids), is refused; the hand is measured
    again afterwards and a placement that would change it is undone.  ``report`` only lists them.
chain breaks, 5'-phosphates, names, numbers, records, LINK, CRYST1
    ``breaks`` ends a TER segment where O3'(i)-P(i+1) (C(i)-N(i+1) of amino acids) is longer than
    ``break_distance``, so that a program that bonds consecutive residues by name does not bond across a gap;
    ``strip_5p`` removes the 5'-phosphate of every segment (``mdatk.pdbtools.strip_5prime_phosphates``: a phosphate
    a LINK record bonds elsewhere stays); ``scheme`` renames the residues (:mod:`mdatk.pdbtools`, hands from the
    sugar geometry, terminal variants with ``terminals``, DNA with ``dna``; ``keep`` keeps the names);
    ``renumber`` ``chain`` numbers every chain from 1 (default ``keep``: numbers, chains and insertion codes stay);
    ``records`` applies a record policy; ``links`` ``polymer`` drops the LINK records that bond waters or ions
    (metal coordination), every LINK record of a residue that is removed goes, and those of D/L chimeras (3'-3',
    5'-5' junctions) follow their residues and are never repaired; ``cryst1`` ``remove`` drops CRYST1, SCALEn
    and ORIGXn.  CONECT records are always dropped.

Refusals: what a target cannot take and the operations cannot repair (unknown modifications, atoms that cannot
be placed where complete residues are needed, L nucleotides for a program of D-RNA only, LINK records for one
that takes none, CH where it is refused) are listed; :func:`hygiene_main` then stops (``on_refusal`` ``stop``)
or writes the structure anyway (``keep``).  Hands change only with ``mirror`` (``invert``: every atom inverted
through the origin, which keeps a unit cell or periodic box; ``x`` / ``y`` / ``z``: reflected through that coordinate
plane), which writes the mirror image of the whole structure with every nucleotide and amino acid renamed for its
new hand (:func:`mdatk.pdbtools.mirror_structure`); otherwise nothing is mirrored, and a residue is never renamed
against its measured hand.

Standard library only, so that the planner can copy this module (after :mod:`mdatk.pdbtools`) into the step's
helper script.
"""

from __future__ import annotations

import json
import math
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

try:
    from . import pdbtools
except ImportError:  # copied into a generated script after the PDB tools: they are this module
    pdbtools = sys.modules[__name__]

HYGIENE_TAG = "MDATK-hygiene"
HYGIENE_FINISHED = "MDATK-hygiene: finished"

# The operations and their defaults (a 'clean PDB': first model, one conformer, no waters or ligands, names and
# numbers kept, nothing invented)
DEFAULTS: Dict[str, object] = {
    "target": "a clean PDB",
    "model": 1,
    "altloc": "occupancy",  # occupancy | first | keep
    "chains": "",  # chain ids to keep ("" every chain)
    "waters": "remove",  # remove | keep
    "ions": "keep",  # remove | keep
    "ions_allowed": [],  # elements a target accepts ([] every one)
    "ligands": "remove",  # remove | keep
    "keep_residues": [],  # residue names that always stay
    "modified": "keep",  # convert | keep
    "protonated_c": "keep",  # keep | convert (CH -> C)
    "names": True,  # PDB v3 atom names
    "mirror": "no",  # no | invert | x | y | z: the mirror image of the whole structure
    "hydrogens": "keep",  # strip | keep | add | rebuild
    "missing": "report",  # rebuild | report
    "complete": False,  # missing atoms that cannot be placed are refusals
    "breaks": False,
    "break_distance": 3.0,
    "strip_5p": False,
    "scheme": "keep",  # amber | ccd | rosetta | pdb | standard | keep
    "terminals": True,
    "dna": True,
    "renumber": "keep",  # keep | chain
    "records": "keep",  # keep | rosetta | pdb | atom
    "links": "keep",  # keep | polymer
    "cryst1": "keep",  # keep | remove
    "refuse_l": False,  # a program of D-RNA only
    "refuse_links": False,  # a program that takes no LINK records (AMOEBA)
    "refuse_ch": False,  # a program without the C+ component
    "on_refusal": "stop",  # stop | keep
}

# The modified nucleotides converted to their parent (wwPDB Chemical Component Dictionary, checked against the
# CCD's atom and bond tables on 2026-12-07: every parent atom the code keeps has the parent's name and element,
# and every parent bond between them is a bond of the component): code -> (parent, atoms deleted, atoms
# relabelled {old: (new, element)}, substitutions {old: (new, element, bonded atom, bond length)}, note)
MODIFIED: Dict[str, Tuple[str, Tuple[str, ...], Dict[str, Tuple[str, str]],
                          Dict[str, Tuple[str, str, str, float]], str]] = {
    "PSU": ("U", (), {"C5": ("N1", "N"), "C4": ("C2", "C"), "O4": ("O2", "O"), "C2": ("C4", "C"),
                      "O2": ("O4", "O"), "N1": ("C5", "C")}, {},
            "pseudouridine: its ring relabelled onto uridine's (C5, bonded to C1', becomes N1)"),
    "5MC": ("C", ("CM5",), {}, {}, "5-methylcytidine: methyl removed"),
    "5MU": ("U", ("C5M",), {}, {}, "5-methyluridine (ribothymidine): methyl removed"),
    "1MA": ("A", ("CM1",), {}, {}, "1-methyladenosine: methyl removed"),
    "MAD": ("A", ("CM1",), {"OXT": ("OP3", "O")}, {}, "1-methyladenosine: methyl removed"),
    "2MA": ("A", ("CM2",), {}, {}, "2-methyladenosine: methyl removed"),
    "6MZ": ("A", ("C9",), {}, {}, "N6-methyladenosine: methyl removed"),
    "MA6": ("A", ("C9", "C10"), {}, {}, "N6,N6-dimethyladenosine: methyls removed"),
    "A2M": ("A", ("CM'",), {}, {}, "2'-O-methyladenosine: methyl removed"),
    "6IA": ("A", ("C12", "C13", "C14", "C15", "C16"), {}, {}, "N6-isopentenyladenosine: side chain removed"),
    "MIA": ("A", ("S10", "C11", "C12", "C13", "C14", "C15", "C16"), {}, {},
            "2-methylthio-N6-isopentenyladenosine: side chains removed"),
    "T6A": ("A", ("C10", "O10", "N11", "C12", "C13", "ODA", "ODB", "C14", "O14", "C15"), {}, {},
            "N6-threonylcarbamoyladenosine: side chain removed"),
    "12A": ("A", ("S2", "C2M", "CC", "OO", "N", "CA", "C", "O", "OXT", "CB", "OG1", "CG2"), {}, {},
            "2-methylthio-N6-threonylcarbamoyladenosine: side chains removed"),
    "A23": ("A", ("PC", "O1C", "O2C"), {}, {}, "2',3'-cyclic phosphate removed"),
    "1MG": ("G", ("CM1",), {}, {}, "1-methylguanosine: methyl removed"),
    "2MG": ("G", ("CM2",), {}, {}, "N2-methylguanosine: methyl removed"),
    "M2G": ("G", ("CM1", "CM2"), {}, {}, "N2,N2-dimethylguanosine: methyls removed"),
    "7MG": ("G", ("CM7",), {}, {}, "7-methylguanosine: methyl removed"),
    "G7M": ("G", ("CN7",), {}, {}, "7-methylguanosine: methyl removed"),
    "OMG": ("G", ("CM2",), {}, {}, "2'-O-methylguanosine: methyl removed"),
    "YYG": ("G", ("C3", "C10", "C11", "C12", "C13", "C14", "C15", "C16", "O17", "O18", "C19", "N20", "C21",
                  "O22", "O23", "C24"), {}, {}, "wybutosine: the extra rings and side chain removed"),
    "OMC": ("C", ("CM2",), {}, {}, "2'-O-methylcytidine: methyl removed"),
    "4OC": ("C", ("CM2", "CM4"), {}, {}, "N4,2'-O-dimethylcytidine: methyls removed"),
    "5IC": ("C", ("I",), {}, {}, "5-iodocytidine: iodine removed"),
    "CBV": ("C", ("BR",), {}, {}, "5-bromocytidine: bromine removed"),
    "OMU": ("U", ("CM2",), {}, {}, "2'-O-methyluridine: methyl removed"),
    "2MU": ("U", ("C5M", "C6'"), {}, {}, "2'-O,5-dimethyluridine: methyls removed"),
    "UR3": ("U", ("C3U",), {}, {}, "3-methyluridine: methyl removed"),
    "3MU": ("U", ("C10",), {"O9": ("OP3", "O")}, {}, "3-methyluridine: methyl removed"),
    "5BU": ("U", ("BR",), {}, {}, "5-bromouridine: bromine removed"),
    "H2U": ("U", (), {}, {}, "dihydrouridine: its C5-C6 ring is not planar as uridine's (minimise before MD)"),
    "4SU": ("U", (), {}, {"S4": ("O4", "O", "C4", 1.23)}, "4-thiouridine: S4 replaced by O4 on the C4-S4 bond"),
    "S4U": ("U", (), {}, {"S4": ("O4", "O", "C4", 1.23)}, "4-thiouridine: S4 replaced by O4 on the C4-S4 bond"),
    # DNA
    "5CM": ("DC", ("C5A",), {}, {}, "5-methyl-2'-deoxycytidine: methyl removed"),
    "5HC": ("DC", ("C5M", "O5"), {}, {}, "5-hydroxymethyl-2'-deoxycytidine: hydroxymethyl removed"),
    "CBR": ("DC", ("BR",), {}, {}, "5-bromo-2'-deoxycytidine: bromine removed"),
    "6MA": ("DA", ("C1",), {}, {}, "N6-methyl-2'-deoxyadenosine: methyl removed"),
    "8OG": ("DG", ("O8",), {}, {}, "8-oxo-2'-deoxyguanosine: O8 removed"),
    "6OG": ("DG", ("C",), {}, {}, "O6-methyl-2'-deoxyguanosine: methyl removed"),
    # protein
    "MSE": ("MET", (), {"SE": ("SD", "S")}, {}, "selenomethionine: SE relabelled SD (the C-S bonds are 0.15 Å "
                                                "longer than methionine's; minimise before MD)"),
}
# modified nucleotides MDATK refuses to convert, with the reason
REFUSED_MODIFIED: Dict[str, str] = {
    "3TD": "a C-glycoside (3-methylpseudouridine) whose ring MDATK does not relabel",
    "FHU": "a C-glycoside with a saturated ring (5-fluoro-6-hydroxy-pseudouridine)",
    "1RN": "an arabinose sugar (the 2'-OH on the other face) with a 2-thio base",
    "ONE": "a pyridinone base (no N3, no O2): no atoms of uridine's ring to keep",
    "1SC": "a 5'-thiophosphate whose oxygens are not named as uridine's",
    "70U": "a 2-thiouridine with a side chain (S2 in the place of O2)",
}
PARENT_BASE = {"A": ("A", "rna"), "C": ("C", "rna"), "G": ("G", "rna"), "U": ("U", "rna"), "DA": ("A", "dna"),
               "DC": ("C", "dna"), "DG": ("G", "dna"), "DT": ("T", "dna")}

# PDB v2 / program spellings of nucleotide atoms -> PDB v3 ('*' is read as a prime first)
OLD_ATOM_NAMES = {
    "O1P": "OP1", "O2P": "OP2", "O3P": "OP3",
    "1H5'": "H5'", "2H5'": "H5''", "H5'1": "H5'", "H5'2": "H5''", "H5A": "H5'", "H5B": "H5''",
    "1H2'": "H2'", "2H2'": "H2''", "H2'1": "H2'", "H2'2": "H2''", "2HO'": "HO2'", "HO'2": "HO2'", "H2O'": "HO2'",
    "H5T": "HO5'", "H3T": "HO3'", "HO5*": "HO5'", "HO3*": "HO3'",
    "1H6": "H61", "2H6": "H62", "1H2": "H21", "2H2": "H22", "1H4": "H41", "2H4": "H42",
}
THYMINE_NAMES = {"C5M": "C7", "1H5M": "H71", "2H5M": "H72", "3H5M": "H73", "H51": "H71", "H52": "H72",
                 "H53": "H73"}

# Base templates (name, coordinates Å) of MDATK's structure builder (mdatk.builder.template, D sugar, helix
# frame; tests check them against it): C1' and the base heavy atoms; RNA the Watson-Crick A-RNA unit's Arnott
# bases, DNA the crystal-derived B-DNA unit's
BASE_TEMPLATES: Dict[Tuple[str, str], Tuple[Tuple[str, Tuple[float, float, float]], ...]] = {
    ("rna", "A"): (("C1'", (6.514, 5.169, -1.242)), ("N9", (5.31, 4.312, -1.152)), ("C8", (4.018, 4.64, -1.447)),
                   ("N7", (3.177, 3.668, -1.257)), ("C5", (3.968, 2.623, -0.81)), ("C6", (3.681, 1.3, -0.431)),
                   ("N6", (2.437, 0.783, -0.454)), ("N1", (4.704, 0.531, -0.032)), ("C2", (5.937, 1.045, -0.022)),
                   ("N3", (6.332, 2.266, -0.349)), ("C4", (5.279, 3.002, -0.735))),
    ("rna", "C"): (("C1'", (6.514, 5.169, -1.242)), ("N1", (5.31, 4.312, -1.152)), ("C2", (5.473, 3.005, -0.714)),
                   ("O2", (6.61, 2.618, -0.418)), ("N3", (4.38, 2.197, -0.616)), ("C4", (3.167, 2.655, -0.945)),
                   ("N4", (2.134, 1.84, -0.831)), ("C5", (2.971, 4.006, -1.404)), ("C6", (4.071, 4.789, -1.488))),
    ("rna", "G"): (("C1'", (6.514, 5.169, -1.242)), ("N9", (5.31, 4.312, -1.152)), ("C8", (3.996, 4.617, -1.442)),
                   ("N7", (3.161, 3.626, -1.25)), ("C5", (3.976, 2.588, -0.797)), ("C6", (3.64, 1.262, -0.431)),
                   ("O6", (2.534, 0.718, -0.415)), ("N1", (4.776, 0.539, -0.033)), ("C2", (6.067, 1.046, 0.003)),
                   ("N2", (7.004, 0.188, 0.412)), ("N3", (6.38, 2.283, -0.347)), ("C4", (5.284, 2.993, -0.733))),
    ("rna", "U"): (("C1'", (6.514, 5.169, -1.242)), ("N1", (5.31, 4.312, -1.152)), ("C2", (5.485, 3.024, -0.711)),
                   ("O2", (6.573, 2.563, -0.406)), ("N3", (4.342, 2.259, -0.638)), ("C4", (3.057, 2.665, -0.964)),
                   ("O4", (2.111, 1.89, -0.849)), ("C5", (2.972, 4.033, -1.415)), ("C6", (4.069, 4.804, -1.489))),
    ("dna", "A"): (("C1'", (2.173, 5.331, 0.449)), ("N9", (0.967, 4.478, 0.267)), ("C8", (-0.339, 4.87, 0.153)),
                   ("N7", (-1.169, 3.88, 0.008)), ("C5", (-0.354, 2.763, 0.014)), ("C6", (-0.63, 1.384, -0.099)),
                   ("N6", (-1.871, 0.895, -0.26)), ("N1", (0.41, 0.539, -0.044)), ("C2", (1.634, 1.034, 0.114)),
                   ("N3", (2.019, 2.286, 0.238)), ("C4", (0.956, 3.108, 0.18))),
    ("dna", "C"): (("C1'", (2.173, 5.331, 0.449)), ("N1", (0.967, 4.478, 0.267)), ("C2", (1.15, 3.099, 0.197)),
                   ("O2", (2.297, 2.642, 0.282)), ("N3", (0.064, 2.305, 0.029)), ("C4", (-1.164, 2.83, -0.06)),
                   ("N4", (-2.19, 2.009, -0.218)), ("C5", (-1.377, 4.243, 0.005)), ("C6", (-0.273, 5.021, 0.176))),
    ("dna", "G"): (("C1'", (2.173, 5.331, 0.449)), ("N9", (0.967, 4.478, 0.267)), ("C8", (-0.356, 4.85, 0.151)),
                   ("N7", (-1.181, 3.846, -0.002)), ("C5", (-0.353, 2.723, 0.016)), ("C6", (-0.673, 1.351, -0.104)),
                   ("O6", (-1.774, 0.822, -0.254)), ("N1", (0.478, 0.547, -0.035)), ("C2", (1.765, 1.018, 0.123)),
                   ("N2", (2.73, 0.094, 0.162)), ("N3", (2.067, 2.308, 0.243)), ("C4", (0.966, 3.104, 0.181))),
    ("dna", "T"): (("C1'", (2.173, 5.331, 0.449)), ("N1", (0.967, 4.478, 0.267)), ("C2", (1.164, 3.114, 0.198)),
                   ("O2", (2.266, 2.602, 0.279)), ("N3", (0.018, 2.362, 0.031)), ("C4", (-1.268, 2.838, -0.074)),
                   ("O4", (-2.22, 2.063, -0.224)), ("C5", (-1.377, 4.274, 0.004)), ("C7", (-2.762, 4.837, -0.098)),
                   ("C6", (-0.281, 5.041, 0.174))),
}
SUGAR_ATOMS = {"rna": ("O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"),
               "dna": ("O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'")}
PHOSPHATE_ATOMS = ("P", "OP1", "OP2")
# Atoms placed on a tetrahedral centre: atom -> (centre, (neighbour 1, neighbour 2), bond length Å, angle between
# the two new bonds, degrees).  In a D sugar the signed volume centre(neighbour 1, neighbour 2, atom) is negative
# (the builder's templates: C2'(C1', C3', O2') -2.7, C3'(C2', C4', O3') -2.6 Å^3), positive in an L sugar.  OP1 /
# OP2 sit on P with O5' and the O3' before it: P(O5', OP1, OP2) is negative in D (RNA -2.37, DNA -2.42 Å^3).
TETRAHEDRAL = {"O2'": ("C2'", ("C1'", "C3'"), 1.42, 109.5), "O3'": ("C3'", ("C2'", "C4'"), 1.42, 109.5)}
P_OXYGEN_BOND = 1.48  # Å
P_OXYGEN_ANGLE = 119.6  # degrees, OP1-P-OP2
FIT_RMSD = 0.3  # Å: a base whose atoms fit the template worse is not completed
PEPTIDE_BREAK = 2.5  # Å: C(i)-N(i+1) longer is a chain break
ION_ELEMENTS = frozenset({"LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "FE", "CO", "NI", "CU", "ZN",
                          "CD", "HG", "PB", "AG", "AU", "PT", "TL", "AL", "CR", "V", "F", "CL", "BR", "I", "BE",
                          "LA", "LU", "EU", "GD", "TB", "YB", "SM", "IR", "OS", "RU", "RH", "PD", "Y", "SN"})
# The two hydrogens of a methylene named by their side (as mdatk.workflows.scripts.openmm_md.PROCHIRAL_H): the
# first name has a positive volume centre(partner 1, partner 2, H) in a D sugar, the other one in an L sugar
PROCHIRAL = (("C5'", ("O5'", "C4'"), "H5'", "H5''"), ("C2'", ("C1'", "C3'"), "H2'", "H2''"))

CATEGORIES = (("removed", "Removed"), ("converted", "Converted"), ("renamed", "Renamed"), ("added", "Added"),
              ("refused", "Refused"), ("kept", "Kept"), ("notes", "Notes"))


# --- small geometry (standard library) ------------------------------------------------------------------

def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _norm(a):
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def _unit(a):
    n = _norm(a) or 1.0
    return (a[0] / n, a[1] / n, a[2] / n)


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dist(a, b):
    return _norm(_sub(a, b))


def two_positions(centre, a, b, bond, angle):
    """The two positions of the missing pair of a tetrahedral-like centre bonded to ``a`` and ``b``: in the plane
    through the centre perpendicular to the plane of a and b, opposite their bisector, ``angle`` degrees apart."""
    u1, u2 = _unit(_sub(a, centre)), _unit(_sub(b, centre))
    bis = _unit((-(u1[0] + u2[0]), -(u1[1] + u2[1]), -(u1[2] + u2[2])))
    perp = _unit(_cross(u1, u2))
    half = math.radians(angle / 2.0)
    c, s = math.cos(half) * bond, math.sin(half) * bond
    return (tuple(centre[k] + c * bis[k] + s * perp[k] for k in range(3)),
            tuple(centre[k] + c * bis[k] - s * perp[k] for k in range(3)))


def _jacobi_top(m):
    """Eigenvector of the largest eigenvalue of a symmetric 4x4 matrix (cyclic Jacobi rotations)."""
    a = [list(row) for row in m]
    v = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _sweep in range(60):
        off = sum(a[i][j] ** 2 for i in range(4) for j in range(4) if i != j)
        if off < 1e-22:
            break
        for p in range(3):
            for q in range(p + 1, 4):
                if abs(a[p][q]) < 1e-30:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(4):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(4):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(4):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p], v[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    top = max(range(4), key=lambda i: a[i][i])
    return [v[k][top] for k in range(4)]


def superpose(mobile, target):
    """(rotation, mobile centroid, target centroid, RMSD) of the proper rotation that best moves ``mobile`` onto
    ``target`` (Horn's quaternion method): target ~ R (mobile - cm) + ct."""
    n = len(mobile)
    cm = tuple(sum(p[k] for p in mobile) / n for k in range(3))
    ct = tuple(sum(p[k] for p in target) / n for k in range(3))
    s = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(mobile, target):
        a, b = _sub(p, cm), _sub(q, ct)
        for i in range(3):
            for j in range(3):
                s[i][j] += a[i] * b[j]
    (sxx, sxy, sxz), (syx, syy, syz), (szx, szy, szz) = s
    m = [[sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
         [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
         [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
         [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz]]
    q0, q1, q2, q3 = _jacobi_top(m)
    rot = [[q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
           [2 * (q2 * q1 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
           [2 * (q3 * q1 - q0 * q2), 2 * (q3 * q2 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3]]
    moved = [_apply(rot, cm, ct, p) for p in mobile]
    rmsd = math.sqrt(sum(_dist(a, b) ** 2 for a, b in zip(moved, target)) / n)
    return rot, cm, ct, rmsd


def _apply(rot, cm, ct, p):
    d = _sub(p, cm)
    return tuple(rot[i][0] * d[0] + rot[i][1] * d[1] + rot[i][2] * d[2] + ct[i] for i in range(3))


def _spread(points) -> float:
    """The smallest singular-like extent: 0 for collinear points (area of the largest triangle, Å^2)."""
    best = 0.0
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            for k in range(j + 1, len(points)):
                best = max(best, _norm(_cross(_sub(points[j], points[i]), _sub(points[k], points[i]))) / 2)
    return best


# --- residues -------------------------------------------------------------------------------------------

def _label(res) -> str:
    return f"{res.chain or '_'}:{res.resseq}{res.icode} {res.name}"


def _short(items: Sequence[str], limit: int = 12) -> str:
    items = list(items)
    return ", ".join(items[:limit]) + (f" and {len(items) - limit} more" if len(items) > limit else "")


def _occupancy(atom) -> float:
    try:
        return float(atom.tail[27:33])
    except (ValueError, IndexError):
        return 1.0


def _heavy(res) -> list:
    return [a for a in res.atoms if not pdbtools.is_hydrogen(a, res.name)]


def is_water(res) -> bool:
    return res.name.strip().upper() in pdbtools._WATER


def is_ion(res) -> bool:
    """A residue of one heavy atom of a metal or halide (not water)."""
    heavy = _heavy(res)
    if is_water(res) or len(heavy) != 1:
        return False
    return pdbtools.element_of(heavy[0], res.name) in ION_ELEMENTS


def ion_element(res) -> str:
    return pdbtools.element_of(_heavy(res)[0], res.name) if _heavy(res) else ""


def _sugar_like(res) -> bool:
    names = {a.name.replace("*", "'") for a in res.atoms}
    return "C1'" in names and ("C4'" in names or "O4'" in names)


def _bonded(before, after) -> bool:
    o3 = before.coords().get("O3'")
    p = after.coords().get("P")
    return o3 is not None and p is not None and _dist(o3, p) <= pdbtools.O3_P_BONDED


def modified_in_chain(structure) -> List[object]:
    """The residues that are no nucleotide by name (nor amino acid, water, ion) but have a sugar and are bonded
    O3'-P to a polymer neighbour of their TER segment, or are named in :data:`MODIFIED`: modified nucleotides of
    a chain.  A nucleotide-like residue bonded to nothing (a free GTP, ATP ...) is a ligand."""
    out = []
    for seg in structure.segments:
        for k, res in enumerate(seg):
            name = res.name.strip().upper()
            if pdbtools._is_polymer(res) or is_water(res) or is_ion(res):
                continue
            if name == "MSE":  # selenomethionine: the modified residue of proteins
                out.append(res)
                continue
            if not _sugar_like(res):
                continue
            prev = seg[k - 1] if k > 0 else None
            nxt = seg[k + 1] if k + 1 < len(seg) else None
            linked = (prev is not None and _bonded(prev, res)) or (nxt is not None and _bonded(res, nxt))
            if linked or name in MODIFIED or name in REFUSED_MODIFIED:
                out.append(res)
    return out


def _junction_phosphate(structure, res, seg) -> bool:
    """A residue of phosphate atoms that belongs to the chain: a chimera's PO2 bridge (LINK records), or a lone
    5'-phosphate in a segment with nucleotides."""
    if not pdbtools._phosphate_only(res):
        return False
    if any(pdbtools._nucleotide(r) for r in seg if r is not res):
        return True
    names = {(link.first.chain, link.first.resseq, link.first.resname) for link in pdbtools.link_records(structure)}
    names |= {(link.second.chain, link.second.resseq, link.second.resname)
              for link in pdbtools.link_records(structure)}
    return (res.chain, res.resseq, res.name.strip()) in names


def classify(structure) -> Dict[int, str]:
    """id(residue) -> 'polymer', 'modified', 'water', 'ion', 'ligand' or 'virtual'."""
    modified = {id(r) for r in modified_in_chain(structure)}
    out = {}
    for seg in structure.segments:
        for res in seg:
            name = res.name.strip().upper()
            if name in pdbtools.VIRTUAL_RESIDUES:
                kind = "virtual"
            elif pdbtools._is_polymer(res) or _junction_phosphate(structure, res, seg):
                kind = "polymer"
            elif id(res) in modified:
                kind = "modified"
            elif is_water(res):
                kind = "water"
            elif is_ion(res):
                kind = "ion"
            else:
                kind = "ligand"
            out[id(res)] = kind
    return out


def rna_chains(structure) -> set:
    """The chains with a nucleotide of an RNA name that has its O2' (an RNA chain)."""
    out = set()
    for res in structure.residues():
        named = pdbtools.parse_residue_name(res.name)
        if named is not None and named.sugar == "rna" and any(a.name.replace("*", "'") == "O2'" for a in res.atoms):
            out.add(res.chain)
    return out


def sugar_of(res, chains_rna: set):
    """The residue as a nucleotide (mdatk.pdbtools.nucleotide, recognised from its atoms too), but RNA when an RNA
    name lacks its O2' in a chain of RNA (a missing atom, not DNA: mdatk.pdbtools reads an RNA name without O2'
    as DNA, as CHARMM and old PDB files name DNA)."""
    nt = pdbtools.nucleotide(res, infer=True)
    if nt is not None and nt.sugar == "dna" and res.chain in chains_rna:
        named = pdbtools.parse_residue_name(res.name)
        if named is not None and named.sugar == "rna":
            return nt._replace(sugar="rna")
    return nt


def residue_hand(res) -> Optional[str]:
    """'D', 'L' or None from the residue's sugar geometry (mdatk.pdbtools.sugar_chirality)."""
    nt = pdbtools.nucleotide(res, infer=True)
    base = nt.base if nt else pdbtools.infer_base((a.name for a in res.atoms), res.name)
    return pdbtools.sugar_chirality(res.coords(), base)[0]


# --- the report ------------------------------------------------------------------------------------------

class Report:
    """What :func:`prepare` changed, by category (:data:`CATEGORIES`), and the refusals."""

    def __init__(self):
        self.lines: Dict[str, List[str]] = {key: [] for key, _title in CATEGORIES}

    def add(self, category: str, text: str) -> None:
        if text:
            self.lines[category].append(text)

    def extend(self, category: str, notes: Sequence[str]) -> None:
        for note in notes:
            if note.startswith("WARNING:"):
                self.add("notes", note)
            else:
                self.add(category, note)

    @property
    def refusals(self) -> List[str]:
        return list(self.lines["refused"])

    def text(self, title: str = "") -> str:
        out = [title] if title else []
        for key, heading in CATEGORIES:
            if self.lines[key]:
                out += ["", f"{heading}:"] + [f"  - {line}" for line in self.lines[key]]
        if not any(self.lines.values()):
            out += ["", "Nothing to change."]
        return "\n".join(out) + "\n"

    def counts(self) -> Dict[str, int]:
        return {key: len(lines) for key, lines in self.lines.items()}


class Result:
    """The text written, the report, the facts of the result (:func:`facts`) and the structure."""

    def __init__(self, text: str, report: Report, facts: Dict[str, object], structure):
        self.text = text
        self.report = report
        self.facts = facts
        self.structure = structure

    @property
    def refusals(self) -> List[str]:
        return self.report.refusals


# --- operations ----------------------------------------------------------------------------------------

def select_model(text: str, model: int) -> Tuple[str, int]:
    """(the text with only model ``model`` of a multi-model file, the number of models); a file without MODEL
    records is one model."""
    lines = text.splitlines()
    n = sum(1 for ln in lines if ln[:6].strip().upper() == "MODEL")
    if model > max(n, 1):
        raise pdbtools.PDBError(f"model {model} asked for, the file has {max(n, 1)}")
    if n <= 1 or model <= 1:
        return text, max(n, 1)
    out, k, inside = [], 0, False
    for ln in lines:
        rec = ln[:6].strip().upper()
        if rec == "MODEL":
            k += 1
            inside = k == model
            if inside:
                out.append(ln)
            continue
        if rec == "ENDMDL":
            if inside:
                out.append(ln)
            inside = False
            continue
        if rec in ("ATOM", "HETATM", "TER", "ANISOU", "SIGATM", "SIGUIJ"):
            if inside:
                out.append(ln)
            continue
        out.append(ln)
    return "\n".join(out) + "\n", n


def resolve_altlocs(structure, mode: str, report: Report) -> None:
    """One conformer per residue (``occupancy`` or ``first``); ``keep`` leaves them."""
    if mode == "keep":
        n = sum(1 for r in structure.residues() for a in r.atoms if a.alt)
        if n:
            report.add("kept", f"{n} atoms with alternate locations (as asked)")
        return
    dropped_res: List[str] = []
    for seg in structure.segments:  # microheterogeneity: two residues with one number and other names
        keep = []
        for res in seg:
            prev = keep[-1] if keep else None
            if (prev is not None and (prev.chain, prev.resseq, prev.icode) == (res.chain, res.resseq, res.icode)
                    and prev.name != res.name and all(a.alt for a in prev.atoms + res.atoms)):
                score = {id(r): (sum(_occupancy(a) for a in r.atoms) / max(len(r.atoms), 1),
                                 min(a.alt for a in r.atoms)) for r in (prev, res)}
                if mode == "first":
                    better = prev if score[id(prev)][1] <= score[id(res)][1] else res
                else:
                    better = prev if score[id(prev)][0] >= score[id(res)][0] else res
                worse = res if better is prev else prev
                dropped_res.append(f"{_label(worse)} (kept {better.name})")
                keep[-1] = better
                continue
            keep.append(res)
        seg[:] = keep
    changed: List[str] = []
    removed = 0
    for res in structure.residues():
        labels = sorted({a.alt for a in res.atoms if a.alt})
        if not labels:
            continue
        if mode == "first":
            chosen = labels[0]
        else:
            totals = {lab: sum(_occupancy(a) for a in res.atoms if a.alt == lab) for lab in labels}
            chosen = max(labels, key=lambda lab: (totals[lab], -labels.index(lab)))
        by_name: Dict[str, list] = {}
        for a in res.atoms:
            by_name.setdefault(a.name, []).append(a)
        keep = []
        for a in res.atoms:
            group = by_name[a.name]
            if not a.alt:
                keep.append(a)
            elif a.alt == chosen:
                keep.append(a)
            elif not any(b.alt == chosen or not b.alt for b in group):
                best = max(group, key=_occupancy)  # only other labels: its most occupied copy
                if a is best:
                    keep.append(a)
        removed += len(res.atoms) - len(keep)
        for a in keep:
            a.alt = ""
        res.atoms = keep
        changed.append(f"{res.chain or '_'}:{res.resseq}{res.icode} {chosen}")
    if changed:
        how = "highest occupancy" if mode == "occupancy" else "first label"
        report.add("removed", f"alternate locations ({how}): kept one conformer of {len(changed)} residue(s), "
                              f"{removed} atom(s) removed: {_short(changed)}")
    if dropped_res:
        report.add("removed", f"{len(dropped_res)} residue(s) modelled twice under other names (microheterogeneity): "
                              + _short(dropped_res))


def select_chains(structure, chains: str, report: Report) -> None:
    wanted = {c.strip() for c in chains.replace(",", " ").split() if c.strip()}
    if not wanted:
        return
    gone = set()
    for res in structure.residues():
        if res.chain not in wanted and (res.chain or "_") not in wanted:
            gone.add(res.chain or "_")
            res.atoms = []
    gone = sorted(gone)
    pdbtools._drop_empty(structure)
    if gone:
        report.add("removed", f"chain(s) {', '.join(gone)} (kept {', '.join(sorted(wanted))})")
    if not structure.segments:
        raise pdbtools.PDBError(f"no atoms left in chain(s) {', '.join(sorted(wanted))}")


def remove_residues(structure, ops: Dict[str, object], report: Report) -> None:
    """Waters, ions, ligands and Rosetta's virtual residues, as ``ops`` say."""
    kinds = classify(structure)
    keep_names = {str(n).strip().upper() for n in ops.get("keep_residues") or [] if str(n).strip()}
    allowed = {str(e).strip().upper() for e in ops.get("ions_allowed") or []}
    gone: Dict[str, List[str]] = {"water": [], "ion": [], "ligand": [], "virtual": [], "ion-element": []}
    kept: Dict[str, List[str]] = {"water": [], "ion": [], "ligand": []}
    for res in list(structure.residues()):
        kind = kinds[id(res)]
        name = res.name.strip().upper()
        if kind in ("polymer", "modified"):
            continue
        if kind == "virtual":
            gone["virtual"].append(_label(res))
            res.atoms = []
            continue
        if name in keep_names:
            kept[kind if kind in kept else "ligand"].append(_label(res))
            continue
        mode = ops.get({"water": "waters", "ion": "ions", "ligand": "ligands"}[kind])
        if mode == "remove":
            gone[kind].append(_label(res) if kind != "water" else name)
            res.atoms = []
        elif kind == "ion" and allowed and ion_element(res) not in allowed:
            gone["ion-element"].append(_label(res))
            res.atoms = []
        else:
            kept[kind].append(_label(res) if kind != "water" else name)
    pdbtools._drop_empty(structure)
    if gone["virtual"]:
        report.add("removed", f"{len(gone['virtual'])} Rosetta virtual residue(s) (no atoms of the molecule): "
                              + _short(gone["virtual"]))
    if gone["water"]:
        report.add("removed", f"{len(gone['water'])} water(s)")
    if gone["ion"]:
        report.add("removed", f"{len(gone['ion'])} ion(s): {_short(gone['ion'])}")
    if gone["ion-element"]:
        report.add("removed", f"{len(gone['ion-element'])} ion(s) the target has no parameters for (it takes "
                              f"{', '.join(sorted(allowed))}): {_short(gone['ion-element'])}")
    if gone["ligand"]:
        report.add("removed", f"{len(gone['ligand'])} ligand(s) / heterogen(s): {_short(gone['ligand'])}")
    if kept["water"]:
        report.add("kept", f"{len(kept['water'])} water(s)")
    if kept["ion"]:
        report.add("kept", f"{len(kept['ion'])} ion(s): {_short(kept['ion'])}")
    if kept["ligand"]:
        report.add("kept", f"{len(kept['ligand'])} ligand(s) / heterogen(s): {_short(kept['ligand'])}")
    if not structure.segments:
        raise pdbtools.PDBError("no atoms left after removing waters, ions and ligands")


def _hand_name(parent: str, hand: Optional[str]) -> str:
    """The parent's name for the residue's measured hand (an L residue gets the CCD's L component)."""
    if parent in PARENT_BASE and hand == "L":
        base, sugar = PARENT_BASE[parent]
        return pdbtools.scheme_name(base, "L", "", "rosetta", sugar)
    return parent


def convert_modified(structure, ops: Dict[str, object], report: Report) -> None:
    """Modified nucleotides of a chain to their parents (``ops['modified']`` 'convert') or listed; CH to C."""
    convert = ops.get("modified") == "convert"
    done: List[str] = []
    refused: List[str] = []
    listed: List[str] = []
    notes: Dict[str, int] = {}
    for res in modified_in_chain(structure):
        name = res.name.strip().upper()
        if not convert:
            listed.append(_label(res))
            continue
        if name not in MODIFIED:
            why = REFUSED_MODIFIED.get(name, "not among the modifications MDATK converts")
            refused.append(f"{_label(res)} ({why})")
            continue
        parent, deletes, renames, subs, note = MODIFIED[name]
        hand = residue_hand(res)
        old = _label(res)
        new_atoms = []
        dropped_h = 0
        for a in res.atoms:
            std = a.name.replace("*", "'")
            if pdbtools.is_hydrogen(a, res.name):
                dropped_h += 1
                continue
            if std in deletes:
                continue
            if std in renames:
                a.name, a.element = renames[std]
            if std in subs:
                new, element, partner, length = subs[std]
                anchor = next((b for b in res.atoms if b.name == partner), None)
                if anchor is None:
                    continue  # the missing-atom step lists the parent atom
                d = _unit(_sub(a.xyz, anchor.xyz))
                xyz = tuple(anchor.xyz[k] + length * d[k] for k in range(3))
                a.tail = a.tail[:3] + f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}" + a.tail[27:]
                a.name, a.element = new, element
            new_atoms.append(a)
        res.atoms = new_atoms
        res.name = _hand_name(parent, hand)
        for a in res.atoms:
            a.record = "ATOM"
        done.append(f"{old} -> {res.name}" + (f" ({dropped_h} H removed)" if dropped_h else ""))
        notes[note] = notes.get(note, 0) + 1
    ch_done = []
    if ops.get("protonated_c") == "convert":
        for res in structure.residues():
            if res.name.strip().upper() == pdbtools.PROTONATED_C:
                res.atoms = [a for a in res.atoms if a.name != "HN3"]
                hand = residue_hand(res)
                res.name = _hand_name("C", hand)
                ch_done.append(_label(res))
    if done:
        report.add("converted", f"{len(done)} modified residue(s) to their parent component: {_short(done)}")
        for note, n in notes.items():
            report.add("converted", f"{note} (x{n})")
    if ch_done:
        report.add("converted", f"{len(ch_done)} N3-protonated cytidine(s) CH (C+) to neutral C, HN3 removed: "
                                + _short(ch_done))
    if refused:
        report.add("refused", f"{len(refused)} modified residue(s) not converted: {_short(refused)}")
    if listed:
        report.add("kept", f"{len(listed)} modified residue(s) under their own names: {_short(listed)}")


def normalise_atom_names(structure, report: Report) -> None:
    """PDB v3 names of nucleotide atoms (:data:`OLD_ATOM_NAMES`, thymine's :data:`THYMINE_NAMES`)."""
    changed: Dict[Tuple[str, str], int] = {}
    for res in structure.residues():
        nt = pdbtools.nucleotide(res, infer=True)
        if nt is None:
            continue
        have = {a.name for a in res.atoms}
        table = dict(OLD_ATOM_NAMES, **(THYMINE_NAMES if nt.base == "T" else {}))
        for a in res.atoms:
            name = a.name.replace("*", "'")
            new = table.get(name, name)
            if res.name.strip().upper() in pdbtools.CCD_ATOM_NAMES:  # 0DA / 0DT: standard names in memory
                new = pdbtools.standard_atom_name(res.name, new)
            if new != a.name and new not in have:
                changed[(a.name, new)] = changed.get((a.name, new), 0) + 1
                have.discard(a.name)
                have.add(new)
                a.name = new
    if changed:
        report.add("renamed", "atom names to PDB v3: " + ", ".join(
            f"{a}->{b} x{n}" for (a, b), n in sorted(changed.items(), key=lambda kv: -kv[1])))


def name_methylene_hydrogens(structure, report: Report) -> None:
    """Name the two hydrogens of C5' (and C2' of DNA) H5' / H5'' by their side for the residue's measured hand."""
    renamed = []
    for res in structure.residues():
        nt = pdbtools.nucleotide(res, infer=True)
        if nt is None:
            continue
        hand = residue_hand(res)
        if hand not in ("D", "L"):
            continue
        coords = res.coords()
        for centre, (p1, p2), first, second in PROCHIRAL:
            if centre not in coords or p1 not in coords or p2 not in coords:
                continue
            hs = [a for a in res.atoms if a.name in (first, second)]
            if len(hs) != 2:
                continue
            v = pdbtools.chiral_volume(coords[centre], coords[p1], coords[p2], hs[0].xyz)
            positive, other = (hs[0], hs[1]) if v > 0 else (hs[1], hs[0])
            want_pos = first if hand == "D" else second
            want_other = second if hand == "D" else first
            if positive.name != want_pos:
                positive.name, other.name = want_pos, want_other
                renamed.append(f"{res.chain or '_'}:{res.resseq}{res.icode} {first}/{second}")
    if renamed:
        report.add("renamed", f"{len(renamed)} pair(s) of methylene hydrogens named by their side for the "
                              f"residue's hand: {_short(renamed)}")


def remove_hydrogens(structure, report: Report, why: str) -> None:
    notes = pdbtools.strip_hydrogens(structure)
    if notes:
        report.add("removed", f"{notes[0][len('Removed '):]} ({why})")


def _new_atom(like, name: str, xyz, element: str):
    tail = like.tail.ljust(49)
    tail = tail[:3] + f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}" + "  1.00" + tail[33:]
    return pdbtools.Atom(like.record, name, "", tail, element)


def _expected(res, nt, first: bool) -> List[str]:
    names = list(SUGAR_ATOMS[nt.sugar]) + [n for n, _x in BASE_TEMPLATES[(nt.sugar, nt.base)][1:]]
    have = {a.name for a in res.atoms}
    if not first or "P" in have:
        names = list(PHOSPHATE_ATOMS) + names
    return names


def _place_base(res, nt, hand, missing: List[str]) -> Tuple[List[str], str]:
    """Missing base atoms from the template fitted on the base atoms present (and C1')."""
    template = dict(BASE_TEMPLATES[(nt.sugar, nt.base)])
    if hand == "L":
        template = {n: (-x, y, z) for n, (x, y, z) in template.items()}
    coords = {pdbtools.standard_atom_name(res.name, a.name): a.xyz for a in res.atoms}
    common = [n for n in template if n in coords]
    if len(common) < 3 or _spread([coords[n] for n in common]) < 1.0:
        return [], "too few base atoms to fit the template on"
    rot, cm, ct, rmsd = superpose([template[n] for n in common], [coords[n] for n in common])
    if rmsd > FIT_RMSD:
        return [], f"the base atoms fit the template with RMSD {rmsd:.2f} Å (more than {FIT_RMSD:g})"
    like = next(a for a in res.atoms if a.name in common)
    added = []
    for name in missing:
        if name in template:
            xyz = _apply(rot, cm, ct, template[name])
            res.atoms.append(_new_atom(like, name, xyz, name[0]))
            added.append(name)
    return added, f"RMSD {rmsd:.2f} Å on {len(common)} atoms"


def _place_tetrahedral(res, name: str, hand: str) -> bool:
    centre, (n1, n2), bond, angle = TETRAHEDRAL[name]
    coords = res.coords()
    if centre not in coords or n1 not in coords or n2 not in coords:
        return False
    c, a, b = coords[centre], coords[n1], coords[n2]
    want = -1.0 if hand == "D" else 1.0
    for xyz in two_positions(c, a, b, bond, angle):
        if pdbtools.chiral_volume(c, a, b, xyz) * want > 0:
            like = next(x for x in res.atoms if x.name == centre)
            res.atoms.append(_new_atom(like, name, xyz, "O"))
            return True
    return False


def _place_phosphate_oxygens(res, prev, hand: str, missing: List[str]) -> List[str]:
    coords = res.coords()
    if prev is None or "P" not in coords or "O5'" not in coords:
        return []
    o3 = prev.coords().get("O3'")
    if o3 is None or _dist(o3, coords["P"]) > pdbtools.O3_P_BONDED:
        return []
    p, o5 = coords["P"], coords["O5'"]
    c1, c2 = two_positions(p, o5, o3, P_OXYGEN_BOND, P_OXYGEN_ANGLE)
    want = -1.0 if hand == "D" else 1.0
    op1, op2 = (c1, c2) if pdbtools.chiral_volume(p, o5, c1, c2) * want > 0 else (c2, c1)
    have = {n: coords[n] for n in ("OP1", "OP2") if n in coords}
    if len(have) == 1:  # one oxygen is there: the other takes the remaining position (and must be its partner)
        (name, xyz), = have.items()
        other = "OP2" if name == "OP1" else "OP1"
        mine = op1 if name == "OP1" else op2
        if _dist(xyz, mine) > 0.6:  # the oxygen that is there sits where its partner belongs: names swapped
            return []
        place = {other: op2 if other == "OP2" else op1}
    else:
        place = {"OP1": op1, "OP2": op2}
    like = next(a for a in res.atoms if a.name == "P")
    added = []
    for name in missing:
        if name in place:
            res.atoms.append(_new_atom(like, name, place[name], "O"))
            added.append(name)
    return added


def complete_residues(structure, ops: Dict[str, object], report: Report) -> None:
    """List (``missing`` 'report') or place (``rebuild``) the missing heavy atoms of the nucleotides."""
    rebuild = ops.get("missing") == "rebuild"
    complete = bool(ops.get("complete"))
    added_all, refused, listed = [], [], []
    chains_rna = rna_chains(structure)
    for seg in structure.segments:
        prev = None
        for res in seg:
            nt = sugar_of(res, chains_rna)
            if nt is None or (nt.sugar, nt.base) not in BASE_TEMPLATES:
                prev = None if nt is None else res
                continue
            first = prev is None or not ("O3'" in prev.coords() and "P" in res.coords()
                                         and _dist(prev.coords()["O3'"], res.coords()["P"]) <= pdbtools.O3_P_BONDED)
            have = {pdbtools.standard_atom_name(res.name, a.name) for a in res.atoms}
            missing = [n for n in _expected(res, nt, prev is None) if n not in have]
            if not missing:
                prev = res
                continue
            where = f"{res.chain or '_'}:{res.resseq}{res.icode} {res.name}"
            if not rebuild:
                listed.append(f"{where} ({' '.join(missing)})")
                prev = res
                continue
            hand = residue_hand(res)
            if hand not in ("D", "L"):
                refused.append(f"{where} ({' '.join(missing)}: the sugar's hand cannot be measured)")
                prev = res
                continue
            before = len(res.atoms)
            added: List[str] = []
            base_missing = [n for n in missing if n in dict(BASE_TEMPLATES[(nt.sugar, nt.base)])]
            why = ""
            if base_missing:
                got, why = _place_base(res, nt, hand, base_missing)
                added += got
            for name in ("O2'", "O3'"):
                if name in missing and _place_tetrahedral(res, name, hand):
                    added.append(name)
            ops_missing = [n for n in ("OP1", "OP2") if n in missing]
            if ops_missing and not first:
                added += _place_phosphate_oxygens(res, prev, hand, ops_missing)
            if added and residue_hand(res) != hand:  # never change the hand
                res.atoms = res.atoms[:before]
                added = []
                why = "a placement would change the measured hand"
            left = [n for n in missing if n not in added]
            if added:
                added_all.append(f"{where} {' '.join(added)} ({hand})")
            if left:
                text = f"{where} ({' '.join(left)}" + (f"; {why}" if why and set(left) & set(base_missing) else "")
                refused.append(text + ")")
            prev = res
    if added_all:
        report.add("added", f"missing heavy atoms of {len(added_all)} nucleotide(s), placed for each residue's "
                            f"own hand (base: the builder's template fitted on the atoms there; O2', O3', OP1/OP2: "
                            f"tetrahedral, on the side of the hand): {_short(added_all)}")
    if refused:
        text = f"missing heavy atoms that cannot be placed in {len(refused)} nucleotide(s): {_short(refused)}"
        report.add("refused" if complete else "notes", text)
    if listed:
        text = f"missing heavy atoms in {len(listed)} nucleotide(s) (listed only): {_short(listed)}"
        report.add("refused" if complete else "notes", text)


def split_at_breaks(structure, distance: float, report: Report) -> None:
    """End a TER segment where consecutive nucleotides (amino acids) are not bonded: O3'(i)-P(i+1) (C(i)-N(i+1))
    longer than ``distance`` (:data:`PEPTIDE_BREAK`)."""
    out, breaks = [], []
    for seg in structure.segments:
        cur = []
        for res in seg:
            if cur:
                prev = cur[-1]
                d = None
                pc, rc = prev.coords(), res.coords()
                if pdbtools._nucleotide(prev) and pdbtools._nucleotide(res) and "O3'" in pc and "P" in rc:
                    d, limit = _dist(pc["O3'"], rc["P"]), distance
                elif pdbtools._is_polymer(prev) and pdbtools._is_polymer(res) and "C" in pc and "N" in rc:
                    d, limit = _dist(pc["C"], rc["N"]), PEPTIDE_BREAK
                if d is not None and d > limit:
                    breaks.append(f"{prev.chain or '_'}:{prev.resseq}{prev.icode}/{res.resseq}{res.icode} "
                                  f"({d:.1f} Å)")
                    out.append(cur)
                    cur = []
            cur.append(res)
        if cur:
            out.append(cur)
    structure.segments = out
    if breaks:
        report.add("notes", f"{len(breaks)} chain break(s) end a TER segment (no bond across them; the residues "
                            f"after a break start a new segment): {_short(breaks)}")


def drop_metal_links(structure, report: Report) -> None:
    """LINK records that bond a water or an ion (metal coordination, not a covalent bond of the polymer)."""
    kinds = {}
    for res in structure.residues():
        kinds[(res.chain, res.resseq, res.icode or "", res.name.strip())] = (
            "solvent" if is_water(res) or is_ion(res) else "other")
    dropped = []
    for lines in (structure.header, structure.trailer):
        keep = []
        for line in lines:
            if pdbtools._is_link(line):
                record = pdbtools._link_record(line)
                if record is not None and any(
                        kinds.get((e.chain, e.resseq, e.icode or "", e.resname)) == "solvent"
                        or e.resname.upper() in pdbtools._WATER for e in (record.first, record.second)):
                    dropped.append(pdbtools._link_text(record))
                    continue
            keep.append(line)
        lines[:] = keep
    if dropped:
        report.add("removed", f"{len(dropped)} LINK record(s) to waters or ions (metal coordination): "
                              + _short(dropped))


def mirror_image(structure, how: str, report: Report) -> None:
    """The mirror image of the whole structure (``how``: invert, x, y or z), names following the hands
    (:func:`mdatk.pdbtools.mirror_structure`; in the input's own name scheme, unless ``scheme`` renames them
    afterwards)."""
    if how not in ("invert",) + pdbtools.MIRROR_PLANES:
        raise pdbtools.PDBError(f"unknown mirror operation {how!r} (choose from no, invert, x, y, z)")
    notes = pdbtools.mirror_structure(structure, plane=None if how == "invert" else how)
    report.add("converted", notes[0])
    for note in notes[1:]:
        kind = "notes" if note.startswith("WARNING") else "renamed" if note.startswith("Renamed") else "converted"
        report.add(kind, note)


def remove_cryst1(structure, report: Report) -> None:
    before = len(structure.header)
    structure.header = [ln for ln in structure.header if not ln.startswith(("CRYST1", "SCALE", "ORIGX"))]
    if len(structure.header) != before:
        report.add("removed", "CRYST1 (and SCALEn / ORIGXn)")


# --- facts ------------------------------------------------------------------------------------------------

def facts(structure) -> Dict[str, object]:
    """What the steps after know of the result (as the structure builder's port data): 'chirality' D, L or mixed
    from the sugar geometry of the nucleotides whose hand is measured, 'l_rna', 'l_dna', 'rna', 'dna',
    'hydrogens' (every residue of more than one atom has hydrogens), 'phosphate5' (a segment's first nucleotide
    keeps a phosphorus), 'protonated_c' (number of CH), 'links' (LINK records), 'waters', 'ions', 'ligands'."""
    hands = set()
    out: Dict[str, object] = {"rna": False, "dna": False, "l_rna": False, "l_dna": False}
    chains_rna = rna_chains(structure)
    for res in structure.residues():
        nt = sugar_of(res, chains_rna)
        if nt is None:
            continue
        hand = residue_hand(res)
        out[nt.sugar] = True
        if hand:
            hands.add(hand)
            if hand == "L":
                out["l_" + nt.sugar] = True
    if hands:
        out["chirality"] = hands.pop() if len(hands) == 1 else "mixed"
    multi = [r for r in structure.residues() if len(r.atoms) > 1]
    out["hydrogens"] = bool(multi) and all(any(pdbtools.is_hydrogen(a, r.name) for a in r.atoms) for r in multi)
    phos = False
    for seg in structure.segments:
        first = next((r for r in seg if pdbtools._nucleotide(r)), None)
        if first is not None and any(a.name == "P" for a in first.atoms):
            phos = True
    out["phosphate5"] = phos
    ch = sum(1 for r in structure.residues() if r.name.strip().upper() == pdbtools.PROTONATED_C)
    if ch:
        out["protonated_c"] = ch
    out["links"] = len(pdbtools.link_records(structure))
    kinds = classify(structure)
    for kind, key in (("water", "waters"), ("ion", "ions"), ("ligand", "ligands"), ("modified", "modified")):
        out[key] = sum(1 for v in kinds.values() if v == kind)
    return out


# --- the whole preparation -----------------------------------------------------------------------------

def prepare(source, ops: Optional[Dict[str, object]] = None) -> Result:
    """Apply the operations ``ops`` (:data:`DEFAULTS` completed) to a PDB (text or path); returns the
    :class:`Result` (text, report, facts).  Raises PDBError for an unreadable file or one with no atoms left."""
    o = dict(DEFAULTS)
    o.update(ops or {})
    report = Report()
    text = pdbtools._read_text(source)
    text, n_models = select_model(text, int(o["model"]))
    s = pdbtools.read_pdb(text)
    if n_models > 1:
        report.add("removed", f"models other than model {int(o['model'])} of {n_models}")
    for note in s.notes:
        if not note.startswith("Kept model"):
            report.add("notes", note)
    stale = [ln for ln in s.header if ln.startswith("REMARK 950")]
    if stale and (o["scheme"] != "keep" or o["renumber"] != "keep"):
        s.header = [ln for ln in s.header if not ln.startswith("REMARK 950")]
        report.add("removed", f"{len(stale)} REMARK 950 base-pair annotation lines (they name the residues as read)")
    if s.conect:
        report.add("removed", f"{len(s.conect)} CONECT records")
    with pdbtools.follow_links(s) as link_notes:
        resolve_altlocs(s, str(o["altloc"]), report)
        select_chains(s, str(o["chains"] or ""), report)
        remove_residues(s, o, report)
        convert_modified(s, o, report)
        if o["names"]:
            normalise_atom_names(s, report)
        if o["mirror"] != "no":
            mirror_image(s, str(o["mirror"]), report)
        if o["hydrogens"] in ("strip", "rebuild"):
            remove_hydrogens(s, report, "the target rebuilds them" if o["hydrogens"] == "strip"
                            else "every hydrogen is placed anew")
        complete_residues(s, o, report)
        if o["hydrogens"] in ("keep", "add"):
            name_methylene_hydrogens(s, report)
        if o["breaks"]:
            split_at_breaks(s, float(o["break_distance"]), report)
        if o["strip_5p"]:
            report.extend("removed", pdbtools.strip_5prime_phosphates(s))
        report.extend("notes", [n for n in pdbtools.assign_chirality(s, detect=True)
                                if n.startswith("WARNING") or "undetermined" in n])
        if o["scheme"] != "keep":
            chains_rna = rna_chains(s)
            odd = [r for r in s.residues() if (sugar_of(r, chains_rna) or (None, ""))[1] == "rna"
                   and pdbtools._nucleotide(r) is not None and pdbtools._nucleotide(r).sugar == "dna"]
            only = None
            if odd:  # RNA residues without O2' keep their names: the scheme would name them as DNA
                only = [(r.chain, r.resseq, r.resseq) for r in s.residues() if r not in odd
                        and not any(o is not r and (o.chain, o.resseq) == (r.chain, r.resseq) for o in odd)]
                report.add("notes", f"{len(odd)} RNA residue(s) without O2' keep their names (the {o['scheme']} "
                                    f"scheme would name them as DNA): {_short([_label(r) for r in odd])}")
            for note in pdbtools.convert_names(s, str(o["scheme"]), only=only, terminals=bool(o["terminals"]),
                                               dna=bool(o["dna"])):
                report.add("renamed" if note.startswith("Renamed") else "notes", note)
        if o["renumber"] == "chain":
            report.extend("renamed", pdbtools.renumber_residues(s, 1, per_chain=True))
        if o["links"] == "polymer":
            drop_metal_links(s, report)
    for note in link_notes:
        report.add("notes" if note.startswith(("Kept", "WARNING")) else "renamed", note)
    if o["records"] != "keep":
        report.extend("renamed", pdbtools.set_records(s, str(o["records"])))
    if o["cryst1"] == "remove":
        remove_cryst1(s, report)
    result_facts = facts(s)
    _refusals(s, o, result_facts, report)
    return Result(pdbtools.write_pdb(s, strip_conect=True), report, result_facts, s)


def _refusals(s, o, result_facts, report: Report) -> None:
    if o["refuse_l"]:
        l_res = [r for r in s.residues() if pdbtools.nucleotide(r, infer=True) and residue_hand(r) == "L"]
        if l_res:
            report.add("refused", f"{len(l_res)} L nucleotide(s) ({pdbtools.ranges_text(l_res)}): the target models "
                                  "D-RNA only (MDATK mirrors a structure only when asked: "
                                  "'mirror' writes the enantiomer of the whole structure)")
    if o["refuse_links"]:
        links = pdbtools.link_records(s)
        if links:
            shown = _short([pdbtools._link_text(r) for r in links], 4)
            report.add("refused", f"{len(links)} LINK record(s) ({shown}): the target takes no LINK records (a D/L "
                                  "chimera's junctions stay as they are)")
    if o["refuse_ch"] and result_facts.get("protonated_c"):
        report.add("refused", f"{result_facts['protonated_c']} N3-protonated cytidine(s) CH: the target has no "
                              "template for C+ (choose 'neutral C' for protonated cytidines)")
    if o["hydrogens"] in ("add", "rebuild"):
        report.add("notes", "hydrogens are added by OpenMM after this (the step's OpenMM pass)")


# --- scan (what a file has: the planner's counts) -------------------------------------------------------

def scan(source) -> Dict[str, object]:
    """Counts of a PDB for the planner: models, residues with alternate locations, waters, ions, ligands,
    modified nucleotides (known to :data:`MODIFIED` or not), nucleotides with missing heavy atoms, hydrogens,
    old atom names, LINK records, CRYST1, hands."""
    text = pdbtools._read_text(source)
    _text, n_models = select_model(text, 1)
    s = pdbtools.read_pdb(text)
    kinds = classify(s)
    out: Dict[str, object] = {"models": n_models}
    out["altloc_residues"] = sum(1 for r in s.residues() if any(a.alt for a in r.atoms))
    for kind, key in (("water", "waters"), ("ion", "ions"), ("ligand", "ligands"), ("virtual", "virtual")):
        out[key] = sum(1 for v in kinds.values() if v == kind)
    out["ligand_names"] = sorted({r.name.strip() for r in s.residues() if kinds[id(r)] == "ligand"})
    out["ion_elements"] = sorted({ion_element(r) for r in s.residues() if kinds[id(r)] == "ion"})
    mods = modified_in_chain(s)
    out["modified"] = sorted({r.name.strip().upper() for r in mods})
    out["modified_unknown"] = sorted({r.name.strip().upper() for r in mods if r.name.strip().upper() not in MODIFIED})
    incomplete = []
    chains_rna = rna_chains(s)
    for seg in s.segments:
        prev = None
        for res in seg:
            nt = sugar_of(res, chains_rna)
            if nt is None or (nt.sugar, nt.base) not in BASE_TEMPLATES:
                prev = None
                continue
            have = {pdbtools.standard_atom_name(res.name, a.name.replace("*", "'")) for a in res.atoms}
            have |= {OLD_ATOM_NAMES.get(a.name.replace("*", "'"), "") for a in res.atoms}
            missing = [n for n in _expected(res, nt, prev is None) if n not in have]
            if missing:
                incomplete.append(f"{res.chain or '_'}:{res.resseq}{res.icode}")
            prev = res
    out["incomplete"] = incomplete
    out["hydrogens"] = sum(1 for r in s.residues() for a in r.atoms if pdbtools.is_hydrogen(a, r.name))
    out["old_names"] = sum(1 for r in s.residues() for a in r.atoms
                           if a.name.replace("*", "'") in OLD_ATOM_NAMES or "*" in a.name)
    out["links"] = len(pdbtools.link_records(s))
    out["cryst1"] = any(ln.startswith("CRYST1") for ln in s.header)
    out["protonated_c"] = sum(1 for r in s.residues() if r.name.strip().upper() == pdbtools.PROTONATED_C)
    hands = {"D": 0, "L": 0, "?": 0}
    for res in s.residues():
        if pdbtools.nucleotide(res, infer=True) is not None:
            hands[residue_hand(res) or "?"] += 1
    out["hands"] = hands
    return out


# --- after OpenMM: the hydrogens of the target -------------------------------------------------------------

def finish(before_path: str, hydrogens_path: str, out_path: str) -> List[str]:
    """After OpenMM added the hydrogens (``hydrogens_path``, written from ``before_path``): the header records
    OpenMM does not write (CRYST1, SCALEn, ORIGXn, REMARKs) back; every residue must have kept its heavy atoms
    and its hand (raises PDBError otherwise).  Writes ``out_path``; returns the notes."""
    before = pdbtools.read_pdb(before_path)
    after = pdbtools.read_pdb(hydrogens_path)
    res_b, res_a = list(before.residues()), list(after.residues())
    if len(res_b) != len(res_a):
        raise pdbtools.PDBError(f"OpenMM wrote {len(res_a)} residues, the file had {len(res_b)}")
    changed = []
    for rb, ra in zip(res_b, res_a):
        hb = {a.name for a in rb.atoms if not pdbtools.is_hydrogen(a, rb.name)}
        ha = {a.name for a in ra.atoms if not pdbtools.is_hydrogen(a, ra.name)}
        if hb != ha:
            raise pdbtools.PDBError(f"{_label(rb)}: the heavy atoms changed when the hydrogens were added")
        if pdbtools.nucleotide(rb, infer=True) is not None and residue_hand(rb) != residue_hand(ra):
            changed.append(_label(rb))
    if changed:
        raise pdbtools.PDBError(f"the sugar hand changed when the hydrogens were added: {_short(changed)}")
    keep = [ln for ln in before.header if ln.startswith(("CRYST1", "SCALE", "ORIGX", "REMARK", "HEADER", "TITLE",
                                                         "COMPND", "SOURCE", "EXPDTA", "AUTHOR", "SEQRES"))]
    links = [ln for ln in after.header + after.trailer if pdbtools._is_link(ln)]
    after.header = keep + links
    after.trailer = [ln for ln in after.trailer if not pdbtools._is_link(ln)]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(pdbtools.write_pdb(after, strip_conect=True))
    n_h = sum(1 for r in res_a for a in r.atoms if pdbtools.is_hydrogen(a, r.name))
    return [f"{n_h} hydrogen atoms in {out_path}; every residue kept its heavy atoms and hand"]


# --- command line (the step's helper) ------------------------------------------------------------------------

def _write_report(path: str, title: str, report: Report, extra: Sequence[str] = ()) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(report.text(title))
        for line in extra:
            fh.write(line + "\n")


def hygiene_main(argv: Sequence[str], settings: Optional[Dict[str, object]] = None) -> int:
    """``IN.pdb OUT.pdb REPORT.txt`` (the operations: ``settings``), ``--finish BEFORE.pdb H.pdb OUT.pdb
    REPORT.txt`` (after OpenMM's hydrogens) or ``--scan IN.pdb`` (counts as JSON)."""
    argv = list(argv)
    settings = dict(settings or {})
    if argv and argv[0] == "--scan" and len(argv) == 2:
        print(json.dumps(scan(argv[1]), indent=2))
        return 0
    if argv and argv[0] == "--finish" and len(argv) == 5:
        try:
            notes = finish(argv[1], argv[2], argv[3])
        except (OSError, pdbtools.PDBError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
        with open(argv[4], "a", encoding="utf-8") as fh:
            fh.write("\nAdded by OpenMM:\n" + "".join(f"  - {n}\n" for n in notes))
        for note in notes:
            print(f"{HYGIENE_TAG}: {note}")
        print(HYGIENE_FINISHED)
        return 0
    if len(argv) != 3 or argv[0].startswith("-"):
        print("usage: python3 THIS_SCRIPT IN.pdb OUT.pdb REPORT.txt | --finish BEFORE.pdb H.pdb OUT.pdb REPORT.txt "
              "| --scan IN.pdb", file=sys.stderr)
        return 2
    source, target, report_path = argv
    title = f"PDB hygiene of {source} for {settings.get('target', DEFAULTS['target'])}"
    slot = pdbtools.empty_slot(source) if os.path.isfile(source) else ""
    if slot:  # a model check's unfilled slot: passed on as it is, for the steps after to skip or stop on
        with open(source, encoding="utf-8") as fh:
            text = fh.read()
        with open(target, "w", encoding="utf-8") as fh:
            fh.write(text)
        with open(report_path, "w", encoding="utf-8") as fh:
            fh.write(f"{title}\n\nAn empty slot of a model check ({slot}): passed on as it is.\n")
        print(f"{HYGIENE_TAG}: {source} is an empty slot ({slot}): passed on as it is")
        print(HYGIENE_FINISHED)
        return 0
    try:
        result = prepare(source, settings)
    except (OSError, pdbtools.PDBError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    stop = bool(result.refusals) and settings.get("on_refusal", DEFAULTS["on_refusal"]) == "stop"
    tail = [f"\nResult: {json.dumps(result.facts, sort_keys=True)}"]
    if stop:
        tail.append(f"\nSTOPPED: {len(result.refusals)} refusal(s); nothing written to {target}")
    _write_report(report_path, title, result.report, tail)
    sys.stdout.write(result.report.text(title))
    if stop:
        for line in result.refusals:
            print(f"ERROR: refused: {line}", file=sys.stderr)
        return 1
    tmp = target + ".part"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(result.text)
    os.replace(tmp, target)
    print(f"{HYGIENE_TAG}: wrote {target}")
    if settings.get("hydrogens") not in ("add", "rebuild"):
        print(HYGIENE_FINISHED)
    return 0
