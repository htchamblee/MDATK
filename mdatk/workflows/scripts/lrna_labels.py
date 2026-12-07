"""L names for the L residues of an Amber topology whose residue labels are D names.

tleap labels every residue with the residue name stored in the unit it built it from.  MDATK's generated L-RNA
and L-DNA libraries store L names (LA, LG5 ..., LDA ...), but other L-RNA libraries store the D names (G5, C,
A ... C3) in their L units: the parameters are L (atom types LD / LH / LE ...), the labels say D, and every step
after the build that reads the hand from the label (NAMD MDFF's chirality restraints, the fitted model it writes,
MDATK's analyses) takes those residues for D.  The Amber build runs this after tleap and ParmEd: it reads the
PDB tleap read (whose L residues MDATK's naming step named LA LC LG LU, LA5 / LA3 ..., L-DNA LDA ...), matches its
residues to the topology's in order (tleap keeps the order of the PDB; waters and ions come after), and gives
each L residue the topology labels with a D name (or with another library's L name, A0 / G05 ...) MDATK's L
name: L + base + the terminal suffix of the label (G5 -> LG5, C -> LC, C3 -> LC3), LD + base for L-DNA (the three
characters of MDATK's L-DNA library at every position).  It rewrites the label fields of %FLAG RESIDUE_LABEL in
place and nothing else: atoms, types, charges and parameters stay byte for byte (checked before the file is
replaced).

ParmEd cannot do this: its 'change' action takes CHARGE, MASS, RADII, SCREEN, ATOM_NAME, AMBER_ATOM_TYPE /
ATOM_TYPE, ATOM_TYPE_INDEX, ATOMIC_NUMBER and TREE_CHAIN_CLASSIFICATION only (parmed/tools/actions.py, class
change, ParmEd 4.3.1) and no action renames residues.

The run stops (exit status 1, the topology untouched) when the residues do not match: fewer topology residues
than PDB residues, or a nucleotide whose base differs between the PDB and the topology.  Standard library only
(it runs where only AmberTools' python3 is available).
"""

from __future__ import annotations

import os
import re
import sys
from typing import Dict, List, Optional, Tuple

L_RNA = re.compile(r"^L([ACGU])([35N]?)$")  # MDATK's L-RNA names
L_DNA = re.compile(r"^LD([ACGT])([35N]?)$")  # MDATK's L-DNA names
CCD_L = re.compile(r"^0([ACGU])$")  # the wwPDB CCD's L-RNA codes (0A 0C 0G 0U)
D_LABEL = re.compile(r"^([RD]?)([ACGTU])([53N]?)$")  # Amber's D names: A, G5, C3, AN, RA, DA5 ...
OTHER_L_LABEL = re.compile(r"^([ACGU])0([53N]?)$")  # older L-RNA libraries' units: A0, G05, C03 ...
SUGAR = ("C1'", "C4'", "O4'")
SOLVENT = {"WAT", "HOH", "TIP3", "SOL"}


def read_parm7(path: str) -> Tuple[List[str], Dict[str, Tuple[int, int]]]:
    """The topology's lines and, per %FLAG, the (first, last + 1) line numbers of its data."""
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        lines = fh.read().split("\n")
    spans: Dict[str, Tuple[int, int]] = {}
    flag, start = None, 0
    for k, line in enumerate(lines + ["%FLAG END"]):
        if line.startswith("%FLAG"):
            if flag:
                spans[flag] = (start, k)
            flag, start = line.split()[1], k + 1
        elif line.startswith(("%FORMAT", "%COMMENT")) and start == k:
            start = k + 1
    return lines, spans


def _items(lines: List[str], span: Tuple[int, int], width: int) -> List[str]:
    out: List[str] = []
    for line in lines[span[0]:span[1]]:
        if line.startswith("%"):
            continue
        out += [line[i:i + width] for i in range(0, len(line.rstrip()), width)]
    return out


def topology_residues(lines, spans) -> List[Tuple[str, List[str]]]:
    """[(label, atom names)] of the topology's residues."""
    for flag in ("RESIDUE_LABEL", "RESIDUE_POINTER", "ATOM_NAME"):
        if flag not in spans:
            raise ValueError(f"not an Amber topology (no %FLAG {flag})")
    labels = [x.strip() for x in _items(lines, spans["RESIDUE_LABEL"], 4)]
    names = [x.strip() for x in _items(lines, spans["ATOM_NAME"], 4)]
    ptr = [int(x) for x in " ".join(lines[spans["RESIDUE_POINTER"][0]:spans["RESIDUE_POINTER"][1]]).split()]
    ptr.append(len(names) + 1)
    if len(ptr) != len(labels) + 1:
        raise ValueError(f"{len(labels)} residue labels but {len(ptr) - 1} residue pointers")
    return [(lab, names[ptr[r] - 1:ptr[r + 1] - 1]) for r, lab in enumerate(labels)]


def pdb_residues(path: str) -> List[Tuple[str, str]]:
    """[(residue name, 'chain:number')] of a PDB as tleap reads it: a new residue where name, chain or number
    change, or after TER (tleap reads three characters of the name)."""
    out: List[Tuple[str, str]] = []
    last = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(("TER", "END")):
                last = None
            elif line.startswith(("ATOM  ", "HETATM")):
                key = (line[17:21], line[21], line[22:27])
                if key != last:
                    out.append((line[17:20].strip(), f"{line[21].strip() or '_'}:{line[22:27].strip()}"))
                last = key
    return out


def is_l_name(name: str) -> bool:
    return bool(L_RNA.match(name) or L_DNA.match(name) or CCD_L.match(name))


def l_target(pdb_name: str, label: str) -> Tuple[Optional[str], str]:
    """MDATK's L name for a residue the PDB names ``pdb_name`` (an L name) and the topology labels ``label``:
    (name, ''), (None, '') for a label that is an L name already, (None, note) for a label that is no nucleotide
    name MDATK reads (left as it is).  Raises ValueError when the bases differ."""
    rna = L_RNA.match(pdb_name) or CCD_L.match(pdb_name)
    dna = L_DNA.match(pdb_name)
    base = (rna or dna).group(1)
    if is_l_name(label):
        return None, ""
    d = D_LABEL.match(label)
    other = OTHER_L_LABEL.match(label)
    if not (d or other):
        return None, f"label {label} is no nucleotide name MDATK reads"
    lab_base, suffix = (d.group(2), d.group(3)) if d else (other.group(1), other.group(2))
    if lab_base.replace("T", "U") != base.replace("T", "U"):
        raise ValueError(f"the PDB has {pdb_name}, the topology {label}")
    return ("LD" + base if dna else "L" + base + suffix), ""


def relabel(parm7: str, pdb: str, out: str = "") -> List[Tuple[int, str, str]]:
    """Gives the L residues of ``pdb`` their L names in the topology ``parm7`` (written to ``out``, default: in
    place); returns [(residue number, old label, new label)].  Raises ValueError when the residues do not match."""
    lines, spans = read_parm7(parm7)
    residues = topology_residues(lines, spans)
    read = pdb_residues(pdb)
    if len(read) > len(residues):
        raise ValueError(f"{pdb} has {len(read)} residues, the topology {len(residues)}: not the PDB tleap read")
    changes: List[Tuple[int, str, str]] = []
    for r, ((name, where), (label, atoms)) in enumerate(zip(read, residues)):
        pdb_d = D_LABEL.match(name)
        top_d = D_LABEL.match(label)
        if pdb_d and top_d and pdb_d.group(2).replace("T", "U") != top_d.group(2).replace("T", "U"):
            raise ValueError(f"residue {r + 1}: the PDB has {name} ({where}), the topology {label}: the residues do "
                             "not match")
        if not is_l_name(name):
            continue
        try:
            new, why = l_target(name, label)
        except ValueError as exc:
            raise ValueError(f"residue {r + 1} ({where}): {exc}: the residues do not match") from None
        if why:
            print(f"  residue {r + 1} ({where}, {name} in the PDB): {why}; left as it is")
            continue
        if new is None:
            continue
        if not all(a in atoms for a in SUGAR):
            raise ValueError(f"residue {r + 1} ({label}) has no sugar atoms ({', '.join(SUGAR)}): the residues do "
                             "not match")
        changes.append((r + 1, label, new))
    if not changes:
        return changes
    first, end = spans["RESIDUE_LABEL"]
    new_lines = list(lines)
    for number, _old, new in changes:  # each label is a 4-character field, 20 to a line
        k = first + (number - 1) // 20
        col = 4 * ((number - 1) % 20)
        line = new_lines[k].ljust(col + 4)
        new_lines[k] = line[:col] + f"{new:<4s}" + line[col + 4:]
    touched = {first + (n - 1) // 20 for n, _o, _new in changes}
    if any(a != b for k, (a, b) in enumerate(zip(lines, new_lines)) if k not in touched) or len(lines) != len(new_lines):
        raise ValueError("internal error: a line outside RESIDUE_LABEL would change")
    check = [x.strip() for x in _items(new_lines, (first, end), 4)]
    if [check[n - 1] for n, _o, _new in changes] != [new for _n, _o, new in changes] or \
            len(check) != len(residues):
        raise ValueError("internal error: the new labels did not land in their fields")
    target = out or parm7
    tmp = target + ".mdatk-labels.tmp"
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(new_lines))
    os.replace(tmp, target)
    return changes


def _ranges(numbers: List[int]) -> str:
    out, start, prev = [], None, None
    for n in numbers + [None]:
        if start is not None and (n is None or n != prev + 1):
            out.append(f"{start}" if start == prev else f"{start}-{prev}")
            start = None
        if n is not None and start is None:
            start = n
        prev = n
    return ", ".join(out)


def main(argv: List[str]) -> int:
    if len(argv) != 2 or argv[0] in ("-h", "--help"):
        print("usage: python3 THIS_SCRIPT TOPOLOGY.parm7 PDB_READ_BY_TLEAP.pdb", file=sys.stderr)
        return 2
    print(f"L residue labels of {argv[0]} (the L residues of {argv[1]})")
    try:
        changes = relabel(argv[0], argv[1])
    except (OSError, ValueError, IndexError) as exc:
        print(f"ERROR: {exc}; the topology was not changed", file=sys.stderr)
        return 1
    if not changes:
        print("  no L residue carries a D label: nothing to change")
        return 0
    shown = ", ".join(f"{n} {old}->{new}" for n, old, new in changes[:12])
    more = f" and {len(changes) - 12} more" if len(changes) > 12 else ""
    print(f"  relabelled {len(changes)} L residue(s) (residues {_ranges([n for n, _o, _new in changes])}): "
          f"{shown}{more}")
    print("  only %FLAG RESIDUE_LABEL changed; atoms, atom types, charges and parameters are as tleap / ParmEd "
          "wrote them")
    return 0
