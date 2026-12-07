"""Checks of a finished Amber topology: net charge, the Mg2+ ions and their pair terms.

tleap and ParmEd finish without errors in several situations that silently spoil a
simulation with Mg2+, so the Amber build runs this on the final .parm7 and stops when
something is wrong:

* the system net charge (a periodic system that is not neutral gets a uniform PME
  background charge; usually a wrong ion count or an uncharged ion unit);
* the charge of every Mg2+ (residue MG) atom (+2);
* microMg / nanoMg: the ion's own Lennard-Jones terms are the published ones (they come
  from a frcmod keyed on an atom type name; if the ion carries another type they never
  apply);
* every residue named as a nucleotide (A, G5, LA, LU3 ...) has a nucleotide's atoms: tleap
  resolves a name the residue libraries do not define to whatever unit has it, and AmberTools'
  atomic_ions.lib defines LA (lanthanum) and LU (lutetium) - an L-RNA library with other unit
  names silently turns L-adenosines and L-uridines into one-atom ions;
* with MDATK's generated L-RNA library: as many residues carry the L atom types (LD ...) as the PDB
  read by tleap has L residues - a D unit loaded for an L residue (e.g. names lost between two
  tleap passes) has none;
* microMg / nanoMg: every solute atom type with Lennard-Jones terms has an explicit Mg2+
  pair term. With these models the ion's own LJ is a fitted effective potential that only
  reproduces Mg2+-water by the combination rule; a solute type without a pair term (e.g. a
  new oxygen type from an L-RNA library) binds Mg2+ several times too strongly.

Reported, not failures: the ions of the box (single-atom residues, by label) with the concentrations
they give against the waters (count x 55.4 M / waters; 55.4 M is the water molarity OpenMM's Modeller
uses, about water at 20 C, as the build uses when it counts ions by concentration); with the build's coordinates (COORDINATES), every
nucleotide whose residue label tells another hand than its sugar geometry (an L-RNA library that
writes D names into its units: later steps read the hand from the label); with the ion lines of a
build by concentration (IONS_LEAP), the Mg2+ count they asked for and whether the waters left and the
ions added account for the waters counted in the box.

The pair check reads the stored A/B coefficients, so it also catches a missing or misspelt
changeLJPair line, a mask that matched nothing and a later addLJType that reset a pair.
Standard library only (it runs where only AmberTools' python3 is available).
Based on the checker in the Mg bug report for MDATK 0.0.4.1.
"""

from __future__ import annotations

import math
import re
import sys
from typing import Dict, List, Optional, Sequence, Tuple

CHARGE_SCALE = 18.2223  # parm7 stores charges in units of e / 18.2223
# solvent = water residues (by residue name) and monatomic ions (any single-atom residue). Classified
# by residue, never by atom type name: NA is Amber's aromatic ring nitrogen (G N1, U N3), sodium is Na+
WATER = {"WAT", "HOH", "TIP3", "SOL"}
NUCLEOTIDE = re.compile(r"[RLD0]?[ACGU][53N]?|CH")  # residue names of RNA nucleotides, D and L (CH: C+)
MIN_NUCLEOTIDE_ATOMS = 10
WANTED = {"POINTERS", "AMBER_ATOM_TYPE", "ATOM_TYPE_INDEX", "NONBONDED_PARM_INDEX",
          "LENNARD_JONES_ACOEF", "LENNARD_JONES_BCOEF", "CHARGE", "RESIDUE_LABEL", "RESIDUE_POINTER"}
OPTIONAL = {"ATOM_NAME", "BOX_DIMENSIONS"}  # read when present (the hand check needs the atom names)
WATER_MOLARITY = 55.4  # mol/L, OpenMM Modeller's figure (about water at 20 C), as the build counts ions by concentration
ION_LABELS = {"MG": "Mg2+", "Na+": "Na+", "K+": "K+", "Cl-": "Cl-"}
# nucleotide labels and the hand they tell (MDATK's rule, as the NAMD MDFF helper reads them): L, 0 (the CCD's
# L names) and LD (L-DNA) are L, every other one D
LABEL_HAND = re.compile(r"^(LD|[RL0D]?)([ACGTU])([53N]?)$")
# sugar chirality: (centre, (a, b, c), sign of the chiral volume in an L sugar); N is the base atom on C1'
L_CHIRAL_SIGNS = (("C4'", ("O4'", "C3'", "C5'"), 1.0), ("C3'", ("O3'", "C4'", "C2'"), -1.0),
                  ("C1'", ("O4'", "N", "C2'"), 1.0))
MIN_CHIRAL_VOLUME = 0.5  # A^3: smaller volumes tell no hand


def read_parm7(path: str) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = {}
    flag = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                flag = line.split()[1]
                if flag in WANTED or flag in OPTIONAL:
                    out[flag] = []
                else:
                    flag = None
            elif line.startswith("%"):
                continue
            elif flag:
                out[flag].append(line.rstrip("\n"))
    missing = WANTED - set(out)
    if missing:
        raise ValueError(f"{path}: not an Amber topology (missing {', '.join(sorted(missing))})")
    return out


def _ints(lines: List[str]) -> List[int]:
    return [int(x) for x in " ".join(lines).split()]


def _floats(lines: List[str]) -> List[float]:
    return [float(x) for x in " ".join(lines).split()]


def _names(lines: List[str]) -> List[str]:
    """20a4 fields (type and residue names may contain '*' or '+')."""
    out: List[str] = []
    for line in lines:
        out += [line[i:i + 4].strip() for i in range(0, len(line.rstrip()), 4)]
    return [n for n in out if n]


def _lj(a: float, b: float) -> Tuple[Optional[float], Optional[float]]:
    """A/B coefficients -> (Rmin_ij, epsilon_ij); (None, None) for a zero pair."""
    if a <= 0.0 or b <= 0.0:
        return None, None
    return (2.0 * a / b) ** (1.0 / 6.0), b * b / (4.0 * a)


class Topology:
    def __init__(self, path: str):
        p = read_parm7(path)
        self.ntypes = _ints(p["POINTERS"])[1]
        self.atype = _names(p["AMBER_ATOM_TYPE"])
        self.tindex = _ints(p["ATOM_TYPE_INDEX"])
        self.ico = _ints(p["NONBONDED_PARM_INDEX"])
        self.acoef = _floats(p["LENNARD_JONES_ACOEF"])
        self.bcoef = _floats(p["LENNARD_JONES_BCOEF"])
        self.charge = [q / CHARGE_SCALE for q in _floats(p["CHARGE"])]
        labels = _names(p["RESIDUE_LABEL"])
        self.atom_names = _names(p["ATOM_NAME"]) if "ATOM_NAME" in p else []
        self.box = _floats(p["BOX_DIMENSIONS"]) if p.get("BOX_DIMENSIONS") else []
        ptr = _ints(p["RESIDUE_POINTER"]) + [len(self.atype) + 1]
        self.resname = [""] * len(self.atype)
        self.solvent = [False] * len(self.atype)
        self.residues = [(lab, ptr[r + 1] - ptr[r]) for r, lab in enumerate(labels)]
        for r, lab in enumerate(labels):
            first, last = ptr[r] - 1, ptr[r + 1] - 1
            for i in range(first, last):
                self.resname[i] = lab
                self.solvent[i] = lab in WATER or last - first == 1

    def pair(self, i: int, j: int) -> Tuple[Optional[float], Optional[float]]:
        k = self.ico[self.ntypes * (i - 1) + (j - 1)]
        return _lj(self.acoef[k - 1], self.bcoef[k - 1]) if k > 0 else (None, None)


def l_residues_in_pdb(path: str) -> int:
    """L nucleotides (LA LC LG LU and terminal forms) in a PDB."""
    count, last = 0, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:  # a new residue where name / chain / number change, or after TER, as tleap reads it
            if line.startswith(("TER", "END")):
                last = None
            elif line.startswith(("ATOM  ", "HETATM")):
                key = (line[17:21], line[21], line[22:27])
                if key != last and re.fullmatch(r"L[ACGU][35N]?", line[17:21].strip()):
                    count += 1
                last = key
    return count


def read_rst7(path: str, natom: int) -> List[Tuple[float, float, float]]:
    """The coordinates of an ASCII restart (title, atom count, 6F12.7)."""
    values: List[float] = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        n = int(fh.readline().split()[0])
        if n != natom:
            raise ValueError(f"{path} has {n} atoms, the topology {natom}")
        for line in fh:
            line = line.rstrip("\n")
            values += [float(line[k:k + 12]) for k in range(0, len(line), 12) if line[k:k + 12].strip()]
            if len(values) >= 3 * natom:
                break
    if len(values) < 3 * natom:
        raise ValueError(f"{path}: fewer coordinates than atoms")
    return [(values[3 * i], values[3 * i + 1], values[3 * i + 2]) for i in range(natom)]


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _volume(centre, a, b, c) -> float:
    u, v, w = _sub(a, centre), _sub(b, centre), _sub(c, centre)
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def sugar_hand(coords: Dict[str, Tuple[float, float, float]]) -> Optional[str]:
    """'D' / 'L' from the chiral volumes at C4', C3' and C1' (None: centres missing, flat or contradicting), as
    the NAMD MDFF helper measures them."""
    c1 = coords.get("C1'")
    glyco = next((n for n in ("N9", "N1", "C5") if c1 is not None and n in coords
                  and sum(d * d for d in _sub(coords[n], c1)) < 1.7 * 1.7), None)
    votes = {"D": 0, "L": 0, "flat": 0}
    for centre, partners, l_sign in L_CHIRAL_SIGNS:
        names = [glyco if p == "N" else p for p in partners]
        if centre not in coords or any(n is None or n not in coords for n in names):
            continue
        v = _volume(coords[centre], *(coords[n] for n in names))
        if abs(v) < MIN_CHIRAL_VOLUME:
            votes["flat"] += 1
        else:
            votes["L" if v * l_sign > 0 else "D"] += 1
    if votes["flat"] or (votes["L"] and votes["D"]) or not (votes["L"] or votes["D"]):
        return None
    return "L" if votes["L"] else "D"


def label_hand(label: str) -> Optional[str]:
    """'D' / 'L' from a nucleotide residue label (None: not a nucleotide name MDATK reads)."""
    if label.upper() == "CH":
        return "D"
    m = LABEL_HAND.match(label.upper())
    return None if not m else ("L" if m.group(1) in ("L", "0", "LD") else "D")


def hand_report(top: "Topology", xyz) -> List[str]:
    """Nucleotides whose label tells another hand than their sugar geometry; prints a summary."""
    out: List[str] = []
    first, checked = 0, 0
    for r, (lab, size) in enumerate(top.residues):
        atoms = range(first, first + size)
        first += size
        named = label_hand(lab)
        if named is None or not size or top.solvent[atoms[0]]:
            continue
        geo = sugar_hand({top.atom_names[i]: xyz[i] for i in atoms})
        if geo is None:
            continue
        checked += 1
        if geo != named:
            out.append(f"residue {r + 1} ({lab}) is labelled {named} but its sugar has {geo} geometry")
    print(f"  {checked} nucleotide(s) with a clear sugar hand: "
          + (f"{len(out)} labelled with the other hand" if out else "every label tells the hand of the geometry"))
    return out


def ion_report(top: "Topology") -> Dict[str, int]:
    """{label: count} of the single-atom residues (ions); prints them with the concentrations they give."""
    counts: Dict[str, int] = {}
    waters = 0
    for lab, size in top.residues:
        if lab in WATER:
            waters += 1
        elif size == 1:
            counts[lab] = counts.get(lab, 0) + 1
    if waters:
        print(f"  {waters} waters" + (f"; ions, with the concentration they give (count x {WATER_MOLARITY:g} M / "
                                      "waters):" if counts else "; no ions"))
    elif counts:
        print("  ions (no waters):")
    for lab, n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])):
        conc = f", {n * WATER_MOLARITY / waters * 1000.0:.1f} mM" if waters else ""
        print(f"    {ION_LABELS.get(lab, lab)}: {n} ({lab}{conc})")
    return counts


def ion_lines(path: str) -> Dict[str, object]:
    """What the ion lines of a build by concentration say: {'mg': the Mg2+ ions they add, 'waters': the waters
    of the box they were counted in (None: not recorded), 'ions': the ions that box held}."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    m = re.search(r"^addIonsRand\s+\S+\s+MG\s+(\d+)", text, re.MULTILINE)
    out: Dict[str, object] = {"mg": int(m.group(1)) if m else 0, "waters": None, "ions": 0}
    m = re.search(r"^# box: (\d+) waters, (\d+) ions", text, re.MULTILINE)
    if m:
        out["waters"], out["ions"] = int(m.group(1)), int(m.group(2))
    return out


def check(path: str, mg_res: str = "MG", neutral: bool = True, mg_count: int = 0,
          ion_lj: Optional[Tuple[float, float]] = None, pairs: bool = False, model: str = "",
          pair_refs: Optional[Dict[str, List[float]]] = None, l_types: Sequence[str] = (),
          expected_l: Optional[int] = None, coordinates: str = "", ions_leap: str = "") -> List[str]:
    """Problems found in the topology ([] = all good); prints a report."""
    top = Topology(path)
    problems: List[str] = []
    net = sum(top.charge)
    print(f"topology check of {path}")
    print(f"  net charge {net:+.4f} e")
    ions = ion_report(top)
    if ions_leap:  # a build by concentration: the Mg2+ count is the one the script computed
        counted = ion_lines(ions_leap)
        mg_count = int(counted["mg"] or 0)
        if counted["waters"] is not None:
            waters = sum(1 for lab, _size in top.residues if lab in WATER)
            added = sum(ions.values()) - int(counted["ions"])
            print(f"  the ions were counted for {counted['waters']} waters; the build added {added} ions and "
                  f"{waters} waters remain" + ("" if waters + added == counted["waters"] else
                                               " (they do not add up: see the tleap logs)"))
    if coordinates and top.atom_names:
        try:
            xyz = read_rst7(coordinates, len(top.atype))
        except (OSError, ValueError, IndexError) as exc:
            print(f"  note: the residue hands are not checked: {exc}")
        else:
            wrong = hand_report(top, xyz)
            for msg in wrong:
                print(f"  WARNING: {msg}")
            if wrong:
                print("  (later steps read the hand from the label: 'L names in the topology' gives L residues "
                      "MDATK's L names; NAMD MDFF can be told the L residues instead)")
    if neutral and abs(net) > 0.02:
        problems.append(f"the system is not neutral (net charge {net:+.4f} e): PME would add a uniform "
                        "background charge; check the ion counts and the charge of the ion units")
    # note (not a failure): Lennard-Jones types shared by solute and solvent (water, ion) atoms, e.g. HO
    # with TIP3P HW (both zero): a changeLJPair @%HO line (NBfix19) then also changes the water hydrogens
    by_type: Dict[int, Dict[str, int]] = {}
    solvent_types = {ti for ti, sv in zip(top.tindex, top.solvent) if sv}
    solute_types = {ti for ti, sv in zip(top.tindex, top.solvent) if not sv}
    for ti, name in zip(top.tindex, top.atype):
        if ti in solvent_types and ti in solute_types:
            by_type.setdefault(ti, {}).setdefault(name, 0)
            by_type[ti][name] += 1
    for ti, names in sorted(by_type.items()):
        if names:
            print(f"  note: Lennard-Jones type {ti} is shared by solute and solvent atoms: "
                  + ", ".join(f"{n} ({c})" for n, c in sorted(names.items()))
                  + "; pair terms set for one apply to all (ParmEd addLJType separates them)")
    short = [(r + 1, lab, size) for r, (lab, size) in enumerate(top.residues)
             if NUCLEOTIDE.fullmatch(lab) and size < MIN_NUCLEOTIDE_ATOMS]
    if short:
        r, lab, size = short[0]
        problems.append(f"{len(short)} residue(s) named as nucleotides have fewer than {MIN_NUCLEOTIDE_ATOMS} atoms, "
                        f"e.g. residue {r} {lab} with {size}: tleap matched the name to another unit (AmberTools' "
                        "atomic_ions.lib defines LA = lanthanum and LU = lutetium). The L-RNA library does not "
                        "define the names MDATK writes (LA LC LG LU, LA5 LA3 ...): map them onto its units "
                        "with addPdbResMap ('Leap commands before loadpdb') and rebuild")
    else:
        print(f"  every residue named as a nucleotide has at least {MIN_NUCLEOTIDE_ATOMS} atoms")
    if l_types and expected_l is not None:
        found, first = 0, 0
        for lab, size in top.residues:
            if any(top.atype[i] in l_types for i in range(first, first + size)):
                found += 1
            first += size
        print(f"  {found} residues with L-RNA atom types ({', '.join(l_types)}); the PDB has {expected_l} L residues")
        if found != expected_l:
            problems.append(f"the PDB read by tleap has {expected_l} L residues but {found} residues of the topology "
                            f"carry the L-RNA atom types ({', '.join(l_types)}): tleap loaded D units for L residues "
                            "(residue names lost on the way, e.g. after ambpdb) - the L strand would be simulated as D")
    mg = [i for i, r in enumerate(top.resname) if r == mg_res]
    print(f"  {len(mg)} {mg_res} atom(s)")
    if mg_count and len(mg) < mg_count:  # more is fine: the input structure may bring its own
        problems.append(f"{mg_count} Mg2+ ions were requested, the topology has {len(mg)} {mg_res} atoms")
    wrong_q = sorted({round(top.charge[i], 4) for i in mg if abs(top.charge[i] - 2.0) > 0.01})
    if wrong_q:
        problems.append(f"{mg_res} atoms with charge {', '.join(f'{q:+.4f}' for q in wrong_q)} e instead of "
                        "+2: the ion unit tleap added is not Mg2+ (check which library defines the unit "
                        f"{mg_res})")
    for t in sorted({top.tindex[i] for i in mg}):
        names = sorted({top.atype[i] for i in mg if top.tindex[i] == t})
        rmin, eps = top.pair(t, t)
        if rmin is None:
            problems.append(f"Mg2+ (type {'/'.join(names)}) has no Lennard-Jones terms")
            continue
        print(f"  Mg2+ type {'/'.join(names)}: Rmin/2 {rmin / 2:.4f} A, epsilon {eps:.4f} kcal/mol")
        if ion_lj and (abs(rmin / 2 - ion_lj[0]) > 5e-4 or abs(eps - ion_lj[1]) > 1e-4 * max(1.0, ion_lj[1])):
            problems.append(f"Mg2+ (type {'/'.join(names)}) has Rmin/2 {rmin / 2:.4f} A, epsilon {eps:.4f} "
                            f"kcal/mol, not the {model} values {ion_lj[0]:.4f} A / {ion_lj[1]:.4f} kcal/mol: "
                            "the ion parameter file did not apply to the ion's atom type")
        if not pairs:
            continue
        solute: Dict[int, Dict[str, int]] = {}
        for i, (ti, name) in enumerate(zip(top.tindex, top.atype)):
            if not top.solvent[i]:
                solute.setdefault(ti, {}).setdefault(name, 0)
                solute[ti][name] += 1
        bare = []
        for ti in sorted(solute):
            r_tt, e_tt = top.pair(ti, ti)
            if r_tt is None or ti == t:
                continue  # no LJ of its own (HO ...): nothing to override
            r_ij, e_ij = top.pair(t, ti)
            r_lb, e_lb = 0.5 * (rmin + r_tt), math.sqrt(eps * e_tt)
            explicit = r_ij is None or (abs(r_ij - r_lb) > 1e-4 * max(1.0, r_lb)
                                        or abs(e_ij - e_lb) > 1e-4 * max(1.0, e_lb))
            if not explicit:
                bare.append("/".join(f"{n} ({c})" for n, c in sorted(solute[ti].items())))
        # tleap merges atom types with equal Lennard-Jones terms into one LJ type, and changeLJPair acts
        # on LJ types: a mapped type sharing its LJ type with a type meant to get another Mg2+ pair
        # overwrites that type's pair (whichever line comes last wins)
        for ti in sorted(solute):
            wanted = {n: tuple(pair_refs[n]) for n in solute[ti] if pair_refs and n in pair_refs}
            if len(set(wanted.values())) > 1:
                problems.append(f"atom types {', '.join(sorted(wanted))} share one Lennard-Jones type but are "
                                "meant to get different Mg2+ pair terms; only one can apply. Map the "
                                "non-standard type onto the reference with the same Lennard-Jones terms "
                                "(its LJ twin)")
        if bare:
            problems.append(f"solute atom types without an explicit Mg2+ pair term (combination rule only, "
                            f"far too strong with {model}): {', '.join(bare)}. Map each type onto the "
                            "published type it is chemically equivalent to ('Extra Mg2+ pair types', e.g. "
                            "LE:OS) and rebuild")
        else:
            print(f"  every solute atom type with Lennard-Jones terms has an explicit Mg2+ pair term")
    for msg in problems:
        print(f"  PROBLEM: {msg}")
    print("  topology check " + ("FAILED" if problems else "passed"))
    return problems


def main(argv: List[str]) -> int:
    if len(argv) not in (1, 2):
        print("usage: python3 THIS_SCRIPT TOPOLOGY.parm7 [PDB_READ_BY_TLEAP]", file=sys.stderr)
        return 2
    try:
        expected = l_residues_in_pdb(argv[1]) if len(argv) == 2 and L_TYPES else None
        problems = check(argv[0], MG_RESIDUE, NEUTRAL, MG_COUNT, ION_LJ, PAIRS, MODEL, PAIR_REFS, L_TYPES, expected,
                         COORDINATES, IONS_LEAP)
    except (OSError, ValueError, IndexError) as exc:
        print(f"topology check: {exc}", file=sys.stderr)
        return 1
    return 1 if problems else 0


# defaults when imported (the generated script sets its own)
MG_RESIDUE, NEUTRAL, MG_COUNT, ION_LJ, PAIRS, MODEL = "MG", True, 0, None, False, ""
PAIR_REFS: Dict[str, List[float]] = {}
L_TYPES: List[str] = []
COORDINATES = ""  # the build's coordinates of the topology (the hand check); none: not checked
IONS_LEAP = ""  # the ion lines of a build by concentration
