"""Ion counts from concentrations, for an Amber build: the waters of the solvated box decide them.

tleap cannot compute, so a build that gives Mg2+ or the extra salt as a concentration runs tleap twice.  The
first run solvates the structure exactly as the final one will (the same input up to the solvateoct /
solvatebox line; tleap's solvation has no random element, only addIonsRand has) and saves the box without ions.
This script reads that box's topology, counts its waters, works out

    count = round(concentration [M] x waters / 55.4 M)

(55.4 M: the water molarity OpenMM's Modeller and MDATK's OpenMM step use to count salt, about water at 20 C;
at 25 C it is 55.3 M, a difference far below the rounding to whole ions), and writes the addIonsRand lines that the final tleap input reads with 'source', in the order of a
build by numbers: the neutralising cation, the Mg2+, the extra salt's cation, then Cl- (two per Mg2+ when they
are balanced, one per salt pair).  Counts given as numbers are written as they are.  The ions the input already
holds (single-atom residues of the box) are reported, and, when asked, the Mg2+ among them are counted towards
the Mg2+ concentration.  The report goes to the build's log.  Standard library only (it runs where only
AmberTools' python3 is available).
"""

from __future__ import annotations

import math
import sys
from typing import Dict, List, Tuple

CHARGE_SCALE = 18.2223  # parm7 stores charges in units of e / 18.2223
WATER = {"WAT", "HOH", "TIP3", "SOL"}
WATER_MOLARITY = 55.4  # mol/L


def read_box(path: str) -> Tuple[int, Dict[str, int], float]:
    """(waters, {ion label: count}, net charge in e) of a topology: waters by residue label, ions as the
    single-atom residues."""
    flags: Dict[str, List[str]] = {}
    flag = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                flag = line.split()[1]
                flag = flag if flag in ("RESIDUE_LABEL", "RESIDUE_POINTER", "CHARGE", "POINTERS") else None
                if flag:
                    flags[flag] = []
            elif line.startswith("%"):
                continue
            elif flag:
                flags[flag].append(line.rstrip("\n"))
    for name in ("RESIDUE_LABEL", "RESIDUE_POINTER", "CHARGE", "POINTERS"):
        if name not in flags:
            raise ValueError(f"{path}: not an Amber topology (no %FLAG {name})")
    labels = [line[i:i + 4].strip() for line in flags["RESIDUE_LABEL"] for i in range(0, len(line.rstrip()), 4)]
    labels = [lab for lab in labels if lab]
    natom = int(" ".join(flags["POINTERS"]).split()[0])
    ptr = [int(x) for x in " ".join(flags["RESIDUE_POINTER"]).split()] + [natom + 1]
    waters, ions = 0, {}
    for r, lab in enumerate(labels):
        if lab in WATER:
            waters += 1
        elif ptr[r + 1] - ptr[r] == 1:
            ions[lab] = ions.get(lab, 0) + 1
    charge = sum(float(x) for x in " ".join(flags["CHARGE"]).split()) / CHARGE_SCALE
    return waters, ions, charge


def from_concentration(millimolar: float, waters: int) -> int:
    """round(c x waters / 55.4 M), halves up."""
    return int(math.floor(millimolar / 1000.0 * waters / WATER_MOLARITY + 0.5))


def concentration(count: int, waters: int) -> float:
    """mM of ``count`` ions in ``waters`` waters."""
    return count * WATER_MOLARITY / waters * 1000.0 if waters else 0.0


def ion_lines(waters: int, ions: Dict[str, int], charge: float, s: Dict[str, object]) -> Tuple[List[str], List[str]]:
    """(leap lines, report lines) for the settings ``s``: neutralize, cation, mg_mode ('number' / 'concentration'),
    mg_count, mg_conc (mM), mg_input (count the box's Mg2+ towards the concentration), mg_balance, salt_mode,
    salt_pairs, salt_conc (mM), mg_residue."""
    mg_res = str(s.get("mg_residue", "MG"))
    cation = str(s["cation"])
    report = [f"  waters in the box: {waters} (concentration = count x {WATER_MOLARITY:g} M / waters)"]
    if ions:
        report.append("  ions the input brought: " + ", ".join(f"{n} {lab}" for lab, n in sorted(ions.items()))
                      + " (" + ", ".join(f"{lab} {concentration(n, waters):.1f} mM" for lab, n in sorted(ions.items()))
                      + ")")
    if s["mg_mode"] == "concentration":
        want = from_concentration(float(s["mg_conc"]), waters)
        report.append(f"  Mg2+ {float(s['mg_conc']):g} mM: round({float(s['mg_conc']):g} mM x {waters} / "
                      f"{WATER_MOLARITY:g} M) = {want}")
        have = ions.get(mg_res, 0)
        mg = max(0, want - have) if s.get("mg_input") else want
        if s.get("mg_input") and have:
            report.append(f"  the input's {have} Mg2+ count towards it: the build adds {mg}")
    else:
        mg = int(s["mg_count"])
        report.append(f"  Mg2+: {mg} as given")
    if s["salt_mode"] == "concentration":
        pairs = from_concentration(float(s["salt_conc"]), waters)
        report.append(f"  extra salt {float(s['salt_conc']):g} mM: round({float(s['salt_conc']):g} mM x {waters} / "
                      f"{WATER_MOLARITY:g} M) = {pairs} {cation} / Cl- pairs")
    else:
        pairs = int(s["salt_pairs"])
        if pairs:
            report.append(f"  extra salt: {pairs} {cation} / Cl- pairs as given")
    n_cl = (2 * mg if s["mg_balance"] else 0) + pairs
    leap: List[str] = []
    counter = 0
    if s["neutralize"]:
        leap.append(f"addIonsRand mol {cation} 0")
        counter = max(0, int(round(-charge)))
        report.append(f"  net charge before the ions {charge:+.3f} e: about {counter} {cation} to neutralise it "
                      "(tleap counts them)")
    if mg:
        leap.append(f"addIonsRand mol {mg_res} {mg}")
    if pairs:
        leap.append(f"addIonsRand mol {cation} {pairs}")
    if n_cl:
        leap.append(f"addIonsRand mol Cl- {n_cl}")
    added = {mg_res: mg + ions.get(mg_res, 0), cation: counter + pairs + ions.get(cation, 0),
             "Cl-": n_cl + ions.get("Cl-", 0)}
    report.append("  the box will hold " + ", ".join(
        f"{n} {lab} ({concentration(n, waters):.1f} mM)" for lab, n in added.items() if n)
        + (" with the input's ions" if ions else ""))
    return leap, report


def main(argv: List[str]) -> int:
    if len(argv) != 2 or argv[0] in ("-h", "--help"):
        print("usage: python3 THIS_SCRIPT SOLVATED_BOX.parm7 IONS.leap", file=sys.stderr)
        return 2
    try:
        waters, ions, charge = read_box(argv[0])
    except (OSError, ValueError, IndexError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    if not waters:
        print(f"ERROR: {argv[0]} has no waters: cannot count ions by concentration", file=sys.stderr)
        return 1
    leap, report = ion_lines(waters, ions, charge, SETTINGS)
    with open(argv[1], "w", encoding="utf-8") as fh:
        fh.write(f"# ions for the box of {argv[0]}, counted by {sys.argv[0]}\n")
        fh.write(f"# box: {waters} waters, {sum(ions.values())} ions\n")
        fh.write("\n".join(leap) + "\n")
    print(f"ion counts from the solvated box {argv[0]}")
    print("\n".join(report))
    print(f"  wrote {argv[1]}: " + ("; ".join(leap) if leap else "no ions"))
    return 0


# defaults when imported (the generated script sets its own)
SETTINGS: Dict[str, object] = {"neutralize": True, "cation": "Na+", "mg_mode": "number", "mg_count": 0,
                               "mg_conc": 0.0, "mg_input": False, "mg_balance": True, "salt_mode": "number",
                               "salt_pairs": 0, "salt_conc": 0.0, "mg_residue": "MG"}
