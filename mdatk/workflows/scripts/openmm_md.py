"""OpenMM MD stages on an Amber topology or with AMOEBA - the run helper of MDATK's 'OpenMM · MD stages' step.

OpenMM reads the parm7 of the Amber build itself (``AmberPrmtopFile``): every bonded term (the L-RNA
dihedrals with their own phases, per-dihedral 1-4 scaling), the Lennard-Jones table with its off-diagonal
pairs (NBfix19, 0BPh, microMg / nanoMg: a ``CustomNonbondedForce`` with the A / B table), the 12-6-4 C
coefficients (``LENNARD_JONES_CCOEF``), the masses as written (HMR) and the extra points of four-site
waters (virtual sites).  Nothing is converted.  The machine that runs this script needs Python 3 with
OpenMM (and NumPy, which OpenMM needs); MDATK, ParmEd and MDAnalysis are not used.

With the AMOEBA source (SETTINGS['source'] 'amoeba') the system is OpenMM's amoeba2018.xml on a PDB: the
nucleotides are read under OpenMM's standard names (L residues under the D names, whose parameters describe the
mirror image exactly when no term depends on the hand: checked on the L residues' parameters, ``mirror_problems``)
and written back under their own; the 'setup' command solvates the structure and writes the system PDB every run
reads.  AMOEBA14 water replaces amoeba2018's AMOEBA03 parameters with those of Tinker's water14.prm
(``set_water``).  Runs are flexible (no constraints) at 1 fs, or at 2 fs with OpenMM's MTSLangevinIntegrator.

Either system can be in implicit solvent (SETTINGS['solvent'] 'implicit'): the Amber topology with one of the
generalized Born models of OpenMM's AmberPrmtopFile (HCT, OBC1, OBC2, GBn, GBn2: Amber's igb 1, 2, 5, 7, 8) on a
topology without water and box, AMOEBA with the generalized Kirkwood model of amoeba2018_gk.xml (no solvation).
Trajectories are DCD or XTC (OpenMM 8.1 and later); a run continued from its checkpoint cuts the frames written
after it from either and writes them again.

Commands (the step's scripts call them; SETTINGS below holds every run):

``setup``
    (AMOEBA) the system: the structure checked (templates, hydrogens, CH, D/L chimeras, the L residues' mirror
    symmetry), solvated (water, then in place of waters: divalent ions (Mg2+, Ca2+, Zn2+, Sr2+, Ba2+) with two
    anions each, the counter-ions and the salt of a monovalent cation and anion), the box checked against the
    cutoffs (or, with generalized Kirkwood, no box), the energy of every force logged; writes the system PDB and
    the starting state.
``run TAG``
    runs (or, after an interruption, continues from its checkpoint) the stage run TAG: a minimisation
    (L-BFGS) or MD with a Langevin middle integrator, optionally at constant pressure (Monte Carlo
    barostat), with positional restraints (an Amber mask, a ``CustomExternalForce``) and the helix
    distance restraints of a DISANG file (Amber's flat-bottom potential, a ``CustomBondForce``).  It
    writes the run's log (``.out``, parseable ``MDATK-OpenMM`` lines: platform, device, atoms, time step,
    speed), DCD or XTC frames, a checkpoint, the final OpenMM state (``.xml``) and the final coordinates as an
    Amber restart (``.rst7``, with velocities and box; not for AMOEBA).
``energy`` (Amber topology)
    single-point energies of the input coordinates by force group, and the terms sander prints (BOND,
    ANGLE, DIHED, VDW incl. 1-4, ELECT incl. 1-4; EGB in implicit solvent), without constraints and
    long-range corrections.
``compare SANDER.mdout``
    compares those terms with sander's for the same topology and coordinates (exit status 1 when they
    differ by more than the tolerances).
``drypdb COORDINATES OUT.pdb`` / ``pdb COORDINATES OUT.pdb``
    the coordinates (an rst7 or a state written by a run) as a PDB, without / with the strip mask.
``mask MASK``
    the atoms an Amber mask selects in the topology (a check).
"""

from __future__ import annotations

import json
import math
import os
import re
import struct
import sys
import time

FINISHED = "MDATK-OpenMM: run finished"
TAG = "MDATK-OpenMM"
KCAL = 4.184  # kJ per kcal
WATER_RESIDUES = ("WAT", "HOH", "TP4", "TP5", "T4E")  # residues whose EP / LP atoms OpenMM makes virtual sites
AMBER_VELOCITY = 20.455  # Amber's velocity unit: Angstrom per 1/20.455 ps
SYMBOLS = {1: "H", 3: "Li", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg", 15: "P", 16: "S", 17: "Cl",
           19: "K", 20: "Ca", 25: "Mn", 26: "Fe", 29: "Cu", 30: "Zn", 35: "Br", 37: "Rb", 53: "I", 55: "Cs"}
NUMBERS = {v: k for k, v in SYMBOLS.items()}
NUMBERS.update({"Be": 4, "Sr": 38, "Ba": 56})
# sander's energy terms against OpenMM's: (absolute kcal/mol, relative) allowed differences
TOLERANCES = {"BOND": (0.05, 1e-4), "ANGLE": (0.05, 1e-4), "DIHED": (0.05, 1e-4), "VDW": (0.5, 1e-3),
              "ELECT": (2.0, 2e-3), "EGB": (2.0, 2e-3)}
# the generalized Born models of OpenMM's AmberPrmtopFile: (Amber's igb, the radii set (tleap's PBRadii) the Amber
# manual recommends with it)
GB_MODELS = {"HCT": (1, "mbondi"), "OBC1": (2, "mbondi2"), "OBC2": (5, "mbondi2"), "GBn": (7, "bondi"),
             "GBn2": (8, "mbondi3")}
GB_FORCES = ("GBSAOBCForce", "CustomGBForce")  # the forces OpenMM's AmberPrmtopFile adds for a GB model
# Debye-Hueckel screening as sander computes it from saltcon (M): kappa = 0.73 sqrt(0.10806 saltcon) 1/A (T 298.15 K,
# dielectric 78.5, scaled by 0.73 for the ion exclusion; sander's mdread2.F90)
SANDER_KAPPA = (0.10806, 0.73)
_RADIUS_SET = re.compile(r"\(\s*([A-Za-z0-9]+)\s*\)\s*$")
# Amber's NMR distance restraint (Amber manual, nmropt / DISANG): flat between r2 and r3, harmonic from r1 to r2
# and from r3 to r4 (rk2, rk3; no factor 1/2), linear beyond r1 and r4 with the slope at r1 / r4
FLAT_BOTTOM = ("select(step(r-r1), select(step(r-r2), select(step(r-r3), select(step(r-r4), "
               "rk3*(r4-r3)^2 + 2*rk3*(r4-r3)*(r-r4), rk3*(r-r3)^2), 0), rk2*(r-r2)^2), "
               "rk2*(r1-r2)^2 + 2*rk2*(r1-r2)*(r-r1))")
_FMT_RE = re.compile(r"\(\s*\d*\s*\(?\s*([aAiIeEfF])\s*(\d+)")


class RunError(Exception):
    """A problem that stops the script (printed as ERROR)."""


# ------------------------------------------------------------------------------------------ the topology
def read_parm7(path, wanted):
    """{flag: values} of the ``wanted`` sections of an Amber parm7."""
    sections, current, kind, width = {}, None, "a", 80
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                name = line[5:].strip()
                current = name if name in wanted else None
                if current:
                    sections[current] = []
                continue
            if line.startswith("%FORMAT"):
                if current is not None:
                    m = _FMT_RE.search(line)
                    if m is None:
                        raise RunError(f"{path}: cannot read the format line {line.strip()!r}")
                    kind, width = m.group(1).lower(), int(m.group(2))
                continue
            if current is None or line.startswith("%"):
                continue
            text = line.rstrip("\n")
            for k in range(0, len(text), width):
                chunk = text[k:k + width]
                if kind == "a":
                    sections[current].append(chunk.strip())
                elif chunk.strip():
                    value = chunk.strip().replace("D", "E").replace("d", "e")
                    sections[current].append(int(value) if kind == "i" else float(value))
    return sections


def radius_set(text):
    """The PBRadii key (bondi, mbondi, mbondi2, mbondi3, amber6, parse, pbamber) of a parm7's RADIUS_SET line as
    tleap writes it ('ArgH and AspGluO modified Bondi2 radii (mbondi3)'), else ''."""
    m = _RADIUS_SET.search((text or "").strip())
    return m.group(1).lower() if m else ""


def sander_kappa(salt):
    """The Debye-Hueckel screening parameter (1/nm) sander uses for a salt concentration ``salt`` (M)."""
    factor, exclusion = SANDER_KAPPA
    return 10.0 * exclusion * math.sqrt(factor * max(0.0, float(salt or 0.0)))


class MaskTopology:
    """What Amber masks select by: atom names, types, elements, residue names and numbers.  ``typed`` False: the
    system has no atom type names (AMOEBA: types are numbers of the force field, not in the PDB), so '@%' is
    refused."""

    def __init__(self, names, types, numbers, labels, pointers, typed=True):
        self.names, self.types, self.numbers = list(names), list(types), list(numbers)
        self.labels = list(labels)
        self.typed = typed
        self.natom, self.nres = len(self.names), len(self.labels)
        self.residue = [0] * self.natom
        bounds = list(pointers) + [self.natom + 1]
        for r in range(self.nres):
            for i in range(bounds[r] - 1, bounds[r + 1] - 1):
                self.residue[i] = r

    @classmethod
    def from_parm7(cls, path):
        s = read_parm7(path, {"POINTERS", "ATOM_NAME", "AMBER_ATOM_TYPE", "ATOMIC_NUMBER", "RESIDUE_LABEL",
                              "RESIDUE_POINTER", "MASS"})
        missing = [k for k in ("POINTERS", "ATOM_NAME", "RESIDUE_LABEL", "RESIDUE_POINTER") if k not in s]
        if missing:
            raise RunError(f"{path}: not an Amber topology (missing {', '.join(missing)})")
        natom, nres = s["POINTERS"][0], s["POINTERS"][11]
        numbers = s.get("ATOMIC_NUMBER", [])[:natom]
        if len(numbers) < natom:  # old topologies: from the masses (0 for extra points)
            numbers = [_number_from_mass(m) for m in s.get("MASS", [0.0] * natom)[:natom]]
        return cls(s["ATOM_NAME"][:natom], s.get("AMBER_ATOM_TYPE", [""] * natom)[:natom], numbers,
                   s["RESIDUE_LABEL"][:nres], s["RESIDUE_POINTER"][:nres])


    @classmethod
    def from_pdb(cls, path):
        """The atoms and residues of a PDB (an AMOEBA system or structure, in file order: the order OpenMM's
        PDBFile gives them), with the residue names as written (L residues keep theirs)."""
        atoms = read_pdb_atoms(path)
        if not atoms:
            raise RunError(f"{path}: no ATOM / HETATM records")
        names, numbers, labels, pointers = [], [], [], []
        last = None
        for i, a in enumerate(atoms):
            if a["key"] != last:
                labels.append(a["resname"])
                pointers.append(i + 1)
                last = a["key"]
            names.append(a["name"])
            numbers.append(NUMBERS.get(a["element"].capitalize(), 0))
        return cls(names, [""] * len(names), numbers, labels, pointers, typed=False)


def _number_from_mass(mass):
    if mass < 0.5:
        return 0
    known = {1.008: 1, 12.01: 6, 14.01: 7, 16.0: 8, 30.97: 15, 22.99: 11, 24.305: 12, 35.45: 17, 39.10: 19,
             32.06: 16}
    best = min(known, key=lambda m: abs(m - mass))
    return known[best] if abs(best - mass) < 0.6 else 0


# ------------------------------------------------------------------------------------------ Amber masks
def _pattern(word):
    """An Amber mask name with wildcards (* and = any characters, ? one) as a regular expression."""
    out = ""
    for c in word:
        out += ".*" if c in "*=" else "." if c == "?" else re.escape(c)
    return re.compile(out + r"\Z")


def _items(text, what):
    items = [x for x in text.split(",")]
    if not text or any(not x for x in items):
        raise RunError(f"empty {what} in an Amber mask")
    return items


def _numbers(item):
    """(first, last) of a number or range item, else None."""
    m = re.fullmatch(r"(\d+)(?:-(\d+))?", item)
    if not m:
        return None
    first = int(m.group(1))
    last = int(m.group(2)) if m.group(2) else first
    if last < first:
        raise RunError(f"range {item} runs backwards")
    return first, last


def _residue_part(text, top):
    """Atoms of the residues a ':' part names (numbers, ranges, names with wildcards)."""
    chosen = set()
    for item in _items(text, "residue list"):
        rng = _numbers(item)
        if rng:
            chosen.update(r for r in range(rng[0] - 1, min(rng[1], top.nres)))
        else:
            pat = _pattern(item)
            chosen.update(r for r, lab in enumerate(top.labels) if pat.match(lab))
    return [top.residue[i] in chosen for i in range(top.natom)]


def _atom_part(text, top):
    """Atoms an '@' part names: numbers, ranges, names with wildcards; %TYPE lists; /ELEMENT lists."""
    if text.startswith("%"):
        if not top.typed:
            raise RunError(f"@{text}: atom types ('@%') are not available in an AMOEBA system (its PDB has no "
                           "type names): select atoms by name ('@P') or element ('@/P')")
        pats = [_pattern(x) for x in _items(text[1:], "atom type list")]
        return [any(p.match(t) for p in pats) for t in top.types]
    if text.startswith("/"):
        wanted = {x.upper() for x in _items(text[1:], "element list")}
        return [SYMBOLS.get(z, "").upper() in wanted for z in top.numbers]
    sel = [False] * top.natom
    for item in _items(text, "atom list"):
        rng = _numbers(item)
        if rng:
            for i in range(rng[0] - 1, min(rng[1], top.natom)):
                sel[i] = True
        else:
            pat = _pattern(item)
            for i, name in enumerate(top.names):
                if pat.match(name):
                    sel[i] = True
    return sel


def _tokens(mask):
    tokens, k = [], 0
    while k < len(mask):
        c = mask[k]
        if c.isspace():
            k += 1
        elif c in "()!&|":
            tokens.append(c)
            k += 1
        elif c in ":@":
            j = k
            while j < len(mask) and mask[j] not in "()!&|<>" and not mask[j].isspace():
                j += 1
            tokens.append(mask[k:j])
            k = j
        elif c in "<>^":
            raise RunError(f"Amber mask {mask!r}: distance ('<:', '>@') and molecule ('^') selections are not "
                           "supported here")
        else:
            raise RunError(f"Amber mask {mask!r}: unexpected {c!r} (a selection starts with ':' or '@')")
    return tokens


def _elementary(token, top):
    if token.startswith("::"):
        raise RunError(f"{token}: chain selections ('::') are not supported here")
    if token.startswith(":"):
        res, _sep, atoms = token[1:].partition("@")
        sel = _residue_part(res, top)
        if _sep:
            sel = [a and b for a, b in zip(sel, _atom_part(atoms, top))]
        return sel
    if ":" in token[1:]:
        raise RunError(f"{token}: write the residues before the atoms (':1-10@CA')")
    return _atom_part(token[1:], top)


def mask_select(mask, top):
    """The atoms (0-based indices) the Amber mask ``mask`` selects: ':' residues (numbers, ranges, names),
    '@' atoms (numbers, ranges, names, '%' types, '/' elements), '*' / '=' / '?' wildcards, '!' not,
    '&' and, '|' or (in this order of precedence) and parentheses - ambmask's syntax without distances."""
    tokens = _tokens(mask or "")
    if not tokens:
        raise RunError("empty Amber mask")
    pos = [0]

    def peek():
        return tokens[pos[0]] if pos[0] < len(tokens) else None

    def take():
        pos[0] += 1
        return tokens[pos[0] - 1]

    def expr():
        sel = term()
        while peek() == "|":
            take()
            other = term()
            sel = [a or b for a, b in zip(sel, other)]
        return sel

    def term():
        sel = factor()
        while peek() == "&":
            take()
            other = factor()
            sel = [a and b for a, b in zip(sel, other)]
        return sel

    def factor():
        tok = peek()
        if tok is None:
            raise RunError(f"Amber mask {mask!r} ends too early")
        if tok == "!":
            take()
            return [not a for a in factor()]
        if tok == "(":
            take()
            sel = expr()
            if peek() != ")":
                raise RunError(f"Amber mask {mask!r}: missing ')'")
            take()
            return sel
        if tok in ")&|":
            raise RunError(f"Amber mask {mask!r}: unexpected {tok!r}")
        return _elementary(take(), top)

    sel = expr()
    if peek() is not None:
        raise RunError(f"Amber mask {mask!r}: unexpected {peek()!r} (join selections with & or |)")
    return [i for i, on in enumerate(sel) if on]


def mask_problem(mask):
    """Why ``mask`` is no Amber mask this script reads ("" when it is), without a topology."""
    try:
        mask_select(mask, MaskTopology([], [], [], [], []))
    except RunError as exc:
        return str(exc)
    return ""


# ------------------------------------------------------------------------------------------ DISANG files
_NAMELIST = re.compile(r"&rst\b(.*?)(?:&end\b|/)", re.S | re.I)
_ASSIGN = re.compile(r"([A-Za-z][A-Za-z0-9_]*)\s*(?:\(\s*\d+\s*\))?\s*=")


def read_disang(path):
    """The distance restraints of a DISANG file: [{'iat': (i, j) 0-based, r1, r2, r3, r4, rk2, rk3}] (Å,
    kcal/mol/Å²).  As in Amber, a value a restraint does not give is the previous restraint's.  Only
    two-atom distance restraints are read; anything else stops the script."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        text = "\n".join(re.split(r"[#!]", ln, maxsplit=1)[0] for ln in fh.read().splitlines())
    out, last = [], {}
    for k, block in enumerate(_NAMELIST.findall(text)):
        values = {}
        keys = list(_ASSIGN.finditer(block))
        for n, m in enumerate(keys):
            end = keys[n + 1].start() if n + 1 < len(keys) else len(block)
            raw = [x.strip() for x in block[m.end():end].replace("\n", " ").split(",") if x.strip()]
            values[m.group(1).lower()] = raw
        where = f"{os.path.basename(path)}, restraint {k + 1}"
        unknown = sorted(set(values) - {"iat", "r1", "r2", "r3", "r4", "rk2", "rk3", "ialtd", "nstep1", "nstep2",
                                        "irstyp", "ifvari", "ninc", "imult"})
        if unknown or "iat" not in values:
            raise RunError(f"{where}: only distance restraints between two atoms (iat, r1-r4, rk2, rk3) are "
                           f"supported" + (f", not {', '.join(unknown)}" if unknown else ": no iat"))
        try:
            iat = [int(x) for x in values["iat"]]
        except ValueError:
            raise RunError(f"{where}: iat must be atom numbers") from None
        iat = [i for i in iat if i != 0]
        if len(iat) != 2 or min(iat) < 1:
            raise RunError(f"{where}: iat={','.join(values['iat'])} is no two-atom distance restraint (angles, "
                           "torsions and atom groups are not supported)")
        if values.get("ialtd", ["0"])[0] not in ("0", "0.0") or any(
                values.get(x, ["0"])[0] not in ("0",) for x in ("nstep1", "nstep2", "ifvari")):
            raise RunError(f"{where}: time-dependent restraints and ialtd=1 are not supported")
        rec = {}
        for key in ("r1", "r2", "r3", "r4", "rk2", "rk3"):
            if key in values:
                try:
                    rec[key] = float(values[key][0].replace("d", "e").replace("D", "E"))
                except (ValueError, IndexError):
                    raise RunError(f"{where}: {key} is no number") from None
            elif key in last:
                rec[key] = last[key]
            else:
                raise RunError(f"{where}: {key} is not given (and no restraint before gives it)")
        if not rec["r1"] <= rec["r2"] <= rec["r3"] <= rec["r4"]:
            raise RunError(f"{where}: needs r1 <= r2 <= r3 <= r4")
        last = dict(rec)
        rec["iat"] = (iat[0] - 1, iat[1] - 1)
        out.append(rec)
    return out


def flat_bottom(r, r1, r2, r3, r4, rk2, rk3):
    """Amber's restraint energy at distance ``r`` (the same units as the arguments)."""
    if r < r1:
        return rk2 * (r1 - r2) ** 2 + 2.0 * rk2 * (r1 - r2) * (r - r1)
    if r < r2:
        return rk2 * (r - r2) ** 2
    if r <= r3:
        return 0.0
    if r <= r4:
        return rk3 * (r - r3) ** 2
    return rk3 * (r4 - r3) ** 2 + 2.0 * rk3 * (r4 - r3) * (r - r4)


# ------------------------------------------------------------------------------------------ coordinates
def box_vectors(a, b, c, alpha, beta, gamma):
    """Box vectors in reduced form (as OpenMM wants them) from lengths and angles (degrees)."""
    al, be, ga = (math.radians(x) for x in (alpha, beta, gamma))
    va = (a, 0.0, 0.0)
    vb = (b * math.cos(ga), b * math.sin(ga), 0.0)
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    vc = (cx, cy, math.sqrt(max(c * c - cx * cx - cy * cy, 0.0)))
    vc = tuple(vc[k] - vb[k] * round(vc[1] / vb[1]) for k in range(3))
    vc = tuple(vc[k] - va[k] * round(vc[0] / va[0]) for k in range(3))
    vb = tuple(vb[k] - va[k] * round(vb[0] / va[0]) for k in range(3))
    return va, vb, tuple(x if abs(x) > 1e-9 else 0.0 for x in vc)


def lengths_angles(vectors):
    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    va, vb, vc = vectors
    a, b, c = (math.sqrt(dot(v, v)) for v in (va, vb, vc))
    alpha = math.degrees(math.acos(max(-1.0, min(1.0, dot(vb, vc) / (b * c)))))
    beta = math.degrees(math.acos(max(-1.0, min(1.0, dot(va, vc) / (a * c)))))
    gamma = math.degrees(math.acos(max(-1.0, min(1.0, dot(va, vb) / (a * b)))))
    return a, b, c, alpha, beta, gamma


def largest_cutoff(a, b, c, alpha, beta, gamma):
    """OpenMM's limit on the cutoff (Å): half the smallest diagonal element of the reduced box vectors."""
    va, vb, vc = box_vectors(a, b, c, alpha, beta, gamma)
    return 0.5 * min(va[0], vb[1], vc[2])


def is_netcdf(path):
    with open(path, "rb") as fh:
        head = fh.read(4)
    return head[:3] == b"CDF" or head == b"\x89HDF"


def read_netcdf3(path):
    """{variable: (values, attributes)} of a classic / 64-bit-offset NetCDF file (an Amber NetCDF restart)."""
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:4] == b"\x89HDF":
        raise RunError(f"{path} is a NetCDF-4 (HDF5) file; convert it: cpptraj -p TOPOLOGY -y FILE -x start.rst7")
    if data[:3] != b"CDF" or data[3] not in (1, 2):
        raise RunError(f"{path}: not a NetCDF restart")
    pos = [8]
    offset_size = 8 if data[3] == 2 else 4

    def i32():
        pos[0] += 4
        return struct.unpack(">i", data[pos[0] - 4:pos[0]])[0]

    def name():
        n = i32()
        text = data[pos[0]:pos[0] + n].decode("utf-8", "replace")
        pos[0] += (n + 3) // 4 * 4
        return text

    sizes = {1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8}
    codes = {1: "b", 2: "c", 3: "h", 4: "i", 5: "f", 6: "d"}

    def values(kind, n):
        raw = data[pos[0]:pos[0] + n * sizes[kind]]
        pos[0] += (n * sizes[kind] + 3) // 4 * 4
        if kind == 2:
            return raw.decode("utf-8", "replace").rstrip("\0")
        return list(struct.unpack(">" + codes[kind] * n, raw))

    def attributes():
        tag, n = i32(), i32()
        out = {}
        for _ in range(n if tag == 12 else 0):
            key = name()
            kind = i32()
            out[key] = values(kind, i32())
        return out

    dims = []
    tag, n = i32(), i32()
    for _ in range(n if tag == 10 else 0):
        dims.append((name(), i32()))
    attributes()
    variables = {}
    tag, n = i32(), i32()
    for _ in range(n if tag == 11 else 0):
        key = name()
        ids = [i32() for _ in range(i32())]
        attrs = attributes()
        kind = i32()
        i32()  # vsize
        begin = struct.unpack(">q" if offset_size == 8 else ">i", data[pos[0]:pos[0] + offset_size])[0]
        pos[0] += offset_size
        count = 1
        for d in ids:
            count *= dims[d][1] or 1  # a record dimension: the first record
        save = pos[0]
        pos[0] = begin
        variables[key] = (values(kind, count), attrs)
        pos[0] = save
    return variables


def read_coordinates(path, natom):
    """(xyz in Å, velocities in Å/ps or None, (a, b, c, alpha, beta, gamma) or None) of an Amber restart
    (ASCII or NetCDF) or of a state written by a run (OpenMM XML)."""
    if path.endswith(".xml"):
        return read_state_xml(path, natom)
    if is_netcdf(path):
        var = read_netcdf3(path)
        if "coordinates" not in var:
            raise RunError(f"{path}: no coordinates in the NetCDF file")
        flat = var["coordinates"][0]
        xyz = [tuple(flat[3 * i:3 * i + 3]) for i in range(len(flat) // 3)]
        vel = None
        if "velocities" in var:
            v, attrs = var["velocities"]
            scale = float(attrs.get("scale_factor", [1.0])[0])
            vel = [tuple(scale * x for x in v[3 * i:3 * i + 3]) for i in range(len(v) // 3)]
        box = None
        if "cell_lengths" in var:
            box = tuple(var["cell_lengths"][0]) + tuple(var.get("cell_angles", ([90.0] * 3, {}))[0])
    else:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            lines = fh.read().splitlines()
        try:
            n = int(lines[1].split()[0])
        except (IndexError, ValueError):
            raise RunError(f"{path}: not an Amber restart (line 2 must start with the atom count)") from None
        values = []
        for line in lines[2:]:
            text = line.rstrip()
            values += [float(text[k:k + 12]) for k in range(0, len(text), 12) if text[k:k + 12].strip()]
        count = len(values)
        if count not in (3 * n, 3 * n + 6, 6 * n, 6 * n + 6):
            raise RunError(f"{path}: {count} numbers after the header do not fit {n} atoms")
        xyz = [tuple(values[3 * i:3 * i + 3]) for i in range(n)]
        vel = ([tuple(AMBER_VELOCITY * x for x in values[3 * i:3 * i + 3]) for i in range(n, 2 * n)]
               if count >= 6 * n else None)
        box = tuple(values[-6:]) if count in (3 * n + 6, 6 * n + 6) else None
    if len(xyz) != natom:
        raise RunError(f"{path} has {len(xyz)} atoms, the topology {natom}: they do not belong together")
    return xyz, vel, box


def read_state_xml(path, natom):
    with open(path, "r", encoding="utf-8") as fh:
        text = fh.read()

    def vectors(tag):
        return [tuple(float(m.group(k)) * 10.0 for k in (1, 2, 3)) for m in re.finditer(
            r"<" + tag + r'\b[^>]*?x="([^"]+)"\s+y="([^"]+)"\s+z="([^"]+)"', text)]

    body = text.split("<Positions>", 1)[-1].split("</Positions>", 1)[0]
    xyz = [tuple(float(m.group(k)) * 10.0 for k in (1, 2, 3))
           for m in re.finditer(r'<Position\s+x="([^"]+)"\s+y="([^"]+)"\s+z="([^"]+)"', body)]
    vel = None
    if "<Velocities>" in text:
        vbody = text.split("<Velocities>", 1)[1].split("</Velocities>", 1)[0]
        vel = [tuple(float(m.group(k)) * 10.0 for k in (1, 2, 3))
               for m in re.finditer(r'<Velocity\s+x="([^"]+)"\s+y="([^"]+)"\s+z="([^"]+)"', vbody)]
    box = None
    found = [vectors(t)[0] for t in ("A", "B", "C") if vectors(t)]
    if len(found) == 3:
        box = lengths_angles(found)
    if len(xyz) != natom:
        raise RunError(f"{path} has {len(xyz)} atoms, the topology {natom}: they do not belong together")
    return xyz, vel, box


def write_rst7(path, xyz, vel=None, box=None, time_ps=0.0, title="MDATK OpenMM"):
    """An ASCII Amber restart (coordinates in Å, velocities in Å/ps written in Amber's unit, box)."""
    lines = [title[:80], f"{len(xyz):6d}{time_ps:15.7e}"]
    for block in ([c for p in xyz for c in p], [c / AMBER_VELOCITY for p in vel for c in p] if vel else []):
        for k in range(0, len(block), 6):
            lines.append("".join(f"{v:12.7f}" for v in block[k:k + 6]))
    if box:
        lines.append("".join(f"{v:12.7f}" for v in box))
    tmp = path + ".part"
    with open(tmp, "w", encoding="ascii") as fh:
        fh.write("\n".join(lines) + "\n")
    os.replace(tmp, path)


def dcd_frames(path):
    """The frame count a DCD file's header gives (0 for a missing file)."""
    if not os.path.isfile(path):
        return 0
    with open(path, "rb") as fh:
        head = fh.read(12)
    if len(head) < 12 or head[4:8] != b"CORD":
        return 0
    return struct.unpack("<i", head[8:12])[0]


def truncate_dcd(path, frames):
    """Keeps the first ``frames`` frames of a DCD written by OpenMM (those of the checkpoint a run continues
    from); the frames after it are written again."""
    with open(path, "r+b") as fh:
        head = fh.read(100)
        comment_bytes = struct.unpack("<i", head[92:96])[0]
        has_box = struct.unpack("<i", head[48:52])[0]
        fh.seek(104 + comment_bytes)
        natom = struct.unpack("<i", fh.read(4))[0]
        header = 104 + comment_bytes + 8
        fh.seek(0, os.SEEK_END)
        size = fh.tell()
        frame = (56 if has_box else 0) + 3 * (8 + 4 * natom)
        frames = min(frames, max(0, (size - header) // frame))
        fh.truncate(header + frames * frame)
        fh.seek(8)
        fh.write(struct.pack("<i", frames))
        fh.seek(20)
        first = struct.unpack("<i", head[12:16])[0]
        interval = struct.unpack("<i", head[16:20])[0]
        fh.write(struct.pack("<i", first + max(0, frames - 1) * interval))
    return frames


XTC_MAGIC = 1995  # every frame of a GROMACS XTC file starts with it (big-endian XDR)


def xtc_frame_offsets(path):
    """The byte offsets of the complete frames of an XTC file, and the end of the last one.  A frame: magic, atom
    count, step, time, box (9 floats), the atom count again, then the coordinates: 3 n floats for up to 9 atoms,
    otherwise the precision, the 3 + 3 integer bounds, the small index, a byte count and that many bytes (padded
    to 4).  A frame cut off by an interruption is not counted."""
    offsets = []
    if not os.path.isfile(path):
        return offsets, 0
    size = os.path.getsize(path)
    pos = 0
    with open(path, "rb") as fh:
        while pos + 56 <= size:
            fh.seek(pos)
            head = fh.read(56)
            magic, natom = struct.unpack(">ii", head[:8])
            if magic != XTC_MAGIC or natom <= 0 or struct.unpack(">i", head[52:56])[0] != natom:
                break
            if natom <= 9:
                end = pos + 56 + 12 * natom
            else:
                rest = fh.read(36)
                if len(rest) < 36:
                    break
                nbytes = struct.unpack(">i", rest[32:36])[0]
                end = pos + 92 + (nbytes + 3) // 4 * 4
            if end > size:
                break
            offsets.append(pos)
            pos = end
    return offsets, pos


def xtc_frames(path):
    """The number of complete frames of an XTC file (0 for a missing file)."""
    return len(xtc_frame_offsets(path)[0])


def truncate_xtc(path, frames):
    """Keeps the first ``frames`` complete frames of an XTC file (those of the checkpoint a run continues from;
    the frames after it, and a frame cut off by the interruption, are written again)."""
    offsets, end = xtc_frame_offsets(path)
    frames = min(frames, len(offsets))
    with open(path, "r+b") as fh:
        fh.truncate(offsets[frames] if frames < len(offsets) else end)
    return frames


def traj_frames(path):
    """The frames of a run's trajectory, DCD or XTC (0 for a missing file)."""
    return xtc_frames(path) if path.lower().endswith(".xtc") else dcd_frames(path)


def truncate_trajectory(path, frames):
    return truncate_xtc(path, frames) if path.lower().endswith(".xtc") else truncate_dcd(path, frames)


class XTCFrames:
    """An XTC reporter with OpenMM's XTCFile (OpenMM 8.1 and later), numbering frame k (1, 2 ...) as step k x
    interval in a new file and in one continued after a checkpoint (OpenMM 8.1's XTCReporter numbers the frames it
    appends from the step it starts at, so a continued run's frames would carry the wrong steps and times)."""

    def __init__(self, path, interval, append=False, wrap=False):
        _mm, app, _unit = _openmm()
        if not hasattr(app, "XTCFile"):
            raise RunError(xtc_missing())
        self._path, self._interval, self._append, self._wrap, self._xtc = path, interval, append, wrap, None
        if not append:
            open(path, "wb").close()

    def describeNextReport(self, simulation):
        steps = self._interval - simulation.currentStep % self._interval
        return (steps, True, False, False, False, self._wrap)

    def report(self, simulation, state):
        _mm, app, _unit = _openmm()
        if self._xtc is None:
            self._xtc = app.XTCFile(self._path, simulation.topology, simulation.integrator.getStepSize(),
                                    self._interval, self._interval, self._append and os.path.getsize(self._path) > 0)
        self._xtc.writeModel(state.getPositions(asNumpy=True), periodicBoxVectors=state.getPeriodicBoxVectors())

    def flush(self):
        """The frames on disk (OpenMM's XTCFile closes the file after every frame; this syncs it)."""
        if os.path.isfile(self._path):
            with open(self._path, "rb+") as fh:
                os.fsync(fh.fileno())


def xtc_missing():
    mm, _app, _unit = _openmm()
    return (f"XTC trajectories need OpenMM 8.1 or later (its XTCFile); this OpenMM is {mm.__version__} (FASTER's "
            "OpenMM/8.0.0 module has none): load a newer OpenMM, or choose DCD as the step's 'Trajectory format'")


# ------------------------------------------------------------------------------------------ PDB files (AMOEBA)
# Nucleotide names of MDATK's schemes (mdatk.pdbtools.parse_residue_name): RNA A, A5, A3, AN, RA ..., L-RNA LA,
# LA5, 0A, 0A5 ...; DNA DA, DA5, T ..., L-DNA 0DA (the CCD's), LDA (MDATK's builder).  OpenMM's PDBFile makes the
# bonds of a residue from its standard name (A, C, G, U, DA, DC, DG, DT): an L residue has the same atoms and bonds
# as the D one, so it is read under the D name and matches the same AMOEBA template (written back under its own).
_NT_NAME = re.compile(r"^([RL0D]?)([ACGTU])([53N]?)$")
_LDNA_NAME = re.compile(r"^(?:0D([ACGT])|LD([ACGT])([53N]?))$")
PROTONATED_C = "CH"  # the CCD's N3-protonated cytidine (C+): MDATK's builder writes it for G·C+ pairs with hydrogens
# the CCD's L-deoxyribonucleotides 0DA / 0DT name some atoms their own way (mdatk.pdbtools.CCD_ATOM_NAMES)
CCD_STANDARD_ATOMS = {"0DA": {"N9A": "N9", "C8A": "C8", "N7A": "N7", "C5A": "C5", "C6A": "C6", "N6A": "N6",
                              "N1A": "N1", "C2A": "C2", "N3A": "N3", "C4A": "C4", "H8A": "H8", "H2A": "H2",
                              "HN61": "H61", "HN62": "H62", "H2P": "HOP2"},
                      "0DT": {"C5M": "C7"}}
# chiral volumes of an L-ribose (mdatk.pdbtools.L_CHIRAL_SIGNS): (centre, (atom 1, 2, 3), sign); "N" is N9 / N1
L_CHIRAL_SIGNS = (("C4'", ("O4'", "C3'", "C5'"), 1.0), ("C3'", ("O3'", "C4'", "C2'"), -1.0),
                  ("C1'", ("O4'", "N", "C2'"), 1.0))
MIN_CHIRAL_VOLUME = 0.5  # A^3
_TWO_LETTER = ("NA", "CL", "MG", "ZN", "CA", "LI", "RB", "CS", "SR", "BA", "BE", "BR", "MN", "FE", "CU")


def nucleotide_name(name):
    """(OpenMM's standard name, 'rna' or 'dna', the hand the name says) of a nucleotide name of MDATK's schemes,
    else None (also for CH, which has no standard name)."""
    n = name.strip().upper()
    m = _NT_NAME.match(n)
    if m:
        pre, base, _term = m.groups()
        if pre == "D" or (base == "T" and pre == ""):
            return "D" + base, "dna", "D"
        if base == "T":
            return None
        return base, "rna", "L" if pre in ("L", "0") else "D"
    m = _LDNA_NAME.match(n)
    if m:
        return "D" + (m.group(1) or m.group(2)), "dna", "L"
    return None


def _element(line, name, resname):
    element = line[76:78].strip() if len(line) >= 78 else ""
    if element and element.isalpha():
        return element.capitalize()
    letters = "".join(c for c in name if c.isalpha()).upper()
    if letters[:2] in _TWO_LETTER and resname.strip().upper() == name.strip().upper():
        return letters[:2].capitalize()
    return letters[:1].capitalize()


def read_pdb_atoms(path):
    """The ATOM / HETATM records of a PDB's first model, in file order: [{'record', 'name', 'resname', 'chain',
    'resseq', 'icode', 'key', 'element', 'xyz', 'line'}] ('key' changes from one residue to the next)."""
    atoms = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if line.startswith("TER") and atoms:
                atoms[-1]["ter"] = True
                continue
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            line = line.rstrip("\n")
            name, resname = line[12:16].strip(), line[17:20].strip()
            chain, resseq, icode = line[21:22], line[22:26].strip(), line[26:27].strip()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                raise RunError(f"{path}: cannot read the coordinates of {line.strip()!r}") from None
            atoms.append({"record": line[:6].strip(), "name": name, "resname": resname, "chain": chain,
                          "resseq": resseq, "icode": icode, "key": (chain, resseq, icode, resname),
                          "element": _element(line, name, resname), "xyz": xyz, "line": line, "ter": False})
    return atoms


def pdb_records(path, kinds):
    """The header records of ``kinds`` (e.g. ('CRYST1', 'LINK')) of a PDB."""
    out = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(tuple(kinds)):
                out.append(line.rstrip("\n"))
    return out


def chiral_volume(centre, a, b, c):
    va, vb, vc = ([p[i] - centre[i] for i in range(3)] for p in (a, b, c))
    return (va[0] * (vb[1] * vc[2] - vb[2] * vc[1]) + va[1] * (vb[2] * vc[0] - vb[0] * vc[2])
            + va[2] * (vb[0] * vc[1] - vb[1] * vc[0]))


def sugar_hand(coords, purine):
    """'D', 'L' or None (no usable centre, centres that disagree, a flat one) from the C4', C3', C1' volumes, as
    mdatk.pdbtools.sugar_chirality."""
    votes = {"D": 0, "L": 0, "flat": 0}
    for centre, partners, sign in L_CHIRAL_SIGNS:
        names = [("N9" if purine else "N1") if p == "N" else p for p in partners]
        if centre not in coords or any(n not in coords for n in names):
            continue
        v = chiral_volume(coords[centre], *(coords[n] for n in names))
        if abs(v) < MIN_CHIRAL_VOLUME:
            votes["flat"] += 1
        else:
            votes["L" if v * sign > 0 else "D"] += 1
    if votes["flat"] or not (votes["D"] or votes["L"]) or (votes["D"] and votes["L"]):
        return None
    return "L" if votes["L"] else "D"


def structure_residues(atoms):
    """The residues of read_pdb_atoms' atoms: [{'name', 'chain', 'resseq', 'icode', 'atoms' (indices),
    'nucleotide' ((standard name, sugar, hand by name) or None), 'hand' (by geometry, else by name)}]."""
    residues = []
    for i, a in enumerate(atoms):
        if not residues or residues[-1]["key"] != a["key"]:
            residues.append({"key": a["key"], "name": a["resname"], "chain": a["chain"], "resseq": a["resseq"],
                             "icode": a["icode"], "atoms": []})
        residues[-1]["atoms"].append(i)
    for res in residues:
        names = {atoms[i]["name"] for i in res["atoms"]}
        backbone = "P" in names or any("'" in n or "*" in n for n in names)
        nt = nucleotide_name(res["name"]) if backbone else None
        res["nucleotide"] = nt
        res["hand"] = None
        res["geometry"] = None
        if nt:
            std = CCD_STANDARD_ATOMS.get(res["name"].upper(), {})
            coords = {std.get(atoms[i]["name"], atoms[i]["name"]): atoms[i]["xyz"] for i in res["atoms"]}
            res["geometry"] = sugar_hand(coords, nt[0][-1] in "AG")
            res["hand"] = res["geometry"] or nt[2]
        res["hydrogens"] = sum(1 for i in res["atoms"] if atoms[i]["element"] == "H")
    return residues


def residue_label(res):
    return f"{res['name']} {res['chain'].strip() or '_'}:{res['resseq']}{res['icode']}"


def _listing(items, limit=6):
    items = list(items)
    return ", ".join(items[:limit]) + (f" and {len(items) - limit} more" if len(items) > limit else "")


def structure_problems(atoms, residues, links):
    """Why the AMOEBA source refuses a structure, before OpenMM sees it ([] when nothing): N3-protonated
    cytidines (CH: no AMOEBA template), D/L chimeras (LINK records of the 3'-3' / 5'-5' junctions, D and L
    nucleotides in one chain)."""
    out = []
    ch = [residue_label(r) for r in residues if r["name"].upper() == PROTONATED_C]
    if ch:
        out.append(f"{len(ch)} N3-protonated cytidine(s) {PROTONATED_C} ({_listing(ch)}): amoeba2018 has no template "
                   "for the protonated cytidine C+ of G·C+ Hoogsteen pairs (refused for now)")
    if links:
        out.append(f"{len(links)} LINK record(s) (e.g. {links[0][:60].strip()!r}): a D/L chimera junction (a 3'-3' or "
                   "5'-5' bridge) or another covalent link; D/L chimeras are out of scope for the AMOEBA source "
                   "for now")
    chains = {}
    for res in residues:
        if res["nucleotide"] and res["hand"]:
            chains.setdefault(res["chain"], set()).add(res["hand"])
    mixed = sorted(c for c, hands in chains.items() if len(hands) > 1)
    if mixed:
        out.append(f"chain{'s' * (len(mixed) > 1)} {', '.join(c.strip() or '_' for c in mixed)} "
                   f"mix{'es' * (len(mixed) == 1)} D and L nucleotides (a D/L chimera): out of scope for the AMOEBA "
                   "source for now")
    return out


def standard_pdb_text(atoms, residues):
    """The PDB text OpenMM reads: nucleotides under OpenMM's standard names (L under D, terminal variants under
    the plain name), the CCD atom names of 0DA / 0DT standard, nothing but ATOM / HETATM / TER / END records (the
    box comes separately; CONECT records are dropped: the standard names give the bonds)."""
    lines = []
    for k, res in enumerate(residues):
        std_atoms = CCD_STANDARD_ATOMS.get(res["name"].upper(), {})
        new = res["nucleotide"][0] if res["nucleotide"] else res["name"]
        for i in res["atoms"]:
            line = atoms[i]["line"].ljust(80)
            name = std_atoms.get(atoms[i]["name"], atoms[i]["name"])
            field = line[12:16]
            if name != atoms[i]["name"]:
                field = (f" {name:<3s}" if len(name) < 4 else name[:4])
            lines.append(f"{line[:12]}{field}{line[16]}{new:>3s}{line[20:]}".rstrip())
        if k + 1 == len(residues) or residues[k + 1]["chain"] != res["chain"] or atoms[res["atoms"][-1]]["ter"]:
            lines.append("TER")
    return "\n".join(lines + ["END", ""])


# ------------------------------------------------------------------------------------------ OpenMM
def _openmm():
    try:
        import openmm
        from openmm import app, unit
    except ImportError as exc:
        raise RunError(f"cannot import OpenMM ({exc}): load its module or activate its conda environment "
                       "(the step's Environment section)") from None
    return openmm, app, unit


def log_line(fh, text=""):
    print(text, flush=True)
    if fh is not None:
        fh.write(text + "\n")
        fh.flush()


def implicit(cfg):
    """The generalized Born settings of an Amber system in implicit solvent, else None."""
    return cfg.get("gb") if cfg.get("source") != "amoeba" and cfg.get("solvent") == "implicit" else None


def standard_residue_names(topology):
    """Gives the nucleotides of ``topology`` OpenMM's standard names (LG3, RA, AN ... -> G, A; LDA, 0DA -> DA);
    returns [(residue, its name)] to put them back.  OpenMM's GBn2 gives the nucleic-acid parameters (Nguyen et
    al. 2015) to the residues named A, C, G, U, DA, DC, DG, DT only; AmberPrmtopFile reads Amber's D end names
    (G5, C3, DA5) as those itself, but not the L names, which would get the protein parameters (as in sander's
    igb=8, whose list of nucleic-acid names has the D names and their end variants only)."""
    saved = []
    for res in topology.residues():
        nt = nucleotide_name(res.name)
        if nt and nt[0] != res.name:
            saved.append((res, res.name))
            res.name = nt[0]
    return saved


def amber_label(cfg):
    """What the run logs as its system (the cluster profiles learn the speeds of each kind apart)."""
    gb = implicit(cfg)
    if gb:
        return f"Amber topology, generalized Born implicit solvent ({gb['model']} = Amber igb={GB_MODELS[gb['model']][0]})"
    return "Amber topology, explicit solvent (PME)"


def gb_description(cfg, prmtop):
    """The implicit-solvent line of a run's log: the model, the radii set of the topology, salt, dielectrics."""
    gb = implicit(cfg)
    igb, radii = GB_MODELS[gb["model"]]
    have = radius_set(" ".join(read_parm7(cfg["topology"], {"RADIUS_SET"}).get("RADIUS_SET", [])))
    nts = [r for r in prmtop.topology.residues() if nucleotide_name(r.name)]
    return (f"{gb['model']} (igb={igb}), the topology's radii {have or 'of an unnamed set'} (the model's: {radii}), "
            f"salt {gb['salt']:g} M (kappa {sander_kappa(gb['salt']):.5f}/nm, as sander computes it), dielectric "
            f"{gb['solute_dielectric']:g} inside, {gb['solvent_dielectric']:g} outside, "
            + ("the ACE surface-area term" if gb.get("sa") else "no surface-area term")
            + (f"; {len(nts)} nucleotides under their standard names for OpenMM's GBn2 parameters"
               if gb["model"] == "GBn2" and nts else ""))


def build_system(cfg, prmtop, constraints, rigid, energy_only=False, log=None):
    """The OpenMM system of the Amber topology: PME with the step's cutoff, or (implicit solvent) the step's
    generalized Born model on a topology without a box; ``energy_only``: as sander's single point compares it (a
    tight Ewald tolerance; no cutoff and no surface-area term in implicit solvent)."""
    mm, app, unit = _openmm()
    periodic = prmtop.topology.getPeriodicBoxVectors() is not None
    gb = implicit(cfg)
    kw = {"nonbondedMethod": app.PME if periodic else app.NoCutoff,
          "constraints": app.HBonds if constraints else None, "rigidWater": rigid,
          "removeCMMotion": not energy_only}
    if gb:
        if periodic:
            raise RunError(f"{cfg['topology']} has a periodic box (a solvated system): implicit solvent needs the "
                           "topology without water and box (an Amber build with the water model 'none')")
        kw.update(implicitSolvent=getattr(app, gb["model"]), soluteDielectric=gb["solute_dielectric"],
                  solventDielectric=gb["solvent_dielectric"], implicitSolventKappa=sander_kappa(gb["salt"]),
                  gbsaModel="ACE" if gb.get("sa") and not energy_only else None)
        if gb.get("nonbonded") == "CutoffNonPeriodic" and not energy_only:
            kw.update(nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=gb["cutoff"] / 10.0 * unit.nanometer)
    elif periodic:
        kw["nonbondedCutoff"] = cfg["cutoff"] / 10.0 * unit.nanometer
        kw["ewaldErrorTolerance"] = 1e-5 if energy_only else cfg["ewald_tol"]
    saved = standard_residue_names(prmtop.topology) if gb else []
    try:
        import warnings
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            system = prmtop.createSystem(**kw)
    finally:
        for res, name in saved:
            res.name = name
    for w in caught:
        if issubclass(w.category, (DeprecationWarning, PendingDeprecationWarning)):
            continue
        log_line(log, f"{TAG} note: OpenMM: {w.message}" + (
            " (the topology's radii are not those OpenMM takes as this model's own: see the radii set)"
            if "GB parameters" in str(w.message) else ""))
    loose = [i for i in range(system.getNumParticles())
             if system.getParticleMass(i).value_in_unit(unit.dalton) == 0 and not system.isVirtualSite(i)]
    if loose:
        names = [a for a in prmtop.topology.atoms()]
        first = names[loose[0]]
        raise RunError(f"{len(loose)} massless particles are not virtual sites (first: atom {loose[0] + 1}, "
                       f"{first.name} of {first.residue.name}): OpenMM makes extra points virtual sites only in "
                       f"water residues named {', '.join(WATER_RESIDUES)} with atoms named EP* / LP*; anything "
                       "else would stay fixed in space")
    return system


def force_groups(system):
    """Puts every force into a group of its own (up to 31); returns [(group, name)].  An
    AmoebaGeneralizedKirkwoodForce goes into the group of the AmoebaMultipoleForce: OpenMM computes the generalized
    Kirkwood energy with the multipoles' (the polarisation responds to the continuum), and reports it there."""
    forces = [system.getForce(k) for k in range(system.getNumForces())]
    kinds = [type(f).__name__ for f in forces]
    gk = "AmoebaGeneralizedKirkwoodForce" in kinds and "AmoebaMultipoleForce" in kinds
    multipole = min(kinds.index("AmoebaMultipoleForce"), 31) if gk else None
    out = []
    for k, f in enumerate(forces):
        g = multipole if gk and kinds[k] == "AmoebaGeneralizedKirkwoodForce" else min(k, 31)
        name = f.getName() or kinds[k]
        if gk and kinds[k] == "AmoebaMultipoleForce":
            name += " + AmoebaGeneralizedKirkwoodForce"
        f.setForceGroup(g)
        out.append((g, name))
    return out


def group_energies(context, groups):
    _mm, _app, unit = _openmm()
    out = []
    seen = set()
    for g, name in groups:
        if g in seen:
            continue
        seen.add(g)
        e = context.getState(getEnergy=True, groups={g}).getPotentialEnergy()
        out.append((name, e.value_in_unit(unit.kilocalorie_per_mole)))
    return out


# the warning tier of the reference check (MDATK-BUG-141): below the stop (``tol``, 1e-3 by default, which catches
# broken kernels and drivers but lets a subtle error through: 1e-3 of a water box's electrostatic energy is hundreds
# of kcal/mol, and one atom's force 5 kcal/mol/A off in 84,000 atoms moves the root-mean-square difference by 1e-3 of
# a 20 kcal/mol/A RMS force), differences that a correct mixed-precision GPU should not show are reported
REFERENCE_WARN = {"energy": 1e-5, "rms": 1e-4, "atom": 1e-3}


def reference_check(system, groups, context, xyz, box, tol, log):
    """Compares the energy of every force group, the total and the forces of ``context`` (the run platform, e.g.
    the GPU) with those of OpenMM's Reference platform (the CPU, double precision) for the same system and
    coordinates; logs both and stops when they differ by more than ``tol`` (relative; at least 0.01 kcal/mol for
    an energy, the total against the Reference total; the forces: root-mean-square difference over root-mean-square
    force).  Below that, warns (REFERENCE_WARN) when a group's energy differs by more than 1e-5 of it, the RMS force
    difference by more than 1e-4 of the RMS force, or the worst atom's force difference by more than 1e-3 of the
    RMS force (MDATK-BUG-141: that atom was logged, never checked)."""
    mm, _app, unit = _openmm()
    np = _numpy()
    started = time.time()
    ref = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    if box:
        ref.setPeriodicBoxVectors(*_box_nm(box))
    ref.setPositions(_vec_nm(xyz))
    run_e, ref_e = group_energies(context, groups), group_energies(ref, groups)
    force_unit = unit.kilocalorie_per_mole / unit.angstrom
    f_run = np.asarray(context.getState(getForces=True).getForces(asNumpy=True).value_in_unit(force_unit))
    f_ref = np.asarray(ref.getState(getForces=True).getForces(asNumpy=True).value_in_unit(force_unit))
    name = context.getPlatform().getName()
    log_line(log, f"{TAG} reference check: {name} against Reference (CPU, double precision), relative tolerance "
                  f"{tol:g} (kcal/mol):")
    bad, warn = [], []
    for (label, e), (_label, r) in zip(run_e, ref_e):
        diff = e - r
        log_line(log, f"{TAG} check {label}: {name} {e:.4f}, Reference {r:.4f}, difference {diff:+.4f}")
        if not abs(diff) <= max(0.01, tol * abs(r)):
            bad.append(label)
        elif not abs(diff) <= max(0.01, REFERENCE_WARN["energy"] * abs(r)):
            warn.append(f"{label} differs by {abs(diff) / abs(r):.1e} of its energy")
    total_run, total_ref = sum(e for _l, e in run_e), sum(r for _l, r in ref_e)
    log_line(log, f"{TAG} check total: {name} {total_run:.4f}, Reference {total_ref:.4f}, difference "
                  f"{total_run - total_ref:+.4f}")
    if not abs(total_run - total_ref) <= max(0.01, tol * abs(total_ref)):  # (not the groups' sum of sizes: 141)
        bad.append("total")
    rms_ref = float(np.sqrt((f_ref ** 2).sum(1).mean()))
    rms_diff = float(np.sqrt(((f_run - f_ref) ** 2).sum(1).mean()))
    worst = float(np.sqrt(((f_run - f_ref) ** 2).sum(1)).max())
    rel = rms_diff / rms_ref if rms_ref > 0 else 0.0
    log_line(log, f"{TAG} check forces: root-mean-square difference {rms_diff:.3e} kcal/mol/A ({rel:.2e} of the "
                  f"root-mean-square force {rms_ref:.3f}), largest {worst:.3e}")
    if not (math.isfinite(rel) and rel <= tol):
        bad.append("forces")
    else:
        if rel > REFERENCE_WARN["rms"]:
            warn.append(f"the root-mean-square force difference is {rel:.1e} of the root-mean-square force")
        if rms_ref > 0 and worst > REFERENCE_WARN["atom"] * rms_ref:
            warn.append(f"one atom's force differs by {worst:.3e} kcal/mol/A, {worst / rms_ref:.1e} of the "
                        "root-mean-square force")
    if bad:
        raise RunError(f"the {name} platform's {', '.join(bad)} differ from the Reference platform's by more than "
                       f"{tol:g} (see the check lines of the setup log): OpenMM's {name} code may be wrong for "
                       "this system with this OpenMM version; try another OpenMM build, or precision double")
    for text in warn:  # below the stop: reported, the run goes on
        log_line(log, f"{TAG} reference check: WARNING: {text} (more than a correct {name} platform should give; "
                      "the step stops above the tolerance)")
    log_line(log, f"{TAG} reference check: passed" + (f" with {len(warn)} warning(s)" if warn else "")
             + f" ({time.time() - started:.0f} s)")


def hydrogen_masses(prmtop, system):
    """Mean mass of the hydrogens outside water (Da), or None without any."""
    _mm, _app, unit = _openmm()
    masses = [system.getParticleMass(a.index).value_in_unit(unit.dalton) for a in prmtop.topology.atoms()
              if a.element is not None and a.element.symbol == "H" and a.residue.name not in WATER_RESIDUES]
    return sum(masses) / len(masses) if masses else None


def platform_and_properties(cfg):
    mm, _app, _unit = _openmm()
    name = cfg["platform"]
    try:
        platform = mm.Platform.getPlatformByName(name)
    except Exception:  # noqa: BLE001 - OpenMM raises a plain Exception
        have = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
        raise RunError(f"OpenMM has no {name} platform here (it has: {', '.join(have)}); for CUDA load the "
                       "OpenMM module built for CUDA on a GPU node") from None
    props = {}
    if name in ("CUDA", "OpenCL", "HIP"):
        props["Precision"] = cfg["precision"]
        if cfg.get("device_index"):
            props["DeviceIndex"] = cfg["device_index"]
    elif name == "CPU" and cfg.get("threads"):
        props["Threads"] = str(cfg["threads"])
    return platform, props


def device_name(platform, context):
    name = platform.getName()
    for key in ("DeviceName", "CudaDeviceName", "OpenCLDeviceName"):
        try:
            value = platform.getPropertyValue(context, key)
        except Exception:  # noqa: BLE001
            continue
        if value:
            return value.strip()
    if name in ("CPU", "Reference"):
        try:
            with open("/proc/cpuinfo", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("model name"):
                        return line.split(":", 1)[1].strip()
        except OSError:
            pass
    return name


def positional_force(system, atoms, ref_xyz, weight, periodic):
    """Amber's positional restraints (E = restraint_wt * |x - x_ref|², kcal/mol/Å²) on ``atoms``."""
    mm, _app, _unit = _openmm()
    expr = ("k_posres*periodicdistance(x, y, z, x0, y0, z0)^2" if periodic
            else "k_posres*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    force = mm.CustomExternalForce(expr)
    force.setName("PositionalRestraints")
    force.addGlobalParameter("k_posres", weight * KCAL * 100.0)  # kcal/mol/A^2 -> kJ/mol/nm^2
    for name in ("x0", "y0", "z0"):
        force.addPerParticleParameter(name)
    for i in atoms:
        force.addParticle(i, [c / 10.0 for c in ref_xyz[i]])
    system.addForce(force)
    return force


def distance_force(system, restraints, periodic):
    """Amber's flat-bottom distance restraints (DISANG &rst) as a CustomBondForce."""
    mm, _app, _unit = _openmm()
    force = mm.CustomBondForce(FLAT_BOTTOM)
    force.setName("DistanceRestraints")
    for name in ("r1", "r2", "r3", "r4", "rk2", "rk3"):
        force.addPerBondParameter(name)
    for rec in restraints:
        force.addBond(rec["iat"][0], rec["iat"][1], [rec["r1"] / 10.0, rec["r2"] / 10.0, rec["r3"] / 10.0,
                                                     rec["r4"] / 10.0, rec["rk2"] * KCAL * 100.0,
                                                     rec["rk3"] * KCAL * 100.0])
    force.setUsesPeriodicBoundaryConditions(periodic)
    system.addForce(force)
    return force


def _vec_nm(xyz):
    mm, _app, unit = _openmm()
    return [mm.Vec3(x / 10.0, y / 10.0, z / 10.0) for x, y, z in xyz] * unit.nanometer


def _box_nm(box):
    mm, _app, unit = _openmm()
    return [mm.Vec3(*(c / 10.0 for c in v)) for v in box_vectors(*box)] * unit.nanometer


def _state_arrays(state, natom):
    _mm, _app, unit = _openmm()
    xyz = [tuple(10.0 * c for c in p) for p in state.getPositions().value_in_unit(unit.nanometer)]
    vel = None
    try:
        vel = [tuple(10.0 * c for c in v) for v in state.getVelocities().value_in_unit(unit.nanometer / unit.picosecond)]
    except Exception:  # noqa: BLE001 - a state without velocities
        vel = None
    vectors = state.getPeriodicBoxVectors()
    box = lengths_angles([tuple(10.0 * c for c in v) for v in vectors.value_in_unit(unit.nanometer)]) \
        if vectors is not None else None
    return xyz[:natom], vel, box


_CHAIN_IDS = "WXYZ" + "0123456789" + "ABCDEFGHIJKLMNOPQRSTUV" + "abcdefghijklmnopqrstuvwxyz"


def fit_pdb_numbers(lines):
    """PDB lines as OpenMM writes them, made readable past 9999 residues / 99999 atoms: OpenMM then writes residue
    numbers and atom serials in hexadecimal (10000 is 'A000') and, with its residue ids kept, repeats the ids of its
    water-box tiles - MDAnalysis merges such residues, other readers stop.  A chain whose residue numbers are not
    plain decimal numbers increasing along it is numbered 1, 2 ... again, in chains of at most 9999 residues (the
    first keeps its chain id, the next get ids no chain of the file has, with a TER between); atom serials past
    99999 wrap (then the CONECT records, which would point to the wrong atoms, are left out).  The order of the
    atoms never changes (a trajectory still fits); a file that needs none of this comes back unchanged.
    Returns (lines, note); note is '' when nothing changed."""
    atom_idx = [k for k, ln in enumerate(lines) if ln.startswith(("ATOM  ", "HETATM"))]
    if not atom_idx:
        return lines, ""

    def decimal(field):
        text = field.strip()
        return text.lstrip("-").isdigit()

    serial_over = any(not decimal(lines[k][6:11]) for k in atom_idx)
    # chains: runs of one chain id between TER records
    segment, seg_of, last_chain = 0, {}, None
    for k, ln in enumerate(lines):
        if ln.startswith("TER"):
            segment += 1
            last_chain = None
            continue
        if k in atom_idx:
            chain = ln[21]
            if last_chain is not None and chain != last_chain:
                segment += 1
            seg_of[k] = segment
            last_chain = chain
    renumber = set()
    previous, last_key = {}, {}
    for k in atom_idx:
        seg, field = seg_of[k], lines[k][22:27]
        key = (field, lines[k][17:21])
        if key == last_key.get(seg):
            continue
        last_key[seg] = key
        if not decimal(field[:4]) or field[4] != " ":
            renumber.add(seg)
            continue
        number = int(field[:4])
        if seg in previous and number <= previous[seg]:
            renumber.add(seg)
        previous[seg] = number
    if not renumber and not serial_over:
        return lines, ""
    used = {lines[k][21] for k in atom_idx}
    spare = (c for c in _CHAIN_IDS if c not in used)
    out, serial, new_chains = [], 0, []
    count, block, chain_of, last_key = {}, {}, {}, {}
    for k, ln in enumerate(lines):
        if ln.startswith("CONECT") and serial_over:
            continue
        if ln.startswith("TER"):
            out.append("TER" if serial_over or any(seg_of.get(j) in renumber for j in range(max(0, k - 1), k))
                       else ln)
            continue
        if k not in seg_of:
            out.append(ln)
            continue
        serial += 1
        seg = seg_of[k]
        if serial_over:
            ln = f"{ln[:6]}{serial % 100000:5d}{ln[11:]}"
        if seg in renumber:
            key = (ln[22:27], ln[17:21])
            if key != last_key.get(seg):
                last_key[seg] = key
                count[seg] = count.get(seg, 0) + 1
                b = (count[seg] - 1) // 9999
                if b != block.get(seg, 0):
                    block[seg] = b
                    chain_of[(seg, b)] = next(spare, ln[21])
                    new_chains.append(chain_of[(seg, b)])
                    out.append("TER")
            b = block.get(seg, 0)
            chain = chain_of.get((seg, b), ln[21])
            ln = f"{ln[:21]}{chain}{(count[seg] - 1) % 9999 + 1:4d} {ln[27:]}"
        out.append(ln)
    parts = []
    if renumber:
        parts.append(f"residues numbered again in {len(renumber)} chain(s) whose numbers OpenMM had written past 9999 "
                     "or repeated" + (f", continued in chains {', '.join(new_chains)}" if new_chains else ""))
    if serial_over:
        parts.append("atom serials past 99999 wrap (CONECT records left out)")
    note = "; ".join(parts)
    header = [k for k, ln in enumerate(out) if ln.startswith(("ATOM  ", "HETATM", "MODEL"))]
    out.insert(header[0] if header else 0, f"REMARK   1 MDATK: {note}"[:80])
    return out, note


def write_pdb(path, topology, xyz, box=None, strip=None, keep_ids=False):
    """The coordinates as a PDB (``strip``: atom indices left out; ``keep_ids``: the topology's chain ids and residue
    numbers, as an AMOEBA system keeps those of its structure)."""
    _mm, app, unit = _openmm()
    positions = _vec_nm(xyz)
    if strip:
        modeller = app.Modeller(topology, positions)
        atoms = list(topology.atoms())
        modeller.delete([atoms[i] for i in strip])
        topology, positions = modeller.topology, modeller.positions
    if box:
        topology.setPeriodicBoxVectors(_box_nm(box))
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(topology, positions, fh, keepIds=keep_ids)
    with open(tmp, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    lines, note = fit_pdb_numbers(lines)
    if note:  # (a large system: OpenMM's numbers past 9999 / 99999 made readable)
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    os.replace(tmp, path)


def report_line(simulation, run, step, dof, mass, start_wall, start_step, dt):
    _mm, _app, unit = _openmm()
    st = simulation.context.getState(getEnergy=True)
    pe = st.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
    ke = st.getKineticEnergy().value_in_unit(unit.kilocalorie_per_mole)
    if not (math.isfinite(pe) and math.isfinite(ke)):
        raise RunError(f"{run['tag']}: the energy is not a number at step {step} (the system blew up: check the "
                       "minimisation, the time step and the restraints)")
    temp = 2.0 * ke * KCAL * 1000.0 / (dof * 8.314462618) if dof > 0 else 0.0
    # (a state lists OpenMM's default box also without periodic boundaries: implicit solvent has no volume)
    vectors = st.getPeriodicBoxVectors() if simulation.topology.getPeriodicBoxVectors() is not None else None
    extra = ""
    if vectors is not None:
        v = vectors.value_in_unit(unit.nanometer)
        volume = v[0][0] * v[1][1] * v[2][2]
        density = mass / 6.02214076e23 / (volume * 1e-21)
        extra = f"  {volume:10.3f}  {density:8.4f}"
    elapsed = time.time() - start_wall
    speed = ((step - start_step) * dt / 1000.0) / (elapsed / 86400.0) if elapsed > 0 and step > start_step else 0.0
    return (f"{step:12d}  {step * dt:12.3f}  {pe:16.4f}  {ke:14.4f}  {pe + ke:16.4f}  {temp:8.2f}{extra}"
            f"  {speed:9.2f}")


def _load_reference(cfg, run, natom):
    path = run.get("ref") or ""
    if not path:
        return None
    return read_coordinates(path, natom)[0]


def _start(simulation, run, natom, log):
    """Positions, box and velocities of a run that starts afresh."""
    mm, _app, unit = _openmm()
    xyz, vel, box = read_coordinates(run["input"], natom)
    if box:
        simulation.context.setPeriodicBoxVectors(*_box_nm(box))
    simulation.context.setPositions(_vec_nm(xyz))
    simulation.context.computeVirtualSites()
    if run["kind"] == "min":
        return
    if run["velocities"] == "continue":
        if vel is None:
            raise RunError(f"{run['input']} has no velocities to continue (use new velocities)")
        simulation.context.setVelocities([mm.Vec3(*(c / 10.0 for c in v)) for v in vel]
                                         * unit.nanometer / unit.picosecond)
        log_line(log, f"{TAG} velocities: continued from {run['input']}")
    elif run["tempi"] > 0:
        seed = run["seed"]
        if seed is None or seed < 0:
            simulation.context.setVelocitiesToTemperature(run["tempi"] * unit.kelvin)
        else:
            simulation.context.setVelocitiesToTemperature(run["tempi"] * unit.kelvin, seed)
        log_line(log, f"{TAG} velocities: new, {run['tempi']:g} K")
    else:
        simulation.context.setVelocities([mm.Vec3(0, 0, 0)] * simulation.system.getNumParticles()
                                         * unit.nanometer / unit.picosecond)
        log_line(log, f"{TAG} velocities: new, 0 K")


def _save_checkpoint(path, simulation, frames):
    """The run's state at the current step and the trajectory frames written up to it (flushed to disk
    first, so a run continued from the checkpoint finds them)."""
    mm, _app, _unit = _openmm()
    for reporter in simulation.reporters:
        out = getattr(reporter, "_out", None)
        if out is not None:
            out.flush()
            os.fsync(out.fileno())
        elif hasattr(reporter, "flush"):
            reporter.flush()
    state = simulation.context.getState(getPositions=True, getVelocities=True, getParameters=True,
                                        enforcePeriodicBox=False)
    data = {"step": simulation.currentStep, "frames": frames, "time_ps": state.getTime()._value,
            "state": mm.XmlSerializer.serialize(state)}
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(data, fh)
    os.replace(tmp, path)


def _resume(path, simulation, log):
    mm, _app, _unit = _openmm()
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    state = mm.XmlSerializer.deserialize(data["state"])
    simulation.context.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())
    simulation.context.setPositions(state.getPositions())
    simulation.context.setVelocities(state.getVelocities())
    simulation.context.setTime(state.getTime())
    for key, value in state.getParameters().items():
        try:
            simulation.context.setParameter(key, value)
        except Exception:  # noqa: BLE001 - a parameter this context has not got
            pass
    simulation.currentStep = int(data["step"])
    log_line(log, f"{TAG} resumed: from the checkpoint at step {data['step']} ({data['frames']} trajectory frames)")
    return int(data["step"]), int(data["frames"])


def check_xtc(cfg):
    """Stops at once (before a setup or a minimisation has run) when the step writes XTC trajectories and this
    OpenMM cannot."""
    _mm, app, _unit = _openmm()
    if any((r.get("dcd") or "").lower().endswith(".xtc") for r in cfg.get("runs", [])) and not hasattr(app, "XTCFile"):
        raise RunError(xtc_missing())


def run_stage(cfg, tag):
    mm, app, unit = _openmm()
    runs = {r["tag"]: r for r in cfg["runs"]}
    if tag not in runs:
        raise RunError(f"no run {tag} (the step has: {', '.join(runs)})")
    run = runs[tag]
    check_xtc(cfg)
    out, chk, dcd = run["out"], run["chk"], run.get("dcd") or ""  # (dcd: the run's trajectory, DCD or XTC)
    resuming = bool(cfg.get("resume")) and run["kind"] == "md" and os.path.isfile(chk)
    note = ""
    if resuming:
        try:
            with open(chk, encoding="utf-8") as fh:
                saved = json.load(fh)
            if dcd and traj_frames(dcd) < int(saved["frames"]):
                note = (f"{TAG} restarted: {dcd} has fewer frames than the checkpoint recorded "
                        f"({traj_frames(dcd)} < {saved['frames']}); the run starts again")
                resuming = False
        except (OSError, ValueError, KeyError) as exc:
            note = f"{TAG} restarted: the checkpoint {chk} cannot be read ({exc}); the run starts again"
            resuming = False
    if not resuming:
        for path in (chk, dcd, run.get("rst7"), run["state"]):
            if path and os.path.exists(path):
                os.remove(path)
    log = open(out, "a" if resuming else "w", encoding="utf-8")
    if note:
        log_line(log, note)
    try:
        return _run(cfg, run, log, resuming)
    finally:
        log.close()


def _run(cfg, run, log, resuming):
    mm, app, unit = _openmm()
    md = run["kind"] == "md"
    amoeba = cfg.get("source") == "amoeba"
    log_line(log, f"{TAG} {cfg.get('version', '')} run {run['tag']}: {run['title']}")
    log_line(log, f"{TAG} openmm: {mm.__version__}")
    dt = run["dt"]
    if amoeba:
        a = cfg["amoeba"]
        topology, system, _residues, n_l = load_system(cfg, run["state"])
        natom = topology.getNumAtoms()
        periodic = topology.getPeriodicBoxVectors() is not None
        constraints = False
        log_line(log, f"{TAG} system: " + amoeba_label(a))
        log_line(log, f"{TAG} topology: {cfg['topology']}")
        log_line(log, f"{TAG} atoms: {natom}")
        if n_l:
            log_line(log, f"{TAG} L nucleotides: {n_l} (the D templates; mirror check passed)")
        log_line(log, f"{TAG} polarization: " + (f"mutual, converged to {a['induced_eps']:g} D (the RMS change of the "
                                                  "induced dipoles between iterations)" if a["polarization"] == "mutual"
                                                  else "extrapolated (OPT)"))
        if md and dt > 0.0010001 and not a.get("mts"):
            raise RunError(f"{run['tag']}: AMOEBA runs flexible, without constraints: dt above 1 fs needs multiple "
                           "time stepping (the step's 'Multiple time stepping')")
        if md and dt > 0.0020001:
            raise RunError(f"{run['tag']}: dt = {dt * 1000:g} fs: AMOEBA runs at most 2 fs (with multiple time "
                           "stepping)")
    else:
        prmtop = app.AmberPrmtopFile(cfg["topology"])
        topology = prmtop.topology
        natom = topology.getNumAtoms()
        periodic = topology.getPeriodicBoxVectors() is not None
        constraints = md and run["constraints"]
        gb = implicit(cfg)
        log_line(log, f"{TAG} system: " + amber_label(cfg))
        system = build_system(cfg, prmtop, constraints, rigid=constraints, log=log)
        h_mass = hydrogen_masses(prmtop, system)
        hmr = h_mass is not None and h_mass > 2.0
        if gb:
            log_line(log, f"{TAG} implicit solvent: " + gb_description(cfg, prmtop))
        log_line(log, f"{TAG} topology: {cfg['topology']}")
        log_line(log, f"{TAG} atoms: {natom}")
        n_virtual = sum(1 for i in range(system.getNumParticles()) if system.isVirtualSite(i))
        log_line(log, f"{TAG} virtual sites: {n_virtual}")
        log_line(log, f"{TAG} hmr: {'yes' if hmr else 'no'}"
                 + (f" (mean hydrogen mass {h_mass:.3f} Da)" if h_mass else ""))
        names = {type(system.getForce(k)).__name__ for k in range(system.getNumForces())}
        if "CustomNonbondedForce" in names:
            log_line(log, f"{TAG} lennard-jones: the topology's A/B table (off-diagonal pairs) as a "
                          "CustomNonbondedForce")
        with open(cfg["topology"], encoding="utf-8", errors="replace") as fh:
            c4 = any(line.startswith("%FLAG LENNARD_JONES_CCOEF") for line in fh)
        if c4:
            log_line(log, f"{TAG} 12-6-4: LENNARD_JONES_CCOEF applied (C/r^4 term)")
        if md:
            if dt > 0.001 and not constraints:
                raise RunError(f"{run['tag']}: a time step above 1 fs needs the bonds to hydrogen constrained")
            if dt > 0.0025 and not hmr:
                raise RunError(f"{run['tag']}: dt = {dt * 1000:g} fs needs hydrogen mass repartitioning, which the "
                               "topology has not got")
    mtop = None
    if run.get("posres") or (amoeba and run.get("distres")):
        mtop = MaskTopology.from_pdb(cfg["topology"]) if amoeba else MaskTopology.from_parm7(cfg["topology"])
    ref = None
    if run.get("posres"):
        atoms = [i for i in mask_select(run["posres_mask"], mtop) if system.getParticleMass(i)._value > 0]
        if not atoms:
            raise RunError(f"{run['tag']}: the restraint mask {run['posres_mask']} selects no atom")
        ref = _load_reference(cfg, run, natom)
        if ref is None:
            ref = read_coordinates(run["input"], natom)[0]
        positional_force(system, atoms, ref, run["posres_wt"], periodic)
        log_line(log, f"{TAG} positional restraints: {len(atoms)} atoms ({run['posres_mask']}), "
                      f"{run['posres_wt']:g} kcal/mol/A^2, reference {run.get('ref') or run['input']}")
    if run.get("distres"):
        restraints = read_disang(cfg["disang"])
        if amoeba:
            restraints = map_disang(restraints, disang_identities(cfg["disang"]), mtop, cfg["disang"])
        for rec in restraints:
            if max(rec["iat"]) >= natom:
                raise RunError(f"{cfg['disang']}: atom {max(rec['iat']) + 1} is not in the topology ({natom} atoms)")
        distance_force(system, restraints, periodic)
        log_line(log, f"{TAG} distance restraints: {len(restraints)} from {cfg['disang']}"
                 + (" (atoms by the residue numbers and names of its comments)" if amoeba else ""))
    temp0 = run["temp0"]
    baro_temperature = ""  # the context parameter of the barostat's temperature (follows a ramp)
    if md and run["ensemble"] == "npt":
        if not periodic:
            raise RunError(f"{run['tag']}: constant pressure needs a periodic box (implicit solvent has none: run "
                           "the stage at constant volume, NVT)")
        # (the Monte Carlo acceptance divides by kT: a ramp from 0 K starts the barostat at 1 K)
        start_t = max(run["tempi"] if run["ramp"] else temp0, 1.0)
        if run["ntp"] == "2":
            baro = mm.MonteCarloAnisotropicBarostat(mm.Vec3(*[run["pres0"]] * 3) * unit.bar, start_t * unit.kelvin,
                                                    True, True, True, run["mcbarint"])
            baro_temperature = mm.MonteCarloAnisotropicBarostat.Temperature()
        else:
            baro = mm.MonteCarloBarostat(run["pres0"] * unit.bar, start_t * unit.kelvin, run["mcbarint"])
            baro_temperature = mm.MonteCarloBarostat.Temperature()
        if run["seed"] is not None and run["seed"] >= 0:
            baro.setRandomNumberSeed(run["seed"])
        system.addForce(baro)
    groups = amoeba_groups(system, md and dt > 0.0010001) if amoeba else force_groups(system)
    integration = ""
    if md:
        start_t = run["tempi"] if run["ramp"] else temp0
        if amoeba and dt > 0.0010001:
            integrator, substeps = mts_integrator(run, cfg["amoeba"], groups, start_t)
            slow = ("AmoebaMultipoleForce, AmoebaGeneralizedKirkwoodForce, AmoebaVdwForce and AmoebaWcaDispersionForce"
                    if gk_solvent(cfg["amoeba"]) else "AmoebaMultipoleForce and AmoebaVdwForce")
            integration = (f"MTS Langevin (BAOAB-RESPA), {dt * 1000:g} fs: {slow} "
                           f"every {dt * 1000:g} fs, the other forces every {dt * 1000 / substeps:g} fs")
        else:
            integrator = mm.LangevinMiddleIntegrator(start_t * unit.kelvin, run["gamma_ln"] / unit.picosecond,
                                                     dt * unit.picosecond)
            integration = f"Langevin middle, {dt * 1000:g} fs"
            if run["tol"] and not amoeba:
                integrator.setConstraintTolerance(run["tol"])
        if run["seed"] is not None and run["seed"] >= 0:
            integrator.setRandomNumberSeed(run["seed"])
    else:
        integrator = mm.VerletIntegrator(0.001 * unit.picosecond)
    platform, props = platform_and_properties(cfg)
    simulation = app.Simulation(topology, system, integrator, platform, props)
    context = simulation.context
    log_line(log, f"{TAG} platform: {platform.getName()}")
    log_line(log, f"{TAG} device: {device_name(platform, context)}")
    if platform.getName() in ("CUDA", "OpenCL", "HIP"):
        log_line(log, f"{TAG} precision: {cfg['precision']}")
    log_line(log, f"{TAG} constraints: {'HBonds, rigid water' if constraints else 'none, flexible water'}")
    if amoeba and not periodic:
        log_line(log, f"{TAG} cutoff: none, no periodic box" + (" (generalized Kirkwood implicit solvent)"
                                                                 if gk_solvent(cfg["amoeba"]) else ""))
    elif amoeba:
        log_line(log, f"{TAG} cutoff: real-space electrostatics {cfg['amoeba']['elec_cutoff']:g} A, van der Waals "
                      f"{cfg['amoeba']['vdw_cutoff']:g} A" + (", PME" if periodic else ", no periodic box"))
    elif implicit(cfg):
        gb = implicit(cfg)
        log_line(log, f"{TAG} cutoff: " + (f"{gb['cutoff']:g} A, no periodic box (CutoffNonPeriodic: Coulomb shifted "
                                           "to zero at the cutoff, as OpenMM's reaction field with dielectric 1)"
                                           if gb.get("nonbonded") == "CutoffNonPeriodic" else "none, no periodic box"))
    else:
        log_line(log, f"{TAG} cutoff: {cfg['cutoff']:g} A" + (", PME" if periodic else ", no periodic box"))
    if integration:
        log_line(log, f"{TAG} integrator: {integration}")
    start_step, frames = 0, 0
    if resuming:
        start_step, frames = _resume(run["chk"], simulation, log)
    else:
        _start(simulation, run, natom, log)
    log_line(log, f"{TAG} energies at the start (kcal/mol):")
    for name, e in group_energies(context, groups):
        log_line(log, f"{TAG} energy {name}: {e:.4f}")
    total_mass = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles()))
    if not md:
        before = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
        log_line(log, f"{TAG} minimisation: L-BFGS, at most {run['maxcyc'] or 'unlimited'} iterations, tolerance "
                      f"{run['min_tol']:g} kJ/mol/nm")
        wall = time.time()
        mm.LocalEnergyMinimizer.minimize(context, run["min_tol"] * unit.kilojoule_per_mole / unit.nanometer,
                                         run["maxcyc"])
        after = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
        if not math.isfinite(after):
            raise RunError(f"{run['tag']}: the minimisation ended with an energy that is not a number")
        log_line(log, f"{TAG} minimised: {before:.4f} -> {after:.4f} kcal/mol in {time.time() - wall:.1f} s")
        for name, e in group_energies(context, groups):
            log_line(log, f"{TAG} energy {name}: {e:.4f}")
    else:
        steps = run["steps"]
        log_line(log, f"{TAG} dt_ps: {dt:g}")
        log_line(log, f"{TAG} steps: {steps}")
        log_line(log, f"{TAG} ensemble: {run['ensemble'].upper()}, {integration.split(',')[0]} integrator, friction "
                      f"{run['gamma_ln']:g}/ps, " + (f"{run['tempi']:g} -> {temp0:g} K over {run['ramp_steps']} steps"
                                                    if run["ramp"] else f"{temp0:g} K")
                 + (f", Monte Carlo barostat {run['pres0']:g} bar every {run['mcbarint']} steps"
                    if run["ensemble"] == "npt" else ""))
        if run.get("dcd"):  # the trajectory, DCD or XTC: after a checkpoint the frames written after it are cut
            wrap = bool(run["iwrap"] and periodic)
            xtc = run["dcd"].lower().endswith(".xtc")
            append = resuming and os.path.isfile(run["dcd"])
            if append:
                frames = truncate_trajectory(run["dcd"], frames)
            if xtc:
                simulation.reporters.append(XTCFrames(run["dcd"], run["ntwx"], append=append, wrap=wrap))
            elif append:
                simulation.reporters.append(app.DCDReporter(run["dcd"], run["ntwx"], append=True,
                                                            enforcePeriodicBox=wrap))
            else:
                simulation.reporters.append(app.DCDReporter(run["dcd"], run["ntwx"], enforcePeriodicBox=wrap))
            log_line(log, f"{TAG} trajectory: {run['dcd']} ({'XTC' if xtc else 'DCD'}), a frame every {run['ntwx']} "
                          "steps" + (f", continued after frame {frames}" if append else ""))
        dof = 3 * sum(1 for i in range(system.getNumParticles()) if system.getParticleMass(i)._value > 0) \
            - system.getNumConstraints() - 3
        log_line(log, f"{TAG} report: {'step':>6s}  {'time (ps)':>12s}  {'E_pot (kcal/mol)':>16s}  "
                      f"{'E_kin':>14s}  {'E_total':>16s}  {'T (K)':>8s}"
                 + (f"  {'V (nm3)':>10s}  {'g/cm3':>8s}" if periodic else "") + f"  {'ns/day':>9s}")
        wall = time.time()
        step = start_step
        ramp_every = 100

        def next_mark(at, every):
            return (at // every + 1) * every if every > 0 else steps

        while step < steps:
            target = min(steps, next_mark(step, run["ntpr"]), next_mark(step, run["ntwr"]))
            if run["ramp"] and step < run["ramp_steps"]:
                target = min(target, next_mark(step, ramp_every), run["ramp_steps"])
                frac = (step + 0.5 * (target - step)) / run["ramp_steps"]
                t_now = run["tempi"] + (temp0 - run["tempi"]) * min(1.0, frac)
            else:
                t_now = temp0
            set_temperature(integrator, t_now)
            if baro_temperature:
                context.setParameter(baro_temperature, max(t_now, 1.0))
            simulation.step(target - step)
            step = target
            if step % run["ntpr"] == 0 or step == steps:
                log_line(log, f"{TAG} report: " + report_line(simulation, run, step, dof, total_mass, wall,
                                                              start_step, dt))
            if step % run["ntwr"] == 0 and step < steps:
                _save_checkpoint(run["chk"], simulation, step // run["ntwx"] if run.get("dcd") else 0)
        elapsed = time.time() - wall
        done = steps - start_step
        if done > 0 and elapsed > 0:
            ns = done * dt / 1000.0
            log_line(log, f"{TAG} speed: {ns / (elapsed / 86400.0):.3f} ns/day = {elapsed / ns:.2f} s/ns "
                          f"({done} steps in {elapsed:.1f} s)")
        for name, e in group_energies(context, groups):
            log_line(log, f"{TAG} energy {name}: {e:.4f}")
    state = context.getState(getPositions=True, getVelocities=md, getParameters=True, enforcePeriodicBox=False)
    with open(run["state"] + ".part", "w", encoding="utf-8") as fh:
        fh.write(mm.XmlSerializer.serialize(state))
    os.replace(run["state"] + ".part", run["state"])
    xyz, vel, box = _state_arrays(state, natom)
    if not periodic:  # (a state lists OpenMM's default box even without periodic boundaries)
        box = None
    if run.get("rst7"):
        write_rst7(run["rst7"], xyz, vel if md else None, box, state.getTime().value_in_unit(unit.picosecond),
                   title=f"MDATK OpenMM {run['tag']}")
    if run.get("pdb"):
        write_pdb(run["pdb"], topology, xyz, box, keep_ids=amoeba)
    if os.path.isfile(run["chk"]):
        os.remove(run["chk"])
    log_line(log, f"{TAG} wrote: " + ", ".join(x for x in (run.get("rst7"), run["state"]) if x)
             + (f", {run['dcd']}" if run.get("dcd") else "")
             + (f", {run['pdb']}" if run.get("pdb") else ""))
    log_line(log, FINISHED)
    return 0


# ------------------------------------------------------------------------------------------ AMOEBA
AMOEBA_FORCEFIELD = "amoeba2018.xml"  # OpenMM's AMOEBA 2018 (Tinker's amoebabio18.prm), with AMOEBA03 water
AMOEBA_GK_FORCEFIELD = "amoeba2018_gk.xml"  # generalized Kirkwood and WCA dispersion for amoeba2018.xml's types
# the single-ion residues of amoeba2018.xml, as OpenMM's Modeller and this helper name them (the templates match by
# element: Cl, Br as written there or CL, BR), with their charge and element; Sr2+ and Ba2+ came with OpenMM 8.4
ION_CHARGES = {"LI": 1, "NA": 1, "K": 1, "RB": 1, "CS": 1, "MG": 2, "CA": 2, "ZN": 2, "SR": 2, "BA": 2,
               "F": -1, "CL": -1, "BR": -1, "I": -1}
ION_ELEMENTS = {"LI": "Li", "NA": "Na", "K": "K", "RB": "Rb", "CS": "Cs", "MG": "Mg", "CA": "Ca", "ZN": "Zn",
                "SR": "Sr", "BA": "Ba", "F": "F", "CL": "Cl", "BR": "Br", "I": "I"}
ION_LABELS = {k: v + ("+" if q == 1 else "2+" if q == 2 else "-") for k, v in ION_ELEMENTS.items()
              for q in (ION_CHARGES[k],)}
AMOEBA_ION_NAMES = tuple(ION_CHARGES)  # residue names OpenMM's Modeller and this helper give ions
# the salts of the step's 'Salt' (cation, anion): every monovalent cation and anion of amoeba2018.xml
SALTS = {f"{ION_ELEMENTS[c]}{ION_ELEMENTS[a]}": (c, a) for c in ("NA", "K", "LI", "RB", "CS")
         for a in ("CL", "F", "BR", "I")}
WATER_NAMES = ("HOH", "WAT")
# force groups of an AMOEBA system: the energy report and the multiple-time-step splitting (the slow multipole and
# van der Waals forces in the outer step, the rest in the inner one); generalized Kirkwood goes with the multipoles
# (OpenMM computes it with them) and the WCA dispersion of the continuum is slow as well
G_VALENCE, G_VDW, G_MULTIPOLE, G_POSRES, G_DISTRES, G_WCA = 0, 1, 2, 3, 4, 5
GROUP_LABELS = {G_VALENCE: "AMOEBA valence terms", G_VDW: "AmoebaVdwForce", G_MULTIPOLE: "AmoebaMultipoleForce",
                G_POSRES: "PositionalRestraints", G_DISTRES: "DistanceRestraints", G_WCA: "AmoebaWcaDispersionForce"}
SLOW_GROUPS = (G_MULTIPOLE, G_VDW, G_WCA)
BOHR_NM = 0.052917720859  # the Bohr radius OpenMM's Tinker conversion used for amoeba2018.xml (CODATA 2006)
# AMOEBA14 water (Laury, Wang, Pande, Head-Gordon and Ponder, J. Phys. Chem. B 2015, 119, 9423): the published
# parameters of the paper's Table 1, in the format of Tinker's params/water14.prm (TinkerTools/tinker, release branch),
# whose lines these are.  tests/test_openmm_amoeba.py checks every number against Table 1 as transcribed from the
# paper, the units and the quadrupole convention (traceless Buckingham, e bohr^2) against its Table 2, and the
# functional form of its eqs 2-5 against amoeba2018.xml's global settings (bond / angle anharmonicity, BUFFERED-14-7
# vdW, radius type R-MIN, radius size DIAMETER: amoebabio18's), so only the water's own parameters change (set_water)
WATER14_PRM = """\
atom          1    1    O     "AMOEBA Water O"               8    15.995    2
atom          2    2    H     "AMOEBA Water H"               1     1.008    1
vdw           1               3.5791     0.1512
vdw           2               2.1176     0.0105     0.8028
bond          1    2          556.82     0.9565
angle         2    1    2      48.98     107.91
ureybrad      2    1    2      -8.62     1.5467
multipole     1   -2   -2              -0.42616
                                        0.00000    0.00000    0.06251
                                        0.17576
                                        0.00000   -0.23160
                                        0.00000    0.00000    0.05584
multipole     2    1    2               0.21308
                                       -0.10117    0.00000   -0.27171
                                        0.12283
                                        0.00000    0.08950
                                       -0.06989    0.00000   -0.21233
polarize      1               0.9200     0.3900      2
polarize      2               0.5390     0.3900      1
"""
# compound bonded terms that depend on angles and distances only (or on sin^2 of a dihedral): mirror-symmetric
EVEN_COMPOUND = ("AmoebaInPlaneAngleForce", "AmoebaOutOfPlaneBendForce", "AmoebaPiTorsionForce",
                 "AmoebaStretchBendForce")
PHASED_COMPOUND = ("AmoebaStretchTorsionForce", "AmoebaAngleTorsionForce")  # 1 + cos(n phi + phase)


def amoeba_force_name(force):
    """The name of one of amoeba2018's custom forces as OpenMM 8.4 and later give it: 8.3 and older name them
    without the "Force" (AmoebaBond, AmoebaPiTorsion, ...), with the same energy expressions."""
    name = force.getName()
    return name + "Force" if name.startswith("Amoeba") and not name.endswith("Force") else name


def tinker_water(text):
    """The water parameters of Tinker parameter lines (a water's atom, vdw, bond, angle, ureybrad, multipole and
    polarize records, as in water14.prm or amoebabio18.prm), in Tinker's units: {'O': {...}, 'H': {...},
    'bond': (k, r0), 'angle': (k, theta0), 'ureybrad': (k, r0)}."""
    lines = [ln.split("#", 1)[0].split() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln]
    types, classes, out = {}, {}, {"O": {}, "H": {}}
    k = 0
    while k < len(lines):
        ln = lines[k]
        key = ln[0].lower()
        if key == "atom":
            # atom TYPE CLASS SYMBOL "DESCRIPTION" ATOMIC-NUMBER MASS VALENCE
            tail = " ".join(ln).split('"')[-1].split()
            element = {8: "O", 1: "H"}.get(int(tail[0]))
            if element:
                types[int(ln[1])] = element
                classes[int(ln[2])] = element
                out[element]["mass"] = float(tail[1])
        elif key == "vdw":
            el = classes[int(ln[1])]
            out[el]["radius"], out[el]["epsilon"] = float(ln[2]), float(ln[3])
            out[el]["reduction"] = float(ln[4]) if len(ln) > 4 else 0.0
        elif key in ("bond", "ureybrad"):
            out[key] = (float(ln[-2]), float(ln[-1]))
        elif key == "angle":
            out[key] = (float(ln[4]), float(ln[5]))
        elif key == "multipole":
            el = types[int(ln[1])]
            values = [float(ln[-1])] + [float(x) for row in lines[k + 1:k + 5] for x in row]
            if len(values) != 10:
                raise RunError(f"multipole {ln[1]}: expected 1 + 3 + 6 values, got {len(values)}")
            out[el]["multipole"] = values
            k += 4
        elif key == "polarize":
            el = types[int(ln[1])]
            out[el]["polarize"] = (float(ln[2]), float(ln[3]))
        k += 1
    for el in ("O", "H"):
        missing = [x for x in ("mass", "radius", "epsilon", "multipole", "polarize") if x not in out[el]]
        if missing:
            raise RunError(f"Tinker water parameters: {el} has no {', '.join(missing)}")
    if not all(x in out for x in ("bond", "angle", "ureybrad")):
        raise RunError("Tinker water parameters: bond, angle and ureybrad are needed")
    return out


def water_parameters(tinker):
    """Tinker water parameters in OpenMM's units and conventions, as OpenMM's Tinker conversion writes them
    (amoeba2018.xml): vdW sigma = half the R-min diameter (radiussize DIAMETER) in nm, epsilon in kJ/mol; the
    dipole in e nm (Bohr 0.052917720859 nm); the traceless quadrupole times 1/3 (Tinker's prm files hold three
    times the values the energy uses) in e nm^2, the lower triangle xx; yx yy; zx zy zz as a full 3x3 matrix;
    polarisability in nm^3, the Thole damping factor polarisability^(1/6); the bond in nm with k in kJ/mol/nm^2
    (the anharmonic AmoebaBondForce takes Tinker's k as it is); the angle in degrees with k times (pi/180)^2 in
    kJ/mol/deg^2; the Urey-Bradley term a HarmonicBondForce, k doubled (Tinker: k (r - r0)^2, OpenMM: k/2)."""
    out = {}
    for el in ("O", "H"):
        t = tinker[el]
        q, dx, dy, dz, qxx, qyx, qyy, qzx, qzy, qzz = t["multipole"]
        f2 = BOHR_NM ** 2 / 3.0
        alpha, thole = t["polarize"]
        polarity = alpha * 1e-3
        out[el] = {"mass": t["mass"], "charge": q, "dipole": [x * BOHR_NM for x in (dx, dy, dz)],
                   "quadrupole": [x * f2 for x in (qxx, qyx, qzx, qyx, qyy, qzy, qzx, qzy, qzz)],
                   "polarity": polarity, "thole": thole, "damping": polarity ** (1.0 / 6.0),
                   "sigma": t["radius"] / 2.0 / 10.0, "epsilon": t["epsilon"] * KCAL,
                   "reduction": t["reduction"] or 1.0}  # (no reduction: the site on the atom, as OpenMM writes it)
    k, r0 = tinker["bond"]
    out["bond"] = (r0 / 10.0, k * KCAL * 100.0)
    k, theta0 = tinker["angle"]
    out["angle"] = (theta0, k * KCAL * (math.pi / 180.0) ** 2)
    k, r0 = tinker["ureybrad"]
    out["ureybrad"] = (r0 / 10.0, 2.0 * k * KCAL * 100.0)
    return out


def _value(x):
    return getattr(x, "_value", x)


def waters(topology):
    """[(O, H1, H2)] atom indices of the water residues (HOH / WAT with one O and two H)."""
    out = []
    for res in topology.residues():
        if res.name not in WATER_NAMES:
            continue
        o = [a.index for a in res.atoms() if a.element is not None and a.element.symbol == "O"]
        h = [a.index for a in res.atoms() if a.element is not None and a.element.symbol == "H"]
        if len(o) == 1 and len(h) == 2 and len(list(res.atoms())) == 3:
            out.append((o[0], h[0], h[1]))
    return out


def set_water(system, topology, params):
    """Gives every water of an AMOEBA system (built with amoeba2018's AMOEBA03 water) the parameters ``params``
    (water_parameters): masses, multipoles and polarisabilities (the local frames stay: bisector on O,
    z-then-x on H in both models), van der Waals types and H reduction, the O-H bonds, the H-O-H angle and the
    Urey-Bradley H-H term.  Returns the number of waters."""
    mm, _app, _unit = _openmm()
    wat = waters(topology)
    if not wat:
        return 0
    element = {}
    for o, h1, h2 in wat:
        element[o], element[h1], element[h2] = "O", "H", "H"
    for i, el in element.items():
        system.setParticleMass(i, params[el]["mass"])
    new_types = {}
    for force in system.getForces():
        if isinstance(force, mm.AmoebaMultipoleForce):
            for i, el in element.items():
                p = force.getMultipoleParameters(i)
                w = params[el]
                force.setMultipoleParameters(i, w["charge"], w["dipole"], w["quadrupole"], p[3], p[4], p[5], p[6],
                                             w["thole"], w["damping"], w["polarity"])
        elif isinstance(force, mm.AmoebaVdwForce):
            typed = force.getNumParticleTypes() > 0
            if typed:
                for el in ("O", "H"):
                    new_types[el] = force.addParticleType(params[el]["sigma"], params[el]["epsilon"])
            for i, el in element.items():
                p = list(force.getParticleParameters(i))
                w = params[el]
                p[1], p[2], p[3] = w["sigma"], w["epsilon"], w["reduction"]
                if typed:
                    p[5] = new_types[el]
                force.setParticleParameters(i, *p)
        elif isinstance(force, mm.CustomBondForce) and amoeba_force_name(force) == "AmoebaBondForce":
            names = [force.getPerBondParameterName(j) for j in range(force.getNumPerBondParameters())]
            for k in range(force.getNumBonds()):
                a, b, values = force.getBondParameters(k)
                if a in element and b in element:
                    values = list(values)
                    values[names.index("r0")], values[names.index("k")] = params["bond"]
                    force.setBondParameters(k, a, b, values)
        elif isinstance(force, mm.CustomAngleForce) and amoeba_force_name(force) == "AmoebaAngleForce":
            names = [force.getPerAngleParameterName(j) for j in range(force.getNumPerAngleParameters())]
            for k in range(force.getNumAngles()):
                a, b, c, values = force.getAngleParameters(k)
                if a in element and b in element and c in element:
                    values = list(values)
                    values[names.index("theta0")], values[names.index("k")] = params["angle"]
                    force.setAngleParameters(k, a, b, c, values)
        elif isinstance(force, mm.HarmonicBondForce):  # amoeba2018's Urey-Bradley terms
            for k in range(force.getNumBonds()):
                a, b, _r0, _k = force.getBondParameters(k)
                if element.get(a) == "H" and element.get(b) == "H":
                    force.setBondParameters(k, a, b, *params["ureybrad"])
    return len(wat)


def _even_phase(phase):
    return abs(math.sin(_value(phase))) < 1e-6


def mirror_problems(system, atoms):
    """Why the energy of the ``atoms``' terms in ``system`` could change when they are mirrored ([] when nothing here
    says so): a multipole with a chirality (y-axis) atom or y components (the dipole's y, the quadrupole's xy and
    yz change sign in a mirrored local frame), a torsion (also a stretch- or angle-torsion term) with a phase
    other than 0 or 180 degrees, a torsion-torsion grid term, or a force of a kind not known here.  Bonds, angles,
    Urey-Bradley and van der Waals terms depend on distances and angles only; in-plane and out-of-plane bending,
    pi-torsions (sin^2) and stretch-bend are taken by their names (EVEN_COMPOUND: amoeba2018's forms), and the
    implicit-solvent forces of amoeba2018_gk.xml take scalars per atom.  What a name or a scalar cannot show - a
    force-field file that changed one of those forms under the same name - the numeric check at setup does
    (mirror_energy_check: the structure and its mirror image, energies by force and forces; MDATK-BUG-140)."""
    mm, _app, _unit = _openmm()
    atoms = set(atoms)
    out = []
    if not atoms:
        return out

    def touches(particles):
        return any(p in atoms for p in particles)

    symmetric = (mm.HarmonicBondForce, mm.HarmonicAngleForce, mm.CustomBondForce, mm.CustomAngleForce,
                 mm.AmoebaVdwForce, mm.CMMotionRemover, mm.AmoebaGeneralizedKirkwoodForce, mm.AmoebaWcaDispersionForce)
    for force in system.getForces():
        kind, name = type(force).__name__, force.getName()
        if isinstance(force, mm.AmoebaGeneralizedKirkwoodForce):
            # its per-particle parameters are scalars by OpenMM's API, so nothing here can test it: the numeric
            # check (mirror_energy_check) does (MDATK-BUG-140)
            continue
        if isinstance(force, symmetric) or "Barostat" in kind:
            continue
        if isinstance(force, mm.PeriodicTorsionForce):
            bad = [k for k in range(force.getNumTorsions()) if touches(force.getTorsionParameters(k)[:4])
                   and not _even_phase(force.getTorsionParameters(k)[5])]
            if bad:
                out.append(f"{len(bad)} torsions with a phase other than 0 or 180 degrees")
        elif isinstance(force, mm.AmoebaTorsionTorsionForce):
            bad = [k for k in range(force.getNumTorsionTorsions()) if touches(force.getTorsionTorsionParameters(k)[:5])]
            if bad:
                out.append(f"{len(bad)} torsion-torsion (grid) terms")
        elif isinstance(force, mm.AmoebaMultipoleForce):
            chiral, ycomp = 0, 0
            for i in sorted(atoms):
                p = force.getMultipoleParameters(i)
                dipole, quad = _value(p[1]), _value(p[2])
                if p[6] >= 0:
                    chiral += 1
                if abs(dipole[1]) > 1e-12 or any(abs(quad[j]) > 1e-12 for j in (1, 3, 5, 7)):
                    ycomp += 1
            if chiral:
                out.append(f"{chiral} multipoles with a chirality (y-axis) atom")
            if ycomp:
                out.append(f"{ycomp} multipoles with y components (dipole y, quadrupole xy / yz)")
        elif isinstance(force, mm.CustomCompoundBondForce):
            known = amoeba_force_name(force)
            if known in EVEN_COMPOUND:
                continue
            names = [force.getPerBondParameterName(j) for j in range(force.getNumPerBondParameters())]
            phases = [j for j, n in enumerate(names) if n.startswith("phase")]
            bad = 0
            for k in range(force.getNumBonds()):
                particles, values = force.getBondParameters(k)
                if touches(particles) and (known not in PHASED_COMPOUND or not phases
                                           or not all(_even_phase(values[j]) for j in phases)):
                    bad += 1
            if bad:
                out.append(f"{bad} {name or kind} terms" + (" with a phase other than 0 or 180 degrees"
                                                             if known in PHASED_COMPOUND else " of an unknown form"))
        else:
            out.append(f"a {kind} ({name}), a force whose mirror symmetry is not checked here")
    return out


def load_structure(path, scratch):
    """The PDB ``path`` read by OpenMM with nucleotides under their standard names: (PDBFile, atoms, residues,
    LINK records).  ``scratch``: the stem of a temporary file."""
    _mm, app, _unit = _openmm()
    atoms = read_pdb_atoms(path)
    if not atoms:
        raise RunError(f"{path}: no ATOM / HETATM records")
    residues = structure_residues(atoms)
    links = pdb_records(path, ("LINK",))
    text = "\n".join(pdb_records(path, ("CRYST1",))[:1] + [standard_pdb_text(atoms, residues)])
    tmp = scratch + ".std.pdb.part"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(text)
    try:
        pdb = app.PDBFile(tmp)
    finally:
        os.remove(tmp)
    got = list(pdb.topology.atoms())
    if len(got) != len(atoms) or any((a.element.symbol if a.element is not None else "") != b["element"]
                                     for a, b in zip(got, atoms)):
        raise RunError(f"{path}: OpenMM reads the atoms in another order or with other elements than they are "
                       "written (check the element columns)")
    return pdb, atoms, residues, links


def apply_names(topology, atoms):
    """The names as written in the PDB (L residues keep theirs, 0DA keeps the CCD's atom names) for the first
    len(atoms) atoms of ``topology`` and their residues."""
    first = {}
    for atom, rec in zip(topology.atoms(), atoms):
        atom.name = rec["name"]
        first.setdefault(atom.residue, rec["resname"])
    for res, name in first.items():
        res.name = name


def template_problems(forcefield, topology, atoms, residues):
    """The residues no AMOEBA template matches, named, with a likely reason."""
    unmatched = forcefield.getUnmatchedResidues(topology)
    if not unmatched:
        return []
    index = {r: k for k, r in enumerate(topology.residues())}
    out = []
    for res in unmatched:
        info = residues[index[res]]
        names = {atoms[i]["name"] for i in info["atoms"]}
        if not info["hydrogens"]:
            why = "it has no hydrogens (AMOEBA needs every one: an 'OpenMM · add hydrogens' step adds them, " \
                  "MDATK's structure builder writes them with 'Hydrogens')"
        elif info["nucleotide"] and ("OP3" in names or ("P" in names and _chain_start(residues, info))):
            why = "a 5'-phosphate: amoeba2018 has 5'-OH ends only (build without the 5'-phosphate)"
        elif info["nucleotide"]:
            why = "its atoms do not match a template of the nucleotide (a missing hydrogen or an atom too many)"
        else:
            why = "amoeba2018 has no template for it"
        out.append(f"{residue_label(info)}: {why}")
    return out


def _chain_start(residues, info):
    k = residues.index(info)
    return k == 0 or residues[k - 1]["chain"] != info["chain"]


def _reduce(d, box):
    """Displacements ``d`` (n x 3, A) to their periodic image in a reduced triclinic box (OpenMM's convention:
    exact for distances below half the box's smallest width)."""
    np = _numpy()
    a, b, c = box
    d = d - np.outer(np.round(d[:, 2] / c[2]), c)
    d = d - np.outer(np.round(d[:, 1] / b[1]), b)
    return d - np.outer(np.round(d[:, 0] / a[0]), a)


def _numpy():
    import numpy
    return numpy


def _min_distance(point, others, box):
    np = _numpy()
    if len(others) == 0:
        return float("inf")
    d = _reduce(np.asarray(others, dtype=float) - np.asarray(point, dtype=float), box)
    return float(np.sqrt((d * d).sum(1)).min())


# places the water around the solute (its van der Waals radii decide which waters overlap it), never the simulated
# system: the same on every OpenMM version (OpenMM 8.3 and older cannot place water with AMOEBA at all, and 8.4+
# would keep about 6 % more waters with AMOEBA's radii)
PLACEMENT_FORCEFIELD = ("amber14-all.xml", "amber14/tip3p.xml")


def add_solvent(modeller, forcefield, kw, log):
    """Modeller.addSolvent of the water only, with the fixed-charge PLACEMENT_FORCEFIELD's van der Waals radii,
    so the same structure gets the same box and waters on every OpenMM version; with the AMOEBA ``forcefield``
    when PLACEMENT_FORCEFIELD has no template for a solute residue and this OpenMM can use AMOEBA.  The system
    itself is AMOEBA's; place_ions adds the ions."""
    _mm, app, _unit = _openmm()
    kw = dict(kw, neutralize=False)
    kw.pop("ionicStrength", None)
    kw.pop("positiveIon", None)
    kw.pop("negativeIon", None)
    try:
        modeller.addSolvent(app.ForceField(*PLACEMENT_FORCEFIELD), **kw)
        log_line(log, f"{TAG} water placed with the van der Waals radii of {' + '.join(PLACEMENT_FORCEFIELD)} (the "
                      "same on every OpenMM version; the system is AMOEBA's)")
        return
    except ValueError as exc:
        first = exc
    try:
        modeller.addSolvent(forcefield, **kw)
    except ValueError as exc:
        raise RunError(f"OpenMM cannot solvate the structure: {first} (with {' + '.join(PLACEMENT_FORCEFIELD)}); "
                       f"{exc} (with AMOEBA)") from None
    log_line(log, f"{TAG} note: water placed with AMOEBA's van der Waals radii ({' + '.join(PLACEMENT_FORCEFIELD)} "
                  f"has no template for the solute: {first})")


WATER_MOLARITY = 55.4  # mol/L of pure water, as OpenMM's Modeller counts salt pairs from the number of waters


def salt_ions(a):
    """(cation, anion, divalent ion) residue names of the AMOEBA settings: the salt (NaCl ...) and the divalent
    ion (MG ...)."""
    cation, anion = SALTS.get(a.get("salt") or "NaCl", SALTS["NaCl"])
    divalent = (a.get("divalent") or "MG").upper()
    if ION_CHARGES.get(divalent) != 2:
        raise RunError(f"{divalent} is no divalent ion of amoeba2018 (MG, CA, ZN, SR, BA)")
    return cation, anion, divalent


def ion_counts(charge, waters, a):
    """{residue name: count} of the ions the helper adds to a solute of net ``charge`` (e) in ``waters`` waters:
    ``mg_count`` divalent ions (``divalent``, Mg2+ by default) with two anions each; the counter-ions that
    neutralise the solute (``neutralize``); the salt pairs of ``ionic_strength`` M, counted as OpenMM's Modeller
    counts them (the waters less the counter-ions, times the molarity over 55.4 M, rounded).  The salt (``salt``,
    NaCl by default) gives the cation and the anion."""
    cation, anion, divalent = salt_ions(a)
    mg = int(a.get("mg_count") or 0)
    q = int(round(charge))
    pos = max(0, -q) if a.get("neutralize", True) else 0
    neg = max(0, q) if a.get("neutralize", True) else 0
    pairs = int(math.floor((waters - pos - neg) * float(a.get("ionic_strength") or 0.0) / WATER_MOLARITY + 0.5))
    return {divalent: mg, cation: pos + pairs, anion: 2 * mg + neg + pairs}


def missing_ions(forcefield, kinds):
    """The ions of ``kinds`` (residue names) no template of ``forcefield`` matches: Sr2+ and Ba2+ are in
    amoeba2018.xml from OpenMM 8.4 on."""
    _mm, app, _unit = _openmm()
    top = app.Topology()
    chain = top.addChain()
    for kind in kinds:
        res = top.addResidue(kind, chain)
        top.addAtom(kind, app.Element.getBySymbol(ION_ELEMENTS[kind]), res)
    unmatched = {r.name for r in forcefield.getUnmatchedResidues(top)}
    return [k for k in kinds if k in unmatched]


def place_ions(modeller, n_solute, counts, a, log):
    """Replaces waters by ions, chosen at random with the seed ``ion_seed`` (the same seed and system give the
    same places, whatever the OpenMM version): first the divalent ions (``counts`` of a charge-2 name: Mg2+ ...)
    and two anions each, on waters whose oxygen is at least ``mg_solute_dist`` from every solute atom and
    ``ion_dist`` from every ion; then the counter-ions and salt (the monovalent cation and anion) on waters at least
    ``salt_dist`` from every ion (any distance from the solute, as OpenMM's Modeller).  Logs the counts and the
    smallest distances."""
    np = _numpy()
    mm, app, unit = _openmm()
    divalent = next((k for k, n in counts.items() if ION_CHARGES.get(k) == 2 and n), "MG")
    mg = int(counts.get(divalent, 0))
    cation = next((k for k, n in counts.items() if ION_CHARGES.get(k) == 1 and n), "NA")
    anion = next((k for k in counts if ION_CHARGES.get(k) == -1), "CL")
    monovalent = [cation] * int(counts.get(cation, 0)) + [anion] * (int(counts.get(anion, 0)) - 2 * mg)
    plan = [(divalent, True)] * mg + [(anion, True)] * (2 * mg) + [(k, False) for k in monovalent]
    if not plan:
        return
    import random
    top = modeller.topology
    pos = np.array(modeller.positions.value_in_unit(unit.angstrom))
    box = np.array(top.getPeriodicBoxVectors().value_in_unit(unit.angstrom))
    solute = pos[:n_solute]
    water_res = [r for r in top.residues() if r.name in WATER_NAMES]
    oxygen = {r: next(at.index for at in r.atoms() if at.element is not None and at.element.symbol == "O")
              for r in water_res}
    ions = [pos[next(r.atoms()).index] for r in top.residues()
            if len(r) == 1 and r.name.upper() in AMOEBA_ION_NAMES]
    # the waters in an order of their places (fractional coordinates in the box), not of OpenMM's list, which
    # differs between versions for the same waters: the seed then picks the same waters on every version
    frac = np.mod(np.array([pos[oxygen[r]] for r in water_res]) @ np.linalg.inv(box), 1.0)
    order = sorted(range(len(water_res)), key=lambda k: tuple(np.round(frac[k], 6)))
    random.Random(a.get("ion_seed", 1)).shuffle(order)
    placed, chosen, used = [], [], set()
    for kind, with_mg in plan:
        near_ion = a["ion_dist"] if with_mg else a["salt_dist"]
        for k in order:
            if k in used:
                continue
            o = pos[oxygen[water_res[k]]]
            if with_mg and _min_distance(o, solute, box) < a["mg_solute_dist"]:
                continue
            if (ions or placed) and _min_distance(o, ions + [p for _k, p in placed], box) < near_ion:
                continue
            used.add(k)
            placed.append((kind, o))
            chosen.append(water_res[k])
            break
        else:
            done = {}
            for kd, _p in placed:
                done[kd] = done.get(kd, 0) + 1
            what = ", ".join(f"{done.get(kd, 0)} of {n} {ION_LABELS[kd]}" for kd, n in counts.items() if n)
            raise RunError(f"not enough waters to replace by ions ({what} placed): "
                           + (f"{ION_LABELS[divalent]} and its {ION_LABELS[anion]} need {a['mg_solute_dist']:g} A from "
                              f"the solute and {a['ion_dist']:g} A from every ion" if with_mg else
                              f"{ION_LABELS[cation]} / {ION_LABELS[anion]} need {a['salt_dist']:g} A from every ion")
                           + "; give a larger padding, fewer ions or shorter distances")
    modeller.delete(chosen)
    ions_top = app.Topology()
    used_ids = {c.id for c in modeller.topology.chains()}
    chain = ions_top.addChain(next((c for c in "MIJKLNOPQRSTUVWXYZ0123456789" if c not in used_ids), "M"))
    for kind, _p in placed:
        res = ions_top.addResidue(kind, chain)
        ions_top.addAtom(kind, app.Element.getBySymbol(ION_ELEMENTS[kind]), res)
    modeller.add(ions_top, [mm.Vec3(*(c / 10.0 for c in p)) for _k, p in placed] * unit.nanometer)
    every = ions + [p for _k, p in placed]
    nearest = min((_min_distance(p, every[:k] + every[k + 1:], box) for k, p in enumerate(every)),
                  default=float("inf")) if len(every) > 1 else float("inf")
    text = ", ".join(f"{n} {ION_LABELS[kd]}" for kd, n in counts.items() if n)
    line = f"{TAG} ions: {text} replaced waters (seed {a.get('ion_seed', 1)})"
    mgs = [p for kd, p in placed[:mg]]
    if mgs:
        line += (f"; nearest solute atom {min(_min_distance(p, solute, box) for p in mgs):.2f} A from "
                 f"{'an' if divalent == 'MG' else 'a'} {ION_LABELS[divalent]}")
    if nearest != float("inf"):
        line += f"; nearest ion pair {nearest:.2f} A"
    log_line(log, line)


def solute_charge(forcefield, topology):
    """The net charge (e) of ``topology`` with ``forcefield``: the AMOEBA multipoles' charges (or a fixed-charge
    force field's, for the placement force field)."""
    mm, app, unit = _openmm()
    system = forcefield.createSystem(topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    for force in system.getForces():
        if isinstance(force, mm.AmoebaMultipoleForce):
            return sum(force.getMultipoleParameters(i)[0].value_in_unit(unit.elementary_charge)
                       for i in range(force.getNumMultipoles()))
        if isinstance(force, mm.NonbondedForce):
            return sum(force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                       for i in range(force.getNumParticles()))
    raise RunError("the force field gives the solute no charges")


def box_widths(vectors_nm):
    """Half the smallest diagonal element of reduced box vectors (nm in, A out): OpenMM's largest cutoff."""
    v = [[_value(x) * 10.0 for x in vec] for vec in vectors_nm]
    return 0.5 * min(v[0][0], v[1][1], v[2][2])


def gk_solvent(a):
    """Whether the AMOEBA settings ``a`` put the system into generalized Kirkwood implicit solvent."""
    return a.get("solvent") == "gk"


def amoeba_label(a):
    """What the runs and the setup log as the AMOEBA system (the cluster profiles learn generalized Kirkwood speeds
    apart from explicit water's)."""
    ff = a.get("forcefield") or AMOEBA_FORCEFIELD
    if gk_solvent(a):
        return f"AMOEBA ({ff} + {a.get('gk_forcefield') or AMOEBA_GK_FORCEFIELD}, generalized Kirkwood implicit solvent)"
    return f"AMOEBA ({ff}, " + ("AMOEBA14 water" if a.get("water") == "amoeba14" else "AMOEBA03 water") + ")"


def amoeba_forcefield(a):
    """amoeba2018.xml, with amoeba2018_gk.xml in generalized Kirkwood implicit solvent: OpenMM's ForceField reads
    both into one force field (the second adds an AmoebaGeneralizedKirkwoodForce and an AmoebaWcaDispersionForce
    for the atom types and classes of the first)."""
    _mm, app, _unit = _openmm()
    files = [a.get("forcefield") or AMOEBA_FORCEFIELD]
    if gk_solvent(a):
        files.append(a.get("gk_forcefield") or AMOEBA_GK_FORCEFIELD)
    return app.ForceField(*files)


def amoeba_system(cfg, topology):
    """The OpenMM system of ``topology`` (standard names) with amoeba2018: PME (real-space electrostatics and
    van der Waals cutoffs of the step, its Ewald tolerance) when the topology has a box, else no cutoff; mutual
    (or extrapolated) polarisation; no constraints and flexible water; AMOEBA14 water when chosen.  In generalized
    Kirkwood implicit solvent (amoeba2018_gk.xml) there is no box and no cutoff (OpenMM refuses any other)."""
    _mm, app, unit = _openmm()
    a = cfg["amoeba"]
    forcefield = amoeba_forcefield(a)
    kw = {"constraints": None, "rigidWater": False, "polarization": a["polarization"]}
    if a["polarization"] == "mutual":
        kw["mutualInducedTargetEpsilon"] = a["induced_eps"]
    if gk_solvent(a) and topology.getPeriodicBoxVectors() is not None:
        raise RunError("generalized Kirkwood implicit solvent takes no periodic box: the system PDB has one (CRYST1), "
                       "a solvated system")
    if topology.getPeriodicBoxVectors() is not None:
        kw.update(nonbondedMethod=app.PME, nonbondedCutoff=a["elec_cutoff"] / 10.0 * unit.nanometer,
                  vdwCutoff=a["vdw_cutoff"] / 10.0 * unit.nanometer, ewaldErrorTolerance=a["ewald_tol"])
    else:
        kw["nonbondedMethod"] = app.NoCutoff
    try:
        system = forcefield.createSystem(topology, **kw)
    except ValueError as exc:
        raise RunError(f"OpenMM cannot build the AMOEBA system: {exc}") from None
    if a.get("water") == "amoeba14":
        set_water(system, topology, water_parameters(tinker_water(WATER14_PRM)))
    return forcefield, system


def l_atoms(topology, residues):
    """The atoms of the L nucleotides (by sugar geometry, else by name)."""
    rs = list(topology.residues())
    return [at.index for k, info in enumerate(residues) if info["nucleotide"] and info["hand"] == "L"
            for at in rs[k].atoms()]


def check_mirror(system, topology, residues):
    """Stops when L nucleotides are present and their (D) parameters are not mirror-symmetric; returns the
    number of L nucleotides."""
    atoms = l_atoms(topology, residues)
    if not atoms:
        return 0
    problems = mirror_problems(system, atoms)
    if problems:
        raise RunError("the L nucleotides take the parameters of the D templates, which describe the mirror image "
                       "exactly only when no term depends on the hand; these do: " + "; ".join(problems)
                       + ". L residues are refused with this parameter set")
    return sum(1 for info in residues if info["nucleotide"] and info["hand"] == "L")


MIRROR_TOL = 1e-8  # relative: energies by force, and forces against the largest force (MDATK-BUG-140)


def mirror_differences(system, xyz, box, flip, mirror_box=None, apart=()):
    """The energy of every force and the forces of ``system`` at ``xyz`` (nm; ``box``: periodic box vectors in nm,
    or None) and at its mirror image ``xyz * flip`` (in ``mirror_box``, else ``box``), on the Reference platform
    (double precision): (largest relative difference, [what differs by more than MIRROR_TOL], force names, {force
    named in ``apart``: its relative difference}).  Energies are compared relative to their size (at least 1 kJ/mol),
    the forces against the largest force (at least 1 kJ/mol/nm); the mirror image's forces are the original's times
    ``flip``.  The forces named in ``apart`` are left out of the verdict and the forces compared, and their energy
    differences returned on their own.  The system's force groups are changed (one per force)."""
    mm, _app, unit = _openmm()
    import numpy as np

    names = []
    for k, force in enumerate(system.getForces()):
        force.setForceGroup(k % 32)
        names.append(amoeba_force_name(force) or type(force).__name__)
    judged = {k for k, name in enumerate(names[:32]) if name not in apart}
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))

    def evaluate(coords, vectors):
        if vectors is not None:
            ctx.setPeriodicBoxVectors(*vectors)
        ctx.setPositions(coords)
        energies = [ctx.getState(getEnergy=True, groups={k}).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole) for k in range(min(len(names), 32))]
        forces = ctx.getState(getForces=True, groups=judged).getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer)
        return energies, np.array(forces)

    e1, f1 = evaluate(xyz, box)
    e2, f2 = evaluate(xyz * flip, box if mirror_box is None else mirror_box)
    worst, bad, aside = 0.0, [], {}
    for k, (name, x, y) in enumerate(zip(names, e1, e2)):
        rel = abs(x - y) / max(1.0, abs(x))
        if k not in judged:
            aside[name] = max(aside.get(name, 0.0), rel)
            continue
        worst = max(worst, rel)
        if rel > MIRROR_TOL:
            bad.append(f"{name} {x:.6f} / {y:.6f} kJ/mol")
    frel = float(np.abs(f2 - f1 * flip).max()) / max(1.0, float(np.abs(f1).max()))
    worst = max(worst, frel)
    if frel > MIRROR_TOL:
        bad.append(f"forces (largest difference {frel:.2e} of the largest force)")
    return worst, bad, names, aside


# The isotropic pair potentials: functions of the distances between atoms, which a mirror image keeps, so they cannot
# tell hands apart.  OpenMM's Reference neighbour list misses pairs in some triclinic boxes whose cutoff comes close to
# half their width (openmm/openmm#5612, open for OpenMM 8.6.1), and AMOEBA's van der Waals goes through it on the
# Reference and the CPU platform: its energy then depends on how the same lattice is written, by up to about 1e-5 of
# it (checked against a 2 x 2 x 2 supercell, which all three ways of writing a 1300-atom octahedron agree with to
# 1e-10).  The whole-system check logs its difference and leaves it out of the verdict.
HAND_BLIND_FORCES = ("AmoebaVdwForce",)


def system_mirror_check(system, xyz, box, log=None):
    """The mirror check of the whole periodic system (the step's 'Mirror check of the whole system'): every atom
    reflected x -> -x, the box with it (a stays along x, b and c get their x components negated: still OpenMM's
    reduced form), and the energy of every force and the forces compared with the system's on the Reference
    platform: PME multipoles, polarisation through water and ions, the box, everything the chains' check in vacuum
    leaves out.  The van der Waals energy is compared too but only logged (:data:`HAND_BLIND_FORCES`).  ``xyz`` in A,
    ``box`` (lengths A, angles deg).  Raises RunError naming what differs; returns the largest relative difference.
    Works on a copy of the system."""
    mm, _app, unit = _openmm()
    import numpy as np

    started = time.time()
    copy = mm.XmlSerializer.clone(system)
    coords = np.array(xyz, dtype=float) / 10.0
    flip = np.array([-1.0, 1.0, 1.0])
    vectors = [np.array(v.value_in_unit(unit.nanometer)) for v in _box_nm(box)]
    mirrored = [mm.Vec3(*(v * (flip if k else 1.0))) for k, v in enumerate(vectors)] * unit.nanometer
    worst, bad, names, aside = mirror_differences(copy, coords, _box_nm(box), flip, mirrored, HAND_BLIND_FORCES)
    if bad:
        raise RunError("the whole system and its mirror image (x -> -x, the box mirrored with it) do not have the "
                       "same energies by force and mirrored forces: " + "; ".join(bad) + ". The system's parameters "
                       "depend on the hand: its L nucleotides would not behave as the mirror image of D ones")
    log_line(log, f"{TAG} mirror check (whole system): {len(xyz)} atoms reflected x -> -x with the box: the same "
                  f"energy for each of the {len(names) - len(aside)} forces that can tell hands apart and mirrored forces "
                  f"(largest relative difference {worst:.1e}; Reference platform, {time.time() - started:.0f} s)")
    for name, rel in aside.items():
        log_line(log, f"{TAG} mirror check (whole system): {name}, a function of distances only, differs by {rel:.1e}"
                 + (" (OpenMM's Reference neighbour list misses pairs in some triclinic boxes whose cutoff comes "
                    "close to half their width, openmm/openmm#5612; a larger box or a shorter van der Waals cutoff "
                    "avoids it)" if rel > MIRROR_TOL else ""))
    return worst


def mirror_energy_check(cfg, topology, positions, residues, log=None):
    """The numeric half of the mirror check (MDATK-BUG-140): the chains that hold L nucleotides, built alone in vacuum
    (generalized Kirkwood with the step's implicit solvent) with the step's force field on the Reference platform,
    give the same energy for every force, and mirrored forces, at the structure and at its mirror image (x -> -x).
    That holds whatever a force is named or computes, where the parameter check (mirror_problems) trusts some forces
    by name and cannot test the scalars of generalized Kirkwood.  Raises RunError naming what differs; returns
    (atoms checked, largest relative difference)."""
    mm, app, unit = _openmm()
    import numpy as np

    rs = list(topology.residues())
    chains = {rs[k].chain.index for k, info in enumerate(residues)
              if info["nucleotide"] and info["hand"] == "L" and k < len(rs)}
    if not chains:
        return 0, 0.0
    modeller = app.Modeller(topology, positions)
    modeller.delete([r for r in modeller.topology.residues() if r.chain.index not in chains])
    sub = modeller.topology
    sub.setPeriodicBoxVectors(None)
    a = cfg["amoeba"]  # (the step's polarisation: the structure and its mirror image take the same iterations)
    _ff, system = amoeba_system(cfg, sub)
    xyz = np.array(modeller.positions.value_in_unit(unit.nanometer))
    worst, bad, names, _aside = mirror_differences(system, xyz, None, np.array([-1.0, 1.0, 1.0]))
    if bad:
        raise RunError("the L nucleotides take the parameters of the D templates, but their structure and its mirror "
                       "image do not have the same energies by force and mirrored forces (the parameters depend on "
                       "the hand): " + "; ".join(bad) + ". L residues are refused with this parameter set")
    log_line(log, f"{TAG} mirror check (numeric): {sub.getNumAtoms()} atoms of the chains with L nucleotides, in "
                  f"vacuum{' and generalized Kirkwood' if gk_solvent(a) else ''}: the structure and its mirror image "
                  f"have the same energy for each of the {len(names)} forces and mirrored forces (largest relative "
                  f"difference {worst:.1e})")
    return sub.getNumAtoms(), worst


def amoeba_groups(system, slow_together=False):
    """Force groups of an AMOEBA system (valence 0, van der Waals 1, multipoles 2, restraints 3 / 4, the WCA
    dispersion of generalized Kirkwood 5; generalized Kirkwood itself goes with the multipoles, whose kernel
    computes it); returns [(group, label)] of the groups used.  ``slow_together``: the van der Waals forces (and the
    WCA dispersion) in the multipoles' group (for multiple time stepping: the integrator evaluates them at once,
    where several groups make it evaluate some of them twice per step)."""
    used = set()
    kinds = set()
    for force in system.getForces():
        kind, name = type(force).__name__, force.getName()
        kinds.add(kind)
        g = {"AmoebaMultipoleForce": G_MULTIPOLE, "AmoebaGeneralizedKirkwoodForce": G_MULTIPOLE,
             "AmoebaVdwForce": G_MULTIPOLE if slow_together else G_VDW,
             "AmoebaWcaDispersionForce": G_MULTIPOLE if slow_together else G_WCA}.get(
            kind, {"PositionalRestraints": G_POSRES, "DistanceRestraints": G_DISTRES}.get(name, G_VALENCE))
        force.setForceGroup(g)
        used.add(g)
    labels = dict(GROUP_LABELS)
    gk = "AmoebaGeneralizedKirkwoodForce" in kinds
    slow = ["AmoebaMultipoleForce"] + (["AmoebaGeneralizedKirkwoodForce"] if gk else [])
    if slow_together:
        slow += ["AmoebaVdwForce"] + (["AmoebaWcaDispersionForce"] if "AmoebaWcaDispersionForce" in kinds else [])
    labels[G_MULTIPOLE] = " + ".join(slow)
    return [(g, labels[g]) for g in sorted(used)]


def set_temperature(integrator, kelvin):
    """The thermostat temperature of a Langevin integrator or of the MTS Langevin integrator (its kT)."""
    _mm, _app, unit = _openmm()
    if hasattr(integrator, "setTemperature"):
        integrator.setTemperature(kelvin * unit.kelvin)
    else:
        integrator.setGlobalVariableByName("kT", (unit.MOLAR_GAS_CONSTANT_R * kelvin * unit.kelvin).value_in_unit(
            unit.kilojoule_per_mole))


def mts_integrator(run, a, groups, temperature):
    """OpenMM's MTSLangevinIntegrator (BAOAB-RESPA): the multipole (with generalized Kirkwood), van der Waals and
    WCA dispersion groups once per step of ``run['dt']``, every other group every ``mts_inner`` fs."""
    mm, _app, unit = _openmm()
    substeps = int(round(run["dt"] * 1000.0 / a["mts_inner"]))
    if substeps < 1 or abs(substeps * a["mts_inner"] - run["dt"] * 1000.0) > 1e-6:
        raise RunError(f"{run['tag']}: dt = {run['dt'] * 1000:g} fs is no multiple of the inner time step "
                       f"({a['mts_inner']:g} fs)")
    slow = [(g, 1) for g, _l in groups if g in SLOW_GROUPS]
    fast = [(g, substeps) for g, _l in groups if g not in SLOW_GROUPS]
    return mm.MTSLangevinIntegrator(temperature * unit.kelvin, run["gamma_ln"] / unit.picosecond,
                                    run["dt"] * unit.picosecond, slow + fast), substeps


# DISANG comments as MDATK's restraint step writes them before each &rst block: "# RES ATOM -- RES ATOM"
_DISANG_IDENT = re.compile(r"^\s*#\s*(\d+)\s+(\S+)\s+--\s+(\d+)\s+(\S+)\s*$")


def disang_identities(path):
    """[(residue, atom name, residue, atom name)] of the comment lines of a DISANG file (residues numbered from 1
    in the topology's order)."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        return [(int(m.group(1)), m.group(2), int(m.group(3)), m.group(4))
                for m in (_DISANG_IDENT.match(ln) for ln in fh) if m]


def map_disang(restraints, identities, top, path):
    """The restraints with their atoms found by residue number and atom name in ``top`` (a MaskTopology): the
    DISANG atom numbers belong to the Amber topology, not to an AMOEBA system."""
    if len(identities) != len(restraints):
        raise RunError(f"{path}: {len(restraints)} restraints but {len(identities)} '# RES ATOM -- RES ATOM' comments: "
                       "the atoms of an AMOEBA system are found from those comments (MDATK's restraint step writes "
                       "one before every restraint)")
    index = {}
    for i, name in enumerate(top.names):
        index.setdefault((top.residue[i] + 1, name), i)
    out = []
    for rec, (r1, a1, r2, a2) in zip(restraints, identities):
        found = []
        for r, name in ((r1, a1), (r2, a2)):
            if (r, name) not in index:
                what = (f"residue {r} ({top.labels[r - 1]}) has no atom {name}" if 1 <= r <= top.nres
                        else f"there is no residue {r} ({top.nres} residues)")
                raise RunError(f"{path}: restraint {r1} {a1} -- {r2} {a2}: {what}")
            found.append(index[(r, name)])
        out.append(dict(rec, iat=tuple(found)))
    return out


def setup_command(cfg):
    """The AMOEBA system: the structure read with its nucleotides under the standard names, refused when AMOEBA
    cannot describe it, solvated (water, ions, Mg2+) unless it is solvated already, checked (templates, the L
    nucleotides' mirror symmetry, the box against the cutoffs), its energies by force logged, and written: the
    system PDB with the residue names of the structure (the topology of every run and of the analysis) and,
    without a starting state, the starting coordinates (an OpenMM state)."""
    a = cfg["amoeba"]
    log = open(a["setup_out"], "w", encoding="utf-8")
    try:
        return _setup(cfg, a, log)
    finally:
        log.close()


def _setup(cfg, a, log):
    mm, app, unit = _openmm()
    gk = gk_solvent(a)
    log_line(log, f"{TAG} {cfg.get('version', '')} setup: the AMOEBA system")
    log_line(log, f"{TAG} openmm: {mm.__version__}")
    check_xtc(cfg)
    if gk:
        log_line(log, f"{TAG} force field: {a.get('forcefield') or AMOEBA_FORCEFIELD} + "
                      f"{a.get('gk_forcefield') or AMOEBA_GK_FORCEFIELD} (generalized Kirkwood implicit solvent: "
                      "AmoebaGeneralizedKirkwoodForce with the cavity term, AmoebaWcaDispersionForce; no box, no "
                      "cutoff)")
        if a["solvate"]:
            raise RunError("generalized Kirkwood implicit solvent takes the structure as it is: it is not solvated "
                           "(untick the step's 'Solvate and add ions')")
    else:
        log_line(log, f"{TAG} force field: {a.get('forcefield') or AMOEBA_FORCEFIELD}, "
                      + ("AMOEBA14 water (Tinker's water14.prm)" if a.get("water") == "amoeba14" else "AMOEBA03 water"))
    log_line(log, f"{TAG} structure: {a['structure']}")
    pdb, atoms, residues, links = load_structure(a["structure"], a["system_pdb"])
    problems = structure_problems(atoms, residues, links)
    if problems:
        raise RunError("the AMOEBA source refuses this structure: " + "; ".join(problems))
    nts = [r for r in residues if r["nucleotide"]]
    hands = {h: sum(1 for r in nts if r["hand"] == h) for h in ("D", "L")}
    log_line(log, f"{TAG} residues: {len(residues)}, nucleotides {len(nts)} ({hands['D']} D, {hands['L']} L)")
    disagree = [residue_label(r) for r in nts if r["geometry"] and r["geometry"] != r["nucleotide"][2]]
    if disagree:
        log_line(log, f"{TAG} note: the sugar geometry and the name give different hands for {_listing(disagree)} "
                      "(the geometry counts; the names are kept)")
    if hands["L"]:
        log_line(log, f"{TAG} L nucleotides: read under the D names (the same atoms and bonds) and written back "
                      "under their own")
    forcefield = amoeba_forcefield(a)
    missing = template_problems(forcefield, pdb.topology, atoms, residues)
    if missing:
        raise RunError("no AMOEBA template matches " + "; ".join(missing))
    topology, positions = pdb.topology, pdb.positions
    if a["solvate"]:
        if a.get("state"):
            raise RunError("a starting state belongs to a solvated system: the structure is solvated again only "
                           "without one (the step's 'Solvate and add ions')")
        cation, anion, divalent = salt_ions(a)
        used = [cation, anion] + ([divalent] if int(a.get("mg_count") or 0) else [])
        absent = missing_ions(forcefield, used)
        if absent:
            raise RunError(f"{' and '.join(ION_LABELS[k] for k in absent)}: {a.get('forcefield') or AMOEBA_FORCEFIELD} "
                           f"of this OpenMM ({mm.__version__}) has no template for {'them' if len(absent) > 1 else 'it'}"
                           + (" (Sr2+ and Ba2+ came with OpenMM 8.4; Grace's OpenMM/8.3.1 and FASTER's 8.0.0 have "
                              "neither): load OpenMM 8.4 or later, or choose another divalent ion"
                              if set(absent) <= {"SR", "BA"} else ""))
        n_solute = topology.getNumAtoms()
        modeller = app.Modeller(topology, positions)
        charge = solute_charge(forcefield, topology)
        # OpenMM adds the water only; the helper places every ion (seeded, the same on every OpenMM version)
        add_solvent(modeller, forcefield, dict(
            model="tip3p", padding=2.0 * a["padding"] / 10.0 * unit.nanometer, boxShape=a["box_shape"]), log)
        waters = sum(1 for r in modeller.topology.residues() if r.name in WATER_NAMES)
        counts = ion_counts(charge, waters, a)
        place_ions(modeller, n_solute, counts, a, log)
        names = [r.name for r in modeller.topology.residues()]
        log_line(log, f"{TAG} solvated: {a['box_shape']} box, {a['padding']:g} A from the solute (its bounding "
                      f"sphere) to the box faces, solute charge {charge:+.2f} e, {names.count('HOH')} waters, "
                      + ", ".join(f"{names.count(k)} {ION_LABELS[k]}" for k in (cation, divalent, anion))
                      + f" ({a['salt']} {a['ionic_strength']:g} M" + (", neutralised" if a["neutralize"] else "")
                      + (f", {ION_LABELS[divalent]} with two {ION_LABELS[anion]} each" if counts[divalent] else "")
                      + "; water placed as OpenMM's TIP3P box, relaxed to AMOEBA geometry by the first minimisation)")
        topology, positions = modeller.topology, modeller.positions
    elif gk:
        if topology.getPeriodicBoxVectors() is not None:
            log_line(log, f"{TAG} note: the structure's box (CRYST1) is dropped: generalized Kirkwood has none")
            topology.setPeriodicBoxVectors(None)
        waters = sum(1 for r in topology.residues() if r.name in WATER_NAMES)
        if waters:
            log_line(log, f"{TAG} note: {waters} waters of the structure stay, as explicit AMOEBA waters in the "
                          "continuum")
    elif topology.getPeriodicBoxVectors() is None and not a.get("state"):
        raise RunError(f"{a['structure']} has no box (CRYST1): solvate it (the step's 'Solvate and add ions') or "
                       "give the system PDB of an earlier AMOEBA step with its state")
    natom = topology.getNumAtoms()
    xyz = [tuple(10.0 * c for c in p) for p in positions.value_in_unit(unit.nanometer)]
    box = None
    if topology.getPeriodicBoxVectors() is not None:
        box = lengths_angles([tuple(10.0 * c for c in v) for v in
                              topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)])
    if a.get("state"):
        xyz, _vel, state_box = read_coordinates(a["state"], natom)
        box = state_box or box
        log_line(log, f"{TAG} starting state: {a['state']}")
    if gk:
        box = None  # (a state written by a run of a system without a box still lists OpenMM's default box)
        log_line(log, f"{TAG} box: none (generalized Kirkwood implicit solvent, no cutoff)")
    elif box is None:
        raise RunError("the system has no periodic box")
    else:
        topology.setPeriodicBoxVectors(_box_nm(box))
        limit = largest_cutoff(*box)
        longest = max(a["elec_cutoff"], a["vdw_cutoff"])
        log_line(log, f"{TAG} box: {box[0]:.3f} {box[1]:.3f} {box[2]:.3f} A, {box[3]:.2f} {box[4]:.2f} {box[5]:.2f} "
                      f"deg (cutoffs up to {limit:.2f} A)")
        if longest > limit + 1e-6:
            raise RunError(f"the box is too small for the {longest:g} A cutoff (OpenMM takes at most half its "
                           f"smallest width, {limit:.2f} A here): a larger padding or a shorter cutoff")
    _ff, system = amoeba_system(cfg, topology)
    n_l = check_mirror(system, topology, residues)
    if n_l:
        log_line(log, f"{TAG} mirror check: passed for {n_l} L nucleotides (no chirality atoms or y components in "
                      "their multipoles, torsion phases 0 / 180 degrees, no torsion-torsion terms)")
        mirror_energy_check(cfg, pdb.topology, pdb.positions, residues, log)
    if a.get("mirror_system"):
        system_mirror_check(system, xyz, box, log)
    charge = 0.0
    for force in system.getForces():
        if isinstance(force, mm.AmoebaMultipoleForce):
            charge = sum(_value(force.getMultipoleParameters(i)[0]) for i in range(force.getNumMultipoles()))
    log_line(log, f"{TAG} atoms: {natom}")
    log_line(log, f"{TAG} net charge: {charge:+.4f} e")
    groups = force_groups(system)
    platform, props = platform_and_properties(cfg)
    context = mm.Context(system, mm.VerletIntegrator(0.001), platform, props)
    if box:
        context.setPeriodicBoxVectors(*_box_nm(box))
    context.setPositions(_vec_nm(xyz))
    log_line(log, f"{TAG} system: " + amoeba_label(a))
    log_line(log, f"{TAG} platform: {platform.getName()}")
    log_line(log, f"{TAG} energies of the starting coordinates (kcal/mol):")
    total = 0.0
    for name, e in group_energies(context, groups):
        log_line(log, f"{TAG} energy {name}: {e:.4f}")
        total += e
    if not math.isfinite(total):
        raise RunError("the energy of the starting coordinates is not a number (overlapping atoms?)")
    log_line(log, f"{TAG} energy total: {total:.4f}")
    if a.get("reference_check") and platform.getName() != "Reference":
        reference_check(system, groups, context, xyz, box, a.get("reference_tol", 1e-3), log)
    apply_names(topology, atoms)
    write_pdb(a["system_pdb"], topology, xyz, box, keep_ids=True)
    wrote = [a["system_pdb"]]
    if not a.get("state"):
        state = context.getState(getPositions=True, enforcePeriodicBox=False)
        with open(a["setup_state"] + ".part", "w", encoding="utf-8") as fh:
            fh.write(mm.XmlSerializer.serialize(state))
        os.replace(a["setup_state"] + ".part", a["setup_state"])
        wrote.append(a["setup_state"])
    log_line(log, f"{TAG} wrote: {', '.join(wrote)}")
    log_line(log, FINISHED)
    return 0


def load_system(cfg, scratch):
    """The topology (the names as written: L residues keep theirs) and the AMOEBA system of the step's system
    PDB, the L nucleotides checked; (topology, system, residues, L count).  ``scratch``: the stem of a temporary
    file (the run's own)."""
    pdb, atoms, residues, _links = load_structure(cfg["topology"], scratch)
    _ff, system = amoeba_system(cfg, pdb.topology)
    n_l = check_mirror(system, pdb.topology, residues)
    apply_names(pdb.topology, atoms)
    return pdb.topology, system, residues, n_l


# ------------------------------------------------------------------------------------------ energies
def energy_terms(cfg, coordinates):
    """sander's terms (kcal/mol) of the coordinates and the energies by force group, from a system without
    constraints and without long-range corrections (sander: ntc=1, ntf=1, vdwmeth=0)."""
    mm, app, unit = _openmm()
    prmtop = app.AmberPrmtopFile(cfg["topology"])
    system = build_system(cfg, prmtop, False, False, energy_only=True)
    natom = prmtop.topology.getNumAtoms()
    kinds = {"BOND": ("HarmonicBondForce",), "ANGLE": ("HarmonicAngleForce",),
             "DIHED": ("PeriodicTorsionForce", "CustomTorsionForce", "CMAPTorsionForce")}
    nonbonded = None
    for k in range(system.getNumForces()):
        f = system.getForce(k)
        f.setForceGroup(min(k, 31))
        if isinstance(f, mm.NonbondedForce):
            f.setUseDispersionCorrection(False)
            nonbonded = f
        elif isinstance(f, mm.CustomNonbondedForce):
            f.setUseLongRangeCorrection(False)
    groups = [(system.getForce(k).getForceGroup(), type(system.getForce(k)).__name__)
              for k in range(system.getNumForces())]
    platform, props = platform_and_properties(dict(cfg, platform=cfg.get("energy_platform") or cfg["platform"]))
    context = mm.Context(system, mm.VerletIntegrator(0.001), platform, props)
    xyz, _vel, box = read_coordinates(coordinates, natom)
    if box:
        context.setPeriodicBoxVectors(*_box_nm(box))
    context.setPositions(_vec_nm(xyz))
    context.computeVirtualSites()

    def energy(gs):
        return context.getState(getEnergy=True, groups=set(gs)).getPotentialEnergy().value_in_unit(
            unit.kilocalorie_per_mole)

    terms = {key: energy([g for g, n in groups if n in names]) if any(n in names for g, n in groups) else 0.0
             for key, names in kinds.items()}
    nb_group = [g for g, n in groups if n == "NonbondedForce"]
    custom = [g for g, n in groups if n == "CustomNonbondedForce"]
    full = energy(nb_group) if nb_group else 0.0
    if nonbonded is not None:  # electrostatics alone: every Lennard-Jones epsilon 0
        for i in range(nonbonded.getNumParticles()):
            q, sig, _eps = nonbonded.getParticleParameters(i)
            nonbonded.setParticleParameters(i, q, sig, 0.0)
        for i in range(nonbonded.getNumExceptions()):
            a, b, qq, sig, _eps = nonbonded.getExceptionParameters(i)
            nonbonded.setExceptionParameters(i, a, b, qq, sig, 0.0)
        nonbonded.updateParametersInContext(context)
    elect = energy(nb_group) if nb_group else 0.0
    terms["ELECT"] = elect
    terms["VDW"] = full - elect + (energy(custom) if custom else 0.0)
    result = {"forces": sorted({n for _g, n in groups}), "atoms": natom, "coordinates": coordinates}
    gb = implicit(cfg)
    if gb:  # the generalized Born energy (no surface-area term: sander's gbsa=0)
        terms["EGB"] = energy([g for g, n in groups if n in GB_FORCES])
        result["gb"] = {"model": gb["model"], "igb": GB_MODELS[gb["model"]][0],
                        "l_nucleotides": sorted({r.name for r in prmtop.topology.residues()
                                                 if (nucleotide_name(r.name) or ("", "", ""))[2] == "L"})}
    result.update(terms=terms, total=sum(terms.values()))
    return result


PAIR_RE = re.compile(r"(\d-\d [A-Z]+|[A-Z][A-Z0-9]*)\s*=\s*([-+]?\d+\.\d+(?:[eE][-+]?\d+)?|\*+)")


def sander_terms(path):
    """The energy terms of the first step (the input coordinates) of a sander minimisation output."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    start = next((k for k, ln in enumerate(lines) if ln.split()[:2] == ["NSTEP", "ENERGY"]), None)
    if start is None:
        raise RunError(f"{path}: no energy block (did sander run?)")
    terms = {}
    for line in lines[start + 2:start + 12]:
        if not line.strip() and "BOND" in terms:
            break
        for name, value in PAIR_RE.findall(line):
            name = {"1-4 NB": "1-4 VDW"}.get(name, name)
            if value.startswith("*"):
                raise RunError(f"{path}: sander printed ***** for {name} (overflow: bad contacts?)")
            terms[name] = float(value)
    missing = [k for k in ("BOND", "ANGLE", "DIHED", "VDWAALS", "EEL", "1-4 VDW", "1-4 EEL") if k not in terms]
    if missing:
        raise RunError(f"{path}: energy terms {', '.join(missing)} not found")
    return terms


def compare(sander, openmm_terms, tolerances=None):
    """[(term, sander, OpenMM, difference, allowed, ok)]; EGB (the generalized Born energy) when OpenMM's terms have
    it (implicit solvent)."""
    tolerances = tolerances or TOLERANCES
    pairs = [("BOND", sander["BOND"]), ("ANGLE", sander["ANGLE"]), ("DIHED", sander["DIHED"]),
             ("VDW", sander["VDWAALS"] + sander["1-4 VDW"]), ("ELECT", sander["EEL"] + sander["1-4 EEL"])]
    if "EGB" in openmm_terms:
        if "EGB" not in sander:
            raise RunError("sander printed no EGB: its input was not the generalized Born single point (igb)")
        pairs.append(("EGB", sander["EGB"]))
    rows = []
    for term, a in pairs:
        b = openmm_terms[term]
        absolute, relative = tolerances.get(term, TOLERANCES[term])
        allowed = max(absolute, relative * abs(a))
        rows.append((term, a, b, b - a, allowed, abs(b - a) <= allowed))
    return rows


def energy_command(cfg):
    e = cfg["energy"]
    result = energy_terms(cfg, cfg["coordinates"])
    print(f"{TAG} energy check of {cfg['coordinates']} ({result['atoms']} atoms; no constraints, no long-range "
          "corrections; kcal/mol)")
    print(f"{TAG} forces: {', '.join(result['forces'])}")
    if result.get("gb"):
        print(f"{TAG} implicit solvent: {result['gb']['model']} (igb={result['gb']['igb']}), no cutoff, no "
              "surface-area term (as sander's single point: cut=9999, rgbmax=9999, gbsa=0)")
    for key in ("BOND", "ANGLE", "DIHED", "VDW", "ELECT") + (("EGB",) if "EGB" in result["terms"] else ()):
        print(f"{TAG} energy {key}: {result['terms'][key]:.4f}")
    print(f"{TAG} energy total: {result['total']:.4f}")
    with open(e["json"] + ".part", "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=1)
    os.replace(e["json"] + ".part", e["json"])
    return 0


def compare_command(cfg, mdout):
    with open(cfg["energy"]["json"], encoding="utf-8") as fh:
        result = json.load(fh)
    terms = dict(result["terms"])
    gb = result.get("gb") or {}
    skipped = ""
    if gb.get("igb") == 8 and gb.get("l_nucleotides"):
        # sander's igb=8 gives the nucleic-acid GB-Neck2 parameters to the residues of its list of D names (A, A5,
        # G3, DA ...; isnucat in egb.F90), so L nucleotides (LA ...) get the protein ones there; OpenMM here gives
        # them the nucleic-acid ones, as the D residues they mirror
        skipped = terms.pop("EGB")
    rows = compare(sander_terms(mdout), terms, cfg["energy"].get("tolerances"))
    print(f"{'term':8s}{'sander':>16s}{'OpenMM':>16s}{'difference':>14s}{'allowed':>12s}")
    for term, a, b, d, allowed, ok in rows:
        print(f"{term:8s}{a:16.4f}{b:16.4f}{d:14.4f}{allowed:12.4f}  {'ok' if ok else 'MISMATCH'}")
    if skipped != "":
        print(f"{'EGB':8s}{'':>16s}{skipped:16.4f}  not compared: sander's igb=8 gives the L nucleotides "
              f"({', '.join(gb['l_nucleotides'])}) the protein parameters of GB-Neck2 (it knows the D names only), "
              "OpenMM here the nucleic-acid ones of the D residues they mirror")
    bad = [r[0] for r in rows if not r[5]]
    if bad:
        print(f"ERROR: OpenMM and sander disagree on {', '.join(bad)}: OpenMM does not reproduce the Amber force "
              "field of this topology; the MD stages are not started", file=sys.stderr)
        return 1
    print(f"{TAG} energy check: passed (OpenMM reproduces the sander energies of this topology)")
    return 0


def pdb_command(cfg, coordinates, target, dry):
    _mm, app, _unit = _openmm()
    amoeba = cfg.get("source") == "amoeba"
    if amoeba:  # the system PDB, read as every run reads it, with its own names
        pdb, atoms, _residues, _links = load_structure(cfg["topology"], target)
        topology = pdb.topology
        apply_names(topology, atoms)
    else:
        topology = app.AmberPrmtopFile(cfg["topology"]).topology
    natom = topology.getNumAtoms()
    xyz, _vel, box = read_coordinates(coordinates, natom)
    if topology.getPeriodicBoxVectors() is None:  # implicit solvent: a state still lists OpenMM's default box
        box = None
    strip = None
    if dry:
        strip = mask_select(cfg["strip_mask"], mask_topology(cfg))
    write_pdb(target, topology, xyz, None if dry else box, strip, keep_ids=amoeba)
    print(f"{TAG} wrote {target}" + (f" without {cfg['strip_mask']} ({len(strip)} atoms)" if dry else ""))
    return 0


# prochiral methylene hydrogens named by their side: (centre, (partner 1, partner 2), the hydrogen whose chiral
# volume (centre; partner 1, partner 2, H) is positive in a D sugar, the other one); an L sugar is the mirror image
# (MDATK's builder names them so: H5' and the DNA H2' on the positive side in D, on the negative side in L)
PROCHIRAL_H = (("C5'", ("O5'", "C4'"), "H5'", "H5''"), ("C2'", ("C1'", "C3'"), "H2'", "H2''"))


def name_prochiral(topology, positions, hands):
    """Names the two hydrogens of every nucleotide's C5' (and C2' of a 2'-deoxynucleotide) H5' / H5'' (H2' /
    H2'') by their side and the residue's hand (``hands``: residue index -> 'D' / 'L'); returns how many names
    changed."""
    _mm, _app, unit = _openmm()
    xyz = positions.value_in_unit(unit.angstrom)
    bonded = {}
    for a, b in topology.bonds():
        bonded.setdefault(a.index, []).append(b)
        bonded.setdefault(b.index, []).append(a)
    changed = 0
    for res in topology.residues():
        hand = hands.get(res.index)
        if hand not in ("D", "L"):
            continue
        by_name = {at.name: at for at in res.atoms()}
        for centre, (p1, p2), first, second in PROCHIRAL_H:
            if centre not in by_name or p1 not in by_name or p2 not in by_name:
                continue
            hs = [at for at in bonded.get(by_name[centre].index, [])
                  if at.element is not None and at.element.symbol == "H"]
            if len(hs) != 2:
                continue
            c, a, b = (xyz[by_name[n].index] for n in (centre, p1, p2))
            v = chiral_volume(c, a, b, xyz[hs[0].index])
            positive = hs[0] if v > 0 else hs[1]
            want = {positive: first if hand == "D" else second}
            want[hs[1] if positive is hs[0] else hs[0]] = second if hand == "D" else first
            for at, name in want.items():
                if at.name != name:
                    at.name = name
                    changed += 1
    return changed // 2


def hydrogens_command(cfg, source, target):
    """Writes ``source`` with every hydrogen: OpenMM's Modeller.addHydrogens with the fixed-charge
    PLACEMENT_FORCEFIELD's templates (OpenMM cannot add hydrogens with AMOEBA) at the step's pH, the nucleotides
    read under OpenMM's standard names (L under D) and written back under their own residue and atom names, chain
    ids and numbers; the C5' (and DNA C2') hydrogens named by their side for the residue's hand (OpenMM would give
    an L sugar the D names); LINK records kept.  The hydrogens the file has are kept unless ``replace``."""
    mm, app, unit = _openmm()
    h = cfg.get("hydrogens") or {}
    log = open(h["log"], "w", encoding="utf-8") if h.get("log") else None
    try:
        pdb, atoms, residues, links = load_structure(source, target)
        log_line(log, f"{TAG} {cfg.get('version', '')} add hydrogens: {source}")
        log_line(log, f"{TAG} openmm: {mm.__version__}")
        ch = [residue_label(r) for r in residues if r["name"].upper() == PROTONATED_C]
        if ch:
            raise RunError(f"{len(ch)} N3-protonated cytidine(s) {PROTONATED_C} ({_listing(ch)}): OpenMM has no "
                           "hydrogens or template for the C+ of G·C+ Hoogsteen pairs (MDATK's structure builder "
                           "writes its hydrogens with 'Hydrogens')")
        before = sum(r["hydrogens"] for r in residues)
        modeller = app.Modeller(pdb.topology, pdb.positions)
        if h.get("replace") and before:
            modeller.delete([at for at in modeller.topology.atoms()
                             if at.element is not None and at.element.symbol == "H"])
            log_line(log, f"{TAG} removed the {before} hydrogens of the file (replace)")
        kept = {(at.residue.index, at.name): k for k, at in enumerate(pdb.topology.atoms())
                if not (h.get("replace") and at.element is not None and at.element.symbol == "H")}
        ph = float(h.get("ph", 7.0))
        try:
            # OpenMM relaxes the new hydrogens: on the CPU (one thread, OPENMM_CPU_THREADS from the script), so
            # every machine places them alike
            try:
                cpu = mm.Platform.getPlatformByName("CPU")
            except Exception:  # noqa: BLE001 - OpenMM raises a plain Exception
                cpu = mm.Platform.getPlatformByName("Reference")
            modeller.addHydrogens(app.ForceField(*PLACEMENT_FORCEFIELD), pH=ph, platform=cpu)
        except Exception as exc:  # noqa: BLE001 - OpenMM raises ValueError or a plain Exception
            text = str(exc)
            m = re.search(r"residue (\d+) \((\w+)\)", text)
            where = ""
            if m and int(m.group(1)) < len(residues):  # OpenMM counts residues from 0
                where = f" ({residue_label(residues[int(m.group(1))])})"
            raise RunError(f"OpenMM cannot add the hydrogens{where}: {text} (it knows the standard nucleotides, "
                           f"amino acids, water and ions of {' + '.join(PLACEMENT_FORCEFIELD)}; the N3-protonated "
                           f"cytidine {PROTONATED_C} and modified residues are not among them)") from None
        topology, positions = modeller.topology, modeller.positions
        hands = {k: r["hand"] for k, r in enumerate(residues) if r["nucleotide"]}
        renamed = name_prochiral(topology, positions, hands)
        # names: the atoms of the file keep theirs; new hydrogens take the standard names (the CCD's in 0DA / 0DT)
        added = {}
        for at in topology.atoms():
            res = residues[at.residue.index]
            k = kept.get((at.residue.index, at.name))
            if k is not None and at.name not in ("H5'", "H5''", "H2'", "H2''"):
                at.name = atoms[k]["name"]
            elif k is None:
                inverse = {v: n for n, v in CCD_STANDARD_ATOMS.get(res["name"].upper(), {}).items()}
                at.name = inverse.get(at.name, at.name)
                added[at.residue.index] = added.get(at.residue.index, 0) + 1
        for res in topology.residues():
            res.name = residues[res.index]["name"]
        xyz = [tuple(10.0 * c for c in p) for p in positions.value_in_unit(unit.nanometer)]
        write_pdb(target + ".part.pdb", topology, xyz, None, keep_ids=True)
        with open(target + ".part.pdb", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
        if links:
            first = next((k for k, ln in enumerate(lines) if ln.startswith(("ATOM", "HETATM"))), len(lines))
            lines[first:first] = links
        with open(target + ".part.pdb", "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        os.replace(target + ".part.pdb", target)
        total = sum(added.values())
        where = _listing(residue_label(residues[k]) for k in sorted(added))
        log_line(log, f"{TAG} pH {ph:g}; hydrogens: {before} in the file, {total} added ({len(added)} of "
                      f"{len(residues)} residues: {where})" if total
                 else f"{TAG} pH {ph:g}; hydrogens: {before} in the file, none missing")
        if renamed:
            log_line(log, f"{TAG} C5' / C2' hydrogens named by their side for the sugar's hand: {renamed} pair(s)")
        n_l = sum(1 for r in residues if r["nucleotide"] and r["hand"] == "L")
        if n_l:
            log_line(log, f"{TAG} L nucleotides: {n_l} (their H5' / H5'' as MDATK's builder names them)")
        log_line(log, f"{TAG} wrote: {target}")
        log_line(log, FINISHED)
        return 0
    finally:
        if log is not None:
            log.close()


def mask_topology(cfg):
    """What masks select in: the parm7, or the system PDB of an AMOEBA system."""
    if cfg.get("source") == "amoeba":
        return MaskTopology.from_pdb(cfg["topology"])
    return MaskTopology.from_parm7(cfg["topology"])


USAGE = ("usage: python3 THIS_SCRIPT run TAG | energy | compare SANDER.mdout | setup | pdb COORDS OUT.pdb | "
         "drypdb COORDS OUT.pdb | hydrogens IN.pdb OUT.pdb | mask MASK")


# OpenMM's CUDA errors that come from the machine, not the run: (what the message holds, what it means and the fix)
_CUDA_HINTS = (
    (("UNSUPPORTED_PTX_VERSION", "unsupported toolchain", "CUDA_ERROR_INVALID_PTX"),
     "the CUDA compiler OpenMM uses (the CUDA toolkit or NVRTC of its environment) is newer than the NVIDIA driver "
     "supports. 'nvidia-smi' shows, top right, the newest CUDA version the driver takes: pin the environment to it "
     "(conda: conda install -c conda-forge openmm \"cuda-version=X.Y\" with X.Y at most that version), or update the "
     "driver, or load the cluster's OpenMM module built for its CUDA; the OpenCL platform avoids the compiler (slower)"),
    (("CUDA_ERROR_INSUFFICIENT_DRIVER", "driver version is insufficient"),
     "the NVIDIA driver is older than the CUDA version this OpenMM was built for: install an OpenMM built for an older "
     "CUDA (conda: \"cuda-version=X.Y\" with X.Y at most what 'nvidia-smi' shows), or update the driver"),
    (("CUDA_ERROR_NO_DEVICE", "No compatible CUDA device", "no CUDA-capable device", "CUDA_ERROR_INVALID_DEVICE"),
     "no usable GPU is visible: run on a GPU node (a cluster job must ask for one, e.g. #SBATCH --gres=gpu:1), and "
     "check CUDA_VISIBLE_DEVICES and the step's GPU and OpenMM device index ('nvidia-smi' lists the GPUs)"),
    (("CUDA_ERROR_OUT_OF_MEMORY", "out of memory"),
     "the GPU ran out of memory: another program may be using it ('nvidia-smi'), or the system is too large for this "
     "GPU (AMOEBA needs far more memory than a fixed-charge system of the same size)"),
    (("Error launching CUDA compiler", "nvcc"),
     "OpenMM could not run its CUDA compiler: unset OPENMM_CUDA_COMPILER, or point it to an nvcc that matches the "
     "driver"),
)


def openmm_error_hint(exc):
    """What an OpenMM error from the machine (CUDA toolkit, driver, GPU) means and how to fix it; None for any other
    error (it keeps its traceback)."""
    if type(exc).__name__ != "OpenMMException":
        return None
    text = str(exc)
    for needles, hint in _CUDA_HINTS:
        if any(n.lower() in text.lower() for n in needles):
            return hint + ". 'python -m openmm.testInstallation' checks every platform of this OpenMM"
    if "CUDA" in text:
        return ("an error of OpenMM's CUDA platform: 'python -m openmm.testInstallation' checks every platform of this "
                "OpenMM and names the one that fails")
    return None


def main(argv, cfg):
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    try:
        if argv[:1] == ["run"] and len(argv) == 2:
            return run_stage(cfg, argv[1])
        if argv == ["setup"] and cfg.get("source") == "amoeba":
            return setup_command(cfg)
        if argv == ["energy"] and cfg.get("source") != "amoeba":
            return energy_command(cfg)
        if argv[:1] == ["compare"] and len(argv) == 2 and cfg.get("source") != "amoeba":
            return compare_command(cfg, argv[1])
        if argv[:1] in (["pdb"], ["drypdb"]) and len(argv) == 3:
            return pdb_command(cfg, argv[1], argv[2], argv[0] == "drypdb")
        if argv[:1] == ["hydrogens"] and len(argv) == 3:
            return hydrogens_command(cfg, argv[1], argv[2])
        if argv[:1] == ["mask"] and len(argv) == 2:
            atoms = mask_select(argv[1], mask_topology(cfg))
            print(f"{argv[1]}: {len(atoms)} atoms" + (f" ({atoms[0] + 1} ... {atoms[-1] + 1})" if atoms else ""))
            return 0
    except (RunError, OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:  # noqa: BLE001 - OpenMM raises OpenMMException, a plain Exception subclass
        hint = openmm_error_hint(exc)
        if hint is None:
            raise
        print(f"ERROR: OpenMM: {exc}\nWhat it means: {hint}.", file=sys.stderr)
        return 1
    print(USAGE, file=sys.stderr)
    return 2


SETTINGS = {}
