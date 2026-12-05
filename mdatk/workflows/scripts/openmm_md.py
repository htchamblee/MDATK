"""OpenMM MD stages on an Amber topology - the run helper of MDATK's 'OpenMM · MD stages' step.

OpenMM reads the parm7 of the Amber build itself (``AmberPrmtopFile``): every bonded term (the L-RNA
dihedrals with their own phases, per-dihedral 1-4 scaling), the Lennard-Jones table with its off-diagonal
pairs (NBfix19, 0BPh, microMg / nanoMg: a ``CustomNonbondedForce`` with the A / B table), the 12-6-4 C
coefficients (``LENNARD_JONES_CCOEF``), the masses as written (HMR) and the extra points of four-site
waters (virtual sites).  Nothing is converted.  The machine that runs this script needs Python 3 with
OpenMM (and NumPy, which OpenMM needs); MDATK, ParmEd and MDAnalysis are not used.

Commands (the step's scripts call them; SETTINGS below holds every run):

``run TAG``
    runs (or, after an interruption, continues from its checkpoint) the stage run TAG: a minimisation
    (L-BFGS) or MD with a Langevin middle integrator, optionally at constant pressure (Monte Carlo
    barostat), with positional restraints (an Amber mask, a ``CustomExternalForce``) and the helix
    distance restraints of a DISANG file (Amber's flat-bottom potential, a ``CustomBondForce``).  It
    writes the run's log (``.out``, parseable ``MDATK-OpenMM`` lines: platform, device, atoms, time step,
    speed), DCD frames, a checkpoint, the final OpenMM state (``.xml``) and the final coordinates as an
    Amber restart (``.rst7``, with velocities and box).
``energy``
    single-point energies of the input coordinates by force group, and the terms sander prints (BOND,
    ANGLE, DIHED, VDW incl. 1-4, ELECT incl. 1-4), without constraints and long-range corrections.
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
# sander's energy terms against OpenMM's: (absolute kcal/mol, relative) allowed differences
TOLERANCES = {"BOND": (0.05, 1e-4), "ANGLE": (0.05, 1e-4), "DIHED": (0.05, 1e-4), "VDW": (0.5, 1e-3),
              "ELECT": (2.0, 2e-3)}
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


class MaskTopology:
    """What Amber masks select by: atom names, types, elements, residue names and numbers."""

    def __init__(self, names, types, numbers, labels, pointers):
        self.names, self.types, self.numbers = list(names), list(types), list(numbers)
        self.labels = list(labels)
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


def build_system(cfg, prmtop, constraints, rigid, energy_only=False):
    mm, app, unit = _openmm()
    periodic = prmtop.topology.getPeriodicBoxVectors() is not None
    kw = {"nonbondedMethod": app.PME if periodic else app.NoCutoff,
          "constraints": app.HBonds if constraints else None, "rigidWater": rigid,
          "removeCMMotion": not energy_only}
    if periodic:
        kw["nonbondedCutoff"] = cfg["cutoff"] / 10.0 * unit.nanometer
        kw["ewaldErrorTolerance"] = 1e-5 if energy_only else cfg["ewald_tol"]
    system = prmtop.createSystem(**kw)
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
    """Puts every force into a group of its own (up to 31); returns [(group, name)]."""
    out = []
    for k in range(system.getNumForces()):
        f = system.getForce(k)
        g = min(k, 31)
        f.setForceGroup(g)
        out.append((g, f.getName() or type(f).__name__))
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


def write_pdb(path, topology, xyz, box=None, strip=None):
    """The coordinates as a PDB (``strip``: atom indices left out)."""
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
        app.PDBFile.writeFile(topology, positions, fh, keepIds=False)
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
    vectors = st.getPeriodicBoxVectors()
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


def run_stage(cfg, tag):
    mm, app, unit = _openmm()
    runs = {r["tag"]: r for r in cfg["runs"]}
    if tag not in runs:
        raise RunError(f"no run {tag} (the step has: {', '.join(runs)})")
    run = runs[tag]
    out, chk, dcd = run["out"], run["chk"], run.get("dcd") or ""
    resuming = bool(cfg.get("resume")) and run["kind"] == "md" and os.path.isfile(chk)
    note = ""
    if resuming:
        try:
            with open(chk, encoding="utf-8") as fh:
                saved = json.load(fh)
            if dcd and dcd_frames(dcd) < int(saved["frames"]):
                note = (f"{TAG} restarted: {dcd} has fewer frames than the checkpoint recorded "
                        f"({dcd_frames(dcd)} < {saved['frames']}); the run starts again")
                resuming = False
        except (OSError, ValueError, KeyError) as exc:
            note = f"{TAG} restarted: the checkpoint {chk} cannot be read ({exc}); the run starts again"
            resuming = False
    if not resuming:
        for path in (chk, dcd, run["rst7"], run["state"]):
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
    log_line(log, f"{TAG} {cfg.get('version', '')} run {run['tag']}: {run['title']}")
    log_line(log, f"{TAG} openmm: {mm.__version__}")
    prmtop = app.AmberPrmtopFile(cfg["topology"])
    natom = prmtop.topology.getNumAtoms()
    periodic = prmtop.topology.getPeriodicBoxVectors() is not None
    constraints = md and run["constraints"]
    system = build_system(cfg, prmtop, constraints, rigid=constraints)
    h_mass = hydrogen_masses(prmtop, system)
    hmr = h_mass is not None and h_mass > 2.0
    log_line(log, f"{TAG} topology: {cfg['topology']}")
    log_line(log, f"{TAG} atoms: {natom}")
    n_virtual = sum(1 for i in range(system.getNumParticles()) if system.isVirtualSite(i))
    log_line(log, f"{TAG} virtual sites: {n_virtual}")
    log_line(log, f"{TAG} hmr: {'yes' if hmr else 'no'}" + (f" (mean hydrogen mass {h_mass:.3f} Da)" if h_mass else ""))
    names = {type(system.getForce(k)).__name__ for k in range(system.getNumForces())}
    if "CustomNonbondedForce" in names:
        log_line(log, f"{TAG} lennard-jones: the topology's A/B table (off-diagonal pairs) as a CustomNonbondedForce")
    with open(cfg["topology"], encoding="utf-8", errors="replace") as fh:
        c4 = any(line.startswith("%FLAG LENNARD_JONES_CCOEF") for line in fh)
    if c4:
        log_line(log, f"{TAG} 12-6-4: LENNARD_JONES_CCOEF applied (C/r^4 term)")
    dt = run["dt"]
    if md:
        if dt > 0.001 and not constraints:
            raise RunError(f"{run['tag']}: a time step above 1 fs needs the bonds to hydrogen constrained")
        if dt > 0.0025 and not hmr:
            raise RunError(f"{run['tag']}: dt = {dt * 1000:g} fs needs hydrogen mass repartitioning, which the "
                           "topology has not got")
    ref = None
    if run.get("posres"):
        mtop = MaskTopology.from_parm7(cfg["topology"])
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
        for rec in restraints:
            if max(rec["iat"]) >= natom:
                raise RunError(f"{cfg['disang']}: atom {max(rec['iat']) + 1} is not in the topology ({natom} atoms)")
        distance_force(system, restraints, periodic)
        log_line(log, f"{TAG} distance restraints: {len(restraints)} from {cfg['disang']}")
    temp0 = run["temp0"]
    baro_temperature = ""  # the context parameter of the barostat's temperature (follows a ramp)
    if md and run["ensemble"] == "npt":
        if not periodic:
            raise RunError(f"{run['tag']}: constant pressure needs a periodic box")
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
    groups = force_groups(system)
    if md:
        start_t = run["tempi"] if run["ramp"] else temp0
        integrator = mm.LangevinMiddleIntegrator(start_t * unit.kelvin, run["gamma_ln"] / unit.picosecond,
                                                 dt * unit.picosecond)
        if run["tol"]:
            integrator.setConstraintTolerance(run["tol"])
        if run["seed"] is not None and run["seed"] >= 0:
            integrator.setRandomNumberSeed(run["seed"])
    else:
        integrator = mm.VerletIntegrator(0.001 * unit.picosecond)
    platform, props = platform_and_properties(cfg)
    simulation = app.Simulation(prmtop.topology, system, integrator, platform, props)
    context = simulation.context
    log_line(log, f"{TAG} platform: {platform.getName()}")
    log_line(log, f"{TAG} device: {device_name(platform, context)}")
    if platform.getName() in ("CUDA", "OpenCL", "HIP"):
        log_line(log, f"{TAG} precision: {cfg['precision']}")
    log_line(log, f"{TAG} constraints: {'HBonds, rigid water' if constraints else 'none, flexible water'}")
    log_line(log, f"{TAG} cutoff: {cfg['cutoff']:g} A" + (", PME" if periodic else ", no periodic box"))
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
        log_line(log, f"{TAG} ensemble: {run['ensemble'].upper()}, Langevin middle integrator, friction "
                      f"{run['gamma_ln']:g}/ps, " + (f"{run['tempi']:g} -> {temp0:g} K over {run['ramp_steps']} steps"
                                                    if run["ramp"] else f"{temp0:g} K")
                 + (f", Monte Carlo barostat {run['pres0']:g} bar every {run['mcbarint']} steps"
                    if run["ensemble"] == "npt" else ""))
        if run.get("dcd"):
            if resuming and os.path.isfile(run["dcd"]):
                frames = truncate_dcd(run["dcd"], frames)
                simulation.reporters.append(app.DCDReporter(run["dcd"], run["ntwx"], append=True,
                                                            enforcePeriodicBox=run["iwrap"]))
            else:
                simulation.reporters.append(app.DCDReporter(run["dcd"], run["ntwx"], enforcePeriodicBox=run["iwrap"]))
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
            integrator.setTemperature(t_now * unit.kelvin)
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
    write_rst7(run["rst7"], xyz, vel if md else None, box, state.getTime().value_in_unit(unit.picosecond),
               title=f"MDATK OpenMM {run['tag']}")
    if run.get("pdb"):
        write_pdb(run["pdb"], prmtop.topology, xyz, box)
    if os.path.isfile(run["chk"]):
        os.remove(run["chk"])
    log_line(log, f"{TAG} wrote: {run['rst7']}, {run['state']}" + (f", {run['dcd']}" if run.get("dcd") else "")
             + (f", {run['pdb']}" if run.get("pdb") else ""))
    log_line(log, FINISHED)
    return 0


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
    total = sum(terms.values())
    return {"terms": terms, "total": total, "forces": sorted({n for _g, n in groups}), "atoms": natom,
            "coordinates": coordinates}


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
    """[(term, sander, OpenMM, difference, allowed, ok)]."""
    tolerances = tolerances or TOLERANCES
    pairs = [("BOND", sander["BOND"]), ("ANGLE", sander["ANGLE"]), ("DIHED", sander["DIHED"]),
             ("VDW", sander["VDWAALS"] + sander["1-4 VDW"]), ("ELECT", sander["EEL"] + sander["1-4 EEL"])]
    rows = []
    for term, a in pairs:
        b = openmm_terms[term]
        absolute, relative = tolerances[term]
        allowed = max(absolute, relative * abs(a))
        rows.append((term, a, b, b - a, allowed, abs(b - a) <= allowed))
    return rows


def energy_command(cfg):
    e = cfg["energy"]
    result = energy_terms(cfg, cfg["coordinates"])
    print(f"{TAG} energy check of {cfg['coordinates']} ({result['atoms']} atoms; no constraints, no long-range "
          "corrections; kcal/mol)")
    print(f"{TAG} forces: {', '.join(result['forces'])}")
    for key in ("BOND", "ANGLE", "DIHED", "VDW", "ELECT"):
        print(f"{TAG} energy {key}: {result['terms'][key]:.4f}")
    print(f"{TAG} energy total: {result['total']:.4f}")
    with open(e["json"] + ".part", "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=1)
    os.replace(e["json"] + ".part", e["json"])
    return 0


def compare_command(cfg, mdout):
    with open(cfg["energy"]["json"], encoding="utf-8") as fh:
        result = json.load(fh)
    rows = compare(sander_terms(mdout), result["terms"], cfg["energy"].get("tolerances"))
    print(f"{'term':8s}{'sander':>16s}{'OpenMM':>16s}{'difference':>14s}{'allowed':>12s}")
    for term, a, b, d, allowed, ok in rows:
        print(f"{term:8s}{a:16.4f}{b:16.4f}{d:14.4f}{allowed:12.4f}  {'ok' if ok else 'MISMATCH'}")
    bad = [r[0] for r in rows if not r[5]]
    if bad:
        print(f"ERROR: OpenMM and sander disagree on {', '.join(bad)}: OpenMM does not reproduce the Amber force "
              "field of this topology; the MD stages are not started", file=sys.stderr)
        return 1
    print(f"{TAG} energy check: passed (OpenMM reproduces the sander energies of this topology)")
    return 0


def pdb_command(cfg, coordinates, target, dry):
    _mm, app, _unit = _openmm()
    prmtop = app.AmberPrmtopFile(cfg["topology"])
    natom = prmtop.topology.getNumAtoms()
    xyz, _vel, box = read_coordinates(coordinates, natom)
    strip = None
    if dry:
        strip = mask_select(cfg["strip_mask"], MaskTopology.from_parm7(cfg["topology"]))
    write_pdb(target, prmtop.topology, xyz, None if dry else box, strip)
    print(f"{TAG} wrote {target}" + (f" without {cfg['strip_mask']} ({len(strip)} atoms)" if dry else ""))
    return 0


def main(argv, cfg):
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    usage = ("usage: python3 THIS_SCRIPT run TAG | energy | compare SANDER.mdout | pdb COORDS OUT.pdb | "
             "drypdb COORDS OUT.pdb | mask MASK")
    try:
        if argv[:1] == ["run"] and len(argv) == 2:
            return run_stage(cfg, argv[1])
        if argv == ["energy"]:
            return energy_command(cfg)
        if argv[:1] == ["compare"] and len(argv) == 2:
            return compare_command(cfg, argv[1])
        if argv[:1] in (["pdb"], ["drypdb"]) and len(argv) == 3:
            return pdb_command(cfg, argv[1], argv[2], argv[0] == "drypdb")
        if argv[:1] == ["mask"] and len(argv) == 2:
            atoms = mask_select(argv[1], MaskTopology.from_parm7(cfg["topology"]))
            print(f"{argv[1]}: {len(atoms)} atoms" + (f" ({atoms[0] + 1} ... {atoms[-1] + 1})" if atoms else ""))
            return 0
    except (RunError, OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(usage, file=sys.stderr)
    return 2


SETTINGS = {}
