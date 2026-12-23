"""Single nucleotides of the other hand in the structure builder's helices: an L nucleotide in a D duplex (DL7,
d(GCG-(L)TGCG)·d(CGCACGC), Blommers et al. 1994) or a D one in an L duplex.

Notation (:func:`parse_marks`)
    A sequence names such a nucleotide as the literature does: ``GCG(L)TGCG`` (an L-thymidine at position 4 of a
    D strand), ``(D)`` in an L helix.  Whitespace, '-' and the 5' / 3' ends are read as by
    :func:`mdatk.builder.parse_sequence`; the mark goes right before its base letter.  Strand 1 and an explicit
    partner strand may both carry marks; the Watson-Crick complement ('auto') has none.

Geometry (:func:`swap_hands`), in two stages
    1. Rigid fit.  The helix is built as usual.  At every marked position the builder's own monomer of that base
       and nucleic acid is mirrored (x -> -x: a nucleotide of the other hand, with every bond, angle and pucker of
       the D one) and placed with its base and C1' exactly on the base and C1' it replaces: a base is planar, so
       its mirror image lies on it after a proper rotation, and the base pair stays as built.  Its two
       phosphodiesters, O3'(i-1)-P(i) and O3'(i)-P(i+1), are then closed towards the builder's backbone targets
       (O3'-P 1.60 Å, C3'-O3'-P 119.7, O3'-P-O5' 104 and P-O5'-C5' 119.6 degrees; Parkinson et al. 1996) by least
       squares over the new nucleotide's turn about its glycosidic bond (chi), its gamma and beta, the gamma and
       beta of the next nucleotide, a crankshaft of each phosphate about its two ester oxygens, and a small
       rigid-body move of the new nucleotide.  Priors pull every turn back towards the helix (gamma within 40
       degrees: it keeps its rotamer), contacts four or more bonds apart keep the builder's fit distances
       (``builder.CONTACT_FIT``).  Starts: chi every 30 degrees, fitted without the contacts; the best four
       (contacts counted) refitted with them.
    2. Relaxation.  The sugar-phosphate backbone of the new nucleotide and of two nucleotides either side is then
       relaxed atom by atom (:func:`_relax`): least squares against the bond lengths and angles of the helix as
       first built (a mirrored nucleotide has the same ones), O3'-P at 1.60 Å, every centre's hand held (signed
       volumes: each sugar carbon's chirality, and which hydrogen is H2' / H2'' and H5' / H5'', which oxygen is
       OP1 / OP2), each relaxed nucleotide's epsilon and zeta held to the helix's (mirrored for the new one:
       epsilon trans and zeta gauche(-), as in B- and A-form, so that alpha takes up the junction), the contacts (no
       tighter than the helix as built has them, between nucleotides it keeps), and a weak pull to the rigid fit.
       The bases do not move, so every pair and stack stays as built.

    A junction counts as closed with its O-P bond within 0.05 Å of 1.60 and its angles within 15 degrees of the
    targets; one that is not is a WARNING note.  Strain left in the angles is reported as for any of the
    builder's links (the ±5 degree check).  DL7 (on the crystal-derived B-DNA unit) comes out with both junctions at
    C3'-O3'-P 122-124 degrees, alpha trans and zeta gauche(-) at P4 and P5 and epsilon trans throughout, as Blommers
    et al. read their 31P shifts, t4's chi at 160 degrees (raw), inside the NMR's 150-183, and t4 N3-A11 N1 3.15 Å.
    An L ribose in an A-form helix closes only with chi near the syn edge (about +80 degrees read mirrored): its
    base is held where the D helix puts it.  These are starting models: minimise before production.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from . import builder

MARK = re.compile(r"\(\s*([LDld])\s*\)\s*")
O3P, C3O3P, O3PO5, PO5C5 = 1.60, 119.7, 104.0, 119.6  # the targets of the junctions (builder backbone closure)
# the rigid fit's weights: junction bond (per Å) and angles (per radian), the priors on chi, gamma / beta, the
# rigid move (per Å and per radian) and the crankshafts, the contacts (per Å)
W_BOND, W_ANGLE, W_CHI, W_TURN, W_RIGID, W_CRANK, W_CONTACT = 10.0, 3.0, 0.05, 0.3, 3.0, 0.1, 5.0
CHI_STARTS = tuple(range(-180, 180, 30))
CRANK_STARTS = (0,)  # degrees: starts of each phosphate's turn about its ester oxygens (more change nothing for DL7)
GAMMA_LIMIT = 40.0  # degrees: gamma keeps its rotamer (Blommers et al.: only chi and alpha / zeta change)
RELAX_SPAN = 2  # the relaxation frees the backbone of this many nucleotides either side of the new one
# the relaxation's weights: bonds (per Å), angles (per radian), signed volumes (per Å^3), contacts (per Å), pull
R_BOND, R_ANGLE, R_VOLUME, R_CONTACT, R_PULL = 20.0, 6.0, 3.0, 10.0, 0.1
R_EPSILON = 3.0  # epsilon of each relaxed nucleotide towards the helix's, mirrored for the new one (per radian)
R_ZETA = 3.0  # zeta likewise (per radian; 0: free)
CLOSED_BOND, CLOSED_ANGLE = 0.05, 15.0  # a junction within these of its targets counts as closed
POLAR = ("N", "O")
GAMMA_SIDE = ("O5'", "H5'", "H5''", "P", "OP1", "OP2")  # what turns with gamma (about C4'-C5')
BETA_SIDE = ("P", "OP1", "OP2")  # what turns with beta (about C5'-O5')
NVAR = 13  # chi, gamma, beta, next gamma, next beta, rotation (3), shift (3), two crankshafts


class MarkError(builder.BuildError):
    """A hand mark that cannot be read or does not fit the build."""


@dataclass
class Marks:
    """The positions (0-based, 5'->3') of a strand's nucleotides of another hand, and the hand they are."""

    text: str  # the sequence without the marks
    positions: Dict[int, str] = field(default_factory=dict)  # position -> 'L' or 'D'


def parse_marks(text: Optional[str], what: str = "sequence") -> Marks:
    """Split ``text`` into the plain sequence and its hand marks: ``GCG(L)TGCG`` -> 'GCGTGCG', {3: 'L'}.  A mark
    not followed by a base letter is an error.  Positions count the letters before the mark (whitespace, '-' and
    the 5'/3' labels do not count, as :func:`mdatk.builder.parse_sequence` drops them)."""
    if not text:
        return Marks(text or "")
    out, positions, pos = [], {}, 0
    i = 0
    letters = re.compile(r"[A-Za-z]")
    while i < len(text):
        m = MARK.match(text, i)
        if m:
            nxt = text[m.end():m.end() + 1]
            if not letters.match(nxt or ""):
                raise MarkError(f"{what}: the mark ({m.group(1).upper()}) at character {i + 1} must come right "
                                "before a base letter, e.g. GCG(L)TGCG")
            if pos in positions:
                raise MarkError(f"{what}: two marks before nucleotide {pos + 1}")
            positions[pos] = m.group(1).upper()
            i = m.end()
            continue
        ch = text[i]
        if ch.isalpha():
            pos += 1
        out.append(ch)
        i += 1
    # the 5'- / -3' labels hold no letters, so positions need no correction for them
    return Marks("".join(out), positions)


def check_marks(marks: Marks, chirality: str, length: int, what: str = "sequence") -> List[str]:
    """Notes on ``marks`` for a helix of ``chirality``; :class:`MarkError` when a mark names the helix's own hand
    or a position beyond the sequence."""
    notes = []
    for pos, hand in sorted(marks.positions.items()):
        if pos >= length:
            raise MarkError(f"{what}: a mark after the last nucleotide")
        if hand == chirality:
            raise MarkError(f"{what}: nucleotide {pos + 1} is marked ({hand}), the hand of the whole helix; "
                            f"mark the nucleotides of the other hand ({'L' if chirality == 'D' else 'D'})")
    if marks.positions:
        where = ", ".join(f"{p + 1}" for p in sorted(marks.positions))
        other = "L" if chirality == "D" else "D"
        notes.append(f"{what}: {other} nucleotide(s) at {where} in the {chirality} helix: the mirrored monomer on "
                     "the base, its phosphodiesters fitted closed and the backbone around it relaxed (a starting "
                     "model: minimise before production)")
    return notes


# ------------------------------------------------------------------------------------------------ geometry
def _rotation(axis: np.ndarray, radians: float) -> np.ndarray:
    return builder._turn_matrix(axis, math.degrees(radians))


def _rotvec(v: np.ndarray) -> np.ndarray:
    theta = float(np.linalg.norm(v))
    if theta < 1e-12:
        return np.eye(3)
    return builder._turn_matrix(v / theta, math.degrees(theta))


def _kabsch(mobile: np.ndarray, target: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Rotation R and shift t (proper, det +1) that put ``mobile`` on ``target``: x -> R x + t."""
    cm, ct = mobile.mean(axis=0), target.mean(axis=0)
    h = (mobile - cm).T @ (target - ct)
    u, _s, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return r, ct - cm @ r.T


def _angle(a, b, c) -> float:
    u, v = a - b, c - b
    return float(np.degrees(np.arccos(np.clip(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1))))


def _dihedral(a, b, c, d) -> float:
    b0, b1, b2 = a - b, c - b, d - c
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - np.dot(b0, b1n) * b1n, b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def _turn(xyz: Dict[str, np.ndarray], names: Sequence[str], a: str, b: str, radians: float) -> None:
    """Turn the atoms ``names`` of ``xyz`` (in place) about the bond a->b."""
    if not radians:
        return
    r = _rotation(xyz[b] - xyz[a], radians)
    for n in names:
        if n in xyz:
            xyz[n] = (xyz[n] - xyz[b]) @ r.T + xyz[b]


@dataclass
class SiteReport:
    """One new nucleotide after the fit: per junction (label, O3'-P, C3'-O3'-P, O3'-P-O5', P-O5'-C5'), chi, how
    far its base moved, the closest heavy-atom contact and the relaxation's final cost."""

    label: str
    junctions: List[Tuple[str, float, float, float, float]]
    chi: float
    base_move: float
    contact: float
    cost: float

    @property
    def closed(self) -> bool:
        return all(abs(d - O3P) <= CLOSED_BOND and abs(a1 - C3O3P) <= CLOSED_ANGLE and abs(a2 - O3PO5) <= CLOSED_ANGLE
                   and abs(a3 - PO5C5) <= CLOSED_ANGLE for _j, d, a1, a2, a3 in self.junctions)

    def note(self, other_hand: str) -> str:
        joins = "; ".join(f"{j}: O3'-P {d:.2f} Å, C3'-O3'-P {a1:.1f}°, O3'-P-O5' {a2:.1f}°, P-O5'-C5' {a3:.1f}°"
                          for j, d, a1, a2, a3 in self.junctions)
        text = (f"{other_hand} nucleotide {self.label}: mirrored monomer on the base, junctions fitted and the "
                f"backbone relaxed {RELAX_SPAN} nucleotides either side; chi {self.chi:.0f}° (raw value), base moved "
                f"{self.base_move:.2f} Å r.m.s., closest contact {self.contact:.2f} Å; {joins}")
        if not self.closed:
            text = f"WARNING: junction not closed to its targets (relaxation cost {self.cost:.3f}): " + text
        return text


def _graph(atoms: List[Tuple[Tuple[int, int, str], np.ndarray]]) -> Dict[int, Set[int]]:
    """Covalent bonds of the helix as built, by distance (heavy atoms 1.9 Å, a hydrogen 1.25 Å)."""
    xyz = np.array([x for _k, x in atoms])
    heavy = np.array([not k[2].startswith("H") for k, _x in atoms])
    adj: Dict[int, Set[int]] = {i: set() for i in range(len(atoms))}
    for i in range(len(atoms)):
        d = np.linalg.norm(xyz[i + 1:] - xyz[i], axis=1)
        limit = np.where(heavy[i + 1:] & heavy[i], 1.9, 1.25)
        for j in np.nonzero(d < limit)[0]:
            adj[i].add(i + 1 + int(j))
            adj[i + 1 + int(j)].add(i)
    return adj


def _near(adj: Dict[int, Set[int]], start: int, depth: int = 3) -> Set[int]:
    """The atoms within ``depth`` bonds of ``start`` (itself included)."""
    seen, frontier = {start}, {start}
    for _ in range(depth):
        frontier = {j for i in frontier for j in adj[i]} - seen
        seen |= frontier
    return seen


def _polar_h(atoms, adj) -> Set[int]:
    return {i for i, (key, _x) in enumerate(atoms) if key[2].startswith("H") and any(atoms[j][0][2][0] in POLAR
                                                                                      for j in adj[i])}


def _limit(a: str, b: str, a_polar_h: bool, b_polar_h: bool) -> float:
    """The builder's fit distance for atoms named a and b (``builder.CONTACT_FIT``)."""
    ha, hb = a.startswith("H"), b.startswith("H")
    ea, eb = a[0], b[0]
    if ha and hb:
        return builder.CONTACT_FIT["hh"]
    if ha or hb:
        h_polar, other = (a_polar_h, eb) if ha else (b_polar_h, ea)
        return builder.CONTACT_FIT["polar"] if h_polar and other in POLAR else builder.CONTACT_FIT["hx"]
    return builder.CONTACT_FIT["hbond"] if ea in POLAR and eb in POLAR else builder.CONTACT_FIT["heavy"]


def _model(built) -> Dict[Tuple[int, int, str], np.ndarray]:
    return {(s, k, n): x for s, (_c, _f, res) in enumerate(built) for k, (_b, at) in enumerate(res) for n, x in at}


def swap_hands(built, sites: Sequence[Tuple[int, int]], na: str, hydrogens: bool) -> List[SiteReport]:
    """Put a mirrored nucleotide at every (strand, position) of ``sites`` in ``built`` (the builder's strands:
    [(chain, first number, [(base, [(atom name, xyz)])])], helix frame, before any mirroring), in place: the rigid
    fit, then the relaxation (module docstring).  Returns one :class:`SiteReport` per site, in the order given."""
    from scipy.optimize import least_squares

    from .chimera import _phosphate_oxygens

    reports = []
    for si, k in sites:
        chain, first, residues = built[si]
        base, atoms = residues[k]
        prev = dict(residues[k - 1][1]) if k > 0 else None
        nxt = dict(residues[k + 1][1]) if k + 1 < len(residues) else None
        here = dict(atoms)
        if prev is not None and "P" not in here:
            raise MarkError(f"{chain}{first + k}: no phosphate to join")
        # the mirrored monomer, base and C1' on the D nucleotide's
        tmpl = {n: x * np.array([-1.0, 1.0, 1.0]) for n, x in builder.template(base, hydrogens, na).items()}
        ring = list(builder._base_atoms(base, False, na)) + ["C1'"]
        r, t = _kabsch(np.array([tmpl[n] for n in ring]), np.array([here[n] for n in ring]))
        tmpl = {n: x @ r.T + t for n, x in tmpl.items()}
        names = [n for n, _x in atoms]
        start = {n: tmpl[n] for n in names if n in tmpl}
        base_set = set(builder._base_atoms(base, hydrogens, na))
        glyco = builder.GLYCOSIDIC[base]
        centre = np.mean([here[n] for n in ring], axis=0)
        # the helix as first built: its bonds, and the contacts of the atoms that move
        everything = [(key, x) for key, x in _model(built).items()]
        index = {key: i for i, (key, _x) in enumerate(everything)}
        adj = _graph(everything)
        polar_h = _polar_h(everything, adj)
        moving = [index[(si, k, n)] for n in names if n in start]
        moving += [index[(si, k + 1, n)] for n in GAMMA_SIDE if nxt is not None and (si, k + 1, n) in index]
        moving_set = set(moving)
        others = [i for i, (_key, x) in enumerate(everything)
                  if i not in moving_set and np.linalg.norm(x - centre) < 16.0]
        pairs = []  # (moving atom, other atom, limit), four or more bonds apart
        for i in moving:
            close = _near(adj, i)
            for j in others + [m for m in moving if m > i]:
                if j in close:
                    continue
                ki, kj = everything[i][0], everything[j][0]
                if ki[:2] == kj[:2] and j in moving_set and (
                        ki[:2] == (si, k) or (ki[2] in GAMMA_SIDE) == (kj[2] in GAMMA_SIDE)):
                    continue  # the new nucleotide is rigid, and so is each side of a gamma turn
                lim = _limit(ki[2], kj[2], i in polar_h, j in polar_h)
                if ki[:2] != (si, k) and kj[:2] != (si, k):  # no tighter than the helix as built has them
                    lim = min(lim, float(np.linalg.norm(everything[i][1] - everything[j][1])))
                pairs.append((i, j, lim))
        pair_i = np.array([i for i, _j, _l in pairs], dtype=int)
        pair_j = np.array([j for _i, j, _l in pairs], dtype=int)
        pair_lim = np.array([lim for _i, _j, lim in pairs])
        xyz_all = np.array([x for _k, x in everything])
        new_rows = {index[(si, k, n)]: n for n in start}
        next_rows = {index[(si, k + 1, n)]: n for n in GAMMA_SIDE if nxt is not None and (si, k + 1, n) in index}

        def place(x):
            dchi, dg, db, dgn, dbn = x[:5]
            rot, shift = _rotvec(x[5:8]), x[8:11]
            crank_a, crank_b = x[11:13]
            cur = {n: v.copy() for n, v in start.items()}
            _turn(cur, [n for n in cur if n not in base_set and n != "C1'"], "C1'", glyco[0], dchi)
            if prev is not None:
                _turn(cur, GAMMA_SIDE, "C4'", "C5'", dg)
                _turn(cur, BETA_SIDE, "C5'", "O5'", db)
            cur = {n: (v - centre) @ rot.T + centre + shift for n, v in cur.items()}
            nn = None
            if nxt is not None:
                nn = {n: v.copy() for n, v in nxt.items()}
                _turn(nn, GAMMA_SIDE, "C4'", "C5'", dgn)
                _turn(nn, BETA_SIDE, "C5'", "O5'", dbn)
            # the crankshafts: a phosphate turned about the line between its two ester oxygens (both P-O bonds keep
            # their lengths)
            if prev is not None:
                if crank_a:
                    a, b = prev["O3'"], cur["O5'"]
                    cur["P"] = (cur["P"] - b) @ _rotation(b - a, crank_a).T + b
                cur["OP1"], cur["OP2"] = _phosphate_oxygens(prev["O3'"], cur["O5'"], cur["P"], -1.0)
            if nn is not None:
                if crank_b:
                    a, b = cur["O3'"], nn["O5'"]
                    nn["P"] = (nn["P"] - b) @ _rotation(b - a, crank_b).T + b
                nn["OP1"], nn["OP2"] = _phosphate_oxygens(cur["O3'"], nn["O5'"], nn["P"], 1.0)
            return cur, nn

        def residuals(x, contacts=True):
            cur, nn = place(x)
            res = []
            for _j, d, a1, a2, a3 in _junctions(chain, first, k, prev, cur, nn):
                res += [W_BOND * (d - O3P), W_ANGLE * math.radians(a1 - C3O3P), W_ANGLE * math.radians(a2 - O3PO5),
                        W_ANGLE * math.radians(a3 - PO5C5)]
            res += [W_CHI * x[0]] + list(W_TURN * x[1:5]) + list(W_RIGID * x[5:11]) + list(W_CRANK * x[11:13])
            if contacts and pairs:
                xyz = xyz_all.copy()
                for row, n in new_rows.items():
                    xyz[row] = cur[n]
                for row, n in next_rows.items():
                    xyz[row] = nn[n]
                gap = pair_lim - np.linalg.norm(xyz[pair_i] - xyz[pair_j], axis=1)
                res += list(W_CONTACT * np.maximum(gap, 0.0))
            return np.array(res)

        lo, hi = np.full(NVAR, -np.inf), np.full(NVAR, np.inf)
        lo[[1, 3]], hi[[1, 3]] = -math.radians(GAMMA_LIMIT), math.radians(GAMMA_LIMIT)
        starts = []
        for chi0 in CHI_STARTS:
            for ca in (CRANK_STARTS if prev is not None else (0,)):
                for cb in (CRANK_STARTS if nxt is not None else (0,)):
                    x0 = np.zeros(NVAR)
                    x0[0], x0[11], x0[12] = math.radians(chi0), math.radians(ca), math.radians(cb)
                    fit = least_squares(lambda x: residuals(x, contacts=False), x0, method="trf", bounds=(lo, hi))
                    full = residuals(fit.x)
                    starts.append((0.5 * float(full @ full), fit.x))
        starts.sort(key=lambda s: s[0])
        best = min((least_squares(residuals, x0, method="trf", bounds=(lo, hi)) for _c, x0 in starts[:4]),
                   key=lambda f: f.cost)
        cur, nn = place(best.x)
        for n in ("HO5'", "HO3'"):  # terminal hydroxyls of the new nucleotide, as the builder places them
            if n in names:
                c, o = ("C5'", "O5'") if n == "HO5'" else ("C3'", "O3'")
                cur[n] = builder._place(cur["C4'"], cur[c], cur[o], builder.BOND_H["oh"], 109.5, 180.0)
        missing = [n for n in names if n not in cur]
        if missing:  # pragma: no cover - the template has every atom the builder's residue has
            raise MarkError(f"{chain}{first + k}: no {', '.join(missing)} for the other hand")
        residues[k] = (base, [(n, cur[n]) for n in names])
        if nn is not None:
            residues[k + 1] = (residues[k + 1][0], [(n, nn[n]) for n, _x in residues[k + 1][1]])
        cost = _relax(built, si, k, everything, adj, polar_h, na)
        # the report, on the relaxed model
        model = _model(built)
        cur = dict(residues[k][1])
        nn = dict(residues[k + 1][1]) if nxt is not None else None
        prev = dict(residues[k - 1][1]) if k > 0 else None
        closest = min((float(np.linalg.norm(model[everything[i][0]] - model[everything[j][0]])) for i, j, _l in pairs
                       if not everything[i][0][2].startswith("H") and not everything[j][0][2].startswith("H")),
                      default=float("inf"))
        move = float(np.sqrt(np.mean([np.sum((cur[n] - here[n]) ** 2) for n in ring])))
        chi = _dihedral(*(cur[n] for n in ("O4'", "C1'", glyco[0], glyco[1])))
        reports.append(SiteReport(f"{chain}{first + k}", _junctions(chain, first, k, prev, cur, nn), chi, move,
                                  closest, cost))
    return reports


def _junctions(chain, first, k, prev, cur, nn) -> List[Tuple[str, float, float, float, float]]:
    """The two phosphodiesters of nucleotide k (atoms by name: ``prev``, ``cur``, ``nn``), each (label, O3'-P,
    C3'-O3'-P, O3'-P-O5', P-O5'-C5')."""
    out = []
    for a, b, i in ((prev, cur, k - 1), (cur, nn, k)):
        if a is not None and b is not None:
            out.append((f"{chain}{first + i}-{chain}{first + i + 1}", float(np.linalg.norm(b["P"] - a["O3'"])),
                        _angle(a["C3'"], a["O3'"], b["P"]), _angle(a["O3'"], b["P"], b["O5'"]),
                        _angle(b["P"], b["O5'"], b["C5'"])))
    return out


def _dihedrals(X: np.ndarray, quads: np.ndarray) -> np.ndarray:
    """Dihedral angles (radians) of the atom quadruples ``quads`` (rows of indices into ``X``)."""
    if not len(quads):
        return np.zeros(0)
    a, b, c, d = (X[quads[:, i]] for i in range(4))
    b0, b1, b2 = a - b, c - b, d - c
    b1n = b1 / np.linalg.norm(b1, axis=1)[:, None]
    v = b0 - np.einsum("ij,ij->i", b0, b1n)[:, None] * b1n
    w = b2 - np.einsum("ij,ij->i", b2, b1n)[:, None] * b1n
    return np.arctan2(np.einsum("ij,ij->i", np.cross(b1n, v), w), np.einsum("ij,ij->i", v, w))


def _volume(c, a, b, d) -> np.ndarray:
    """Signed volumes (a-c)·((b-c)×(d-c)) of stacked atoms (arrays of shape (n, 3))."""
    return np.einsum("ij,ij->i", a - c, np.cross(b - c, d - c))


def _relax(built, si: int, k: int, ref, adj, polar_h: Set[int], na: str) -> float:
    """Relax the sugar-phosphate backbone of nucleotides k-RELAX_SPAN..k+RELAX_SPAN of strand ``si`` of ``built``
    in place (module docstring); ``ref`` is the helix as first built ([(key, xyz)]), ``adj`` its bonds.  Returns
    the final cost."""
    from scipy.optimize import least_squares
    from scipy.sparse import lil_matrix

    model = _model(built)
    keys = [key for key, _x in ref]
    index = {key: i for i, key in enumerate(keys)}
    nres = len(built[si][2])
    bases = {k2: set(builder._base_atoms(built[si][2][k2][0], True, na)) for k2 in range(nres)}
    free = [i for i, key in enumerate(keys)
            if key[0] == si and abs(key[1] - k) <= RELAX_SPAN and key[2] not in bases[key[1]]]
    free_set = set(free)
    xyz0 = np.array([model[key] for key in keys])
    refxyz = np.array([x for _k, x in ref])
    near = np.min(np.linalg.norm(xyz0[:, None, :] - xyz0[None, free, :], axis=2), axis=1) < 8.0
    local = sorted(set(np.nonzero(near)[0].tolist()) | free_set)
    pos = {g: li for li, g in enumerate(local)}
    fidx = np.array([pos[g] for g in free])
    bonds, angles, vols = [], [], []
    for g in local:
        for h in adj[g]:
            if h in pos and g < h and (g in free_set or h in free_set):
                d0 = float(np.linalg.norm(refxyz[g] - refxyz[h]))
                if {keys[g][2], keys[h][2]} == {"O3'", "P"} and keys[g][1] != keys[h][1]:
                    d0 = O3P
                bonds.append((pos[g], pos[h], d0))
        nb = sorted((h for h in adj[g] if h in pos), key=lambda h: keys[h])
        for ia in range(len(nb)):
            for ib in range(ia + 1, len(nb)):
                a, b = nb[ia], nb[ib]
                if a in free_set or b in free_set or g in free_set:
                    angles.append((pos[a], pos[g], pos[b], math.radians(_angle(refxyz[a], refxyz[g], refxyz[b]))))
        if g in free_set and len(nb) >= 3:  # the hand of the centre as it stands now (after the rigid fit)
            quad = [g] + nb[:3]
            vols.append(tuple(pos[x] for x in quad) + (float(_volume(*(xyz0[[x]] for x in quad))[0]),))
    # epsilon (C4'-C3'-O3'-P) and zeta (C3'-O3'-P-O5') of each relaxed nucleotide towards the helix's (mirrored
    # for the new one): the phosphodiesters' own gauche(-) zeta, so that the junction turns alpha, as Blommers et al.
    # read DL7's 31P shifts, instead of both alpha and zeta trans
    torsions = []
    if R_EPSILON:
        for k2 in range(max(0, k - RELAX_SPAN), min(nres - 1, k + RELAX_SPAN + 1)):
            for names, weight in (((("C4'", 0), ("C3'", 0), ("O3'", 0), ("P", 1)), 1.0),
                                  ((("C3'", 0), ("O3'", 0), ("P", 1), ("O5'", 1)), R_ZETA / R_EPSILON)):
                quad = [index.get((si, k2 + d, n)) for n, d in names]
                if None in quad or any(q not in pos for q in quad) or not weight:
                    continue
                phi = math.radians(_dihedral(*(refxyz[q] for q in quad)))
                torsions.append(tuple(pos[q] for q in quad) + (-phi if k2 == k else phi, weight))
    contacts = []
    for g in free:
        close = _near(adj, g)
        for h in local:
            if h == g or h in close or (h in free_set and h < g) or np.linalg.norm(xyz0[g] - xyz0[h]) > 6.0:
                continue
            kg, kh = keys[g], keys[h]
            lim = _limit(kg[2], kh[2], g in polar_h, h in polar_h)
            if kg[:2] != (si, k) and kh[:2] != (si, k):  # no tighter than the helix as built has them
                lim = min(lim, float(np.linalg.norm(refxyz[g] - refxyz[h])))
            contacts.append((pos[g], pos[h], lim))
    B = np.array([b[:2] for b in bonds], dtype=int).reshape(-1, 2)
    B0 = np.array([b[2] for b in bonds])
    A = np.array([a[:3] for a in angles], dtype=int).reshape(-1, 3)
    A0 = np.array([a[3] for a in angles])
    V = np.array([v[:4] for v in vols], dtype=int).reshape(-1, 4)
    V0 = np.array([v[4] for v in vols])
    C = np.array([c[:2] for c in contacts], dtype=int).reshape(-1, 2)
    C0 = np.array([c[2] for c in contacts])
    T = np.array([t[:4] for t in torsions], dtype=int).reshape(-1, 4)
    T0 = np.array([t[4] for t in torsions])
    TW = np.array([t[5] for t in torsions])
    X0 = xyz0[local].copy()
    start = X0[fidx].ravel()

    def coords(v):
        X = X0.copy()
        X[fidx] = v.reshape(-1, 3)
        return X

    def residuals(v):
        X = coords(v)
        rb = R_BOND * (np.linalg.norm(X[B[:, 0]] - X[B[:, 1]], axis=1) - B0)
        u, w = X[A[:, 0]] - X[A[:, 1]], X[A[:, 2]] - X[A[:, 1]]
        cos = np.einsum("ij,ij->i", u, w) / (np.linalg.norm(u, axis=1) * np.linalg.norm(w, axis=1))
        ra = R_ANGLE * (np.arccos(np.clip(cos, -1.0, 1.0)) - A0)
        rv = R_VOLUME * (_volume(X[V[:, 0]], X[V[:, 1]], X[V[:, 2]], X[V[:, 3]]) - V0)
        rc = R_CONTACT * np.maximum(C0 - np.linalg.norm(X[C[:, 0]] - X[C[:, 1]], axis=1), 0.0)
        rt = R_EPSILON * TW * np.angle(np.exp(1j * (_dihedrals(X, T) - T0)))
        return np.concatenate([rb, ra, rv, rc, rt, R_PULL * (v - start)])

    # which coordinates each residual reads: a sparse Jacobian
    col = {li: j for j, li in enumerate(fidx)}
    blocks = [B, A, V, C, T]
    sparsity = lil_matrix((sum(len(b) for b in blocks) + len(start), len(start)), dtype=int)
    row = 0
    for block in blocks:
        for terms in block:
            for li in terms:
                if li in col:
                    sparsity[row, 3 * col[li]:3 * col[li] + 3] = 1
            row += 1
    for j in range(len(start)):
        sparsity[row + j, j] = 1
    fit = least_squares(residuals, start, jac_sparsity=sparsity, method="trf", max_nfev=400)
    X = coords(fit.x)
    for li, g in zip(fidx, free):
        model[keys[g]] = X[li]
    for k2 in range(max(0, k - RELAX_SPAN), min(nres, k + RELAX_SPAN + 1)):
        b, at = built[si][2][k2]
        built[si][2][k2] = (b, [(n, model[(si, k2, n)]) for n, _x in at])
    return float(fit.cost)
