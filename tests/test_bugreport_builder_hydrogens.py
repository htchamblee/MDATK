"""MDATK-BUG-115: the Watson-Crick A-RNA helix with hydrogens had H2'(i)-H6/H8(i+1) at 1.57-1.70 Å.

The Arnott fiber monomer on its 11-fold screw put C6 / C8 of nucleotide i+1 0.3 Å closer to C2' of nucleotide i
than crystal A-RNA (C2'(i)-C6/C8(i+1) 3.47-3.61 Å); the hydrogen placement was not the cause (MDATK's H2' rule on
experimental heavy atoms gives the crystal distances below).  The helix now uses the repeat unit that
tools/derive_arna_unit.py derives from 13 RNA duplex crystal structures at 0.95-1.2 Å (tools/arna_unit.json).

Experimental means +- SD of the derivation set (95 Watson-Crick paired, stacked steps, both strands; hydrogens
placed with mdatk.builder._hydrogens on the deposited heavy atoms); the wider set of 20 entries (128 steps, the
sarcin-ricin loop stems and twinned 466D included) gives 3.79 +- 0.13, 3.92 +- 0.19, 2.20 +- 0.17, 2.32 +- 0.23 Å."""

import hashlib
import json
import math
import os

import numpy as np
import pytest

from mdatk import builder as B
from mdatk import pdbtools as pt

HERE = os.path.dirname(os.path.abspath(__file__))
UNIT_JSON = os.path.join(os.path.dirname(HERE), "tools", "arna_unit.json")
EXPERIMENT = {"C2'-C6": (3.797, 0.115), "C2'-C8": (3.901, 0.186), "H2'-H6": (2.234, 0.147), "H2'-H8": (2.303, 0.227)}
# sha256 of _core_template (A, C, G, U; 6 decimals) at e71edb0, before the Watson-Crick unit changed
CORE_SHA256 = "c161977946581cf2146ff7e98d59c027099868f314e12a837a1b260b44d00a57"


def _angle(a, b, c):
    u, v = a - b, c - b
    return math.degrees(math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1.0, 1.0)))


def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return math.degrees(math.atan2(np.cross(b1, v) @ w, v @ w))


def _pucker(a):
    nu = [_dihedral(a["C4'"], a["O4'"], a["C1'"], a["C2'"]), _dihedral(a["O4'"], a["C1'"], a["C2'"], a["C3'"]),
          _dihedral(a["C1'"], a["C2'"], a["C3'"], a["C4'"]), _dihedral(a["C2'"], a["C3'"], a["C4'"], a["O4'"]),
          _dihedral(a["C3'"], a["C4'"], a["O4'"], a["C1'"])]
    s = math.sin(math.radians(36)) + math.sin(math.radians(72))
    p = math.degrees(math.atan(((nu[4] + nu[1]) - (nu[3] + nu[0])) / (2 * nu[2] * s)))
    p = (p + (180 if nu[2] < 0 else 0)) % 360
    return p, nu[2] / math.cos(math.radians(p))


def _residues(text):
    s = pt.read_pdb(text)
    res = list(s.residues())
    return s, res, [{a.name: np.array(a.xyz) for a in r.atoms} for r in res], \
        [pt.parse_residue_name(r.name).base for r in res]


def _contacts(text):
    s, res, _atoms, bases = _residues(text)
    res_atoms = [[(a.name, np.array(a.xyz)) for a in r.atoms] for r in res]
    segs, k = [], 0
    for seg in s.segments:
        segs.append(list(range(k, k + len(seg))))
        k += len(seg)
    return B._close_contacts(res_atoms, segs, bases)


def _steps(text):
    """Per strand, consecutive nucleotides (i, i+1) as (atoms, base) pairs."""
    s, res, atoms, bases = _residues(text)
    out, k = [], 0
    for seg in s.segments:
        idx = list(range(k, k + len(seg)))
        out += [((atoms[i], bases[i]), (atoms[j], bases[j])) for i, j in zip(idx, idx[1:])]
        k += len(seg)
    return out


@pytest.mark.parametrize("chirality", ["D", "L"])
def test_h2_h6_h8_and_c2_c6_c8_within_one_sd_of_crystal_a_rna(chirality):
    """The report's case: every H2'(i)-H6/H8(i+1) and C2'(i)-C6/C8(i+1) of the duplex within one SD of the crystal
    mean (was 1.57-1.70 / 3.47-3.61 Å), none of the 22 H-H contacts under 2.0 Å left."""
    text = B.build_helix("GCAUGCAUGCAU", hydrogens=True, chirality=chirality)
    seen = set()
    for (x, _b1), (y, b2) in _steps(text):
        cx, hx = ("C8", "H8") if b2 in "AG" else ("C6", "H6")
        for key, d in ((f"C2'-{cx}", np.linalg.norm(x["C2'"] - y[cx])),
                       (f"H2'-{hx}", np.linalg.norm(x["H2'"] - y[hx]))):
            mean, sd = EXPERIMENT[key]
            assert abs(d - mean) <= sd, (key, d)
            seen.add(key)
    assert seen == set(EXPERIMENT)
    assert _contacts(text) == []
    assert _contacts(B.build_helix("GCAUGCAUGCAU", hydrogens=False, chirality=chirality)) == []


def test_heavy_atoms_do_not_depend_on_hydrogens_and_single_strand_is_strand_one():
    with_h = {(r.chain, r.resseq, a.name): a.xyz for r in pt.read_pdb(B.build_helix("GGACUAGCUUCC", hydrogens=True))
              .residues() for a in r.atoms}
    heavy = {(r.chain, r.resseq, a.name): a.xyz for r in pt.read_pdb(B.build_helix("GGACUAGCUUCC")).residues()
             for a in r.atoms}
    assert heavy and all(with_h[k] == v for k, v in heavy.items())
    single = {(r.resseq, a.name): a.xyz for r in pt.read_pdb(B.build_helix("GGACUAGCUUCC", partner="none",
                                                                            center=False)).residues() for a in r.atoms}
    duplex = {(r.resseq, a.name): a.xyz for r in pt.read_pdb(B.build_helix("GGACUAGCUUCC", center=False)).residues()
              if r.chain == "A" for a in r.atoms}
    assert single == duplex


def test_links_pucker_chi_and_pairs_of_the_unit():
    """O3'-P closed at the crystal geometry, C3'-endo sugars, Watson-Crick pairs as in the crystal structures."""
    text = B.build_helix("GGACUAGCUUCCAGUC", hydrogens=True)
    for (x, b1), (y, _b2) in _steps(text):
        assert 1.59 <= np.linalg.norm(x["O3'"] - y["P"]) <= 1.61
        assert abs(_angle(x["C3'"], x["O3'"], y["P"]) - 120.3) <= 1.0  # crystal 120.3 +- 0.9
        assert abs(_angle(x["O3'"], y["P"], y["O5'"]) - 104.8) <= 1.5  # crystal 104.8 +- 1.5
        phase, amplitude = _pucker(x)
        assert 5.0 <= phase <= 20.0 and 41.0 <= amplitude <= 47.0  # crystal 12.0 +- 3.0, 43.5 +- 2.2 (C3'-endo)
        n, c = ("N9", "C4") if b1 in "AG" else ("N1", "C2")
        assert -166.0 <= _dihedral(x["O4'"], x["C1'"], x[n], x[c]) <= -156.0  # chi, crystal -161.9 +- 3.9
    _s, res, atoms, bases = _residues(text)
    half = len(res) // 2
    for k in range(half):
        p, q = atoms[k], atoms[len(res) - 1 - k]
        assert 10.5 <= np.linalg.norm(p["C1'"] - q["C1'"]) <= 10.75  # crystal 10.60 +- 0.12
        pair = bases[k] + bases[len(res) - 1 - k]
        if pair in ("GC", "CG"):
            g, c = (p, q) if pair == "GC" else (q, p)
            hb = [("O6", "N4"), ("N1", "N3"), ("N2", "O2")]
        else:
            g, c = (p, q) if pair == "AU" else (q, p)
            hb = [("N6", "O4"), ("N1", "N3")]
        for u, v in hb:
            assert 2.78 <= np.linalg.norm(g[u] - c[v]) <= 3.0


def test_screw_and_unit_match_the_recorded_derivation():
    """builder.py holds the constants tools/derive_arna_unit.py printed (tools/arna_unit.json), the repeat unit
    within 0.1 Å of the experimental mean nucleotide after regularisation."""
    with open(UNIT_JSON, encoding="utf-8") as fh:
        unit = json.load(fh)
    c = unit["constants"]
    assert (B.TWIST, B.RISE) == (c["TWIST"], c["RISE"])
    assert B._WC_BASE_TURN == (tuple(c["_WC_BASE_TURN"][0]), c["_WC_BASE_TURN"][1])
    assert B._WC_BASE_SHIFT == tuple(c["_WC_BASE_SHIFT"])
    assert B._WC_BACKBONE == tuple(tuple(r) for r in c["_WC_BACKBONE"])
    assert unit["entries"] == ["1QCU", "2V7R", "2VUQ", "3GVN", "3NJ6", "434D", "5AY3", "5DA6", "6XUR", "7QUA", "8PFQ",
                               "9EN6", "9YDI"] and unit["n_units"] == 95
    assert max(unit["regularised_shift"].values()) < 0.1 and unit["base_move_rms"] < 0.1
    for key, (mean, sd) in EXPERIMENT.items():
        assert unit["experiment_steps"][key]["mean"] == pytest.approx(mean, abs=5e-4)
        assert unit["experiment_steps"][key]["sd"] == pytest.approx(sd, abs=5e-4)


def test_template_bases_are_the_arnott_bases_moved_rigidly():
    """The base geometry (and so mutate's glycosidic-frame superposition) is the Arnott base's: every base atom and
    C1' of the template is the Arnott table moved by one rotation and shift."""
    turn = B._turn_matrix(np.array(B._WC_BASE_TURN[0]), B._WC_BASE_TURN[1])
    for b in "ACGU":
        t = B.template(b, hydrogens=False)
        for n, r, p, z in B._BACKBONE[-1:] + B._BASES[b]:
            assert np.allclose(t[n], B._cartesian(r, p, z) @ turn.T + np.array(B._WC_BASE_SHIFT), atol=1e-12)


def test_wobble_pairs_keep_their_h_bonds():
    # the three turns fitted to crystal G·U pairs (MDATK-BUG-132): G O6-U N3 2.78 Å (crystal 2.80 ± 0.08), G N1-U O2
    # 2.89 Å (2.88 ± 0.08)
    g = B.template("G", hydrogens=False)
    u = B.template("U", hydrogens=False)
    B._wobble_turns(g, "G", False)
    B._wobble_turns(u, "U", False)
    u = {n: B._dyad(x) for n, x in u.items()}
    assert np.linalg.norm(g["O6"] - u["N3"]) == pytest.approx(2.78, abs=0.01)
    assert np.linalg.norm(g["N1"] - u["O2"]) == pytest.approx(2.89, abs=0.01)


def test_core_of_the_other_pairings_is_unchanged():
    """The non-Watson-Crick kinds and triplexes put the Arnott base on the 4JRD nucleotide (_core_template) from the
    fiber tables, not from the Watson-Crick unit: unchanged from e71edb0, and independent of template()."""
    text = ";".join(f"{b}:{n}:{x:.6f},{y:.6f},{z:.6f}" for b in "ACGU" for n, (x, y, z) in B._core_template(b))
    assert hashlib.sha256(text.encode()).hexdigest() == CORE_SHA256
    cached = {b: B._core_template(b) for b in "ACGU"}
    B._core_template.cache_clear()
    try:
        import unittest.mock as mock

        with mock.patch.object(B, "template", side_effect=AssertionError("template() used")):
            assert {b: B._core_template(b) for b in "ACGU"} == cached
    finally:
        B._core_template.cache_clear()
