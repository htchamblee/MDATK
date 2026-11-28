"""Regression tests of the external bug report on the geometry of the rebuilt (non-Watson-Crick) helices of
mdatk.builder: MDATK-BUG-107 (Hoogsteen duplexes and pyrimidine-motif triplexes unstacked), MDATK-BUG-109
(the helix fits scored contacts between three levels only) and MDATK-BUG-110 (the strand closure was
ill-conditioned: results moved with the linear-algebra kernel and with tiny changes of its start).

The measures are the bug report's, written here independently of mdatk.builder: one level is one base pair
or triple; TWIST and RISE are the screw mapping level i onto level i+1 (rigid fit of the base atoms and C1'
of every strand of the level); STACKING is the separation of the base planes of consecutive levels.  The
experimental values (mean, standard deviation) are those derived by tools/derive_hoogsteen_geometry.py
from the RNA triplexes PDB 3P22, 4PLX, 6SVS and 7JNH (47 steps) and from PDB 4JRD (hh, 9 steps)."""

import math
import os
import subprocess
import sys

import numpy as np
import pytest

from mdatk import builder as B
from mdatk import pdbtools as pt
from mdatk.spatial import kabsch

# (mean, standard deviation): twist (degrees), rise (Å), stacking (Å)
EXPERIMENT = {
    "hoogsteen": {"twist": (30.70, 3.02), "rise": (2.94, 0.25), "stacking": (3.28, 0.083)},
    "th": {"twist": (30.65, 1.91), "rise": (3.03, 0.19), "stacking": (3.27, 0.085)},
    "hh": {"twist": (40.95, 3.42), "rise": (3.71, 0.14), "stacking": (3.73, 0.098)},
}
# step-fit atoms: ring atoms, C1' and the exocyclic atoms common to A/G and to C/U (unlike levels alike)
STEP_ATOMS = {"A": ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4", "C1'"),
              "G": ("N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N3", "C4", "C1'"),
              "U": ("N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6", "C1'"),
              "C": ("N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6", "C1'")}
BASE_HEAVY = {"A": ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"),
              "G": ("N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4"),
              "U": ("N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"),
              "C": ("N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6")}
# donor-acceptor pairs (strand-1 base atom, partner atom) by (rule, strand-1 base, partner base)
HBONDS = {("wc", "A", "U"): (("N1", "N3"), ("N6", "O4")), ("wc", "G", "C"): (("N1", "N3"), ("N2", "O2"), ("O6", "N4")),
          ("hoogsteen", "A", "U"): (("N7", "N3"), ("N6", "O4")), ("hoogsteen", "G", "C"): (("N7", "N3"), ("O6", "N4")),
          ("hh", "A", "A"): (("N6", "N7"), ("N7", "N6"))}


def build(kind, seq, **kw):
    notes = []
    if kind == "th":
        text = B.build_helix(seq, triplex="hoogsteen", notes=notes, **kw)
    else:
        text = B.build_helix(seq, pairing=kind, notes=notes, **kw)
    return text, notes


def base_of(r):
    return pt.parse_residue_name(r.name).base


def levels(s, kind):
    """Residues of every level: strand 1, the Watson-Crick partner (antiparallel), the parallel partner."""
    one = s.segments[0]
    n = len(one)
    if kind == "th":
        return [(one[k], s.segments[1][n - 1 - k], s.segments[2][k]) for k in range(n)]
    return [(one[k], s.segments[1][k]) for k in range(n)]


def step_screw(x0, x1):
    """(twist degrees, rise Å) of the rigid fit of x0 onto x1."""
    rot, mc, rc = kabsch(x0, x1)
    t = rc - mc @ rot.T
    angle = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(rot) - 1) / 2))))
    w = np.array([rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]])
    return angle, float(t @ w / np.linalg.norm(w))


def plane(x):
    c = x.mean(axis=0)
    return c, np.linalg.svd(x - c)[2][2]


def measure(text, kind):
    """Per step: twist, rise, stacking; per link: O3'-P, C3'-O3'-P, O3'-P-O5'; per canonical pair: the
    donor-acceptor distances."""
    s = pt.read_pdb(text)
    lv = levels(s, kind)
    twist, rise, stack = [], [], []
    for l0, l1 in zip(lv, lv[1:]):
        x0 = np.array([r.coords()[a] for r in l0 for a in STEP_ATOMS[base_of(r)]])
        x1 = np.array([r.coords()[a] for r in l1 for a in STEP_ATOMS[base_of(r)]])
        tw, ri = step_screw(x0, x1)
        twist.append(tw)
        rise.append(ri)
        c0, n0 = plane(np.array([r.coords()[a] for r in l0 for a in BASE_HEAVY[base_of(r)]]))
        c1, n1 = plane(np.array([r.coords()[a] for r in l1 for a in BASE_HEAVY[base_of(r)]]))
        n1 = n1 if n0 @ n1 > 0 else -n1
        stack.append(abs((c1 - c0) @ (n0 + n1) / np.linalg.norm(n0 + n1)))
    link, a1, a2 = [], [], []
    for seg in s.segments:
        for r0, r1 in zip(seg, seg[1:]):
            c0, c1 = r0.coords(), r1.coords()
            o3, p = np.array(c0["O3'"]), np.array(c1["P"])
            link.append(np.linalg.norm(o3 - p))
            a1.append(angle(c0["C3'"], o3, p))
            a2.append(angle(o3, p, c1["O5'"]))
    hb = []
    rules = ("wc", "hoogsteen") if kind == "th" else (kind,)
    for level in lv:
        a = base_of(level[0])
        for partner, rule in zip(level[1:], rules):
            for x, y in HBONDS.get((rule, a, base_of(partner)), ()):
                hb.append(np.linalg.norm(np.subtract(level[0].coords()[x], partner.coords()[y])))
    return (np.array(twist), np.array(rise), np.array(stack), np.array(link), np.array(a1), np.array(a2),
            np.array(hb))


def angle(a, b, c):
    u, v = np.subtract(a, b), np.subtract(c, b)
    return math.degrees(math.acos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))


def check_geometry(text, notes, kind, uniform):
    twist, rise, stack, link, a1, a2, hb = measure(text, kind)
    exp = EXPERIMENT[kind]
    print(kind, f"twist {twist.mean():.2f} rise {rise.mean():.3f} stacking {stack.min():.2f}-{stack.max():.2f} "
          f"H-bonds {hb.min():.2f}-{hb.max():.2f} O3'-P {link.min():.3f}-{link.max():.3f} "
          f"C3'-O3'-P {a1.min():.1f}-{a1.max():.1f} O3'-P-O5' {a2.min():.1f}-{a2.max():.1f}")
    for name, values in (("twist", twist), ("rise", rise)):
        mean, sd = exp[name]
        got = values if uniform else np.array([values.mean()])  # mixed sequences: the mean step
        assert np.all(np.abs(got - mean) <= 2 * sd), (name, values)
    if kind == "hh":  # 4JRD itself
        assert np.all(np.abs(stack - exp["stacking"][0]) <= 2 * exp["stacking"][1]), stack
    else:
        assert stack.min() >= 3.0 and stack.max() <= 3.5, stack
    assert len(hb) and hb.min() >= 2.6 and hb.max() <= 3.2, hb
    assert link.min() >= 1.5 and link.max() <= 1.7, link
    assert np.all(np.abs(a1 - 119.7) <= 5.0), a1  # C3'-O3'-P (experiment 119.7 ± 1.1)
    assert np.all(np.abs(a2 - 104.0) <= 5.0), a2  # O3'-P-O5'
    assert any(n.startswith("No close contacts (") and "hydrogens included" in n for n in notes), \
        [n for n in notes if "contact" in n]


# --- MDATK-BUG-107: stacked Hoogsteen duplexes and pyrimidine-motif triplexes --------------------------

def test_experimental_constants_are_the_derived_ones():
    """The builder's constants are those of tools/derive_hoogsteen_geometry.py (as recorded here)."""
    for kind, name in (("hoogsteen", "hoogsteen"), ("th", "triplex-hoogsteen"), ("hh", "hh")):
        for key, (mean, sd) in EXPERIMENT[kind].items():
            got = B._EXPERIMENT[name][key]
            assert abs(got[0] - mean) < 0.01 and abs(got[1] - sd) < 0.01, (kind, key, got)
    assert B._EXPERIMENT["triplex-hoogsteen"]["twist"][2] == 47
    assert set(B.EXPERIMENTAL_KINDS) == {"hoogsteen", "triplex-hoogsteen", "hoogsteen:G", "triplex-hoogsteen:G"}


@pytest.mark.parametrize("kind, seq", [
    ("hoogsteen", "A" * 14),  # A·U
    ("hoogsteen", "G" * 12),  # G·C+
    ("th", "A" * 14),  # U·A-U
    ("th", "G" * 12),  # C+·G-C
    ("hh", "A" * 14),  # 4JRD, kept
])
def test_uniform_helices_are_stacked_like_the_crystal_structures(kind, seq):
    text, notes = build(kind, seq, hydrogens=True)
    check_geometry(text, notes, kind, uniform=True)


@pytest.mark.parametrize("kind, seq", [("hoogsteen", "AGAAGGAGAAGA"), ("th", "AAGAGAAGGA"), ("th", "GAAGAGGAAGAG")])
def test_mixed_helices_are_stacked(kind, seq):
    text, notes = build(kind, seq, hydrogens=True)
    check_geometry(text, notes, kind, uniform=False)
    assert not any(n.startswith("WARNING") and "O3'-P link" in n for n in notes)


def test_triplex_links_of_the_watson_crick_strand_are_not_strained():
    """0.1.2: the canonical triplex AAGAGAAGGA had C3'-O3'-P up to 128° and O3'-P-O5' up to 110.7° in the
    Watson-Crick strand (experiment 119.7 ± 1.1°)."""
    for chirality in ("D", "L"):
        text, _notes = build("th", "AAGAGAAGGA", chirality=chirality)
        *_x, a1, a2, _hb = measure(text, "th")
        assert np.abs(a1 - 119.7).max() <= 5.0 and np.abs(a2 - 104.0).max() <= 5.0, (chirality, a1, a2)


def test_c_plus_has_room_for_its_n3_proton():
    """G·C+ / C+·G-C: an N3 proton (N-H 1.01 Å on the external bisector of C2-N3-C4) H-bonds N7 of the G
    (H...N7 1.7-2.2 Å, nearly on the line) and touches nothing else (H-heavy >= 1.9 Å, H-H >= 2.0 Å)."""
    for kind, partner in (("hoogsteen", 1), ("th", 2)):
        s = pt.read_pdb(build(kind, "GGAGGAGG", hydrogens=True)[0])
        atoms = [(r, a.name, np.array(a.xyz)) for r in s.residues() for a in r.atoms]
        checked = 0
        for level in levels(s, kind):
            g, c = level[0].coords(), level[partner].coords()
            if base_of(level[0]) != "G":
                continue
            n3 = np.array(c["N3"])
            u = np.subtract(c["C2"], n3) / np.linalg.norm(np.subtract(c["C2"], n3))
            v = np.subtract(c["C4"], n3) / np.linalg.norm(np.subtract(c["C4"], n3))
            h = n3 - 1.01 * (u + v) / np.linalg.norm(u + v)
            d = np.linalg.norm(h - g["N7"])
            assert 1.7 <= d <= 2.2 and angle(n3, h, g["N7"]) >= 150.0, (kind, d)
            for r, name, x in atoms:
                if r is level[partner] and (name in ("N3", "C2", "C4") or np.linalg.norm(x - n3) < 1.2):
                    continue  # the C+ itself and its own N3 proton (written with hydrogens as CH HN3)
                if r is level[0] and name == "N7":
                    continue
                limit = 2.0 if name.startswith("H") else 1.9
                assert np.linalg.norm(h - x) >= limit, (kind, r.label, name, np.linalg.norm(h - x))
            checked += 1
        assert checked == 6


# --- MDATK-BUG-109: contacts over 12 levels -----------------------------------------------------------

def test_helix_fits_score_twelve_levels():
    for kind in ("hh",) + B.EXPERIMENTAL_KINDS:
        assert B._contact_pairs(kind)[2].max() == B.FIT_LEVELS - 1 == 11
        fit = B._helix_fit(kind)
        assert fit.contact >= B.CONTACT_REPORT["heavy"] and fit.contact_h >= B.CONTACT_REPORT["hh"], (kind, fit)


@pytest.mark.parametrize("kind", ["hh", "hoogsteen", "th"])
def test_fourteen_level_uniform_helices_have_no_close_contacts(kind):
    seq = "A" * 14
    text, notes = build(kind, seq, hydrogens=True)
    assert any(n.startswith("No close contacts (") and "hydrogens included" in n for n in notes)
    # an independent all-pairs check of the heavy atoms of residues four or more apart on a strand or on
    # different strands (strands interpenetrating from 5 levels on, 0.68 Å, in the report)
    s = pt.read_pdb(text)
    xyz, owner = [], []
    for si, seg in enumerate(s.segments):
        for ri, r in enumerate(seg):
            for a in r.atoms:
                if not a.name.startswith("H"):
                    xyz.append(a.xyz)
                    owner.append((si, ri))
    xyz = np.array(xyz)
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    o = np.array(owner)
    far = (o[:, None, 0] != o[None, :, 0]) | (np.abs(o[:, None, 1] - o[None, :, 1]) >= 2)
    assert d[far].min() >= 2.6, d[far].min()


def test_stored_experimental_fits_are_converged():
    """The fits of EXPERIMENTAL_KINDS are precomputed (_HELIX_START): refitting does not move them."""
    for kind in B.EXPERIMENTAL_KINDS:
        fit = B._helix_fit(kind)
        p, cost = B._solve_fit(kind, fit.params)
        screw = B._unpack_fit(kind, p)[0]
        assert abs(screw.twist - fit.screw.twist) < 0.05 and abs(screw.rise - fit.screw.rise) < 0.005, kind
        assert cost >= fit.cost - 0.01 * fit.cost - 1e-6, (kind, cost, fit.cost)


# --- MDATK-BUG-110: reproducible closures -------------------------------------------------------------

MIXED = [("hoogsteen", "AGAAGGAGAAGA"), ("th", "AAGAGAAGGA")]  # hh builds A·A levels only: uniform


def coordinates(text):
    return np.array([[float(line[30:38]), float(line[38:46]), float(line[46:54])] for line in text.splitlines()
                     if line.startswith(("ATOM", "HETATM"))])


@pytest.mark.parametrize("kind, seq", MIXED)
def test_closure_is_insensitive_to_tiny_changes_of_its_start(kind, seq, monkeypatch):
    """0.1.2: a change of 1e-8 of the closure's start moved atoms by up to 0.04 Å (other BLAS kernels:
    0.1 Å).  Now within the 0.001 Å of the PDB coordinates."""
    ref = coordinates(build(kind, seq)[0])
    close = B._close_levels

    def perturbed(placed, bases, steps, start, *args, **kw):
        rng = np.random.default_rng(3)
        start = [np.asarray(q, dtype=float) + 1e-8 * rng.standard_normal(np.shape(q)) for q in start]
        return close(placed, bases, steps, start, *args, **kw)

    monkeypatch.setattr(B, "_close_levels", perturbed)
    assert np.abs(coordinates(build(kind, seq)[0]) - ref).max() <= 0.001 + 1e-9


def test_closure_is_reproducible_with_other_blas_kernels(tmp_path):
    """The same models with other OpenBLAS kernels / thread counts (OPENBLAS_CORETYPE, OPENBLAS_NUM_THREADS:
    ignored by other BLAS libraries) in fresh processes."""
    script = tmp_path / "build.py"
    script.write_text(
        "import sys\nfrom mdatk import builder as B\n"
        "for kind, seq in " + repr(MIXED) + ":\n"
        "    kw = dict(triplex='hoogsteen') if kind == 'th' else dict(pairing=kind)\n"
        "    sys.stdout.write(B.build_helix(seq, **kw))\n")
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = []
    for env in ({}, {"OPENBLAS_NUM_THREADS": "1", "OPENBLAS_CORETYPE": "Haswell"},
                {"OPENBLAS_NUM_THREADS": "3", "OPENBLAS_CORETYPE": "Sandybridge"}):
        e = dict(os.environ, PYTHONPATH=root + os.pathsep + os.environ.get("PYTHONPATH", ""), **env)
        out.append(coordinates(subprocess.run([sys.executable, str(script)], env=e, capture_output=True, text=True,
                                              check=True, timeout=900).stdout))
    for other in out[1:]:
        assert other.shape == out[0].shape and np.abs(other - out[0]).max() <= 0.001 + 1e-9
