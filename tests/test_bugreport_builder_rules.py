"""Regression tests of the external bug report on the RNA structure builder: forms RNA is not known to adopt
are refused (MDATK-BUG-108), hh pairs are A·A only (MDATK-BUG-112), the Hoogsteen kinds need a purine on
strand 1 (MDATK-BUG-113), base pairs without a base-base H-bond and strained link angles are reported
(MDATK-BUG-111), and the C+ of G·C+ Hoogsteen pairs is N3-protonated, CH, in a model with hydrogens
(MDATK-BUG-114).

The rebuilt helices take seconds each: the builds are few and short.  The GUI test runs under xvfb-run -a
(skipped without a display)."""

import os

import numpy as np
import pytest

from mdatk import builder as B
from mdatk import pdbtools as pt

# atom names of the wwPDB CCD component CH (N3-protonated cytidine-5'-monophosphate,
# https://files.rcsb.org/ligands/download/CH.cif), less the leaving OP3 / HOP3 and the HOP2 of a protonated
# phosphate
CCD_CH = {"P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'", "N1", "C2", "O2",
          "N3", "C4", "N4", "C5", "C6", "H5'", "H5''", "H4'", "H3'", "HO3'", "H2'", "HO2'", "H1'", "HN3", "H41",
          "H42", "H5", "H6"}
DONORS = {"A": ("N6",), "G": ("N1", "N2"), "C": ("N4",), "U": ("N3",)}  # (written out independently)
ACCEPTORS = {"A": ("N1", "N3", "N7"), "G": ("O6", "N3", "N7"), "C": ("O2", "N3"), "U": ("O2", "O4")}
_BUILT = {}


def built(seq, **kw):
    """(PDB text, notes) of build_helix (cached)."""
    key = (seq, tuple(sorted(kw.items())))
    if key not in _BUILT:
        notes = []
        _BUILT[key] = (B.build_helix(seq, notes=notes, **kw), notes)
    return _BUILT[key]


def closest_donor_acceptor(r1, r2):
    b1, b2 = (pt.parse_residue_name(r.name).base for r in (r1, r2))
    c1, c2 = r1.coords(), r2.coords()
    pairs = [(x, y) for x in DONORS[b1] for y in ACCEPTORS[b2]] + [(x, y) for x in ACCEPTORS[b1] for y in DONORS[b2]]
    return min(float(np.linalg.norm(np.subtract(c1[x], c2[y]))) for x, y in pairs)


def angle(a, b, c):
    u, v = np.subtract(a, b), np.subtract(c, b)
    return float(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))


def warnings(notes, text):
    return [n for n in notes if n.startswith("WARNING") and text in n]


# --- MDATK-BUG-108: forms RNA is not known to adopt ---------------------------------------------------------

REFUSED = [(dict(pairing="reverse-wc"), "RNA is not known to form parallel reverse Watson-Crick",
            "the reverse-wc pairing is not built"),
           (dict(pairing="reverse-hoogsteen"), "RNA is not known to form the antiparallel reverse-Hoogsteen",
            "the reverse-hoogsteen pairing is not built"),
           (dict(triplex="reverse-hoogsteen"), "RNA is not known to form the purine-motif (reverse-Hoogsteen) "
            "triplex", "the reverse-hoogsteen triplex is not built")]


@pytest.mark.parametrize("kw, what, end", REFUSED)
def test_rna_forms_not_known_are_refused_by_the_library(kw, what, end):
    for extra in ({}, dict(chirality="L", hydrogens=True), dict(partner="UCUCU")):
        with pytest.raises(B.BuildError) as err:
            B.build_helix("AGAGA", **kw, **extra)
        assert what in str(err.value) and str(err.value).endswith(end)
    msgs = B.check_helix("AGAGA", "auto", kw.get("pairing", "wc"), kw.get("triplex"))
    assert msgs == [("error", B.rna_unknown(kw.get("pairing", "wc"), kw.get("triplex")))]
    assert what in msgs[0][1]
    # the references are named; the kinds built stay buildable
    assert "Pallan et al. 2007; Habibian et al. 2018" in B.rna_unknown("reverse-wc")
    assert "Semerad & Maher 1994" in B.rna_unknown("wc", "reverse-hoogsteen")
    assert all(B.rna_unknown(p) is None for p in ("wc", "hoogsteen", "hh")) and B.rna_unknown("wc", "hoogsteen") is None


def test_dna_keeps_its_own_message():
    with pytest.raises(B.BuildError, match="the reverse-wc pairing is built for RNA only"):
        B.build_helix("AGAGA", pairing="reverse-wc", na="dna")


def test_rna_forms_not_known_are_refused_by_the_command_line(tmp_path, capsys):
    from mdatk.cli import main
    for args in (["--pairing", "reverse-wc"], ["--pairing", "reverse-hoogsteen"],
                 ["--triplex", "reverse-hoogsteen", "--third-strand", "GAGAA"]):
        out = tmp_path / "x.pdb"
        assert main(["build", "helix", "--seq", "AGAGA", *args, "-o", str(out)]) == 1
        assert not out.exists()
        assert "RNA is not known to form" in capsys.readouterr().err


def test_rna_forms_not_known_are_errors_of_the_planner_step():
    from mdatk.workflows import TOOLS
    from mdatk.workflows.base import StepContext
    tool = TOOLS["structure-builder"]
    ctx = StepContext("p", 1, "s", tool.tag)
    for settings, end in (({"pairing": "reverse-wc"}, "the reverse-wc pairing is not built"),
                          ({"pairing": "reverse-hoogsteen"}, "the reverse-hoogsteen pairing is not built"),
                          ({"triplex": "reverse-hoogsteen"}, "the reverse-hoogsteen triplex is not built")):
        issues = tool.check(tool.normalise(dict(settings, sequence="AGAGA")), ctx)
        assert any(i.level == "error" and i.message.endswith(end) for i in issues), issues
    # the choices stay (settings that name them load) but say so
    from mdatk.workflows.buildstep import PAIRING_CHOICES, TRIPLEX_CHOICES
    assert all("not built for RNA" in dict(PAIRING_CHOICES)[k] for k in ("reverse-wc", "reverse-hoogsteen"))
    assert "not built for RNA" in dict(TRIPLEX_CHOICES)["reverse-hoogsteen"]


def test_rna_forms_not_known_are_greyed_out_in_the_builder_window(tmp_path):
    gi = pytest.importorskip("gi")
    try:
        gi.require_version("Gtk", "3.0")
        from gi.repository import Gtk
    except (ValueError, ImportError):  # pragma: no cover
        pytest.skip("GTK 3 introspection data not installed")
    if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
        pytest.skip("no display (run under xvfb-run)")
    if not Gtk.init_check([])[0]:  # pragma: no cover
        pytest.skip("cannot initialise GTK")
    from mdatk.config import Project
    from mdatk.gui.builderdialog import BuilderWindow, item_available

    class Host:
        def __init__(self, path):
            self.project, self.project_path, self.lines = Project.load(path), path, []

        def append_log(self, text):
            self.lines.append(text)

    path = str(tmp_path / "p.mdatk.toml")
    Project().save(path)
    win = BuilderWindow(Host(path))
    win.show_all()
    try:
        for combo, refused in ((win.pairing, {"reverse-wc", "reverse-hoogsteen"}), (win.triplex, {"reverse-hoogsteen"})):
            model = combo.get_model()
            shown = {}
            for row in model:  # what the list draws: the cell data functions applied to every row
                combo.get_area().apply_attributes(model, row.iter, False, False)
                shown[row[1]] = all(c.get_property("sensitive") for c in combo.get_cells())
            assert {k for k, v in shown.items() if not v} == refused, shown
            assert all(not item_available(combo, k) for k in refused)
            tip = combo.get_tooltip_text()
            for k in refused:
                reason = B.rna_unknown(k) if combo is win.pairing else B.rna_unknown("wc", k)
                assert reason in tip
                assert "not built for RNA" in dict((r[1], r[0]) for r in model)[k]
        # chosen anyway (a stale setting): Write PDB writes nothing and says why
        win.pairing.set_active_id("reverse-wc")
        win.seq.set_text("AGAGA")
        out = tmp_path / "x.pdb"
        win.helix_out.entry.set_text(str(out))
        win.run_helix()
        end = __import__("time").time() + 60
        while win.worker is not None and __import__("time").time() < end:
            while Gtk.events_pending():
                Gtk.main_iteration_do(False)
        buf = win.report.get_buffer()
        text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), False)
        assert "RNA is not known to form" in text and not out.exists()
    finally:
        win.destroy()


# --- MDATK-BUG-112: hh is A·A only ------------------------------------------------------------------------

def test_hh_levels_other_than_aa_are_refused():
    with pytest.raises(B.BuildError, match=r"hh \(trans Hoogsteen/Hoogsteen\) pairs are built for A·A only.*: "
                                           r"strand 1 position 1 is U, strand 2 position 1 is U"):
        B.build_helix("UUUUUUUU", pairing="hh")
    with pytest.raises(B.BuildError) as err:
        B.build_helix("AAAAUAAAA", pairing="hh")
    assert str(err.value).endswith("strand 1 position 5 is U, strand 2 position 5 is U")
    with pytest.raises(B.BuildError, match="strand 2 position 2 is G$"):
        B.build_helix("AAA", "AGA", pairing="hh")
    level, text = B.check_helix("AAGAA", pairing="hh")[0]
    assert level == "error" and text.endswith("strand 1 position 3 is G, strand 2 position 3 is G")
    text, notes = built("AAAA", pairing="hh")
    assert len(pt.read_pdb(text).segments) == 2 and not [n for n in notes if n.startswith("WARNING")]


# --- MDATK-BUG-113: the Hoogsteen kinds need a purine strand 1 ----------------------------------------------

def test_hoogsteen_strand_1_pyrimidines_are_refused():
    with pytest.raises(B.BuildError, match="strand 1 must be the purine strand.*: strand 1 position 1 is U, "
                                           "strand 1 position 2 is U"):
        B.build_helix("UUUUUUUUUUUUUU", pairing="hoogsteen")
    with pytest.raises(B.BuildError) as err:
        B.build_helix("AAUAG", triplex="hoogsteen")
    assert "pyrimidine-motif" in str(err.value) and str(err.value).endswith("strand 1 position 3 is U")
    level, text = B.check_helix("AUGC", pairing="hoogsteen")[0]
    assert level == "error" and text.endswith("strand 1 position 2 is U, strand 1 position 4 is C")
    # other mismatches of a purine strand stay warnings (some have an H-bond, the others are reported)
    msgs = B.check_helix("AAGG", "UCUC", pairing="hoogsteen")
    assert not [t for lvl, t in msgs if lvl == "error"]
    assert any(lvl == "warning" and "mismatched" in t for lvl, t in msgs)


# --- MDATK-BUG-111: pairs without a base-base H-bond, strained links ----------------------------------------

def test_pairs_without_a_base_base_hbond_are_reported():
    text, notes = built("AAGG", partner="UCUC", pairing="hoogsteen")  # A·U, A·C, G·U, G·C+ (parallel)
    s = pt.read_pdb(text)
    d = [closest_donor_acceptor(a, b) for a, b in zip(s.segments[0], s.segments[1])]
    assert d[1] > 3.5 and all(x <= 3.5 for k, x in enumerate(d) if k != 1), d
    found = warnings(notes, "base pair(s) without a base-base H-bond")
    assert len(found) == 1 and found[0].startswith("WARNING: 1 base pair(s) without a base-base H-bond (no N/O "
                                                   "donor-acceptor pair within 3.5 Å")
    assert "A:2 A·B:2 C" in found[0] and "A:1" not in found[0]
    # the Watson-Crick A-form: a mismatch with no H-bond (A·C) is named, the others not
    text, notes = built("GGACC", partner="GGCCC")
    assert len(warnings(notes, "without a base-base H-bond")) == 1
    assert "A:3 A·B:3 C" in warnings(notes, "without a base-base H-bond")[0]


@pytest.mark.parametrize("kw", [dict(), dict(na="dna"), dict(chirality="L", hydrogens=True),
                                dict(na="dna", chirality="L", hydrogens=True, phosphate5=True),
                                dict(partner="none"), dict(scheme="amber")])
def test_ideal_watson_crick_builds_get_no_new_warning(kw):
    text, notes = built("GGCAUCGAUGCC", **kw)
    assert not [n for n in notes if n.startswith("WARNING")], notes
    s = pt.read_pdb(text)
    for seg in s.segments:
        for r1, r2 in zip(seg, seg[1:]):
            c1, c2 = r1.coords(), r2.coords()
            assert abs(angle(c1["C3'"], c1["O3'"], c2["P"]) - 119.7) <= 5.0
            assert abs(angle(c1["O3'"], c2["P"], c2["O5'"]) - 104.0) <= 5.0


def test_strained_link_angles_are_reported(monkeypatch):
    # the reporter's hh UUUUUUUU (refused now: built here past the refusal) has C3'-O3'-P up to 127 degrees
    monkeypatch.setattr(B, "_refused", lambda *a, **k: None)
    notes = []
    text = B.build_helix("UUUUUUUU", pairing="hh", notes=notes)
    s = pt.read_pdb(text)
    links = [(r1.coords(), r2.coords()) for seg in s.segments for r1, r2 in zip(seg, seg[1:])]
    c3op = [angle(a["C3'"], a["O3'"], b["P"]) for a, b in links]
    o3po5 = [angle(a["O3'"], b["P"], b["O5'"]) for a, b in links]
    assert max(c3op) > 124.7
    strained = sum(abs(x - 119.7) > 5 for x in c3op) + sum(abs(x - 104.0) > 5 for x in o3po5)
    found = warnings(notes, "strained link angle(s)")
    # every strained angle is counted (the warning lists the first ones by name)
    assert len(found) == 1 and "C3'-O3'-P 119.7 ± 5°" in found[0]
    assert found[0].startswith(f"WARNING: {strained} strained link angle(s)")
    hb = warnings(notes, "without a base-base H-bond")
    assert len(hb) == 1 and hb[0].startswith("WARNING: 8 base pair(s)")
    # the check itself, on an ideal strand with one link bent
    s = pt.read_pdb(built("GGCAUC", partner="none")[0])
    assert B._link_angle_notes(s) == []
    res = s.segments[0][2]
    for a in res.atoms:  # move P (and nothing else) of residue 3 by 0.4 Å away from C3' of residue 2
        if a.name == "P":
            c3 = np.array(s.segments[0][1].coords()["C3'"])
            x = np.array(a.xyz)
            a.tail = B._tail(x + 0.4 * (x - c3) / np.linalg.norm(x - c3)) + a.tail[49:]
    assert any("A:2-A:3" in n for n in B._link_angle_notes(s))


# --- MDATK-BUG-114: C+ of the G·C+ Hoogsteen pairs -------------------------------------------------------

@pytest.mark.parametrize("kw, strand", [(dict(pairing="hoogsteen"), 1), (dict(triplex="hoogsteen"), 2)])
def test_c_plus_is_n3_protonated_ch_with_hydrogens(kw, strand):
    text, notes = built("AGAGAG", hydrogens=True, **kw)
    s = pt.read_pdb(text)
    seg = s.segments[strand]
    assert [r.name for r in seg] == ["U", "CH", "U", "CH", "U", "CH"]
    for k, r in enumerate(seg):
        if r.name != "CH":
            continue
        names = {a.name for a in r.atoms}
        assert "HN3" in names and names <= CCD_CH | {"HO5'"}, names - CCD_CH
        c = {n: np.array(x) for n, x in r.coords().items()}
        h, n3 = c["HN3"], c["N3"]
        assert abs(np.linalg.norm(h - n3) - 1.01) < 0.005
        assert abs(angle(c["C2"], n3, h) - angle(c["C4"], n3, h)) < 0.5  # on the bisector
        normal = np.cross(c["C2"] - n3, c["C4"] - n3)
        assert abs((h - n3) @ normal / np.linalg.norm(normal)) < 0.01  # in the base plane
        g = s.segments[0][k].coords()
        assert pt.parse_residue_name(s.segments[0][k].name).base == "G"
        assert np.linalg.norm(h - np.array(g["N7"])) < 2.1  # the N3-H...N7 H-bond
    assert any("written as CH, the wwPDB CCD's N3-protonated cytidine" in n for n in notes)
    assert not warnings(notes, "without a base-base H-bond")
    n = len(list(s.residues()))
    assert pt.assign_chirality(s)[0] == f"Chirality (sugar geometry): 0 L and {n} D nucleotides"


def test_c_plus_stays_plain_c_without_hydrogens_and_for_l():
    for kw, why in ((dict(), "build with hydrogens for CH"),
                    (dict(hydrogens=True, chirality="L"), "the CCD has no N3-protonated L-cytidine")):
        text, notes = built("AGAG", pairing="hoogsteen", **kw)
        names = [r.name for r in pt.read_pdb(text).segments[1]]
        assert "CH" not in names and names[1] in ("C", "0C")
        assert any("written as plain C (N3 unprotonated" in n and why in n for n in notes)
        assert not any(a.name == "HN3" for r in pt.read_pdb(text).residues() for a in r.atoms)
    assert B.protonated_cytosines("AGAG", pairing="hoogsteen", hydrogens=True) == 2
    assert B.protonated_cytosines("AGAG", pairing="hoogsteen") == 0
    assert B.protonated_cytosines("AGAG", pairing="hoogsteen", hydrogens=True, chirality="L") == 0
    assert B.protonated_cytosines("AGGG", triplex="hoogsteen", hydrogens=True) == 3
    assert B.protonated_cytosines("AGAG", hydrogens=True) == 0


def test_mdatk_reads_and_names_ch(tmp_path):
    assert pt.parse_residue_name("CH") == pt.ResidueName("C", "rna", "D", "")
    text = built("AGAG", pairing="hoogsteen", hydrogens=True)[0]
    for scheme in pt.SCHEMES:
        s = pt.read_pdb(text)
        notes = pt.convert_names(s, scheme)
        assert [r.name for r in s.segments[1]].count("CH") == 2, scheme
        assert any("keep the CCD name CH" in n for n in notes)
        assert any(n.startswith("WARNING") and "no CH unit" in n for n in notes) == (scheme == "amber")
    # forced L (to_lrna): the name stays CH, with a warning
    res = pt.to_lrna(text, "B:1-4")
    assert "CH" in [r.name for r in res.structure.residues()]
    assert any("named CH are L" in n for n in res.notes)
    # mutate: CH becomes a plain base, its N3 proton goes with the old base
    src = tmp_path / "ch.pdb"
    src.write_text(text)
    out, notes = B.mutate(str(src), "B:2U", compensatory=False)
    r = [r for r in pt.read_pdb(out).residues() if (r.chain, r.resseq) == ("B", 2)][0]
    assert r.name == "U" and "HN3" not in {a.name for a in r.atoms}
    assert not any("unrecognised" in n for n in notes)


def test_prep_and_topology_check_know_ch(capsys, tmp_path):
    from mdatk.workflows.scripts import prep_pdb, topcheck
    text = built("AGAG", pairing="hoogsteen", hydrogens=True)[0]
    lines, stats = prep_pdb.prepare(text.splitlines())
    assert sum(1 for ln in lines if ln[17:20].strip() == "CH" and ln[12:16].strip() == "C1'") == 2
    assert stats["protonated"] == ["B:2", "B:4"]
    src, dst = tmp_path / "in.pdb", tmp_path / "out.pdb"
    src.write_text(text)
    assert prep_pdb.main([str(src), str(dst)]) == 0
    assert "WARNING: kept 2 N3-protonated cytidine(s) CH" in capsys.readouterr().err
    assert topcheck.NUCLEOTIDE.fullmatch("CH")


def test_amber_build_refuses_ch_without_a_unit(tmp_path):
    from mdatk.config import PlanEdge, PlanNode, WorkflowParams
    from mdatk.workflows import TOOLS
    from mdatk.workflows.plan import Plan

    def amber_issues(builder_settings=None, pdb=None, **amber):
        s = TOOLS["amber-build"].normalise(dict(amber))
        if pdb:
            nodes, edges = [PlanNode(id="b", tool="amber-build", step=2, settings=s, files={"structure": str(pdb)})], []
        else:
            helix = PlanNode(id="h", tool="structure-builder", step=1,
                             settings=TOOLS["structure-builder"].normalise(builder_settings))
            nodes = [helix, PlanNode(id="b", tool="amber-build", step=2, settings=s)]
            edges = [PlanEdge("h", "pdb", "b", "structure")]
        plan = Plan(WorkflowParams(project_name="ch", stamp="20261128-1200", nodes=nodes, edges=edges),
                    str(tmp_path / "plan"))
        return [(i.level, i.message) for i in plan.steps["b"].issues]

    hoog = {"sequence": "AGAG", "pairing": "hoogsteen", "hydrogens": True}
    found = [m for lvl, m in amber_issues(hoog) if lvl == "error" and "CH" in m]
    assert len(found) == 1 and "2 N3-protonated cytidine(s) CH" in found[0] and "no CH unit" in found[0]
    assert "without hydrogens" in found[0]
    assert not [m for lvl, m in amber_issues(dict(hoog, hydrogens=False)) if "CH" in m]
    pdb = tmp_path / "ch.pdb"
    pdb.write_text(built("AGAG", pairing="hoogsteen", hydrogens=True)[0])
    found = [m for lvl, m in amber_issues(pdb=pdb) if lvl == "error" and "CH" in m]
    assert len(found) == 1 and "(B:2, B:4)" in found[0]
    # mapped by the user: no error
    assert not [m for lvl, m in amber_issues(pdb=pdb, leap_before_load='addPdbResMap { { "CH" "C" } }')
                if lvl == "error" and "CH" in m]
