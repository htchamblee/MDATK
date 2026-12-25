"""validation/dl7: the shipped project is what make_plan.py writes and plans cleanly; the NMR tables are Blommers et
al.'s (1994) Tables 4 and 3 as transcribed; the mirror check flips restart files correctly; the analysis finds every
proton, names H2' / H2'' by position (and says where it swapped a topology's names), measures the hands, puckers and
chi of a D and an L duplex alike, and counts NOE satisfaction as Bao, Xu & Huang define it and non-NOEs as lower
bounds.  (The paper's DL7 files, the MD and
AmberTools are not needed here.)"""

import argparse
import csv
import hashlib
import importlib.util
import math
import os
import re
import shutil
import sys
import warnings

import numpy as np
import pytest

from mdatk import builder as B
from mdatk import pdbtools as pt
from mdatk.config import Project
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan

HERE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "validation", "dl7")


def module(name):
    spec = importlib.util.spec_from_file_location(f"dl7_{name}", os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_shipped_project(tmp_path):
    shipped = Project.load(os.path.join(HERE, "dl7_validation.mdatk.toml"))
    made = module("make_plan").plan()
    strip = lambda wf: [(n.id, n.tool, n.title, n.folder_tag,  # noqa: E731
                         {k: v for k, v in TOOLS[n.tool].normalise(n.settings).items()
                          if k not in ("script_file", "path")})
                        for n in wf.nodes]
    assert strip(shipped.workflow) == strip(made.workflow), "regenerate: python3 validation/dl7/make_plan.py"
    assert [(e.source, e.output, e.target, e.input) for e in shipped.workflow.edges] == \
        [(e.source, e.output, e.target, e.input) for e in made.workflow.edges]
    tools = [n.tool for n in shipped.workflow.nodes]
    assert tools.count("amber-md") == 12 and tools.count("amber-build") == 4 and tools.count("user-script") == 5
    assert tools.count("input-file") == 8  # 2 duplexes, 2 x (topology, coordinates), Tables 3 and 4
    plan = Plan(shipped.workflow, root=str(tmp_path), stamp="t")
    missing_data = lambda m: "data/DL7" in m or "not found" in m or "does not exist" in m  # noqa: E731
    bad = [(s.label, i.message) for s in plan.steps.values() for i in s.issues
           if i.level in ("error", "warning") and not missing_data(i.message)]
    assert not bad and not [i for i in plan.issues if i.level == "error"]
    for n in shipped.workflow.nodes:
        if n.tool == "user-script":
            assert os.path.isfile(n.settings["script_file"])
        if n.tool == "amber-md":
            stages = n.settings["stages"]
            names = ["min1", "min2", "heat", "eq-nvt", "eq-npt", "prod"]
            if n.folder_tag.startswith("C"):  # the paper's boxes start at 0.74 g/cc: pmemd.cuda needs new grids
                names.insert(4, "settle")
                settle = stages[4]
                assert settle["segments"] >= 20 and settle["nstlim"] * settle["dt"] <= 10.0  # runs of <= 10 ps
                assert settle["ensemble"] == "npt" and settle.get("ig") is None
            assert [s["name"] for s in stages] == names
            assert all(s["distres"] and s["temp0"] == 298.0 and s["cut"] == 12.0 for s in stages)
            prod = stages[-1]  # a stage runs 'segments' runs of nstlim steps each
            assert prod["nstlim"] * prod["dt"] * prod["segments"] == pytest.approx(1_000_000.0)  # 1 us in all
            assert stages[-1].get("ig") is None
    seeds = [tuple(s.get("ig") for s in n.settings["stages"]) for n in shipped.workflow.nodes if n.tool == "amber-md"]
    assert len(set(seeds)) == 12


def test_the_follow_up_project(tmp_path):
    """dl7_followup.mdatk.toml: the shipped file is make_followup_plan.py's; six arms, their questions in the
    settings (the builder model, the NMR buffer, the junction term, the NOE restraints), and it plans."""
    shipped = Project.load(os.path.join(HERE, "dl7_followup.mdatk.toml"))
    gen = module("make_followup_plan")
    made = gen.plan()
    strip = lambda wf: [(n.id, n.tool, n.title, n.folder_tag,  # noqa: E731
                         {k: v for k, v in TOOLS[n.tool].normalise(n.settings).items()
                          if k not in ("script_file", "path")})
                        for n in wf.nodes]
    assert strip(shipped.workflow) == strip(made.workflow), "regenerate: python3 validation/dl7/make_followup_plan.py"
    assert [(e.source, e.output, e.target, e.input) for e in shipped.workflow.edges] == \
        [(e.source, e.output, e.target, e.input) for e in made.workflow.edges]
    nodes = shipped.workflow.nodes
    tools = [n.tool for n in nodes]
    assert tools.count("amber-md") == 18 and tools.count("amber-build") == 6 and tools.count("structure-builder") == 1
    builder = next(n for n in nodes if n.tool == "structure-builder")
    assert builder.settings["sequence"] == "GCG(L)TGCG" and builder.settings["nucleic_acid"] == "dna"
    builds = {n.folder_tag: n.settings for n in nodes if n.tool == "amber-build"}
    assert builds["N21"]["salt_conc"] == gen.NMR_NA_MM and builds["S21"]["salt_conc"] == 150.0
    assert "addDihedral :4@C3' :4@O3' :5@P :5@O5' 0.45 1 0.0" in builds["J21"]["parmed_extra"]
    assert "0.49" in builds["J24"]["parmed_extra"] and not builds["S21"].get("parmed_extra")
    assert sum(n.settings.get("script_file", "").endswith("noe_restraints.py") for n in nodes) == 1
    total = 0.0
    for n in nodes:
        if n.tool == "amber-md":
            prod = n.settings["stages"][-1]
            total += prod["nstlim"] * prod["dt"] * prod["segments"] / 1000.0
    assert total == pytest.approx(3 * (4 * 50 + 2 * 200))  # 1.8 us in all
    seeds = [tuple(s.get("ig") for s in n.settings["stages"]) for n in nodes if n.tool == "amber-md"]
    assert len(set(seeds)) == 18
    plan = Plan(shipped.workflow, root=str(tmp_path), stamp="t")
    missing_data = lambda m: "data/DL7" in m or "not found" in m or "does not exist" in m  # noqa: E731
    bad = [(s.label, i.message) for s in plan.steps.values() for i in s.issues
           if i.level in ("error", "warning") and not missing_data(i.message)]
    assert not bad and not [i for i in plan.issues if i.level == "error"]


def test_noe_restraints(tmp_path):
    """noe_restraints.py: the 23 observed NOEs as upper-bound restraints (the methyl an r^-6 group), merged with
    another DISANG file."""
    nr = module("noe_restraints")
    names = ["H1'", "H2'", "H2''", "H71", "H72", "H73", "H8"]
    labels = ["DG", "DT"]
    pointers = [1, 4]
    rows = [dict(pair="G3H1'-t4H2'", row="1", res1="1", atoms1="H1'", res2="2", atoms2="H2'", upper="3.96"),
            dict(pair="G3H8-t4CH3", row="6", res1="1", atoms1="H2'", res2="2", atoms2="H71 H72 H73", upper="4.59")]
    names = ["H1'", "H2'", "H8", "H2'", "H71", "H72", "H73"]
    text = "\n".join(nr.restraints(rows, names, labels, pointers, 5.0, 0.5))
    assert " iat=1,4," in text and "r3=3.96, r4=4.46, rk2=0.0, rk3=5.0" in text
    assert " iat=2,-2," in text and "igr2=5,6,7," in text and "ir6=1," in text

    """Blommers, Tondelli & Garbesi 1994, Tables 4 and 3 as transcribed: 68 rows, 23 observed NOEs (the 23 pairs Bao,
    Xu & Huang plot), 45 non-NOEs of which two are printed twice and two contradict observed NOEs; 14 residues."""
    an = module("dl7_analysis")
    rows = an.read_csv(os.path.join(HERE, "dl7_noe_bounds.csv"))
    assert len(rows) == 68 and [int(r["row"]) for r in rows] == list(range(1, 69))
    assert sum(r["kind"] == "noe" for r in rows) == 23 and sum(r["kind"] == "non-noe" for r in rows) == 45
    assert all(float(r["lower"]) < float(r["upper"]) for r in rows if r["kind"] == "noe")
    assert all(r["lower"] == "4.00" and r["upper"] == "" for r in rows if r["kind"] == "non-noe")
    g3h3 = next(r for r in rows if r["pair"] == "G3H3'-t4CH3")
    assert (g3h3["lower"], g3h3["upper"]) == ("4.68", "6.50")  # the 2026 figures draw 6.30
    assert sum("left out" in r["note"] for r in rows) == 2 and sum("counted once" in r["note"] for r in rows) == 2
    used = an.read_noe(os.path.join(HERE, "dl7_noe_bounds.csv"))
    assert sum(n["kind"] == "noe" for n in used) == 23 and sum(n["kind"] == "non-noe" for n in used) == 41
    res = an.read_residues(os.path.join(HERE, "dl7_residues_nmr.csv"))
    assert [r["name"] for r in res] == ["G1", "C2", "G3", "t4", "G5", "C6", "G7", "C8", "G9", "C10", "A11", "C12",
                                        "G13", "C14"]
    by = {r["name"]: r for r in res}
    assert by["t4"]["chi"] == (150.0, 183.0) and by["t4"]["xs"] == (0.85, 1.0) and by["C12"]["xs"] == (0.70, 0.85)
    assert by["G5"]["chi"] == (240.0, 245.0)
    for name, digest in (("dl7_noe_bounds.csv", "c63691c6777a6e09"), ("dl7_residues_nmr.csv", "ec5a93ce8e3a2243")):
        got = hashlib.sha256(open(os.path.join(HERE, name), "rb").read()).hexdigest()[:16]
        assert got == digest, f"{name} changed: check it against the 1994 paper's tables again"


def test_mirrored_restart(tmp_path):
    mc = module("mirror_check_amber")
    src = tmp_path / "a.rst7"
    src.write_text("title\n    3\n   1.0000000  -2.0000000   3.5000000   4.0000000   5.0000000   6.0000000\n"
                   "  -7.2500000   8.0000000   9.0000000\n")
    out = mc.mirrored_restart(str(src), str(tmp_path / "m.rst7"))
    lines = open(out).read().splitlines()
    assert lines[:2] == ["title", "    3"]
    assert lines[2] == "  -1.0000000  -2.0000000   3.5000000  -4.0000000   5.0000000   6.0000000"
    assert lines[3] == "   7.2500000   8.0000000   9.0000000"


@pytest.fixture(scope="module")
def duplexes(tmp_path_factory):
    """DL7's sequence built by MDATK (D), its mirror image (all L), and the L one with residue 4's H2' / H2'' names
    swapped, as a topology that names them by absolute configuration would."""
    pytest.importorskip("MDAnalysis")
    tmp = tmp_path_factory.mktemp("dl7")
    d = B.build_helix("GCGTGCG", partner="CGCACGC", na="dna", hydrogens=True, scheme="amber", start=(1, 8))
    l_ = pt.mirror(d, plane="x").text
    swapped = []
    for line in l_.splitlines():
        if line.startswith(("ATOM", "HETATM")) and int(line[22:26]) == 4 and line[21] == "A":
            name = line[12:16]
            if name.strip() in ("H2'", "H2''"):
                line = line[:12] + ("H2''" if name.strip() == "H2'" else " H2'") + line[16:]
        swapped.append(line)
    paths = {}
    for key, text in (("D", d), ("L", l_), ("L-swapped", "\n".join(swapped) + "\n")):
        folder = tmp / key
        folder.mkdir()
        (folder / "x.pdb").write_text(text)
        paths[key] = str(folder / "x.pdb")
    return paths


def test_the_analysis_measures_d_and_l_alike(duplexes, tmp_path, capsys):
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    noe = an.read_noe(os.path.join(HERE, "dl7_noe_bounds.csv"))
    res = an.read_residues(os.path.join(HERE, "dl7_residues_nmr.csv"))
    reps = {k: an.Replica(p, [p], noe, res) for k, p in duplexes.items()}
    assert set(reps["D"].hand.values()) == {"D"} and set(reps["L"].hand.values()) == {"L"}
    for k in reps["D"].south:  # the L puckers counted with the phase shifted by 180
        assert np.array_equal(reps["D"].south[k], reps["L"].south[k])
    for k in reps["D"].chi:  # a mirror image's chi is the D one negated
        assert np.allclose((reps["L"].chi[k] + reps["D"].chi[k]) % 360.0, 0.0, atol=1e-2) or \
            np.allclose((reps["L"].chi[k] + reps["D"].chi[k]) % 360.0, 360.0, atol=1e-2)
    for a, b in zip(reps["D"].noe, reps["L"].noe):  # distances do not change in a mirror image
        assert np.allclose(a, b, atol=2e-3)
    assert reps["D"].swapped == [] and reps["L"].swapped == []
    sw = an.Replica(duplexes["L-swapped"], [duplexes["L-swapped"]], noe, res)
    assert sw.swapped == [4]
    for a, b in zip(sw.noe, reps["L"].noe):  # named by position: the same protons as the unswapped L duplex
        assert np.allclose(a, b, atol=1e-6)
    by_name = an.Replica(duplexes["L-swapped"], [duplexes["L-swapped"]], noe, res, h2="topology")
    k = [n["pair"] for n in noe].index("G3H1'-t4H2'")
    assert not np.allclose(by_name.noe[k], reps["L"].noe[k], atol=0.1)


def test_junction_torsions_of_ideal_duplexes(duplexes):
    """Every phosphate between consecutive residues of a strand (12 in DL7) gets epsilon, zeta, alpha, beta and gamma;
    the ideal B duplex has the canonical gauche(-) alpha / zeta, gauche(+) gamma, trans epsilon everywhere, and its
    mirror image the same torsions negated: no phosphate in the junction state."""
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    noe = an.read_noe(os.path.join(HERE, "dl7_noe_bounds.csv"))
    res = an.read_residues(os.path.join(HERE, "dl7_residues_nmr.csv"))
    d = an.Replica(duplexes["D"], [duplexes["D"]], noe, res)
    l_ = an.Replica(duplexes["L"], [duplexes["L"]], noe, res)
    assert sorted(d.torsions) == [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13]
    for step, tors in d.torsions.items():
        assert {t: str(an.rotamer(v)[0]) for t, v in tors.items()} == \
            {"epsilon": "t", "zeta": "g-", "alpha": "g-", "beta": "t", "gamma": "g+"}
        assert not an.junction_state(tors).any()
        for t, v in tors.items():
            assert np.allclose(l_.torsions[step][t], -v, atol=1e-2)
    # t4's H2' / H2'' the other way: the same pairs with the other proton
    k = [n["pair"] for n in noe].index("G3H1'-t4H2'")
    j = [n["pair"] for n in noe].index("G3H1'-t4H2''")
    assert np.allclose(d.noe_alt[4][k], d.noe[j]) and np.allclose(d.noe_alt[4][j], d.noe[k])
    assert all(noe[i]["res1"] == 4 or noe[i]["res2"] == 4 for i in d.noe_alt[4])
    # and A11's (no coupling sums in Table 3)
    k = [n["pair"] for n in noe].index("A11H2'-C12H6")
    j = [n["pair"] for n in noe].index("A11H2''-C12H6")
    assert np.allclose(d.noe_alt[11][k], d.noe[j]) and np.allclose(d.noe_alt[11][j], d.noe[k])


def test_maximum_entropy_reweighting():
    """Two states 3 A and 5 A apart, half the frames each, and a non-NOE (at least 4 A): the least change that
    meets it weights the states so that <d^-6>^(-1/6) is 4 A, every frame of a state alike.  A restraint no frame can
    meet leaves the weights as they were (its multiplier at the limit) instead of collapsing them."""
    pytest.importorskip("scipy")
    an = module("dl7_analysis")
    d = np.array([3.0] * 50 + [5.0] * 50)
    w, lam = an.maxent([d], [dict(lower=4.0, upper=math.inf)])
    near = (4.0 ** -6 - 5.0 ** -6) / (3.0 ** -6 - 5.0 ** -6)
    assert w[:50].sum() == pytest.approx(near, rel=1e-3) and np.allclose(w[:50], w[0]) and np.allclose(w[50:], w[50])
    assert an.weighted_stats(d, w, 4.0)["r_eff"] == pytest.approx(4.0, rel=1e-3)
    assert 0.0 < an.ess(w) < 1.0 and an.ess(np.full(100, 0.01)) == pytest.approx(1.0)
    # an observed NOE met already: nothing changes
    w2, lam2 = an.maxent([d], [dict(lower=3.0, upper=5.5)])
    assert np.allclose(w2, 0.01) and np.allclose(lam2, 0.0)
    # out of reach: every frame at 3 A
    w3, lam3 = an.maxent([np.full(100, 3.0)], [dict(lower=4.0, upper=math.inf)], limit=5.0)
    assert np.allclose(w3, 0.01) and lam3[0] == pytest.approx(5.0)


def test_junction_free_energy():
    an = module("dl7_analysis")
    assert an.ddg(0.5, 0.5, 1000, 500)[0] == pytest.approx(0.0)
    value, text = an.ddg(0.2, 0.5, 1000, 500)  # odds 1/4 -> 1: the state 0.82 kcal/mol lower
    assert value == pytest.approx(-an.KT * math.log(4.0)) and text == f"{value:+.2f}"
    assert an.ddg(0.0, 0.0, 1000, 500) == (None, "never visited")
    assert an.ddg(1.0, 1.0, 1000, 500) == (None, "always")
    assert an.ddg(0.005, 0.5, 1000, 500) == (None, "too few frames")  # 5 frames in the state
    assert an.ddg(0.3, 0.3, 1000, 5) == (None, "too few left")
    value, text = an.ddg(0.3, 0.0, 1000, 100)  # emptied: a bound at one effective frame
    assert text.startswith(">") and value == pytest.approx(-an.KT * math.log((0.01 / 0.99) / (0.3 / 0.7)))


def test_the_paper_s_noe_measures():
    an = module("dl7_analysis")
    s = an.noe_stats(np.array([2.0, 3.0, 4.0, 5.0]), 2.5, 4.5)
    assert s["within"] == 50.0 and s["below"] == 25.0
    assert s["rms_out"] == pytest.approx(np.sqrt((0.5 ** 2 + 0.5 ** 2) / 4))
    assert s["r_eff"] == pytest.approx(np.mean(np.array([2.0, 3.0, 4.0, 5.0]) ** -6) ** (-1 / 6))
    non = an.noe_stats(np.array([3.0, 4.0, 9.0]), 4.0)  # a non-NOE: a lower bound only
    assert non["within"] == pytest.approx(200 / 3) and non["rms_out"] == pytest.approx(np.sqrt(1 / 3))


def test_the_command(duplexes, tmp_path, monkeypatch):
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    monkeypatch.chdir(tmp_path)
    assert an.main(["--arm", "D", duplexes["D"], duplexes["D"],
                    "--arm", "L", duplexes["L-swapped"], duplexes["L-swapped"]]) == 0
    text = (tmp_path / "dl7_analysis.txt").read_text()
    assert "== D:" in text and "== L:" in text and "names swapped by position in residue(s) 4" in text
    assert "observed NOEs:" in text and "non-NOEs:" in text and "of 41 silent" in text and "t4 N3 - A11 N1" in text
    rows = list(csv.DictReader(open(tmp_path / "dl7_noe.csv")))
    assert len(rows) == 2 * (64 + 14 + 3 * 14 + 12 + 12) and {r["arm"] for r in rows} == {"D", "L"}
    assert "-- sugar pucker and phosphate state" in text
    assert "-- sugar couplings" in text and "-- 31P" in text and "degenerate: R6" in text
    assert "-- junction states" in text and "maximum-entropy reweighting to all 64 restraints" in text
    assert "P4: NMR alpha or zeta trans" in text and "t4 H2' / H2'' named the other way" in text
    junction = list(csv.DictReader(open(tmp_path / "dl7_junction.csv")))
    # per arm: 12 phosphates, in the runs and reweighted to t4; the reweighting to the couplings (alone and with the
    # NOEs): 7 sugars' S and P4-P6
    assert len(junction) == 2 * (2 * 12 + 2 * (7 + 3))
    assert "maximum-entropy reweighting to the 30 coupling sums" in text
    def values(arm):
        return {r["restraint"]: float(r["r_eff"]) for r in rows
                if r["arm"] == arm and r["kind"] != "residue" and r["r_eff"]}

    d, l_ = values("D"), values("L")
    assert set(d) == set(l_)
    assert all(abs(d[k] - l_[k]) < 2e-3 for k in d)
    # A11's H2' / H2'' both ways, and the relaxation-matrix intensities: a mirror image scores the same
    assert "A11 H2' / H2'' named the other way" in text and "observed NOEs with A11's swapped" in text
    assert "-- intensities: the full relaxation matrix" in text and "non-NOEs at 500 ms" in text
    inten = list(csv.DictReader(open(tmp_path / "dl7_intensities.csv")))
    whole = {(r["arm"], r["tau_c_ns"]): r for r in inten if r["restraint"] == "(all)"}
    assert len(whole) == 2 * 3
    for tau in ("1.5", "2.5", "3.5"):
        assert abs(float(whole[("D", tau)]["r6"]) - float(whole[("L", tau)]["r6"])) < 1e-3
        assert 0.0 < float(whole[("D", tau)]["r6"]) < 1.0
    assert len(list(csv.DictReader(open(tmp_path / "dl7_h2_swap.csv")))) == 2 * 2 * 2


def test_blocks(duplexes, tmp_path, monkeypatch):
    """--blocks: each replica cut into consecutive blocks; a state held in the first frames and lost in the last
    shows as such (here: the same duplex, the second half noisier)."""
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    atoms = [ln for ln in open(duplexes["D"]).read().splitlines() if ln.startswith("ATOM")]
    rng = np.random.default_rng(3)
    out = []
    for m in range(1, 5):
        out.append(f"MODEL     {m:4d}")
        for ln in atoms:
            x = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            x = x + (rng.normal(0, 0.4, 3) if m > 2 else 0.0)
            out.append(ln[:30] + "".join(f"{v:8.3f}" for v in x) + ln[54:])
        out.append("ENDMDL")
    traj = tmp_path / "rep1" / "t.pdb"
    traj.parent.mkdir()
    traj.write_text("\n".join(out) + "\nEND\n")
    monkeypatch.chdir(tmp_path)
    assert an.main(["--arm", "X", str(traj), str(traj), "--blocks", "2", "--no-junction"]) == 0
    text = (tmp_path / "dl7_analysis.txt").read_text()
    assert "-- the run in 2 blocks" in text
    rows = list(csv.DictReader(open(tmp_path / "dl7_blocks.csv")))
    assert [r["block"] for r in rows] == ["1", "2"]
    first, second = rows
    assert first["P4_trans"] == "0.0" and float(first["r6"]) < float(second["r6"])  # ideal B-DNA: gauche(-) at P4


def test_the_relaxation_matrix_takes_dl7_s_protons_only(duplexes, tmp_path):
    """A solvated topology: the water hydrogens (TIP3P names H1 / H2) stay out of the relaxation matrix (they made
    millions of pairs per frame)."""
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    lines = [ln for ln in open(duplexes["D"]).read().splitlines() if ln.startswith("ATOM")]
    water = []
    for k in range(3):
        for name, dx in (("O", 0.0), ("H1", 0.96), ("H2", -0.24)):
            water.append(f"HETATM{9000 + 3 * k + len(water) % 3:5d}  {name:<3s} WAT W{100 + k:4d}    "
                         f"{30.0 + 3 * k + dx:8.3f}{30.0:8.3f}{30.0:8.3f}  1.00  0.00           {name[0]}")
    path = tmp_path / "solvated.pdb"
    path.write_text("\n".join(lines + ["TER"] + water + ["END"]) + "\n")
    rep = an.Replica(str(path), [str(path)], an.read_noe(os.path.join(HERE, "dl7_noe_bounds.csv")),
                     an.read_residues(os.path.join(HERE, "dl7_residues_nmr.csv")))
    assert rep.rm_keys and all(1 <= res <= 14 for res, _name in rep.rm_keys)
    assert not any(name in ("H1", "H2") and res > 14 for res, name in rep.rm_keys)


def test_sugar_couplings(duplexes):
    """The Haasnoot-Altona couplings of an ideal C2'-endo sugar: Altona's pattern (J1'2' > J1'2'', J2''3' small),
    sums inside Table 3's S-type ranges, and the same couplings for the mirror image."""
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    noe = an.read_noe(os.path.join(HERE, "dl7_noe_bounds.csv"))
    residues = an.read_residues(os.path.join(HERE, "dl7_residues_nmr.csv"))
    assert residues[3]["sums"] == {"1'": 15.7, "2'": 29.2} and residues[0]["sums"]["2''"] == 23.0
    d = an.Replica(duplexes["D"], [duplexes["D"]], noe, residues)
    lrep = an.Replica(duplexes["L"], [duplexes["L"]], noe, residues)
    for res in (2, 5, 10):
        j = {k: float(v[0]) for k, v in d.couplings[res].items()}
        assert 8.5 < j["1'2'"] < 10.5 and 5.5 < j["1'2''"] < 7.5 and 5.0 < j["2'3'"] < 7.5 and j["2''3'"] < 2.0
        sums = an.coupling_sums(d.couplings[res])
        assert 14.5 < sums["1'"] < 16.5 and 28.0 < sums["2'"] < 30.5 and 20.0 < sums["2''"] < 22.5
        for k in j:
            assert lrep.couplings[res][k][0] == pytest.approx(j[k], abs=1e-6)  # a mirror image: the same couplings


def test_degenerate_h2_pairs_are_scored_as_one_peak():
    an = module("dl7_analysis")
    noe = an.read_noe(os.path.join(HERE, "dl7_noe_bounds.csv"))
    merged = an.degenerate_items(an.intensity_rows(noe))
    groups = {label: [n["pair"] for n in rows] for label, rows in merged if len(rows) > 1}
    assert groups == {"G3H2'+H2''-t4CH3": ["G3H2'-t4CH3", "G3H2''-t4CH3"],
                      "A11H2'+H2''-C12H6": ["A11H2'-C12H6", "A11H2''-C12H6"],
                      "A11H2'+H2''-C12H5": ["A11H2'-C12H5", "A11H2''-C12H5"]}
    assert sum(len(rows) for _l, rows in merged) == len(an.intensity_rows(noe))


def _fragment_topology(tmp_path, seq="(L)TG"):
    """A minimal parm7 (names, labels, pointers) and rst7 of a builder fragment, in the order Amber would read it."""
    text = B.build_helix(seq, partner="none", na="dna", hydrogens=True, scheme="amber")
    residues, xyz = [], []
    for ln in text.splitlines():
        if ln.startswith("ATOM"):
            key = int(ln[22:26])
            if not residues or residues[-1][0] != key:
                residues.append((key, ln[17:21].strip(), []))
            residues[-1][2].append(ln[12:16].strip())
            xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    names = [n for _k, _l, ns in residues for n in ns]
    pointers, n = [], 1
    for _k, _l, ns in residues:
        pointers.append(n)
        n += len(ns)

    def block(flag, fmt, values, width, per):
        rows = ["".join(f"{v:<{width}s}" if isinstance(v, str) else f"{v:>{width}d}" for v in values[i:i + per])
                for i in range(0, len(values), per)]
        return [f"%FLAG {flag}", f"%FORMAT({fmt})"] + rows

    parm7 = tmp_path / "frag.parm7"
    parm7.write_text("\n".join(["%VERSION test"] + block("ATOM_NAME", "20a4", names, 4, 20)
                               + block("RESIDUE_LABEL", "20a4", [lab for _k, lab, _n in residues], 4, 20)
                               + block("RESIDUE_POINTER", "10I8", pointers, 8, 10)) + "\n")
    rst7 = tmp_path / "frag.rst7"
    module("junction_scan").write_rst7(str(rst7), np.array(xyz))
    return str(parm7), str(rst7)


def test_junction_scan_qm_inputs_and_energies(tmp_path):
    """junction_scan.py: the ORCA scan of zeta at an L -> D junction, its held torsions on the right atoms, and the
    energies read back from a scan's geometries and single points."""
    js = module("junction_scan")
    parm7, rst7 = _fragment_topology(tmp_path)
    top = js.Topology(parm7)
    assert top.labels == ["LDT", "DG3"] and top.n == 64
    js.qm_inputs(argparse.Namespace(parm7=parm7, rst7=rst7, torsion="zeta", out=str(tmp_path / "qm"), nprocs=4,
                                    maxcore=2000))
    inp = (tmp_path / "qm" / "zeta_scan.inp").read_text()
    scan = re.search(r"D (\d+) (\d+) (\d+) (\d+) = (-?\d+), (-?\d+), 24", inp)
    assert [top.key[int(i)] for i in scan.groups()[:4]] == [(1, "C3'"), (1, "O3'"), (2, "P"), (2, "O5'")]
    assert int(scan.group(6)) - int(scan.group(5)) == 345 and int(scan.group(5)) % 15 == 0
    held = re.findall(r"\{ D (\d+) (\d+) (\d+) (\d+) C \}", inp)
    assert len(held) == 10 and "* xyzfile -1 1 zeta_scan.xyz" in inp and "r2SCAN-3c CPCM(water) Opt" in inp
    chis = [[top.key[int(i)] for i in h] for h in held if top.key[int(h[2])][1] in ("N1", "N9")]
    assert chis == [[(1, "O4'"), (1, "C1'"), (1, "N1"), (1, "C2")], [(2, "O4'"), (2, "C1'"), (2, "N9"), (2, "C4")]]
    assert "DLPNO-CCSD(T) def2-TZVPP" in (tmp_path / "qm" / "zeta_scan_singlepoints.sh").read_text()
    # an ORCA scan's geometries (energy in the comment line) and one single point
    xyz_lines = (tmp_path / "qm" / "zeta_scan.xyz").read_text().splitlines()
    for k, e in ((1, -2500.0), (2, -2500.002)):
        (tmp_path / "qm" / f"zeta_scan.{k:03d}.xyz").write_text(
            "\n".join([xyz_lines[0], f"Coordinates from ORCA-job zeta_scan E {e}"] + xyz_lines[2:]) + "\n")
    (tmp_path / "qm" / "zeta_scan.002.sp.out").write_text("FINAL SINGLE POINT ENERGY     -2501.000000000\n")
    got = js.qm_energies(str(tmp_path / "qm"), "zeta")
    assert got[1][1] == pytest.approx(-2500.0 * js.KCAL_PER_HARTREE) and got[2][1] == pytest.approx(
        -2501.0 * js.KCAL_PER_HARTREE)  # the single point where there is one


@pytest.mark.skipif(not (shutil.which("tleap") and shutil.which("sander")), reason="needs AmberTools")
def test_junction_scan_mm(tmp_path):  # pragma: no cover - AmberTools only
    js = module("junction_scan")
    parm7, rst7 = _fragment_topology(tmp_path, "G(L)T")
    js.topologies(argparse.Namespace(parm7=parm7, rst7=rst7, ff="ol21", out=str(tmp_path / "alld")))
    assert (tmp_path / "alld" / "all_d.parm7").exists()


def test_the_junction_scan_project(tmp_path):
    shipped = Project.load(os.path.join(HERE, "dl7_junction_scan.mdatk.toml"))
    made = module("make_junction_scan_plan").plan()
    strip = lambda wf: [(n.id, n.tool, n.title, n.folder_tag,  # noqa: E731
                         {k: v for k, v in TOOLS[n.tool].normalise(n.settings).items()
                          if k not in ("script_file", "path")})
                        for n in wf.nodes]
    assert strip(shipped.workflow) == strip(made.workflow), \
        "regenerate: python3 validation/dl7/make_junction_scan_plan.py"
    tools = [n.tool for n in shipped.workflow.nodes]
    assert tools.count("structure-builder") == 2 and tools.count("amber-build") == 4 and tools.count("user-script") == 4
    seqs = sorted(n.settings["sequence"] for n in shipped.workflow.nodes if n.tool == "structure-builder")
    assert seqs == ["(L)TG", "G(L)T"]
    assert all(n.settings["water"] == "none" for n in shipped.workflow.nodes if n.tool == "amber-build")
    plan = Plan(shipped.workflow, root=str(tmp_path), stamp="t")
    assert not [i for s in plan.steps.values() for i in s.issues if i.level == "error"]


def test_maximum_entropy_with_linear_constraints():
    """A coupling sum as a linear constraint: met by the runs, the weights stay uniform; asked for more of one
    state, the reweighting moves its mean into the window and keeps the other constraint."""
    an = module("dl7_analysis")
    pytest.importorskip("scipy")
    n = 400
    x = np.where(np.arange(n) < n // 2, 10.0, 20.0)  # two states, mean 15
    w, _lam = an.maxent([], [], linear=[(x, 14.0, 16.0)])
    assert np.allclose(w, 1.0 / n)
    w, _lam = an.maxent([], [], linear=[(x, 17.0, 19.0)], limit=50.0)
    assert 16.95 <= float(np.sum(w * x)) <= 19.0 and an.ess(w) < 1.0
    # beside an NOE-type restraint on another quantity, both are honoured
    d = np.where(np.arange(n) % 2 == 0, 3.0, 5.0)
    w, _lam = an.maxent([d], [dict(lower=3.8, upper=6.0, kind="noe")], linear=[(x, 14.0, 16.0)], limit=50.0)
    assert 13.95 <= float(np.sum(w * x)) <= 16.05 and float(np.sum(w * d ** -6)) ** (-1 / 6) >= 3.79


def test_pucker_and_phosphate_state():
    """The pucker report: a phosphate trans exactly when its 5' sugar is N gives trans|N 100 %, trans|S 0 % and a
    negative correlation; a class with too few frames is not quoted."""
    an = module("dl7_analysis")
    n = 1000
    rng = np.random.default_rng(5)
    north = rng.random(n) < 0.4

    class Rep:
        pass

    rep = Rep()
    rep.phase = {5: np.where(north, 10.0, 160.0), 6: np.full(n, 160.0)}
    gauche = np.full(n, -70.0)
    rep.torsions = {5: {"zeta": np.where(north, 180.0, -70.0), "alpha": gauche, "epsilon": np.full(n, -170.0),
                        "beta": np.full(n, 175.0), "gamma": np.full(n, 50.0)}}
    residues = [dict(res=k, name=nm) for k, nm in ((5, "G5"), (6, "C6"))]
    lines, rows = an.pucker_phosphate_report("X", [rep], residues)
    row = next(ln for ln in lines if ln.strip().startswith("G5-C6")).split()
    assert row[3] == "100.0%" and row[4] == "-" and row[5] == "0.0%"  # trans|N, |east (no frames), |S
    assert float(row[6]) == pytest.approx(-1.0) and rows[0]["p95"] == int(north.sum())


def test_relaxation_matrix():
    an = module("dl7_analysis")
    pytest.importorskip("scipy")
    # two protons 2.45 Å apart (a cytidine H5-H6), and a third far away
    s = np.zeros((3, 3))
    s[0, 1] = s[1, 0] = 2.45 ** -6
    s[0, 2] = s[2, 0] = s[1, 2] = s[2, 1] = 30.0 ** -6
    a0 = an.noesy(s, 1.5e-9, 0.0)
    assert np.allclose(a0, np.eye(3))
    a = an.noesy(s, 1.5e-9, 0.2)
    assert np.allclose(a, a.T) and 0.0 < a[0, 1] < 0.2 and a[0, 2] < 1e-4
    # the initial build-up is the cross relaxation of the two-spin system: sigma = q (6 J(2w) - J(0))
    tiny = an.noesy(s, 1.5e-9, 1e-4)
    w = 2 * np.pi * 500e6
    q = 0.1 * 1e-14 * 2.6752e8 ** 4 * 1.0546e-34 ** 2 * 2.45 ** -6 * 1e60
    sigma = q * (6 * 1.5e-9 / (1 + 4 * (w * 1.5e-9) ** 2) - 1.5e-9)
    assert tiny[0, 1] == pytest.approx(-sigma * 1e-4, rel=1e-2)
    # spin diffusion: a third proton relays magnetisation (0 - 1 - 2 in a line, 0-2 far apart)
    s3 = np.zeros((3, 3))
    s3[0, 1] = s3[1, 0] = s3[1, 2] = s3[2, 1] = 2.0 ** -6
    s3[0, 2] = s3[2, 0] = 4.0 ** -6
    direct = np.zeros((2, 2))
    direct[0, 1] = direct[1, 0] = 4.0 ** -6
    assert an.noesy(s3, 2.5e-9, 0.4)[0, 2] > 2 * an.noesy(direct, 2.5e-9, 0.4)[0, 1]
    # the R factors: a perfect fit up to the scale
    r = an.r_factors([0.01, 0.02, 0.004], [0.02, 0.04, 0.008])
    assert r["r6"] == pytest.approx(0.0, abs=1e-9) and r["scale"] == pytest.approx(0.5)


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
