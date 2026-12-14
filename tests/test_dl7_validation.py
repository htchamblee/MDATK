"""validation/dl7: the shipped project is what make_plan.py writes and plans cleanly; the NOE table is the 23 DL7 pairs
read off the paper's figures; the mirror check flips restart files correctly; the analysis finds every proton,
names H2' / H2'' by position (and says where it swapped a topology's names), measures the hands and the puckers of a
D and an L duplex alike, and counts NOE satisfaction as the paper defines it.  (The paper's DL7 files, the MD and
AmberTools are not needed here.)"""

import csv
import hashlib
import importlib.util
import os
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
            assert [s["name"] for s in stages] == ["min1", "min2", "heat", "eq-nvt", "eq-npt", "prod"]
            assert all(s["distres"] and s["temp0"] == 298.0 and s["cut"] == 12.0 for s in stages)
            assert stages[-1]["nstlim"] * stages[-1]["dt"] == pytest.approx(1_000_000.0)  # 1 us
            assert stages[-1].get("ig") is None
    seeds = [tuple(s.get("ig") for s in n.settings["stages"]) for n in shipped.workflow.nodes if n.tool == "amber-md"]
    assert len(set(seeds)) == 12


def test_the_noe_table():
    with open(os.path.join(HERE, "dl7_noe_bounds.csv"), newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 23
    assert all(float(r["lower"]) < float(r["upper"]) for r in rows)
    assert {int(r["res1"]) for r in rows} | {int(r["res2"]) for r in rows} == {3, 4, 5, 10, 11, 12}
    assert rows[0] == {"pair": "G3H1'-t4H2'", "res1": "3", "atoms1": "H1'", "res2": "4", "atoms2": "H2'",
                       "lower": "2.85", "upper": "3.96"}
    digest = hashlib.sha256(open(os.path.join(HERE, "dl7_noe_bounds.csv"), "rb").read()).hexdigest()[:16]
    assert digest == "4d81c719f93b5500", "the table changed: run extract_noe_bounds.py on the SI again and check it"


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
    reps = {k: an.Replica(p, [p], noe, 0, 1, "mean") for k, p in duplexes.items()}
    assert reps["D"].hand == {"t4": "D", "C12": "D"} and reps["L"].hand == {"t4": "L", "C12": "L"}
    assert reps["D"].c2endo == reps["L"].c2endo  # the L puckers counted with the phase shifted by 180
    for k in reps["D"].chi:  # a mirror image's chi is the D one negated
        assert np.allclose((reps["L"].chi[k] + reps["D"].chi[k]) % 360.0, 0.0, atol=1e-2) or \
            np.allclose((reps["L"].chi[k] + reps["D"].chi[k]) % 360.0, 360.0, atol=1e-2)
    for a, b in zip(reps["D"].noe, reps["L"].noe):  # distances do not change in a mirror image
        assert np.allclose(a, b, atol=2e-3)
    assert reps["D"].swapped == [] and reps["L"].swapped == []
    sw = an.Replica(duplexes["L-swapped"], [duplexes["L-swapped"]], noe, 0, 1, "mean")
    assert sw.swapped == [4]
    for a, b in zip(sw.noe, reps["L"].noe):  # named by position: the same protons as the unswapped L duplex
        assert np.allclose(a, b, atol=1e-6)
    by_name = an.Replica(duplexes["L-swapped"], [duplexes["L-swapped"]], noe, 0, 1, "mean", h2="topology")
    k = [n["pair"] for n in noe].index("G3H1'-t4H2'")
    assert not np.allclose(by_name.noe[k], reps["L"].noe[k], atol=0.1)


def test_the_paper_s_noe_measures():
    an = module("dl7_analysis")
    s = an.noe_stats(np.array([2.0, 3.0, 4.0, 5.0]), 2.5, 4.5)
    assert s["within"] == 50.0 and s["below"] == 25.0
    assert s["rms_out"] == pytest.approx(np.sqrt((0.5 ** 2 + 0.5 ** 2) / 4))
    assert s["r_eff"] == pytest.approx(np.mean(np.array([2.0, 3.0, 4.0, 5.0]) ** -6) ** (-1 / 6))


def test_the_command(duplexes, tmp_path, monkeypatch):
    warnings.filterwarnings("ignore")
    an = module("dl7_analysis")
    monkeypatch.chdir(tmp_path)
    assert an.main(["--noe", os.path.join(HERE, "dl7_noe_bounds.csv"), "--arm", "D", duplexes["D"], duplexes["D"],
                    "--arm", "L", duplexes["L-swapped"], duplexes["L-swapped"]]) == 0
    text = (tmp_path / "dl7_analysis.txt").read_text()
    assert "== D:" in text and "== L:" in text and "names swapped by position in residue(s) 4" in text
    assert "chi t4:" in text and "C2'-endo C12" in text and "t4 N3 - A11 N1" in text
    rows = list(csv.DictReader(open(tmp_path / "dl7_noe.csv")))
    assert len(rows) == 46 and {r["arm"] for r in rows} == {"D", "L"}
    d = {r["pair"]: float(r["r_eff"]) for r in rows if r["arm"] == "D"}
    l_ = {r["pair"]: float(r["r_eff"]) for r in rows if r["arm"] == "L"}
    assert all(abs(d[k] - l_[k]) < 2e-3 for k in d)


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
