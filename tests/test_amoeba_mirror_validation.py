"""validation/amoeba_mirror: the two shipped plans are what make_plans.py writes and plan without errors or
warnings; mirror_compare.py passes an L ensemble that is the exact mirror image of the D one and fails an 'L'
run that is not mirrored; mirror_check.py's mirrored box spans the mirror image of the lattice in OpenMM's reduced
form.  (Running mirror_check.py itself needs an AMOEBA setup: minutes on the CPU, so it is not run here.)"""

import importlib.util
import io
import os
import sys
import warnings

import numpy as np
import pytest

from mdatk import builder as B
from mdatk.config import Project
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan

HERE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "validation", "amoeba_mirror")


def module(name):
    spec = importlib.util.spec_from_file_location(f"amoeba_mirror_{name}", os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def issues(plan):
    return [(i.level, i.message) for i in plan.issues] + \
        [(i.level, i.message) for s in plan.steps.values() for i in s.issues]


@pytest.mark.parametrize("name", ["mirror_check", "mirror_compare"])
def test_shipped_plans(tmp_path, name):
    shipped = Project.load(os.path.join(HERE, f"{name}.mdatk.toml"))
    made = getattr(module("make_plans"), name)()
    strip = lambda wf: [(n.id, n.tool, n.title, n.folder_tag,  # noqa: E731
                         {k: v for k, v in TOOLS[n.tool].normalise(n.settings).items() if k != "script_file"})
                        for n in wf.nodes]
    assert strip(shipped.workflow) == strip(made.workflow), "regenerate: python3 validation/amoeba_mirror/make_plans.py"
    assert [(e.source, e.output, e.target, e.input) for e in shipped.workflow.edges] == \
        [(e.source, e.output, e.target, e.input) for e in made.workflow.edges]
    plan = Plan(shipped.workflow, root=str(tmp_path), stamp="t")
    assert [i for i in issues(plan) if i[0] != "info"] == []
    scripts = [n.settings["script_file"] for n in shipped.workflow.nodes if n.tool == "user-script"]
    assert scripts == [os.path.join(HERE, f"{name}.py")]
    for n in shipped.workflow.nodes:
        if n.tool == "openmm-md":
            assert n.settings["source"] == "amoeba"
            assert not any(st["distres"] for st in n.settings["stages"])
    if name == "mirror_compare":
        reps = [n for n in shipped.workflow.nodes if n.tool == "openmm-md"]
        assert sorted(n.folder_tag for n in reps) == [f"{h}-rep{k}" for h in "DL" for k in (1, 2, 3)]
        assert len({n.settings["ion_seed"] for n in reps}) == 6
        assert len({n.settings["stages"][2]["ig"] for n in reps}) == 6
        for n in reps:  # 20 ns of production: a stage runs 'segments' runs of nstlim steps each, here at 1 fs
            prod = n.settings["stages"][-1]
            assert prod["production"] and prod["nstlim"] * 0.001 * prod["segments"] == 20_000.0


def _frames(text):
    import MDAnalysis as mda

    return mda.Universe(mda.lib.util.NamedStream(io.StringIO(text), "x.pdb"))


def _run(folder, text, frames):
    import MDAnalysis as mda

    os.makedirs(folder)
    pdb = os.path.join(folder, "t_02_system_x.pdb")
    with open(pdb, "w") as fh:
        fh.write(text)
    u = mda.Universe(pdb)
    out = []
    for k, chunk in enumerate((frames[: len(frames) // 2], frames[len(frames) // 2:])):  # two segments
        dcd = os.path.join(folder, f"t_02_prod_x_{k}.dcd")
        with mda.Writer(dcd, u.atoms.n_atoms) as w:
            for f in chunk:
                u.atoms.positions = f
                w.write(u.atoms)
        out.append(dcd)
    return out


def test_compare_mirror_and_not(tmp_path, monkeypatch):
    pytest.importorskip("MDAnalysis")
    warnings.filterwarnings("ignore")
    mc = module("mirror_compare")
    d_pdb = B.build_helix("GGUAGCUACC", partner="GGUAGUUACC", hydrogens=True, chirality="D")
    l_pdb = B.build_helix("GGUAGCUACC", partner="GGUAGUUACC", hydrogens=True, chirality="L")
    x0 = _frames(d_pdb).atoms.positions.copy()
    assert np.allclose(_frames(l_pdb).atoms.positions, x0 * [-1, 1, 1], atol=2e-3)
    rng = np.random.default_rng(1)
    d, l_, wrong = [], [], []
    for rep in range(2):
        frames = [x0 + rng.normal(0.0, 0.15, x0.shape) for _ in range(12)]
        d += _run(str(tmp_path / f"D{rep}"), d_pdb, frames)
        l_ += _run(str(tmp_path / f"L{rep}"), l_pdb, [f * [-1, 1, 1] for f in frames])
        wrong += _run(str(tmp_path / f"X{rep}"), l_pdb, frames)
    monkeypatch.chdir(tmp_path)
    assert mc.main(["\n".join(d), ",".join(l_), "ok.txt", "ok.csv"]) == 0
    report = (tmp_path / "ok.txt").read_text()
    assert "PASSED" in report and "(2 segments): 20 nucleotides, 12 frames" in report
    assert "WARNING" not in report
    assert mc.main(["\n".join(d), "\n".join(wrong), "bad.txt", "bad.csv"]) == 1
    report = (tmp_path / "bad.txt").read_text()
    assert "FAILED" in report and "WARNING: not L by the C4' centre" in report


def test_mirrored_box():
    check = module("mirror_check")
    a, b, c = np.array([4.9, 0, 0]), np.array([1.63, 4.62, 0]), np.array([-1.63, 2.31, 4.0])
    ma, mb, mc_ = check.mirrored_box((a, b, c))
    flip = np.array([-1.0, 1.0, 1.0])
    assert np.allclose(ma, a) and np.allclose(mb, b * flip) and np.allclose(mc_, c * flip)
    # reduced form: a along x, b in the xy plane, |bx| <= ax/2, |cx| <= ax/2, |cy| <= by/2
    assert ma[1] == ma[2] == mb[2] == 0 and abs(mb[0]) <= ma[0] / 2 and abs(mc_[0]) <= ma[0] / 2
    # the mirrored lattice is the mirror image of the lattice: -a is a lattice vector of a
    lattice = np.array([ma, mb, mc_]).T
    for v in (a * flip, b * flip, c * flip):
        n = np.linalg.solve(lattice, v)
        assert np.allclose(n, np.round(n))


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
