"""Planner step 'add-hydrogens' (OpenMM · add hydrogens): a PDB with every hydrogen for the AMOEBA source of
'OpenMM · MD stages'.  The planner side needs no OpenMM; the runs are skipped without it.  The hydrogens OpenMM
adds to a bare strand get the names MDATK's structure builder gives them, in D and L RNA and DNA (the C5' / C2'
hydrogens by their side for the sugar's hand: OpenMM alone gives L sugars the D names), at the builder's places
within a quarter of an Angstrom; the residue and atom names, chains and numbers of the file are kept; the
AMOEBA templates match the result; CH is refused and LINK records are kept."""

import math
import os
import shutil
import subprocess
import sys

import pytest

from mdatk import builder as B
from mdatk.config import PlanNode, Project, WorkflowParams
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan, add_node, connect, generate_step
from mdatk.workflows.scripts import openmm_md as H

TOOL = TOOLS["add-hydrogens"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")


def messages(issues, level=None):
    return [i.message for i in issues if level is None or i.level == level]


def atoms_of(text):
    out = {}
    for ln in text.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            key = (ln[21], ln[22:26].strip(), ln[17:20].strip())
            out.setdefault(key, {})[ln[12:16].strip()] = tuple(float(ln[i:i + 8]) for i in (30, 38, 46))
    return out


# ---------------------------------------------------------------------------------------------- planner
def test_the_step_and_its_ports():
    assert (TOOL.label, TOOL.category) == ("OpenMM · add hydrogens", "OpenMM")
    s = TOOL.defaults()
    assert (s["ph"], s["replace"], s["python"]) == (7.0, False, "python3")
    assert [p.kinds for p in TOOL.input_ports(s)] == [("pdb",)]
    assert [p.kinds for p in TOOL.output_ports(s)] == [("pdb",)]
    assert TOOL.resources(s) == ["openmm"] and TOOL.describe(s) == "pH 7"


def test_builder_without_hydrogens_to_add_hydrogens_to_amoeba_plans_cleanly(tmp_path):
    """The AMOEBA step refuses a builder PDB without hydrogens; through 'add hydrogens' the same PDB plans
    cleanly, the hands and the build data travel on, and the script runs the helper's hydrogens command."""
    p = Project()
    p.workflow.project_name = "hyd"
    b = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCAUCGAUGCC", "chirality": "L"})
    h = add_node(p.workflow, "add-hydrogens")
    direct = add_node(p.workflow, "openmm-md", settings={"source": "amoeba", "stages": [
        dict(name="min1", kind="min", posres=True)]})
    through = add_node(p.workflow, "openmm-md", settings={"source": "amoeba", "stages": [
        dict(name="min1", kind="min", posres=True)]})
    connect(p.workflow, b.id, "pdb", direct.id, "structure")
    connect(p.workflow, b.id, "pdb", h.id, "structure")
    connect(p.workflow, h.id, "structure", through.id, "structure")
    plan = Plan(p.workflow, str(tmp_path))
    assert any("writes no hydrogens" in m for m in messages(plan.steps[direct.id].issues, "error"))
    for node in (h, through):
        assert not messages(plan.steps[node.id].issues, "error"), plan.steps[node.id].issues
    data = plan.steps[through.id].ctx.data("structure")
    assert data["hydrogens"] is True and data["chirality"] == "L"
    files = {f.name: f for f in generate_step(plan.steps[h.id])}
    script = next(f for f in files.values() if f.role == "run").content
    assert '"$PYTHON" -c "import openmm"' in script and "$HELPER hydrogens" in script
    helper = next(f for f in files.values() if f.role == "helper").content
    assert "def hydrogens_command(cfg, source, target):" in helper and "'ph': 7.0" in helper


def test_checks_of_a_pdb_on_disk(tmp_path):
    bare = tmp_path / "bare.pdb"
    bare.write_text(B.build_helix("GCAUC", partner="none"))
    ch = tmp_path / "ch.pdb"
    ch.write_text("\n".join((ln[:17] + " CH" + ln[20:]) if ln.startswith("ATOM") and ln[22:26].strip() == "2" else ln
                            for ln in bare.read_text().splitlines()))
    p = Project()
    h1 = add_node(p.workflow, "add-hydrogens")
    h2 = add_node(p.workflow, "add-hydrogens")
    h1.files = {"structure": str(bare)}
    h2.files = {"structure": str(ch)}
    plan = Plan(p.workflow, str(tmp_path / "out"))
    assert "bare.pdb: 5 residues, 5 without hydrogens" in messages(plan.steps[h1.id].issues, "info")
    assert any("N3-protonated cytidine(s) CH (CH A:2)" in m for m in messages(plan.steps[h2.id].issues, "error"))


def test_the_amoeba_step_points_to_this_step_for_a_pdb_without_hydrogens(tmp_path):
    bare = tmp_path / "bare.pdb"
    bare.write_text(B.build_helix("GCAUC", partner="none"))
    p = Project()
    o = add_node(p.workflow, "openmm-md", settings={"source": "amoeba", "stages": [dict(name="m", kind="min")]})
    o.files = {"structure": str(bare)}
    plan = Plan(p.workflow, str(tmp_path / "out"))
    assert any("without hydrogens" in m and "'OpenMM · add hydrogens'" in m
               for m in messages(plan.steps[o.id].issues, "error"))


# ---------------------------------------------------------------------------------------------- runs
try:
    from openmm import app
except ImportError:  # the planner tests above need no OpenMM
    app = None
needs_openmm = pytest.mark.skipif(app is None, reason="needs OpenMM")


@needs_openmm
@pytest.mark.parametrize("na, chirality", [("rna", "D"), ("rna", "L"), ("dna", "D"), ("dna", "L")])
def test_the_hydrogens_get_the_builder_s_names_and_places(tmp_path, na, chirality):
    seq = "GCAUC" if na == "rna" else "GCATC"
    kw = dict(partner="none", chirality=chirality, na=na)
    ref = atoms_of(B.build_helix(seq, hydrogens=True, **kw))
    src, out = tmp_path / "bare.pdb", tmp_path / "with_h.pdb"
    src.write_text(B.build_helix(seq, **kw))
    assert H.hydrogens_command({"version": "t", "hydrogens": {"ph": 7.0}}, str(src), str(out)) == 0
    got = atoms_of(out.read_text())
    assert list(got) == list(ref)  # the residues, their names, chains and numbers
    assert all(set(got[k]) == set(ref[k]) for k in ref)  # the builder's atom names, every hydrogen
    worst = max(math.dist(ref[k][n], got[k][n]) for k in ref for n in ("H5'", "H5''", "H2'", "H2''") if n in ref[k])
    assert worst < 0.25  # a swapped pair would be about 1.7 A off
    pdb, atoms, residues, _links = H.load_structure(str(out), str(out))
    assert {r["hand"] for r in residues} == {chirality}
    assert H.template_problems(app.ForceField(H.AMOEBA_FORCEFIELD), pdb.topology, atoms, residues) == []


@needs_openmm
def test_kept_rebuilt_and_refused(tmp_path, capsys):
    full = B.build_helix("GCAUC", partner="none", chirality="L", hydrogens=True)
    partial = "\n".join(ln for ln in full.splitlines()
                        if not (ln.startswith("ATOM") and ln[22:26].strip() in ("2", "3") and ln[12:16].strip()[0] == "H"))
    for tag, text, h in (("partial", partial, {}), ("rebuilt", full, {"replace": True}), ("complete", full, {})):
        src, out = tmp_path / f"{tag}.pdb", tmp_path / f"{tag}_h.pdb"
        src.write_text(text)
        log = tmp_path / f"{tag}.out"
        H.hydrogens_command({"version": "t", "hydrogens": dict(ph=7.0, log=str(log), **h)}, str(src), str(out))
        got = atoms_of(out.read_text())
        assert all(set(got[k]) == set(v) for k, v in atoms_of(full).items())
        text_log = log.read_text()
        assert text_log.rstrip().endswith(H.FINISHED)
        if tag == "partial":
            assert "34 in the file, 22 added (2 of 5 residues: 0C A:2, 0A A:3)" in text_log
        if tag == "complete":
            assert "56 in the file, none missing" in text_log
        if tag == "rebuilt":
            # every hydrogen placed anew; whatever names OpenMM gave the C5' hydrogens (it gives some L sugars the D
            # names, how many varies with its multi-threaded relaxation), each H5' / H5'' ends up on the builder's
            # side of the sugar: about where the builder put that name, the other name ~1.7 A away
            assert "56 added" in text_log
            ref = atoms_of(full)
            for k, names in ref.items():
                for n in ("H5'", "H5''"):
                    if n in names:
                        other = "H5''" if n == "H5'" else "H5'"
                        assert math.dist(got[k][n], names[n]) < math.dist(got[k][n], names[other]), (k, n)
    ch = tmp_path / "ch.pdb"
    ch.write_text("\n".join((ln[:17] + " CH" + ln[20:]) if ln.startswith("ATOM") and ln[22:26].strip() == "2" else ln
                            for ln in B.build_helix("GCAUC", partner="none").splitlines()))
    with pytest.raises(H.RunError, match=r"1 N3-protonated cytidine\(s\) CH \(CH A:2\)"):
        H.hydrogens_command({"version": "t", "hydrogens": {}}, str(ch), str(tmp_path / "ch_h.pdb"))
    # LINK records stay
    linked = tmp_path / "linked.pdb"
    link = "LINK         O3'   G A   1                 P     C A   2     1555   1555  1.60"
    linked.write_text(link + "\n" + B.build_helix("GCAUC", partner="none"))
    H.hydrogens_command({"version": "t", "hydrogens": {}}, str(linked), str(tmp_path / "linked_h.pdb"))
    assert link in (tmp_path / "linked_h.pdb").read_text()


@needs_openmm
@needs_bash
def test_the_generated_script_runs(tmp_path):
    src = tmp_path / "model.pdb"
    src.write_text(B.build_helix("GGCAUCGAUGCC", partner="none", chirality="L"))
    node = PlanNode(id="h", tool="add-hydrogens", step=1, settings=TOOL.normalise({"python": sys.executable}),
                    files={"structure": str(src)})
    plan = Plan(WorkflowParams(project_name="hyd", stamp="20261206-1200", nodes=[node]), str(tmp_path / "plan"))
    assert not messages(plan.steps["h"].issues, "error"), plan.steps["h"].issues
    plan.write()
    folder = tmp_path / "plan" / "01_hydrogens"
    script = folder / "hyd_01_hydrogens_20261206-1200.sh"
    proc = subprocess.run(["bash", str(script)], capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    log = (folder / "hyd_01_hydrogens_20261206-1200.out").read_text()
    assert "hydrogens: 0 in the file, " in log and log.rstrip().endswith(H.FINISHED)
    got = atoms_of((folder / "hyd_01_hydrogens_20261206-1200.pdb").read_text())
    assert set(got[("A", "1", "0G")]) >= {"H5'", "H5''", "HO5'", "H8", "H1", "H21", "H22"}
