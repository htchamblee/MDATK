"""Planner step 'pdb-hygiene': a PDB prepared for the step it feeds.  Auto picks the profile of the connected step
(from its settings), several consumers get what they all accept and conflicting ones are an error that names them;
settings by hand that a consumer cannot take are errors; the planner says what the script will do with an input
that exists; the port data describe the result; the consumers' own planner checks take the PDB the script writes
(and, for AMOEBA, OpenMM's template matching when OpenMM is installed)."""

import os
import shutil
import subprocess
import sys

import pytest

from mdatk import pdbtools
from mdatk.config import WorkflowParams
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan, add_node, connect

sys.path.insert(0, os.path.dirname(__file__))
import hygiene_inputs as hi  # noqa: E402
from test_hygiene import messy_l  # noqa: E402

TOOL = TOOLS["pdb-hygiene"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")
try:
    from openmm import app
except ImportError:
    app = None
needs_openmm = pytest.mark.skipif(app is None, reason="needs OpenMM")


def messages(issues, level=None):
    return [i.message for i in issues if level is None or i.level == level]


def plan_for(tmp_path, consumers=(), text=None, settings=None, upstream=None):
    """input file (or the builder: ``upstream`` settings) -> hygiene -> consumers [(tool, port, settings)]."""
    wf = WorkflowParams(project_name="p")
    if upstream is not None:
        src = add_node(wf, "structure-builder", settings=upstream)
        out = "pdb"
    else:
        path = tmp_path / "in.pdb"
        path.write_text(text or messy_l())
        src = add_node(wf, "input-file", settings={"path": str(path), "kind": "pdb"})
        out = "file"
    h = add_node(wf, "pdb-hygiene", settings=settings or {})
    connect(wf, src.id, out, h.id, "structure")
    made = []
    for tool, port, s in consumers:
        c = add_node(wf, tool, settings=s)
        connect(wf, h.id, "structure", c.id, port)
        made.append(c)
    return wf, h, made


def ops(plan, h):
    return TOOL.decide(plan.steps[h.id].settings, plan.steps[h.id].ctx).ops


def test_the_step_and_its_options():
    assert (TOOL.label, TOOL.category, TOOL.tag) == ("PDB hygiene (MDATK)", "Structure building", "hygiene")
    s = TOOL.defaults()
    assert s["target"] == "auto" and s["on_refusal"] == "stop" and s["model"] == 1 and s["renumber"] == "keep"
    assert all(s[op] == "profile" for op in ("altloc", "waters", "hydrogens", "scheme", "strip_5p", "cryst1"))
    assert [p.name for p in TOOL.input_ports(s)] == ["structure"]
    assert [(p.name, p.kind) for p in TOOL.output_ports(s)] == [("structure", "pdb"), ("report", "text")]
    from mdatk.workflows import tools_by_category
    building = dict(tools_by_category())["Structure building"]
    assert [t.name for t in building] == ["structure-builder", "pdb-hygiene"]
    assert TOOL.describe(s) == "Auto: for the step it feeds"


@pytest.mark.parametrize("tool, port, settings, profile", [
    ("amber-build", "structure", {}, "amber"),
    ("openmm-md", "structure", {"source": "amoeba", "stages": [{"name": "m", "kind": "min"}]}, "amoeba"),
    ("add-hydrogens", "structure", {}, "openmm"),
    ("phenix-rsr", "model", {}, "refinement"), ("coot-rsr", "model", {}, "refinement"),
    ("restraint-dicts", "structure", {}, "refinement"), ("farfar2", "structure", {}, "rosetta"),
    ("simrna", "structure", {}, "standard"), ("rnamake", "structure", {}, "standard"),
    ("model-check", "models", {}, "analysis"), ("map-model-score", "model", {}, "analysis"),
    ("register-census", "models", {}, "analysis"), ("frame-check", "reference", {}, "analysis"),
    ("decoy-interface", "models", {}, "analysis"), ("body-hybrids", "old", {}, "analysis"),
    ("ensemble-compare", "arm_a", {}, "analysis"),
])
def test_auto_takes_the_profile_of_the_connected_step(tmp_path, tool, port, settings, profile):
    wf, h, (c,) = plan_for(tmp_path, [(tool, port, settings)], text=hi.helix("GGCAUC"))
    plan = Plan(wf, str(tmp_path / "out"))
    issues = plan.steps[h.id].issues
    assert any(m.startswith("Auto: prepared for") and plan.steps[c.id].label in m for m in messages(issues, "info"))
    want = TOOLS["pdb-hygiene"].decide(dict(TOOL.defaults(), target=profile), None).ops
    got = ops(plan, h)
    if tool == "amber-build":  # (from the build's own settings: its preparation strips hydrogens and phosphates too)
        assert got == want
    else:
        assert got == want, tool
    assert messages(issues, "error") == []


def test_the_amber_profile_follows_the_build_s_settings(tmp_path):
    wf, h, (c,) = plan_for(tmp_path, [("amber-build", "structure", {})], text=hi.helix("GGCAUC"))
    assert ops(Plan(wf), h)["terminals"] == "yes"
    c.settings["lrna_terminals"] = False  # the build's L names without 5'/3' variants
    assert ops(Plan(wf), h)["terminals"] == "no"
    c.settings["strip_5p"] = False  # the build keeps 5'-phosphates (a capped end)
    assert ops(Plan(wf), h)["strip_5p"] == "no"
    c.settings["prep"] = False  # no preparation in the build: everything must be done here
    o = ops(Plan(wf), h)
    assert (o["strip_5p"], o["hydrogens"]) == ("yes", "strip")


def test_several_consumers_and_conflicts(tmp_path):
    # the Amber build and its map-frame model for NAMD: one PDB (NAMD takes it as it is)
    wf, h, _ = plan_for(tmp_path, [("amber-build", "structure", {}), ("namd-mdff", "model", {})],
                        text=hi.helix("GGCAUC"))
    plan = Plan(wf)
    assert ops(plan, h)["scheme"] == "amber" and messages(plan.steps[h.id].issues, "error") == []
    assert any("matched to the topology by heavy-atom names" in m for m in messages(plan.steps[h.id].issues))
    # an analysis takes what the build needs
    wf, h, _ = plan_for(tmp_path, [("amber-build", "structure", {}), ("model-check", "models", {})],
                        text=hi.helix("GGCAUC"))
    assert messages(Plan(wf).steps[h.id].issues, "error") == []
    # tleap's names and Phenix's: one hygiene step per target
    wf, h, (a, p) = plan_for(tmp_path, [("amber-build", "structure", {}), ("phenix-rsr", "model", {})],
                             text=hi.helix("GGCAUC"))
    plan = Plan(wf)
    errors = messages(plan.steps[h.id].issues, "error")
    assert any("different residue names" in m and plan.steps[a.id].label in m and plan.steps[p.id].label in m
               and "give each its own PDB hygiene step" in m for m in errors)


def test_nothing_connected_is_a_clean_pdb(tmp_path):
    wf, h, _ = plan_for(tmp_path, text=hi.helix("GGCAUC"))
    plan = Plan(wf)
    infos = messages(plan.steps[h.id].issues, "info")
    assert any("nothing is connected to the output" in m for m in infos)
    assert ops(plan, h) == {op: TOOL.decide(dict(TOOL.defaults(), target="clean"), None).ops[op]
                            for op in ops(plan, h)}
    assert messages(plan.steps[h.id].issues, "error") == []


def test_settings_a_consumer_cannot_take_are_errors(tmp_path):
    amoeba = ("openmm-md", "structure", {"source": "amoeba", "stages": [{"name": "m", "kind": "min"}]})
    wf, h, (c,) = plan_for(tmp_path, [amoeba], text=hi.helix("GGCAUC"), settings={"hydrogens": "strip"})
    errors = messages(Plan(wf).steps[h.id].issues, "error")
    assert any(m.startswith("hydrogens 'strip':") and "needs rebuild or add missing" in m
               and "AMOEBA needs every hydrogen" in m for m in errors)
    # an explicit profile that the connected step cannot take
    wf, h, (c,) = plan_for(tmp_path, [amoeba], text=hi.helix("GGCAUC"), settings={"target": "refinement"})
    errors = messages(Plan(wf).steps[h.id].issues, "error")
    assert any("5'-phosphates removed 'no'" in m for m in errors)
    assert any("residue names 'ccd'" not in m for m in errors)  # (ccd names are fine for AMOEBA)
    # by hand within what the step accepts: fine
    wf, h, (c,) = plan_for(tmp_path, [amoeba], text=hi.helix("GGCAUC"), settings={"hydrogens": "add",
                                                                                   "scheme": "amber"})
    assert messages(Plan(wf).steps[h.id].issues, "error") == []


def test_the_planner_says_what_the_script_will_do(tmp_path):
    wf, h, _ = plan_for(tmp_path, [("amber-build", "structure", {})])
    plan = Plan(wf)
    infos = messages(plan.steps[h.id].issues, "info")
    scan = next(m for m in infos if m.startswith("in.pdb: "))
    for part in ("2 models", "1 residue(s) with alternate locations", "2 water(s)", "ligands GOL, SO4",
                 "modified 1MA, 5MC, OMG, PSU", "3 nucleotide(s) with missing heavy atoms (A:4, B:3, B:4)",
                 "1 LINK record(s)", "nucleotides 0 D, 12 L", "no CRYST1"):
        assert part in scan
    assert any(m.startswith("in.pdb: the script will convert: 4 modified residue(s)") and "A:2 OMG -> 0G" in m
               for m in infos)
    assert any(m.startswith("in.pdb: the script will add: missing heavy atoms") and "A:4 0A C8 N6 O2' (L)" in m
               for m in infos)
    assert any(m.startswith("in.pdb: the script will remove: models other than model 1 of 2") for m in infos)
    assert any(m.startswith("prepared for Amber") for m in infos)
    lines = TOOL.summary_lines(plan.steps[h.id].settings, plan.steps[h.id].ctx)
    assert lines[0] == "Prepared for Amber · system build (tleap):"
    assert any(ln.startswith("- residue names: amber (tleap reads the units") for ln in lines)
    # a refusal: the script would stop
    wf, h, _ = plan_for(tmp_path, [("simrna", "structure", {})])
    plan = Plan(wf)
    errors = messages(plan.steps[h.id].issues, "error")
    assert any("refused: 12 L nucleotide(s)" in m and "the script stops" in m for m in errors)
    wf.nodes[1].settings["on_refusal"] = "keep"
    assert any("refused: 12 L nucleotide(s)" in m and "written anyway" in m
               for m in messages(Plan(wf).steps[h.id].issues, "warning"))


def test_port_data_before_and_after_the_file_exists(tmp_path):
    # from the builder's data: an L helix without hydrogens, for AMOEBA (hydrogens added, 5'-OH)
    amoeba = ("openmm-md", "structure", {"source": "amoeba", "stages": [{"name": "m", "kind": "min"}]})
    wf, h, (c,) = plan_for(tmp_path, [amoeba], upstream={"sequence": "GGCAUC", "chirality": "L",
                                                          "phosphate5": True})
    plan = Plan(wf)
    data = plan.steps[h.id].outputs["structure"].data
    assert data["chirality"] == "L" and data["l_rna"] and data["hydrogens"] is True and data["phosphate5"] is False
    assert data["hygiene"] == "OpenMM · MD stages (AMOEBA)"
    # the AMOEBA step's checks of the port data: without the hygiene the builder's PDB is refused
    assert not any("hydrogens" in m or "5'-phosphates" in m for m in messages(plan.steps[c.id].issues, "error"))
    # from the file: measured
    wf, h, _ = plan_for(tmp_path, [("amber-build", "structure", {})])
    data = Plan(wf).steps[h.id].outputs["structure"].data
    assert (data["chirality"], data["l_rna"], data["hydrogens"], data["phosphate5"], data["ligands"]) == \
        ("L", True, False, False, 0)


def run_step(tmp_path, wf, h, python=sys.executable, env=None):
    plan = Plan(wf, str(tmp_path / "out"))
    assert messages(plan.steps[h.id].issues, "error") == []
    report = plan.write([h.id])
    script = next(p for p in report.written if p.endswith(".sh"))
    run = subprocess.run(["bash", script], capture_output=True, text=True, env=env, timeout=900)
    assert run.returncode == 0, run.stdout[-2000:] + run.stderr[-2000:]
    out = plan.node_path(plan.steps[h.id].outputs["structure"].path)
    return plan, out, plan.node_path(plan.steps[h.id].outputs["report"].path)


def consumer_errors(tmp_path, tool, port, path, settings=None):
    """The planner check of a step reading ``path`` (the file the hygiene step wrote)."""
    wf = WorkflowParams(project_name="q")
    c = add_node(wf, tool, settings=settings or {})
    c.files = {port: path}
    plan = Plan(wf, str(tmp_path / "check"))
    return [i.message for i in plan.steps[c.id].issues
            if i.level in ("error", "warning") and any(k in ("input:" + port, "lrna", "lrna_ranges", "extra_libs",
                                                             "dna_ff", "input:dictionaries") for k in i.keys)]


@needs_bash
def test_the_script_prepares_for_the_amber_build(tmp_path):
    wf, h, _ = plan_for(tmp_path, [("amber-build", "structure", {})], settings={"python": sys.executable})
    plan, out, report = run_step(tmp_path, wf, h)
    text = open(out).read()
    s = pdbtools.read_pdb(text)
    names = [r.name for r in s.residues()]
    assert names[:6] == ["LG5", "LG", "LC", "LA", "LU", "LC3"] and "MG" in names and "HOH" not in names
    assert not any(pdbtools.is_hydrogen(a, r.name) for r in s.residues() for a in r.atoms)
    assert {r.call for r in pdbtools.residue_hands(s)} == {"L"}
    assert "Converted:" in open(report).read()
    assert consumer_errors(tmp_path, "amber-build", "structure", out) == []
    # the build's own preparation keeps it as it is (but the hydrogens and phosphates it strips: none left)
    from mdatk.workflows.scripts import prep_pdb
    lines, stats = prep_pdb.prepare(text.splitlines())
    assert (stats["hydrogens"], stats["phosphates"]) == (0, 0)


@needs_bash
def test_the_script_prepares_for_refinement_and_rosetta(tmp_path):
    wf, h, _ = plan_for(tmp_path, [("phenix-rsr", "model", {})], settings={"python": sys.executable})
    _plan, out, _report = run_step(tmp_path, wf, h)
    s = pdbtools.read_pdb(open(out).read())
    names = {r.name for r in s.residues()}
    assert {"0G", "0C3", "OMG", "PSU"} <= names  # CCD names; the modified nucleotides are CCD components: kept
    assert consumer_errors(tmp_path, "phenix-rsr", "model", out) == [
        "the model contains 0C3, which the Chemical Component Dictionary does not define (it knows 0A/0C/0G/0U): "
        "connect a 'restraint-dicts' step with their dictionaries"]
    wf, h, _ = plan_for(tmp_path, [("farfar2", "structure", {})], settings={"python": sys.executable})
    _plan, out, _report = run_step(tmp_path, wf, h)
    lines = [ln for ln in open(out).read().splitlines() if ln.startswith(("ATOM", "HETATM"))]
    assert all(ln.startswith("ATOM") for ln in lines) and {ln[17:20].strip() for ln in lines} == {"0G", "0C", "0A",
                                                                                                    "0U"}


@needs_bash
@needs_openmm
def test_the_script_prepares_an_l_model_for_amoeba(tmp_path):
    from mdatk.workflows.scripts import openmm_md as H
    amoeba = ("openmm-md", "structure", {"source": "amoeba", "stages": [{"name": "m", "kind": "min"}]})
    wf, h, _ = plan_for(tmp_path, [amoeba], settings={"python": sys.executable})
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(p for p in sys.path if p)
    _plan, out, report = run_step(tmp_path, wf, h, env=env)
    pdb, atoms, residues, links = H.load_structure(out, out + ".tmp")
    assert H.template_problems(app.ForceField(H.AMOEBA_FORCEFIELD), pdb.topology, atoms, residues) == []
    assert H.structure_problems(atoms, residues, links) == []
    assert {r["hand"] for r in residues if r["nucleotide"]} == {"L"}
    assert consumer_errors(tmp_path, "openmm-md", "structure", out, {"source": "amoeba"}) == []
    assert "Added by OpenMM:" in open(report).read()


def test_generated_files(tmp_path):
    wf, h, _ = plan_for(tmp_path, [("amber-build", "structure", {})], text=hi.helix("GGCAUC"))
    plan = Plan(wf, str(tmp_path / "out"))
    step = plan.steps[h.id]
    files = TOOL.generate(step.settings, step.ctx)
    assert [f.role for f in files] == ["run", "helper"]
    sh = files[0].content
    assert f'"$PYTHON" {files[1].name} ' in sh and "openmm" not in sh.lower()
    helper = files[1].content
    assert "def hygiene_main(argv" in helper and "def read_pdb(source)" in helper and "'scheme': 'amber'" in helper
    amoeba = ("openmm-md", "structure", {"source": "amoeba", "stages": [{"name": "m", "kind": "min"}]})
    wf, h, _ = plan_for(tmp_path, [amoeba], text=hi.helix("GGCAUC"))
    plan = Plan(wf, str(tmp_path / "out"))
    step = plan.steps[h.id]
    files = TOOL.generate(step.settings, step.ctx)
    assert [f.role for f in files] == ["run", "helper", "helper"]
    assert "hydrogens" in files[0].content and "--finish" in files[0].content
    assert "def hydrogens_command(cfg, source, target):" in files[2].content
    assert TOOL.step_resources(step.settings, step.ctx) == ["openmm"]
    assert any("must import openmm" in m for m in messages(step.issues, "info"))


def test_protonated_cytidines_are_refused_for_amoeba_unless_converted_by_choice(tmp_path):
    """A CH (C+) before an AMOEBA step: Auto keeps it, so the planner's dry run refuses it, naming the residue (no
    change of protonation state unasked); Convert chosen by hand makes it a neutral C."""
    text = "\n".join((ln[:17] + " CH" + ln[20:]) if ln.startswith("ATOM") and ln[22:26].strip() == "3" else ln
                     for ln in hi.helix("GGCAUC").splitlines())
    amoeba = ("openmm-md", "structure", {"source": "amoeba", "stages": [{"name": "m", "kind": "min"}]})
    for target in (amoeba, ("add-hydrogens", "structure", {})):
        wf, h, _ = plan_for(tmp_path, [target], text=text)
        plan = Plan(wf)
        assert ops(plan, h)["protonated_c"] == "keep", target[0]
        assert any("CH" in m for m in messages(plan.steps[h.id].issues, "error")), target[0]
        wf, h, _ = plan_for(tmp_path, [target], text=text, settings={"protonated_c": "convert"})
        plan = Plan(wf)
        assert ops(plan, h)["protonated_c"] == "convert"
        assert not [m for m in messages(plan.steps[h.id].issues, "error") if "CH" in m], target[0]
