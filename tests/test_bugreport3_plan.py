"""Regression tests for the first part of the bug report on MDATK 0.1.4.1 (addendum 3): MDATK-BUG-116 to 122.

116  a step opened in the script wizard keeps the keys and values this version does not know
117  a plan write never follows a symbolic link inside the plan folder
118  the TIP4P/2005 box gets its charges whatever the white space; broken boxes give messages, not tracebacks
119  TIP4P-D builds cite the CHARMM22 ions leaprc.water.tip4pd loads, not Joung-Cheatham / Li-Merz
120  a step reading from a step with errors is not run (master script, run of a selection, planner)
121  ``workflow run`` refuses scripts written with other settings (``--force`` runs them anyway)
122  the Amber build's PDB preparation: alternate locations, other water names, an Hg ion

The wizard test needs GTK 3 and a display (``xvfb-run -a pytest``); the others do not."""

import os
import shutil
import subprocess
import sys

import pytest

from mdatk import pdbtools, tomlio
from mdatk.config import Project
from mdatk.workflows import TOOLS
from mdatk.workflows.manifest import IDENTITY
from mdatk.workflows.plan import LinkError, Plan, add_node, connect
from mdatk.workflows.runner import plan_jobs, stale_steps
from mdatk.workflows.scripts import prep_pdb, tip4p2005

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAMP = "20261208-1200"
needs_links = pytest.mark.skipif(not hasattr(os, "symlink") or os.name == "nt", reason="needs symbolic links")


def two_steps(sequence="GGCAUCGAUGCC"):
    """structure builder -> Amber build: a plan without errors and without input files."""
    p = Project()
    p.workflow.project_name, p.workflow.stamp = "t", STAMP
    b = add_node(p.workflow, "structure-builder", settings={"sequence": sequence})
    a = add_node(p.workflow, "amber-build")
    connect(p.workflow, b.id, "pdb", a.id, "structure")
    return p, b, a


def errors(plan, nid):
    return [i.message for i in plan.steps[nid].issues if i.level == "error"]


# ---------------------------------------------------------------------------------------------- 116
def test_116_stored_settings_keep_what_this_version_does_not_know():
    tool = TOOLS["amber-build"]
    s = tool.stored_settings({"future_option": "from a later MDATK", "water": "tip9p", "buffer": "wide"})
    assert s["future_option"] == "from a later MDATK" and list(s)[-1] == "future_option"  # after the known
    assert (s["water"], s["buffer"]) == ("tip9p", "wide")  # refused values stay as written
    assert s["mg_count"] == tool.defaults()["mg_count"]  # every option filled in
    assert tool.normalise(s)["water"] == "spce"  # the planner still plans with the default (and warns)
    md = TOOLS["amber-md"]
    s = md.stored_settings({"stages": [{"name": "m", "kind": "min", "maxcyc": "lots", "later": 1}, "junk",
                                       {"name": "h", "kind": "md", "also_later": [2]}]})
    assert [(r["name"], r["maxcyc"], r.get("later"), r.get("also_later")) for r in s["stages"]] == [
        ("m", "lots", 1, None), ("h", md.section("stages").record_defaults()["maxcyc"], None, [2])]
    # a key an older MDATK used, which normalise turns into today's, is not kept (it would be read again)
    f = TOOLS["farfar2-models"]
    s = f.stored_settings({"filter_term": "score", "filter_max": 3})
    assert "filter_term" not in s and "filter_max" not in s and s["filter_limits"] == "score <= 3"
    assert tool.unknown_settings({"water": "tip3p", "future_option": 1}) == {"future_option": 1}


try:
    import gi

    gi.require_version("Gtk", "3.0")
    from gi.repository import Gtk

    HAVE_GTK = bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")) and Gtk.init_check([])[0]
except (ImportError, ValueError):  # pragma: no cover
    HAVE_GTK = False


class Host:
    """What the wizard uses of RNAdo."""

    def __init__(self, project):
        self.project, self.project_path, self.log = project, None, []

    def append_log(self, text):
        self.log.append(text)

    def error(self, text, detail=""):
        self.log.append(text)

    info = error

    def save_project(self, save_as=False):
        return False

    def without_edit(self, change):
        change()

    def run_scripts(self, *a, **k):
        return False


@pytest.mark.skipif(not HAVE_GTK, reason="needs GTK 3 and a display")
def test_116_the_wizard_keeps_them_through_an_edit_and_defaults(tmp_path):
    from mdatk.gui.wizard import WizardWindow

    p, _b, a = two_steps()
    p.workflow.out_dir = str(tmp_path)
    a.settings = {"future_option": "from a later MDATK", "water": "tip9p", "buffer": 14.0}
    win = WizardWindow(Host(p), node=a, plan_provider=lambda: Plan(p.workflow, str(tmp_path)))
    try:
        assert a.settings["future_option"] == "from a later MDATK" and a.settings["water"] == "tip9p"
        form = next(f for f in win.forms.values() if hasattr(f, "rows") and "buffer" in f.rows)
        form.rows["buffer"][4](16.0)  # the user changes the buffer
        win._on_option_change("buffer")
        assert (a.settings["buffer"], a.settings["water"], a.settings["future_option"]) == (
            16.0, "tip9p", "from a later MDATK")
        win.reset_defaults()
        assert a.settings["future_option"] == "from a later MDATK" and a.settings["water"] == "spce"
    finally:
        win.destroy()


# ---------------------------------------------------------------------------------------------- 117
@needs_links
def test_117_a_write_does_not_follow_links(tmp_path):
    p, b, a = two_steps()
    root = tmp_path / "plan"
    plan = Plan(p.workflow, str(root))
    plan.write()  # the folders exist now
    victim = tmp_path / "victim.txt"
    victim.write_text("precious\n")
    build = plan.steps[a.id]
    script = root / build.ctx.from_own(next(f.name for f in build.files if f.role == "run"))
    script.unlink()
    os.symlink(victim, script)  # the step's script is a link to a file outside the plan folder
    report = Plan(p.workflow, str(root)).write()
    assert victim.read_text() == "precious\n" and os.path.islink(script)
    assert report.skipped[a.id] == f"refusing to write through a symbolic link: {script}"
    assert b.id not in report.skipped and report.master  # the other step and the master script are written
    # a linked step folder: refused before its earlier run could move through it
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    folder = root / build.ctx.folder
    shutil.rmtree(folder)
    os.symlink(elsewhere, folder)
    report = Plan(p.workflow, str(root)).write()
    assert report.skipped[a.id] == f"refusing to write through a symbolic link: {folder}"
    assert os.listdir(elsewhere) == []
    # a temporary name planted as a link (0.1.4.1 wrote '<file>.tmp'): never followed, never left behind
    os.unlink(folder)
    folder.mkdir()
    os.symlink(victim, str(script) + ".tmp")
    Plan(p.workflow, str(root)).write()
    assert victim.read_text() == "precious\n" and script.is_file() and not script.is_symlink()
    assert [n for n in os.listdir(folder) if n.endswith(".tmp")] == [script.name + ".tmp"]  # only the planted one
    # the plan's own files: refused before anything is written
    master = root / f"t_00_plan_{STAMP}.sh"
    master.unlink()
    os.symlink(victim, master)
    with pytest.raises(LinkError, match="refusing to write through a symbolic link"):
        Plan(p.workflow, str(root)).write()
    assert victim.read_text() == "precious\n"
    # the plan folder itself may be a link: the user chose it
    linked_root = tmp_path / "linked-plan"
    os.symlink(tmp_path / "real-plan", linked_root)
    (tmp_path / "real-plan").mkdir()
    report = Plan(p.workflow, str(linked_root)).write()
    assert not report.skipped and os.path.isfile(report.master)


# ---------------------------------------------------------------------------------------------- 118
BOX_HEAD = ['!!index array str', ' "TIP4PEWBOX"',
            '!entry.TIP4PEWBOX.unit.atoms table  str name  str type  int typex  int resx  int flags  int seq  int '
            'elmnt  dbl chg']
ATOMS = [' "O" "OW" 0 1 131072 1 8 0.000000', ' "H1" "HW" 0 1 131072 2 1 0.524220',
         ' "H2" "HW" 0 1 131072 3 1 0.524220', ' "EPW" "EP" 0 1 131072 4 0 -1.048440']
POS = ['!entry.TIP4PEWBOX.unit.positions table  dbl x  dbl y  dbl z', ' 0.0 0.0 0.0', ' 0.9572 0.0 0.0',
       ' -0.2400 0.9266 0.0', ' 0.1 0.1 0.0']


def box(atoms=ATOMS, pos=POS):
    return "\n".join(BOX_HEAD[:2] + ([BOX_HEAD[2]] + atoms if atoms is not None else []) + pos) + "\n"


def test_118_tip4p2005_charges_whatever_the_white_space(tmp_path):
    out = tip4p2005.off_text(box([a + "  " for a in ATOMS]))
    atoms = [ln for ln in out.splitlines() if ln.startswith((' "H1" "HW" 0 1 131072', ' "EPW" "EP" 0 1 131072'))]
    assert atoms[0].split()[-1] == "0.556400" and atoms[1].split()[-1] == "-1.112800"
    assert atoms[0].endswith("  ")  # the white space stays

    def refused(text):  # the script: a message and status 1, no traceback
        src = tmp_path / "tip4pewbox.off"
        src.write_text(text)
        assert tip4p2005.main([str(src), str(tmp_path / "out")]) == 1

    for text, message in ((box(atoms=None), "TIP4PEWBOX has no atoms table"),
                          (box(ATOMS[:1] + ["   "] + ATOMS[2:]), "TIP4PEWBOX atoms table: line 2 is empty"),
                          (box(pos=POS[:2] + [" 1.0 2.0"] + POS[3:]),
                           "TIP4PEWBOX positions table: line 2 has 2 numbers, expected x y z"),
                          (box(pos=POS[:1] + [" 0.0 0.0 0.0"] * 4),
                           "TIP4PEWBOX water 1: an O-H vector or the H-O-H bisector has zero length")):
        with pytest.raises(ValueError, match=message):
            tip4p2005.off_text(text)
        refused(text)


# ---------------------------------------------------------------------------------------------- 119
def test_119_tip4pd_cites_the_charmm22_ions(tmp_path):
    tool = TOOLS["amber-build"]
    s = tool.normalise({"water": "tip4pd", "mg_count": 4})
    res = tool.resources(s)
    assert "ions_charmm22" in res and "ions_jc" not in res and "ions_lm126" not in res
    s = tool.normalise({"water": "tip3p", "mg_count": 4})
    assert {"ions_jc", "ions_lm126"} <= set(tool.resources(s)) and "ions_charmm22" not in tool.resources(s)
    from mdatk._citation_data import REFERENCE_DATA, RESOURCE_DATA
    assert next(r for r in RESOURCE_DATA if r["id"] == "ions_charmm22")["keys"] == ["beglov1994"]
    assert next(r for r in REFERENCE_DATA if r["key"] == "beglov1994")["doi"] == "10.1063/1.466711"
    p, _b, a = two_steps()
    a.settings = {"water": "tip4pd", "mg_count": 4}
    plan = Plan(p.workflow, str(tmp_path))
    infos = [i.message for i in plan.steps[a.id].issues if i.level == "info"]
    assert any(m.startswith("TIP4P-D: leaprc.water.tip4pd loads the CHARMM22 ion parameters") and
               "Mg²⁺ with the 12-6 model is CHARMM22's" in m for m in infos), infos


# ---------------------------------------------------------------------------------------------- 120
def broken_upstream(tmp_path):
    """builder (no sequence: errors) -> Amber build -> Amber MD, and a second builder."""
    p, b, a = two_steps(sequence="")
    m = add_node(p.workflow, "amber-md", settings={"stages": [dict(name="min1", kind="min")]})
    connect(p.workflow, a.id, "topology", m.id, "topology")
    connect(p.workflow, a.id, "coordinates", m.id, "coordinates")
    other = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCC"})
    plan = Plan(p.workflow, str(tmp_path / "plan"))
    assert errors(plan, b.id) and not errors(plan, a.id) and not errors(plan, m.id), errors(plan, b.id)
    return p, plan, b, a, m, other


def test_120_readers_of_a_step_with_errors_are_not_run(tmp_path):
    p, plan, b, a, m, other = broken_upstream(tmp_path)
    assert plan.blocked() == {a.id: [b.id], m.id: [b.id]}
    script = plan.master_script()
    for nid in (a.id, m.id):
        label = plan.steps[nid].label
        block = script.split(f"# {label}\n", 1)[1].split("\n\n", 1)[0]
        assert block == f"#   (not run: reads from {plan.steps[b.id].label}, which has errors)", block
    assert f'bash "{plan.steps[other.id].ctx.from_own(plan.steps[other.id].files[0].name)}"' in script \
        or "bash " in script.split(f"# {plan.steps[other.id].label}\n", 1)[1]
    # plan_jobs (planner, wizard, workflow run) leaves them out, selected without the broken step or not
    assert [j.node_id for j in plan_jobs(plan, [a.id, m.id])] == []
    assert [j.node_id for j in plan_jobs(plan)] == [other.id]


@pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")
def test_120_workflow_run_of_a_selection(tmp_path):
    p, plan, b, a, m, other = broken_upstream(tmp_path)
    path = tmp_path / "p.mdatk.toml"
    p.workflow.out_dir = str(tmp_path / "plan")
    p.save(str(path))
    run = subprocess.run([sys.executable, "-m", "mdatk", "workflow", "run", "-p", str(path), "--step",
                          str(plan.steps[m.id].node.step)], capture_output=True, text=True, cwd=ROOT,
                         env=dict(os.environ, PYTHONPATH=ROOT))
    assert run.returncode == 1, run.stdout + run.stderr
    assert (f"{plan.steps[m.id].label}: not started (it reads from {plan.steps[b.id].label}, which has errors)"
            in run.stderr), run.stderr


# ---------------------------------------------------------------------------------------------- 121
def test_121_scripts_written_with_other_settings_are_refused(tmp_path):
    p, b, a = two_steps()
    root = str(tmp_path / "plan")
    assert set(stale_steps(Plan(p.workflow, root))) == {b.id, a.id}  # nothing written yet
    assert stale_steps(Plan(p.workflow, root))[a.id] == "its files are not written yet; write the plan first"
    Plan(p.workflow, root).write()
    plan = Plan(p.workflow, root)
    record = tomlio.load(os.path.join(root, plan.steps[a.id].ctx.folder, IDENTITY))
    assert record["settings"] == plan.settings_digest(a.id)
    assert stale_steps(plan) == {}
    a.settings = dict(a.settings or {}, buffer=17.0)  # changed, not written
    assert stale_steps(Plan(p.workflow, root)) == {
        a.id: "its files on disk were written with other settings; write the plan first"}
    b.settings = dict(b.settings, sequence="GGCAUCGAUGCA")  # upstream: the build reads another structure
    assert set(stale_steps(Plan(p.workflow, root))) == {b.id, a.id}
    Plan(p.workflow, root).write()
    assert stale_steps(Plan(p.workflow, root)) == {}
    # an input that appears on disk (the run of the step before) does not change the fingerprint
    from mdatk import builder
    plan = Plan(p.workflow, root)
    pdb = os.path.join(root, plan.steps[a.id].ctx.inputs["structure"].paths[0])
    with open(pdb, "w", encoding="utf-8") as fh:
        fh.write(builder.build_helix("GGCAUCGAUGCA", partner="none"))
    assert stale_steps(Plan(p.workflow, root)) == {}
    # a record without a fingerprint (MDATK 0.1.4.1 and before): taken as it is
    ident = os.path.join(root, plan.steps[a.id].ctx.folder, IDENTITY)
    data = tomlio.load(ident)
    data.pop("settings")
    with open(ident, "w", encoding="utf-8") as fh:
        fh.write(tomlio.dumps(data))
    a.settings = dict(a.settings, buffer=18.0)
    assert stale_steps(Plan(p.workflow, root)) == {}


@pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")
def test_121_workflow_run_refuses_and_force(tmp_path):
    p, b, a = two_steps()
    path = tmp_path / "p.mdatk.toml"
    p.workflow.out_dir = str(tmp_path / "plan")
    p.save(str(path))
    env = dict(os.environ, PYTHONPATH=ROOT)
    mdatk = [sys.executable, "-m", "mdatk", "workflow"]
    subprocess.run(mdatk + ["write", "-p", str(path)], capture_output=True, text=True, cwd=ROOT, env=env, check=True)
    data = tomlio.load(str(path))
    node = next(n for n in data["workflow"]["nodes"] if n["tool"] == "structure-builder")
    node["settings"]["sequence"] = "GGCAUCGAUGCA"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(tomlio.dumps(data))
    run = subprocess.run(mdatk + ["run", "-p", str(path), "--step", "1"], capture_output=True, text=True,
                         cwd=ROOT, env=env)
    assert run.returncode == 1 and "its files on disk were written with other settings; write the plan first" \
        in run.stderr and "error: nothing was run (use --force to run the scripts on disk anyway)" in run.stderr
    run = subprocess.run(mdatk + ["run", "-p", str(path), "--step", "1", "--force"], capture_output=True,
                         text=True, cwd=ROOT, env=env)
    assert "nothing was run" not in run.stderr


# ---------------------------------------------------------------------------------------------- 122
PREP = """\
ATOM      1  C4'   G A   1       1.000   0.000   0.000  1.00  0.00           C
ATOM      2  N9 A  G A   1       2.000   0.000   0.000  1.00  0.00           N
ATOM      3  N9 B  G A   1       2.100   0.000   0.000  1.00  0.00           N
HETATM    4  O   SPC W   1      10.000   0.000   0.000  1.00  0.00           O
HETATM    5  HG   HG M   1      20.000   0.000   0.000  1.00  0.00
ATOM      6  SG  CYS P   1      30.000   0.000   0.000  1.00  0.00           S
ATOM      7  HG  CYS P   1      31.000   0.000   0.000  1.00  0.00
"""


def test_122_prep_pdb_alternate_locations_waters_and_hg(tmp_path, capsys):
    src, out = tmp_path / "in.pdb", tmp_path / "out.pdb"
    src.write_text(PREP)
    assert prep_pdb.main([str(src), str(out)]) == 0
    atoms = [ln for ln in out.read_text().splitlines() if ln.startswith(("ATOM", "HETATM"))]
    assert [(ln[12:16].strip(), ln[16], ln[17:20].strip()) for ln in atoms] == [
        ("C4'", " ", "G"), ("N9", " ", "G"), ("HG", " ", "HG"), ("SG", " ", "CYS")]  # cysteine's HG: a hydrogen
    assert atoms[1][30:38].strip() == "2.000"  # the first location
    err = capsys.readouterr().err
    assert "removed 1 hydrogens, 0 5'-phosphate atoms, 1 water atoms, 1 alternate-location atoms" in err
    assert "kept the ions of the input: 1 Hg2+" in err
    assert set(pdbtools._WATER) <= prep_pdb.WATERS
