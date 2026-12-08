"""Regression tests for the second part of the bug report on MDATK 0.1.4.1 (addendum 3): the crashes, misleading
messages and minor items MDATK-BUG-123 to 131 and 133 to 139 (132, the G·U wobble geometry, comes with the
builder's part)."""

import datetime as dt
import os
import shutil
import subprocess
import sys
import threading
import time

import pytest

from mdatk import pdbtools
from mdatk.config import PlanNode, Project, WorkflowParams
from mdatk.workflows import TOOLS, naming, rna, runner
from mdatk.workflows.base import absolute_path, windows_path
from mdatk.workflows.plan import INTERNAL_WRITE_ERROR, Plan, add_node, connect
from mdatk.workflows.scripts import amber2gmx, cp_retype, gmx_posre, prep_pdb

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAMP = "20261208-1200"
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")


def mdatk(*args, cwd=None):
    return subprocess.run([sys.executable, "-m", "mdatk", *args], capture_output=True, text=True,
                          cwd=cwd or ROOT, env=dict(os.environ, PYTHONPATH=ROOT))


def messages(plan, nid, level=None):
    return [i.message for i in plan.steps[nid].issues if level is None or i.level == level]


# ---------------------------------------------------------------------------------------------- 123
def test_123_non_finite_numbers_are_refused():
    md, build = TOOLS["amber-md"], TOOLS["amber-build"]
    opt = next(o for o in md.section("stages").options if o.key == "maxcyc")
    for value in ("inf", "-inf", "1e400", float("inf"), "nan"):
        with pytest.raises(ValueError, match="maxcyc: expected a finite number"):
            opt.coerce(value)
    issues = []
    s = build.normalise({"buffer": float("nan")}, issues)
    assert s["buffer"] == build.defaults()["buffer"] and "buffer: expected a finite number, got nan" in \
        issues[0].message
    # a whole plan with infinity in a stage is checked (it stopped with OverflowError)
    p = Project()
    n = add_node(p.workflow, "amber-md")
    n.settings = {"stages": [dict(name="m", kind="min", maxcyc=float("inf"))]}  # as a project file gives it
    plan = Plan(p.workflow, "/tmp/never-written")
    assert any("expected a finite number" in m for n in plan.order for m in messages(plan, n))


# ---------------------------------------------------------------------------------------------- 124
def test_124_one_steps_generator_error_does_not_stop_the_write(tmp_path, monkeypatch):
    p = Project()
    p.workflow.project_name, p.workflow.stamp = "t", STAMP
    b = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCC"})
    other = add_node(p.workflow, "structure-builder", settings={"sequence": "GGAACC"})
    tool = type(TOOLS["structure-builder"])
    real = tool.generate

    def broken(self, s, ctx):
        if s["sequence"] == "GGCC":
            raise RuntimeError("a generator bug")
        return real(self, s, ctx)

    monkeypatch.setattr(tool, "generate", broken)
    plan = Plan(p.workflow, str(tmp_path))
    report = plan.write()
    assert report.skipped == {b.id: f"{INTERNAL_WRITE_ERROR}: a generator bug"}
    assert os.path.isfile(report.master) and os.path.isfile(report.summary)
    assert any(plan.steps[other.id].ctx.folder in w for w in report.written)
    master = open(report.master).read()
    assert f"# {plan.steps[b.id].label}\n#   (not written: {INTERNAL_WRITE_ERROR})" in master
    # a colour that is not # and six hexadecimal digits is drawn grey
    from mdatk.workflows.vmd import _hex_rgb
    assert _hex_rgb("#zz0000") == (0.5, 0.5, 0.5) and _hex_rgb("#ff0000") == (1.0, 0.0, 0.0)


def test_124_a_ports_error_is_the_steps_error(monkeypatch):
    p = Project()
    b = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCC"})
    add_node(p.workflow, "structure-builder", settings={"sequence": "GGAACC"})
    tool = type(TOOLS["structure-builder"])
    monkeypatch.setattr(tool, "input_ports", lambda self, s: (_ for _ in ()).throw(RuntimeError("ports bug")))
    plan = Plan(p.workflow, "/tmp/never-written")
    assert messages(plan, b.id, "error") == ["internal error while checking this step: ports bug"]


# ---------------------------------------------------------------------------------------------- 125
@needs_bash
def test_125_no_amberhome_and_no_tleap(tmp_path):
    p = Project()
    p.workflow.project_name, p.workflow.stamp = "t", STAMP
    b = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCAUCGAUGCC"})
    a = add_node(p.workflow, "amber-build")
    connect(p.workflow, b.id, "pdb", a.id, "structure")
    plan = Plan(p.workflow, str(tmp_path))
    plan.write()
    script = next(open(os.path.join(tmp_path, plan.steps[a.id].ctx.from_own(f.name))).read()
                  for f in plan.steps[a.id].files if f.role == "run")
    head = script.split("# AmberTools data folder", 1)[1].split("\n\n", 1)[0]
    (tmp_path / "amberhome.sh").write_text("\n".join(head.splitlines()[1:]) + "\n")
    run = subprocess.run(["bash", str(tmp_path / "amberhome.sh")], capture_output=True, text=True,
                         env={"PATH": "/usr/bin:/bin"})
    assert run.returncode == 1 and run.stderr.strip() == (
        "ERROR: AmberTools not found: AMBERHOME is not set and tleap is not on PATH; set AMBERHOME or put tleap on "
        "PATH")


# ---------------------------------------------------------------------------------------------- 126
def test_126_nothing_to_restrain_is_an_error(tmp_path):
    from mdatk.workflows.amber import restraint_pairs
    s = {"wobble": False, "r1": 1.3, "r2": 1.8, "r3": 3.2, "r4": 3.7}
    _pairs, issues = restraint_pairs(rna.build_model("GCAUGGCAUC GAUGCCAUGC", ".......... .........."), s)
    assert [(i.level, i.message) for i in issues] == [
        ("error", "nothing to restrain: the secondary structure has no base pairs")]
    _pairs, issues = restraint_pairs(rna.build_model("GAAAU", "(...)"), s)  # a G·U pair, wobble pairs off
    assert ("error", "nothing to restrain: the secondary structure contains no restrainable base pairs") in \
        [(i.level, i.message) for i in issues]
    # the CLI: an error ends with status 1 and writes nothing (an existing file stays)
    top = tmp_path / "rna.parm7"
    top.write_text("not used\n")
    out = tmp_path / "r.dist"
    out.write_text("kept\n")
    run = mdatk("workflow", "restraints", "--top", str(top), "--sequence", "GCAUGGCAUC GAUGCCAUGC",
                "--dotbracket", "(((((((((( ))))))))))", "--r", "3.7", "2.7", "3.2", "2.3", "-o", str(out))
    assert run.returncode == 1 and "ERROR: restraint distances must satisfy r1 ≤ r2 ≤ r3 ≤ r4" in run.stderr
    assert out.read_text() == "kept\n"
    run = mdatk("workflow", "restraints", "--top", str(top), "--sequence", "GCAUGGCAUC GAUGCCAUGC",
                "--dotbracket", ".......... ..........", "-o", str(out))
    assert run.returncode == 1 and "nothing to restrain" in run.stderr and out.read_text() == "kept\n"


# ---------------------------------------------------------------------------------------------- 127
def test_127_a_parm_dat_without_its_blocks(tmp_path):
    with pytest.raises(ValueError, match=r"parm10.dat: 3 of the blocks MASS, BOND, ANGLE, DIHE and IMPROPER "
                                         r"\(separated by blank lines\) found; not an Amber parm\*.dat file"):
        cp_retype._parm_sections("title\nOW 16.0\n\nHW\nOW-HW 553.0 0.9572\n\nHW-OW-HW 100.0 104.52\n")


# ---------------------------------------------------------------------------------------------- 128
def test_128_prep_pdb_messages(tmp_path, capsys):
    water = tmp_path / "w.pdb"
    water.write_text("HETATM    1  O   HOH W   1       1.000   0.000   0.000  1.00  0.00           O\n"
                     "HETATM    2  H1  HOH W   1       1.900   0.000   0.000  1.00  0.00           H\n")
    assert prep_pdb.main([str(water), str(tmp_path / "x.pdb")]) == 1
    assert f"ERROR: no atoms left in {water}: all 2 atom records were removed (2 water atoms)" in \
        capsys.readouterr().err
    empty = tmp_path / "e.pdb"
    empty.write_text("REMARK nothing\nEND\n")
    assert prep_pdb.main([str(empty), str(tmp_path / "x.pdb")]) == 1
    assert f"ERROR: no atoms found in {empty}" in capsys.readouterr().err
    good = tmp_path / "g.pdb"
    good.write_text("ATOM      1  C4'   G A   1       1.000   0.000   0.000  1.00  0.00           C\n")
    assert prep_pdb.main([str(good), str(tmp_path / "nodir" / "out.pdb")]) == 1
    assert capsys.readouterr().err.startswith("ERROR: [Errno 2]")


# ---------------------------------------------------------------------------------------------- 129
def test_129_nbfix19_with_an_own_cp_frcmod_warns(tmp_path):
    p = Project()
    b = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCAUCGAUGCC"})
    a = add_node(p.workflow, "amber-build", settings={"cp_source": "frcmod", "cp_frcmod": "/x/frcmod.cp",
                                                      "nbfix19": True})
    connect(p.workflow, b.id, "pdb", a.id, "structure")
    warn = messages(Plan(p.workflow, str(tmp_path)), a.id, "warning")
    assert any(m.startswith("with an own CP frcmod the NBfix19 pair 'changeLJPair @%HO @%OS' also acts on the "
                            "ribose O4'") for m in warn), warn
    a.settings["cp_source"] = "lib"
    assert not any("also acts on the ribose O4'" in m for m in messages(Plan(p.workflow, str(tmp_path)), a.id))


# ---------------------------------------------------------------------------------------------- 130
def test_130_the_conversion_without_parmed(monkeypatch, capsys):
    import builtins
    real = builtins.__import__

    def no_parmed(name, *a, **k):
        if name == "parmed":
            raise ImportError("No module named 'parmed'")
        return real(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", no_parmed)
    assert amber2gmx.main(["a.parm7", "a.rst7", "o.top", "o.gro"]) == 1
    err = capsys.readouterr().err
    assert err.startswith("ERROR: the conversion needs ParmEd, which ") and "pip install parmed" in err


# ---------------------------------------------------------------------------------------------- 131
@needs_bash
def test_131_a_topology_path_with_shell_characters(tmp_path):
    odd = tmp_path / 'w/$HOME "b"'
    odd.mkdir(parents=True)
    top = odd / "sys.parm7"
    top.write_text("x\n")
    run = mdatk("workflow", "generate", "amber-md", "--input", "coordinates=/x/s.rst7", "--input",
                f"topology={top}", "--input", "restraints=/x/r.dist", "--stamp", STAMP, "--out-dir",
                str(tmp_path / "o"))
    assert run.returncode == 0, run.stderr
    script = next(p for p in (tmp_path / "o").rglob("*amber-md*.sh"))
    line = next(ln for ln in script.read_text().splitlines() if ln.startswith("TOP="))
    out = subprocess.run(["bash", "-c", line + '\nprintf %s "$TOP"'], capture_output=True, text=True)
    assert out.stdout == str(top)
    # an ordinary path keeps its double quotes
    assert mdatk("workflow", "generate", "amber-md", "--input", "coordinates=/x/s.rst7", "--input",
                 "topology=/data/sys.parm7", "--input", "restraints=/x/r.dist", "--stamp", STAMP, "--out-dir",
                 str(tmp_path / "p")).returncode == 0
    script = next(p for p in (tmp_path / "p").rglob("*amber-md*.sh"))
    assert 'TOP="/data/sys.parm7"' in script.read_text()


# ---------------------------------------------------------------------------------------------- 133
def test_133_position_restraints_for_every_nucleotide_mdatk_reads():
    names = [pre + base + end for base in "ACGU" for pre in ("", "R", "L", "0") for end in ("", "5", "3", "N")]
    names += [pre + base + end for base in "ACGT" for pre in ("D",) for end in ("", "5", "3", "N")]
    names += ["T", "T5", "0DA", "0DC", "0DG", "0DT", "LDA", "LDG5", "LDAN", pdbtools.PROTONATED_C]
    for name in names:
        if pdbtools.parse_residue_name(name) is not None:
            assert gmx_posre.is_nucleic(name), name
    assert gmx_posre.PROTONATED_C == pdbtools.PROTONATED_C
    for name in ("PSU", "HOH", "NA", "CL", "MG", "K", "WAT", "LIG"):
        assert not gmx_posre.is_nucleic(name), name


# ---------------------------------------------------------------------------------------------- 134
def test_134_sequences():
    for text, shown in (("ACGUß", "ß"), ("ACGUé", "é")):
        with pytest.raises(ValueError, match=f"characters other than A, C, G, U: {shown}$"):
            rna.parse_sequence(text)
    assert [c.id for c in rna.parse_sequence(" ".join(["G"] * 27))][-2:] == ["Z", "a"]
    assert rna.parse_sequence(" ".join(["G"] * 62))[-1].id == "9"
    with pytest.raises(ValueError, match=r"too many chains: at most 62 \(chain ids A-Z, a-z, 0-9\)"):
        rna.parse_sequence(" ".join(["G"] * 63))
    m = rna.build_model("GACUC", ".....")
    assert m.base(1) == "G" and m.base(5) == "C"
    for k in (0, -1, 6):
        with pytest.raises(ValueError, match=rf"residue {k} is not in the sequence \(5 residues\)"):
            m.base(k)
    assert rna.parse_sequence("acgu")[0].sequence == "ACGU"


# ---------------------------------------------------------------------------------------------- 135
def test_135_files_named_in_settings_are_found_where_the_script_reads_them(tmp_path, monkeypatch):
    from mdatk.workflows.amber import _lib_paths
    root = tmp_path / "plan"
    folder = root / "02_amber-build"
    folder.mkdir(parents=True)
    (folder / "lig.lib").write_text("x\n")
    (tmp_path / "cwd.lib").write_text("x\n")
    monkeypatch.chdir(tmp_path)  # where RNAdo was started: never searched

    class Ctx:
        pass

    ctx = Ctx()
    ctx.root, ctx.folder = str(root), "02_amber-build"
    assert _lib_paths(["lig.lib", "cwd.lib", str(tmp_path / "cwd.lib")], ctx) == (
        [str(folder / "lig.lib"), str(tmp_path / "cwd.lib")], ["cwd.lib"])
    # FARFAR2's own FASTA / secstruct: read in the step folder, a file the planner cannot place has no model
    ff = TOOLS["farfar2"]
    s = ff.normalise({"make_inputs": False, "fasta_file": "seq.fasta"})
    (tmp_path / "seq.fasta").write_text(">x\nGGGAAACCC\n")  # in the working directory: not read
    ctx.folder = "01_farfar2"
    assert ff.model(s, ctx)[0] is None
    (root / "01_farfar2").mkdir()
    (root / "01_farfar2" / "seq.fasta").write_text(">x\nGGGAAACCC\n")
    assert ff.model(s, ctx)[0].sequence == "GGGAAACCC"


# ---------------------------------------------------------------------------------------------- 136
def test_136_new_stamp_is_another_stamp():
    now = dt.datetime(2026, 12, 8, 18, 1, 30)
    assert naming.new_stamp_after("20261208-1801", now) == "20261208-1802"  # the same minute
    assert naming.new_stamp_after("20261208-1830", now) == "20261208-1831"  # a clock set back
    assert naming.new_stamp_after("20261208-1700", now) == "20261208-1801"
    assert naming.new_stamp_after("", now) == "20261208-1801"


# ---------------------------------------------------------------------------------------------- 137
@needs_bash
@pytest.mark.skipif(not hasattr(os, "killpg"), reason="process groups")
def test_137_a_program_left_running_belongs_to_the_run(tmp_path):
    script = tmp_path / "bg.sh"
    script.write_text("( sleep 1.5; echo done > bg_done.txt ) > /dev/null 2>&1 &\necho started\n")
    lines = []
    t = time.time()
    code, out = runner.run_script(str(script), on_line=lines.append)
    assert code == 0 and (tmp_path / "bg_done.txt").is_file() and time.time() - t >= 1.4
    assert lines[0] == "started" and lines[1].startswith("Waiting for the programs the script left running")
    # a cancel ends it
    (tmp_path / "bg_done.txt").unlink()
    script.write_text("( sleep 30; echo done > bg_done.txt ) > /dev/null 2>&1 &\necho started\n")
    cancel = threading.Event()
    threading.Timer(0.5, cancel.set).start()
    t = time.time()
    with pytest.raises(runner.ScriptCancelled):
        runner.run_script(str(script), on_line=lambda line: None, cancel=cancel)
    assert time.time() - t < 15 and not (tmp_path / "bg_done.txt").exists()


# ---------------------------------------------------------------------------------------------- 138
def test_138_windows_paths(tmp_path):
    assert windows_path("C:/data/x.parm7") and windows_path("C:\\data") and windows_path("\\\\server\\share")
    assert not windows_path("/home/x") and not windows_path("rel/x") and not windows_path("D:x")
    assert absolute_path("D:/data/h.pdb") and absolute_path("/x") and not absolute_path("x")
    from mdatk.workflows.simrna import _up
    assert _up("D:/data/h.pdb") == "D:/data/h.pdb" and _up("h.pdb") == "../../h.pdb"
    node = PlanNode(id="m", tool="amber-md", step=1, settings=TOOLS["amber-md"].normalise({}),
                    files={"topology": "C:\\data\\sys.parm7", "coordinates": "/x/s.rst7", "restraints": "/x/r.dist"})
    plan = Plan(WorkflowParams(project_name="t", stamp=STAMP, nodes=[node]), str(tmp_path))
    assert ("Topology (parm7): a Windows path in a script for Linux / WSL: C:/data/sys.parm7; copy the file next "
            "to the plan or give its Linux path") in messages(plan, "m", "warning"), messages(plan, "m")
    assert plan.steps["m"].ctx.inp("topology") == "C:\\data\\sys.parm7"  # not made relative to the program's cwd


def test_138_disang_files_are_written_with_lf(tmp_path):
    from mdatk.cli import cmd_workflow_restraints  # noqa: F401 - the CLI writes with newline="\n"
    import inspect
    assert 'newline="\\n"' in inspect.getsource(cmd_workflow_restraints)


# ---------------------------------------------------------------------------------------------- 139
def test_139_ascii_only_checks(tmp_path):
    from mdatk.workflows.rnamake import BP_RE
    assert BP_RE.match("A222-A251") and not BP_RE.match("A٢٢٢-A251")
    p = Project()
    n = add_node(p.workflow, "simrna", settings={"restraints": "ſlope A/1 A/5 3.0 7.0 1.0", "sequence": "GGGAAACCC",
                                                 "simrna_dir": "/opt/simrna"})
    plan = Plan(p.workflow, str(tmp_path))
    assert any(m.startswith("restraint line not understood: ſlope") for m in messages(plan, n.id, "warning"))
    folder = tmp_path / "a-folder"
    folder.mkdir()
    f = add_node(p.workflow, "input-file", settings={"path": str(folder)})  # a folder named as an existing file
    plan = Plan(p.workflow, str(tmp_path))
    assert f"file not found (yet): {folder}" in messages(plan, f.id, "warning")
