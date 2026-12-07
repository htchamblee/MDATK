"""OpenMM · MD stages (openmm-md): options and defaults against the Amber MD step's, the planner checks, the
generated helper and scripts (run with a stand-in Python, so OpenMM is not needed here), resuming, the cluster
estimate from OpenMM speeds, the plan amber-build -> openmm-md -> MDATK analysis, and the run helper's own parts
that need no OpenMM: Amber masks (against MDAnalysis), DISANG files, Amber's flat-bottom potential, box vectors,
Amber restarts (ASCII and NetCDF).  tests/test_openmm_run.py runs OpenMM itself."""

import math
import os
import shutil
import subprocess
import sys
import warnings

import pytest

from mdatk import clusters
from mdatk import citations as C
from mdatk.config import PlanNode, Project, WorkflowParams
from mdatk.workflows import TOOLS, cluster, tools_by_category
from mdatk.workflows.base import WAITING_STATUS
from mdatk.workflows.plan import Plan, add_node, connect, generate_step
from mdatk.workflows.scripts import openmm_md as H

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import openmm_system as S  # noqa: E402

STAMP = "20261205-0900"
TOOL = TOOLS["openmm-md"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")


@pytest.fixture(autouse=True)
def config_home(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))


def md(name, **kw):
    return dict(dict(name=name, kind="md", nstlim=1000, ntwx=500, ntwr=500), **kw)


def omm_step(stages=None, files=None, data=None, **settings):
    """An openmm-md step (number 3) on hand-picked files; returns (plan, resolved step)."""
    s = dict(platform="CPU", input_velocities=False)
    if stages is not None:
        s["stages"] = stages
    s.update(settings)
    node = PlanNode(id="o", tool="openmm-md", step=3, settings=TOOL.normalise(s),
                    files=files or {"topology": "/data/sys.parm7", "coordinates": "/data/sys.rst7",
                                    "restraints": "/data/helix.dist"})
    plan = Plan(WorkflowParams(project_name="apt1", stamp=STAMP, nodes=[node]), "/tmp/mdatk-openmm-md")
    st = plan.steps["o"]
    if data is not None:  # what an Amber build reports about its topology
        st.ctx.inputs["topology"].data.update(data)
        st.issues = TOOL.check(st.settings, st.ctx)
    return plan, st


def messages(issues, level=None):
    return [i.message for i in issues if level is None or i.level == level]


# ---------------------------------------------------------------------------------------------- registry, defaults
def test_the_step_is_registered_in_the_openmm_category_and_cites_openmm():
    assert TOOL.generates and TOOL.label == "OpenMM · MD stages" and TOOL.category == "OpenMM"
    assert ("OpenMM", [TOOLS["add-hydrogens"], TOOL]) in tools_by_category()
    ids = TOOL.resources(TOOL.defaults())
    assert ids[0] == "openmm" and all(i in C.RESOURCES for i in ids)
    ref = C.REFERENCES["eastman2024openmm"]
    assert ref.doi == "10.1021/acs.jpcb.3c06662" and "2024, 128, 109-116" in ref.text
    assert ref.verified.startswith("crossref:https://api.crossref.org/works/10.1021/acs.jpcb.3c06662")
    # AMOEBA is the second choice of this option (tests/test_openmm_amoeba.py)
    assert TOOL.flat_options()["source"].choice_values == ["amber", "amoeba"]


def test_default_stages_mirror_the_amber_md_step():
    amber = TOOLS["amber-md"].defaults()["stages"]
    ours = TOOL.defaults()["stages"]
    assert [st["name"] for st in ours] == [st["name"] for st in amber] == ["min1", "min2", "heat", "eq", "eq-free",
                                                                          "prod"]
    shared = ("kind", "nstlim", "tempi", "temp0", "gamma_ln", "posres", "posres_wt", "distres",
              "ntwx", "ntwr", "ntpr", "production", "pres0", "shake", "tol", "maxcyc", "segments", "ramp")
    for a, o in zip(amber, ours):
        for key in shared:
            assert a[key] == o[key], (a["name"], key)
    assert TOOL.defaults()["cutoff"] == amber[0]["cut"] == 10.0
    # the time step is left empty: the system's, which for the Amber topology is the Amber MD step's
    d = TOOL.defaults()
    for a, o in zip(amber, ours):
        assert o["dt"] is None and TOOL.stage_dt(d, o) == a["dt"] == 0.002
        # the NPT stages are on Auto: NPT with explicit water, as the Amber MD step's
        assert TOOL.stage_ensemble(d, o) == a["ensemble"], o["name"]
    for template, _label, _values in TOOLS["amber-md"].section("stages").templates:
        if template in ("min1", "min2", "heat", "heat-ramp", "eq", "eq-free", "prod", "prod-free", "min-all"):
            a, o = TOOLS["amber-md"].section("stages").template(template), TOOL.section("stages").template(template)
            assert all(a[k] == o[k] for k in shared), template
            assert o["dt"] is None and TOOL.stage_dt(d, o) == a["dt"], template
            assert TOOL.stage_ensemble(d, o) == a["ensemble"], template
    d = TOOL.defaults()
    assert (d["platform"], d["precision"], d["separate_production"], d["resume"], d["energy_check"]) == \
        ("CUDA", "mixed", True, True, True)


# ---------------------------------------------------------------------------------------------- checks
def test_time_step_rules_follow_amber_md():
    st4 = [md("eq", dt=0.004)]
    assert "stage eq: dt = 0.004 ps needs hydrogen mass repartitioning in the topology (the script stops if the " \
           "topology has none)" in messages(omm_step(st4)[1].issues, "warning")
    assert any("needs hydrogen mass repartitioning" in m for m in messages(omm_step(st4, data={"hmr": False})[1].issues,
                                                                         "error"))
    ok = omm_step(st4, data={"hmr": True})[1]
    assert not [m for m in messages(ok.issues) if "repartitioning" in m]
    assert any("HMR" in m for m in messages(ok.issues, "info"))
    assert "stage eq: dt > 0.001 ps needs the bonds to hydrogen constrained" in messages(
        omm_step([md("eq", shake=False)])[1].issues, "error")
    assert "stage eq: dt above 0.004 ps is unstable" in messages(
        omm_step([md("eq", dt=0.005)], data={"hmr": True})[1].issues, "error")
    # the same messages as amber-md where the rule is the same
    plan = Plan(WorkflowParams(project_name="apt1", stamp=STAMP, nodes=[PlanNode(
        id="a", tool="amber-md", step=3, settings=TOOLS["amber-md"].normalise({"stages": [md("eq", dt=0.005)]}),
        files={"topology": "/x.parm7", "coordinates": "/x.rst7"})]), "/tmp/x")
    assert "stage eq: dt above 0.004 ps is unstable" in messages(plan.steps["a"].issues, "error")


def test_stage_checks():
    _plan, st = omm_step([dict(name="min", kind="min"), md("go", restart="continue")])
    assert "stage go: cannot continue velocities after a minimisation (use Auto or New)" in messages(st.issues, "error")
    _plan, st = omm_step([md("go", restart="continue")])
    assert any("no velocities to continue" in m for m in messages(st.issues, "error"))
    _plan, st = omm_step([md("hot", ensemble="npt")])
    assert any("at constant pressure can collapse the box" in m for m in messages(st.issues, "warning"))
    _plan, st = omm_step([md("eq", distres=True)], files={"topology": "/x.parm7", "coordinates": "/x.rst7"})
    assert any("use helix distance restraints but no DISANG file" in m for m in messages(st.issues, "error"))
    _plan, st = omm_step([md("energy")])
    assert any("taken by the step's own files" in m for m in messages(st.issues, "error"))
    _plan, st = omm_step([md("a", segments=2), md("a-001")])
    assert any("would write the same files (a-001)" in m for m in messages(st.issues, "error"))
    _plan, st = omm_step([md("eq", gamma_ln=0.0)])
    assert "stage eq: the Langevin integrator needs a friction above 0" in messages(st.issues, "error")
    _plan, st = omm_step([md("eq", ensemble="npt", ntp="2", restart="continue")], input_velocities=True,
                         data={"box_shape": "oct"})
    assert any("anisotropic pressure scaling deforms a truncated octahedron" in m for m in messages(st.issues))
    _plan, st = omm_step([md("eq", ntwr=750)])
    assert any("checkpoint interval (ntwr) is not a multiple of ntwx" in m for m in messages(st.issues, "warning"))
    _plan, st = omm_step([md("a"), md("b", production=True), md("c"), md("d", production=True)])
    assert any("runs in the main script between stages of the separate script" in m
               for m in messages(st.issues, "error"))
    _plan, st = omm_step(platform="Reference")
    assert any("Reference platform is meant for tests" in m for m in messages(st.issues, "warning"))
    _plan, st = omm_step(platform="CUDA", gpu="first")
    assert "gpu: give GPU numbers such as 0 or 0,1" in messages(st.issues, "error")


def test_topology_facts_from_the_amber_build():
    _plan, st = omm_step(data={"box": False})
    assert "the topology has no periodic box; these stages need one (PME)" in messages(st.issues, "error")
    # 12-6-4: OpenMM's AmberPrmtopFile applies LENNARD_JONES_CCOEF (tests/test_openmm_run.py checks the energy)
    _plan, st = omm_step(data={"c4": True, "nbfix": True, "mg_pairs": "nanoMg", "four_site_water": True,
                               "water": "opc"})
    info = messages(st.issues, "info")
    assert not messages(st.issues, "error")
    assert any("12-6-4 C4 terms" in m and "CustomNonbondedForce" in m for m in info)
    assert any("NBfix19 / 0BPh pairs and nanoMg Mg²⁺ pair terms" in m for m in info)
    assert any(m.startswith("OPC is a four-site water: OpenMM makes the extra points") for m in info)


def test_checks_with_the_topology_on_disk(tmp_path):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    files = {"topology": top, "coordinates": crd}
    stages = [dict(name="min1", kind="min", posres=True, posres_mask=":1-4&!@H="), md("eq")]
    _plan, st = omm_step(stages, files=files)
    assert not messages(st.issues, "error"), st.issues
    assert "stage min1: restraint mask :1-4&!@H=: 80 atoms" in messages(st.issues, "info")
    _plan, st = omm_step([dict(name="min1", kind="min", posres=True, posres_mask=":XYZ")], files=files)
    assert "stage min1: restraint mask :XYZ selects no atom of the topology" in messages(st.issues, "error")
    _plan, st = omm_step([dict(name="min1", kind="min", posres=True, posres_mask=":1-4 &")], files=files)
    assert any("restraint mask: Amber mask" in m and "ends too early" in m for m in messages(st.issues, "error"))
    # the fixture's box is 27.28 A wide: OpenMM takes cutoffs up to half of it
    _plan, st = omm_step([md("eq")], files=files, cutoff=14.0)
    assert any("longer than OpenMM allows for this box (half its smallest width, 13.64 Å)" in m
               for m in messages(st.issues, "error"))
    _plan, st = omm_step([md("eq", dt=0.004)], files=files)  # the file says: no HMR
    assert any("needs hydrogen mass repartitioning" in m for m in messages(st.issues, "error"))


# ---------------------------------------------------------------------------------------------- generated files
def generated(st):
    return {f.name: f for f in generate_step(st)}


def test_generated_scripts_and_helper_settings():
    stages = [dict(name="min1", kind="min", posres=True), md("heat", tempi=0.0, ramp=True, ramp_steps=500),
              md("eq", ensemble="npt", posres=True, posres_mask=":1-4@P", segments=2),
              md("prod", ensemble="npt", production=True, ntwx=100)]
    plan, st = omm_step(stages, platform="CUDA", gpu="1", device_index="0", restraint_ref="initial")
    files = generated(st)
    main = files[f"apt1_03_openmm-md_{STAMP}.sh"]
    prod = files[f"apt1_03_openmm-prod_{STAMP}.sh"]
    helper = files[f"apt1_03_openmm_{STAMP}.py"]
    assert (main.role, prod.role, helper.role) == ("run", "run-separate", "helper")
    assert "export CUDA_VISIBLE_DEVICES=1" in main.content and 'PYTHON="python3"' in main.content
    assert '"$PYTHON" -c "import openmm" ||' in main.content
    for tag in ("min1", "heat", "eq-001", "eq-002"):
        assert f'"$PYTHON" $HELPER run {tag}\n' in main.content
        assert f"run {tag}\n" not in prod.content
    assert '"$PYTHON" $HELPER run prod\n' in prod.content and "Please cite (OpenMM" in prod.content
    assert f"exit {WAITING_STATUS}" in main.content and "separate_done()" in main.content
    assert main.content.index("$HELPER energy") < main.content.index("$HELPER run min1")
    assert f"drypdb apt1_03_eq-002_{STAMP}.xml apt1_03_dry_{STAMP}.pdb" in main.content
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    runs = {r["tag"]: r for r in cfg["runs"]}
    assert list(runs) == ["min1", "heat", "eq-001", "eq-002", "prod"]
    assert cfg["platform"] == "CUDA" and cfg["device_index"] == "0" and cfg["cutoff"] == 10.0
    assert runs["min1"]["input"] == "/data/sys.rst7" and runs["min1"]["posres_mask"] == "!:WAT,HOH,Na+,Cl-,K+,MG"
    assert runs["heat"]["input"] == f"apt1_03_min1_{STAMP}.xml" and runs["heat"]["velocities"] == "new"
    assert runs["heat"]["ramp"] and runs["heat"]["ramp_steps"] == 500 and not runs["heat"]["constraints"] is False
    assert runs["eq-001"]["velocities"] == "continue" and runs["eq-002"]["velocities"] == "continue"
    assert runs["eq-002"]["input"] == f"apt1_03_eq-001_{STAMP}.xml"
    assert runs["eq-002"]["ref"] == "/data/sys.rst7"  # 'Starting coordinates'
    assert runs["eq-001"]["posres_mask"] == ":1-4@P"
    assert runs["prod"]["dcd"] == f"apt1_03_prod_{STAMP}.dcd" and runs["prod"]["pdb"] == f"apt1_03_final_{STAMP}.pdb"
    assert runs["min1"]["dcd"] == "" and runs["min1"]["constraints"] is False
    assert "SETTINGS = {" in helper.content and "def mask_select" in helper.content
    # ports and the files on them
    outs = st.outputs
    assert outs["trajectory"].kind == "dcd" and outs["trajectory"].paths == [f"03_openmm-md/apt1_03_prod_{STAMP}.dcd"]
    assert outs["restart"].data == {"velocities": True, "box": True, "temp0": 300.0}
    assert [p.name for p in TOOL.output_ports(st.settings)] == list(outs)


def test_a_main_script_that_only_waits_needs_no_openmm():
    _plan, st = omm_step([md("prod", production=True)], dry_pdb=False)
    files = generated(st)
    main = files[f"apt1_03_openmm-md_{STAMP}.sh"].content
    prod = files[f"apt1_03_openmm-prod_{STAMP}.sh"].content
    assert "import openmm" not in main and "$HELPER" not in main and "separate_done" in main
    assert '"$PYTHON" -c "import openmm" ||' in prod and prod.index("$HELPER energy") < prod.index("$HELPER run prod")
    assert "(the OpenMM import check)" not in main + prod


def test_the_previous_reference_follows_the_runs():
    _plan, st = omm_step([dict(name="min1", kind="min", posres=True), md("eq", posres=True)])
    runs = TOOL.helper_settings(st.settings, st.ctx)["runs"]
    assert runs[0]["ref"] == "/data/sys.rst7" and runs[1]["ref"] == f"apt1_03_min1_{STAMP}.xml"


def test_the_generated_helper_runs_without_openmm_for_masks(tmp_path):
    """The helper is a standalone script: its mask command needs neither MDATK nor OpenMM."""
    top, crd = S.fixture("rna_tip3p", tmp_path)
    _plan, st = omm_step([md("eq")], files={"topology": top, "coordinates": crd})
    helper = generated(st)[f"apt1_03_openmm_{STAMP}.py"]
    path = tmp_path / "helper.py"
    path.write_text(helper.content)
    out = subprocess.run([sys.executable, "-I", str(path), "mask", ":1-4&!@H="], capture_output=True, text=True,
                         timeout=60, cwd=str(tmp_path))
    assert out.returncode == 0 and out.stdout.startswith(":1-4&!@H=: 80 atoms"), out.stderr
    bad = subprocess.run([sys.executable, "-I", str(path), "mask", ":1-4 <:3.0"], capture_output=True, text=True,
                         timeout=60, cwd=str(tmp_path))
    assert bad.returncode == 1 and "distance" in bad.stderr


def test_the_energy_check_and_sander():
    _plan, st = omm_step([md("eq")])
    files = generated(st)
    main = files[f"apt1_03_openmm-md_{STAMP}.sh"].content
    mdin = files[f"apt1_03_energy_{STAMP}.mdin"].content
    assert "ntb=1, cut=10.0, igb=0," in mdin and "vdwmeth=0," in mdin and "ntc=1, ntf=1," in mdin
    assert 'if command -v "$SANDER" > /dev/null 2>&1; then' in main
    assert "MDATK-OpenMM energy check: OpenMM only" in main
    # sander is checked beforehand only when it is a must
    assert [p for p, _ in TOOL.programs(st.settings)] == ["python3"]
    _plan, st = omm_step([md("eq")], require_sander=True, sander="/opt/amber/bin/sander")
    assert [p for p, _ in TOOL.programs(st.settings)] == ["python3", "/opt/amber/bin/sander"]
    assert "required" in generated(st)[f"apt1_03_openmm-md_{STAMP}.sh"].content
    _plan, st = omm_step([md("eq")], energy_check=False)
    assert "$HELPER energy" not in generated(st)[f"apt1_03_openmm-md_{STAMP}.sh"].content


def test_compare_with_sander_terms(tmp_path):
    mdout = tmp_path / "e.mdout"
    mdout.write_text("\n".join([
        "   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER",
        "      1      -7.7225E+03     1.2E+01     5.0E+01     O        100",
        "",
        " BOND    =      276.8689  ANGLE   =      113.0837  DIHED      =       84.6689",
        " VDWAALS =     1300.2625  EEL     =    -9200.3363  HBOND      =        0.0000",
        " 1-4 VDW =       50.0000  1-4 EEL =     -347.0000  RESTRAINT  =        0.0000", ""]))
    terms = {"BOND": 276.87, "ANGLE": 113.08, "DIHED": 84.67, "VDW": 1350.30, "ELECT": -9547.0}
    rows = H.compare(H.sander_terms(str(mdout)), terms)
    assert [r[0] for r in rows] == ["BOND", "ANGLE", "DIHED", "VDW", "ELECT"] and all(r[5] for r in rows)
    terms["VDW"] += 5.0  # an NBfix pair lost
    assert [r[0] for r in H.compare(H.sander_terms(str(mdout)), terms) if not r[5]] == ["VDW"]


def fake_python(tmp_path):
    """A stand-in for the Python with OpenMM: 'run TAG' writes the run's log (with the helper's closing line),
    restart and state; 'energy' and 'drypdb' write what they would."""
    b = tmp_path / "bin"
    b.mkdir(exist_ok=True)
    py = b / "omm-python"
    py.write_text("""#!/bin/bash
[ "$1" = -c ] && exit 0
helper="$1"; cmd="$2"
echo "$cmd $3" >> "$FAKE_LOG"
case "$cmd" in
  run)
    base="${helper/_openmm_/_${3}_}"; base="${base%.py}"
    if [ -n "$FAKE_FAIL" ] && [ "$FAKE_FAIL" = "$3" ]; then echo "MDATK-OpenMM run $3" > "$base.out"; exit 1; fi
    echo restart > "$base.rst7"; echo state > "$base.xml"
    printf 'MDATK-OpenMM run %s\\nMDATK-OpenMM: run finished\\n' "$3" > "$base.out" ;;
  energy) echo "MDATK-OpenMM energy total: -1.0" ;;
  drypdb) echo "END" > "$4" ;;
esac
""")
    py.chmod(0o755)
    return str(py)


def written(tmp_path, stages, **settings):
    (tmp_path / "in").mkdir(exist_ok=True)
    top, crd = S.fixture("rna_tip3p", tmp_path / "in")
    s = dict(platform="CPU", stages=stages, python=fake_python(tmp_path))
    s.update(settings)
    node = PlanNode(id="o", tool="openmm-md", step=3, settings=TOOL.normalise(s),
                    files={"topology": top, "coordinates": crd})
    plan = Plan(WorkflowParams(project_name="apt1", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    assert plan.steps["o"].ok, plan.steps["o"].issues
    plan.write()
    folder = tmp_path / "plan" / "03_openmm-md"
    return folder / f"apt1_03_openmm-md_{STAMP}.sh", folder / f"apt1_03_openmm-prod_{STAMP}.sh", folder


def bash(script, **env):
    return subprocess.run(["bash", str(script)], capture_output=True, text=True, timeout=60,
                          env=dict(os.environ, **env))


@needs_bash
def test_scripts_resume_and_wait_for_the_separate_script(tmp_path):
    log = tmp_path / "calls.log"
    stages = [dict(name="min1", kind="min"), md("heat"), md("eq", segments=2), md("prod", production=True)]
    main, prod, folder = written(tmp_path, stages)
    env = {"FAKE_LOG": str(log)}
    first = bash(main, **env)
    assert first.returncode == WAITING_STATUS, first.stderr
    assert log.read_text().split("\n")[:-1] == ["energy ", "run min1", "run heat", "run eq-001", "run eq-002",
                                                "drypdb " + f"apt1_03_eq-002_{STAMP}.xml"]
    energy_log = (folder / f"apt1_03_energy_{STAMP}.log").read_text()
    if shutil.which("sander") is None:
        assert energy_log.endswith("MDATK-OpenMM energy check: OpenMM only (sander not found: no comparison)\n")
    # run again: the energy check (done) and the finished runs are skipped
    log.write_text("")
    again = bash(main, **env)
    assert again.returncode == WAITING_STATUS and "energy check: done before - skipping" in again.stdout
    assert log.read_text() == f"drypdb apt1_03_eq-002_{STAMP}.xml\n"
    log.write_text("")
    assert bash(prod, **env).returncode == 0 and log.read_text() == "run prod\n"
    log.write_text("")
    done = bash(main, **env)
    assert done.returncode == 0 and "the production stages have finished" in done.stdout
    assert "run" not in log.read_text()
    # an interrupted run (its log without the closing line) runs again, the finished ones are skipped
    (folder / f"apt1_03_prod_{STAMP}.out").write_text("MDATK-OpenMM run prod\n")
    log.write_text("")
    assert bash(prod, **env).returncode == 0 and log.read_text() == "run prod\n"
    # a run that fails stops the script
    for name in os.listdir(folder):
        if name.endswith(".out"):
            os.remove(folder / name)
    log.write_text("")
    failed = bash(main, FAKE_FAIL="heat", **env)
    assert failed.returncode == 1 and "run eq-001" not in log.read_text()


@needs_bash
def test_without_resume_every_run_runs_again(tmp_path):
    log = tmp_path / "calls.log"
    main, _prod, _folder = written(tmp_path, [dict(name="min1", kind="min"), md("eq")], resume=False,
                                   separate_production=False, energy_check=False, dry_pdb=False)
    assert "if finished" not in main.read_text()
    for _ in range(2):
        assert bash(main, FAKE_LOG=str(log)).returncode == 0
    assert log.read_text().split("\n")[:-1] == ["run min1", "run eq"] * 2


def test_finish_marks_and_the_runs_of_the_separate_script():
    _plan, st = omm_step([dict(name="min1", kind="min"), md("prod", production=True, segments=2)])
    marks = TOOL.finish_marks(st.settings, st.ctx)
    assert [os.path.basename(p) for p, _ in marks] == [f"apt1_03_{t}_{STAMP}.out" for t in ("min1", "prod-001",
                                                                                            "prod-002")]
    assert all(pat == r"MDATK\-OpenMM:\ run\ finished" for _p, pat in marks)
    assert TOOL.cluster_outputs(st.settings, st.ctx) == [f"apt1_03_prod-00{k}_{STAMP}.out" for k in (1, 2)]


# ---------------------------------------------------------------------------------------------- cluster profiles
def openmm_log(path, platform="CUDA", device="NVIDIA A100-SXM4-40GB", atoms=50000, dt=0.004, s_per_ns=120.0,
               finished=True):
    lines = ["MDATK-OpenMM MDATK 0.1.3 run prod-001: Production", "MDATK-OpenMM openmm: 8.2",
             f"MDATK-OpenMM atoms: {atoms}", f"MDATK-OpenMM platform: {platform}", f"MDATK-OpenMM device: {device}",
             "MDATK-OpenMM precision: mixed", f"MDATK-OpenMM dt_ps: {dt:g}", "MDATK-OpenMM steps: 500000",
             f"MDATK-OpenMM speed: {86400 / s_per_ns:.3f} ns/day = {s_per_ns:.2f} s/ns (500000 steps in 240.0 s)"]
    if finished:
        lines.append("MDATK-OpenMM: run finished")
    path.write_text("\n".join(lines) + "\n")
    return path


def test_cluster_profiles_learn_openmm_speeds_apart_from_pmemd(tmp_path):
    from test_cluster_profiles import pmemd_out
    runs = tmp_path / "runs"
    runs.mkdir()
    openmm_log(runs / "prod-001.out", s_per_ns=120.0)
    openmm_log(runs / "prod-002.out", finished=False)  # not finished
    openmm_log(runs / "cpu.out", platform="CPU", device="Intel Xeon")  # no GPU
    pmemd_out(runs / "pmemd.out", s_per_ns=160.0)
    b = clusters.parse_out(str(runs / "prod-001.out"))
    assert (b.gpu, b.atoms, b.dt, b.s_per_ns, b.engine) == ("NVIDIA A100-SXM4-40GB", 50000, 0.004, 120.0, "openmm")
    p = clusters.ClusterProfile(name="Grace", gpu="A100")
    learnt = clusters.learn(p, [str(runs)])
    assert sorted((x.engine, x.s_per_ns) for x in learnt) == [("openmm", 120.0), ("pmemd", 160.0)]
    assert clusters.speed(p, 50000, 0.004)[0] == pytest.approx(160.0)
    assert clusters.speed(p, 50000, 0.004, "openmm")[0] == pytest.approx(120.0)
    assert clusters.speed(p, 100000, 0.002, "openmm")[0] == pytest.approx(480.0)
    # kept in the profiles file with their engine; a file written before has pmemd.cuda speeds only
    clusters.save_profiles([p])
    again = clusters.find("Grace")
    assert sorted(x.engine for x in again.benchmarks) == ["openmm", "pmemd"]
    text = clusters.profiles_path()
    with open(text, encoding="utf-8") as fh:
        content = fh.read()
    with open(text, "w", encoding="utf-8") as fh:
        fh.write(content.replace('engine = "openmm"', "").replace('engine = "pmemd"', ""))
    assert [x.engine for x in clusters.find("Grace").benchmarks] == ["pmemd", "pmemd"]


def test_the_cluster_job_estimate_uses_openmm_speeds(tmp_path):
    from test_cluster_profiles import grace, parm7
    profile = grace(benchmarks=[clusters.Benchmark("NVIDIA A100-SXM4-40GB", 50000, 0.004, 160.0, "", "/a.out")])
    clusters.save_profiles([profile])
    (tmp_path / "in").mkdir()
    top = parm7(tmp_path / "in" / "sys.parm7", 50000)
    (tmp_path / "in" / "sys.rst7").write_text("x\n")
    stages = [dict(name="min1", kind="min"), md("eq", nstlim=1500000, dt=0.004, ntwx=12500, ntwr=12500),
              md("prod", nstlim=5000000, dt=0.004, segments=10, ntwx=12500, ntwr=50000, production=True)]

    def plan_for(**kw):
        node = PlanNode(id="o", tool="openmm-md", step=4, settings=TOOL.normalise(dict(
            stages=stages, cluster="Grace", **kw)), files={"topology": str(top),
                                                           "coordinates": str(tmp_path / "in" / "sys.rst7")})
        plan = Plan(WorkflowParams(project_name="dlval", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
        return plan, [i.message for i in plan.steps["o"].issues if "cluster" in i.keys]

    _plan, notes = plan_for()
    assert any("no earlier OpenMM run on the profile's GPU (A100)" in m for m in notes), notes
    profile.benchmarks.append(clusters.Benchmark("NVIDIA A100-SXM4-40GB", 50000, 0.004, 120.0, "", "/b.out",
                                                 "openmm"))
    clusters.save_profiles([profile])
    plan, notes = plan_for()
    assert any(m.startswith("wall time") and "206 ns at 120.0 s/ns (OpenMM on NVIDIA A100-SXM4-40GB" in m
               for m in notes), notes
    job = next(f for f in generate_step(plan.steps["o"]) if f.role == "job")
    assert "#SBATCH --time=" in job.content and f"bash apt1_04_openmm-prod_{STAMP}.sh" not in job.content
    assert f"bash dlval_04_openmm-prod_{STAMP}.sh || exit $?" in job.content
    assert TOOL.cluster_work(TOOL.normalise(dict(stages=stages, platform="CPU")), False) is None
    assert TOOL.cluster_work(TOOL.normalise(dict(stages=stages)), True) == ([(200.0, 0.004)], 0, "openmm")
    assert cluster.job_plan(plan.steps["o"].settings, plan.steps["o"].ctx, TOOL).estimate.jobs == 1


def test_run_resources():
    res = TOOL.run_resources
    assert res(TOOL.normalise({})) == (1, 1, ())
    assert res(TOOL.normalise({"gpu": "2"})) == (1, 1, ("2",))
    assert res(TOOL.normalise({"device_index": "0,1"})) == (1, 2, ())
    assert res(TOOL.normalise({"platform": "CPU", "threads": 6})) == (6, 0, ())
    assert res(TOOL.normalise({"platform": "Reference"})) == (1, 0, ())


# ---------------------------------------------------------------------------------------------- plans
def test_plan_amber_build_to_openmm_to_analysis_and_on():
    p = Project()
    b = add_node(p.workflow, "amber-build", settings={"hmr": True})
    b.files["structure"] = "/x.pdb"
    r = add_node(p.workflow, "amber-restraints", settings={"sequence": "GGGC GCCC", "dotbracket": "(((( ))))"})
    o = add_node(p.workflow, "openmm-md", settings={"stages": [dict(name="min1", kind="min", posres=True),
                                                               md("heat", distres=True, dt=0.004),
                                                               md("prod", production=True, dt=0.004)]})
    a = add_node(p.workflow, "mdatk")
    v = add_node(p.workflow, "vmd")
    amber = add_node(p.workflow, "amber-md", settings={"stages": [md("more")]})
    again = add_node(p.workflow, "openmm-md", settings={"stages": [md("more", ramp=False)]})
    for src, port, dst, dport in ((b, "topology", r, "topology"), (b, "topology", o, "topology"),
                                  (b, "coordinates", o, "coordinates"), (r, "restraints", o, "restraints"),
                                  (o, "topology", a, "topology"), (o, "trajectory", a, "trajectory"),
                                  (o, "topology", v, "topology"), (o, "trajectory", v, "trajectory"),
                                  (o, "topology", amber, "topology"), (o, "restart", amber, "coordinates"),
                                  (o, "topology", again, "topology"), (o, "restart", again, "coordinates")):
        connect(p.workflow, src.id, port, dst.id, dport)
    plan = Plan(p.workflow, "/tmp/mdatk-openmm-plan")
    for node in (b, r, o, a, v, amber, again):
        st = plan.steps[node.id]
        assert not messages(st.issues, "error"), (st.label, st.issues)
    om = plan.steps[o.id]
    assert om.ctx.data("topology")["hmr"] and om.ctx.data("restraints") is not None
    assert plan.steps[a.id].ctx.value("trajectory").kind == "dcd"
    # the restart carries velocities and its temperature: the next MD steps continue it
    assert plan.steps[amber.id].ctx.data("coordinates") == {"velocities": True, "box": True, "temp0": 300.0}
    assert TOOLS["amber-md"]._restart_modes(plan.steps[amber.id].settings, plan.steps[amber.id].ctx) == [(1, 5)]
    assert TOOL._restart_modes(plan.steps[again.id].settings, plan.steps[again.id].ctx) == ["continue"]
    vmd = [f for f in generate_step(plan.steps[v.id]) if f.name.endswith(".tcl")][0].content
    assert "dcd" in vmd


def test_a_project_file_round_trip_keeps_the_stages(tmp_path, capsys):
    from mdatk.cli import main
    p = Project()
    o = add_node(p.workflow, "openmm-md", settings={"stages": [md("eq", separate=True, export=False)]})
    o.files.update({"topology": "/x.parm7", "coordinates": "/x.rst7"})
    st = TOOL.normalise(o.settings)
    assert st["stages"][0]["separate"] == "yes" and st["stages"][0]["export"] == "no"
    path = tmp_path / "p.mdatk.toml"
    p.save(str(path))
    assert main(["workflow", "check", "--project", str(path)]) in (0, 1)
    out = capsys.readouterr().out
    assert "OpenMM · MD stages" in out


# ---------------------------------------------------------------------------------------------- the helper's own parts
@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    from mdatk.demo import build_demo
    folder = tmp_path_factory.mktemp("demo")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        paths = build_demo(str(folder), n_frames=2)
    return paths["topology"] if "topology" in paths else str(folder / "demo.parm7")


@pytest.mark.parametrize("mask, mda", [
    (":1-20", "resid 1:20"),
    ("@P,C4'", "name P C4'"),
    ("!:WAT,Na+,Cl-", "not resname WAT Na+ Cl-"),
    (":1-12&@P", "resid 1:12 and name P"),
    (":1-3|:20-22", "resid 1:3 or resid 20:22"),
    ("@H=", "name H*"),
    (":1-24@H=", "resid 1:24 and name H*"),
    ("!(:WAT|@H=)", "not (resname WAT or name H*)"),
    ("@%OS", "type OS"),
    ("@%O=", "type O*"),
    (":MG", "resname MG"),
    (":G=", "resname G*"),
    ("@/P", "element P"),
    ("@1-30", "index 0:29"),
    (":*", "all"),
    ("!@H=&:1-24", "not name H* and resid 1:24"),
])
def test_amber_masks_select_what_mdanalysis_selects(demo, mask, mda):
    import MDAnalysis as mdaa
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = mdaa.Universe(demo, topology_format="PARM7")
    if mda.startswith("element"):  # the demo's parm7 has atomic numbers, which MDAnalysis does not read
        mda = "name P"
    top = H.MaskTopology.from_parm7(demo)
    want = list(u.select_atoms(mda).indices)
    got = H.mask_select(mask, top)
    assert got == want and got, mask


def test_amber_masks_on_the_rna_fixture(tmp_path):
    top, _crd = S.fixture("rna_tip3p", tmp_path)
    t = H.MaskTopology.from_parm7(top)
    assert len(H.mask_select(":1-4", t)) == 128 and len(H.mask_select(":WAT", t)) == 3 * 556
    assert H.mask_select(":Na+", t) == H.mask_select("@Na+", t) and len(H.mask_select(":Na+", t)) == 2
    assert H.mask_select("!:WAT,Na+,Cl-", t) == H.mask_select(":1-4", t)
    assert len(H.mask_select(":1-4&!@H=", t)) == 80 and len(H.mask_select(":1-4@/H", t)) == 48
    assert len(H.mask_select("@%OW", t)) == 556 and H.mask_select("@%OS", t)
    assert H.mask_select(":1@N1", t) == [H.mask_select(":1", t)[0] + t.names[:32].index("N1")]
    for bad in ("", "1-4", ":1-4 :5", ":1-4 & ", "(:1", ":4-1", "@P:1", ":1-4<:5.0", "::A"):
        with pytest.raises(H.RunError):
            H.mask_select(bad, t)
    assert H.mask_problem(":1-4&!@H=") == "" and "ends too early" in H.mask_problem(":1&")


# Amber manual (Amber 2024 reference manual, "NMR refinement": the flat-bottomed well): with r the distance,
#   r < r1:        E = rk2 (r1 - r2)^2 - 2 rk2 (r1 - r2)(r1 - r)      (linear, the slope of the parabola at r1)
#   r1 <= r < r2:  E = rk2 (r - r2)^2
#   r2 <= r <= r3: E = 0
#   r3 < r <= r4:  E = rk3 (r - r3)^2
#   r > r4:        E = rk3 (r4 - r3)^2 - 2 rk3 (r4 - r3)(r4 - r)      (linear)
def amber_manual(r, r1, r2, r3, r4, rk2, rk3):
    if r < r1:
        return rk2 * (r1 - r2) ** 2 - 2 * rk2 * (r1 - r2) * (r1 - r)
    if r < r2:
        return rk2 * (r - r2) ** 2
    if r <= r3:
        return 0.0
    if r <= r4:
        return rk3 * (r - r3) ** 2
    return rk3 * (r4 - r3) ** 2 - 2 * rk3 * (r4 - r3) * (r4 - r)


def test_flat_bottom_potential_is_amber_s():
    window = (2.3, 2.7, 3.2, 3.7, 10.0, 10.0)
    for k in range(0, 601):
        r = 1.0 + k * 0.005
        assert H.flat_bottom(r, *window) == pytest.approx(amber_manual(r, *window), abs=1e-12)
    # continuous and with continuous slopes at r1 and r4
    for x in (2.3, 3.7):
        e1, e2 = H.flat_bottom(x - 1e-7, *window), H.flat_bottom(x + 1e-7, *window)
        assert e1 == pytest.approx(e2, abs=1e-5)
    assert H.flat_bottom(1.3, *window) == pytest.approx(10 * 0.16 + 2 * 10 * 0.4 * 1.0)


def test_disang_files(tmp_path):
    path = tmp_path / "helix.dist"
    path.write_text("# 1 N1 -- 8 N3\n&rst\n iat=12,250,\n r1=2.3, r2=2.7, r3=3.2, r4=3.7, rk2=10.0, rk3=10.0,\n&end\n"
                    "# 1 N2 -- 8 O2\n&rst\n iat=15,252,\n r1=2.0,\n&end\n"
                    " &rst iat=3,4, r1=1.0, r2=1.5d0, r3=2.0, r4=2.5, rk2=5., rk3=6., /\n")
    rs = H.read_disang(str(path))
    assert [r["iat"] for r in rs] == [(11, 249), (14, 251), (2, 3)]
    assert (rs[1]["r1"], rs[1]["r2"], rs[1]["rk3"]) == (2.0, 2.7, 10.0)  # the rest carried over, as in Amber
    assert (rs[2]["r2"], rs[2]["rk3"]) == (1.5, 6.0)
    from mdatk.workflows.amber import restraint_window
    from mdatk.workflows.scripts import helix_dist
    window = restraint_window(TOOLS["amber-restraints"].defaults())
    text = helix_dist.restraint_text(["N1", "O6", "N3", "N4"], ["G", "C"], [1, 3], [(1, 2, "GC")],
                                     {"GC": [("N1", "N3"), ("O6", "N4")]}, window)
    (tmp_path / "mdatk.dist").write_text(text)
    rs = H.read_disang(str(tmp_path / "mdatk.dist"))  # what the Amber restraint step writes
    assert [r["iat"] for r in rs] == [(0, 2), (1, 3)] and rs[0]["r4"] == 3.7
    for bad in ("&rst iat=1,2,3,4, r1=0, r2=0, r3=1, r4=2, rk2=1, rk3=1, /",
                "&rst iat=-1,2, r1=0, r2=0, r3=1, r4=2, rk2=1, rk3=1, igr1=1,2, /",
                "&rst iat=1,2, r1=0, r2=0, r3=1, rk2=1, rk3=1, /",
                "&rst iat=1,2, r1=3, r2=0, r3=1, r4=2, rk2=1, rk3=1, /"):
        path.write_text(bad + "\n")
        with pytest.raises(H.RunError):
            H.read_disang(str(path))


def test_box_vectors_and_the_cutoff_limit():
    assert H.largest_cutoff(30, 30, 30, 90, 90, 90) == pytest.approx(15.0)
    oct_ = H.box_vectors(60.0, 60.0, 60.0, 109.4712206, 109.4712206, 109.4712206)
    assert H.largest_cutoff(60.0, 60.0, 60.0, 109.4712206, 109.4712206, 109.4712206) == pytest.approx(
        60.0 * math.sqrt(2.0 / 3.0) / 2, rel=1e-6)
    back = H.lengths_angles(oct_)
    assert back[:3] == pytest.approx((60.0, 60.0, 60.0)) and back[3:] == pytest.approx((109.4712206,) * 3)


def flat(points):
    return [c for p in points for c in p]


def test_amber_restarts_ascii_and_netcdf(tmp_path):
    xyz = [(1.0, 2.0, 3.0), (-4.25, 5.5, 60.125)]
    vel = [(0.5, -1.0, 2.0), (0.0, 0.1, -0.2)]
    box = (30.0, 31.0, 32.0, 90.0, 90.0, 90.0)
    path = str(tmp_path / "a.rst7")
    H.write_rst7(path, xyz, vel, box, 12.5)
    got_xyz, got_vel, got_box = H.read_coordinates(path, 2)
    assert flat(got_xyz) == pytest.approx(flat(xyz)) and got_box == pytest.approx(box)
    assert [c for v in got_vel for c in v] == pytest.approx([c for v in vel for c in v], abs=2e-6)
    with pytest.raises(H.RunError):
        H.read_coordinates(path, 3)
    # an Amber NetCDF restart (pmemd's default), written as the Amber NetCDF conventions say
    from scipy.io import netcdf_file
    nc = str(tmp_path / "b.ncrst")
    f = netcdf_file(nc, "w", version=2)
    f.Conventions, f.ConventionVersion = "AMBERRESTART", "1.0"
    f.createDimension("spatial", 3)
    f.createDimension("atom", 2)
    f.createDimension("cell_spatial", 3)
    f.createDimension("cell_angular", 3)
    f.createDimension("label", 5)
    sp = f.createVariable("spatial", "c", ("spatial",))
    sp[:] = list("xyz")
    c = f.createVariable("coordinates", "d", ("atom", "spatial"))
    c[:] = xyz
    v = f.createVariable("velocities", "d", ("atom", "spatial"))
    v.scale_factor = 20.455
    v[:] = [[x / 20.455 for x in p] for p in vel]
    cl = f.createVariable("cell_lengths", "d", ("cell_spatial",))
    cl[:] = box[:3]
    ca = f.createVariable("cell_angles", "d", ("cell_angular",))
    ca[:] = box[3:]
    f.close()
    assert H.is_netcdf(nc)
    got_xyz, got_vel, got_box = H.read_coordinates(nc, 2)
    assert flat(got_xyz) == pytest.approx(flat(xyz)) and got_box == pytest.approx(box)
    assert [c for v_ in got_vel for c in v_] == pytest.approx([c for v_ in vel for c in v_])


def test_tempi_counts_only_for_new_velocities_or_a_ramp():
    """tempi is enabled (in the wizard) for new velocities, Auto, or a ramp; not for continued velocities. The
    default heat stage takes new velocities, the equilibration and production stages continue them (both MD steps)."""
    from mdatk.workflows.schema import ANY, requirements_met
    assert requirements_met({ANY: ({"a": 1}, {"b": True})}, {"a": 2, "b": True})
    assert not requirements_met({"k": "md", ANY: ({"a": 1}, {"b": True})}, {"k": "md", "a": 2, "b": False})
    for tool in (TOOL, TOOLS["amber-md"]):
        opt = next(o for o in tool.section("stages").options if o.key == "tempi")
        base = {"kind": "md", "ramp": False}
        assert [opt.is_enabled(dict(base, restart=r)) for r in ("auto", "new", "continue")] == [True, True, False]
        assert opt.is_enabled(dict(base, restart="continue", ramp=True))
        assert not opt.is_enabled({"kind": "min", "restart": "new", "ramp": False})
        stages = {st["name"]: st["restart"] for st in tool.defaults()["stages"] if st["kind"] == "md"}
        assert stages == {"heat": "new", "eq": "continue", "eq-free": "continue", "prod": "continue"}, tool.name
        for tid, _label, values in tool.section("stages").templates:
            if values.get("kind") == "md":
                assert values["restart"] == ("new" if tid.startswith("heat") else "continue"), (tool.name, tid)


def test_the_npt_stages_follow_the_solvent():
    """Equilibration and production stages are on Ensemble: Auto: NPT with explicit water, NVT with implicit solvent
    (no box): the default stages plan without the 'constant pressure needs a periodic box' error either way. A stage
    set to NPT by hand under implicit solvent is still refused."""
    stages = TOOL.defaults()["stages"]
    assert {st["name"]: st["ensemble"] for st in stages if st["kind"] == "md"} == {
        "heat": "nvt", "eq": "auto", "eq-free": "auto", "prod": "auto"}
    explicit, implicit = TOOL.normalise({}), TOOL.normalise({"solvent": "implicit"})
    assert [TOOL.stage_ensemble(explicit, st) for st in stages if st["kind"] == "md"] == ["nvt", "npt", "npt", "npt"]
    assert [TOOL.stage_ensemble(implicit, st) for st in stages if st["kind"] == "md"] == ["nvt"] * 4
    pres = next(o for o in TOOL.section("stages").options if o.key == "pres0")
    assert pres.is_enabled({"kind": "md", "ensemble": "auto"}) and not pres.is_enabled({"kind": "md", "ensemble": "nvt"})
    for extra in ({"source": "amber"}, {"source": "amoeba"}):
        node = PlanNode(id="o", tool="openmm-md", step=1, settings=TOOL.normalise(dict(extra, solvent="implicit")),
                        files={"structure": "/d/s.pdb"} if extra["source"] == "amoeba" else
                        {"topology": "/d/x.parm7", "coordinates": "/d/x.rst7"})
        plan = Plan(WorkflowParams(project_name="p", stamp=STAMP, nodes=[node]), "/tmp/mdatk-ens")
        errors = [i.message for i in plan.steps["o"].issues if i.level == "error"]
        assert not [m for m in errors if "constant pressure" in m], (extra, errors)
        st = TOOL.normalise(dict(extra, solvent="implicit", stages=[dict(stages[3], ensemble="npt")]))
        node = PlanNode(id="o", tool="openmm-md", step=1, settings=st, files=node.files)
        plan = Plan(WorkflowParams(project_name="p", stamp=STAMP, nodes=[node]), "/tmp/mdatk-ens")
        assert any("constant pressure needs a periodic box" in i.message for i in plan.steps["o"].issues
                   if i.level == "error"), extra


def test_cuda_errors_of_the_machine_are_explained(monkeypatch, capsys):
    """An OpenMM error that comes from the machine (here the one a conda CUDA newer than the driver gives) stops the
    helper with what it means and the fix, not a traceback; other errors keep theirs."""
    from mdatk.workflows.scripts import openmm_md as H
    OpenMMException = type("OpenMMException", (Exception,), {})

    def fails(message):
        def setup(cfg):
            raise OpenMMException(message)
        monkeypatch.setattr(H, "setup_command", setup)

    fails("Error loading CUDA module: CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)")
    assert H.main(["setup"], {"source": "amoeba"}) == 1
    err = capsys.readouterr().err
    assert "ERROR: OpenMM: Error loading CUDA module: CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)" in err
    assert "newer than the NVIDIA driver supports" in err and "cuda-version=X.Y" in err and "OpenCL" in err
    assert "Traceback" not in err
    for message, words in (("Error initializing CUDA: CUDA_ERROR_NO_DEVICE (100)", "no usable GPU is visible"),
                           ("Error creating array: CUDA_ERROR_OUT_OF_MEMORY (2)", "ran out of memory"),
                           ("CUDA_ERROR_INSUFFICIENT_DRIVER (35)", "driver is older"),
                           ("Something else in CUDA", "openmm.testInstallation")):
        fails(message)
        assert H.main(["setup"], {"source": "amoeba"}) == 1 and words in capsys.readouterr().err, message
    fails("a template problem")  # an OpenMM error that is not the machine's: its traceback stays
    with pytest.raises(OpenMMException):
        H.main(["setup"], {"source": "amoeba"})
    monkeypatch.setattr(H, "setup_command", lambda cfg: (_ for _ in ()).throw(ZeroDivisionError("x")))
    with pytest.raises(ZeroDivisionError):
        H.main(["setup"], {"source": "amoeba"})
