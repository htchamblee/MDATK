"""Cluster jobs of the NAMD MDFF step: the job runs the step's one script (finished runs are skipped), loads the
cluster profile's NAMD and Amber module lines, and gets a wall time from the speeds of earlier NAMD runs on the
profile's GPU, learnt from NAMD's logs (engine 'namd', apart from pmemd.cuda and OpenMM).  The NAMD logs here are
synthetic, in the format of NAMD 3.0 (not checked against a real run on this machine)."""

import os
import pathlib
import shutil

import pytest

from mdatk import clusters
from mdatk.config import PlanNode, WorkflowParams
from mdatk.workflows import TOOLS, cluster
from mdatk.workflows.plan import Plan

from test_namd_mdff_tool import NAMD_SAME, STAMP, _bin, _run, _system, _write

TOOL = TOOLS["namd-mdff"]


@pytest.fixture(autouse=True)
def config_home(tmp_path, monkeypatch):
    home = tmp_path / "config"
    home.mkdir()
    monkeypatch.setenv("XDG_CONFIG_HOME", str(home))


def namd_log(path, gpu="NVIDIA A100-SXM4-40GB", atoms=52000, timestep=4, steps=250000, days_per_ns=0.0125,
             minimize=False, finished=True, bench=True):
    """A NAMD 3.0 log as a MD (or minimisation) run of the step writes it."""
    lines = ["Charm++: standalone mode (not using charmrun)",
             "Info: NAMD 3.0.1 for Linux-x86_64-multicore-CUDA",
             f"Pe 0 physical rank 0 binding to CUDA device 0 on gpu123: '{gpu}'  Mem: 40326MB  Rev: 8.0  PCI: 0:7:0"
             if gpu else "Info: Running on 8 processors, 1 nodes, 1 physical nodes.",
             f"Info: TIMESTEP               {timestep}",
             f"Info: {atoms} ATOMS",
             f"TCL: {'Minimizing' if minimize else 'Running'} for {steps} steps"]
    if bench:
        lines.append(f"Info: Benchmark time: 8 CPUs 0.00415 s/step {days_per_ns} days/ns 2048.5 MB memory")
    if finished:
        lines.append("WallClock: 1190.2  CPUTime: 1180.0  Memory: 2048.5 MB")
    path.write_text("\n".join(lines) + "\n")
    return path


# ---------------------------------------------------------------------------------------------- speeds
def test_the_speed_of_a_namd_run_is_read_from_its_log(tmp_path):
    b = clusters.parse_out(str(namd_log(tmp_path / "fit.log")))
    assert (b.engine, b.gpu, b.atoms, b.dt) == ("namd", "NVIDIA A100-SXM4-40GB", 52000, 0.004)
    assert b.s_per_ns == pytest.approx(0.0125 * 86400)
    # without a Benchmark line: the wall clock over the ns run (250,000 steps of 4 fs = 1 ns)
    b = clusters.parse_out(str(namd_log(tmp_path / "nobench.log", bench=False)))
    assert b.s_per_ns == pytest.approx(1190.2)
    for kw in (dict(minimize=True), dict(gpu=""), dict(finished=False)):  # minimisation, CPU only, unfinished
        assert clusters.parse_out(str(namd_log(tmp_path / "x.log", **kw))) is None, kw
    # a folder is searched for .log files as well (the other logs there are left out)
    (tmp_path / "runs").mkdir()
    namd_log(tmp_path / "runs" / "fit-001.log")
    (tmp_path / "runs" / "tleap.log").write_text("Welcome to LEaP!\n")
    p = clusters.ClusterProfile("Grace", gpu="A100")
    assert [b.engine for b in clusters.learn(p, [str(tmp_path / "runs")])] == ["namd"]
    assert clusters.ENGINE_LABELS["namd"] == "NAMD" and "namd" in clusters.ENGINES


# ---------------------------------------------------------------------------------------------- jobs
def grace(**kw):
    p = clusters.grace_example()
    p.name = "Grace"
    for k, v in kw.items():
        setattr(p, k, v)
    return p


def namd_plan(tmp_path, profile, **settings):
    clusters.save_profiles([profile])
    top = tmp_path / "in" / "sys.parm7"
    top.parent.mkdir(parents=True, exist_ok=True)
    top.write_text("%VERSION\n%FLAG TITLE\n%FORMAT(20a4)\nsys\n%FLAG POINTERS\n%FORMAT(10I8)\n   52000      18\n")
    s = dict(cluster="Grace", timestep="4", stages=[
        dict(name="min", kind="min", steps=2000), dict(name="fit", kind="md", steps=2_500_000, segments=5),
        dict(name="final-min", kind="min", steps=2000)])
    s.update(settings)
    node = PlanNode(id="m", tool="namd-mdff", step=5, settings=TOOL.normalise(s),
                    files={"topology": str(top), "coordinates": "/d/sys.rst7", "map": "/d/map.mrc",
                           "model": "/d/model.pdb"})
    plan = Plan(WorkflowParams(project_name="apt1", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    plan.write()
    return plan, tmp_path / "plan" / "05_namd-mdff"


def notes(plan):
    return [(i.level, i.message) for i in plan.steps["m"].issues if "cluster" in i.keys]


def test_a_namd_job_runs_the_step_with_its_modules_and_the_namd_speeds(tmp_path):
    assert "job_scope" not in TOOL.flat_options() and TOOL.cluster_modules(TOOL.normalise({})) == ["namd", "amber"]
    work = TOOL.cluster_work(TOOL.normalise(dict(timestep="4", stages=[
        dict(name="m", kind="min"), dict(name="f", kind="md", steps=2_500_000, segments=5)])), False)
    assert work == ([(10.0, 0.004)], 1, "namd")
    g = grace(benchmarks=[clusters.Benchmark("NVIDIA A100-SXM4-40GB", 52000, 0.004, 1080.0, "2026-12-01", "/x/a.log",
                                             "namd")])
    plan, folder = namd_plan(tmp_path, g)
    job = (folder / f"apt1_05_job_{STAMP}.slurm").read_text()
    head = job.split("\n\n# Cluster job")[0]
    assert head.endswith("module purge\nmodule load NAMD/3.0.1-muliticore-CUDA  # NAMD\n"
                         "module load GCC/13.2.0 OpenMPI/4.1.6 Amber/24-NCCL-2.20.5-CUDA-12.4.1  # Amber / AmberTools")
    assert "# Runs the step's script (finished runs are skipped)." in job
    assert f"\nbash apt1_05_namd-mdff_{STAMP}.sh || exit $?\n" in job and "run-separate" not in job
    # 10 ns at 1080 s/ns (52,000 atoms, 4 fs, the same system): 3 h, plus the overhead and the cushion
    assert "# Wall time: 52,000 atoms, 10 ns at 1080.0 s/ns" in job and "#SBATCH --partition=gpu" in job
    levels = notes(plan)
    assert any(lv == "info" and m.startswith("wall time ") and "queue gpu" in m for lv, m in levels)
    assert any("loads the modules of NAMD and Amber / AmberTools" in m for _lv, m in levels)
    submit = (tmp_path / "plan" / f"apt1_00_submit_{STAMP}.sh").read_text()
    assert "JOB_05=$(cd 05_namd-mdff && sbatch --parsable --job-name=apt1_05" in submit


def test_a_namd_job_without_speeds_or_too_long(tmp_path):
    plan, _folder = namd_plan(tmp_path, grace())
    assert any("no earlier NAMD run on the profile's GPU (A100)" in m for _lv, m in notes(plan))
    slow = grace(queues=[clusters.Queue("gpu", 2.0, "#SBATCH --partition=gpu")], benchmarks=[
        clusters.Benchmark("NVIDIA A100-SXM4-40GB", 52000, 0.004, 1080.0, "2026-12-01", "/x/a.log", "namd")])
    plan, _folder = namd_plan(tmp_path / "b", slow)
    warn = [m for lv, m in notes(plan) if lv == "warning"]
    assert any("a NAMD run cut off by the wall time starts over in the next job" in m for m in warn), warn


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
def test_the_job_runs_the_step_and_its_runs_are_learnt(tmp_path):
    """The job file run as a scheduler would (from the step folder): the stand-in NAMD runs every stage; the logs
    of its MD runs, once they hold a GPU run's lines, give the profile NAMD speeds (Write cluster jobs learns them)."""
    _bin(tmp_path)
    d, _atoms = _system(tmp_path)
    clusters.save_profiles([grace(header="#SBATCH --gres=gpu:a100:1", module_namd="", module_amber="")])
    script = _write(tmp_path, d, {"cluster": "Grace"})
    folder = os.path.dirname(script)
    job = os.path.join(folder, f"apt1_01_job_{STAMP}.slurm")
    assert os.path.isfile(job)
    res = _run(job, tmp_path, d, NAMD_SAME)
    assert res.returncode == 0, res.stdout[-2000:] + res.stderr[-2000:]
    assert "NAMD reproduces the sander energies" in res.stdout
    assert os.path.isfile(job + ".started")  # the note of the first job: runs since then ran on the cluster
    # the logs of the step's MD runs (the ramp's two segments), as NAMD on a cluster GPU writes them
    logs = sorted(n for n in os.listdir(folder) if n.startswith("apt1_01_ramp-") and n.endswith(".log"))
    assert logs == [f"apt1_01_ramp-001_{STAMP}.log", f"apt1_01_ramp-002_{STAMP}.log"]
    for name in logs:
        namd_log(pathlib.Path(folder) / name, atoms=9000, timestep=4, steps=20)
    node = PlanNode(id="m", tool="namd-mdff", step=1, settings=TOOL.normalise({
        "cluster": "Grace", "timestep": "4", "stages": [
            dict(name="min", kind="min", steps=100, gscale=0.3),
            dict(name="ramp", kind="md", steps=40, gscale=0.1, gscale_end=0.3, segments=2, positional=True),
            dict(name="final-min", kind="min", steps=100, gscale=10.0)]}),
        files={"topology": str(d / "sys.parm7"), "coordinates": str(d / "sys.rst7"), "map": str(d / "map.mrc"),
               "model": str(d / "model.pdb")})
    plan = Plan(WorkflowParams(project_name="apt1", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    runs = cluster.cluster_runs(plan.steps["m"], str(tmp_path / "plan"))
    assert sorted(os.path.basename(p) for p in runs) == logs
    # Write cluster jobs: the speeds go into the profile, then the job asks for a wall time from them
    out = cluster.refresh(plan, ["m"])
    assert any("2 run speed(s) for cluster profile Grace" in ln for ln in out), out
    assert [b.engine for b in clusters.load_profiles()[0].benchmarks] == ["namd", "namd"]
