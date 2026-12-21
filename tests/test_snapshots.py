"""Planner step 'amber-snapshots': frames of a trajectory as full restarts (mdatk/workflows/snapshotstep.py)."""

import subprocess

import pytest

from mdatk.config import Project
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan, add_node, connect
from mdatk.workflows.snapshotstep import even_frames, parse_frames

TOOL = TOOLS["amber-snapshots"]


def test_evenly_spaced_frames_leave_out_the_ends():
    assert even_frames(200, 3) == [50, 100, 150]  # the hold: 200 frames over 10 ns, snapshots at 2.5, 5, 7.5 ns
    assert even_frames(20, 3) == [5, 10, 15]
    assert even_frames(10, 1) == [5]
    assert even_frames(7, 6) == [1, 2, 3, 4, 5, 6]
    for total in range(4, 60):
        frames = even_frames(total, 3)
        assert frames == sorted(set(frames)) and 1 <= frames[0] and frames[-1] < total


def test_frame_lists():
    assert parse_frames("50, 100 150;7") == ([50, 100, 150, 7], [])
    assert parse_frames("0, -3, 2.5, last, 4") == ([4], ["0", "-3", "2.5", "last"])


def test_one_output_per_snapshot():
    s = TOOL.normalise({})
    assert (s["mode"], s["count"], s["label"]) == ("even", 3, "s")
    assert [p.name for p in TOOL.output_ports(s)] == ["topology", "restart_s1", "restart_s2", "restart_s3"]
    s = TOOL.normalise({"mode": "list", "frames": "10 20", "label": "q"})
    ports = TOOL.output_ports(s)
    assert [p.name for p in ports] == ["topology", "restart_q1", "restart_q2"]
    assert "frame 20" in ports[2].tooltip and TOOL.describe(s) == "frames 10, 20"


def _plan(tmp_path, settings, trajectories=2, folder_tag="S53"):
    top = tmp_path / "build.parm7"
    top.write_text("%VERSION\n")
    p = Project()
    wf = p.workflow
    wf.project_name = "snap"
    t = add_node(wf, "input-file", 0, 0, settings=dict(path=str(top), kind="parm7"))
    snap = add_node(wf, "amber-snapshots", 300, 0, settings=settings)
    snap.folder_tag = folder_tag
    connect(wf, t.id, "file", snap.id, "topology")
    for k in range(trajectories):
        nc = tmp_path / f"hold{k + 1}.nc"
        nc.write_bytes(b"CDF")
        f = add_node(wf, "input-file", 0, 100 * (k + 1), settings=dict(path=str(nc), kind="nc"))
        connect(wf, f.id, "file", snap.id, "trajectory")
    quench = add_node(wf, "amber-md", 600, 0, title="Quench")
    connect(wf, snap.id, "topology", quench.id, "topology")
    if "restart_s2" in [p.name for p in TOOL.output_ports(TOOL.normalise(settings))]:
        connect(wf, snap.id, "restart_s2", quench.id, "coordinates")
    return wf, snap, quench


def test_planned_with_a_quench(tmp_path):
    wf, snap, quench = _plan(tmp_path, {})
    plan = Plan(wf, root=str(tmp_path / "plan"), stamp="t")
    step = plan.steps[snap.id]
    assert not [i for i in step.issues if i.level in ("error", "warning")]
    assert any("2 trajectory files" in i.message for i in step.issues)
    coords = plan.steps[quench.id].ctx.inputs["coordinates"]
    assert coords.paths == ["01_snapshots_S53/snap_01_s2_t.rst7"] and coords.data["velocities"] is False
    assert plan.steps[quench.id].ctx.inputs["topology"].paths == [str(tmp_path / "build.parm7")]


@pytest.mark.parametrize("settings, message", [
    ({"mode": "list", "frames": "5, x"}, "not frame numbers"),
    ({"mode": "list", "frames": ""}, "give the frame numbers"),
    ({"label": "1s"}, "the label is letters and digits"),
])
def test_bad_settings(tmp_path, settings, message):
    wf, snap, _quench = _plan(tmp_path, settings)
    plan = Plan(wf, root=str(tmp_path / "plan"), stamp="t")
    assert any(message in i.message and i.level == "error" for i in plan.steps[snap.id].issues)


def test_a_dry_topology_is_refused():
    from mdatk.workflows.base import PortValue, StepContext

    ctx = StepContext("p", 1, "t", "snapshots",
                      inputs={"topology": PortValue(["dry.parm7"], "parm7", {"box": False}),
                              "trajectory": PortValue(["a.nc"], "nc", {"stages": ["hold1"]})})
    issues = TOOL.check(TOOL.normalise({}), ctx)
    assert any("dry one" in i.message for i in issues)
    assert any("the trajectory of stage hold1" in i.message for i in issues)


def test_the_script(tmp_path):
    wf, snap, _quench = _plan(tmp_path, {}, trajectories=1)
    plan = Plan(wf, root=str(tmp_path / "plan"), stamp="t")
    plan.write()
    script = (tmp_path / "plan" / "01_snapshots_S53" / "snap_01_snapshots_t.sh").read_text()
    assert "-tl" in script and "onlyframes" in script and "N=3" in script
    assert "trajout ${OUT[$i]} restart onlyframes ${FRAMES[$i]}" in script
    assert "snap_01_s1_t.rst7" in script and "# snapshots written" in script
    assert subprocess.run(["bash", "-n", "-c", script]).returncode == 0
