"""Amber MD stages: 'Pass on each segment's restart' (pass_restarts): one output per segment end, with
velocities, for the steps that branch from it (quenches from a hold)."""

import re

from mdatk.config import Project
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan, add_node, connect

MD = TOOLS["amber-md"]


def _hold(**extra):
    return dict(name="hold1", kind="md", nstlim=1_250_000, dt=0.002, ensemble="nvt", temp0=340.0,
                restart="new", segments=4, pass_restarts=True, ntwx=25_000, **extra)


def test_one_output_per_segment_end():
    s = MD.normalise({"stages": [dict(name="min1", kind="min"), _hold()]})
    names = [p.name for p in MD.output_ports(s)]
    assert [n for n in names if n.startswith("restart_")] == [f"restart_hold1-{k:03d}" for k in (1, 2, 3, 4)]
    tips = {p.name: p.tooltip for p in MD.output_ports(s)}
    assert "segment 2 of 4 of stage hold1 (5 ns into it)" in tips["restart_hold1-002"]
    one = MD.normalise({"stages": [_hold(), dict(name="cool", kind="md", nstlim=1000, pass_restarts=True)]})
    names = [p.name for p in MD.output_ports(one)]
    assert "restart_cool" in names and "restart_hold1-004" in names  # one segment: no number
    off = MD.normalise({"stages": [dict(_hold(), pass_restarts=False)]})
    assert not [p for p in MD.output_ports(off) if p.name.startswith("restart_")]
    assert MD.normalise({"stages": [dict(name="m", kind="min", pass_restarts=True)]})  # known setting


def test_a_quench_continues_a_segment_restart(tmp_path):
    top = tmp_path / "build.parm7"
    crd = tmp_path / "build.rst7"
    top.write_text("%VERSION\n")
    crd.write_text("x\n")
    p = Project()
    wf = p.workflow
    wf.project_name = "q"
    t = add_node(wf, "input-file", 0, 0, settings=dict(path=str(top), kind="parm7"))
    c = add_node(wf, "input-file", 0, 100, settings=dict(path=str(crd), kind="rst7"))
    hold = add_node(wf, "amber-md", 300, 0, title="Hold",
                    settings=dict(stages=[dict(name="min1", kind="min", maxcyc=100, ncyc=50), _hold()]))
    connect(wf, t.id, "file", hold.id, "topology")
    connect(wf, c.id, "file", hold.id, "coordinates")
    quench = add_node(wf, "amber-md", 600, 0, title="Quench s2",
                      settings=dict(stages=[dict(name="cool", kind="md", nstlim=5000, dt=0.002, temp0=298.0)]))
    connect(wf, hold.id, "topology", quench.id, "topology")
    connect(wf, hold.id, "restart_hold1-002", quench.id, "coordinates")
    plan = Plan(wf, root=str(tmp_path / "plan"), stamp="t")
    for step in (plan.steps[hold.id], plan.steps[quench.id]):
        assert not [i.message for i in step.issues if i.level == "error"]
    coords = plan.steps[quench.id].ctx.inputs["coordinates"]
    assert coords.paths == ["01_amber-md/q_01_hold1-002_t.rst7"]
    assert coords.data == {"velocities": True, "temp0": 340.0, "segment": 2, "stage": "hold1"}
    q = plan.steps[quench.id]
    assert MD._restart_modes(q.settings, q.ctx) == [(1, 5)]  # Auto: the hold's velocities continued
    plan.write()
    folder = tmp_path / "plan" / "01_amber-md"
    scripts = "".join(f.read_text() for f in folder.glob("*.sh"))
    assert re.search(r"-r q_01_hold1-002_t\.rst7\b", scripts)  # the very file the output names
    mdin = (tmp_path / "plan" / "02_amber-md" / "q_02_cool_t.in").read_text()
    assert "irest=1, ntx=5" in mdin
