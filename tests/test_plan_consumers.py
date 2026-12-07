"""Plan plumbing: a step knows the steps its outputs feed (StepContext.consumers), with their input ports and
normalised settings, and the list follows every change of the plan (the planner resolves the plan again after
each one)."""

from mdatk.config import WorkflowParams
from mdatk.workflows import TOOLS
from mdatk.workflows.base import Consumer, StepContext
from mdatk.workflows.plan import Plan, add_node, connect, remove_node, single_step_plan


def _plan():
    wf = WorkflowParams(project_name="p")
    build = add_node(wf, "structure-builder", settings={"sequence": "GGCC"})
    amber = add_node(wf, "amber-build")
    check = add_node(wf, "model-check")
    connect(wf, build.id, "pdb", amber.id, "structure")
    connect(wf, build.id, "pdb", check.id, "models")
    connect(wf, build.id, "secstruct", check.id, "secstruct")
    return wf, build, amber, check


def test_consumers_name_each_step_its_port_and_settings():
    wf, build, amber, check = _plan()
    plan = Plan(wf)
    ctx = plan.steps[build.id].ctx
    got = ctx.consumers("pdb")
    assert [(c.node_id, c.tool, c.input, c.output) for c in got] == [
        (amber.id, "amber-build", "structure", "pdb"), (check.id, "model-check", "models", "pdb")]
    # normalised settings: every option of the consumer, defaults filled in
    assert set(got[0].settings) == set(TOOLS["amber-build"].defaults())
    assert got[0].settings["strip_5p"] is True
    assert got[0].label == plan.steps[amber.id].label
    assert [c.output for c in ctx.consumers()] == ["pdb", "pdb", "secstruct"]
    assert ctx.consumers("secstruct")[0].input == "secstruct"
    # steps without consumers, and the steps at the end of the plan
    assert plan.steps[amber.id].ctx.consumers() == []
    assert plan.steps[check.id].ctx.consumers("report") == []


def test_consumers_follow_changes_of_the_plan():
    wf, build, amber, check = _plan()
    assert Plan(wf).steps[build.id].ctx.consumers("pdb")[0].settings["strip_5p"] is True
    amber.settings["strip_5p"] = False  # a setting of the step downstream changes
    assert Plan(wf).steps[build.id].ctx.consumers("pdb")[0].settings["strip_5p"] is False
    remove_node(wf, check.id)  # a consumer goes
    assert [c.tool for c in Plan(wf).steps[build.id].ctx.consumers()] == ["amber-build"]
    wf.edges = []  # its connection goes
    assert Plan(wf).steps[build.id].ctx.consumers() == []


def test_consumer_settings_are_a_copy():
    wf, build, amber, _check = _plan()
    plan = Plan(wf)
    plan.steps[build.id].ctx.consumers("pdb")[0].settings["strip_5p"] = "changed"
    assert plan.steps[amber.id].settings["strip_5p"] is True


def test_no_consumers_without_a_plan():
    assert StepContext("p", 1, "s", "build").consumers() == []
    wf = WorkflowParams(project_name="p")
    node = add_node(wf, "structure-builder")
    solo = single_step_plan(wf, node)
    assert solo.steps[node.id].ctx.consumers() == []
    # with_stamp keeps them
    ctx = StepContext("p", 1, "s", "build", consumers=[Consumer("n2", "02 · x", "amber-build", "structure", "pdb")])
    assert ctx.with_stamp("t").consumers()[0].node_id == "n2"


def test_invalid_connections_feed_nothing():
    wf, build, amber, _check = _plan()
    wf.edges[0].output = "no-such-port"  # an edge the plan ignores (with a warning on the consumer)
    plan = Plan(wf)
    assert [c.tool for c in plan.steps[build.id].ctx.consumers()] == ["model-check", "model-check"]
