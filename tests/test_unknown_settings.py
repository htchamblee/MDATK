"""A step's settings that this MDATK does not know (a later MDATK's option, or a typo in a hand-edited project file)
have no effect: the planner says so with a warning that names them, also inside stage records, instead of only logging
it.  (A plan written with a later MDATK's 'Mirror image' ran in an earlier MDATK without mirroring, unseen.)  Keys of
an older MDATK that a step turns into today's options are no news, and settings it knows raise nothing."""

from mdatk.config import Project
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan, add_node


def unknown_warnings(issues):
    return [i for i in issues if i.level == "warning" and "does not know" in i.message]


def test_an_unknown_setting_is_a_planner_warning(tmp_path):
    p = Project()
    n = add_node(p.workflow, "pdb-hygiene")
    n.settings["mirror_v2"] = "x"
    plan = Plan(p.workflow, root=str(tmp_path), stamp="t")
    found = unknown_warnings(plan.steps[n.id].issues)
    assert len(found) == 1 and "mirror_v2" in found[0].message and found[0].keys == ("mirror_v2",)
    assert "have no effect" in found[0].message and "Update MDATK" in found[0].message


def test_an_unknown_key_in_a_stage_record_is_named_with_its_stage(tmp_path):
    p = Project()
    n = add_node(p.workflow, "openmm-md", settings=dict(source="amoeba"))
    n.settings["stages"][2]["lj_pme"] = True
    plan = Plan(p.workflow, root=str(tmp_path), stamp="t")
    found = unknown_warnings(plan.steps[n.id].issues)
    assert len(found) == 1 and "stages 3 (heat): lj_pme" in found[0].message and found[0].keys == ("stages",)


def test_known_and_legacy_settings_raise_nothing(tmp_path):
    p = Project()
    known = add_node(p.workflow, "pdb-hygiene", settings=dict(mirror="invert"))
    legacy = add_node(p.workflow, "farfar2-models")
    legacy.settings.update(filter_term="score", filter_max=10.0)  # 0.0.12's single filter, read as a limit today
    plan = Plan(p.workflow, root=str(tmp_path), stamp="t")
    assert not unknown_warnings(plan.steps[known.id].issues)
    assert not unknown_warnings(plan.steps[legacy.id].issues)


def test_every_step_type_s_own_settings_are_known():
    for name, tool in TOOLS.items():
        issues = []
        tool.normalise(tool.normalise({}), issues)
        assert not unknown_warnings(issues), name


def test_without_an_issue_list_it_is_only_logged():
    assert TOOLS["pdb-hygiene"].normalise({"mirror_v2": "x"})["mirror"] == "no"
