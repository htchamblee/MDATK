"""OpenMM · MD stages: implicit solvent, the AMOEBA ions and XTC trajectories, without OpenMM.  The options, their
defaults and the project files of before; generalized Born on the Amber topology (the models with Amber's igb, the
radii set the planner reads from the parm7 or from the Amber build, whose new 'GB radii' writes tleap's PBRadii;
no box, no barostat; the sander input of the energy check with the same igb, saltcon and dielectrics); generalized
Kirkwood with AMOEBA (no solvation, no box); the cluster engines of both; the citations each setting adds; every
monovalent salt and divalent ion of amoeba2018 (counts, masks); XTC (the port's kind, the analysis and VMD steps
taking it, cpptraj reading it, and the helper's own XTC frame reader that cuts the frames after a checkpoint).
tests/test_openmm_implicit_run.py runs OpenMM itself."""

import os
import struct
import sys

import pytest

from mdatk import citations as C
from mdatk import clusters
from mdatk.config import PlanNode, Project, WorkflowParams
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan, add_node, connect, generate_step
from mdatk.workflows.scripts import openmm_md as H

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import openmm_system as S  # noqa: E402

STAMP = "20261207-0900"
TOOL = TOOLS["openmm-md"]
BUILD = TOOLS["amber-build"]


@pytest.fixture(autouse=True)
def config_home(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))


def md(name, **kw):
    return dict(dict(name=name, kind="md", nstlim=1000, ntwx=500, ntwr=500), **kw)


def step(stages=None, files=None, data=None, structure_data=None, **settings):
    """An openmm-md step (number 3) on hand-picked files; ``data``: what an Amber build reports about its topology,
    ``structure_data``: what the structure's step reports.  Returns (plan, resolved step)."""
    s = dict(platform="CUDA", input_velocities=False)
    if stages is not None:
        s["stages"] = stages
    s.update(settings)
    amoeba = s.get("source") == "amoeba"
    default = {"structure": "/data/rna.pdb"} if amoeba else {"topology": "/data/dry.parm7",
                                                             "coordinates": "/data/dry.rst7"}
    bad = []
    node = PlanNode(id="o", tool="openmm-md", step=3, settings=TOOL.normalise(s, bad),
                    files=files if files is not None else default)
    assert not bad, bad
    plan = Plan(WorkflowParams(project_name="imp", stamp=STAMP, nodes=[node]), "/tmp/mdatk-openmm-implicit")
    st = plan.steps["o"]
    if data is not None:
        st.ctx.inputs["topology"].data.update(data)
    if structure_data is not None:
        st.ctx.inputs["structure"].data.update(structure_data)
    if data is not None or structure_data is not None:
        st.issues = TOOL.check(st.settings, st.ctx)
    return plan, st


def messages(issues, level=None):
    return [i.message for i in issues if level is None or i.level == level]


def generated(st):
    return {f.name: f for f in generate_step(st)}


DRY = {"box": False, "water": "none", "pbradii": "mbondi3"}


# ---------------------------------------------------------------------------------------------- options
def test_the_new_options_and_their_defaults_keep_the_step_as_it_was():
    d = TOOL.defaults()
    assert (d["solvent"], d["traj_format"], d["salt"], d["divalent"], d["mg_count"]) == \
        ("explicit", "dcd", "NaCl", "MG", 0)
    assert (d["gb_model"], d["gb_salt"], d["gb_solute_dielectric"], d["gb_solvent_dielectric"], d["gb_sa"],
            d["gb_nonbonded"], d["gb_cutoff"]) == ("GBn2", 0.1, 1.0, 78.5, False, "NoCutoff", 20.0)
    opts = TOOL.flat_options()
    assert opts["solvent"].choice_values == ["explicit", "implicit"]
    assert opts["gb_model"].choice_values == ["GBn2", "OBC2", "OBC1", "GBn", "HCT"]
    assert [label for _v, label in opts["gb_model"].choices] == [
        "GBn2 (igb=8, mbondi3 radii)", "OBC2 (igb=5, mbondi2 radii)", "OBC1 (igb=2, mbondi2 radii)",
        "GBn (igb=7, bondi radii)", "HCT (igb=1, mbondi radii)"]
    assert opts["traj_format"].choice_values == ["dcd", "xtc"]
    # every monovalent salt of amoeba2018: Li+ Na+ K+ Rb+ Cs+ with F- Cl- Br- I-, NaCl and KCl first as before
    salts = opts["salt"].choice_values
    assert salts[:2] == ["NaCl", "KCl"] and len(salts) == 20 and {"LiF", "CsI", "RbBr", "KF"} <= set(salts)
    assert dict(opts["salt"].choices)["CsI"] == "CsI (Cs⁺, I⁻)"
    assert opts["divalent"].choice_values == ["MG", "CA", "ZN", "SR", "BA"]
    for key in ("gb_model", "gb_salt", "gb_solute_dielectric", "gb_solvent_dielectric", "gb_sa", "gb_nonbonded"):
        assert opts[key].requires == {"source": "amber", "solvent": "implicit"}, key
    for key in ("cutoff", "ewald_tol", "dry_traj", "dry_mask"):  # PME / cpptraj: the Amber topology in water
        assert opts[key].requires == {"source": "amber", "solvent": "explicit"}, key
    for key in ("salt", "divalent", "mg_count", "box_shape", "padding", "ion_seed"):
        assert opts[key].requires == {"solvate": True, "solvent": "explicit"}, key
    for key in ("amoeba_water", "solvate", "elec_cutoff", "vdw_cutoff", "amoeba_ewald_tol"):
        assert opts[key].requires == {"solvent": "explicit"}, key


def test_project_files_of_before_load_unchanged():
    """A project file of 0.1.3 / early 0.1.4 (salt NaCl or KCl, Mg2+ count) keeps its meaning: the salt key is the
    same, the divalent ion is Mg2+ and the solvent explicit."""
    for old in ({"source": "amoeba", "salt": "KCl", "mg_count": 3}, {"source": "amoeba", "salt": "NaCl"}, {}):
        bad = []
        s = TOOL.normalise(old, bad)
        assert not bad and s["salt"] == old.get("salt", "NaCl") and s["divalent"] == "MG"
        assert s["solvent"] == "explicit" and s["traj_format"] == "dcd"
    a = TOOL.amoeba_settings(TOOL.normalise({"source": "amoeba", "salt": "KCl", "mg_count": 3}), _Ctx())
    assert H.ion_counts(-4.0, 3000, a) == {"MG": 3, "K": 9, "CL": 11}


class _Ctx:
    def inp(self, port):
        return ""

    def name(self, tag, ext=""):
        return f"{tag}.{ext}"


# ---------------------------------------------------------------------------------------------- generalized Born
def test_generalized_born_on_a_dry_amber_topology():
    _plan, st = step([dict(name="min1", kind="min", posres=True), md("heat", tempi=0.0, ramp=True, ramp_steps=500),
                      md("prod", production=True)], solvent="implicit", data=DRY)
    assert not messages(st.issues, "error"), st.issues
    assert not any("radii" in m for m in messages(st.issues))  # GBn2 with mbondi3: as meant
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    assert cfg["solvent"] == "implicit" and cfg["gb"] == {
        "model": "GBn2", "salt": 0.1, "solute_dielectric": 1.0, "solvent_dielectric": 78.5, "sa": False,
        "nonbonded": "NoCutoff", "cutoff": 20.0}
    assert H.implicit(cfg) == cfg["gb"] and H.amber_label(cfg) == \
        "Amber topology, generalized Born implicit solvent (GBn2 = Amber igb=8)"
    assert H.implicit(dict(cfg, solvent="explicit")) is None
    assert H.amber_label(dict(cfg, solvent="explicit")) == "Amber topology, explicit solvent (PME)"
    files = generated(st)
    main = files[f"imp_03_openmm-md_{STAMP}.sh"].content
    assert "OpenMM on the Amber topology in generalized Born implicit solvent (GBn2, igb=8); platform CUDA" in main
    mdin = files[f"imp_03_energy_{STAMP}.mdin"].content
    assert "ntb=0, igb=8, cut=9999.0, rgbmax=9999.0, gbsa=0," in mdin
    assert "saltcon=0.1, intdiel=1.0, extdiel=78.5," in mdin and "&ewald" not in mdin
    # the outputs: no box anywhere, no dry imaged trajectory (no water, no box)
    outs = st.outputs
    assert outs["restart"].data["box"] is False and outs["pdb"].data["box"] is False
    assert not [p for p in TOOL.output_ports(dict(st.settings, dry_traj=True)) if p.name.startswith("dry_t")]
    assert TOOL.describe(st.settings).startswith("OpenMM CUDA GBn2: min1")
    # sander's kappa: 0.73 sqrt(0.10806 saltcon) per Angstrom
    assert H.sander_kappa(0.1) == pytest.approx(7.3 * (0.010806 ** 0.5)) and H.sander_kappa(0) == 0.0
    # and the other models, with their igb
    for model, igb in (("HCT", 1), ("OBC1", 2), ("OBC2", 5), ("GBn", 7)):
        _plan, st = step([md("prod")], solvent="implicit", gb_model=model, data=DRY)
        assert f"igb={igb}," in generated(st)[f"imp_03_energy_{STAMP}.mdin"].content


def test_implicit_solvent_refuses_a_solvated_topology_and_constant_pressure():
    _plan, st = step([md("heat"), md("eq", ensemble="npt", tempi=300.0)], solvent="implicit",
                     data={"box": True, "water": "opc", "pbradii": "mbondi3"})
    errs = messages(st.issues, "error")
    assert "implicit solvent needs a topology without water and periodic box (an Amber build with the water " \
           "model 'none'); this one is solvated" in errs
    assert "stage eq: constant pressure needs a periodic box; implicit solvent has none (no barostat): run at " \
           "constant volume (NVT)" in errs
    # explicit water keeps its own rules: a dry topology has no box for PME
    _plan, st = step([md("heat")], data=DRY)
    assert "the topology has no periodic box; these stages need one (PME)" in messages(st.issues, "error")


def test_the_radii_set_of_the_topology_against_the_model(tmp_path):
    """The planner compares the radii set the model was made for with the topology's: the parm7's RADIUS_SET when
    the file exists, else what the Amber build reports ('GB radii')."""
    def notes(model, radii=None, files=None):
        data = dict(DRY, pbradii=radii) if radii is not None else None
        _plan, st = step([md("prod")], solvent="implicit", gb_model=model, data=data, files=files)
        return [i for i in st.issues if "radii" in i.message]

    warn = notes("GBn2", "mbondi")
    assert [i.level for i in warn] == ["warning"]
    assert warn[0].message == ("GBn2 (igb=8) was parametrised with mbondi3 radii, the topology has mbondi (the Amber "
                               "build's 'GB radii'): the solvation energies are not the model's; set the Amber "
                               "build's 'GB radii' to mbondi3 (tleap's PBRadii)")
    info = notes("GBn2", "mbondi2")
    assert [i.level for i in info] == ["info"] and "for nucleic acids they are the same" in info[0].message
    assert notes("OBC2", "mbondi2") == [] and notes("HCT", "mbondi") == [] and notes("GBn", "bondi") == []
    assert [i.level for i in notes("OBC2", "mbondi3")] == ["warning"]
    assert "the topology's radii set is not known yet" in notes("GBn2", "")[0].message
    # from the file: the dry fixture has mbondi3; written with mbondi2 radii it is another set
    top, crd = S.fixture("rna_gb", tmp_path)
    assert notes("GBn2", files={"topology": top, "coordinates": crd}) == []
    other = tmp_path / "mbondi.parm7"
    text = open(top).read()
    other.write_text(text.replace("ArgH and AspGluO modified Bondi2 radii (mbondi3)", "modified Bondi radii (mbondi)"))
    other = str(other)
    warn = notes("GBn2", files={"topology": other, "coordinates": crd})
    assert "the topology has mbondi (the topology's RADIUS_SET)" in warn[0].message
    from mdatk.workflows.openmmstep import parm7_facts
    facts = parm7_facts(top)
    assert (facts["pbradii"], facts["box"], facts["l_residues"]) == ("mbondi3", False, [])
    assert H.radius_set("H(N)-modified Bondi radii (mbondi2)") == "mbondi2" and H.radius_set("") == ""


def test_l_nucleotides_with_gbn2_are_noted_and_their_egb_not_compared_with_sander(tmp_path):
    top, crd = S.fixture("rna_gb", tmp_path)
    lnames = str(tmp_path / "L.parm7")
    S.rewrite(top, lnames, {"RESIDUE_LABEL": ("a", ["LG5", "LC", "LG", "LC3"])})
    _plan, st = step([md("prod")], solvent="implicit", files={"topology": lnames, "coordinates": crd})
    note = [m for m in messages(st.issues, "info") if "GBn2 gives nucleotides" in m]
    assert note and "the L nucleotides (LC, LC3, LG, LG5)" in note[0] and "does not compare EGB" in note[0]
    _plan, st = step([md("prod")], solvent="implicit", gb_model="OBC2", files={"topology": lnames,
                                                                               "coordinates": crd})
    assert not [m for m in messages(st.issues) if "GBn2 gives nucleotides" in m]


def test_compare_with_sander_includes_egb(tmp_path, capsys):
    sander = {"BOND": 1.0, "ANGLE": 2.0, "DIHED": 3.0, "VDWAALS": 4.0, "1-4 VDW": 0.5, "EEL": -100.0,
              "1-4 EEL": 10.0, "EGB": -200.0}
    rows = H.compare(sander, {"BOND": 1.0, "ANGLE": 2.0, "DIHED": 3.0, "VDW": 4.5, "ELECT": -90.0, "EGB": -200.3})
    assert [r[0] for r in rows] == ["BOND", "ANGLE", "DIHED", "VDW", "ELECT", "EGB"] and all(r[5] for r in rows)
    rows = H.compare(sander, {"BOND": 1.0, "ANGLE": 2.0, "DIHED": 3.0, "VDW": 4.5, "ELECT": -90.0, "EGB": -190.0})
    assert not rows[-1][5]
    assert len(H.compare(sander, {"BOND": 1.0, "ANGLE": 2.0, "DIHED": 3.0, "VDW": 4.5, "ELECT": -90.0})) == 5
    with pytest.raises(H.RunError, match="sander printed no EGB"):
        H.compare({k: v for k, v in sander.items() if k != "EGB"},
                  {"BOND": 1.0, "ANGLE": 2.0, "DIHED": 3.0, "VDW": 4.5, "ELECT": -90.0, "EGB": -200.0})
    # sander's output of a GB single point: EGB is read with the other terms
    mdout = tmp_path / "gb.mdout"
    mdout.write_text("\n".join([
        "   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER",
        "      1      -8.1043E+02     1.2345E+01     5.4321E+01     O3'        12", "",
        " BOND    =        9.1587  ANGLE   =       23.4414  DIHED      =       84.6689",
        " VDWAALS =      -12.0000  EEL     =     -800.0000  EGB        =     -220.4889",
        " 1-4 VDW =        2.2019  1-4 EEL =      102.5867  RESTRAINT  =        0.0000", ""]))
    terms = H.sander_terms(str(mdout))
    assert terms["EGB"] == -220.4889 and terms["EEL"] == -800.0
    # the check skips EGB of L nucleotides with igb=8 (sander gives them the protein parameters), naming them
    json_path = tmp_path / "energy.json"
    import json
    result = {"terms": {"BOND": 9.1587, "ANGLE": 23.4414, "DIHED": 84.6689, "VDW": -9.7981, "ELECT": -697.4133,
                        "EGB": -230.0}, "gb": {"model": "GBn2", "igb": 8, "l_nucleotides": ["LC3", "LG5"]}}
    json_path.write_text(json.dumps(result))
    cfg = {"energy": {"json": str(json_path)}}
    assert H.compare_command(cfg, str(mdout)) == 0
    out = capsys.readouterr().out
    assert "not compared: sander's igb=8 gives the L nucleotides (LC3, LG5) the protein parameters" in out
    result["gb"]["l_nucleotides"] = []
    json_path.write_text(json.dumps(result))
    assert H.compare_command(cfg, str(mdout)) == 1  # D names: compared, and -230 is not sander's -220.49


def test_the_amber_build_writes_the_gb_radii_and_reports_them():
    def leap_and_data(**settings):
        p = Project()
        b = add_node(p.workflow, "amber-build", settings=dict(settings))
        b.files["structure"] = "/x.pdb"
        plan = Plan(p.workflow, "/tmp/mdatk-openmm-implicit-build")
        st = plan.steps[b.id]
        leap = next(f.content for f in generate_step(st) if f.name.endswith(".leap") and "_tleap_" in f.name)
        return leap, st.outputs["topology"].data

    leap, data = leap_and_data()
    assert "PBRadii" not in leap and data["pbradii"] == "mbondi"  # tleap's default, as before: no line
    assert BUILD.defaults()["pbradii"] == "default"
    assert BUILD.flat_options()["pbradii"].choice_values == ["default", "mbondi3", "mbondi2", "mbondi", "bondi",
                                                             "amber6"]
    leap, data = leap_and_data(water="none", pbradii="mbondi3")
    assert "set default PBRadii mbondi3" in leap and data["pbradii"] == "mbondi3" and data["box"] is False
    assert leap.index("set default PBRadii mbondi3") < leap.index("loadpdb")
    # the step's own leap commands come later and win
    leap, data = leap_and_data(water="none", pbradii="mbondi3", leap_after_load="set default PBRadii bondi")
    assert data["pbradii"] == "bondi"


def test_plan_dry_amber_build_to_gb_to_analysis_and_vmd_with_xtc():
    p = Project()
    b = add_node(p.workflow, "amber-build", settings={"water": "none", "pbradii": "mbondi3"})
    b.files["structure"] = "/x.pdb"
    o = add_node(p.workflow, "openmm-md", settings={"solvent": "implicit", "traj_format": "xtc", "stages": [
        dict(name="min1", kind="min", posres=True), md("heat", tempi=0.0), md("prod", production=True)]})
    a = add_node(p.workflow, "mdatk")
    v = add_node(p.workflow, "vmd")
    for src, port, dst, dport in ((b, "topology", o, "topology"), (b, "coordinates", o, "coordinates"),
                                  (o, "topology", a, "topology"), (o, "trajectory", a, "trajectory"),
                                  (o, "topology", v, "topology"), (o, "trajectory", v, "trajectory")):
        connect(p.workflow, src.id, port, dst.id, dport)
    plan = Plan(p.workflow, "/tmp/mdatk-openmm-implicit-plan")
    for node in (b, o, a, v):
        assert not messages(plan.steps[node.id].issues, "error"), plan.steps[node.id].issues
    om = plan.steps[o.id]
    assert not [m for m in messages(om.issues) if "radii set" in m or "parametrised with" in m]
    assert plan.steps[a.id].ctx.value("trajectory").kind == "xtc"
    assert plan.steps[a.id].ctx.value("trajectory").paths[0].endswith(".xtc")
    vmd = [f for f in generate_step(plan.steps[v.id]) if f.name.endswith(".tcl")][0].content
    assert "xtc" in vmd
    assert [r for r in TOOL.helper_settings(om.settings, om.ctx)["runs"] if r["tag"] == "prod"][0]["dcd"].endswith(
        ".xtc")


# ---------------------------------------------------------------------------------------------- generalized Kirkwood
def test_amoeba_in_generalized_kirkwood():
    _plan, st = step([dict(name="min1", kind="min"), md("heat", dt=0.002), md("prod", production=True)],
                     source="amoeba", solvent="implicit", mts=True)
    assert not messages(st.issues, "error"), st.issues
    info = messages(st.issues, "info")
    assert any("generalized Kirkwood (amoeba2018_gk.xml" in m and "no water and no ions are added" in m for m in info)
    assert any("(with generalized Kirkwood and its WCA dispersion) every 2 fs" in m for m in info)
    assert not any("order of magnitude slower" in m for m in info)
    a = TOOL.amoeba_settings(st.settings, st.ctx)
    assert (a["solvent"], a["gk_forcefield"], a["solvate"], a["mg_count"]) == ("gk", "amoeba2018_gk.xml", False, 0)
    assert H.gk_solvent(a) and H.amoeba_label(a) == ("AMOEBA (amoeba2018.xml + amoeba2018_gk.xml, generalized "
                                                     "Kirkwood implicit solvent)")
    assert H.amoeba_label(dict(a, solvent="explicit")) == "AMOEBA (amoeba2018.xml, AMOEBA03 water)"
    outs = st.outputs
    assert outs["system"].data == {"amoeba_system": True, "box": False, "implicit": "gk"}
    assert outs["state"].data["box"] is False
    main = generated(st)[f"imp_03_openmm-md_{STAMP}.sh"].content
    assert ("OpenMM with AMOEBA (amoeba2018.xml + amoeba2018_gk.xml, generalized Kirkwood implicit solvent); "
            "platform CUDA") in main
    assert "# AMOEBA system: the structure's templates and hands checked, generalized Kirkwood implicit solvent" \
        in main
    assert TOOL.describe(st.settings).startswith("OpenMM CUDA AMOEBA GK: min1")
    # the GPU check against the CPU applies as well
    assert a["reference_check"] is True
    # constant pressure, a solvated system or its state as the input: refused
    _plan, st = step([md("eq", ensemble="npt", tempi=300.0)], source="amoeba", solvent="implicit")
    assert any("constant pressure needs a periodic box; generalized Kirkwood" in m
               for m in messages(st.issues, "error"))
    _plan, st = step([md("eq")], source="amoeba", solvent="implicit",
                     structure_data={"amoeba_system": True, "box": True})
    assert any("the structure is the solvated system of another AMOEBA step" in m
               for m in messages(st.issues, "error"))
    # a GK system continued by another GK step: fine; an explicit-water step cannot take it
    _plan, st = step([md("eq")], source="amoeba", solvent="implicit",
                     structure_data={"amoeba_system": True, "box": False, "implicit": "gk"})
    assert not messages(st.issues, "error")
    _plan, st = step([md("eq")], source="amoeba", solvate=False,
                     structure_data={"amoeba_system": True, "box": False, "implicit": "gk"})
    assert any("generalized Kirkwood implicit solvent (no water, no box): solvate it" in m
               for m in messages(st.issues, "error"))


def test_a_structure_file_in_generalized_kirkwood(tmp_path):
    from mdatk import builder as B
    pdb = tmp_path / "rna.pdb"
    text = B.build_helix("GC", partner="none", hydrogens=True)
    pdb.write_text("CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1           1\n" + text)
    _plan, st = step([md("eq")], source="amoeba", solvent="implicit", files={"structure": str(pdb)})
    assert not messages(st.issues, "error"), st.issues
    assert any("has a box (CRYST1): generalized Kirkwood has none, the setup drops it" in m
               for m in messages(st.issues, "info"))
    # without solvation in explicit water the same file would be refused for its small box
    _plan, st = step([md("eq")], source="amoeba", solvate=False, files={"structure": str(pdb)})
    assert messages(st.issues, "error")


# ---------------------------------------------------------------------------------------------- cluster engines
def gpu_log(path, system, atoms=2000, dt=0.002, s_per_ns=50.0):
    lines = ["MDATK-OpenMM MDATK 0.1.4 run prod: Production", "MDATK-OpenMM openmm: 8.3.1"]
    if system:
        lines.append(f"MDATK-OpenMM system: {system}")
    lines += [f"MDATK-OpenMM atoms: {atoms}", "MDATK-OpenMM platform: CUDA", "MDATK-OpenMM device: NVIDIA A100",
              f"MDATK-OpenMM dt_ps: {dt:g}",
              f"MDATK-OpenMM speed: {86400 / s_per_ns:.3f} ns/day = {s_per_ns:.2f} s/ns (1000 steps in 3.0 s)",
              "MDATK-OpenMM: run finished"]
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_implicit_solvent_speeds_are_learnt_and_used_as_engines_of_their_own(tmp_path):
    assert {"openmm-gb", "openmm-amoeba-gk"} <= set(clusters.ENGINES)
    assert clusters.ENGINE_LABELS["openmm-gb"] == "OpenMM GB"
    assert clusters.ENGINE_LABELS["openmm-amoeba-gk"] == "OpenMM AMOEBA GK"
    runs = tmp_path / "runs"
    runs.mkdir()
    cases = {"gb.out": (H.amber_label({"solvent": "implicit", "gb": {"model": "GBn2"}}), "openmm-gb", 20.0),
             "gk.out": (H.amoeba_label({"solvent": "gk"}), "openmm-amoeba-gk", 900.0),
             "amoeba.out": (H.amoeba_label({}), "openmm-amoeba", 3000.0),
             "pme.out": (H.amber_label({}), "openmm", 250.0),
             "old.out": ("", "openmm", 240.0)}  # (a log of before 0.1.4 names no system for the Amber topology)
    for name, (system, engine, speed) in cases.items():
        assert clusters.parse_out(gpu_log(runs / name, system, s_per_ns=speed)).engine == engine, name
    p = clusters.ClusterProfile(name="Grace", gpu="A100")
    learnt = clusters.learn(p, [str(runs)])
    assert sorted((b.engine, b.s_per_ns) for b in learnt) == [
        ("openmm", 240.0), ("openmm", 250.0), ("openmm-amoeba", 3000.0), ("openmm-amoeba-gk", 900.0),
        ("openmm-gb", 20.0)]
    assert clusters.speed(p, 2000, 0.002, "openmm-gb")[0] == pytest.approx(20.0)
    assert "OpenMM GB on NVIDIA A100" in clusters.estimate(p, 2000, [(1.0, 0.002)], 1, "openmm-gb").basis
    clusters.save_profiles([p])
    assert sorted(b.engine for b in clusters.find("Grace").benchmarks).count("openmm-gb") == 1
    stages = [dict(name="m", kind="min"), md("prod", nstlim=10000)]
    for settings, engine in (({}, "openmm"), ({"solvent": "implicit"}, "openmm-gb"),
                             ({"source": "amoeba"}, "openmm-amoeba"),
                             ({"source": "amoeba", "solvent": "implicit"}, "openmm-amoeba-gk")):
        s = TOOL.normalise(dict(settings, stages=stages))
        assert TOOL.cluster_work(s, False)[2] == engine and TOOL.engine(s) == engine


# ---------------------------------------------------------------------------------------------- citations
def test_each_setting_cites_what_it_uses():
    def cited(**settings):
        return TOOL.resources(TOOL.normalise(settings))

    assert cited() == ["openmm", "ambertools"]  # explicit water: as before
    assert cited(solvent="implicit") == ["openmm", "gb_gbn2", "ambertools"]
    assert cited(solvent="implicit", gb_model="OBC1") == ["openmm", "gb_obc", "ambertools"]
    assert cited(solvent="implicit", gb_model="OBC2", gb_sa=True) == ["openmm", "gb_obc", "gb_ace", "ambertools"]
    assert cited(solvent="implicit", gb_model="GBn")[1] == "gb_gbn"
    assert cited(solvent="implicit", gb_model="HCT")[1] == "gb_hct"
    assert cited(source="amoeba", solvent="implicit") == ["openmm", "amoeba_bio2018", "amoeba_gk"]
    assert cited(source="amoeba") == ["openmm", "amoeba_bio2018", "amoeba_water03"]
    keys = {"gb_hct": ["hawkins1995hct", "hawkins1996hct"], "gb_obc": ["onufriev2004obc"],
            "gb_gbn": ["mongan2007gbn"], "gb_gbn2": ["nguyen2013gbn2", "nguyen2015gbn2na"],
            "gb_ace": ["schaefer1998ace"], "amoeba_gk": ["schnieders2007gk", "corrigan2021gk"]}
    dois = {"hawkins1995hct": "10.1016/0009-2614(95)01082-K", "hawkins1996hct": "10.1021/jp961710n",
            "onufriev2004obc": "10.1002/prot.20033", "mongan2007gbn": "10.1021/ct600085e",
            "nguyen2013gbn2": "10.1021/ct3010485", "nguyen2015gbn2na": "10.1021/acs.jctc.5b00271",
            "schaefer1998ace": "10.1006/jmbi.1998.2172", "schnieders2007gk": "10.1021/ct7001336",
            "corrigan2021gk": "10.1021/acs.jctc.0c01286"}
    for rid, refs in keys.items():
        assert list(C.RESOURCES[rid].keys) == refs
        for key in refs:
            ref = C.REFERENCES[key]
            assert ref.doi == dois[key] and ref.verified.startswith(f"crossref:https://api.crossref.org/works/{ref.doi}")
    assert "2004, 55, 383-394" in C.REFERENCES["onufriev2004obc"].text
    assert "2007, 3, 2083-2097" in C.REFERENCES["schnieders2007gk"].text
    assert "2013, 9, 2020-2034" in C.REFERENCES["nguyen2013gbn2"].text


# ---------------------------------------------------------------------------------------------- AMOEBA ions
def test_every_salt_and_divalent_ion_is_counted_and_named():
    assert H.ION_LABELS == {"LI": "Li+", "NA": "Na+", "K": "K+", "RB": "Rb+", "CS": "Cs+", "MG": "Mg2+",
                            "CA": "Ca2+", "ZN": "Zn2+", "SR": "Sr2+", "BA": "Ba2+", "F": "F-", "CL": "Cl-",
                            "BR": "Br-", "I": "I-"}
    assert set(H.AMOEBA_ION_NAMES) == set(H.ION_LABELS)
    assert H.SALTS["NaCl"] == ("NA", "CL") and H.SALTS["CsI"] == ("CS", "I") and len(H.SALTS) == 20
    base = dict(ionic_strength=0.1, neutralize=True)
    assert H.ion_counts(-4.0, 3000, dict(base, salt="LiBr", divalent="CA", mg_count=2)) == \
        {"CA": 2, "LI": 9, "BR": 9}
    assert H.ion_counts(3.0, 3000, dict(base, salt="RbF", divalent="BA", mg_count=1)) == \
        {"BA": 1, "RB": 5, "F": 10}
    assert H.salt_ions({"salt": "KI", "divalent": "zn"}) == ("K", "I", "ZN")
    with pytest.raises(H.RunError, match="no divalent ion"):
        H.salt_ions({"divalent": "NA"})


def test_masks_leave_every_ion_of_the_system_out_of_the_solute(tmp_path):
    # the defaults: the masks of before
    _plan, st = step([dict(name="min1", kind="min", posres=True)], source="amoeba")
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    assert cfg["runs"][0]["posres_mask"] == "!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+"
    assert cfg["strip_mask"] == ":HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+" and "ions" not in st.outputs["system"].data
    # other ions: added to the default masks, and passed on to a step that continues the system
    _plan, st = step([dict(name="min1", kind="min", posres=True)], source="amoeba", salt="CsBr", divalent="CA",
                     mg_count=2)
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    assert cfg["runs"][0]["posres_mask"] == "!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+,CS,CA,BR"
    assert cfg["strip_mask"] == ":HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+,CS,CA,BR"
    assert st.outputs["system"].data["ions"] == ["CS", "CA", "BR"]
    assert H.mask_select("!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+,CS,CA,BR", H.MaskTopology(
        ["P", "O", "CS", "CA", "BR", "MG"], [""] * 6, [15, 8, 55, 20, 35, 12], ["G", "HOH", "CS", "CA", "BR", "MG"],
        [1, 2, 3, 4, 5, 6], typed=False)) == [0]
    _plan, st = step([dict(name="min1", kind="min", posres=True)], source="amoeba", solvate=False,
                     structure_data={"amoeba_system": True, "box": True, "ions": ["CS", "BR"]})
    assert TOOL.helper_settings(st.settings, st.ctx)["runs"][0]["posres_mask"].endswith(",CS,BR")
    # ... or found in the structure file of another step
    pdb = tmp_path / "sys.pdb"
    pdb.write_text("".join(
        f"HETATM{k + 1:5d} {n:<4s} {n:>3s} M{k + 1:4d}    {k:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00          {e:>2s}\n"
        for k, (n, e) in enumerate((("RB", "RB"), ("I", "I"), ("NA", "NA")))) + "END\n")
    from mdatk.workflows.openmmstep import structure_ions
    assert structure_ions(str(pdb)) == ["I", "NA", "RB"]
    assert TOOL._solute_mask(dict(TOOL.normalise({"source": "amoeba", "solvate": False})),
                             _FileCtx(str(pdb))).endswith(",RB,I")


class _FileCtx:
    preview = False

    def __init__(self, path):
        self.path = path

    def data(self, port):
        return {}

    def existing(self, port):
        return self.path if port == "structure" else ""


def test_strontium_and_barium_note_the_openmm_version_they_need():
    _plan, st = step([md("eq")], source="amoeba", divalent="SR", mg_count=2)
    assert any("Sr²⁺: amoeba2018.xml has it from OpenMM 8.4 on (Grace's OpenMM/8.3.1" in m
               for m in messages(st.issues, "info"))
    _plan, st = step([md("eq")], source="amoeba", divalent="BA", mg_count=0)
    assert not any("8.4 on" in m for m in messages(st.issues))
    assert TOOL.amoeba_settings(TOOL.normalise({"source": "amoeba", "divalent": "SR"}), _Ctx())["divalent"] == "SR"


# ---------------------------------------------------------------------------------------------- XTC
def test_xtc_trajectories_on_the_port_and_in_the_scripts():
    stages = [dict(name="min1", kind="min"), md("prod", production=True, segments=2)]
    _plan, st = step(stages, traj_format="xtc", dry_traj=True, files={"topology": "/data/sys.parm7",
                                                                       "coordinates": "/data/sys.rst7"})
    assert not messages(st.issues, "error"), st.issues
    assert any("XTC trajectories need OpenMM 8.1 or later" in m for m in messages(st.issues, "info"))
    port = [p for p in TOOL.output_ports(st.settings) if p.name == "trajectory"][0]
    assert port.kinds == ("xtc",) and port.label == "Trajectory (XTC)"
    assert st.outputs["trajectory"].kind == "xtc"
    assert st.outputs["trajectory"].paths == [f"03_openmm-md/imp_03_prod-001_{STAMP}.xtc",
                                              f"03_openmm-md/imp_03_prod-002_{STAMP}.xtc"]
    main = generated(st)[f"imp_03_openmm-md_{STAMP}.sh"].content
    # cpptraj reads the XTC frames for the dry, imaged production trajectory
    assert f"trajin imp_03_prod-001_{STAMP}.xtc\ntrajin imp_03_prod-002_{STAMP}.xtc\nautoimage" in main
    # the analysis, its cleaning and the VMD step take XTC
    assert "xtc" in TOOLS["mdatk"].inputs[[p.name for p in TOOLS["mdatk"].inputs].index("trajectory")].kinds
    assert "xtc" in TOOLS["vmd"].inputs[[p.name for p in TOOLS["vmd"].inputs].index("trajectory")].kinds
    # DCD stays the default and AMOEBA takes XTC too
    _plan, st = step(stages, source="amoeba", traj_format="xtc")
    assert st.outputs["trajectory"].kind == "xtc"
    _plan, st = step(stages)
    assert st.outputs["trajectory"].kind == "dcd" and not any("XTC" in m for m in messages(st.issues))


def xtc_frame(step, natom, nbytes=None, fill=b"\x01"):
    """An XTC frame as GROMACS' xdrfile writes it: header, box, the atom count; up to 9 atoms raw floats, else the
    compressed block (precision, bounds, small index, byte count, the bytes padded to 4)."""
    head = struct.pack(">iiif", 1995, natom, step, step * 0.002) + struct.pack(">9f", *([3.0, 0, 0, 0, 3.0, 0, 0, 0,
                                                                                           3.0]))
    head += struct.pack(">i", natom)
    if natom <= 9:
        return head + struct.pack(f">{3 * natom}f", *([0.5] * 3 * natom))
    nbytes = nbytes if nbytes is not None else 7 + step % 5
    return head + struct.pack(">f6iii", 1000.0, 0, 0, 0, 10, 10, 10, 5, nbytes) + fill * nbytes \
        + b"\0" * ((4 - nbytes % 4) % 4)


@pytest.mark.parametrize("natom", [3, 128])
def test_the_helper_counts_and_cuts_xtc_frames(tmp_path, natom):
    """The frames after a checkpoint are cut from an XTC file as from a DCD one: by the frame boundaries (the
    compressed frames differ in length), including a frame an interruption cut off."""
    path = str(tmp_path / "run.xtc")
    frames = [xtc_frame(10 * (k + 1), natom) for k in range(6)]
    with open(path, "wb") as fh:
        fh.write(b"".join(frames) + frames[0][:30])  # and a frame cut off in its header
    offsets, end = H.xtc_frame_offsets(path)
    assert len(offsets) == 6 and end == sum(len(f) for f in frames)
    assert offsets == [sum(len(f) for f in frames[:k]) for k in range(6)]
    assert H.traj_frames(path) == 6 and H.xtc_frames(path) == 6
    assert H.truncate_trajectory(path, 4) == 4
    assert os.path.getsize(path) == sum(len(f) for f in frames[:4]) and H.xtc_frames(path) == 4
    assert H.truncate_xtc(path, 9) == 4  # (never more than there are)
    assert H.truncate_xtc(path, 0) == 0 and os.path.getsize(path) == 0
    assert H.xtc_frames(str(tmp_path / "missing.xtc")) == 0 and H.traj_frames(str(tmp_path / "missing.dcd")) == 0
    # a frame cut off in its coordinates is not counted either
    with open(path, "wb") as fh:
        fh.write(frames[0] + frames[1][:-3])
    assert H.xtc_frames(path) == 1
