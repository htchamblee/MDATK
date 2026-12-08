"""OpenMM · MD stages with the AMOEBA system source, without OpenMM: the options and their defaults, the ports
that follow the source, the planner checks (time steps, structures AMOEBA refuses: CH, D/L chimeras, missing
hydrogens, 5'-phosphates, residues without a template; boxes too small for the cutoffs; masks; helix restraints
found by the DISANG comments), the generated helper settings and scripts (the setup before the first stage, run
with a stand-in Python), cluster speeds of their own engine, citations, the plans structure builder ->
AMOEBA -> analysis / VMD / another AMOEBA step, and the helper's own parts that need no OpenMM: nucleotide names
of every MDATK scheme onto OpenMM's standard names, sugar hands, the PDB copy OpenMM reads, and the AMOEBA14
water parameters of Tinker's water14.prm against Laury et al.'s Table 1.  tests/test_openmm_amoeba_run.py runs
OpenMM itself."""

import math
import os
import shutil
import subprocess

import pytest

from mdatk import builder as B
from mdatk import chimera as CH
from mdatk import citations as C
from mdatk import clusters
from mdatk import pdbtools as pt
from mdatk.config import PlanNode, Project, WorkflowParams
from mdatk.workflows import TOOLS, rna
from mdatk.workflows.base import WAITING_STATUS
from mdatk.workflows.plan import Plan, add_node, connect, generate_step
from mdatk.workflows.scripts import helix_dist
from mdatk.workflows.scripts import openmm_md as H


STAMP = "20261205-1300"
TOOL = TOOLS["openmm-md"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")


@pytest.fixture(autouse=True)
def config_home(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))


def md(name, **kw):
    return dict(dict(name=name, kind="md", nstlim=1000, ntwx=500, ntwr=500, dt=0.001), **kw)


def amoeba_step(stages=None, files=None, data=None, **settings):
    """An openmm-md step (number 3) with the AMOEBA source on hand-picked files; returns (plan, resolved step)."""
    s = dict(source="amoeba", platform="CUDA")
    if stages is not None:
        s["stages"] = stages
    s.update(settings)
    node = PlanNode(id="o", tool="openmm-md", step=3, settings=TOOL.normalise(s),
                    files=files if files is not None else {"structure": "/data/rna.pdb"})
    plan = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), "/tmp/mdatk-openmm-amoeba")
    st = plan.steps["o"]
    if data is not None:  # what the structure builder reports about its PDB
        st.ctx.inputs["structure"].data.update(data)
        st.issues = TOOL.check(st.settings, st.ctx)
    return plan, st


def messages(issues, level=None):
    return [i.message for i in issues if level is None or i.level == level]


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return str(path)


def test_ion_counts_follow_openmm_s_modeller():
    """Counter-ions for the solute's charge, then the salt pairs of the ionic strength from the waters less the
    counter-ions (OpenMM's count, 55.4 M water), and two Cl- per Mg2+."""
    base = dict(salt="NaCl", ionic_strength=0.1, neutralize=True, mg_count=0)
    assert H.ion_counts(-4.0, 3000, base) == {"MG": 0, "NA": 4 + 5, "CL": 5}  # (3000 - 4) * 0.1 / 55.4 = 5.41
    assert H.ion_counts(-4.0000001, 3000, dict(base, salt="KCl", mg_count=3)) == {"MG": 3, "K": 9, "CL": 11}
    assert H.ion_counts(2.0, 1000, dict(base, ionic_strength=0.0)) == {"MG": 0, "NA": 0, "CL": 2}
    assert H.ion_counts(-4.0, 1000, dict(base, neutralize=False, ionic_strength=0.0)) == {"MG": 0, "NA": 0, "CL": 0}
    d = TOOL.defaults()
    assert (d["salt_dist"], d["ion_dist"], d["mg_solute_dist"], d["ion_seed"]) == (5.0, 6.0, 6.0, 1)


# ---------------------------------------------------------------------------------------------- options, ports
def test_amoeba_defaults_follow_the_owner_s_choices():
    d = TOOL.defaults()
    assert d["source"] == "amber"  # the fixed-charge path stays the default
    amoeba = {k: d[k] for k in ("amoeba_water", "solvate", "box_shape", "padding", "salt", "ionic_strength",
                                "neutralize", "mg_count", "polarization", "induced_eps", "elec_cutoff",
                                "vdw_cutoff", "amoeba_ewald_tol", "mts", "mts_inner")}
    assert amoeba == {"amoeba_water": "amoeba03", "solvate": True, "box_shape": "octahedron", "padding": 13.0,
                      "salt": "NaCl", "ionic_strength": 0.1, "neutralize": True, "mg_count": 0,
                      "polarization": "mutual", "induced_eps": 1e-5, "elec_cutoff": 7.0, "vdw_cutoff": 12.0,
                      "amoeba_ewald_tol": 1e-4, "mts": False, "mts_inner": "0.5"}
    opts = TOOL.flat_options()
    assert opts["box_shape"].choice_values == ["octahedron", "cube", "dodecahedron"]
    assert opts["amoeba_water"].choice_values == ["amoeba03", "amoeba14"]
    assert TOOL.section("amoeba").requires == {"source": "amoeba"}
    for key in ("cutoff", "ewald_tol", "energy_check", "dry_traj", "dry_mask"):  # Amber-only options
        assert opts[key].requires.get("source") == "amber", key
    # the stages leave the time step empty: the system's, 1 fs for AMOEBA, 2 fs with multiple time stepping
    assert [st["dt"] for st in TOOL.defaults()["stages"]] == [None] * 6
    md_stages = [st for st in TOOL.defaults()["stages"] if st["kind"] == "md"]
    amoeba = TOOL.normalise({"source": "amoeba"})
    assert {TOOL.stage_dt(amoeba, st) for st in md_stages} == {0.001}
    assert {TOOL.stage_dt(dict(amoeba, mts=True), st) for st in md_stages} == {0.002}
    assert {TOOL.stage_dt(TOOL.defaults(), st) for st in md_stages} == {0.002}
    assert TOOL.stage_dt(amoeba, dict(md_stages[0], dt=0.0005)) == 0.0005


def test_switching_to_amoeba_keeps_the_default_stages_valid():
    """The default stages, unchanged, plan without errors under AMOEBA: the empty time step becomes 1 fs."""
    _plan, st = amoeba_step(TOOL.defaults()["stages"], data={"hydrogens": True})
    assert not [i for i in st.issues if i.level == "error" and "dt" in i.message], st.issues
    runs = [r for r in TOOL.helper_settings(st.settings, st.ctx)["runs"] if r["kind"] == "md"]
    assert runs and {r["dt"] for r in runs} == {0.001}


def test_the_ports_follow_the_source():
    s = TOOL.normalise({"source": "amoeba"})
    assert [p.name for p in TOOL.input_ports(s)] == ["structure", "state", "restraints"]
    assert [p.kinds for p in TOOL.input_ports(s)] == [("pdb",), ("state",), ("dist",)]
    assert [p.name for p in TOOL.output_ports(s)] == ["system", "state", "pdb", "trajectory", "dry_pdb"]
    amber = TOOL.normalise({})
    assert [p.name for p in TOOL.input_ports(amber)] == ["topology", "coordinates", "restraints"]
    assert [p.name for p in TOOL.output_ports(amber)][:3] == ["topology", "restart", "pdb"]
    # the dry, imaged trajectory needs the parm7: no such output for AMOEBA
    s = TOOL.normalise({"source": "amoeba", "dry_traj": True})
    assert not [p for p in TOOL.output_ports(s) if p.name.startswith("dry_t")]
    from mdatk.workflows.schema import FILE_KINDS, guess_kind
    assert FILE_KINDS["state"][0] == "OpenMM state (XML)" and guess_kind("/x/a_prod_1.xml") == "state"


def test_outputs_carry_the_hands_and_the_system():
    _plan, st = amoeba_step([dict(name="min1", kind="min"), md("prod", production=True)],
                            data={"chirality": "L", "l_rna": True, "build": "helix", "hydrogens": True})
    outs = TOOL.output_values(st.settings, st.ctx)
    assert outs["system"].paths == [f"03_openmm-md/amo_03_system_{STAMP}.pdb"]
    assert outs["system"].data == {"chirality": "L", "l_rna": True, "amoeba_system": True, "box": True}
    assert outs["state"].kind == "state" and outs["state"].paths == [f"03_openmm-md/amo_03_prod_{STAMP}.xml"]
    assert outs["state"].data == {"velocities": True, "box": True, "temp0": 300.0}
    assert outs["pdb"].data["chirality"] == "L" and outs["trajectory"].kind == "dcd"
    assert "restart" not in outs and "topology" not in outs


# ---------------------------------------------------------------------------------------------- checks
def test_time_steps_of_an_amoeba_system():
    errs = messages(amoeba_step([md("eq", dt=0.002)])[1].issues, "error")
    assert "stage eq: dt = 0.002 ps: AMOEBA runs without constraints (flexible water) at 0.001 ps; 0.002 ps only " \
           "with 'Multiple time stepping' (AMOEBA section)" in errs
    _plan, st = amoeba_step([md("eq", dt=0.002)], mts=True)
    assert not messages(st.issues, "error")
    assert any("multiple time stepping: stages with dt = 0.002 ps evaluate the multipole and van der Waals forces "
               "every 2 fs and the valence terms every 0.5 fs" in m for m in messages(st.issues, "info"))
    assert "stage eq: dt = 0.003 ps: AMOEBA runs at most 2 fs (0.002 ps, with 'Multiple time stepping'), 1 fs " \
           "without" in messages(amoeba_step([md("eq", dt=0.003)], mts=True)[1].issues, "error")
    assert any("no multiple of the inner time step" in m for m in messages(
        amoeba_step([md("eq", dt=0.0015)], mts=True, mts_inner="1.0")[1].issues, "error"))
    # the fixed-charge rules do not block AMOEBA's flexible 1 fs runs (shake off, no HMR)
    _plan, st = amoeba_step([md("eq", shake=False), md("eq2", shake=True)])
    assert not messages(st.issues, "error")
    assert any("'Constrain bonds to hydrogen' and tol of stage eq2 are not used" in m for m in messages(st.issues))
    # ... and the Amber source keeps its own
    assert any("needs the bonds to hydrogen constrained" in m for m in messages(
        amoeba_step([md("eq", dt=0.002, shake=False)], source="amber",
                    files={"topology": "/x.parm7", "coordinates": "/x.rst7"})[1].issues, "error"))


def test_notes_and_warnings_of_the_amoeba_source():
    _plan, st = amoeba_step([md("eq")])
    info = messages(st.issues, "info")
    assert any("roughly an order of magnitude slower than fixed-charge MD" in m for m in info)
    assert not [m for m in messages(st.issues) if "sander" in m]
    _plan, st = amoeba_step([md("eq")], platform="CPU", amoeba_water="amoeba14", polarization="extrapolated")
    warn = messages(st.issues, "warning")
    assert any("AMOEBA on the CPU platform is for tests only" in m for m in warn)
    assert any("AMOEBA14 water with amoeba2018's ions and nucleic acids" in m for m in warn)
    assert any("extrapolated polarisation (OPT) approximates the mutual induced dipoles" in m for m in warn)
    _plan, st = amoeba_step([md("eq", ensemble="npt", ntp="2", tempi=300.0)])
    assert any("anisotropic pressure scaling deforms a truncated octahedron" in m for m in messages(st.issues))
    _plan, st = amoeba_step([md("eq", ensemble="npt", ntp="2", tempi=300.0)], box_shape="dodecahedron")
    assert any("deforms a rhombic dodecahedron" in m for m in messages(st.issues))
    _plan, st = amoeba_step([md("eq", ensemble="npt", ntp="2", tempi=300.0)], box_shape="cube")
    assert not any("anisotropic" in m for m in messages(st.issues))


def test_structures_amoeba_refuses_by_their_port_data():
    def errs(data, **kw):
        return messages(amoeba_step([md("eq")], data=data, **kw)[1].issues, "error")

    assert errs({"build": "helix", "hydrogens": True, "chirality": "L"}) == []
    assert "the structure builder writes no hydrogens with these settings: AMOEBA needs every one (tick its " \
           "'Hydrogens', or add an 'OpenMM · add hydrogens' step between them)" in errs({"build": "helix",
                                                                                         "chirality": "D"})
    assert any("D/L chimera" in m for m in errs({"build": "chimera", "chirality": "mixed", "hydrogens": True}))
    assert any("N3-protonated cytidine(s) CH" in m and "refused for now" in m
               for m in errs({"build": "helix", "hydrogens": True, "protonated_c": 2}))
    assert any("5'-phosphates" in m for m in errs({"build": "helix", "hydrogens": True, "phosphate5": True}))
    assert any("already solvated: untick 'Solvate and add ions'" in m for m in errs({"amoeba_system": True}))
    assert errs({"amoeba_system": True}, solvate=False) == []
    _plan, st = amoeba_step([md("eq")], files={"structure": "/x/sys.pdb", "state": "/x/prod.xml"})
    assert any("a starting state belongs to a solvated system" in m for m in messages(st.issues, "error"))


def test_the_structure_builder_reports_hydrogens_and_5_phosphates():
    b = TOOLS["structure-builder"]
    ctx_values = b.output_values(b.normalise({"sequence": "GGCAU", "hydrogens": True, "phosphate5": True}),
                                 _ctx())["pdb"].data
    assert ctx_values["hydrogens"] is True and ctx_values["phosphate5"] is True
    plain = b.output_values(b.normalise({"sequence": "GGCAU"}), _ctx())["pdb"].data
    assert "hydrogens" not in plain and "phosphate5" not in plain


def _ctx():
    from mdatk.workflows.base import StepContext
    return StepContext("p", 1, STAMP, "build")


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """Structures of MDATK's builder: D and L strands with hydrogens (every name scheme), without hydrogens, with
    5'-phosphates, a G·C+ Hoogsteen duplex (CH), D/L chimeras with a 3'-3' bridge and with a phosphodiester."""
    folder = tmp_path_factory.mktemp("built")
    out = {}
    for hand in ("D", "L"):
        for scheme in (None, "amber", "ccd"):
            out[(hand, scheme)] = write(folder / f"{hand}_{scheme}.pdb", B.build_helix(
                "GCAU", partner="none", chirality=hand, scheme=scheme, hydrogens=True))
    out["duplex"] = write(folder / "duplex.pdb", B.build_helix("GC", chirality="L", hydrogens=True))
    out["duplex_amber"] = write(folder / "duplex_amber.pdb", B.build_helix("GC", chirality="L", hydrogens=True,
                                                                           scheme="amber"))
    out["bare"] = write(folder / "bare.pdb", B.build_helix("GCAU", partner="none"))
    out["p5"] = write(folder / "p5.pdb", B.build_helix("GC", hydrogens=True, phosphate5=True))
    out["ch"] = write(folder / "ch.pdb", B.build_helix("GAG", pairing="hoogsteen", hydrogens=True))
    out["bridge"] = write(folder / "bridge.pdb", CH.build_chimera("D:GC 3'-3' L:GC", hydrogens=True))
    out["diester"] = write(folder / "diester.pdb", CH.build_chimera("D:GC 3'-5' L:GC", hydrogens=True))
    return out


def test_structure_files_amoeba_refuses(built):
    def issues(name, **kw):
        _plan, st = amoeba_step([md("eq")], files={"structure": built[name]}, **kw)
        return st.issues

    for key in [("D", None), ("L", None), ("L", "amber"), ("L", "ccd"), "duplex"]:
        assert not messages(issues(key), "error"), (key, messages(issues(key), "error"))
    assert any("4 L nucleotides: AMOEBA describes them with the D templates" in m
               for m in messages(issues(("L", "amber")), "info"))
    assert any("4 residue(s) without hydrogens (G A:1, C A:2, A A:3, U A:4): AMOEBA needs every hydrogen" in m
               for m in messages(issues("bare"), "error"))
    assert any("5'-phosphate on G A:1, G B:1" in m for m in messages(issues("p5"), "error"))
    assert any("N3-protonated cytidine(s) CH" in m for m in messages(issues("ch"), "error"))
    bridge = messages(issues("bridge"), "error")
    assert any("LINK record" in m and "D/L chimera" in m for m in bridge)
    assert any("chain A mixes D and L nucleotides (a D/L chimera)" in m for m in messages(issues("diester"), "error"))
    # residues without an AMOEBA template, by name
    text = open(built[("D", None)]).read().replace("  A A   3", "GTP A   3")
    other = write(os.path.join(os.path.dirname(built["bare"]), "gtp.pdb"), text)
    _plan, st = amoeba_step([md("eq")], files={"structure": other})
    assert any("amoeba2018 has no template for residue GTP" in m for m in messages(st.issues, "error"))
    # a box too small for a 14 A van der Waals cutoff: a 2-bp duplex (bounding sphere 10.9 A) with 5 A padding
    # makes an octahedron 31.8 A wide (OpenMM's Modeller: 2 r + 2 x 5 A), which takes up to sqrt(6)/6 of it
    small = messages(issues("duplex", padding=5.0, vdw_cutoff=14.0), "error")
    assert any("the octahedron box of duplex.pdb with 5 Å padding takes cutoffs up to 13.0 Å (half its smallest "
               "width), less than 14 Å" in m for m in small), small
    assert not messages(issues("duplex", padding=5.0, vdw_cutoff=14.0, box_shape="cube"), "error")
    # without solvation the structure needs its box
    assert any("has no box (CRYST1)" in m for m in messages(issues(("D", None), solvate=False), "error"))


def test_masks_of_an_amoeba_system(built):
    files = {"structure": built[("L", "amber")]}
    _plan, st = amoeba_step([dict(name="min1", kind="min", posres=True), md("eq")], files=files)
    assert "stage min1: restraint mask !:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+: 127 atoms of the structure" in \
        messages(st.issues, "info")
    _plan, st = amoeba_step([dict(name="min1", kind="min", posres=True, posres_mask=":LA,LC&!@H=")], files=files)
    assert "stage min1: restraint mask :LA,LC&!@H=: 42 atoms of the structure" in messages(st.issues, "info")
    _plan, st = amoeba_step([dict(name="min1", kind="min", posres=True, posres_mask="@%OS")], files=files)
    assert any("atom types ('@%') are not available in an AMOEBA system" in m for m in messages(st.issues, "error"))
    _plan, st = amoeba_step([dict(name="min1", kind="min", posres=True, posres_mask=":HOH")], files=files)
    assert any("selects no atom of the structure (water and ions come with the setup" in m
               for m in messages(st.issues, "warning"))
    # the dry PDB's default strip mask names the AMOEBA ions too
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    assert cfg["strip_mask"] == ":HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+"
    assert cfg["runs"][0]["posres_mask"] == ":HOH"


def test_helix_restraints_are_found_by_the_disang_comments(built, tmp_path):
    """An Amber restraint file (atom numbers of the parm7) on an AMOEBA system: the atoms come from the comments
    '# RES ATOM -- RES ATOM', with the residues counted in the structure's order."""
    structure = built["duplex_amber"]  # (L-RNA in Amber's names, as the Amber build's topology has them)
    top = H.MaskTopology.from_pdb(structure)
    pointers = [top.residue.index(r) + 1 for r in range(top.nres)]
    text = helix_dist.restraint_text(top.names, top.labels, pointers, [(1, 4, "GC"), (2, 3, "CG")],
                                     rna.HBOND_ATOMS, "r1=2.3, r2=2.7, r3=3.2, r4=3.7, rk2=10.0, rk3=10.0,")
    dist = write(tmp_path / "helix.dist", text)
    mapped = H.map_disang(H.read_disang(dist), H.disang_identities(dist), top, dist)
    assert len(mapped) == 6
    for rec, ident in zip(mapped, H.disang_identities(dist)):
        i, j = rec["iat"]
        assert (top.residue[i] + 1, top.names[i], top.residue[j] + 1, top.names[j]) == ident
    stages = [dict(name="min2", kind="min", distres=True), md("heat", distres=True)]
    _plan, st = amoeba_step(stages, files={"structure": structure, "restraints": dist})
    assert not messages(st.issues, "error")
    assert any("the atoms are found by the residue numbers and atom names of the DISANG comments" in m
               for m in messages(st.issues, "info"))
    # a DISANG file without the comments, or naming residues the structure has not, is refused
    bare = write(tmp_path / "bare.dist", "\n".join(ln for ln in text.splitlines() if not ln.startswith("#")))
    _plan, st = amoeba_step(stages, files={"structure": structure, "restraints": bare})
    assert any("6 restraints but 0 '# RES ATOM -- RES ATOM' comments" in m for m in messages(st.issues, "error"))
    wrong = write(tmp_path / "wrong.dist", text.replace("# 1 N1 -- 4 N3", "# 9 N1 -- 4 N3"))
    _plan, st = amoeba_step(stages, files={"structure": structure, "restraints": wrong})
    assert any("there is no residue 9 (4 residues)" in m for m in messages(st.issues, "error"))


# ---------------------------------------------------------------------------------------------- generated files
def generated(st):
    return {f.name: f for f in generate_step(st)}


def test_generated_scripts_and_helper_settings():
    stages = [dict(name="min1", kind="min", posres=True), md("heat", tempi=0.0, ramp=True, ramp_steps=500),
              md("eq", ensemble="npt", segments=2, dt=0.002), md("prod", ensemble="npt", production=True)]
    _plan, st = amoeba_step(stages, mts=True, mg_count=4, box_shape="cube", amoeba_water="amoeba14",
                            files={"structure": "/data/rna.pdb", "restraints": "/data/helix.dist"})
    assert not messages(st.issues, "error"), st.issues
    files = generated(st)
    main = files[f"amo_03_openmm-md_{STAMP}.sh"].content
    prod = files[f"amo_03_openmm-prod_{STAMP}.sh"].content
    helper = files[f"amo_03_openmm_{STAMP}.py"].content
    assert f"amo_03_energy_{STAMP}.mdin" not in files and "sander" not in main.lower()
    assert main.index("$HELPER setup") < main.index("$HELPER run min1")
    assert f"if finished amo_03_setup_{STAMP}.out && [ -s amo_03_system_{STAMP}.pdb ]; then" in main
    assert "$HELPER setup" not in prod and '"$PYTHON" $HELPER run prod' in prod
    assert f"amo_03_eq-002_{STAMP}.xml" in main and ".rst7" not in main + prod
    assert "OpenMM with AMOEBA (amoeba2018.xml); platform CUDA" in main
    assert "Usage: python3 THIS_SCRIPT setup | run TAG" in helper
    head = main.split("set -eo pipefail")[0]
    assert "Zhang" in head and "Laury" in head and "Ren P., Ponder" not in head  # AMOEBA14: Laury, not Ren & Ponder
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    assert cfg["source"] == "amoeba" and cfg["topology"] == f"amo_03_system_{STAMP}.pdb"
    assert cfg["coordinates"] == f"amo_03_setup_{STAMP}.xml"
    a = cfg["amoeba"]
    assert (a["structure"], a["state"], a["water"], a["box_shape"], a["mg_count"], a["mts"], a["mts_inner"]) == \
        ("/data/rna.pdb", "", "amoeba14", "cube", 4, True, 0.5)
    assert (a["elec_cutoff"], a["vdw_cutoff"], a["ewald_tol"], a["induced_eps"], a["padding"]) == \
        (7.0, 12.0, 1e-4, 1e-5, 13.0)
    # on a GPU the setup checks its energies and forces against the Reference platform (the CPU)
    assert (a["reference_check"], a["reference_tol"]) == (True, 1e-3)
    assert TOOL.amoeba_settings(dict(st.settings, platform="CPU"), st.ctx)["reference_check"] is False
    assert TOOL.amoeba_settings(dict(st.settings, reference_check=False), st.ctx)["reference_check"] is False
    opts = TOOL.flat_options()
    assert opts["reference_check"].requires == {"source": "amoeba", "platform": ("CUDA", "OpenCL")}
    runs = {r["tag"]: r for r in cfg["runs"]}
    assert runs["min1"]["input"] == f"amo_03_setup_{STAMP}.xml" and runs["min1"]["rst7"] == ""
    assert all(not r["constraints"] and r["tol"] is None for r in runs.values())
    assert runs["eq-001"]["dt"] == 0.002 and runs["heat"]["dt"] == 0.001
    assert runs["min1"]["posres_mask"] == "!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+"
    assert TOOL.finish_marks(st.settings, st.ctx)[0][0] == f"03_openmm-md/amo_03_setup_{STAMP}.out"


def test_a_step_that_continues_another_amoeba_step():
    _plan, st = amoeba_step([md("more")], solvate=False, files={"structure": "/x/sys.pdb", "state": "/x/prod.xml"})
    st.ctx.inputs["state"].data.update({"velocities": True, "box": True, "temp0": 300.0})
    st.ctx.inputs["structure"].data.update({"amoeba_system": True, "box": True})
    assert not messages(TOOL.check(st.settings, st.ctx), "error")
    assert TOOL._restart_modes(st.settings, st.ctx) == ["continue"]
    cfg = TOOL.helper_settings(st.settings, st.ctx)
    assert cfg["coordinates"] == "/x/prod.xml" and cfg["runs"][0]["input"] == "/x/prod.xml"
    assert cfg["amoeba"]["solvate"] is False and cfg["amoeba"]["mg_count"] == 0
    # without a state the setup's coordinates start it, without velocities
    _plan, st = amoeba_step([md("more")], solvate=False, files={"structure": "/x/sys.pdb"})
    assert TOOL._restart_modes(st.settings, st.ctx) == ["new"]


def fake_python(tmp_path):
    """A stand-in for the Python with OpenMM: 'setup' writes the setup log and the system PDB, 'run TAG' the run's
    log and state; calls are logged."""
    b = tmp_path / "bin"
    b.mkdir(exist_ok=True)
    py = b / "omm-python"
    py.write_text("""#!/bin/bash
[ "$1" = -c ] && exit 0
helper="$1"; cmd="$2"
echo "$cmd $3" >> "$FAKE_LOG"
base="${helper%.py}"
case "$cmd" in
  setup)
    out="${base/_openmm_/_setup_}.out"; sys="${base/_openmm_/_system_}.pdb"
    echo "END" > "$sys"; printf 'MDATK-OpenMM setup\\nMDATK-OpenMM: run finished\\n' > "$out" ;;
  run)
    run="${base/_openmm_/_${3}_}"
    echo state > "$run.xml"
    printf 'MDATK-OpenMM run %s\\nMDATK-OpenMM: run finished\\n' "$3" > "$run.out" ;;
  drypdb) echo "END" > "$4" ;;
esac
""")
    py.chmod(0o755)
    return str(py)


@needs_bash
def test_scripts_run_the_setup_once_and_resume(tmp_path, built):
    log = tmp_path / "calls.log"
    stages = [dict(name="min1", kind="min"), md("heat"), md("prod", production=True)]
    s = TOOL.normalise(dict(source="amoeba", platform="CPU", stages=stages, python=fake_python(tmp_path),
                            padding=8.0, vdw_cutoff=9.0))
    node = PlanNode(id="o", tool="openmm-md", step=3, settings=s, files={"structure": built[("L", None)]})
    plan = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    assert plan.steps["o"].ok, plan.steps["o"].issues
    plan.write()
    folder = tmp_path / "plan" / "03_openmm-md"
    main, prod = folder / f"amo_03_openmm-md_{STAMP}.sh", folder / f"amo_03_openmm-prod_{STAMP}.sh"
    env = dict(os.environ, FAKE_LOG=str(log))
    first = subprocess.run(["bash", str(main)], capture_output=True, text=True, timeout=60, env=env)
    assert first.returncode == WAITING_STATUS, first.stderr
    assert log.read_text().split("\n")[:-1] == ["setup ", "run min1", "run heat",
                                                f"drypdb amo_03_heat_{STAMP}.xml"]
    assert subprocess.run(["bash", str(prod)], capture_output=True, timeout=60, env=env).returncode == 0
    log.write_text("")
    again = subprocess.run(["bash", str(main)], capture_output=True, text=True, timeout=60, env=env)
    assert again.returncode == 0 and "setup: already finished - skipping" not in again.stdout  # (all done)
    assert "setup" not in log.read_text() and "run" not in log.read_text()
    # an unfinished setup runs again; a missing system PDB too
    (folder / f"amo_03_setup_{STAMP}.out").write_text("MDATK-OpenMM setup\n")
    for name in os.listdir(folder):
        if name.endswith(".out") and "setup" not in name:
            os.remove(folder / name)
    log.write_text("")
    subprocess.run(["bash", str(main)], capture_output=True, timeout=60, env=env)
    assert log.read_text().startswith("setup \nrun min1\n")


# ---------------------------------------------------------------------------------------------- cluster, citations
def amoeba_log(path, atoms=40000, dt=0.001, s_per_ns=3000.0, amoeba=True):
    lines = ["MDATK-OpenMM MDATK 0.1.4 run prod: Production", "MDATK-OpenMM openmm: 8.6.1"]
    if amoeba:
        lines.append("MDATK-OpenMM system: AMOEBA (amoeba2018.xml, AMOEBA03 water)")
    lines += [f"MDATK-OpenMM atoms: {atoms}", "MDATK-OpenMM platform: CUDA",
              "MDATK-OpenMM device: NVIDIA A100-SXM4-40GB", f"MDATK-OpenMM dt_ps: {dt:g}",
              f"MDATK-OpenMM speed: {86400 / s_per_ns:.3f} ns/day = {s_per_ns:.2f} s/ns (1000 steps in 3.0 s)",
              "MDATK-OpenMM: run finished"]
    path.write_text("\n".join(lines) + "\n")
    return path


def test_amoeba_speeds_are_learnt_and_used_apart(tmp_path):
    runs = tmp_path / "runs"
    runs.mkdir()
    amoeba_log(runs / "amoeba.out")
    amoeba_log(runs / "fixed.out", s_per_ns=250.0, dt=0.002, amoeba=False)
    assert clusters.parse_out(str(runs / "amoeba.out")).engine == "openmm-amoeba"
    p = clusters.ClusterProfile(name="Grace", gpu="A100")
    learnt = clusters.learn(p, [str(runs)])
    assert sorted((b.engine, b.s_per_ns) for b in learnt) == [("openmm", 250.0), ("openmm-amoeba", 3000.0)]
    assert clusters.speed(p, 40000, 0.001, "openmm-amoeba")[0] == pytest.approx(3000.0)
    assert clusters.speed(p, 40000, 0.002, "openmm")[0] == pytest.approx(250.0)
    est = clusters.estimate(p, 40000, [(1.0, 0.001)], 1, "openmm-amoeba")
    assert "OpenMM AMOEBA on NVIDIA A100-SXM4-40GB" in est.basis
    clusters.save_profiles([p])
    assert sorted(b.engine for b in clusters.find("Grace").benchmarks) == ["openmm", "openmm-amoeba"]
    s = TOOL.normalise({"source": "amoeba", "stages": [dict(name="m", kind="min"), md("prod", nstlim=10000)]})
    assert TOOL.cluster_work(s, False) == ([(0.01, 0.001)], 1, "openmm-amoeba")
    assert TOOL.cluster_work(TOOL.normalise({"stages": [md("prod", nstlim=10000)]}), False)[2] == "openmm"


def test_the_cluster_job_counts_the_atoms_of_the_amoeba_system(tmp_path):
    from mdatk.workflows import cluster
    p = clusters.ClusterProfile(name="Grace", gpu="A100", benchmarks=[clusters.Benchmark(
        "NVIDIA A100-SXM4-40GB", 2000, 0.001, 1000.0, "", "/a.out", "openmm-amoeba")])
    clusters.save_profiles([p])
    stages = [dict(name="min1", kind="min"), md("prod", nstlim=100000, production=True)]
    node = PlanNode(id="o", tool="openmm-md", step=4, settings=TOOL.normalise(dict(
        source="amoeba", stages=stages, cluster="Grace")), files={"structure": "/data/rna.pdb"})
    plan = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    notes = [i.message for i in plan.steps["o"].issues if "cluster" in i.keys]
    assert any("the system's atoms are not known until" in m for m in notes), notes
    system = tmp_path / "plan" / "04_openmm-md" / f"amo_04_system_{STAMP}.pdb"
    system.parent.mkdir(parents=True)
    system.write_text("".join(f"ATOM  {i:5d}  O   HOH W{i:4d}       0.000   0.000   0.000  1.00  0.00           O\n"
                              for i in range(1, 4001)))
    plan = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    job = cluster.job_plan(plan.steps["o"].settings, plan.steps["o"].ctx, TOOL)
    assert job.estimate is not None and "4,000 atoms, 0.1 ns at 2000.0 s/ns (OpenMM AMOEBA on" in job.estimate.basis


def test_only_what_is_used_is_cited():
    ids = TOOL.resources(TOOL.normalise({"source": "amoeba"}))
    assert ids == ["openmm", "amoeba_bio2018", "amoeba_water03"]
    assert C.keys_for(ids) == ["eastman2024openmm", "zhang2018amoeba", "shi2013amoeba", "ren2003amoeba"]
    assert TOOL.resources(TOOL.normalise({"source": "amoeba", "amoeba_water": "amoeba14"}))[-1] == "amoeba_water14"
    assert C.keys_for(["amoeba_water14"]) == ["laury2015amoeba"]
    assert "amoeba_bio2018" not in TOOL.resources(TOOL.normalise({}))
    for key, doi in (("shi2013amoeba", "10.1021/ct4003702"), ("zhang2018amoeba", "10.1021/acs.jctc.7b01169"),
                     ("ren2003amoeba", "10.1021/jp027815+"), ("laury2015amoeba", "10.1021/jp510896n")):
        ref = C.REFERENCES[key]
        assert ref.doi == doi and ref.verified.startswith("crossref:https://api.crossref.org/works/10.1021/")
    assert "2013, 9, 4046-4063" in C.REFERENCES["shi2013amoeba"].text
    assert "2018, 14, 2084-2108" in C.REFERENCES["zhang2018amoeba"].text
    assert "2003, 107, 5933-5947" in C.REFERENCES["ren2003amoeba"].text
    assert "2015, 119, 9423-9437" in C.REFERENCES["laury2015amoeba"].text


# ---------------------------------------------------------------------------------------------- plans
def test_plan_builder_to_amoeba_to_analysis_vmd_and_another_amoeba_step():
    p = Project()
    b = add_node(p.workflow, "structure-builder", settings={"sequence": "GGCAUCGAUGCC", "chirality": "L",
                                                            "hydrogens": True})
    o = add_node(p.workflow, "openmm-md", settings={"source": "amoeba", "stages": [
        dict(name="min1", kind="min", posres=True), md("heat"), md("prod", production=True)]})
    a = add_node(p.workflow, "mdatk")
    v = add_node(p.workflow, "vmd")
    again = add_node(p.workflow, "openmm-md", settings={"source": "amoeba", "solvate": False,
                                                        "stages": [md("more")]})
    amber = add_node(p.workflow, "amber-md", settings={"stages": [md("x")]})
    for src, port, dst, dport in ((b, "pdb", o, "structure"), (o, "system", a, "topology"),
                                  (o, "trajectory", a, "trajectory"), (o, "system", v, "topology"),
                                  (o, "trajectory", v, "trajectory"), (o, "system", again, "structure"),
                                  (o, "state", again, "state")):
        connect(p.workflow, src.id, port, dst.id, dport)
    plan = Plan(p.workflow, "/tmp/mdatk-openmm-amoeba-plan")
    for node in (b, o, a, v, again):
        assert not messages(plan.steps[node.id].issues, "error"), (node.tool, plan.steps[node.id].issues)
    assert plan.steps[a.id].ctx.value("topology").kind == "pdb"
    assert plan.steps[a.id].ctx.value("trajectory").kind == "dcd"
    assert plan.steps[again.id].ctx.data("structure")["chirality"] == "L"
    assert TOOL._restart_modes(plan.steps[again.id].settings, plan.steps[again.id].ctx) == ["continue"]
    vmd = [f for f in generate_step(plan.steps[v.id]) if f.name.endswith(".tcl")][0].content
    assert "_system_" in vmd and "dcd" in vmd
    # an Amber MD step cannot continue an AMOEBA state (no such input kind)
    with pytest.raises(ValueError):
        connect(p.workflow, o.id, "state", amber.id, "coordinates")
    # without the builder's hydrogens the plan says so
    b.settings["hydrogens"] = False
    plan = Plan(p.workflow, "/tmp/mdatk-openmm-amoeba-plan")
    assert any("writes no hydrogens" in m for m in messages(plan.steps[o.id].issues, "error"))


# ---------------------------------------------------------------------------------------------- the helper's own parts
def test_nucleotide_names_of_every_scheme_map_onto_openmm_s_standard_names():
    seen = 0
    for sugar, bases in (("rna", "ACGU"), ("dna", "ACGT")):
        for base in bases:
            for hand in ("D", "L"):
                for terminal in ("", "5", "3", "N"):
                    for scheme in ("amber", "ccd", "rosetta", "pdb", "standard"):
                        name = pt.scheme_name(base, hand, terminal, scheme, sugar)
                        got = H.nucleotide_name(name)
                        ref = pt.parse_residue_name(name)
                        assert got is not None and got[0] == ("D" + base if sugar == "dna" else base), name
                        assert got[1] == ref.sugar and got[2] == ref.chirality, name
                        seen += 1
    assert seen == 2 * 4 * 2 * 4 * 5
    for name in ("RA5", "RAN", "A3", "LA5", "0G3", "0A", "LDA", "0DT", "DT5", "T"):
        assert H.nucleotide_name(name) is not None, name
    assert H.nucleotide_name("CH") is None and H.nucleotide_name("HOH") is None and H.nucleotide_name("MG") is None


def test_hands_and_the_copy_openmm_reads(built):
    for key in [("D", None), ("L", None), ("L", "amber"), ("L", "ccd"), "duplex"]:
        atoms = H.read_pdb_atoms(built[key])
        residues = H.structure_residues(atoms)
        struct = pt.read_pdb(built[key])
        pt.assign_chirality(struct)
        assert [r["hand"] for r in residues] == [r.chirality for r in struct.residues()], key
        text = H.standard_pdb_text(atoms, residues)
        lines = [ln for ln in text.splitlines() if ln.startswith(("ATOM", "HETATM"))]
        assert len(lines) == len(atoms)
        assert {ln[17:20].strip() for ln in lines} <= {"A", "C", "G", "U"}
        for ln, a in zip(lines, atoms):  # only the residue name changes
            assert ln[:17] == a["line"][:17] and ln[20:54] == a["line"][20:54]
        assert text.count("TER") == len({a["chain"] for a in atoms})
    # 0DA's CCD atom names become the standard ones in the copy (kept in every output)
    dna = B.build_helix("ACGT", partner="none", chirality="L", na="dna", hydrogens=True, scheme="ccd")
    path = write(os.path.join(os.path.dirname(built["bare"]), "ldna.pdb"), dna)
    atoms = H.read_pdb_atoms(path)
    assert "N9A" in {a["name"] for a in atoms}
    text = H.standard_pdb_text(atoms, H.structure_residues(atoms))
    assert " N9 " in text and "N9A" not in text and " DA " in text


# Laury, Wang, Pande, Head-Gordon and Ponder, J. Phys. Chem. B 2015, 119, 9423-9437 (doi:10.1021/jp510896n),
# Table 1 ("AMOEBA Water Parameters for the AMOEBA03 and Revised AMOEBA14 Water Models"), transcribed from the article
# (read 2026-12-08), not from a parameter file (MDATK-BUG-142).  Units as the table gives them: monopole e, dipole
# e bohr, quadrupole e bohr^2 (traceless: the XX, YY and ZZ of each atom sum to zero), polarizability A^3 (the table
# writes A), damping factor 0.39 for both, van der Waals "diameter" in A (R0 of the buffered 14-7 term, eq 5: the
# minimum-energy distance) and epsilon in kcal/mol, H reduction factor, bond length A and force constant
# kcal/mol/A^2, angle degree and kcal/mol/rad^2, Urey-Bradley length A and force constant kcal/mol/A^2.  Components
# the table does not list are zero.  The local frames are the prm's (O: bisector of the two H; H: z to O, x to the
# other H); test_laury_table_1_s_conventions checks them, and the quadrupole convention, against the paper's Table 2
LAURY_TABLE_1 = {
    "O": {"q": -0.42616, "dipole": (0.0, 0.0, 0.06251), "quadrupole": {"xx": 0.17576, "yy": -0.23160, "zz": 0.05584,
                                                                      "xy": 0.0, "xz": 0.0, "yz": 0.0},
          "alpha": 0.920, "thole": 0.39, "r0": 3.5791, "eps": 0.1512, "reduction": 0.0},
    "H": {"q": 0.21308, "dipole": (-0.10117, 0.0, -0.27171), "quadrupole": {"xx": 0.12283, "yy": 0.08950,
                                                                           "zz": -0.21233, "xz": -0.06989,
                                                                           "xy": 0.0, "yz": 0.0},
          "alpha": 0.539, "thole": 0.39, "r0": 2.1176, "eps": 0.0105, "reduction": 0.8028},
    "bond": (556.82, 0.9565), "angle": (48.98, 107.91), "ureybrad": (-8.62, 1.5467)}
# the same table's AMOEBA03 column (bond, angle and Urey-Bradley as revised in 2013, the table's footnote a)
LAURY_TABLE_1_AMOEBA03 = {
    "O": {"q": -0.51966, "dipole": (0.0, 0.0, 0.14279), "quadrupole": {"xx": 0.37928, "yy": -0.41809, "zz": 0.03881,
                                                                      "xy": 0.0, "xz": 0.0, "yz": 0.0}},
    "H": {"q": 0.25983, "dipole": (-0.03859, 0.0, -0.05818), "quadrupole": {"xx": -0.03673, "yy": -0.10739,
                                                                           "zz": 0.14412, "xz": -0.00203,
                                                                           "xy": 0.0, "yz": 0.0}},
    "bond": (556.85, 0.9572), "angle": (48.7, 108.5)}
# Table 2: the gas-phase multipoles of the AMOEBA03 model (dipole D; traceless quadrupole D A, x in the plane, y out of
# it, z along the C2 axis).  Its AMOEBA14 column (1.808 D; 2.626, -2.178, -0.045) is not traceless (a misprint, and
# at a geometry the paper does not give: no rigid geometry reproduces it), so it is not used
LAURY_TABLE_2_AMOEBA03 = {"dipole": 1.771, "quadrupole": (2.502, -2.168, -0.334)}


def _water_moments(table, masses=(15.995, 1.008)):
    """Dipole (D) and traceless Buckingham quadrupole (D A) about the centre of mass of one water with ``table``'s
    multipoles at its equilibrium bond length and angle, the atomic quadrupoles added as they stand."""
    import numpy as np

    bohr, debye = 0.52917720859, 4.80320  # A; D per e A
    b0, deg = table["bond"][1], table["angle"][1]
    half = math.radians(deg) / 2
    o = np.zeros(3)
    h1, h2 = np.array([b0 * math.sin(half), 0.0, b0 * math.cos(half)]), np.array([-b0 * math.sin(half), 0.0,
                                                                                    b0 * math.cos(half)])
    com = (masses[0] * o + masses[1] * (h1 + h2)) / (masses[0] + 2 * masses[1])

    def frame(z, x):
        z = z / np.linalg.norm(z)
        x = x - z * (x @ z)
        x = x / np.linalg.norm(x)
        return np.array([x, np.cross(z, x), z])

    u1, u2 = h1 / b0, h2 / b0
    sites = [("O", o, frame(u1 + u2, u2)), ("H", h1, frame(o - h1, h2 - h1)), ("H", h2, frame(o - h2, h1 - h2))]
    mu, theta = np.zeros(3), np.zeros((3, 3))
    for el, r, axes in sites:
        p = table[el]
        quad = p["quadrupole"]
        local = np.array([[quad["xx"], quad["xy"], quad["xz"]], [quad["xy"], quad["yy"], quad["yz"]],
                          [quad["xz"], quad["yz"], quad["zz"]]])
        d = axes.T @ (np.array(p["dipole"]) * bohr)
        rr = r - com
        mu += p["q"] * rr + d
        theta += (p["q"] * (1.5 * np.outer(rr, rr) - 0.5 * (rr @ rr) * np.eye(3))
                  + 1.5 * (np.outer(d, rr) + np.outer(rr, d)) - (d @ rr) * np.eye(3)
                  + axes.T @ (local * bohr ** 2) @ axes)
    return float(np.linalg.norm(mu)) * debye, [float(x) * debye for x in np.diag(theta)]


def test_laury_table_1_s_conventions():
    """The paper's own check of its numbers: Table 1's AMOEBA03 multipoles, in the prm's local frames, give Table 2's
    AMOEBA03 dipole and quadrupole when the atomic quadrupoles are traceless Buckingham quadrupoles added as they stand
    (a third of them, or three times them, misses by 0.3 D A and more).  So the table's (and water14.prm's) numbers are
    Buckingham quadrupoles in e bohr^2, and OpenMM takes a third of them in nm^2 (water_parameters; amoeba2018.xml's
    AMOEBA03 water, converted from amoebabio18.prm, shows the same third: tests/test_openmm_amoeba_run.py)."""
    pytest.importorskip("numpy")
    dipole, quad = _water_moments(LAURY_TABLE_1_AMOEBA03)
    assert dipole == pytest.approx(LAURY_TABLE_2_AMOEBA03["dipole"], abs=0.002)
    assert quad == pytest.approx(LAURY_TABLE_2_AMOEBA03["quadrupole"], abs=0.01)  # (three decimals, constants)
    third = dict(LAURY_TABLE_1_AMOEBA03, **{el: dict(LAURY_TABLE_1_AMOEBA03[el], quadrupole={
        k: v / 3 for k, v in LAURY_TABLE_1_AMOEBA03[el]["quadrupole"].items()}) for el in ("O", "H")})
    assert max(abs(a - b) for a, b in zip(_water_moments(third)[1], LAURY_TABLE_2_AMOEBA03["quadrupole"])) > 0.3
    for el in ("O", "H"):  # traceless, as the table gives them
        q = LAURY_TABLE_1[el]["quadrupole"]
        assert q["xx"] + q["yy"] + q["zz"] == pytest.approx(0.0, abs=1e-12)


def test_laury_s_functional_form_is_amoeba2018_s():
    """The paper's eqs 2-5 (bond anharmonicity -2.55 / 3.793125 per A, angle terms -0.014, 5.6e-5, -7.0e-7, 2.2e-8 per
    degree, harmonic Urey-Bradley, buffered 14-7 van der Waals with R the minimum-energy diameter) are the global
    settings of amoeba2018.xml (amoebabio18's), which the OpenMM step keeps for AMOEBA14 water (set_water changes only
    the water's own parameters)."""
    app = pytest.importorskip("openmm.app")
    import xml.etree.ElementTree as ET

    root = ET.parse(os.path.join(os.path.dirname(app.__file__), "data", "amoeba2018.xml")).getroot()
    bond, angle = root.find("AmoebaBondForce").attrib, root.find("AmoebaAngleForce").attrib
    vdw, ub = root.find("AmoebaVdwForce").attrib, root.find("AmoebaUreyBradleyForce").attrib
    assert float(bond["bond-cubic"]) == pytest.approx(-2.55 * 10) and float(bond["bond-quartic"]) == \
        pytest.approx(3.793125 * 100)  # per nm, per nm^2
    assert [float(angle[k]) for k in ("angle-cubic", "angle-quartic", "angle-pentic", "angle-sextic")] == \
        pytest.approx([-0.014, 5.6e-5, -7.0e-7, 2.2e-8])
    assert (vdw["type"], vdw["radiustype"], vdw["radiussize"]) == ("BUFFERED-14-7", "R-MIN", "DIAMETER")
    assert float(ub["cubic"]) == 0.0 and float(ub["quartic"]) == 0.0


def test_amoeba14_parameters_are_laury_s_table_1():
    w = H.tinker_water(H.WATER14_PRM)
    for el in ("O", "H"):
        ref, got = LAURY_TABLE_1[el], w[el]
        q, dx, dy, dz, qxx, qyx, qyy, qzx, qzy, qzz = got["multipole"]
        assert q == ref["q"] and (dx, dy, dz) == ref["dipole"]
        assert {"xx": qxx, "yy": qyy, "zz": qzz, "xy": qyx, "xz": qzx, "yz": qzy} == ref["quadrupole"]
        assert qxx + qyy + qzz == pytest.approx(0.0, abs=1e-12)  # traceless
        assert got["polarize"] == (ref["alpha"], ref["thole"])
        assert (got["radius"], got["epsilon"], got["reduction"]) == (ref["r0"], ref["eps"], ref["reduction"])
    assert (w["bond"], w["angle"], w["ureybrad"]) == (LAURY_TABLE_1["bond"], LAURY_TABLE_1["angle"],
                                                       LAURY_TABLE_1["ureybrad"])
    assert (w["O"]["mass"], w["H"]["mass"]) == (15.995, 1.008)
    # OpenMM's units and conventions (tests/test_openmm_amoeba_run.py checks them against amoeba2018.xml's
    # AMOEBA03 water, converted the same way from amoebabio18.prm)
    p = H.water_parameters(w)
    bohr = 0.052917720859
    assert p["O"]["sigma"] == pytest.approx(0.35791 / 2) and p["O"]["epsilon"] == pytest.approx(0.1512 * 4.184)
    assert p["H"]["sigma"] == pytest.approx(0.21176 / 2) and p["H"]["reduction"] == 0.8028
    assert p["O"]["dipole"] == pytest.approx([0.0, 0.0, 0.06251 * bohr])
    assert p["H"]["quadrupole"] == pytest.approx([x * bohr ** 2 / 3 for x in (0.12283, 0.0, -0.06989, 0.0, 0.08950,
                                                                              0.0, -0.06989, 0.0, -0.21233)])
    assert p["O"]["polarity"] == pytest.approx(0.92e-3) and p["O"]["damping"] == pytest.approx(0.92e-3 ** (1 / 6))
    assert p["bond"] == pytest.approx((0.09565, 556.82 * 418.4))
    assert p["angle"] == pytest.approx((107.91, 48.98 * 4.184 * (math.pi / 180) ** 2))
    assert p["ureybrad"] == pytest.approx((0.15467, 2 * -8.62 * 418.4))


def test_the_helper_s_mask_topology_of_a_pdb(built):
    top = H.MaskTopology.from_pdb(built[("L", "amber")])
    assert top.labels == ["LG5", "LC", "LA", "LU3"] and top.nres == 4 and not top.typed
    assert len(H.mask_select(":LA", top)) == 33 and len(H.mask_select("@/P", top)) == 3
    assert H.mask_select(":2@P", top) == [top.residue.index(1)]
    with pytest.raises(H.RunError, match="atom types"):
        H.mask_select("@%OS", top)
