"""OpenMM · MD stages in implicit solvent, with the AMOEBA ions and with XTC trajectories, run with OpenMM itself
(skipped without it) on the CPU and Reference platforms with tiny systems:

- generalized Born on a dry Amber topology (tests/data/openmm/rna_gb: the 2-bp duplex of rna_tip3p without water
  and ions, no box, mbondi3 radii, made with ParmEd 4.3 from rna_tip3p: strip, box None, changeRadii mbondi3):
  every stage kind through the generated scripts, the energy-term log with EGB, no box in any output; each model
  against OpenMM's own implicit-solvent files for the same RNA; GBn2's nucleic-acid parameters for every MDATK name
  (5' / 3' ends, L residues) and the same GB energy and mirrored forces for a mirrored strand with L names; the
  topology's off-diagonal Lennard-Jones pairs and 12-6-4 terms beside the GB force (a hand sum);
- AMOEBA in generalized Kirkwood: an L strand through the generated scripts (2 fs multiple time stepping, the
  continuum in the slow group), a D strand and its mirror image with the same energy and mirrored forces, GK in the
  multipoles' force group, the GPU check against the Reference platform;
- every monovalent salt and divalent ion of amoeba2018 placed and matched by its template, Sr2+ / Ba2+ refused,
  naming the version, by an OpenMM before 8.4;
- XTC frames written, read back by MDATK's loader, and an interrupted run continued from its checkpoint without a
  frame twice; a clear stop on an OpenMM without XTC."""

import math
import os
import shutil
import signal
import subprocess
import sys
import time
import warnings

import numpy as np
import pytest

openmm = pytest.importorskip("openmm")
from openmm import app, unit  # noqa: E402

from mdatk import builder as B  # noqa: E402
from mdatk import clusters  # noqa: E402
from mdatk import pdbtools as pt  # noqa: E402
from mdatk.config import PlanNode, WorkflowParams  # noqa: E402
from mdatk.workflows import TOOLS  # noqa: E402
from mdatk.workflows.base import WAITING_STATUS  # noqa: E402
from mdatk.workflows.plan import Plan  # noqa: E402
from mdatk.workflows.scripts import openmm_md as H  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import openmm_system as S  # noqa: E402
from test_openmm_run import disang  # noqa: E402

STAMP = "20261207-1000"
TOOL = TOOLS["openmm-md"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")
REFERENCE = openmm.Platform.getPlatformByName("Reference")
VERSION = tuple(int(x) for x in openmm.__version__.split(".")[:2])


def md(name, **kw):
    return dict(dict(name=name, kind="md", nstlim=40, ntwx=0, ntwr=20, ntpr=20), **kw)


def write_plan(tmp_path, files, stages, **settings):
    s = dict(platform="CPU", threads=2, python=sys.executable, stages=stages)
    s.update(settings)
    bad = []
    node = PlanNode(id="o", tool="openmm-md", step=2, settings=TOOL.normalise(s, bad), files=files)
    assert not bad, bad
    plan = Plan(WorkflowParams(project_name="imp", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    errors = [i for i in plan.steps["o"].issues if i.level == "error"]
    assert not errors, errors
    plan.write()
    return plan, tmp_path / "plan" / "02_openmm-md"


def name(folder, tag, ext):
    return str(folder / f"imp_02_{tag}_{STAMP}.{ext}")


def bash(script, timeout=1800):
    return subprocess.run(["bash", str(script)], capture_output=True, text=True, timeout=timeout)


def log_of(folder, tag):
    with open(name(folder, tag, "out"), encoding="utf-8") as fh:
        return fh.read()


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return str(path)


def gb_cfg(top, **gb):
    return {"source": "amber", "solvent": "implicit", "topology": top, "platform": "Reference",
            "precision": "double", "cutoff": 9.0, "ewald_tol": 5e-4,
            "gb": dict(dict(model="GBn2", salt=0.0, solute_dielectric=1.0, solvent_dielectric=78.5, sa=False,
                            nonbonded="NoCutoff", cutoff=20.0), **gb)}


def group_energy(system, positions, kinds):
    """kcal/mol of the forces of ``kinds`` (class names) of ``system`` at ``positions`` (nm), Reference platform."""
    for k, f in enumerate(system.getForces()):
        f.setForceGroup(1 if type(f).__name__ in kinds else 0)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), REFERENCE)
    ctx.setPositions(positions)
    st = ctx.getState(getEnergy=True, getForces=True, groups={1})
    return (st.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole),
            np.array(st.getForces(asNumpy=True).value_in_unit(unit.kilocalorie_per_mole / unit.angstrom)))


# ---------------------------------------------------------------------------------------------- generalized Born
@needs_bash
def test_generalized_born_stages_run_through_the_generated_scripts(tmp_path):
    top, crd = S.fixture("rna_gb", tmp_path)
    dist = disang(top, str(tmp_path / "helix.dist"))
    stages = [dict(name="min1", kind="min", maxcyc=50, posres=True, ntpr=10),
              dict(name="min2", kind="min", maxcyc=50, distres=True),
              md("heat", tempi=0.0, temp0=300.0, ramp=True, ramp_steps=30, distres=True),
              md("eq", posres=True, posres_wt=1.0, distres=True, iwrap=True),
              md("prod", nstlim=60, ntwx=20, ntwr=20, production=True, segments=2)]
    plan, folder = write_plan(tmp_path, {"topology": top, "coordinates": crd, "restraints": dist}, stages,
                              solvent="implicit", gb_salt=0.15)
    assert not [i for i in plan.steps["o"].issues if "radii" in i.message and i.level != "info"]
    first = bash(folder / f"imp_02_openmm-md_{STAMP}.sh")
    assert first.returncode == WAITING_STATUS, first.stdout[-3000:] + first.stderr[-3000:]
    assert bash(folder / f"imp_02_openmm-prod_{STAMP}.sh").returncode == 0
    done = bash(folder / f"imp_02_openmm-md_{STAMP}.sh")
    assert done.returncode == 0, done.stderr
    for tag in ("min1", "min2", "heat", "eq", "prod-001", "prod-002"):
        text = log_of(folder, tag)
        assert text.rstrip().endswith(H.FINISHED), tag
        assert "MDATK-OpenMM system: Amber topology, generalized Born implicit solvent (GBn2 = Amber igb=8)" in text
        assert ("MDATK-OpenMM implicit solvent: GBn2 (igb=8), the topology's radii mbondi3 (the model's: mbondi3), "
                "salt 0.15 M (kappa 0.92940/nm, as sander computes it), dielectric 1 inside, 78.5 outside, no "
                "surface-area term; 4 nucleotides under their standard names") in text
        assert "MDATK-OpenMM cutoff: none, no periodic box" in text and "MDATK-OpenMM atoms: 128" in text
        assert "MDATK-OpenMM energy CustomGBForce:" in text
        assert "Non-optimal GB parameters" not in text  # mbondi3 radii for GBn2: OpenMM's own
    assert "positional restraints: 128 atoms (!:WAT,HOH,Na+,Cl-,K+,MG)" in log_of(folder, "min1")
    assert "distance restraints: 6 from" in log_of(folder, "heat")
    assert "constraints: HBonds, rigid water" in log_of(folder, "heat")
    # the energy reports have no volume or density (no box)
    report = [ln.split() for ln in log_of(folder, "prod-001").splitlines()
              if ln.startswith("MDATK-OpenMM report:") and "time" not in ln]
    assert report and all(len(r) == 9 for r in report) and all(np.isfinite(float(r[4])) for r in report)
    # the energy check logs EGB (sander is not here to compare)
    energy = open(name(folder, "energy", "log")).read()
    assert "MDATK-OpenMM energy EGB:" in energy and "OpenMM only" in energy
    mdin = open(name(folder, "energy", "mdin")).read()
    assert "igb=8" in mdin and "saltcon=0.15," in mdin
    # no box in the outputs: rst7, final PDB, dry PDB; the trajectory with the parm7 through MDATK's loader
    xyz, vel, box = H.read_coordinates(name(folder, "prod-002", "rst7"), 128)
    assert box is None and vel is not None
    assert app.AmberInpcrdFile(name(folder, "prod-002", "rst7")).boxVectors is None
    final = app.PDBFile(name(folder, "final", "pdb"))
    assert final.topology.getPeriodicBoxVectors() is None
    assert not [ln for ln in open(name(folder, "final", "pdb")) if ln.startswith("CRYST1")]
    from mdatk.io.loader import load_universe
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = load_universe(top, [name(folder, "prod-001", "dcd"), name(folder, "prod-002", "dcd")])
    assert len(u.trajectory) == 6 and u.atoms.n_atoms == 128
    for value in plan.steps["o"].outputs.values():
        for path in value.paths:
            assert os.path.isfile(plan.node_path(path) if not os.path.isabs(path) else path), path
    # its GPU speeds would be learnt apart: engine openmm-gb
    text = log_of(folder, "prod-001")
    gpu = clusters.parse_openmm_log(text.replace("platform: CPU", "platform: CUDA"), name(folder, "prod-001", "out"))
    assert (gpu.atoms, gpu.engine) == (128, "openmm-gb")


def test_each_model_is_openmm_s_own_for_the_same_rna(tmp_path):
    """The helper's system from the parm7 (mbondi3 radii, the same as mbondi2 for RNA) against OpenMM's own
    implicit-solvent files (amber14/RNA.OL3.xml with implicit/<model>.xml, whose radii are the model's): the same
    generalized Born energy, with salt and the ACE term; HCT and GBn, made for other radii, differ and the run's log
    says so (OpenMM's note)."""
    top, crd = S.fixture("rna_gb", tmp_path)
    prmtop = app.AmberPrmtopFile(top)
    positions = app.AmberInpcrdFile(crd).positions
    for model, xml in (("GBn2", "gbn2"), ("OBC2", "obc2"), ("OBC1", "obc1"), ("GBn", "gbn"), ("HCT", "hct")):
        log = tmp_path / f"{model}.log"
        with open(log, "w") as fh:
            ours = H.build_system(gb_cfg(top, model=model, salt=0.15, sa=True), prmtop, False, False, log=fh)
        kappa = H.sander_kappa(0.15)
        theirs = app.ForceField("amber14/RNA.OL3.xml", f"implicit/{xml}.xml").createSystem(
            prmtop.topology, nonbondedMethod=app.NoCutoff, constraints=None, implicitSolventKappa=kappa)
        e1 = group_energy(ours, positions, H.GB_FORCES)[0]
        e2 = group_energy(theirs, positions, H.GB_FORCES)[0]
        note = "Non-optimal GB parameters detected for GB model" in log.read_text()
        if model in ("GBn2", "OBC2", "OBC1"):
            assert abs(e1 - e2) < 1e-4 and not note, (model, e1, e2)
        else:
            assert abs(e1 - e2) > 0.5 and note, (model, e1, e2)
    # without salt and ACE (the energy check's system): OBC2 is OpenMM's GBSAOBCForce
    system = H.build_system(gb_cfg(top, model="OBC2"), prmtop, False, False, energy_only=True)
    assert "GBSAOBCForce" in {type(f).__name__ for f in system.getForces()}


def test_gbn2_gives_every_nucleotide_name_the_nucleic_acid_parameters(tmp_path):
    """OpenMM's GBn2 takes the nucleic-acid parameters for residues named A, C, G, U (DA ...) only (AmberPrmtopFile
    reads Amber's D end names G5, C3 as G, C itself); the helper reads the L names (and RA ..., AN) under the
    standard ones too, so the energy is the same for every scheme, and the names are put back.  Without that, the L
    residues would take the protein parameters."""
    top, crd = S.fixture("rna_gb", tmp_path)
    positions = app.AmberInpcrdFile(crd).positions
    energies = {}
    for scheme, labels in (("std", ["G", "C", "G", "C"]), ("amber", ["G5", "C3", "G5", "C3"]),
                           ("L", ["LG5", "LC3", "LG5", "LC3"]), ("RNA", ["RG5", "RC3", "RG", "RC"])):
        path = str(tmp_path / f"{scheme}.parm7")
        S.rewrite(top, path, {"RESIDUE_LABEL": ("a", labels)})
        prmtop = app.AmberPrmtopFile(path)
        read = [r.name for r in prmtop.topology.residues()]
        system = H.build_system(gb_cfg(path), prmtop, False, False)
        energies[scheme] = group_energy(system, positions, H.GB_FORCES)[0]
        assert [r.name for r in prmtop.topology.residues()] == read  # (the names as OpenMM read them, put back)
        if scheme == "L":  # OpenMM alone: the L residues as protein
            assert read == labels
            plain = prmtop.createSystem(implicitSolvent=app.GBn2, gbsaModel=None)
            energies["openmm alone"] = group_energy(plain, positions, H.GB_FORCES)[0]
    assert max(energies[k] for k in ("std", "amber", "L", "RNA")) - min(
        energies[k] for k in ("std", "amber", "L", "RNA")) < 1e-6, energies
    assert abs(energies["openmm alone"] - energies["std"]) > 0.5, energies


def test_a_mirrored_strand_with_l_names_has_the_same_gb_energy_and_mirrored_forces(tmp_path):
    """Generalized Born takes scalars per atom (charge, radius, screening) and distances: the mirror image of the
    duplex (z -> -z) under L names has the same GB energy and mirrored GB forces, in every model."""
    top, crd = S.fixture("rna_gb", tmp_path)
    lnames = str(tmp_path / "L.parm7")
    S.rewrite(top, lnames, {"RESIDUE_LABEL": ("a", ["LG5", "LC3", "LG5", "LC3"])})
    pos = np.array(app.AmberInpcrdFile(crd).positions.value_in_unit(unit.nanometer))
    mirror = pos * np.array([1.0, 1.0, -1.0])
    for model in ("GBn2", "OBC2", "GBn"):
        e_d, f_d = group_energy(H.build_system(gb_cfg(top, model=model, salt=0.1), app.AmberPrmtopFile(top), False,
                                               False), pos, H.GB_FORCES)
        e_l, f_l = group_energy(H.build_system(gb_cfg(lnames, model=model, salt=0.1), app.AmberPrmtopFile(lnames),
                                               False, False), mirror, H.GB_FORCES)
        assert abs(e_l - e_d) < 1e-8 and np.abs(f_l - f_d * np.array([1.0, 1.0, -1.0])).max() < 1e-7, model


def test_off_diagonal_pairs_and_12_6_4_terms_stay_beside_the_gb_force(tmp_path):
    """An NBfix19-like pair (2'-OH hydrogens HO with the phosphate / carbonyl oxygens' Lennard-Jones type, which
    tleap merged for O2 and O) and a 12-6-4 C term for it on the dry topology: OpenMM keeps them in a
    CustomNonbondedForce next to the generalized Born force (no cutoff), the van der Waals energy changes by the
    hand sum over those pairs (none of them excluded or 1-4) and the GB energy not at all; MD runs."""
    top, crd = S.fixture("rna_gb", tmp_path)
    s = S.sections_of(top)
    o2 = s["ATOM_TYPE_INDEX"][s["AMBER_ATOM_TYPE"].index("O2")]
    nb = s["ATOM_TYPE_INDEX"][s["AMBER_ATOM_TYPE"].index("HO")]
    a0, b0 = S.lj_pair(top, o2, nb)
    nbfix = str(tmp_path / "nbfix.parm7")
    a1, b1 = S.set_lj_pair(top, nbfix, o2, nb, 2.73, 0.01)
    c4 = str(tmp_path / "c4.parm7")
    S.set_lj_pair(top, c4, o2, nb, 2.73, 0.01, ccoef=20.0)
    base = H.energy_terms(gb_cfg(top), crd)["terms"]
    mod = H.energy_terms(gb_cfg(nbfix), crd)["terms"]
    with_c = H.energy_terms(gb_cfg(c4), crd)
    assert {"CustomNonbondedForce", "CustomGBForce", "NonbondedForce"} <= set(with_c["forces"])
    with_c = with_c["terms"]
    xyz = np.array(H.read_coordinates(crd, 128)[0])
    first = [i for i, t in enumerate(s["ATOM_TYPE_INDEX"]) if t == o2]
    second = [j for j, t in enumerate(s["ATOM_TYPE_INDEX"]) if t == nb]
    assert len(first) == 8 and len(second) == 8
    excluded = set()
    counts, listed = s["NUMBER_EXCLUDED_ATOMS"], s["EXCLUDED_ATOMS_LIST"]
    k = 0
    for i, n in enumerate(counts):
        for j in listed[k:k + n]:
            if j > 0:
                excluded.add((min(i, j - 1), max(i, j - 1)))
        k += n
    assert not [(i, j) for i in first for j in second if (min(i, j), max(i, j)) in excluded]
    r = np.sqrt(((xyz[first][:, None, :] - xyz[second][None, :, :]) ** 2).sum(-1)).ravel()
    want = np.sum((a1 - a0) / r ** 12 - (b1 - b0) / r ** 6)
    assert abs(want) > 1e-3
    assert mod["VDW"] - base["VDW"] == pytest.approx(want, abs=1e-5)
    assert with_c["VDW"] - mod["VDW"] == pytest.approx(-np.sum(20.0 / r ** 4), abs=1e-5)
    for key in ("BOND", "ANGLE", "DIHED", "ELECT", "EGB"):
        assert mod[key] == pytest.approx(base[key], abs=1e-6) and with_c[key] == pytest.approx(base[key], abs=1e-6)
    # and the same pairs with a cutoff (CutoffNonPeriodic) run in MD
    prmtop = app.AmberPrmtopFile(c4)
    system = H.build_system(gb_cfg(c4, nonbonded="CutoffNonPeriodic", cutoff=15.0, salt=0.1), prmtop, True, True)
    custom = [f for f in system.getForces() if isinstance(f, openmm.CustomNonbondedForce)]
    assert custom and custom[0].getNonbondedMethod() == openmm.CustomNonbondedForce.CutoffNonPeriodic
    integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picosecond)
    ctx = openmm.Context(system, integ, openmm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(app.AmberInpcrdFile(crd).positions)
    openmm.LocalEnergyMinimizer.minimize(ctx, 10.0, 50)
    integ.step(50)
    assert math.isfinite(ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole))


def test_the_energy_check_writes_egb_for_the_sander_comparison(tmp_path, capsys):
    top, crd = S.fixture("rna_gb", tmp_path)
    cfg = dict(gb_cfg(top, salt=0.1), coordinates=crd, energy={"json": str(tmp_path / "e.json")})
    assert H.energy_command(cfg) == 0
    out = capsys.readouterr().out
    assert "implicit solvent: GBn2 (igb=8), no cutoff, no surface-area term (as sander's single point" in out
    import json
    result = json.load(open(tmp_path / "e.json"))
    assert result["gb"] == {"model": "GBn2", "igb": 8, "l_nucleotides": []}
    terms = result["terms"]
    assert abs(sum(terms.values()) - result["total"]) < 1e-9 and terms["EGB"] < -100
    # a sander output with the same terms passes; EGB off by 1 % does not
    mdout = tmp_path / "gb.mdout"

    def sander(egb):
        mdout.write_text("\n".join([
            "   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER",
            "      1      -8.1043E+02     1.2345E+01     5.4321E+01     O3'        12", "",
            f" BOND    = {terms['BOND']:13.4f}  ANGLE   = {terms['ANGLE']:13.4f}  DIHED      = {terms['DIHED']:13.4f}",
            f" VDWAALS = {terms['VDW']:13.4f}  EEL     = {terms['ELECT']:13.4f}  EGB        = {egb:13.4f}",
            " 1-4 VDW =        0.0000  1-4 EEL =        0.0000  RESTRAINT  =        0.0000", ""]))
        return str(mdout)

    assert H.compare_command(cfg, sander(terms["EGB"])) == 0
    assert H.compare_command(cfg, sander(terms["EGB"] * 1.01)) == 1


# ---------------------------------------------------------------------------------------------- generalized Kirkwood
def mirrored(path, target):
    """The mirror image of a PDB (z -> -z) with its nucleotides renamed to L (MDATK's Amber L names)."""
    lines = []
    for ln in open(path):
        if ln.startswith(("ATOM", "HETATM")):
            nt = pt.parse_residue_name(ln[17:20])
            new = pt.scheme_name(nt.base, "L", nt.terminal, "amber") if nt else ln[17:20].strip()
            z = -float(ln[46:54])
            ln = f"{ln[:17]}{new:>3s}{ln[20:46]}{z:8.3f}{ln[54:]}"
        lines.append(ln)
    return write(target, "".join(lines))


def hands(path):
    struct = pt.read_pdb(path)
    pt.assign_chirality(struct)
    return [(r.name.strip(), r.chirality) for r in struct.residues() if pt.nucleotide(r)]


class _Ctx:
    def inp(self, port):
        return ""

    def name(self, tag, ext=""):
        return f"{tag}.{ext}"


def gk_cfg(**kw):
    a = TOOL.amoeba_settings(TOOL.normalise({"source": "amoeba", "solvent": "implicit"}), _Ctx())
    a.update(kw)
    return {"amoeba": a}


@pytest.fixture(scope="module")
def strands(tmp_path_factory):
    folder = tmp_path_factory.mktemp("gk")
    return {"L": write(folder / "L.pdb", B.build_helix("GC", partner="none", chirality="L", scheme="amber",
                                                       hydrogens=True)),
            "D": write(folder / "D.pdb", B.build_helix("GCAUC", partner="none", hydrogens=True)),
            "folder": folder}


def gk_energy_and_forces(cfg, path, perturb=None):
    pdb, _atoms, residues, _links = H.load_structure(path, path)
    _ff, system = H.amoeba_system(cfg, pdb.topology)
    n_l = H.check_mirror(system, pdb.topology, residues)
    groups = H.amoeba_groups(system)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), REFERENCE)
    pos = np.array(pdb.positions.value_in_unit(unit.nanometer))
    ctx.setPositions(pos if perturb is None else pos + perturb)
    st = ctx.getState(getEnergy=True, getForces=True)
    return (st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.array(st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)), n_l,
            dict((label, e) for label, e in H.group_energies(ctx, groups)))


def test_a_d_strand_and_its_mirror_image_in_generalized_kirkwood(strands, tmp_path):
    """amoeba2018_gk.xml gives every atom scalars (charge, radii, scale factors): with the multipoles' mirror
    symmetry (checked), a D strand and its mirror image under L names have the same generalized Kirkwood energy
    and mirrored forces, also for a distorted conformation."""
    d = strands["D"]
    lpath = mirrored(d, tmp_path / "L.pdb")
    cfg = gk_cfg(induced_eps=1e-7)  # (1e-8 does not converge within OpenMM's iterations with the continuum)
    ed, fd, nd, gd = gk_energy_and_forces(cfg, d)
    el, fl, nl, gl = gk_energy_and_forces(cfg, lpath)
    assert (nd, nl) == (0, 5)
    assert set(gd) == {"AMOEBA valence terms", "AmoebaVdwForce", "AmoebaMultipoleForce + AmoebaGeneralizedKirkwoodForce",
                       "AmoebaWcaDispersionForce"}
    fm = fd * np.array([1.0, 1.0, -1.0])
    assert abs(el - ed) < 1e-6 and np.abs(fl - fm).max() < 1e-5, (ed, el, np.abs(fl - fm).max())
    assert all(abs(gl[k] - gd[k]) < 1e-6 for k in gd)
    rng = np.random.default_rng(1)
    dx = rng.normal(0.0, 0.01, fd.shape)
    e1, f1, _n, _g = gk_energy_and_forces(cfg, d, dx)
    e2, f2, _n, _g = gk_energy_and_forces(cfg, lpath, dx * np.array([1.0, 1.0, -1.0]))
    assert abs(e2 - e1) < 1e-6 and np.abs(f2 - f1 * np.array([1.0, 1.0, -1.0])).max() < 1e-5 and abs(e1 - ed) > 1.0
    # the continuum is there: the multipoles' group differs from the same strand in vacuum by the solvation energy
    vacuum = {"amoeba": dict(cfg["amoeba"], solvent="explicit")}
    ev, _fv, _n, gv = gk_energy_and_forces(vacuum, d)
    assert gd["AmoebaWcaDispersionForce"] < -10 and "AmoebaWcaDispersionForce" not in gv
    solvation = gd["AmoebaMultipoleForce + AmoebaGeneralizedKirkwoodForce"] - gv["AmoebaMultipoleForce"]
    assert solvation < -100, solvation  # (a charged strand: kcal/mol)


def test_generalized_kirkwood_in_the_mirror_check_the_groups_and_the_reference_check(strands, capsys):
    pdb, _atoms, residues, _links = H.load_structure(strands["L"], strands["L"])
    _ff, system = H.amoeba_system(gk_cfg(), pdb.topology)
    kinds = [type(f).__name__ for f in system.getForces()]
    assert {"AmoebaGeneralizedKirkwoodForce", "AmoebaWcaDispersionForce"} <= set(kinds)
    l_atoms = H.l_atoms(pdb.topology, residues)
    assert l_atoms and H.mirror_problems(system, l_atoms) == []
    gk = system.getForce(kinds.index("AmoebaGeneralizedKirkwoodForce"))
    assert gk.getSolventDielectric() == pytest.approx(78.3) and gk.getIncludeCavityTerm()
    # the multiple-time-step groups: GK with the multipoles, WCA slow as well
    groups = H.amoeba_groups(system, slow_together=True)
    assert dict(groups)[H.G_MULTIPOLE] == ("AmoebaMultipoleForce + AmoebaGeneralizedKirkwoodForce + AmoebaVdwForce "
                                           "+ AmoebaWcaDispersionForce")
    assert {system.getForce(k).getForceGroup() for k, n in enumerate(kinds)
            if n in ("AmoebaMultipoleForce", "AmoebaGeneralizedKirkwoodForce", "AmoebaVdwForce",
                     "AmoebaWcaDispersionForce")} == {H.G_MULTIPOLE}
    integ, substeps = H.mts_integrator({"tag": "x", "dt": 0.002, "gamma_ln": 1.0}, {"mts_inner": 0.5}, groups, 300.0)
    assert substeps == 4
    # every force in a group of its own for the setup's log, GK reported with the multipoles
    groups = H.force_groups(system)
    assert "AmoebaMultipoleForce + AmoebaGeneralizedKirkwoodForce" in [label for _g, label in groups]
    gkg = system.getForce(kinds.index("AmoebaGeneralizedKirkwoodForce")).getForceGroup()
    assert gkg == system.getForce(kinds.index("AmoebaMultipoleForce")).getForceGroup()
    # the GPU check against the Reference platform, without a box (the CPU platform stands in for the GPU)
    xyz = [tuple(10.0 * c for c in p) for p in pdb.positions.value_in_unit(unit.nanometer)]
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(H._vec_nm(xyz))
    H.reference_check(system, groups, ctx, xyz, None, 1e-3, None)
    assert "reference check: passed" in capsys.readouterr().out


@needs_bash
def test_an_l_strand_in_generalized_kirkwood_runs_every_stage_kind(tmp_path, strands):
    stages = [dict(name="min1", kind="min", maxcyc=10, posres=True, ntpr=5),
              md("heat", dt=0.002, nstlim=6, ntwr=3, ntpr=3, tempi=0.0, temp0=300.0, ramp=True, ramp_steps=4),
              md("prod", dt=0.002, nstlim=6, ntwx=3, ntwr=3, ntpr=3, production=True, segments=2)]
    plan, folder = write_plan(tmp_path, {"structure": strands["L"]}, stages, source="amoeba", solvent="implicit",
                              mts=True, threads=1, traj_format="xtc")
    first = bash(folder / f"imp_02_openmm-md_{STAMP}.sh")
    assert first.returncode == WAITING_STATUS, first.stdout[-3000:] + first.stderr[-3000:]
    assert bash(folder / f"imp_02_openmm-prod_{STAMP}.sh").returncode == 0
    assert bash(folder / f"imp_02_openmm-md_{STAMP}.sh").returncode == 0
    setup = open(name(folder, "setup", "out")).read()
    assert "amoeba2018.xml + amoeba2018_gk.xml (generalized Kirkwood implicit solvent" in setup
    assert "box: none (generalized Kirkwood implicit solvent, no cutoff)" in setup
    assert ("mirror check: passed for 2 L nucleotides (no chirality atoms or y components in their multipoles, "
            "torsion phases 0 / 180 degrees, no torsion-torsion terms)") in setup
    # generalized Kirkwood is checked numerically (MDATK-BUG-140: the parameter check could not test it)
    assert "mirror check (numeric): " in setup and "in vacuum and generalized Kirkwood: the structure and its mirror " \
        "image have the same energy for each of the" in setup
    assert "energy AmoebaMultipoleForce + AmoebaGeneralizedKirkwoodForce:" in setup and "solvated" not in setup
    for tag in ("min1", "heat", "prod-001", "prod-002"):
        text = log_of(folder, tag)
        assert text.rstrip().endswith(H.FINISHED), tag
        assert ("MDATK-OpenMM system: AMOEBA (amoeba2018.xml + amoeba2018_gk.xml, generalized Kirkwood implicit "
                "solvent)") in text
        assert "cutoff: none, no periodic box (generalized Kirkwood implicit solvent)" in text
    assert ("integrator: MTS Langevin (BAOAB-RESPA), 2 fs: AmoebaMultipoleForce, AmoebaGeneralizedKirkwoodForce, "
            "AmoebaVdwForce and AmoebaWcaDispersionForce every 2 fs, the other forces every 0.5 fs") in \
        log_of(folder, "heat")
    assert "positional restraints: 64 atoms (!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+)" in log_of(folder, "min1")
    system, final = name(folder, "system", "pdb"), name(folder, "final", "pdb")
    assert hands(system) == [("LG5", "L"), ("LC3", "L")] and hands(final) == [("LG5", "L"), ("LC3", "L")]
    assert not [ln for ln in open(system).readlines() + open(final).readlines() if ln.startswith("CRYST1")]
    assert len(H.read_pdb_atoms(system)) == 64  # no water, no ions
    from mdatk.io.loader import load_universe
    xtcs = [name(folder, "prod-001", "xtc"), name(folder, "prod-002", "xtc")]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = load_universe(system, xtcs)
    assert len(u.trajectory) == 4 and u.atoms.n_atoms == 64
    gpu = clusters.parse_openmm_log(log_of(folder, "prod-001").replace("platform: CPU", "platform: CUDA"),
                                    name(folder, "prod-001", "out"))
    assert gpu.engine == "openmm-amoeba-gk"


# ---------------------------------------------------------------------------------------------- AMOEBA ions
ION_CASES = [("LiF", "MG"), ("NaCl", "CA"), ("KBr", "ZN"), ("RbI", "SR"), ("CsCl", "BA")]


@pytest.fixture(scope="module")
def water_box(strands):
    pdb, _atoms, _residues, _links = H.load_structure(strands["D"], strands["D"])
    ff = app.ForceField(H.AMOEBA_FORCEFIELD)
    m = app.Modeller(pdb.topology, pdb.positions)
    H.add_solvent(m, ff, dict(model="tip3p", padding=1.6 * unit.nanometer, boxShape="cube"), None)
    return pdb.topology.getNumAtoms(), H.solute_charge(ff, pdb.topology), m, ff


@pytest.mark.parametrize("salt,divalent", ION_CASES)
def test_every_ion_is_placed_and_matched_by_its_template(water_box, salt, divalent):
    """Every monovalent cation (Li+ ... Cs+) and anion (F- ... I-) and every divalent ion: placed by the helper
    (seeded, at its distances) and matched by amoeba2018's single-ion template, the system neutral.  Sr2+ and Ba2+
    only from OpenMM 8.4 on: before, the helper names them as missing."""
    n_solute, charge, solvated, ff = water_box
    a = dict(salt=salt, divalent=divalent, ionic_strength=0.3, neutralize=True, mg_count=1, mg_solute_dist=5.0,
             ion_dist=5.0, salt_dist=4.0, ion_seed=3)
    cation, anion, div = H.salt_ions(a)
    if divalent in ("SR", "BA") and VERSION < (8, 4):
        assert H.missing_ions(ff, [cation, anion, div]) == [div]
        return
    assert H.missing_ions(ff, [cation, anion, div]) == []
    m = app.Modeller(solvated.topology, solvated.positions)
    waters = sum(1 for r in m.topology.residues() if r.name == "HOH")
    counts = H.ion_counts(charge, waters, a)
    assert counts[div] == 1 and counts[cation] >= 4 and counts[anion] == counts[cation] + 2 + int(round(charge))
    H.place_ions(m, n_solute, counts, a, None)
    names = [r.name for r in m.topology.residues()]
    assert {k: names.count(k) for k in counts} == counts
    elements = {r.name: next(r.atoms()).element.symbol for r in m.topology.residues() if r.name in counts}
    assert elements == {k: H.ION_ELEMENTS[k] for k in counts}
    assert not ff.getUnmatchedResidues(m.topology)
    system = ff.createSystem(m.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    mp = next(f for f in system.getForces() if isinstance(f, openmm.AmoebaMultipoleForce))
    q = [mp.getMultipoleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(mp.getNumMultipoles())]
    assert abs(sum(q)) < 1e-6
    ion_q = {r.name: q[next(r.atoms()).index] for r in m.topology.residues() if r.name in counts}
    assert ion_q == {k: pytest.approx(H.ION_CHARGES[k]) for k in counts}
    pos = np.array(m.positions.value_in_unit(unit.angstrom))
    box = np.array(m.topology.getPeriodicBoxVectors().value_in_unit(unit.angstrom))
    d = next(pos[next(r.atoms()).index] for r in m.topology.residues() if r.name == div)
    assert H._min_distance(d, pos[:n_solute], box) >= 5.0


@needs_bash
@pytest.mark.parametrize("divalent", ["SR", "CA"])
def test_the_setup_places_the_chosen_ions_or_refuses_strontium_before_openmm_8_4(tmp_path, strands, divalent):
    stages = [dict(name="min1", kind="min", maxcyc=5)]
    _plan, folder = write_plan(tmp_path, {"structure": strands["L"]}, stages, source="amoeba", threads=1, padding=5.0,
                               vdw_cutoff=8.0, salt="KBr", divalent=divalent, mg_count=1, mg_solute_dist=3.0,
                               ion_dist=3.0, salt_dist=3.0, ionic_strength=0.0, separate_production=False,
                               dry_pdb=False)
    helper = name(folder, "openmm", "py")
    out = subprocess.run([sys.executable, helper, "setup"], cwd=str(folder), capture_output=True, text=True,
                         timeout=900)
    if divalent == "SR" and VERSION < (8, 4):
        assert out.returncode == 1
        assert (f"ERROR: Sr2+: amoeba2018.xml of this OpenMM ({openmm.__version__}) has no template for it (Sr2+ and "
                "Ba2+ came with OpenMM 8.4; Grace's OpenMM/8.3.1 and FASTER's 8.0.0 have neither): load OpenMM 8.4 "
                "or later, or choose another divalent ion") in out.stderr
        return
    assert out.returncode == 0, out.stdout[-2000:] + out.stderr[-2000:]
    setup = open(name(folder, "setup", "out")).read()
    label = H.ION_LABELS[divalent]
    assert f"1 {label}, " in next(ln for ln in setup.splitlines() if " ions: " in ln)
    assert f"{label} with two Br- each" in setup and "net charge: +0.0000 e" in setup
    residues = [r.name for r in app.PDBFile(name(folder, "system", "pdb")).topology.residues()]
    assert (residues.count(divalent), residues.count("BR"), residues.count("K")) == (1, 2, 1)  # K+ neutralises
    # the default masks leave the system's ions out of the solute
    cfg = TOOL.helper_settings(_plan.steps["o"].settings, _plan.steps["o"].ctx)
    assert cfg["strip_mask"].endswith(f",{divalent},BR")
    atoms = H.mask_select(cfg["strip_mask"], H.MaskTopology.from_pdb(name(folder, "system", "pdb")))
    assert len(atoms) == len(H.read_pdb_atoms(name(folder, "system", "pdb"))) - 64  # all but the strand


# ---------------------------------------------------------------------------------------------- XTC
@needs_bash
def test_an_interrupted_xtc_run_continues_without_a_frame_twice(tmp_path):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    stages = [dict(name="min1", kind="min", maxcyc=30),
              md("prod", tempi=300.0, nstlim=3000, ntwx=100, ntwr=500, ntpr=500, production=True)]
    _plan, folder = write_plan(tmp_path, {"topology": top, "coordinates": crd}, stages, cutoff=9.0,
                               separate_production=False, energy_check=False, dry_pdb=False, traj_format="xtc")
    helper = name(folder, "openmm", "py")
    assert subprocess.run([sys.executable, helper, "run", "min1"], cwd=str(folder), capture_output=True,
                          timeout=600).returncode == 0
    proc = subprocess.Popen([sys.executable, helper, "run", "prod"], cwd=str(folder), stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL)
    chk = name(folder, "prod", "chk")
    xtc = name(folder, "prod", "xtc")
    deadline = time.time() + 600
    # kill it after its first checkpoint, once frames after it have been written
    while proc.poll() is None and time.time() < deadline and not (
            os.path.exists(chk) and H.xtc_frames(xtc) > 6):
        time.sleep(0.05)
    assert proc.poll() is None, "the run ended before its first checkpoint"
    proc.send_signal(signal.SIGKILL)
    proc.wait()
    before = H.xtc_frames(xtc)
    out = bash(folder / f"imp_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stderr
    text = log_of(folder, "prod")
    step = int(text.split("from the checkpoint at step ")[1].split()[0])
    assert step % 500 == 0 and 0 < step < 3000 and before > step // 100
    assert f"trajectory: imp_02_prod_{STAMP}.xtc (XTC), a frame every 100 steps, continued after frame " \
           f"{step // 100}" in text
    assert H.xtc_frames(xtc) == 30
    from mdatk.io.loader import load_universe
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = load_universe(top, [xtc])
        times = [ts.time for ts in u.trajectory]
        steps = [ts.data.get("step") for ts in u.trajectory]
    assert len(times) == 30 and u.atoms.n_atoms == 1798
    assert np.allclose(times, 0.2 * np.arange(1, 31), atol=1e-4)  # every frame once, in order, its own time
    assert steps == [100 * k for k in range(1, 31)]
    assert 20 < u.dimensions[0] < 35
    assert os.path.getsize(xtc) < 30 * 1798 * 12 / 2  # (compressed: well under half of DCD's 12 bytes per atom)


def test_xtc_on_an_openmm_without_it_stops_before_anything_runs(monkeypatch, tmp_path):
    cfg = {"runs": [{"tag": "min1", "dcd": ""}, {"tag": "prod", "dcd": "x_prod.xtc"}]}
    H.check_xtc(cfg)  # this OpenMM has XTCFile
    monkeypatch.delattr(app, "XTCFile")
    with pytest.raises(H.RunError) as err:
        H.check_xtc(cfg)
    assert str(err.value) == (f"XTC trajectories need OpenMM 8.1 or later (its XTCFile); this OpenMM is "
                              f"{openmm.__version__} (FASTER's OpenMM/8.0.0 module has none): load a newer OpenMM, "
                              "or choose DCD as the step's 'Trajectory format'")
    H.check_xtc({"runs": [{"tag": "prod", "dcd": "x_prod.dcd"}]})  # DCD needs nothing new
    with pytest.raises(H.RunError, match="XTC trajectories need OpenMM 8.1"):
        H.run_stage(dict(cfg, resume=True), "min1")
