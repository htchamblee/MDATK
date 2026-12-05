"""OpenMM · MD stages with OpenMM itself (skipped without it): the generated scripts run every stage kind on a
small Amber topology with the CPU platform, the outputs are readable (parm7 + DCD with MDAnalysis and MDATK's
loader, rst7, PDB), an interrupted run continues from its checkpoint, positional restraints hold their atoms,
the flat-bottom restraint energies are Amber's, and OpenMM's AmberPrmtopFile keeps what the Amber build writes:
off-diagonal Lennard-Jones pairs (NBfix), 12-6-4 C coefficients, four-site waters and HMR masses.

The topologies come from tests/openmm_system.py (see there: AmberTools is not installed where these tests were
written, so the RNA system was made with OpenMM's Amber force-field files and ParmEd)."""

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

from mdatk import clusters  # noqa: E402
from mdatk.config import PlanNode, WorkflowParams  # noqa: E402
from mdatk.workflows import TOOLS, rna  # noqa: E402
from mdatk.workflows.base import WAITING_STATUS  # noqa: E402
from mdatk.workflows.plan import Plan  # noqa: E402
from mdatk.workflows.scripts import helix_dist  # noqa: E402
from mdatk.workflows.scripts import openmm_md as H  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import openmm_system as S  # noqa: E402
from test_openmm_md import amber_manual  # noqa: E402

STAMP = "20261205-1000"
TOOL = TOOLS["openmm-md"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")
KCAL = 4.184


def md(name, **kw):
    return dict(dict(name=name, kind="md", nstlim=40, ntwx=0, ntwr=20, ntpr=20), **kw)


def disang(top, path):
    """The helix restraints of the fixture's two G-C pairs, as the Amber restraint step writes them."""
    names, labels, pointers = helix_dist.read_parm7_names(top)
    window = "r1=2.3, r2=2.7, r3=3.2, r4=3.7, rk2=10.0, rk3=10.0,"
    text = helix_dist.restraint_text(names, labels, pointers, [(1, 4, "GC"), (2, 3, "CG")], rna.HBOND_ATOMS, window)
    with open(path, "w") as fh:
        fh.write(text)
    return path


def write_plan(tmp_path, top, crd, stages, restraints="", **settings):
    s = dict(platform="CPU", threads=2, python=sys.executable, cutoff=9.0, stages=stages, ewald_tol=5e-4)
    s.update(settings)
    files = {"topology": top, "coordinates": crd}
    if restraints:
        files["restraints"] = restraints
    node = PlanNode(id="o", tool="openmm-md", step=2, settings=TOOL.normalise(s), files=files)
    plan = Plan(WorkflowParams(project_name="omm", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    errors = [i for i in plan.steps["o"].issues if i.level == "error"]
    assert not errors, errors
    plan.write()
    folder = tmp_path / "plan" / "02_openmm-md"
    return plan, folder


def name(folder, tag, ext):
    return str(folder / f"omm_02_{tag}_{STAMP}.{ext}")


def bash(script, timeout=900):
    return subprocess.run(["bash", str(script)], capture_output=True, text=True, timeout=timeout)


def log_of(folder, tag):
    with open(name(folder, tag, "out"), encoding="utf-8") as fh:
        return fh.read()


# ---------------------------------------------------------------------------------------------- the whole protocol
@needs_bash
def test_every_stage_kind_runs_and_the_outputs_are_readable(tmp_path):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    dist = disang(top, str(tmp_path / "helix.dist"))
    stages = [dict(name="min1", kind="min", maxcyc=50, posres=True, ntpr=10),
              dict(name="min2", kind="min", maxcyc=50, distres=True),
              md("heat", tempi=0.0, temp0=300.0, ramp=True, ramp_steps=30, distres=True, tol=1e-6),
              md("nvt", distres=True),
              md("eq", ensemble="npt", posres=True, posres_wt=1.0, distres=True, mcbarint=10),
              md("prod", ensemble="npt", nstlim=60, ntwx=20, ntwr=20, production=True, segments=2, mcbarint=10)]
    plan, folder = write_plan(tmp_path, top, crd, stages, restraints=dist)
    main = folder / f"omm_02_openmm-md_{STAMP}.sh"
    prod = folder / f"omm_02_openmm-prod_{STAMP}.sh"
    first = bash(main)
    assert first.returncode == WAITING_STATUS, first.stdout[-3000:] + first.stderr[-3000:]
    assert bash(prod).returncode == 0
    done = bash(main)
    assert done.returncode == 0, done.stderr
    for tag in ("min1", "min2", "heat", "nvt", "eq", "prod-001", "prod-002"):
        text = log_of(folder, tag)
        assert text.rstrip().endswith(H.FINISHED), tag
        assert "MDATK-OpenMM platform: CPU" in text and "MDATK-OpenMM atoms: 1798" in text
    # the default mask: the solute (everything but water and ions, as the residue count is not known here)
    assert "positional restraints: 128 atoms (!:WAT,HOH,Na+,Cl-,K+,MG)" in log_of(folder, "min1")
    assert "distance restraints: 6 from" in log_of(folder, "heat")
    assert "0 -> 300 K over 30 steps" in log_of(folder, "heat") and "velocities: new, 0 K" in log_of(folder, "heat")
    assert "Monte Carlo barostat 1 bar every 10 steps" in log_of(folder, "eq")
    assert "velocities: continued from" in log_of(folder, "prod-002")
    assert "constraints: none, flexible water" in log_of(folder, "min1")
    assert "constraints: HBonds, rigid water" in log_of(folder, "nvt")
    energy = open(name(folder, "energy", "log")).read()
    assert "MDATK-OpenMM energy VDW:" in energy and "MDATK-OpenMM energy check:" in energy
    # trajectories: parm7 + DCD with MDAnalysis and MDATK's loader, 3 frames per segment, 0.04 ps apart
    from mdatk.io.loader import load_universe
    dcds = [name(folder, "prod-001", "dcd"), name(folder, "prod-002", "dcd")]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = load_universe(top, dcds)
    assert len(u.trajectory) == 6 and u.atoms.n_atoms == 1798
    assert u.trajectory.dt == pytest.approx(0.04, rel=1e-4)
    assert 20 < u.dimensions[0] < 35
    # the final restart: coordinates, velocities and box (OpenMM's reader and MDAnalysis')
    rst = app.AmberInpcrdFile(name(folder, "prod-002", "rst7"))
    assert len(rst.positions) == 1798 and rst.velocities is not None and rst.boxVectors is not None
    xyz, vel, box = H.read_coordinates(name(folder, "prod-002", "rst7"), 1798)
    state = H.read_coordinates(name(folder, "prod-002", "xml"), 1798)
    assert np.allclose(xyz, state[0], atol=2e-6) and np.allclose(vel, state[1], atol=1e-4)
    assert box == pytest.approx(state[2], abs=1e-6)
    import MDAnalysis as mda
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = mda.Universe(top, name(folder, "prod-002", "rst7"), format="INPCRD")
    assert np.allclose(r.atoms.positions, xyz, atol=1e-3)
    # the whole-system PDB, the dry PDB of the main script's last stage
    final = app.PDBFile(name(folder, "final", "pdb"))
    assert final.topology.getNumAtoms() == 1798 and final.topology.getPeriodicBoxVectors() is not None
    dry = app.PDBFile(name(folder, "dry", "pdb"))
    assert dry.topology.getNumAtoms() == 128 and {res.name for res in dry.topology.residues()} == {"G", "C"}
    # what the ports promise is there
    for value in plan.steps["o"].outputs.values():
        for path in value.paths:
            assert os.path.isfile(plan.node_path(path) if not os.path.isabs(path) else path), path
    # the speed lines of the log: a CPU run teaches no cluster profile; the same log from a GPU would
    text = log_of(folder, "prod-001")
    assert clusters.parse_out(name(folder, "prod-001", "out")) is None
    gpu = clusters.parse_openmm_log(text.replace("platform: CPU", "platform: CUDA"), name(folder, "prod-001", "out"))
    assert (gpu.atoms, gpu.dt, gpu.engine) == (1798, 0.002, "openmm") and gpu.s_per_ns > 0


@needs_bash
def test_an_interrupted_run_continues_from_its_checkpoint(tmp_path):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    stages = [dict(name="min1", kind="min", maxcyc=30),
              md("prod", tempi=300.0, nstlim=3000, ntwx=100, ntwr=500, ntpr=500, production=True)]
    _plan, folder = write_plan(tmp_path, top, crd, stages, separate_production=False, energy_check=False,
                               dry_pdb=False)
    helper = name(folder, "openmm", "py")
    assert subprocess.run([sys.executable, helper, "run", "min1"], cwd=str(folder), capture_output=True,
                          timeout=600).returncode == 0
    proc = subprocess.Popen([sys.executable, helper, "run", "prod"], cwd=str(folder), stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL)
    chk = name(folder, "prod", "chk")
    deadline = time.time() + 600
    while not os.path.exists(chk) and proc.poll() is None and time.time() < deadline:
        time.sleep(0.05)
    assert proc.poll() is None, "the run ended before its first checkpoint"
    proc.send_signal(signal.SIGKILL)
    proc.wait()
    assert not log_of(folder, "prod").rstrip().endswith(H.FINISHED)
    out = bash(folder / f"omm_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stderr
    text = log_of(folder, "prod")
    assert "min1: already finished - skipping" in out.stdout
    assert "MDATK-OpenMM resumed: from the checkpoint at step" in text and text.rstrip().endswith(H.FINISHED)
    step = int(text.split("from the checkpoint at step ")[1].split()[0])
    assert step % 500 == 0 and 0 < step < 3000
    assert not os.path.exists(chk)
    import MDAnalysis as mda
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = mda.Universe(top, name(folder, "prod", "dcd"))
    assert len(u.trajectory) == 30  # every frame once: those after the checkpoint written again, not twice
    assert H.dcd_frames(name(folder, "prod", "dcd")) == 30


@needs_bash
def test_positional_restraints_hold_their_atoms(tmp_path):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    start = np.array(H.read_coordinates(crd, 1798)[0])
    mt = H.MaskTopology.from_parm7(top)
    rna_heavy = H.mask_select(":1-4&!@H=", mt)
    water_o = H.mask_select(":WAT@O", mt)
    moved = {}
    for wt, posres in ((50.0, True), (0.0, False)):
        stages = [dict(name="min1", kind="min", maxcyc=30, posres=posres, posres_wt=wt or 1.0, posres_mask=":1-4"),
                  md("hold", tempi=300.0, nstlim=300, ntpr=100, ntwr=100, posres=posres, posres_wt=wt or 1.0,
                     posres_mask=":1-4")]
        _plan, folder = write_plan(tmp_path / str(posres), top, crd, stages, separate_production=False,
                                   energy_check=False, dry_pdb=False, restraint_ref="initial")
        assert bash(folder / f"omm_02_openmm-md_{STAMP}.sh").returncode == 0
        end = np.array(H.read_coordinates(name(folder, "hold", "rst7"), 1798)[0])
        moved[posres] = (np.sqrt(((end[rna_heavy] - start[rna_heavy]) ** 2).sum(1)),
                         np.sqrt(((end[water_o] - start[water_o]) ** 2).sum(1)))
        if posres:
            assert "positional restraints: 128 atoms (:1-4), 50 kcal/mol/A^2" in log_of(folder, "hold")
            assert "MDATK-OpenMM energy PositionalRestraints:" in log_of(folder, "hold")
    held, free = moved[True], moved[False]
    assert held[0].max() < 0.6 and held[0].mean() < 0.25
    assert free[0].mean() > 2 * held[0].mean()
    assert held[1].mean() > 0.5  # the water moves either way


def test_the_restraint_reference_is_periodic(tmp_path):
    """An atom held to a reference one box length away feels no force (periodicdistance)."""
    system = openmm.System()
    system.addParticle(12.0)
    system.setDefaultPeriodicBoxVectors(*[openmm.Vec3(*(3.0 if i == j else 0.0 for j in range(3))) for i in range(3)])
    H.positional_force(system, [0], [(1.0 + 30.0, 2.0, 3.0)], 10.0, True)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions([openmm.Vec3(0.1, 0.2, 0.3)])
    assert ctx.getState(getEnergy=True).getPotentialEnergy()._value == pytest.approx(0.0, abs=1e-9)
    ctx.setPositions([openmm.Vec3(0.2, 0.2, 0.3)])  # 1 A off: E = 10 kcal/mol/A^2 * 1 A^2
    assert ctx.getState(getEnergy=True).getPotentialEnergy()._value / KCAL == pytest.approx(10.0, rel=1e-6)


# ---------------------------------------------------------------------------------------------- the flat-bottom restraints
def test_distance_restraint_energies_are_amber_s():
    system = openmm.System()
    for _ in range(2):
        system.addParticle(12.0)
    window = dict(r1=2.3, r2=2.7, r3=3.2, r4=3.7, rk2=10.0, rk3=20.0)
    H.distance_force(system, [dict(window, iat=(0, 1))], False)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    for k in range(0, 121):
        r = 1.5 + 0.025 * k  # 1.5 .. 4.5 A
        ctx.setPositions([openmm.Vec3(0, 0, 0), openmm.Vec3(r / 10.0, 0, 0)])
        st = ctx.getState(getEnergy=True, getForces=True)
        e = st.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
        want = amber_manual(r, *(window[x] for x in ("r1", "r2", "r3", "r4", "rk2", "rk3")))
        assert e == pytest.approx(want, abs=1e-6), r
        # the force on the second atom is -dE/dr (kcal/mol/A), checked by a finite difference
        f = st.getForces().value_in_unit(unit.kilocalorie_per_mole / unit.angstrom)[1][0]
        h = 1e-5
        slope = (amber_manual(r + h, *(window[x] for x in ("r1", "r2", "r3", "r4", "rk2", "rk3")))
                 - amber_manual(r - h, *(window[x] for x in ("r1", "r2", "r3", "r4", "rk2", "rk3")))) / (2 * h)
        assert f == pytest.approx(-slope, abs=1e-3), r


# ---------------------------------------------------------------------------------------------- what OpenMM keeps
def two_atom_energy(path, r, method=app.NoCutoff):
    prm = app.AmberPrmtopFile(path)
    system = prm.createSystem(nonbondedMethod=method)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions([openmm.Vec3(0, 0, 0), openmm.Vec3(r / 10.0, 0, 0)])
    names = sorted(type(system.getForce(k)).__name__ for k in range(system.getNumForces()))
    return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole), names


def test_an_off_diagonal_lennard_jones_pair_is_kept(tmp_path):
    path = str(tmp_path / "nbfix.parm7")
    pair = S.two_atoms(path, nbfix=(3.2, 0.5))
    for r in (3.0, 3.2, 3.6, 5.0):
        e, forces = two_atom_energy(path, r)
        assert "CustomNonbondedForce" in forces
        assert e == pytest.approx(pair["A"] / r ** 12 - pair["B"] / r ** 6, rel=1e-6)  # (8 digits in the parm7)
    # with the combining rules' value OpenMM needs no custom force: the table is the one NonbondedForce computes
    plain = str(tmp_path / "plain.parm7")
    S.two_atoms(plain, nbfix=(3.5, math.sqrt(0.1 * 0.2)))
    e, forces = two_atom_energy(plain, 3.6)
    assert "CustomNonbondedForce" not in forces
    assert e == pytest.approx(math.sqrt(0.02) * ((3.5 / 3.6) ** 12 - 2 * (3.5 / 3.6) ** 6), rel=1e-6)
    # the helper's energy check puts the pair into VDW
    crd = str(tmp_path / "two.rst7")
    S.write_rst7(crd, [(0.0, 0.0, 0.0), (3.6, 0.0, 0.0)])
    terms = H.energy_terms({"topology": path, "platform": "Reference", "precision": "double", "cutoff": 9.0,
                            "ewald_tol": 5e-4}, crd)["terms"]
    assert terms["VDW"] == pytest.approx(pair["A"] / 3.6 ** 12 - pair["B"] / 3.6 ** 6, rel=1e-6)
    assert terms["ELECT"] == pytest.approx(0.0, abs=1e-12)


def test_12_6_4_c_coefficients_are_applied(tmp_path):
    path = str(tmp_path / "c4.parm7")
    pair = S.two_atoms(path, nbfix=(3.2, 0.5), ccoef=150.0)
    for r in (2.5, 3.2, 4.0):
        e, forces = two_atom_energy(path, r)
        assert "CustomNonbondedForce" in forces
        assert e == pytest.approx(pair["A"] / r ** 12 - pair["B"] / r ** 6 - 150.0 / r ** 4, rel=1e-6)
    # also when the A / B table follows the combining rules (12-6-4 without NBfix pairs)
    path = str(tmp_path / "c4only.parm7")
    S.two_atoms(path, nbfix=(3.5, math.sqrt(0.02)), ccoef=150.0)
    e, _forces = two_atom_energy(path, 3.6)
    assert e == pytest.approx(math.sqrt(0.02) * ((3.5 / 3.6) ** 12 - 2 * (3.5 / 3.6) ** 6) - 150.0 / 3.6 ** 4,
                              rel=1e-6)


def _pairs_within(xyz, a_atoms, b_atoms, box, cutoff):
    a, b = np.array(xyz)[a_atoms], np.array(xyz)[b_atoms]
    d = a[:, None, :] - b[None, :, :]
    d -= box * np.round(d / box)
    r = np.sqrt((d ** 2).sum(-1)).ravel()
    return r[r < cutoff]


def test_nbfix_and_12_6_4_in_the_solvated_system_match_a_hand_sum(tmp_path):
    """An off-diagonal pair (Na+ with the phosphate oxygens O2) changed as ParmEd's changeLJPair does, and a 12-6-4
    C term for it: OpenMM's van der Waals energy changes by the sum over those pairs within the cutoff."""
    top, crd = S.fixture("rna_tip3p", tmp_path)
    s = S.sections_of(top)
    na = s["ATOM_TYPE_INDEX"][s["AMBER_ATOM_TYPE"].index("Na+")]
    o2 = s["ATOM_TYPE_INDEX"][s["AMBER_ATOM_TYPE"].index("O2")]
    a0, b0 = S.lj_pair(top, na, o2)
    nbfix = str(tmp_path / "nbfix.parm7")
    a1, b1 = S.set_lj_pair(top, nbfix, na, o2, 3.0, 0.3)
    c4 = str(tmp_path / "c4.parm7")
    S.set_lj_pair(top, c4, na, o2, 3.0, 0.3, ccoef=120.0)
    cfg = {"platform": "Reference", "precision": "double", "cutoff": 9.0, "ewald_tol": 5e-4}
    base = H.energy_terms(dict(cfg, topology=top), crd)["terms"]
    mod = H.energy_terms(dict(cfg, topology=nbfix), crd)["terms"]
    with_c = H.energy_terms(dict(cfg, topology=c4), crd)["terms"]
    xyz, _vel, box = H.read_coordinates(crd, 1798)
    mt = H.MaskTopology.from_parm7(top)
    r = _pairs_within(xyz, H.mask_select("@%Na+", mt), H.mask_select("@%O2", mt), np.array(box[:3]), 9.0)
    assert len(r) > 0
    want = np.sum((a1 - a0) / r ** 12 - (b1 - b0) / r ** 6)
    assert mod["VDW"] - base["VDW"] == pytest.approx(want, abs=2e-4)
    assert with_c["VDW"] - mod["VDW"] == pytest.approx(-np.sum(120.0 / r ** 4), abs=2e-4)
    for key in ("BOND", "ANGLE", "DIHED", "ELECT"):
        assert mod[key] == pytest.approx(base[key], abs=1e-6) and with_c[key] == pytest.approx(base[key], abs=1e-6)


@needs_bash
def test_an_nbfix_topology_runs_with_pme(tmp_path):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    s = S.sections_of(top)
    na = s["ATOM_TYPE_INDEX"][s["AMBER_ATOM_TYPE"].index("Na+")]
    o2 = s["ATOM_TYPE_INDEX"][s["AMBER_ATOM_TYPE"].index("O2")]
    c4 = str(tmp_path / "c4.parm7")
    S.set_lj_pair(top, c4, na, o2, 3.0, 0.3, ccoef=120.0)
    stages = [dict(name="min1", kind="min", maxcyc=30), md("go", tempi=300.0, ensemble="npt", mcbarint=5)]
    _plan, folder = write_plan(tmp_path, c4, crd, stages, separate_production=False, dry_pdb=False)
    out = bash(folder / f"omm_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stderr
    text = log_of(folder, "go")
    assert "lennard-jones: the topology's A/B table" in text and "12-6-4: LENNARD_JONES_CCOEF applied" in text
    assert "MDATK-OpenMM energy CustomNonbondedForce:" in text


def test_four_site_water_becomes_virtual_sites(tmp_path):
    top, crd = str(tmp_path / "tip4pew.parm7"), str(tmp_path / "tip4pew.rst7")
    natom = S.tip4pew_box(top, crd, n=7, ions=1)
    prm = app.AmberPrmtopFile(top)
    cfg = {"topology": top, "platform": "Reference", "cutoff": 9.0, "ewald_tol": 5e-4}
    system = H.build_system(cfg, prm, True, True)
    eps = [a.index for a in prm.topology.atoms() if a.name == "EPW"]
    assert len(eps) == 341 and all(system.isVirtualSite(i) for i in eps)
    assert system.getNumConstraints() == 3 * 341  # rigid water: O-H, O-H, H-H
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    xyz = np.array(H.read_coordinates(crd, natom)[0])
    moved = xyz.copy()
    moved[eps] += 0.3  # wrong extra-point positions: OpenMM places them itself
    ctx.setPositions((moved / 10.0).tolist())
    ctx.computeVirtualSites()
    placed = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    assert np.allclose(placed[eps], xyz[eps], atol=1e-4)  # 0.125 A from O on the bisector, as Amber places them
    # a massless particle that is no virtual site (an extra point OpenMM does not recognise) stops the run
    renamed = str(tmp_path / "renamed.parm7")
    labels = S.sections_of(top)["RESIDUE_LABEL"]
    S.rewrite(top, renamed, {"RESIDUE_LABEL": ("a", ["SOL" if x == "WAT" else x for x in labels])})
    with pytest.raises(H.RunError, match="massless particles are not virtual sites"):
        H.build_system(dict(cfg, topology=renamed), app.AmberPrmtopFile(renamed), True, True)


@needs_bash
def test_four_site_water_and_hmr_run(tmp_path):
    top, crd = str(tmp_path / "tip4pew.parm7"), str(tmp_path / "tip4pew.rst7")
    S.tip4pew_box(top, crd, n=7, ions=1)
    stages = [dict(name="min1", kind="min", maxcyc=30), md("heat", tempi=0.0, nstlim=40),
              md("eq", ensemble="npt", mcbarint=5, nstlim=40, ntp="2", ramp=True, tempi=280.0, ramp_steps=20)]
    _plan, folder = write_plan(tmp_path / "w", top, crd, stages, separate_production=False, dry_pdb=False)
    out = bash(folder / f"omm_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stderr
    assert "MDATK-OpenMM virtual sites: 341" in log_of(folder, "eq")
    assert "280 -> 300 K over 20 steps, Monte Carlo barostat" in log_of(folder, "eq")  # (anisotropic)
    # HMR: the RNA fixture repartitioned runs 4 fs; the same stage on the plain topology is stopped
    rna_top, rna_crd = S.fixture("rna_tip3p", tmp_path)
    hmr = str(tmp_path / "hmr.parm7")
    assert S.repartition(rna_top, hmr) == 48
    system = app.AmberPrmtopFile(hmr).createSystem()
    mt = H.MaskTopology.from_parm7(hmr)
    ho5, o5 = H.mask_select(":1@HO5'", mt)[0], H.mask_select(":1@O5'", mt)[0]
    # OpenMM keeps the repartitioned masses as written: HO5' 3.024, its O5' 16 - 2.016 Da
    assert system.getParticleMass(ho5)._value == pytest.approx(3.024, abs=1e-6)
    assert system.getParticleMass(o5)._value == pytest.approx(13.984, abs=1e-3)
    stages = [dict(name="min1", kind="min", maxcyc=30), md("fast", tempi=300.0, dt=0.004, nstlim=40)]
    _plan, folder = write_plan(tmp_path / "hmr", hmr, rna_crd, stages, separate_production=False, dry_pdb=False)
    out = bash(folder / f"omm_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stderr
    text = log_of(folder, "fast")
    assert "MDATK-OpenMM hmr: yes (mean hydrogen mass 3.024 Da)" in text and "MDATK-OpenMM dt_ps: 0.004" in text
    plan, folder = write_plan(tmp_path / "plain", hmr, rna_crd, stages, separate_production=False, dry_pdb=False)
    cfg = TOOL.helper_settings(plan.steps["o"].settings, plan.steps["o"].ctx)
    cfg["topology"] = rna_top  # the helper refuses 4 fs without HMR, whatever the planner said
    cwd = os.getcwd()
    os.chdir(folder)
    try:
        assert H.main(["run", "min1"], cfg) == 0
        assert H.main(["run", "fast"], cfg) == 1
    finally:
        os.chdir(cwd)


# ---------------------------------------------------------------------------------------------- the energy check
def test_energy_terms_add_up_and_compare_with_sander_output(tmp_path, capsys):
    top, crd = S.fixture("rna_tip3p", tmp_path)
    cfg = {"topology": top, "coordinates": crd, "platform": "Reference", "precision": "double", "cutoff": 9.0,
           "ewald_tol": 5e-4, "energy": {"json": str(tmp_path / "e.json")}}
    assert H.main(["energy"], cfg) == 0
    import json
    result = json.load(open(tmp_path / "e.json"))
    t = result["terms"]
    # an independent OpenMM system without long-range corrections gives the same total
    prm = app.AmberPrmtopFile(top)
    system = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=0.9 * unit.nanometer, constraints=None,
                              rigidWater=False, ewaldErrorTolerance=1e-5)
    for f in system.getForces():
        if isinstance(f, openmm.NonbondedForce):
            f.setUseDispersionCorrection(False)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    xyz, _vel, box = H.read_coordinates(crd, 1798)
    ctx.setPeriodicBoxVectors(*[openmm.Vec3(*(c / 10 for c in v)) for v in H.box_vectors(*box)])
    ctx.setPositions([openmm.Vec3(*(c / 10 for c in p)) for p in xyz])
    total = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
    assert sum(t.values()) == pytest.approx(total, abs=1e-3) and result["total"] == pytest.approx(total, abs=1e-3)
    assert t["ELECT"] < 0 < t["BOND"] and t["DIHED"] > 0
    # sander's output with the same terms passes; one where the van der Waals energy differs stops the step
    def mdout(vdw):
        path = tmp_path / "e.mdout"
        path.write_text("\n".join([
            "   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER",
            "      1      -7.7225E+03     1.2E+01     5.0E+01     O        100", "",
            f" BOND    = {t['BOND']:13.4f}  ANGLE   = {t['ANGLE']:13.4f}  DIHED      = {t['DIHED']:13.4f}",
            f" VDWAALS = {vdw - 10.0:13.4f}  EEL     = {t['ELECT'] + 300.0:13.4f}  HBOND      =        0.0000",
            f" 1-4 VDW =       10.0000  1-4 EEL = {-300.0:13.4f}  RESTRAINT  =        0.0000", ""]))
        return str(path)
    assert H.main(["compare", mdout(t["VDW"])], cfg) == 0
    assert "energy check: passed" in capsys.readouterr().out
    assert H.main(["compare", mdout(t["VDW"] + 3.0)], cfg) == 1
    assert "disagree on VDW" in capsys.readouterr().err
