"""OpenMM · MD stages with AMOEBA, run with OpenMM itself (skipped without it), on the CPU platform with tiny
systems (OpenMM computes AMOEBA there with its single-threaded reference code, about a second per step for a
thousand atoms): the generated scripts set up and run an L-RNA strand through every stage kind in both box
shapes, at 1 fs and at 2 fs with multiple time stepping, with Mg2+ placed and helix restraints found by the
DISANG comments; the outputs keep the L names and the L hands and are read by MDATK's analysis; an interrupted
run continues from its checkpoint and another AMOEBA step continues the state.  The D templates describe L-RNA
exactly: a D strand and its mirror image (with L names) have the same energy and mirrored forces through the
helper's own system building, and the helper refuses parameters that are not mirror-symmetric.  The AMOEBA14
water of Tinker's water14.prm is converted the way OpenMM converted amoebabio18's AMOEBA03 water (checked on
that water), and the setup refuses what AMOEBA cannot describe."""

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
from mdatk import pdbtools as pt  # noqa: E402
from mdatk.config import PlanNode, Project, WorkflowParams  # noqa: E402
from mdatk.workflows import TOOLS, rna  # noqa: E402
from mdatk.workflows.base import WAITING_STATUS  # noqa: E402
from mdatk.workflows.plan import Plan  # noqa: E402
from mdatk.workflows.scripts import helix_dist  # noqa: E402
from mdatk.workflows.scripts import openmm_md as H  # noqa: E402

STAMP = "20261205-1400"
TOOL = TOOLS["openmm-md"]
needs_bash = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None, reason="needs bash")
REFERENCE = openmm.Platform.getPlatformByName("Reference")
# tiny systems: a 5 A padding (the smallest; 10 A between periodic images) and an 8 A van der Waals cutoff
TINY = dict(platform="CPU", threads=1, python=sys.executable, padding=5.0, vdw_cutoff=8.0)
# amoebabio18.prm (TinkerTools/tinker, release branch): the AMOEBA03 water's lines, as written there
AMOEBA03_PRM = """\
atom        349   90    O     "AMOEBA Water O"               8    15.999    2
atom        350   91    H     "AMOEBA Water H"               1     1.008    1
vdw          90               3.4050     0.1100
vdw          91               2.6550     0.0135      0.910
bond         90   91          556.85     0.9572
angle        91   90   91      48.70     108.50
ureybrad     91   90   91      -7.60     1.5537
multipole   349 -350 -350              -0.51966
                                        0.00000    0.00000    0.14279
                                        0.37928
                                        0.00000   -0.41809
                                        0.00000    0.00000    0.03881
multipole   350  349  350               0.25983
                                       -0.03859    0.00000   -0.05818
                                       -0.03673
                                        0.00000   -0.10739
                                       -0.00203    0.00000    0.14412
polarize    349          0.8370     0.3900    350
polarize    350          0.4960     0.3900    349
"""


def md(name, **kw):
    return dict(dict(name=name, kind="md", nstlim=6, ntwx=3, ntwr=3, ntpr=3, dt=0.001), **kw)


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return str(path)


def write_plan(tmp_path, files, stages, **settings):
    s = dict(TINY, source="amoeba", stages=stages)
    s.update(settings)
    bad = []
    node = PlanNode(id="o", tool="openmm-md", step=2, settings=TOOL.normalise(s, bad), files=files)
    assert not bad, bad  # (a value out of range would fall back to its default unseen)
    plan = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    errors = [i for i in plan.steps["o"].issues if i.level == "error"]
    assert not errors, errors
    plan.write()
    return plan, tmp_path / "plan" / "02_openmm-md"


def name(folder, tag, ext):
    return str(folder / f"amo_02_{tag}_{STAMP}.{ext}")


def bash(script, timeout=1800):
    return subprocess.run(["bash", str(script)], capture_output=True, text=True, timeout=timeout)


def log_of(folder, tag):
    with open(name(folder, tag, "out"), encoding="utf-8") as fh:
        return fh.read()


def hands(path):
    struct = pt.read_pdb(path)
    pt.assign_chirality(struct)
    return [(r.name.strip(), r.chirality) for r in struct.residues() if pt.nucleotide(r)]


@pytest.fixture(scope="module")
def strands(tmp_path_factory):
    folder = tmp_path_factory.mktemp("strands")
    return {"L": write(folder / "L.pdb", B.build_helix("GC", partner="none", chirality="L", scheme="amber",
                                                       hydrogens=True)),
            "D": write(folder / "D.pdb", B.build_helix("GCAUC", partner="none", hydrogens=True)),
            "Lduplex": write(folder / "Ldup.pdb", B.build_helix("GC", chirality="L", scheme="amber",
                                                                hydrogens=True)),
            "folder": folder}


# ---------------------------------------------------------------------------------------------- the protocol
@needs_bash
def test_an_l_strand_runs_every_stage_kind_and_keeps_its_names_and_hands(tmp_path, strands):
    stages = [dict(name="min1", kind="min", maxcyc=10, posres=True, ntpr=5),
              md("heat", tempi=0.0, temp0=300.0, ramp=True, ramp_steps=4),
              md("eq", ensemble="npt", posres=True, posres_wt=1.0, mcbarint=2, tempi=0.0),
              md("prod", ensemble="npt", production=True, segments=2, mcbarint=2)]
    plan, folder = write_plan(tmp_path, {"structure": strands["L"]}, stages, mirror_system=True)
    main = folder / f"amo_02_openmm-md_{STAMP}.sh"
    first = bash(main)
    assert first.returncode == WAITING_STATUS, first.stdout[-3000:] + first.stderr[-3000:]
    assert bash(folder / f"amo_02_openmm-prod_{STAMP}.sh").returncode == 0
    assert bash(main).returncode == 0
    setup = open(name(folder, "setup", "out")).read()
    assert "nucleotides 2 (0 D, 2 L)" in setup and "solvated: octahedron box, 5 A from the solute" in setup
    assert "mirror check: passed for 2 L nucleotides" in setup and "net charge: +0.0000 e" in setup
    assert "mirror check (whole system):" in setup and "reflected x -> -x with the box" in setup
    assert "AmoebaVdwForce, a function of distances only, differs by" in setup
    assert "MDATK-OpenMM energy AmoebaMultipoleForce:" in setup and setup.rstrip().endswith(H.FINISHED)
    for tag in ("min1", "heat", "eq", "prod-001", "prod-002"):
        text = log_of(folder, tag)
        assert text.rstrip().endswith(H.FINISHED), tag
        assert "MDATK-OpenMM system: AMOEBA (amoeba2018.xml, AMOEBA03 water)" in text
        assert "MDATK-OpenMM L nucleotides: 2 (the D templates; mirror check passed)" in text
        assert "constraints: none, flexible water" in text
        assert "cutoff: real-space electrostatics 7 A, van der Waals 8 A, PME" in text
    assert "integrator: Langevin middle, 1 fs" in log_of(folder, "heat")
    assert "0 -> 300 K over 4 steps" in log_of(folder, "heat")
    assert "Monte Carlo barostat 1 bar every 2 steps" in log_of(folder, "eq")
    assert "positional restraints: 64 atoms (!:HOH,WAT,NA,CL,K,MG,Na+,Cl-,K+)" in log_of(folder, "min1")
    assert "velocities: continued from" in log_of(folder, "prod-002")
    # the system PDB and the final PDB keep the L names (Amber's LG5 / LC3) and the hands
    system, final = name(folder, "system", "pdb"), name(folder, "final", "pdb")
    assert hands(system) == [("LG5", "L"), ("LC3", "L")] and hands(final) == [("LG5", "L"), ("LC3", "L")]
    names = {ln[12:16].strip() for ln in open(system) if ln.startswith(("ATOM", "HETATM"))}
    assert {"HO5'", "HO3'", "H5''", "OP1"} <= names  # MDATK's atom names, not OpenMM's
    dry = app.PDBFile(name(folder, "dry", "pdb"))
    assert {r.name for r in dry.topology.residues()} == {"LG5", "LC3"}
    # the trajectory with the system PDB: MDAnalysis through MDATK's loader, and MDATK's analyses
    from mdatk.io.loader import load_universe
    dcds = [name(folder, "prod-001", "dcd"), name(folder, "prod-002", "dcd")]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = load_universe(system, dcds)
    assert len(u.trajectory) == 4 and u.atoms.n_atoms == len(list(app.PDBFile(system).topology.atoms()))
    assert u.trajectory.dt == pytest.approx(0.003, rel=1e-3) and 15 < u.dimensions[0] < 40
    assert list(u.residues.resnames[:2]) == ["LG5", "LC3"]  # (the solute first, under its own names)
    from mdatk.pipeline import Pipeline
    from mdatk.progress import Reporter
    p = Project()
    p.inputs.topology, p.inputs.trajectories = system, dcds
    p.cleaning.enabled = False
    p.output.out_dir = str(tmp_path / "analysis")
    p.output.video.enabled = False
    logs = []
    data = Pipeline(p, Reporter(log_cb=logs.append)).analyze()
    assert any(line.startswith("Analysing 4 frame(s)") for line in logs), logs
    assert data is not None
    # what the ports promise is there
    for value in plan.steps["o"].outputs.values():
        for path in value.paths:
            assert os.path.isfile(plan.node_path(path) if not os.path.isabs(path) else path), path


@needs_bash
def test_a_cube_with_magnesium_at_2_fs_and_helix_restraints(tmp_path, strands):
    """Mg2+ replaces waters away from the solute and from the ions (the distances are logged), 2 fs by multiple
    time stepping (with a ramp: the MTS integrator's kT), the helix restraints by their comments."""
    structure = strands["Lduplex"]
    top = H.MaskTopology.from_pdb(structure)
    pointers = [top.residue.index(r) + 1 for r in range(top.nres)]
    dist = write(tmp_path / "helix.dist", helix_dist.restraint_text(
        top.names, top.labels, pointers, [(1, 4, "GC"), (2, 3, "CG")], rna.HBOND_ATOMS,
        "r1=2.3, r2=2.7, r3=3.2, r4=3.7, rk2=10.0, rk3=10.0,"))
    stages = [dict(name="min1", kind="min", maxcyc=10, distres=True),
              md("heat", dt=0.002, tempi=100.0, temp0=300.0, ramp=True, ramp_steps=4, distres=True),
              md("eq", dt=0.002, ensemble="npt", mcbarint=2, distres=True)]
    _plan, folder = write_plan(tmp_path, {"structure": structure, "restraints": dist}, stages, box_shape="cube",
                               mts=True, mg_count=1, mg_solute_dist=4.0, ion_dist=4.0, separate_production=False,
                               dry_pdb=False, padding=5.0, ionic_strength=0.0)
    out = bash(folder / f"amo_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stdout[-3000:] + out.stderr[-3000:]
    setup = open(name(folder, "setup", "out")).read()
    ions = next(ln for ln in setup.splitlines() if " ions: " in ln)
    assert "solvated: cube box" in setup and "1 Mg2+, " in ions and "replaced waters (seed 1)" in ions
    nearest = float(ions.split("nearest solute atom ")[1].split()[0])
    assert nearest >= 4.0
    system = app.PDBFile(name(folder, "system", "pdb"))
    names = [r.name for r in system.topology.residues()]
    assert (names.count("MG"), names.count("CL"), names.count("NA")) == (1, 2, 2)  # 2 Na+ neutralise the RNA
    heat = log_of(folder, "heat")
    assert "integrator: MTS Langevin (BAOAB-RESPA), 2 fs: AmoebaMultipoleForce and AmoebaVdwForce every 2 fs, " \
           "the other forces every 0.5 fs" in heat
    assert "100 -> 300 K over 4 steps" in heat and "dt_ps: 0.002" in heat
    assert "distance restraints: 6 from" in heat and "MDATK-OpenMM energy DistanceRestraints:" in heat
    report = [ln for ln in log_of(folder, "eq").splitlines() if ln.startswith("MDATK-OpenMM report:") and "time" not in ln]
    assert report and all(np.isfinite(float(ln.split()[5])) for ln in report)


@needs_bash
def test_an_interrupted_amoeba_run_continues_and_another_step_continues_the_state(tmp_path, strands):
    stages = [dict(name="min1", kind="min", maxcyc=5),
              md("prod", tempi=300.0, nstlim=40, ntwx=2, ntwr=4, ntpr=4, production=True)]
    _plan, folder = write_plan(tmp_path, {"structure": strands["L"]}, stages, separate_production=False,
                               dry_pdb=False)
    helper = name(folder, "openmm", "py")
    for cmd in (["setup"], ["run", "min1"]):
        assert subprocess.run([sys.executable, helper] + cmd, cwd=str(folder), capture_output=True,
                              timeout=900).returncode == 0
    proc = subprocess.Popen([sys.executable, helper, "run", "prod"], cwd=str(folder), stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL)
    chk = name(folder, "prod", "chk")
    deadline = time.time() + 900
    while not os.path.exists(chk) and proc.poll() is None and time.time() < deadline:
        time.sleep(0.05)
    assert proc.poll() is None, "the run ended before its first checkpoint"
    proc.send_signal(signal.SIGKILL)
    proc.wait()
    out = bash(folder / f"amo_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stderr
    assert "setup: already finished - skipping" in out.stdout and "min1: already finished - skipping" in out.stdout
    text = log_of(folder, "prod")
    assert "MDATK-OpenMM resumed: from the checkpoint at step" in text and text.rstrip().endswith(H.FINISHED)
    assert H.dcd_frames(name(folder, "prod", "dcd")) == 20
    # another AMOEBA step continues from the system PDB and the final state, without solvating again
    node = PlanNode(id="o", tool="openmm-md", step=2, settings=TOOL.normalise(dict(
        TINY, source="amoeba", solvate=False, separate_production=False, dry_pdb=False, input_velocities=True,
        stages=[md("more", nstlim=4, ntwx=0)])), files={"structure": name(folder, "system", "pdb"),
                                                         "state": name(folder, "prod", "xml")})
    more = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), str(tmp_path / "more"))
    assert not [i for i in more.steps["o"].issues if i.level == "error"], more.steps["o"].issues
    more.write()
    folder2 = tmp_path / "more" / "02_openmm-md"
    out = bash(folder2 / f"amo_02_openmm-md_{STAMP}.sh")
    assert out.returncode == 0, out.stdout[-2000:] + out.stderr[-2000:]
    assert "starting state:" in open(name(folder2, "setup", "out")).read()
    assert "velocities: continued from" in log_of(folder2, "more")
    natom = len(H.read_pdb_atoms(name(folder, "system", "pdb")))
    first = H.read_coordinates(name(folder, "prod", "xml"), natom)
    second = H.read_coordinates(name(folder2, "more", "xml"), natom)
    assert hands(name(folder2, "final", "pdb")) == [("LG5", "L"), ("LC3", "L")]
    assert np.abs(np.array(first[0]) - np.array(second[0])).max() < 2.0  # four steps on


# ---------------------------------------------------------------------------------------------- L = mirrored D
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


def energy_and_forces(cfg, path, perturb=None):
    """Through the helper's own path: the PDB read with standard names, the AMOEBA system (no box: no cutoff),
    the L check; Reference platform, mutual polarisation converged to 1e-8 D."""
    pdb, atoms, residues, _links = H.load_structure(path, path)
    _ff, system = H.amoeba_system(cfg, pdb.topology)
    n_l = H.check_mirror(system, pdb.topology, residues)
    ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), REFERENCE)
    pos = np.array(pdb.positions.value_in_unit(unit.nanometer))
    if perturb is not None:
        pos = pos + perturb
    ctx.setPositions(pos)
    st = ctx.getState(getEnergy=True, getForces=True)
    return (st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.array(st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)), n_l)


def amoeba_cfg(**kw):
    a = TOOL.amoeba_settings(TOOL.normalise({"source": "amoeba"}), _Ctx())
    a["induced_eps"] = 1e-8
    a.update(kw)
    return {"amoeba": a}


class _Ctx:
    def inp(self, port):
        return ""

    def name(self, tag, ext=""):
        return f"{tag}.{ext}"


def test_a_d_strand_and_its_mirror_image_have_the_same_energy_and_mirrored_forces(tmp_path, strands):
    d = strands["D"]
    l = mirrored(d, tmp_path / "L.pdb")
    assert [h for _n, h in hands(l)] == ["L"] * 5 and [h for _n, h in hands(d)] == ["D"] * 5
    cfg = amoeba_cfg()
    ed, fd, nd = energy_and_forces(cfg, d)
    el, fl, nl = energy_and_forces(cfg, l)
    assert (nd, nl) == (0, 5)
    fm = fd.copy()
    fm[:, 2] *= -1
    assert abs(el - ed) < 1e-6 and np.abs(fl - fm).max() < 1e-5, (ed, el, np.abs(fl - fm).max())
    # a distorted conformation (random displacements) and its mirror image
    rng = np.random.default_rng(1)
    dx = rng.normal(0.0, 0.01, fd.shape)
    dm = dx.copy()
    dm[:, 2] *= -1
    e1, f1, _ = energy_and_forces(cfg, d, dx)
    e2, f2, _ = energy_and_forces(cfg, l, dm)
    f1[:, 2] *= -1
    assert abs(e2 - e1) < 1e-6 and np.abs(f2 - f1).max() < 1e-5 and abs(e1 - ed) > 1.0


def test_parameters_that_are_not_mirror_symmetric_are_refused(strands):
    cfg = amoeba_cfg()
    pdb, _atoms, residues, _links = H.load_structure(strands["L"], strands["L"])
    _ff, system = H.amoeba_system(cfg, pdb.topology)
    l_atoms = H.l_atoms(pdb.topology, residues)
    assert len(l_atoms) == 64 and H.mirror_problems(system, l_atoms) == []
    multipoles = next(f for f in system.getForces() if isinstance(f, openmm.AmoebaMultipoleForce))
    p = multipoles.getMultipoleParameters(l_atoms[3])
    dipole = list(p[1].value_in_unit(unit.nanometer * unit.elementary_charge))
    dipole[1] = 0.001
    multipoles.setMultipoleParameters(l_atoms[3], p[0], dipole, *p[2:])
    torsions = next(f for f in system.getForces() if isinstance(f, openmm.PeriodicTorsionForce))
    a, b, c, d, n, _phase, k = torsions.getTorsionParameters(0)
    torsions.setTorsionParameters(0, a, b, c, d, n, 1.0, k)
    problems = H.mirror_problems(system, l_atoms)
    assert problems == ["1 torsions with a phase other than 0 or 180 degrees",
                        "1 multipoles with y components (dipole y, quadrupole xy / yz)"]
    with pytest.raises(H.RunError, match="L residues are refused with this parameter set"):
        H.check_mirror(system, pdb.topology, residues)
    # a D structure is not checked (nothing to mirror)
    assert H.check_mirror(system, pdb.topology, [dict(r, hand="D") for r in residues]) == 0


def test_the_numeric_mirror_check_catches_what_names_and_scalars_cannot(strands, monkeypatch, capsys):
    """MDATK-BUG-140: the parameter check trusts four amoeba2018 forces by name and cannot test generalized Kirkwood;
    the numeric check at setup compares the energy of every force and the forces of the L chains and their mirror
    image.  It passes on amoeba2018 (also with generalized Kirkwood) and stops a pi-torsion made odd under its own
    name, which the parameter check lets through."""
    pdb, _atoms, residues, _links = H.load_structure(strands["Lduplex"], strands["Lduplex"])
    n, worst = H.mirror_energy_check(amoeba_cfg(), pdb.topology, pdb.positions, residues, None)
    assert n == pdb.topology.getNumAtoms() and worst < 1e-10, worst
    assert "mirror check (numeric):" in capsys.readouterr().out
    n, worst = H.mirror_energy_check(amoeba_cfg(solvent="gk", induced_eps=1e-5), pdb.topology, pdb.positions,
                                     residues, None)
    assert worst < 1e-10 and "and generalized Kirkwood" in capsys.readouterr().out
    real = H.amoeba_system

    def odd_pi_torsion(cfg, topology):
        ff, system = real(cfg, topology)
        for force in system.getForces():
            if H.amoeba_force_name(force) == "AmoebaPiTorsionForce":
                assert "sin(phi)^2" in force.getEnergyFunction()
                force.setEnergyFunction(force.getEnergyFunction().replace("sin(phi)^2", "sin(phi)", 1))
        return ff, system

    monkeypatch.setattr(H, "amoeba_system", odd_pi_torsion)
    _ff, system = H.amoeba_system(amoeba_cfg(), pdb.topology)
    assert H.mirror_problems(system, H.l_atoms(pdb.topology, residues)) == []  # the name is amoeba2018's
    with pytest.raises(H.RunError, match=r"do not have the same energies by force.*AmoebaPiTorsionForce"):
        H.mirror_energy_check(amoeba_cfg(), pdb.topology, pdb.positions, residues, None)


@pytest.mark.parametrize("shape", ["cube", "octahedron"])
def test_the_whole_system_mirror_check(strands, monkeypatch, capsys, shape):
    """'Mirror check of the whole system': the solvated L duplex reflected x -> -x with its box has the same energy
    for every force (PME multipoles, polarisation through the water) and mirrored forces, in a cube and in a
    truncated octahedron; the van der Waals energy is logged apart; a pi-torsion made odd stops it (and the system
    itself is not changed)."""
    pdb, _atoms, _residues, _links = H.load_structure(strands["Lduplex"], strands["Lduplex"])
    m = app.Modeller(pdb.topology, pdb.positions)
    H.add_solvent(m, app.ForceField(H.AMOEBA_FORCEFIELD), dict(model="tip3p", padding=1.0 * unit.nanometer,
                                                                 boxShape=shape), None)
    cfg = amoeba_cfg()
    cfg["amoeba"].update(vdw_cutoff=8.0)
    _ff, system = H.amoeba_system(cfg, m.topology)
    groups = [f.getForceGroup() for f in system.getForces()]
    xyz = [tuple(10.0 * c for c in p) for p in m.positions.value_in_unit(unit.nanometer)]
    box = H.lengths_angles([tuple(10.0 * c for c in v) for v in
                            m.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)])
    worst = H.system_mirror_check(system, xyz, box, None)
    assert worst < 1e-9, worst
    out = capsys.readouterr().out
    assert "mirror check (whole system):" in out and "AmoebaVdwForce, a function of distances only" in out
    assert [f.getForceGroup() for f in system.getForces()] == groups  # (it works on a copy)
    for force in system.getForces():
        if H.amoeba_force_name(force) == "AmoebaPiTorsionForce":
            force.setEnergyFunction(force.getEnergyFunction().replace("sin(phi)^2", "sin(phi)", 1))
    with pytest.raises(H.RunError, match=r"whole system and its mirror image \(x -> -x.*AmoebaPiTorsionForce"):
        H.system_mirror_check(system, xyz, box, None)


def test_the_reference_check_compares_a_platform_with_the_cpu_reference(strands, capsys):
    """The setup's check on a GPU: the energies by force and the forces against OpenMM's Reference platform.
    Here the CPU platform stands in for the GPU: it agrees; a system that differs (one torsion changed, as wrong
    GPU code would compute) stops the step and names what differs."""
    pdb, _atoms, _residues, _links = H.load_structure(strands["D"], strands["D"])
    m = app.Modeller(pdb.topology, pdb.positions)
    ff = app.ForceField(H.AMOEBA_FORCEFIELD)
    H.add_solvent(m, ff, dict(model="tip3p", padding=1.0 * unit.nanometer, boxShape="cube"), None)
    cfg = amoeba_cfg()
    cfg["amoeba"].update(vdw_cutoff=8.0)
    _ff, system = H.amoeba_system(cfg, m.topology)
    groups = H.force_groups(system)
    xyz = [tuple(10.0 * c for c in p) for p in m.positions.value_in_unit(unit.nanometer)]
    box = H.lengths_angles([tuple(10.0 * c for c in v) for v in
                            m.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)])

    def context(sys_):
        ctx = openmm.Context(sys_, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("CPU"))
        ctx.setPeriodicBoxVectors(*H._box_nm(box))
        ctx.setPositions(H._vec_nm(xyz))
        return ctx

    H.reference_check(system, groups, context(system), xyz, box, 1e-3, None)
    out = capsys.readouterr().out
    assert "reference check: CPU against Reference (CPU, double precision)" in out
    assert "check total: CPU" in out and "check forces: root-mean-square difference" in out
    assert "reference check: passed" in out
    wrong = openmm.XmlSerializer.deserialize(openmm.XmlSerializer.serialize(system))
    torsions = next(f for f in wrong.getForces() if isinstance(f, openmm.PeriodicTorsionForce))
    for k in range(torsions.getNumTorsions()):
        *atoms, n, phase, kk = torsions.getTorsionParameters(k)
        torsions.setTorsionParameters(k, *atoms, n, phase, kk * 2.0)
    with pytest.raises(H.RunError, match=r"differ from the Reference platform.s by more than 0.001") as err:
        H.reference_check(system, groups, context(wrong), xyz, box, 1e-3, None)
    assert "PeriodicTorsionForce" in str(err.value) and "forces" in str(err.value)


def test_the_reference_check_warns_below_its_tolerance(strands, capsys):
    """MDATK-BUG-141: below the stop (1e-3), the check warns when a group's energy differs by more than 1e-5 of it, the
    root-mean-square force difference exceeds 1e-4 of the RMS force, or one atom's force differs by more than 1e-3 of
    the RMS force (logged, never checked before); the total is compared with the Reference total itself."""
    pdb, _atoms, _residues, _links = H.load_structure(strands["D"], strands["D"])
    _ff, system = H.amoeba_system(amoeba_cfg(), pdb.topology)
    groups = H.force_groups(system)
    xyz = [tuple(10.0 * c for c in p) for p in pdb.positions.value_in_unit(unit.nanometer)]

    def context(sys_):
        ctx = openmm.Context(sys_, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("CPU"))
        ctx.setPositions(H._vec_nm(xyz))
        return ctx

    def copy():
        return openmm.XmlSerializer.deserialize(openmm.XmlSerializer.serialize(system))

    H.reference_check(system, groups, context(system), xyz, None, 1e-3, None)
    out = capsys.readouterr().out
    assert "WARNING" not in out and "reference check: passed (" in out
    # one torsion 2 % off: its group's energy 8e-4 of it, inside the stop
    wrong = copy()
    torsions = next(f for f in wrong.getForces() if isinstance(f, openmm.PeriodicTorsionForce))
    *atoms, n, phase, k = torsions.getTorsionParameters(0)
    torsions.setTorsionParameters(0, *atoms, n, phase, k * 1.02)
    H.reference_check(system, groups, context(wrong), xyz, None, 1e-3, None)
    out = capsys.readouterr().out
    assert "reference check: WARNING: PeriodicTorsionForce differs by" in out and "passed with 1 warning(s)" in out
    # one atom's force 0.1 kcal/mol/A off and no energy changed: the worst atom and the RMS difference
    wrong = copy()
    pull = openmm.CustomExternalForce("k*(x-x0)")
    pull.addGlobalParameter("k", 0.1 * 41.84)  # kJ/mol/nm
    pull.addPerParticleParameter("x0")
    pull.addParticle(7, [xyz[7][0] / 10.0])
    wrong.addForce(pull)
    H.reference_check(system, groups, context(wrong), xyz, None, 1e-3, None)
    out = capsys.readouterr().out
    assert "WARNING: one atom's force differs by 1.000e-01 kcal/mol/A" in out
    assert "WARNING: the root-mean-square force difference is" in out


def test_the_mirror_check_knows_the_force_names_of_openmm_8_3(strands):
    """OpenMM 8.3 (Grace's module) names the AMOEBA valence forces without "Force" (AmoebaPiTorsion, ...), with
    the same energy expressions: the check treats both names alike and still refuses an unknown one."""
    pdb, _atoms, residues, _links = H.load_structure(strands["L"], strands["L"])
    _ff, system = H.amoeba_system(amoeba_cfg(), pdb.topology)
    l_atoms = H.l_atoms(pdb.topology, residues)
    renamed = 0
    for force in system.getForces():  # the 8.3 names, whichever OpenMM runs the test
        if H.amoeba_force_name(force) in H.EVEN_COMPOUND + H.PHASED_COMPOUND:
            force.setName(H.amoeba_force_name(force)[:-len("Force")])
            renamed += 1
    assert renamed == 6 and H.mirror_problems(system, l_atoms) == []
    next(f for f in system.getForces() if f.getName() == "AmoebaPiTorsion").setName("SomethingElse")
    assert H.mirror_problems(system, l_atoms) == ["12 SomethingElse terms of an unknown form"]


def test_the_water_is_placed_with_fixed_charge_radii_on_every_openmm_version(strands, monkeypatch, capsys):
    """OpenMM 8.3 and older cannot place water with AMOEBA, and 8.4+ would keep about 6 % more waters with its
    radii: the helper always places the water with amber14's radii (the same box and waters on every version),
    and only falls back to AMOEBA's where amber14 has no template for the solute.  No ions: place_ions adds them."""
    pdb, _atoms, _residues, _links = H.load_structure(strands["D"], strands["D"])
    ff = app.ForceField(H.AMOEBA_FORCEFIELD)
    kw = dict(model="tip3p", padding=1.0 * unit.nanometer, boxShape="octahedron")

    def solvated():
        m = app.Modeller(pdb.topology, pdb.positions)
        H.add_solvent(m, ff, kw, None)
        names = [r.name for r in m.topology.residues()]
        assert not set(names) & {"NA", "CL", "K", "MG"}
        return m

    a, b = solvated(), solvated()
    assert "water placed with the van der Waals radii of amber14-all.xml + amber14/tip3p.xml" in capsys.readouterr().out
    assert np.allclose(a.positions.value_in_unit(unit.nanometer), b.positions.value_in_unit(unit.nanometer))
    reference = app.Modeller(pdb.topology, pdb.positions)
    reference.addSolvent(app.ForceField(*H.PLACEMENT_FORCEFIELD), neutralize=False, **kw)
    assert a.topology.getNumAtoms() == reference.topology.getNumAtoms()
    # amber14 without a template for the solute: AMOEBA's radii where this OpenMM can use them, else an error
    original = app.Modeller.addSolvent

    def add(self, forcefield, **k):
        if forcefield is not ff:
            raise ValueError("No template found for residue 1 (X)")
        return original(self, forcefield, **k)
    monkeypatch.setattr(app.Modeller, "addSolvent", add)
    m = app.Modeller(pdb.topology, pdb.positions)
    try:
        original(app.Modeller(pdb.topology, pdb.positions), ff, neutralize=False, **kw)
    except ValueError:
        with pytest.raises(H.RunError, match="OpenMM cannot solvate the structure: No template found"):
            H.add_solvent(m, ff, kw, None)
    else:
        H.add_solvent(m, ff, kw, None)
        assert "water placed with AMOEBA's van der Waals radii" in capsys.readouterr().out


def test_the_helper_places_the_ions_seeded_and_counted_as_openmm_counts_them(strands):
    """The helper places every ion: the counts are OpenMM's (neutralising ions, then the salt pairs of the ionic
    strength from the waters), the same seed gives the same places, another seed others, and the distances hold:
    Mg2+ and its Cl- 6 A from the solute and from every ion, Na+ / Cl- 5 A from every ion."""
    pdb, _atoms, _residues, _links = H.load_structure(strands["D"], strands["D"])
    ff = app.ForceField(H.AMOEBA_FORCEFIELD)
    n_solute = pdb.topology.getNumAtoms()
    charge = H.solute_charge(ff, pdb.topology)
    assert abs(charge + 4.0) < 1e-6  # 5 nucleotides, 4 phosphates

    def water_only():
        m = app.Modeller(pdb.topology, pdb.positions)
        H.add_solvent(m, ff, dict(model="tip3p", padding=2.0 * unit.nanometer, boxShape="cube",
                                  ionicStrength=0.0 * unit.molar, neutralize=False), None)
        return m

    a = dict(salt="NaCl", ionic_strength=0.15, neutralize=True, mg_count=2, mg_solute_dist=6.0, ion_dist=6.0,
             salt_dist=5.0, ion_seed=7)
    m0 = water_only()
    waters = sum(1 for r in m0.topology.residues() if r.name == "HOH")
    counts = H.ion_counts(charge, waters, a)
    pairs = int(math.floor((waters - 4) * 0.15 / 55.4 + 0.5))
    assert counts == {"MG": 2, "NA": 4 + pairs, "CL": 4 + pairs} and pairs >= 5
    # OpenMM's own counts for the same box, neutralised, at 0.15 M (where its Modeller can use AMOEBA: 8.4+)
    ref = app.Modeller(pdb.topology, pdb.positions)
    try:
        ref.addSolvent(ff, model="tip3p", padding=2.0 * unit.nanometer, boxShape="cube",
                       ionicStrength=0.15 * unit.molar, neutralize=True)
    except ValueError:
        pass
    else:
        names = [r.name for r in ref.topology.residues()]
        assert (names.count("NA"), names.count("CL")) == (counts["NA"], counts["CL"] - 2 * counts["MG"])

    def placed(seed):
        m = water_only()
        H.place_ions(m, n_solute, counts, dict(a, ion_seed=seed), None)
        pos = np.array(m.positions.value_in_unit(unit.angstrom))
        box = np.array(m.topology.getPeriodicBoxVectors().value_in_unit(unit.angstrom))
        ions = {k: [pos[next(r.atoms()).index] for r in m.topology.residues() if r.name == k] for k in ("MG", "NA", "CL")}
        return m, pos, box, ions

    m, pos, box, ions = placed(7)
    names = [r.name for r in m.topology.residues()]
    assert {k: names.count(k) for k in ("MG", "NA", "CL")} == counts
    assert names.count("HOH") == waters - sum(counts.values())
    solute = pos[:n_solute]
    every = ions["MG"] + ions["NA"] + ions["CL"]
    for k, p in enumerate(every):  # Mg2+ and its Cl- went first, 6 A apart; the later ions keep 5 A from all
        assert H._min_distance(p, every[:k] + every[k + 1:], box) >= 5.0 - 1e-9
    assert H._min_distance(ions["MG"][0], ions["MG"][1:], box) >= 6.0
    assert min(H._min_distance(p, solute, box) for p in ions["MG"]) >= 6.0
    # the same seed, the same places; another seed, others
    _m, _pos, _box, again = placed(7)
    assert all(np.allclose(ions[k], again[k]) for k in ions)
    _m, _pos, _box, other = placed(8)
    assert not np.allclose(ions["NA"], other["NA"])
    # the same waters listed in another order (OpenMM versions list them differently): the same places
    m1 = water_only()
    waters_res = [r for r in m1.topology.residues() if r.name == "HOH"]
    nm = m1.positions.value_in_unit(unit.nanometer)
    m2 = app.Modeller(m1.topology, m1.positions)
    m2.delete(waters_res)
    wt = app.Topology()
    chain = wt.addChain()
    wpos = []
    for r in reversed(waters_res):
        res = wt.addResidue("HOH", chain)
        atoms = {at.name: wt.addAtom(at.name, at.element, res) for at in r.atoms()}
        wpos += [nm[at.index] for at in r.atoms()]
        o = next(v for k, v in atoms.items() if k.startswith("O"))
        for k, v in atoms.items():
            if v is not o:
                wt.addBond(o, v)
    m2.add(wt, wpos * unit.nanometer)
    m2.topology.setPeriodicBoxVectors(m1.topology.getPeriodicBoxVectors())
    H.place_ions(m2, n_solute, counts, a, None)
    pos2 = np.array(m2.positions.value_in_unit(unit.angstrom))
    for kind in ("MG", "NA", "CL"):
        got = sorted(map(tuple, np.round([pos2[next(r.atoms()).index] for r in m2.topology.residues()
                                          if r.name == kind], 6)))
        assert got == sorted(map(tuple, np.round(ions[kind], 6))), kind
    # an AMOEBA system of the result is neutral
    system = ff.createSystem(m.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    mp = next(f for f in system.getForces() if isinstance(f, openmm.AmoebaMultipoleForce))
    total = sum(mp.getMultipoleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(mp.getNumMultipoles()))
    assert abs(total) < 1e-6
    # too many ions for the waters far enough apart: a clear error
    with pytest.raises(H.RunError, match="not enough waters to replace by ions"):
        H.place_ions(water_only(), n_solute, {"MG": 0, "NA": 400, "CL": 400}, a, None)


# ---------------------------------------------------------------------------------------------- water models
def water_box(waters=40):
    ff = app.ForceField(H.AMOEBA_FORCEFIELD)
    m = app.Modeller(app.Topology(), [])
    H.add_solvent(m, ff, dict(model="tip3p", numAdded=waters), None)
    return m


def water_values(system, topology):
    """The parameters of the first water of an AMOEBA system, as water_parameters gives them."""
    o, h, _h2 = H.waters(topology)[0]
    out = {}
    for f in system.getForces():
        if isinstance(f, openmm.AmoebaMultipoleForce):
            for i, el in ((o, "O"), (h, "H")):
                p = f.getMultipoleParameters(i)
                out.setdefault(el, {}).update({"charge": p[0]._value, "dipole": list(p[1]._value), "quadrupole": list(p[2]._value),
                           "thole": p[7], "damping": p[8], "polarity": p[9]._value,
                           "mass": system.getParticleMass(i)._value})
        elif isinstance(f, openmm.AmoebaVdwForce):
            for i, el in ((o, "O"), (h, "H")):
                p = f.getParticleParameters(i)
                sigma, eps = f.getParticleTypeParameters(p[5]) if f.getNumParticleTypes() else p[1:3]
                out.setdefault(el, {}).update(sigma=sigma._value, epsilon=eps._value, reduction=p[3])
        elif isinstance(f, openmm.CustomBondForce) and H.amoeba_force_name(f) == "AmoebaBondForce":
            out["bond"] = tuple(next(f.getBondParameters(k)[2] for k in range(f.getNumBonds())
                                     if o in f.getBondParameters(k)[:2]))
        elif isinstance(f, openmm.CustomAngleForce) and H.amoeba_force_name(f) == "AmoebaAngleForce":
            out["angle"] = tuple(next(f.getAngleParameters(k)[3] for k in range(f.getNumAngles())
                                      if f.getAngleParameters(k)[1] == o))
        elif isinstance(f, openmm.HarmonicBondForce):
            a, b, r0, k = next(f.getBondParameters(j) for j in range(f.getNumBonds())
                               if h in f.getBondParameters(j)[:2])
            out["ureybrad"] = (r0._value, k._value)
    return out


def assert_same(got, want):
    for key in ("O", "H"):
        for k, v in want[key].items():
            assert np.allclose(got[key][k], v, rtol=1e-9, atol=1e-15), (key, k, got[key][k], v)
    for key in ("bond", "angle", "ureybrad"):
        assert np.allclose(got[key], want[key], rtol=1e-9), (key, got[key], want[key])


def test_amoeba14_water_is_converted_as_openmm_converted_amoeba03():
    """The conversion of Tinker's numbers (water_parameters) gives exactly amoeba2018.xml's AMOEBA03 water from
    amoebabio18.prm's lines; the same conversion of water14.prm's lines is what the AMOEBA14 system has."""
    m = water_box()
    m.topology.setPeriodicBoxVectors(None)  # (40 waters: a box too small for the cutoffs; no cutoff instead)
    cfg = amoeba_cfg(water="amoeba03")
    _ff, system03 = H.amoeba_system(cfg, m.topology)
    assert_same(water_values(system03, m.topology), H.water_parameters(H.tinker_water(AMOEBA03_PRM)))
    _ff, system14 = H.amoeba_system(amoeba_cfg(water="amoeba14"), m.topology)
    want = H.water_parameters(H.tinker_water(H.WATER14_PRM))
    assert_same(water_values(system14, m.topology), want)
    assert water_values(system14, m.topology)["O"]["sigma"] == pytest.approx(0.35791 / 2)
    # every water changed, the rest of the system kept; the energies differ
    assert len(H.waters(m.topology)) == 40

    def energy(system):
        ctx = openmm.Context(system, openmm.VerletIntegrator(0.001), REFERENCE)
        ctx.setPositions(m.positions)
        return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)

    e03, e14 = energy(system03), energy(system14)
    assert np.isfinite(e14) and abs(e14 - e03) > 1.0


# ---------------------------------------------------------------------------------------------- refusals
@pytest.mark.parametrize("build, expect", [
    (dict(sequence="GC", partner="none"), "G A:1: it has no hydrogens (AMOEBA needs every one"),
    (dict(sequence="GC", partner="none", hydrogens=True, phosphate5=True), "G A:1: a 5'-phosphate"),
    (dict(sequence="GAG", pairing="hoogsteen", hydrogens=True), "N3-protonated cytidine(s) CH"),
])
def test_the_setup_refuses_what_amoeba_cannot_describe(tmp_path, build, expect):
    path = write(tmp_path / "s.pdb", B.build_helix(**build))
    s = TOOL.normalise(dict(TINY, source="amoeba", stages=[dict(name="m", kind="min")]))
    node = PlanNode(id="o", tool="openmm-md", step=2, settings=s, files={"structure": path})
    plan = Plan(WorkflowParams(project_name="amo", stamp=STAMP, nodes=[node]), str(tmp_path / "plan"))
    cfg = TOOL.helper_settings(plan.steps["o"].settings, plan.steps["o"].ctx)
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        with pytest.raises(H.RunError) as exc:
            H.setup_command(cfg)
    finally:
        os.chdir(cwd)
    assert expect in str(exc.value), str(exc.value)
