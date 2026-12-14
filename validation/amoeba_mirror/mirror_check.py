"""Mirror check of a solvated AMOEBA system (validation step 1).

The OpenMM step's setup checks the L chains alone, in vacuum or generalized Kirkwood.  This checks the whole
periodic system the run uses: PME multipoles, mutual polarisation through water and ions, and the box.  It
loads the OpenMM step's own helper (the ``*_openmm_*.py`` next to the system PDB) and rebuilds the system exactly
as the run does (force field, water model, cutoffs, polarisation), takes the positions and box of the setup's
state (``*_setup_*.xml``), and compares the energy of every force and the forces of the system and of its mirror
image (x -> -x for every atom; the box mirrored as well, written in OpenMM's reduced form).  Water and ions
have no hand, so the two must agree to rounding: 1e-8 relative on the Reference platform (double precision),
1e-6 on another.

Usage: python3 mirror_check.py SYSTEM_PDB [PLATFORM] [REPORT]
SYSTEM_PDB: the OpenMM step's *_system_*.pdb (its helper and setup state are found next to it).  PLATFORM:
Reference (default), CPU, CUDA (double precision) or OpenCL.  REPORT: the text report (default
mirror_check.txt).  Exit status 0: passed; 1: the energies or forces differ; 2: a file is missing.
"""

import importlib.util
import os
import sys
import time

import numpy as np


def sibling(system_pdb, tag, ext):
    folder, base = os.path.split(os.path.abspath(system_pdb))
    if "_system_" not in base:
        raise SystemExit(f"ERROR: {system_pdb} is not an OpenMM step's *_system_*.pdb")
    path = os.path.join(folder, base.replace("_system_", f"_{tag}_")[: -len(".pdb")] + ext)
    if not os.path.isfile(path):
        print(f"ERROR: {path} not found (run the OpenMM step's setup first)", file=sys.stderr)
        sys.exit(2)
    return path


def load_helper(path):
    spec = importlib.util.spec_from_file_location("mdatk_openmm_helper", path)
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)  # (its main() runs only as a script)
    return helper


def mirrored_box(vectors):
    """The box of the mirror image (x -> -x) in OpenMM's reduced form: a = (ax, 0, 0) stays (its mirror -a spans
    the same lattice), b and c have their x components negated (|bx| and |cx| unchanged, so still reduced)."""
    a, b, c = (np.array(v, dtype=float) for v in vectors)
    return a, b * [-1.0, 1.0, 1.0], c * [-1.0, 1.0, 1.0]


def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 2
    system_pdb = argv[0]
    platform_name = argv[1] if len(argv) > 1 and argv[1] else "Reference"
    report = argv[2] if len(argv) > 2 and argv[2] else "mirror_check.txt"
    helper = load_helper(sibling(system_pdb, "openmm", ".py"))
    state_xml = sibling(system_pdb, "setup", ".xml")
    mm, _app, unit = helper._openmm()
    cfg = helper.SETTINGS
    if cfg.get("source") != "amoeba":
        print("ERROR: the OpenMM step does not use AMOEBA", file=sys.stderr)
        return 2
    lines = []

    def say(text):
        print(text)
        lines.append(text)

    started = time.time()
    pdb, _atoms, residues, _links = helper.load_structure(system_pdb, os.path.abspath("mirror_check_scratch"))
    _ff, system = helper.amoeba_system(cfg, pdb.topology)
    names = []
    for k, force in enumerate(system.getForces()):
        force.setForceGroup(k % 32)
        names.append(helper.amoeba_force_name(force) or type(force).__name__)
    with open(state_xml) as fh:
        state = mm.XmlSerializer.deserialize(fh.read())
    xyz = np.array(state.getPositions().value_in_unit(unit.nanometer))
    box = [v.value_in_unit(unit.nanometer) for v in state.getPeriodicBoxVectors()]
    nl = sum(1 for r in residues if r["nucleotide"] and r["hand"] == "L")
    nd = sum(1 for r in residues if r["nucleotide"] and r["hand"] == "D")
    say(f"system: {system_pdb}")
    say(f"atoms: {system.getNumParticles()}, nucleotides: {nl} L, {nd} D; water: {cfg['amoeba'].get('water')}; "
        f"polarisation: {cfg['amoeba'].get('polarization')} ({cfg['amoeba'].get('induced_eps')} D)")
    say("box (nm): " + "; ".join(" ".join(f"{x:.4f}" for x in v) for v in box))

    platform = mm.Platform.getPlatformByName(platform_name)
    props = {"Precision": "double"} if platform_name in ("CUDA", "OpenCL") else {}
    tol = 1e-8 if platform_name == "Reference" or props else 1e-6

    def evaluate(coords, vectors):
        ctx = mm.Context(system, mm.VerletIntegrator(0.001), platform, props)
        ctx.setPeriodicBoxVectors(*[mm.Vec3(*v) for v in vectors])
        ctx.setPositions(coords)
        energies = [ctx.getState(getEnergy=True, groups={k}).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole) for k in range(min(len(names), 32))]
        forces = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer)
        return energies, np.array(forces)

    flip = np.array([-1.0, 1.0, 1.0])
    e1, f1 = evaluate(xyz, box)
    e2, f2 = evaluate(xyz * flip, mirrored_box(box))
    say(f"platform: {platform_name}{' (double precision)' if props else ''}; tolerance {tol:g} relative")
    say(f"{'energy by force (kJ/mol)':32s} {'structure':>18s} {'mirror image':>18s} {'relative':>10s}")
    worst, bad = 0.0, []
    for name, x, y in zip(names, e1, e2):
        rel = abs(x - y) / max(1.0, abs(x))
        worst = max(worst, rel)
        say(f"{name:32s} {x:18.6f} {y:18.6f} {rel:10.1e}")
        if rel > tol:
            bad.append(name)
    frel = float(np.abs(f2 - f1 * flip).max()) / max(1.0, float(np.abs(f1).max()))
    say(f"{'forces (largest difference)':32s} {'':18s} {'':18s} {frel:10.1e}")
    if frel > tol:
        bad.append("forces")
    worst = max(worst, frel)
    verdict = ("FAILED: " + ", ".join(bad) + " differ between the structure and its mirror image") if bad else \
        f"PASSED: the structure and its mirror image agree (largest relative difference {worst:.1e})"
    say(verdict)
    say(f"time: {time.time() - started:.0f} s")
    with open(report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
