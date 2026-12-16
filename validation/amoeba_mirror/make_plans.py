"""Writes the two AMOEBA mirror validation plans next to this file:

mirror_check.mdatk.toml    step 1: one L duplex, solvated with AMOEBA as a production run would be (PME,
                           mutual polarisation, AMOEBA03 water, Na+/Cl-/Mg2+, truncated octahedron), then
                           mirror_check.py compares the energies by force and the forces of the whole periodic
                           system and of its mirror image on the Reference platform (1e-8 relative).
mirror_compare.mdatk.toml  step 2: the same duplex as D and as L, three independent AMOEBA replicas of each
                           (20 ns production each), then mirror_compare.py maps the L torsions onto D by the sign
                           rules of Bao, Xu & Huang (JCTC 2026) and compares them with D within the replica scatter.

Usage: python3 validation/amoeba_mirror/make_plans.py [--check]
--check: plan both projects and print their issues instead of writing them (exit 1 on an error).
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # the MDATK source tree

from mdatk.config import Project  # noqa: E402
from mdatk.workflows.plan import Plan, add_node, connect  # noqa: E402

SEQUENCE = "GGUAGCUACC"  # a 10-bp duplex with one G-U wobble pair (the partner's U6)
PARTNER = "GGUAGUUACC"
ENV_NOTE = ("Set the Environment of the OpenMM and custom-script steps (conda environment or module lines) and the "
            "cluster profile of the OpenMM steps before writing the scripts: the custom scripts need Python with "
            "OpenMM (step 1) or MDAnalysis (step 2).")


def builder(wf, chirality, x, y):
    return add_node(wf, "structure-builder", x, y, title=f"{chirality} duplex", settings=dict(
        mode="helix", nucleic_acid="rna", sequence=SEQUENCE, partner_mode="explicit", partner=PARTNER,
        chirality=chirality, hydrogens=True))


def stage(name, title, kind, **kw):
    return dict(dict(name=name, title=title, kind=kind, distres=False), **kw)


def md_stages(seed):
    """MDATK's AMOEBA stages without the helix-pair restraints (no DISANG file), the production 20 ns at 1 fs: four
    segments of 5,000,000 steps (a stage runs 'segments' runs of nstlim steps each).
    The heating and equilibration stages have their own seeds (seed + stage number), the production none (a
    fixed seed would repeat the same random forces in every segment), so the replicas are independent."""
    return [
        stage("min1", "Minimize water/ions, RNA restrained", "min", maxcyc=2000, posres=True),
        stage("min2", "Unrestrained min", "min", maxcyc=2000),
        stage("heat", "Heat 0 -> 300 K, RNA restrained", "md", nstlim=25000, restart="new", ensemble="nvt",
              tempi=0.0, temp0=300.0, posres=True, posres_wt=5.0, ig=seed + 3),
        stage("eq", "NPT eq, light restraint", "md", nstlim=50000, restart="continue", posres=True,
              posres_wt=1.0, ig=seed + 4),
        stage("eq-free", "Unrestrained NPT eq", "md", nstlim=50000, restart="continue", ig=seed + 5),
        stage("prod", "Production 20 ns", "md", nstlim=5_000_000, restart="continue", ntpr=5000, ntwx=10000,
              ntwr=100000, segments=4, production=True),  # no fixed seed: segments would repeat it
    ]


def custom_script(wf, title, script, x, y, inputs, outputs, arguments):
    return add_node(wf, "user-script", x, y, title=title, settings=dict(
        source="file", script_file=script, interpreter="python3", arguments=arguments, inputs=inputs,
        outputs=outputs))


def mirror_check():
    p = Project()
    p.notes = ("AMOEBA mirror validation, step 1: the whole periodic system against its mirror image. "
               "See validation/amoeba_mirror/make_plans.py.")
    wf = p.workflow
    wf.project_name = "mirror1"
    add_node(wf, "note", 40, 40, title="What this checks", settings=dict(text=(
        "The OpenMM step's own setup checks the L chains alone in vacuum. This plan checks the full system a "
        "production run uses: an L duplex solvated with AMOEBA03 water, Na+/Cl- at 0.1 M plus two Mg2+, in a "
        "truncated octahedron, PME multipoles and mutual polarisation. mirror_check.py rebuilds the system with "
        "the step's own helper and compares every force's energy and the forces of the system and its mirror "
        "image (x -> -x, box mirrored) on the Reference platform: they must agree to 1e-8 relative.\n\n"
        "Your own L aptamer instead: replace the builder with an Input file step (and Add hydrogens if it has "
        "none) feeding the OpenMM step's structure.\n\n" + ENV_NOTE)))
    b = builder(wf, "L", 40, 260)
    o = add_node(wf, "openmm-md", 360, 260, title="AMOEBA setup (solvated L duplex)", settings=dict(
        source="amoeba", mg_count=2,
        stages=[stage("min", "Short minimisation (the check uses the setup state)", "min", maxcyc=200)]))
    c = custom_script(wf, "Mirror check (periodic, Reference)", "mirror_check.py", 680, 260,
                      inputs=[dict(name="system", kind="pdb")],
                      outputs=[dict(name="report", kind="text", file="mirror_check.txt")],
                      arguments="{in:system} Reference {out:report}")
    connect(wf, b.id, "pdb", o.id, "structure")
    connect(wf, o.id, "system", c.id, "system")
    return p


def mirror_compare():
    p = Project()
    p.notes = ("AMOEBA mirror validation, step 2: D and L duplexes, three replicas each, compared after the sign "
               "rules of Bao, Xu & Huang (JCTC 2026). See validation/amoeba_mirror/make_plans.py.")
    wf = p.workflow
    wf.project_name = "mirror2"
    add_node(wf, "note", 40, 40, title="What this checks", settings=dict(text=(
        "The same duplex simulated as D and as L with AMOEBA, three independent replicas of each (own ion "
        "placement and velocity seeds), 20 ns of production at 1 fs each (4 segments of 5 ns). "
        "mirror_compare.py negates every L torsion (P comes out as P + 180) and compares alpha..zeta, chi and P "
        "with D: the Jensen-Shannon divergence between D and mapped L must be within the largest divergence "
        "between two replicas of one hand. Longer runs: more segments of 5 ns in the production stage of every "
        "replica.\n\n" + ENV_NOTE)))
    hands = {}
    for row, hand in enumerate(("D", "L")):
        b = builder(wf, hand, 40, 260 + 420 * row)
        reps = []
        for k in range(1, 4):
            seed = (100 if hand == "D" else 200) * 10 + 10 * k  # D: 1010, 1020, 1030; L: 2010, 2020, 2030
            o = add_node(wf, "openmm-md", 360, 140 + 420 * row + 120 * k, title=f"AMOEBA {hand} replica {k}",
                         settings=dict(source="amoeba", ion_seed=seed, stages=md_stages(seed)))
            o.folder_tag = f"{hand}-rep{k}"
            connect(wf, b.id, "pdb", o.id, "structure")
            reps.append(o)
        hands[hand] = reps
    c = custom_script(wf, "D vs mapped L", "mirror_compare.py", 720, 560,
                      inputs=[dict(name="d_traj", kind="dcd", multiple=True),
                              dict(name="l_traj", kind="dcd", multiple=True)],
                      outputs=[dict(name="report", kind="text", file="mirror_compare.txt"),
                               dict(name="table", kind="table", file="mirror_compare.csv")],
                      arguments='"$MDATK_IN_D_TRAJ" "$MDATK_IN_L_TRAJ" {out:report} {out:table}')
    for hand, port in (("D", "d_traj"), ("L", "l_traj")):
        for o in hands[hand]:
            connect(wf, o.id, "trajectory", c.id, port)
    return p


PLANS = {"mirror_check.mdatk.toml": mirror_check, "mirror_compare.mdatk.toml": mirror_compare}


def main(argv):
    check = "--check" in argv
    bad = 0
    for name, make in PLANS.items():
        project = make()
        path = os.path.join(HERE, name)
        if check:
            for node in project.workflow.nodes:  # as a saved project is read: the script next to this file
                if node.tool == "user-script":
                    node.settings["script_file"] = os.path.join(HERE, node.settings["script_file"])
            plan = Plan(project.workflow, root=os.path.join(HERE, "_check"), stamp="check")
            issues = list(plan.issues) + [i for s in plan.steps.values() for i in s.issues]
            for i in issues:
                print(f"{name}: {i.level}: {i.message}")
            bad += any(i.level == "error" for i in issues)
            print(f"{name}: {len(plan.order)} steps, "
                  f"{sum(i.level == 'error' for i in issues)} errors, {sum(i.level == 'warning' for i in issues)} "
                  "warnings")
        else:
            project.save(path)
            print(f"wrote {path}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
