"""Writes dl7_followup.mdatk.toml next to this file: the follow-up runs of the DL7 validation (docs/VALIDATION_DL7.md,
*Follow-up runs*).  The first runs (dl7_validation.mdatk.toml, 12 x 1 us) under-populate the junction state of the
NMR (alpha or zeta trans at P5) in every arm, and a maximum-entropy reweighting to t4's restraints asks for it to be
0.4-0.7 kcal/mol lower.  These arms ask why, each against one question, at a fraction of the first runs' cost
(1.8 us in all against 12 us):

  S21, S24  stability: MDATK's builder model (mdatk build helix --seq 'GCG(L)TGCG'), which starts in the NMR's
            junction state (alpha trans at P4 and P5, epsilon trans); OL21 / OL24 as arms A / B; 3 x 50 ns, a
            1 ns NPT equilibration so that a fast decay is seen.  Does the force field hold the state?
  N21       NMR conditions: S21 in the NMR's buffer (Blommers et al.: 200 mM NaCl and 80 mM sodium phosphate,
            pH 6.0, about 285 mM Na+; here NaCl at 285 mM, the phosphate anions as chloride) at the NMR's 25 C;
            3 x 50 ns.  Does the salt move the junction?
  J21, J24  a junction torsion correction: arms A / B (the paper's minimised duplex, MDATK's L-DNA) with one
            torsion term added to zeta of t4 only (C3'(4)-O3'(4)-P(5)-O5'(5)), k (1 + cos zeta), which lowers trans
            against gauche by 1.5 k: k = 0.45 (OL21) and 0.49 (OL24) kcal/mol, the free-energy changes at P5 of
            the first runs' reweighting (-0.68, -0.73) over 1.5.  One parameter per force field, fitted to t4's
            restraints in arms A / B; the test is what it was not fitted to: the non-NOEs, the 200 ms intensities,
            P4 and P6, chi and the sugars.  3 x 200 ns.
  R21       NOE-restrained: arm A with the 23 observed NOEs as upper-bound restraints (noe_restraints.py; soft,
            instantaneous: time averaging is documented for sander, the runs use pmemd.cuda); 3 x 50 ns.  Which junction state does
            an ensemble held to the NOE upper bounds take, and does it meet the non-NOEs and intensities?

Every arm keeps the first runs' protocol otherwise (298 K, 12 A cutoff, Langevin, Monte Carlo barostat, the terminal
pairs held, TIP3P, 16 A cubic box).  The analysis step scores every arm against Tables 3 and 4 with the intensities
and, in 10 blocks per replica, how the junction state holds (dl7_analysis.py --blocks 10).  Disable the arms you do not
want before writing the scripts: each is independent.

Usage: python3 validation/dl7/make_followup_plan.py [--check]   (--check: plan it and print the issues)
First: python3 validation/dl7/fetch_dl7.py (the paper's minimised duplexes into validation/dl7/data/).
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

from make_plan import ENV, SEQUENCE, SOLUTE_HEAVY, TERMINAL_PAIRS, build_settings, script  # noqa: E402

from mdatk.config import Project  # noqa: E402
from mdatk.workflows.plan import Plan, add_node, connect  # noqa: E402

REPLICAS = 3
BUILDER_SEQUENCE = "GCG(L)TGCG"
NMR_NA_MM = 285.0  # mM Na+ of the NMR buffer: 200 mM NaCl + 80 mM sodium phosphate at pH 6.0 (H2PO4- 94 %)
# the junction correction: k (1 + cos zeta) on zeta of t4, k = -ddG(P5) / 1.5 of the first runs (arms A, B)
JUNCTION_K = {"ol21": 0.45, "ol24": 0.49}
JUNCTION_TORSION = ":4@C3' :4@O3' :5@P :5@O5'"
# arm: (force field, start, production ns, frame interval ps, salt mM, junction correction, NOE restraints)
ARMS = {
    "S21": ("ol21", "builder", 50, 10, 150.0, False, False),
    "S24": ("ol24", "builder", 50, 10, 150.0, False, False),
    "N21": ("ol21", "builder", 50, 10, NMR_NA_MM, False, False),
    "J21": ("ol21", "paper", 200, 40, 150.0, True, False),
    "J24": ("ol24", "paper", 200, 40, 150.0, True, False),
    "R21": ("ol21", "paper", 50, 10, 150.0, False, True),
}


def junction_parmed(ff):
    """The ParmEd command of the junction correction (1-4 terms not counted twice: the four atoms already have a
    dihedral; checked with sander: with k = 0 every energy term is unchanged)."""
    return f"addDihedral {JUNCTION_TORSION} {JUNCTION_K[ff]:.2f} 1 0.0 1.2 2.0"


def stages(seed, prod_ns, frame_ps):
    """The first runs' protocol with a 1 ns NPT equilibration and ``prod_ns`` of production in segments of 10 or
    50 ns (10 ns: the 50 ns arms; 50 ns: the 200 ns arms), a frame every ``frame_ps``."""
    common = dict(temp0=298.0, cut=12.0, thermostat="langevin", gamma_ln=1.0, distres=True)

    def st(**kw):
        return dict(common, **kw)

    seg_ns = 10 if prod_ns <= 50 else 50
    seg_steps = int(seg_ns * 1000 / 0.002)
    every = int(frame_ps / 0.002)
    return [
        st(name="min1", title="Minimise, solute heavy atoms restrained", kind="min", maxcyc=5000, ncyc=2500,
           posres=True, posres_mask=SOLUTE_HEAVY, posres_wt=10.0),
        st(name="min2", title="Minimise, unrestrained", kind="min", maxcyc=5000, ncyc=2500),
        st(name="heat", title="Heat to 298 K (200 ps NVT, 1 fs), solute heavy atoms restrained", kind="md",
           nstlim=200_000, dt=0.001, ensemble="nvt", tempi=0.0, ramp=True, ramp_steps=100_000, restart="new",
           posres=True, posres_mask=SOLUTE_HEAVY, posres_wt=10.0, ig=seed + 3),
        st(name="eq-nvt", title="Unrestrained NVT (400 ps)", kind="md", nstlim=200_000, dt=0.002, ensemble="nvt",
           restart="continue", ig=seed + 4),
        st(name="eq-npt", title="NPT equilibration (1 ns, Monte Carlo barostat)", kind="md", nstlim=500_000,
           dt=0.002, ensemble="npt", barostat="mc", pres0=1.0, restart="continue", ig=seed + 5),
        st(name="prod", title=f"Production ({prod_ns} ns NPT, a frame every {frame_ps} ps)", kind="md",
           nstlim=seg_steps, dt=0.002, ensemble="npt", barostat="mc", pres0=1.0, restart="continue",
           ntpr=every, ntwx=every, ntwr=min(seg_steps, 500_000), segments=prod_ns // seg_ns, production=True),
    ]


def plan():
    p = Project()
    p.notes = ("DL7 follow-up runs: stability of the NMR junction state, NMR conditions, a junction torsion "
               "correction and NOE-restrained MD; see validation/dl7/README.md and docs/VALIDATION_DL7.md.")
    wf = p.workflow
    wf.project_name = "dl7-followup"
    add_node(wf, "note", 40, 40, title="What this runs", settings=dict(text=(
        "Follow-up runs of the DL7 validation, 1.8 us in all (the first runs: 12 us). S21 / S24: MDATK's builder "
        "model, built in the NMR's junction state, 3 x 50 ns with OL21 / OL24: does the force field hold it? N21: "
        "S21 in the NMR's buffer (285 mM Na+). J21 / J24: arms A / B with one torsion term on zeta of t4 (k = 0.45 "
        "/ 0.49 kcal/mol, from the first runs' reweighting), 3 x 200 ns, tested on what it was not fitted to. R21: "
        "arm A held to the 23 NOE upper bounds, 3 x 50 ns. The analysis scores every arm against Tables 3 and 4, "
        "the 200 ms intensities and, in 10 blocks per replica, how the junction state holds. Disable the arms you do "
        "not need: each is independent.\n\nFirst fetch the paper's files: python3 validation/dl7/fetch_dl7.py.\n\n"
        + ENV)))
    noe = add_node(wf, "input-file", 40, 160, title="NOEs and non-NOEs (Blommers et al. 1994, Table 4)",
                   settings=dict(path="dl7_noe_bounds.csv", kind="table"))
    nmr = add_node(wf, "input-file", 320, 160, title="Sugars and chi (Blommers et al. 1994, Table 3)",
                   settings=dict(path="dl7_residues_nmr.csv", kind="table"))
    model = add_node(wf, "structure-builder", 40, 300, title="DL7 in the NMR's junction state (MDATK builder)",
                     settings=dict(mode="helix", nucleic_acid="dna", sequence=BUILDER_SEQUENCE, partner_mode="auto",
                                   chirality="D", chains="A,B", start1=1, start2=8, scheme="amber", hydrogens=True))
    model.folder_tag = "builder"
    minis = {}
    for ff in ("ol21", "ol24"):
        if any(a[0] == ff and a[1] == "paper" for a in ARMS.values()):
            minis[ff] = add_node(wf, "input-file", 40, 460 + 160 * len(minis),
                                 title=f"DL7 minimised duplex ({ff.upper()}, Bao, Xu & Huang)",
                                 settings=dict(path=f"data/DL7/{ff}/mini.pdb", kind="pdb"))
    arms, y = {}, 300
    for k, (arm, (ff, start, prod_ns, frame_ps, salt, junction, restrained)) in enumerate(ARMS.items()):
        settings = dict(build_settings(ff), salt_conc=salt)
        what = [ff.upper(), "builder model" if start == "builder" else "paper's minimised duplex"]
        if salt != 150.0:
            what.append(f"{salt:g} mM Na+")
        if junction:
            settings["parmed_extra"] = junction_parmed(ff)
            what.append(f"zeta(t4) term k {JUNCTION_K[ff]:.2f}")
        if restrained:
            what.append("NOE upper bounds")
        build = add_node(wf, "amber-build", 600, y, title=f"Arm {arm}: " + ", ".join(what), settings=settings)
        build.folder_tag = arm
        if start == "builder":
            connect(wf, model.id, "pdb", build.id, "structure")
        else:
            connect(wf, minis[ff].id, "file", build.id, "structure")
        rst = add_node(wf, "amber-restraints", 880, y, title=f"Terminal pairs held ({arm})",
                       settings=dict(sequence=SEQUENCE, dotbracket=TERMINAL_PAIRS, rk2=5.0, rk3=5.0))
        rst.folder_tag = arm
        connect(wf, build.id, "topology", rst.id, "topology")
        restraints = (rst, "restraints")
        if restrained:
            noes = script(wf, f"NOE upper bounds and terminal pairs ({arm})", "noe_restraints.py", 1160, y + 60,
                          inputs=[dict(name="top", kind="parm7"), dict(name="noe", kind="table"),
                                  dict(name="pairs", kind="dist")],
                          outputs=[dict(name="restraints", kind="dist", file="noe_restraints.dist")],
                          arguments="{in:top} {in:noe} {out:restraints} --merge {in:pairs}")
            noes.folder_tag = arm
            connect(wf, build.id, "topology", noes.id, "top")
            connect(wf, noe.id, "file", noes.id, "noe")
            connect(wf, rst.id, "restraints", noes.id, "pairs")
            restraints = (noes, "restraints")
        mds = []
        for r in range(1, REPLICAS + 1):
            seed = 7000 + 1000 * k + 10 * r
            md = add_node(wf, "amber-md", 1440, y + 100 * (r - 1), title=f"Arm {arm}, replica {r}",
                          settings=dict(stages=stages(seed, prod_ns, frame_ps)))
            md.folder_tag = f"{arm}-rep{r}"
            connect(wf, build.id, "topology", md.id, "topology")
            connect(wf, build.id, "coordinates", md.id, "coordinates")
            connect(wf, restraints[0].id, restraints[1], md.id, "restraints")
            mds.append(md)
        arms[arm] = (build, mds)
        y += 340
    inputs = [dict(name="noe", kind="table"), dict(name="residues", kind="table")]
    args = ["--noe {in:noe} --residues {in:residues} --blocks 10"]
    for arm in arms:
        a = arm.lower()
        inputs += [dict(name=f"{a}_top", kind="parm7"), dict(name=f"{a}_traj", kind="nc", multiple=True)]
        args.append(f'--arm {arm} {{in:{a}_top}} "$MDATK_IN_{arm.upper()}_TRAJ"')
    analysis = script(wf, "DL7 follow-up against the NMR data", "dl7_analysis.py", 1720, 900, inputs=inputs,
                      outputs=[dict(name="report", kind="text", file="dl7_followup.txt"),
                               dict(name="table", kind="table", file="dl7_followup_noe.csv"),
                               dict(name="intensities", kind="table", file="dl7_followup_intensities.csv"),
                               dict(name="blocks", kind="table", file="dl7_followup_blocks.csv"),
                               dict(name="junction", kind="table", file="dl7_followup_junction.csv")],
                      arguments=" ".join(args) + " -o {out:report} --table {out:table} --intensity-table "
                                "{out:intensities} --blocks-table {out:blocks} --junction-table {out:junction}")
    connect(wf, noe.id, "file", analysis.id, "noe")
    connect(wf, nmr.id, "file", analysis.id, "residues")
    for arm, (build, mds) in arms.items():
        a = arm.lower()
        connect(wf, build.id, "topology", analysis.id, f"{a}_top")
        for md in mds:
            connect(wf, md.id, "trajectory", analysis.id, f"{a}_traj")
    return p


def main(argv):
    project = plan()
    if "--check" in argv:
        for node in project.workflow.nodes:  # as a saved project is read: the files next to this script
            if node.tool == "user-script":
                node.settings["script_file"] = os.path.join(HERE, node.settings["script_file"])
            if node.tool == "input-file":
                node.settings["path"] = os.path.join(HERE, node.settings["path"])
        result = Plan(project.workflow, root=os.path.join(HERE, "_check"), stamp="check")
        issues = list(result.issues) + [i for s in result.steps.values() for i in s.issues]
        for i in issues:
            if i.level != "info":
                print(f"{i.level}: {i.message}")
        errors = sum(i.level == "error" for i in issues)
        print(f"{len(result.order)} steps, {errors} errors, {sum(i.level == 'warning' for i in issues)} warnings")
        return 1 if errors else 0
    path = os.path.join(HERE, "dl7_followup.mdatk.toml")
    project.save(path)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
