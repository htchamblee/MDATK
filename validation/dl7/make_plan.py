"""Writes dl7_validation.mdatk.toml next to this file: MDATK's D/L-DNA junction handling against DL7's NMR data
(docs/VALIDATION_DL7.md).

DL7 is d(GCG-(L)TGCG).d(CGCACGC), a 7-bp B-DNA duplex with one L-thymidine (t4); its NMR data are Blommers,
Tondelli & Garbesi's (Biochemistry 1994, Tables 3 and 4); Bao, Xu & Huang (J. Chem. Theory Comput. 2026) simulated it
with unflipped force fields, and their deposited systems are the baseline.  Four arms, three replicas each, the
paper's protocol:

  A    OL21, MDATK's mirrored L-DNA and junction convention (built by MDATK from the paper's minimised duplex)
  B    OL24, the same
  C21  OL21 unflipped: the paper's own topology and coordinates (t4 with D-DNA types)
  C24  OL24 unflipped, the same

Before any MD, the mirror checks: A's and B's build against the build of the mirrored duplex (every term must agree),
and the paper's systems against their mirrored coordinates (the dihedral term must not: that is what differs).  The
analysis step compares every arm with Blommers et al.'s Tables 3 and 4 (dl7_analysis.py).

Usage: python3 validation/dl7/make_plan.py [--check]   (--check: plan it and print the issues instead of writing)
First: python3 validation/dl7/fetch_dl7.py (the paper's DL7 files into validation/dl7/data/).
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

from mdatk.config import Project  # noqa: E402
from mdatk.workflows.plan import Plan, add_node, connect  # noqa: E402

SEQUENCE = "GCGTGCG CGCACGC"
TERMINAL_PAIRS = "(.....( ).....)"  # G1-C14 and G7-C8 only (the paper restrains the terminal base pairs)
SOLUTE_HEAVY = ":1-14&!@H="
REPLICAS = 3
ENV = ("Set the Environment of every step before writing the scripts: the Amber steps and the mirror checks need "
       "AmberTools (tleap, cpptraj, sander; the MD stages pmemd.cuda), the analysis Python with MDAnalysis. Set the "
       "cluster profile of the MD steps.")


def build_settings(ff):
    """The paper's set-up: TIP3P, a cubic box at least 16 A from the solute, neutralised, 150 mM NaCl; DNA only."""
    return dict(rna_ff="none", nbfix19=False, bph0=False, dna_ff=ff, ldna_library="auto", water="tip3p", box="cubic",
                buffer=16.0, neutralize=True, cation="Na+", salt_mode="concentration", salt_conc=150.0)


def stages(seed, settle=False):
    """The paper's protocol (docs/VALIDATION_DL7.md): 298 K, 12 A cutoff, Langevin (gamma 1/ps), Monte Carlo
    barostat, the terminal pairs held in every stage; 1 us of production in 10 segments of 100 ns (a stage runs
    'segments' runs of nstlim steps each: 50,000,000 steps at 2 fs), a frame every
    40 ps.  The heating and equilibration stages have their own seeds; the production none (a fixed seed would
    repeat the same random forces in every segment).

    settle: the C arms' extra NPT stage before eq-npt, 200 ps as 40 pmemd runs of 5 ps.  The paper's systems start at
    0.74 g/cc (MDATK's builds at 0.81), and pmemd.cuda sets its non-bonded grid once per run: in one 10 ns run the box
    shrinks too far within 14 ps and pmemd.cuda stops ("Periodic box dimensions have changed too much").  Each
    segment is a new run, with a new grid for the box it starts from."""
    common = dict(temp0=298.0, cut=12.0, thermostat="langevin", gamma_ln=1.0, distres=True)

    def st(**kw):
        return dict(common, **kw)

    return [
        st(name="min1", title="Minimise, solute heavy atoms restrained", kind="min", maxcyc=5000, ncyc=2500,
           posres=True, posres_mask=SOLUTE_HEAVY, posres_wt=10.0),
        st(name="min2", title="Minimise, unrestrained", kind="min", maxcyc=5000, ncyc=2500),
        st(name="heat", title="Heat to 298 K (200 ps NVT, 1 fs), solute heavy atoms restrained", kind="md",
           nstlim=200_000, dt=0.001, ensemble="nvt", tempi=0.0, ramp=True, ramp_steps=100_000, restart="new",
           posres=True, posres_mask=SOLUTE_HEAVY, posres_wt=10.0, ig=seed + 3),
        st(name="eq-nvt", title="Unrestrained NVT (400 ps)", kind="md", nstlim=200_000, dt=0.002, ensemble="nvt",
           restart="continue", ig=seed + 4),
    ] + ([
        st(name="settle", title="NPT density settling (200 ps as 40 runs of 5 ps, for pmemd.cuda's grid)", kind="md",
           nstlim=2_500, dt=0.002, ensemble="npt", barostat="mc", pres0=1.0, restart="continue", ntwx=0,
           ntwr=2_500, segments=40),
    ] if settle else []) + [
        st(name="eq-npt", title="NPT equilibration (10 ns, Monte Carlo barostat)", kind="md", nstlim=5_000_000,
           dt=0.002, ensemble="npt", barostat="mc", pres0=1.0, restart="continue", ig=seed + 5),
        st(name="prod", title="Production (1 us NPT, a frame every 40 ps)", kind="md", nstlim=50_000_000, dt=0.002,
           ensemble="npt", barostat="mc", pres0=1.0, restart="continue", ntpr=20_000, ntwx=20_000, ntwr=500_000,
           segments=10, production=True),
    ]


def script(wf, title, name, x, y, inputs, outputs, arguments):
    return add_node(wf, "user-script", x, y, title=title, settings=dict(
        source="file", script_file=name, interpreter="python3", arguments=arguments, inputs=inputs, outputs=outputs))


def plan():
    p = Project()
    p.notes = ("DL7 validation of MDATK's D/L-DNA junctions against the NMR data: see validation/dl7/README.md and "
               "docs/VALIDATION_DL7.md.")
    wf = p.workflow
    wf.project_name = "dl7"
    add_node(wf, "note", 40, 40, title="What this runs", settings=dict(text=(
        "DL7, d(GCG-(L)TGCG).d(CGCACGC): MDATK's mirrored L-DNA and junction convention (arms A: OL21, B: OL24, "
        "built from the paper's minimised duplex) against the paper's unflipped systems (C21, C24), three replicas "
        "of 1 us each, the paper's protocol. The mirror checks run first (no MD): A's and B's builds must agree with "
        "the builds of their mirror images term by term; the paper's systems differ in the dihedral term. The "
        "analysis compares every arm with Blommers et al.'s NMR data (1994): 23 NOEs and 41 non-NOEs (Table 4), "
        "every sugar's S-type fraction and every chi (Table 3).\n\n"
        "First fetch the paper's files: python3 validation/dl7/fetch_dl7.py.\n\n" + ENV)))
    noe = add_node(wf, "input-file", 40, 160, title="NOEs and non-NOEs (Blommers et al. 1994, Table 4)",
                   settings=dict(path="dl7_noe_bounds.csv", kind="table"))
    nmr = add_node(wf, "input-file", 320, 160, title="Sugars and chi (Blommers et al. 1994, Table 3)",
                   settings=dict(path="dl7_residues_nmr.csv", kind="table"))
    arms = {}
    y = 300
    for arm, ff in (("A", "ol21"), ("B", "ol24")):
        mini = add_node(wf, "input-file", 40, y, title=f"DL7 minimised duplex ({ff.upper()})",
                        settings=dict(path=f"data/DL7/{ff}/mini.pdb", kind="pdb"))
        build = add_node(wf, "amber-build", 320, y, title=f"Arm {arm}: {ff.upper()}, MDATK's L-DNA",
                         settings=build_settings(ff))
        build.folder_tag = f"{arm}"
        connect(wf, mini.id, "file", build.id, "structure")
        mirror = add_node(wf, "pdb-hygiene", 320, y + 120, title=f"Mirror image ({ff.upper()})",
                          settings=dict(mirror="x"))
        mirror.folder_tag = f"{arm}-mirror"
        connect(wf, mini.id, "file", mirror.id, "structure")
        mbuild = add_node(wf, "amber-build", 600, y + 120, title=f"Arm {arm} mirrored: {ff.upper()}, MDATK's L-DNA",
                          settings=build_settings(ff))
        mbuild.folder_tag = f"{arm}-mirror"
        connect(wf, mirror.id, "structure", mbuild.id, "structure")
        check = script(wf, f"Mirror check {arm} (sander, term by term)", "mirror_check_amber.py", 880, y + 60,
                       inputs=[dict(name="top", kind="parm7"), dict(name="crd", kind="rst7"),
                               dict(name="mtop", kind="parm7"), dict(name="mcrd", kind="rst7")],
                       outputs=[dict(name="report", kind="text", file="mirror_check.txt")],
                       arguments="{in:top} {in:crd} {in:mtop} {in:mcrd} {out:report}")
        check.folder_tag = arm
        for port, src, out in (("top", build, "topology"), ("crd", build, "coordinates"),
                               ("mtop", mbuild, "topology"), ("mcrd", mbuild, "coordinates")):
            connect(wf, src.id, out, check.id, port)
        arms[arm] = (build, "topology", build, "coordinates")
        y += 320
    for arm, ff in (("C21", "ol21"), ("C24", "ol24")):
        top = add_node(wf, "input-file", 40, y, title=f"Paper's {ff.upper()} topology (unflipped)",
                       settings=dict(path=f"data/DL7/{ff}/biochem_{ff}.prmtop", kind="parm7"))
        crd = add_node(wf, "input-file", 40, y + 120, title=f"Paper's {ff.upper()} coordinates",
                       settings=dict(path=f"data/DL7/{ff}/biochem_{ff}.inpcrd", kind="rst7"))
        check = script(wf, f"Mirror check {arm} (the paper's topology, mirrored coordinates)", "mirror_check_amber.py",
                       880, y + 60, inputs=[dict(name="top", kind="parm7"), dict(name="crd", kind="rst7")],
                       outputs=[dict(name="report", kind="text", file="mirror_check.txt")],
                       arguments="{in:top} {in:crd} {out:report} --expect-different")
        check.folder_tag = arm
        connect(wf, top.id, "file", check.id, "top")
        connect(wf, crd.id, "file", check.id, "crd")
        arms[arm] = (top, "file", crd, "file")
        y += 320
    trajectories = {}
    y = 300
    for k, (arm, (topnode, topport, crdnode, crdport)) in enumerate(arms.items()):
        rst = add_node(wf, "amber-restraints", 1160, y, title=f"Terminal pairs held ({arm})",
                       settings=dict(sequence=SEQUENCE, dotbracket=TERMINAL_PAIRS, rk2=5.0, rk3=5.0))
        rst.folder_tag = arm
        connect(wf, topnode.id, topport, rst.id, "topology")
        trajectories[arm] = []
        for r in range(1, REPLICAS + 1):
            seed = 1000 * (k + 1) + 10 * r
            md = add_node(wf, "amber-md", 1440, y + 100 * (r - 1), title=f"Arm {arm}, replica {r}",
                          settings=dict(stages=stages(seed, settle=arm.startswith("C"))))
            md.folder_tag = f"{arm}-rep{r}"
            connect(wf, topnode.id, topport, md.id, "topology")
            connect(wf, crdnode.id, crdport, md.id, "coordinates")
            connect(wf, rst.id, "restraints", md.id, "restraints")
            trajectories[arm].append(md)
        y += 320
    inputs = [dict(name="noe", kind="table"), dict(name="residues", kind="table")]
    args = ["--noe {in:noe} --residues {in:residues}"]
    for arm in arms:
        a = arm.lower()
        inputs += [dict(name=f"{a}_top", kind="parm7"), dict(name=f"{a}_traj", kind="nc", multiple=True)]
        args.append(f'--arm {arm} {{in:{a}_top}} "$MDATK_IN_{arm.upper()}_TRAJ"')
    analysis = script(wf, "DL7 against the NMR data", "dl7_analysis.py", 1720, 700, inputs=inputs,
                      outputs=[dict(name="report", kind="text", file="dl7_analysis.txt"),
                               dict(name="table", kind="table", file="dl7_noe.csv")],
                      arguments=" ".join(args) + " -o {out:report} --table {out:table}")
    connect(wf, noe.id, "file", analysis.id, "noe")
    connect(wf, nmr.id, "file", analysis.id, "residues")
    for arm, (topnode, topport, _c, _p) in arms.items():
        a = arm.lower()
        connect(wf, topnode.id, topport, analysis.id, f"{a}_top")
        for md in trajectories[arm]:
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
    path = os.path.join(HERE, "dl7_validation.mdatk.toml")
    project.save(path)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
