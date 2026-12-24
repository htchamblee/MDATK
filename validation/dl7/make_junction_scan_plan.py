"""Writes dl7_junction_scan.mdatk.toml next to this file: torsion scans across D/L-DNA junctions, MDATK's typing
against the L nucleotide typed as D, ready for QM (junction_scan.py; docs/VALIDATION_DL7.md, *Torsion scans of the
junction*).

Two dinucleoside monophosphates, the two junctions of DL7, built by MDATK's structure builder:
  d(G-(L)T)   D -> L, as P4 (G3-t4)
  d((L)T-G)   L -> D, as P5 (t4-G5)
each with OL21 and OL24 (the Amber build step, no water: MDATK's L-DNA library and junction typing), then one
script step each (junction_scan.py all): the all-D topology of the same fragment, relaxed MM scans of zeta and alpha
of the junction phosphate with both topologies (sander, generalized Born), and the ORCA inputs of the QM scans of
both torsions.  No MD: minutes on a workstation.  The QM runs where ORCA is, and junction_scan.py mm-on-qm and
compare take its output (validation/dl7/README.md, *Torsion scans*).

Usage: python3 validation/dl7/make_junction_scan_plan.py [--check]   (--check: plan it and print the issues)
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

from make_plan import build_settings, script  # noqa: E402

from mdatk.config import Project  # noqa: E402
from mdatk.workflows.plan import Plan, add_node, connect  # noqa: E402

FRAGMENTS = (("GLT", "G(L)T", "d(G-(L)T), D -> L as P4"), ("LTG", "(L)TG", "d((L)T-G), L -> D as P5"))
FORCE_FIELDS = ("ol21", "ol24")
ENV = ("Set the Environment of the Amber steps and of the scan steps to AmberTools (tleap, sander; the scan steps "
       "also need Python with numpy). The QM inputs are written for ORCA 5 / 6, to run wherever ORCA is.")


def plan():
    p = Project()
    p.notes = ("Torsion scans across D/L-DNA junctions: MDATK's typing against the L nucleotide typed as D, with "
               "the QM inputs; see validation/dl7/README.md and docs/VALIDATION_DL7.md.")
    wf = p.workflow
    wf.project_name = "dl7-junction-scan"
    add_node(wf, "note", 40, 40, title="What this runs", settings=dict(text=(
        "The two junctions of DL7 as dinucleoside monophosphates, d(G-(L)T) (D -> L) and d((L)T-G) (L -> D), built "
        "by MDATK and typed by its Amber build (OL21, OL24; no water). Each scan step builds the same fragment with "
        "the L nucleotide typed as D (the paper's typing), scans zeta and alpha of the junction phosphate with both "
        "topologies (sander, GB, every 15 degrees, the neighbouring torsions held) and writes the ORCA inputs of the "
        "QM scans. Run ORCA on them, then junction_scan.py mm-on-qm and compare.\n\n" + ENV)))
    y = 160
    for tag, seq, title in FRAGMENTS:
        build = add_node(wf, "structure-builder", 40, y, title=title,
                         settings=dict(mode="helix", nucleic_acid="dna", sequence=seq, partner_mode="none",
                                       hydrogens=True, scheme="amber"))
        build.folder_tag = tag
        for k, ff in enumerate(FORCE_FIELDS):
            amber = add_node(wf, "amber-build", 320, y + 140 * k, title=f"{tag}: {ff.upper()}, no water",
                             settings=dict(build_settings(ff), water="none", neutralize=False))
            amber.folder_tag = f"{tag}-{ff}"
            connect(wf, build.id, "pdb", amber.id, "structure")
            scan = script(wf, f"{tag}: zeta / alpha scans, {ff.upper()}", "junction_scan.py", 600, y + 140 * k,
                          inputs=[dict(name="top", kind="parm7"), dict(name="crd", kind="rst7")],
                          outputs=[dict(name="report", kind="text", file="mm_scans.txt")],
                          arguments=f"all {{in:top}} {{in:crd}} --ff {ff} --out .")
            scan.folder_tag = f"{tag}-{ff}"
            connect(wf, amber.id, "topology", scan.id, "top")
            connect(wf, amber.id, "coordinates", scan.id, "crd")
        y += 320
    return p


def main(argv):
    project = plan()
    if "--check" in argv:
        for node in project.workflow.nodes:
            if node.tool == "user-script":
                node.settings["script_file"] = os.path.join(HERE, node.settings["script_file"])
        result = Plan(project.workflow, root=os.path.join(HERE, "_check"), stamp="check")
        issues = list(result.issues) + [i for s in result.steps.values() for i in s.issues]
        for i in issues:
            if i.level != "info":
                print(f"{i.level}: {i.message}")
        errors = sum(i.level == "error" for i in issues)
        print(f"{len(result.order)} steps, {errors} errors, {sum(i.level == 'warning' for i in issues)} warnings")
        return 1 if errors else 0
    path = os.path.join(HERE, "dl7_junction_scan.mdatk.toml")
    project.save(path)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
