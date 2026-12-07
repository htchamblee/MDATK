"""The Amber build: ions already in the input (planner counts, 'Ions of the input'), Mg2+ and salt given as a
concentration (a box counted by a first tleap run), and MDATK's L names in the topology for L-RNA libraries that
store D names ('L names in the topology').

AmberTools is not needed: the helpers run on synthetic topologies, and the build script runs end to end with
stand-in programs (a tleap that reads the leap inputs and writes a names-and-charges topology, a ParmEd that copies
the topology, an ambpdb that writes a PDB from it).  What the stand-ins assume of the real programs is said where
they are defined."""

import os
import re
import shutil
import stat
import subprocess
import sys

import pytest

import mdff_system as ms
from mdatk import hygiene
from mdatk.config import PlanEdge, PlanNode, WorkflowParams
from mdatk.workflows import TOOLS
from mdatk.workflows.plan import Plan
from mdatk.workflows.scripts import amber_ions, lrna_labels, prep_pdb, topcheck
from test_lrna_naming import _lib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAMP = "20261015-1432"
DUDEK = [f"L{b}{t}" for b in "ACGU" for t in ("", "5", "3")]


def ion_lines(mg=10, na=5, start=9000):
    out = []
    for k in range(mg):
        out.append(f"HETATM{start + k:5d} MG    MG M{k + 1:4d}    {k * 3.0:8.3f}{40.0:8.3f}{0.0:8.3f}  1.00  0.00"
                   "          MG")
    for k in range(na):  # as ambpdb writes them: residue and atom Na+, no element
        out.append(f"HETATM{start + 100 + k:5d} Na+  Na+ N{k + 1:4d}    {k * 3.0:8.3f}{-40.0:8.3f}{0.0:8.3f}  1.00"
                   "  0.00")
    return out


def pdb_with_ions(mg=10, na=5, seq="GCGC"):
    return ms.mixed_pdb(seq).replace("END\n", "\n".join(ion_lines(mg, na)) + "\nTER\nEND\n")


def plan(tmp_path, settings, pdb_text=None, files=None, nodes=(), edges=()):
    if pdb_text is not None:
        (tmp_path / "in.pdb").write_text(pdb_text)
        files = {"structure": str(tmp_path / "in.pdb")}
    s = TOOLS["amber-build"].normalise(settings)
    build = PlanNode(id="b", tool="amber-build", step=len(nodes) + 1, settings=s, files=files or {})
    wf = WorkflowParams(project_name="apt1", stamp=STAMP, nodes=list(nodes) + [build], edges=list(edges))
    return Plan(wf, str(tmp_path / "plan"))


def issues(p, level=None):
    return [i.message for i in p.steps["b"].issues if level is None or i.level == level]


def generated(p):
    return {f.name.split("_", 2)[2].replace("_" + STAMP, ""): f for f in p.generate(["b"])["b"]}


# ------------------------------------------------------------------------------------------- ions of the input
def test_prep_keeps_or_removes_the_input_ions_and_says_which():
    lines = pdb_with_ions().splitlines()
    kept, stats = prep_pdb.prepare(lines)
    assert stats["ions_kept"] == {"MG": 10, "NA": 5} and "ions_removed" not in stats
    assert sum(1 for ln in kept if ln[17:20].strip() in ("MG", "Na+")) == 15
    dropped, stats = prep_pdb.prepare(lines, strip_ions=True)
    assert stats["ions_removed"] == {"MG": 10, "NA": 5} and "ions_kept" not in stats
    assert not any(ln[17:20].strip() in ("MG", "Na+") for ln in dropped)
    # the RNA is untouched, and no TER record is left behind for the removed ions
    assert [ln for ln in kept if ln.startswith("ATOM")] == [ln for ln in dropped if ln.startswith("ATOM")]
    assert dropped[-2:] == ["TER", "END"] and dropped[-3].startswith("ATOM")
    assert prep_pdb.ion_summary(stats["ions_removed"]) == "10 Mg2+, 5 Na+"


def test_prep_finds_the_ions_mdatk_hygiene_finds(tmp_path):
    """The build's PDB preparation (standard library) and MDATK's PDB hygiene classify ions alike: single-atom
    residues of a metal or halide, by element or atom name; waters and one-atom non-ions are not ions."""
    extra = ["HETATM 9500  O   HOH W   1      10.000  10.000  10.000  1.00  0.00           O",
             "HETATM 9501 CL   CL  X   1      12.000  10.000  10.000  1.00  0.00          CL",
             "HETATM 9502  K   K   X   2      14.000  10.000  10.000  1.00  0.00           K",
             "HETATM 9503 ZN   ZN  X   3      16.000  10.000  10.000  1.00  0.00          ZN",
             "HETATM 9504  C1  MOH X   4      18.000  10.000  10.000  1.00  0.00           C"]
    text = pdb_with_ions(3, 2).replace("END\n", "\n".join(extra) + "\nEND\n")
    found = prep_pdb.ion_residues(text.splitlines())
    assert sorted(found.values()) == ["CL", "K", "MG", "MG", "MG", "NA", "NA", "ZN"]
    assert hygiene.scan(text)["ions"] == len(found)


def test_planner_warns_when_the_build_adds_ions_to_those_of_the_input(tmp_path):
    p = plan(tmp_path, {"water": "tip3p", "mg_count": 10}, pdb_with_ions())
    warned = [m for m in issues(p, "warning") if "already holds" in m]
    assert len(warned) == 1
    msg = warned[0]
    assert "in.pdb already holds 10 Mg²⁺, 5 Na⁺" in msg and "the build adds 10 Mg²⁺ on top" in msg
    assert re.search(r"about 20 Mg²⁺ in ≈[\d,]+ waters, ≈\d+ mM", msg), msg
    assert "set 'Ions of the input' to Remove" in msg.lower() or "Set 'Ions of the input' to Remove" in msg
    assert "set 'Mg²⁺ ions' to 0 (the input brings 10 already)" in msg
    # removed: an info, and the preparation drops them
    p = plan(tmp_path, {"water": "tip3p", "mg_count": 10, "input_ions": "remove"}, pdb_with_ions())
    assert not [m for m in issues(p, "warning") if "already holds" in m]
    assert any("holds 10 Mg²⁺, 5 Na⁺: the PDB preparation removes them" in m for m in issues(p, "info"))
    prep = generated(p)["prep.py"].content
    assert "strip_ions=True)" in prep.splitlines()[-1]
    # kept and nothing added but the neutralising cations: an info
    p = plan(tmp_path, {"water": "tip3p"}, pdb_with_ions())
    assert any("they are kept ('Ions of the input': Keep), and the neutralising Na⁺ count their charge" in m
               for m in issues(p, "info"))
    # no ions in the input: nothing said
    p = plan(tmp_path, {"water": "tip3p", "mg_count": 10}, ms.mixed_pdb())
    assert not [m for m in issues(p) if "holds" in m]


def test_planner_uses_the_ion_count_of_an_earlier_step(tmp_path):
    hyg = PlanNode(id="h", tool="pdb-hygiene", step=1, settings=TOOLS["pdb-hygiene"].normalise({}),
                   files={"structure": str(tmp_path / "in.pdb")})
    (tmp_path / "in.pdb").write_text(pdb_with_ions(4, 0))
    p = plan(tmp_path, {"water": "tip3p", "mg_count": 6}, nodes=[hyg], edges=[PlanEdge("h", "structure", "b",
                                                                                         "structure")])
    # the hygiene step keeps the ions for the Amber build and says how many there are; its PDB is not written yet
    assert p.steps["h"].outputs["structure"].data["ions"] == 4 and not p.steps["b"].ctx.existing("structure")
    assert any(m.startswith("the structure from the earlier step already holds 4 ion(s); they are kept")
               and "the build adds 6 Mg²⁺ on top" in m for m in issues(p, "warning")), issues(p)


# ------------------------------------------------------------------------------------- ions by concentration
def test_counts_from_concentrations():
    assert amber_ions.from_concentration(10.0, 24000) == 4  # 4.33
    assert amber_ions.from_concentration(10.0, 27700) == 5  # 5.0
    assert amber_ions.from_concentration(150.0, 24000) == 65
    s = dict(amber_ions.SETTINGS, mg_mode="concentration", mg_conc=10.0, salt_mode="concentration",
             salt_conc=150.0)
    leap, report = amber_ions.ion_lines(24000, {}, -46.0, s)
    assert leap == ["addIonsRand mol Na+ 0", "addIonsRand mol MG 4", "addIonsRand mol Na+ 65",
                    "addIonsRand mol Cl- 73"]
    text = "\n".join(report)
    assert "waters in the box: 24000" in text and "round(10 mM x 24000 / 55.4 M) = 4" in text
    assert "about 46 Na+ to neutralise it" in text and "4 MG (9.2 mM)" in text
    # the input's Mg2+: on top by default, counted when asked
    leap, report = amber_ions.ion_lines(24000, {"MG": 3, "Na+": 50}, -16.0, s)
    assert "addIonsRand mol MG 4" in leap and "7 MG (16.2 mM)" in "\n".join(report)
    leap, report = amber_ions.ion_lines(24000, {"MG": 3}, -40.0, dict(s, mg_input=True))
    assert "addIonsRand mol MG 1" in leap and "the input's 3 Mg2+ count towards it" in "\n".join(report)
    # numbers stay numbers; no balancing Cl-
    leap, _r = amber_ions.ion_lines(24000, {}, -46.0, dict(s, mg_mode="number", mg_count=7, mg_balance=False,
                                                           salt_mode="number", salt_pairs=0, neutralize=False))
    assert leap == ["addIonsRand mol MG 7"]


def test_concentration_build_runs_tleap_twice_and_reads_the_ion_lines(tmp_path):
    settings = {"water": "tip3p", "mg_mode": "concentration", "mg_conc": 10.0, "salt_mode": "concentration",
                "salt_conc": 150.0}
    p = plan(tmp_path, settings, ms.mixed_pdb())
    files = generated(p)
    box, final = files["tleap-box.leap"].content, files["tleap.leap"].content
    # the same input up to the solvation; the box is saved without ions; the final input sources the ion lines
    assert box.split("solvateoct")[0].splitlines()[2:] == final.split("solvateoct")[0].splitlines()[2:]
    assert "solvateoct mol TIP3PBOX 15.0" in box and "addIonsRand" not in box
    assert "saveamberparm mol apt1_01_tleap-box_20261015-1432.parm7 apt1_01_tleap-box_20261015-1432.rst7" in box
    assert "source apt1_01_ions_20261015-1432.leap" in final and "addIonsRand" not in final
    sh = files["amber-build.sh"].content
    order = ["tleap -f apt1_01_tleap-box_", "python3 apt1_01_ions_20261015-1432.py apt1_01_tleap-box_",
             "tleap -f apt1_01_tleap_", "python3 apt1_01_check_"]
    assert all(o in sh for o in order) and [sh.index(o) for o in order] == sorted(sh.index(o) for o in order)
    helper = files["ions.py"].content
    assert "'mg_mode': 'concentration'" in helper and "'salt_conc': 150.0" in helper
    check = files["check.py"].content
    assert "MG_COUNT = 0" in check and "IONS_LEAP = 'apt1_01_ions_20261015-1432.leap'" in check
    formula = [m for m in issues(p, "info") if m.startswith("ions by concentration")]
    assert len(formula) == 1 and "round(10 mM × N / 55.4 M) Mg²⁺ with two Cl⁻ each" in formula[0]
    assert re.search(r"\(≈\d+\) and round\(150 mM × N / 55\.4 M\) Na⁺ / Cl⁻ pairs \(≈\d+\); for the ≈[\d,]+ waters",
                     formula[0]), formula[0]
    # by numbers: one tleap run, as before
    files = generated(plan(tmp_path, {"water": "tip3p", "mg_count": 4}, ms.mixed_pdb()))
    assert "tleap-box.leap" not in files and "ions.py" not in files
    assert "addIonsRand mol MG 4" in files["tleap.leap"].content


def test_box_estimate_is_rough_but_sized_like_the_box(tmp_path):
    p = plan(tmp_path, {"water": "tip3p"}, ms.mixed_pdb())
    tool, ctx, s = TOOLS["amber-build"], p.steps["b"].ctx, p.steps["b"].settings
    oct_, rect, cube = (tool.box_estimate(dict(s, box=b), ctx)[0] for b in ("oct", "rect", "cubic"))
    assert 0 < rect < cube and oct_ > 0
    small = tool.box_estimate(dict(s, buffer=10.0), ctx)[0]
    assert small < oct_


# ------------------------------------------------------------------------------------------ L names in the topology
def d_named(atoms):
    """The atoms of a topology whose L units store D names (an own L-RNA library)."""
    return [a[:2] + (a[2][1:] if a[2].startswith("L") else a[2],) + a[3:] for a in atoms]


def test_relabel_gives_l_names_and_changes_nothing_else(tmp_path):
    pdb = ms.mixed_pdb()
    (tmp_path / "read.pdb").write_text(pdb)
    atoms = ms.with_solvent(d_named(ms.atoms_of(pdb)), waters=25, mg=2)
    parm = str(tmp_path / "t.parm7")
    ms.write_topology(parm, atoms, box=(40.0, 40.0, 40.0, 90.0, 90.0, 90.0))
    before = open(parm).read().split("\n")
    changes = lrna_labels.relabel(parm, str(tmp_path / "read.pdb"))
    assert [(n, old, new) for n, old, new in changes] == [
        (9, "G5", "LG5"), (10, "C", "LC"), (11, "G", "LG"), (12, "C3", "LC3"),
        (13, "G5", "LG5"), (14, "C", "LC"), (15, "G", "LG"), (16, "C3", "LC3")]
    after = open(parm).read().split("\n")
    diff = [k for k, (a, b) in enumerate(zip(before, after)) if a != b]
    assert len(before) == len(after) and len(diff) == 1
    assert before[diff[0] - 2] == "%FLAG RESIDUE_LABEL"
    assert after[diff[0]].startswith("G5  C   G   C3  G5  C   G   C3  LG5 LC  LG  LC3 LG5 LC  LG  LC3 WAT ")
    assert lrna_labels.relabel(parm, str(tmp_path / "read.pdb")) == []  # nothing left to do


def test_relabel_of_other_names_l_dna_and_mismatches(tmp_path):
    assert lrna_labels.l_target("LG5", "G5") == ("LG5", "")
    assert lrna_labels.l_target("LG", "G5") == ("LG5", "")  # (plain end names: the unit's terminal suffix)
    assert lrna_labels.l_target("LA", "A05") == ("LA5", "")  # an older library's L unit
    assert lrna_labels.l_target("LDA", "DA5") == ("LDA", "")  # L-DNA: three characters at every position
    assert lrna_labels.l_target("LC", "LC3") == (None, "")
    assert lrna_labels.l_target("LC", "XYZ")[0] is None
    with pytest.raises(ValueError, match="the PDB has LG, the topology C"):
        lrna_labels.l_target("LG", "C")
    # a PDB that is not the one tleap read: the topology is left alone and the helper says why
    pdb = ms.mixed_pdb()
    atoms = d_named(ms.atoms_of(pdb))
    parm = str(tmp_path / "t.parm7")
    ms.write_topology(parm, atoms)
    (tmp_path / "other.pdb").write_text(ms.mixed_pdb("CGCG"))
    before = open(parm).read()
    assert lrna_labels.main([parm, str(tmp_path / "other.pdb")]) == 1
    assert open(parm).read() == before


def test_topcheck_reports_labels_whose_hand_disagrees_with_the_geometry(tmp_path, capsys):
    pdb = ms.mixed_pdb()
    atoms = ms.with_solvent(d_named(ms.atoms_of(pdb)), waters=40, mg=1)
    parm, rst = str(tmp_path / "t.parm7"), str(tmp_path / "t.rst7")
    ms.write_topology(parm, atoms)
    ms.write_rst7(rst, [a[5] for a in atoms])
    topcheck.check(parm, neutral=False, coordinates=rst)  # (the test topology's ions carry no charge)
    out = capsys.readouterr().out
    assert "16 nucleotide(s) with a clear sugar hand: 8 labelled with the other hand" in out
    assert "WARNING: residue 9 (G5) is labelled D but its sugar has L geometry" in out
    assert "40 waters; ions" in out and "Mg2+: 1 (MG, 1385.0 mM)" in out
    (tmp_path / "read.pdb").write_text(pdb)
    lrna_labels.relabel(parm, str(tmp_path / "read.pdb"))
    topcheck.check(parm, neutral=False, coordinates=rst)
    assert "every label tells the hand of the geometry" in capsys.readouterr().out


def _own(tmp_path, **over):
    lib = _lib(tmp_path / "LRNA_own.lib", DUDEK)
    return dict({"water": "tip3p", "lrna_library": "own", "extra_libs": lib, "extra_frcmod": "frcmod.LRNA"}, **over)


def test_relabel_is_on_for_own_libraries_and_runs_after_parmed(tmp_path):
    p = plan(tmp_path, _own(tmp_path), ms.mixed_pdb())
    files = generated(p)
    sh = files["amber-build.sh"].content
    line = ("python3 apt1_01_labels_20261015-1432.py apt1_01_parmed_20261015-1432.parm7 "
            "apt1_01_lrna_20261015-1432.pdb | tee apt1_01_labels_20261015-1432.log || {")
    assert line in sh
    assert sh.index("parmed -O apt1_01_tleap_") < sh.index(line) < sh.index("python3 apt1_01_check_")
    assert files["labels.py"].role == "helper"
    assert any("get MDATK's L names (LG5 / LC / LC3" in m for m in issues(p, "info"))
    assert p.steps["b"].outputs["topology"].data.get("l_labels") is True
    # two passes: the dry topology too, before ambpdb, with the PDB the dry tleap read
    sh = generated(plan(tmp_path, _own(tmp_path, two_pass=True), ms.mixed_pdb()))["amber-build.sh"].content
    dry = ("python3 apt1_01_labels_20261015-1432.py apt1_01_parmed-dry_20261015-1432.parm7 "
           "apt1_01_lrna_20261015-1432.pdb")
    wet = ("python3 apt1_01_labels_20261015-1432.py apt1_01_parmed_20261015-1432.parm7 "
           "apt1_01_lrna-dry_20261015-1432.pdb")
    assert sh.index("parmed -O apt1_01_tleap-dry") < sh.index(dry) < sh.index("ambpdb -p") < sh.index(wet)
    # off, the generated library (L names already), a D build: no helper
    for settings in (_own(tmp_path, lrna_labels="no"), {"water": "tip3p", "lrna_library": "generated"},
                     {"water": "tip3p"}):
        files = generated(plan(tmp_path, settings, ms.mixed_pdb()))
        assert "labels.py" not in files and "labels" not in files["amber-build.sh"].content, settings
    # Yes with the generated library: runs (and finds nothing to do)
    files = generated(plan(tmp_path, {"water": "tip3p", "lrna_library": "generated", "lrna_labels": "yes"},
                           ms.mixed_pdb()))
    assert "labels.py" in files


def test_namd_mdff_needs_no_l_residues_for_a_relabelled_topology(tmp_path):
    lib = _lib(tmp_path / "LRNA_own.lib", DUDEK)
    s = TOOLS["amber-build"].normalise({"water": "tip3p", "lrna_library": "own", "extra_libs": lib,
                                        "extra_frcmod": "frcmod.LRNA", "box": "rect"})
    (tmp_path / "in.pdb").write_text(ms.mixed_pdb())
    build = PlanNode(id="b", tool="amber-build", step=1, settings=s, files={"structure": str(tmp_path / "in.pdb")})
    mdff = PlanNode(id="m", tool="namd-mdff", step=2, settings=TOOLS["namd-mdff"].normalise({}),
                    files={"map": "/d/map.mrc", "model": str(tmp_path / "in.pdb")})
    wf = WorkflowParams(project_name="apt1", stamp=STAMP, nodes=[build, mdff],
                        edges=[PlanEdge("b", "topology", "m", "topology"),
                               PlanEdge("b", "coordinates", "m", "coordinates")])
    p = Plan(wf, str(tmp_path / "plan"))
    msgs = [i.message for i in p.steps["m"].issues if i.level == "info"]
    assert any("'L residues' is not needed" in m for m in msgs), msgs


# ------------------------------------------------------------------------------- the script, with stand-ins
# tleap: reads the leap input (and the files it sources), the PDB of loadpdb, solvates with a fixed number of
# waters for a given solute (deterministic, as tleap's solvation), replaces waters by ions (as addIonsRand does)
# and writes a topology of names, charges and labels (L units store D names when FAKE_D_LABELS=1, as some L-RNA
# libraries do); prints 'Added N residues.' as tleap does.  ParmEd: copies the topology to the outparm name.
FAKE_TLEAP = r'''#!/usr/bin/env python3
import os, re, sys
sys.path.insert(0, os.environ["MDATK_SRC"])
from mdatk.io.parm7 import write_parm7
args = sys.argv[1:]
leap = args[args.index("-f") + 1]
def lines_of(path):
    out = []
    for ln in open(path).read().splitlines():
        ln = ln.split("#")[0].strip()
        m = re.match(r"source\s+(\S+)$", ln)
        if m and os.path.isfile(m.group(1)):
            out += lines_of(m.group(1))
        elif ln:
            out.append(ln)
    return out
cmds = lines_of(leap)
pdb = re.search(r'loadpdb\s+"([^"]+)"', "\n".join(cmds)).group(1)
atoms, last = [], None   # (label, atom name, charge, xyz)
labels = []
d_labels = os.environ.get("FAKE_D_LABELS") == "1"
for ln in open(pdb):
    if ln.startswith(("TER", "END")):
        last = None
    if not ln.startswith(("ATOM  ", "HETATM")):
        continue
    key = (ln[17:21], ln[21], ln[22:27])
    name = ln[17:20].strip()
    if key != last:
        lab = name[1:] if (d_labels and re.fullmatch(r"L[ACGU][35N]?", name)) else name
        labels.append([lab, len(atoms) + 1])
        last = key
    atom = ln[12:16].strip()
    q = {"P": -1.0, "MG": 2.0, "Na+": 1.0, "Cl-": -1.0}.get(atom, 0.0)
    atoms.append((atom, q, (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
text = "\n".join(cmds)
box = None
if re.search(r"solvate(oct|box)", text):
    n_w = 40 * len(labels) + 3000   # deterministic for a given solute
    for k in range(n_w):
        labels.append(["WAT", len(atoms) + 1])
        o = (100.0 + k % 50, 100.0 + (k // 50) % 50, 100.0 + k // 2500)
        atoms += [("O", -0.8, o), ("H1", 0.4, (o[0] + 0.96, o[1], o[2])), ("H2", 0.4, (o[0], o[1] + 0.96, o[2]))]
    box = [60.0, 60.0, 60.0, 90.0]
    print(f"  Added {n_w} residues.")
for ion, n in re.findall(r"addIonsRand\s+\S+\s+(\S+)\s+(\d+)", text):
    q = {"MG": 2.0, "Na+": 1.0, "K+": 1.0, "Cl-": -1.0}[ion]
    if int(n) == 0:
        net = sum(a[1] for a in atoms)
        n = int(round(-net / q)) if net * q < 0 else 0
    for _ in range(int(n)):   # replace the last water by the ion
        w = max(k for k, lab in enumerate(labels) if lab[0] == "WAT")
        first = labels[w][1] - 1
        del atoms[first:first + 3]
        for later in labels[w + 1:]:
            later[1] -= 3
        del labels[w]
        labels.append([ion, len(atoms) + 1])
        atoms.append((ion, q, (0.0, 0.0, 0.0)))
m = re.search(r"saveamberparm\s+\S+\s+(\S+)\s+(\S+)", text)
n = len(atoms)
pointers = [0] * 31
pointers[0], pointers[1], pointers[11], pointers[27] = n, 1, len(labels), 1 if box else 0
types = [a[0][:2] for a in atoms]
sections = [("POINTERS", "i", pointers), ("ATOM_NAME", "a", [a[0] for a in atoms]),
            ("CHARGE", "e", [a[1] * 18.2223 for a in atoms]), ("ATOM_TYPE_INDEX", "i", [1] * n),
            ("NONBONDED_PARM_INDEX", "i", [1]), ("RESIDUE_LABEL", "a", [lab for lab, _p in labels]),
            ("RESIDUE_POINTER", "i", [p for _l, p in labels]), ("LENNARD_JONES_ACOEF", "e", [1.0e6]),
            ("LENNARD_JONES_BCOEF", "e", [1.0e3]), ("AMBER_ATOM_TYPE", "a", types)]
if box:
    sections.append(("BOX_DIMENSIONS", "e", box))
write_parm7(m.group(1), sections, title="STAND-IN TLEAP TOPOLOGY")
with open(m.group(2), "w") as fh:
    vals = [c for a in atoms for c in a[2]]
    fh.write("stand-in\n%6d\n" % n)
    for k in range(0, len(vals), 6):
        fh.write("".join("%12.7f" % v for v in vals[k:k + 6]) + "\n")
m = re.search(r"savepdb\s+\S+\s+(\S+)", text)
if m:
    open(m.group(1), "w").write("END\n")
'''

FAKE_PARMED = r'''#!/usr/bin/env python3
import re, shutil, sys
args = sys.argv[1:]
src = [a for a in args if a.endswith(".parm7")][0]
inp = args[args.index("-i") + 1]
out = re.search(r"^outparm\s+(\S+)", open(inp).read(), re.M).group(1)
shutil.copy(src, out)
print("ParmEd stand-in: copied", src, "to", out)
'''


# ambpdb: the residue labels and atom names of the topology with the coordinates of the restart, residues numbered
# from 1 without chain ids, TER after a 3' end and after a single-atom residue (ambpdb ends molecules with TER)
FAKE_AMBPDB = r'''#!/usr/bin/env python3
import os, sys
sys.path.insert(0, os.environ["MDATK_SRC"])
from mdatk.workflows.scripts import lrna_labels as ll, topcheck as tc
args = sys.argv[1:]
parm, crd = args[args.index("-p") + 1], args[args.index("-c") + 1]
residues = ll.topology_residues(*ll.read_parm7(parm))
xyz = tc.read_rst7(crd, sum(len(a) for _l, a in residues))
k = 0
for r, (label, names) in enumerate(residues, 1):
    for name in names:
        x, y, z = xyz[k]
        k += 1
        print("ATOM  %5d %-4s %-4s %4d    %8.3f%8.3f%8.3f  1.00  0.00" % (k, name if len(name) == 4 else " " + name,
                                                                         label, r, x, y, z))
    if label.endswith("3") or len(names) == 1:
        print("TER")
print("END")
'''


def _bin(tmp_path):
    b = tmp_path / "bin"
    b.mkdir()
    for name, text in (("tleap", FAKE_TLEAP), ("parmed", FAKE_PARMED), ("ambpdb", FAKE_AMBPDB)):
        p = b / name
        p.write_text(text.replace("#!/usr/bin/env python3", f"#!{sys.executable}"))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    py = b / "python3"  # the helpers run with the test's Python (standard library only)
    py.symlink_to(sys.executable)
    return b


def _run(tmp_path, settings, pdb_text, d_labels=True):
    b = _bin(tmp_path)
    p = plan(tmp_path, settings, pdb_text)
    assert not issues(p, "error"), issues(p, "error")
    report = p.write(["b"], supersede=False)
    script = [w for w in report.written if w.endswith(f"amber-build_{STAMP}.sh")][0]
    env = dict(os.environ, PATH=f"{b}:/usr/bin:/bin", MDATK_SRC=ROOT, FAKE_D_LABELS="1" if d_labels else "0")
    env.pop("AMBERHOME", None)
    res = subprocess.run(["bash", script], capture_output=True, text=True, env=env, timeout=300)
    return res, os.path.dirname(script)


def _labels(parm7):
    return [lab for lab, _atoms in lrna_labels.topology_residues(*lrna_labels.read_parm7(parm7))]


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
def test_concentration_and_relabel_build_with_stand_ins(tmp_path):
    settings = _own(tmp_path, rna_ff="ol3", nbfix19=False, bph0=False, hmr=True, mg_mode="concentration",
                    mg_conc=10.0, salt_mode="concentration", salt_conc=150.0)
    res, folder = _run(tmp_path, settings, pdb_with_ions(mg=3, na=5))
    assert res.returncode == 0, res.stdout + res.stderr
    out = res.stdout
    # the waters of the box: 40 per residue + 3000 (16 nucleotides, 8 ions) = 3960
    assert "waters in the box: 3960" in out
    assert "Mg2+ 10 mM: round(10 mM x 3960 / 55.4 M) = 1" in out  # 0.71 -> 1
    assert "extra salt 150 mM: round(150 mM x 3960 / 55.4 M) = 11 Na+ / Cl- pairs" in out  # 10.7 -> 11
    assert "ions the input brought: 3 MG, 5 Na+" in out
    ions = open(os.path.join(folder, f"apt1_01_ions_{STAMP}.leap")).read()
    assert "# box: 3960 waters, 8 ions" in ions
    assert re.findall(r"^addIonsRand.*$", ions, re.M) == [
        "addIonsRand mol Na+ 0", "addIonsRand mol MG 1", "addIonsRand mol Na+ 11", "addIonsRand mol Cl- 13"]
    final = os.path.join(folder, f"apt1_01_parmed_{STAMP}.parm7")
    labels = _labels(final)
    assert labels[8:16] == ["LG5", "LC", "LG", "LC3", "LG5", "LC", "LG", "LC3"] and labels[:8] == [
        "G5", "C", "G", "C3", "G5", "C", "G", "C3"]
    assert _labels(os.path.join(folder, f"apt1_01_tleap_{STAMP}.parm7"))[8] == "G5"  # tleap's own file kept
    assert "relabelled 8 L residue(s) (residues 9-16)" in out
    check = open(os.path.join(folder, f"apt1_01_check_{STAMP}.log")).read()
    assert "topology check passed" in check
    assert "every label tells the hand of the geometry" in check
    assert re.search(r"the ions were counted for 3960 waters; the build added (\d+) ions and (\d+) waters remain\n",
                     check)
    assert "Mg2+: 4 (MG" in check  # the input's 3 and the build's 1
    # the box run and the final run solvated alike
    assert "Added 3960 residues." in open(os.path.join(folder, f"apt1_01_tleap-box_{STAMP}.log")).read()
    assert "Added 3960 residues." in open(os.path.join(folder, f"apt1_01_tleap_{STAMP}.log")).read()


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
def test_relabel_does_nothing_for_a_library_with_l_names_and_input_ions_can_go(tmp_path):
    settings = _own(tmp_path, rna_ff="ol3", nbfix19=False, bph0=False, input_ions="remove", mg_count=2)
    res, folder = _run(tmp_path, settings, pdb_with_ions(mg=3, na=5), d_labels=False)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "no L residue carries a D label: nothing to change" in res.stdout
    assert "removed the ions of the input: 5 Na+, 3 Mg2+ (the build adds its own)" in res.stderr
    check = open(os.path.join(folder, f"apt1_01_check_{STAMP}.log")).read()
    assert "Mg2+: 2 (MG" in check and "topology check passed" in check


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
@pytest.mark.parametrize("relabel", ["auto", "no"])
def test_two_pass_build_keeps_the_l_residues_l_with_stand_ins(tmp_path, relabel):
    """A library that stores D names, two passes: without the dry relabelling, ambpdb writes D names and the second
    tleap reads the L residues under D names (a real tleap then builds them from the D units); with it, ambpdb writes
    L names and the second tleap reads L names again."""
    settings = _own(tmp_path, rna_ff="ol3", nbfix19=False, bph0=False, two_pass=True, lrna_labels=relabel)
    res, folder = _run(tmp_path, settings, ms.mixed_pdb())
    assert res.returncode == 0, res.stdout + res.stderr
    dry_named = open(os.path.join(folder, f"apt1_01_lrna-dry_{STAMP}.pdb")).read()
    names = sorted({ln[17:20].strip() for ln in dry_named.splitlines() if ln.startswith("ATOM")})
    check = open(os.path.join(folder, f"apt1_01_check_{STAMP}.log")).read()
    labels = _labels(os.path.join(folder, f"apt1_01_tleap_{STAMP}.parm7"))
    if relabel == "auto":
        assert names == ["C", "C3", "G", "G5", "LC", "LC3", "LG", "LG5"], names  # the second tleap reads L names
        assert _labels(os.path.join(folder, f"apt1_01_tleap-dry_{STAMP}.parm7"))[8] == "LG5"  # relabelled in place
        assert labels[8:12] == ["LG5", "LC", "LG", "LC3"]
        assert "every label tells the hand of the geometry" in check
    else:
        assert names == ["C", "C3", "G", "G5"], names  # the L residues came back from ambpdb with D names
        assert labels[8:12] == ["G5", "C", "G", "C3"]
        assert "8 labelled with the other hand" in check and "'L names in the topology'" in check
