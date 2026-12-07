"""PDB hygiene (mdatk.hygiene): messy inputs made from MDATK's structure builder (D and L, RNA and DNA) - several
models, alternate locations, waters / ions / ligands, modified nucleotides, missing atoms, partial hydrogens, PDB
v2 names, 5'-phosphates, LINK records - prepared operation by operation; hands are measured and never change;
missing atoms are placed for each residue's own hand at the builder's positions; the embedded helper is the
module."""

import ast
import json
import math
import os
import random
import subprocess
import sys

import pytest

from mdatk import builder, chimera, hygiene, modelcheck, pdbtools
from mdatk.workflows import hygienestep

sys.path.insert(0, os.path.dirname(__file__))
import hygiene_inputs as hi  # noqa: E402


def hands(text):
    return hygiene.scan(text)["hands"]


def names_of(text, chain, num):
    return {a.name for a in hi.residue(pdbtools.read_pdb(text), chain, num).atoms}


# ------------------------------------------------------------------------------------------------ constants
@pytest.mark.parametrize("na, bases", [("rna", "ACGU"), ("dna", "ACGT")])
def test_the_base_templates_are_the_builder_s(na, bases):
    for base in bases:
        ref = builder.template(base, hydrogens=False, na=na)
        got = dict(hygiene.BASE_TEMPLATES[(na, base)])
        assert set(got) == {"C1'"} | set((builder.BASE_NAMES if na == "rna" else builder.DNA_BASE_NAMES)[base])
        assert max(math.dist(got[n], ref[n]) for n in got) < 0.001


def test_the_d_signs_of_the_placed_atoms_are_the_builder_s():
    """Every placement uses: in a D sugar C2'(C1', C3', O2'), C3'(C2', C4', O3') and P(O5', OP1, OP2) are negative
    (the builder's templates, RNA and DNA); pdbtools' L signs agree."""
    for na in ("rna", "dna"):
        t = builder.template("A", hydrogens=False, na=na)
        if na == "rna":
            assert pdbtools.chiral_volume(t["C2'"], t["C1'"], t["C3'"], t["O2'"]) < -2
        assert pdbtools.chiral_volume(t["C3'"], t["C2'"], t["C4'"], t["O3'"]) < -2
        assert pdbtools.chiral_volume(t["P"], t["O5'"], t["OP1"], t["OP2"]) < -2
    # pdbtools: C3'(O3', C4', C2') is negative in L, i.e. C3'(C2', C4', O3') positive in L
    assert dict((c, s) for c, _p, s in pdbtools.L_CHIRAL_SIGNS)["C3'"] == -1.0


def test_superposition_finds_a_rotation():
    rng = random.Random(4)
    pts = [(rng.uniform(-3, 3), rng.uniform(-3, 3), rng.uniform(-3, 3)) for _ in range(7)]
    a, b, c = 0.7, -1.1, 2.3
    import numpy as np  # (the test only: the module is standard library)
    rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    r = rz @ ry @ rx
    moved = [tuple(r @ np.array(p) + np.array([4.0, -2.0, 1.5])) for p in pts]
    rot, cm, ct, rmsd = hygiene.superpose(pts, moved)
    assert rmsd < 1e-6
    assert max(math.dist(hygiene._apply(rot, cm, ct, p), q) for p, q in zip(pts, moved)) < 1e-6
    # a mirror image cannot be superposed by a rotation
    mirror = [(-x, y, z) for x, y, z in moved]
    assert hygiene.superpose(pts, mirror)[3] > 0.5


def test_no_name_of_the_module_shadows_one_of_the_pdb_tools():
    """The helper script is the PDB tools followed by this module: a top-level name defined in both would replace
    the PDB tools' own."""
    def top(module):
        tree = ast.parse(open(module.__file__).read())
        out = set()
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                out.add(node.name)
            elif isinstance(node, (ast.Assign, ast.AnnAssign)):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                out |= {t.id for t in targets if isinstance(t, ast.Name)}
        return out
    assert not top(hygiene) & top(pdbtools)


# ------------------------------------------------------------------------------------------------ missing atoms
REMOVALS = [("A", 2, ("N7", "C8", "O6")), ("A", 3, ("OP1", "OP2")), ("A", 4, ("O3'", "N6", "C2")),
            ("B", 3, ("OP2",)), ("B", 4, ("C5", "C6"))]


@pytest.mark.parametrize("na, hand", [("rna", "D"), ("rna", "L"), ("dna", "D"), ("dna", "L")])
def test_missing_heavy_atoms_are_placed_for_the_residue_s_own_hand(na, hand):
    seq = "GGCAUC" if na == "rna" else "GGCATC"
    built = hi.helix(seq, hand=hand, na=na)
    ref = pdbtools.read_pdb(built)
    removals = REMOVALS + ([("A", 5, ("O2'",))] if na == "rna" else [])
    r = hygiene.prepare(hi.without_atoms(built, removals), {"missing": "rebuild", "complete": True})
    assert r.refusals == []
    worst = max(math.dist(hi.atom(hi.residue(ref, c, n), a).xyz, hi.atom(hi.residue(r.structure, c, n), a).xyz)
                for c, n, names in removals for a in names)
    assert worst < 0.1  # the builder's own atoms (a phosphate oxygen of the other hand would be ~2.4 Å off)
    assert hands(r.text) == {"D": 12 * (hand == "D"), "L": 12 * (hand == "L"), "?": 0}
    assert "placed for each residue's own hand" in r.report.lines["added"][0]
    assert f"A:5 {'0U' if hand == 'L' else 'U'} O2' ({hand})" in r.report.text() if na == "rna" else True


def test_a_placement_of_the_other_hand_would_be_wrong():
    """The sides are the hand's: the O2' and OP1 / OP2 of the other hand land far from the builder's atoms."""
    built = hi.helix("GGCAUC", hand="L")
    ref = hi.residue(pdbtools.read_pdb(built), "A", 3)
    for wrong in ("D", "L"):
        s = pdbtools.read_pdb(hi.without_atoms(built, [("A", 3, ("O2'",))]))
        res = hi.residue(s, "A", 3)
        assert hygiene._place_tetrahedral(res, "O2'", wrong)
        d = math.dist(hi.atom(res, "O2'").xyz, hi.atom(ref, "O2'").xyz)
        assert (d < 0.1) if wrong == "L" else (d > 1.5)


def test_atoms_that_cannot_be_placed_are_refused_or_listed():
    built = hi.helix("GGCAUC")
    # a sugar ring atom and C5': never placed; O2' of a residue whose hand cannot be measured (C1', C3' and C4'
    # centres all incomplete): refused, nothing invented
    messy = hi.without_atoms(built, [("A", 2, ("O4'", "C5'")), ("A", 3, ("O4'", "O3'", "O2'"))])
    r = hygiene.prepare(messy, {"missing": "rebuild", "complete": True})
    text = " ".join(r.refusals)
    assert "A:2 G (C5' O4')" in text  # (the hand of A:2 is measured: C1' and C3' are complete)
    assert "A:3 C (O4' O3' O2': the sugar's hand cannot be measured)" in text
    assert "O2'" not in names_of(r.text, "A", 3)
    # without 'complete' they are notes (a target that adds them itself: tleap)
    r = hygiene.prepare(messy, {"missing": "rebuild"})
    assert r.refusals == [] and any("cannot be placed" in n for n in r.report.lines["notes"])
    # report: listed only, nothing added
    r = hygiene.prepare(hi.without_atoms(built, [("A", 4, ("N6",))]), {"missing": "report"})
    assert "N6" not in names_of(r.text, "A", 4) and "A:4 A (N6)" in " ".join(r.report.lines["notes"])


def test_an_rna_residue_without_o2_stays_rna():
    """pdbtools reads an RNA name without O2' as DNA (CHARMM / old PDB DNA); in a chain of RNA it is an RNA
    residue that lost its O2': rebuilt, or listed and never renamed as DNA."""
    built = hi.helix("GGCAUC")
    messy = hi.without_atoms(built, [("A", 4, ("O2'",))])
    r = hygiene.prepare(messy, {"missing": "rebuild", "scheme": "amber"})
    assert "O2'" in names_of(r.text, "A", 4) and hi.residue(r.structure, "A", 4).name == "A"
    r = hygiene.prepare(messy, {"missing": "report", "scheme": "amber"})
    assert hi.residue(r.structure, "A", 4).name == "A"  # not DA
    assert any("without O2' keep their names" in n for n in r.report.lines["notes"])
    assert r.facts["dna"] is False


# ------------------------------------------------------------------------------------------------ modified
@pytest.mark.parametrize("hand", ["D", "L"])
def test_modified_nucleotides_become_their_parent(hand):
    built = hi.helix("GGCAUC", hand=hand)
    messy = hi.with_modifications(built)
    r = hygiene.prepare(messy, {"modified": "convert"})
    ref = pdbtools.read_pdb(built)
    want = {("A", 2): "G", ("A", 5): "U", ("A", 6): "C", ("B", 2): "A"}
    for (chain, num), parent in want.items():
        got = hi.residue(r.structure, chain, num)
        old = hi.residue(ref, chain, num)
        assert got.name == (("0" + parent) if hand == "L" else parent)
        assert {a.name for a in got.atoms} == {a.name for a in old.atoms}  # extra atoms gone, nothing added
        assert all(a.record == "ATOM" for a in got.atoms)
        # pseudouridine's relabelled ring is uridine's: every atom where the builder put it
        assert max(math.dist(a.xyz, hi.atom(old, a.name).xyz) for a in got.atoms) < 0.002
    assert hands(r.text)[hand] == 12
    assert "pseudouridine: its ring relabelled onto uridine's" in r.report.text()
    # kept (refinement): listed only
    r = hygiene.prepare(messy, {"modified": "keep"})
    assert hi.residue(r.structure, "A", 5).name == "PSU" and "4 modified residue(s) under their own names" in \
        r.report.text()


def test_thiouridine_unknown_modifications_and_free_nucleotides():
    built = hi.helix("GGCAUC")
    s = pdbtools.read_pdb(built)
    u = hi.residue(s, "A", 5)
    c4, o4 = hi.atom(u, "C4").xyz, hi.atom(u, "O4").xyz
    d = [(o4[k] - c4[k]) / math.dist(c4, o4) for k in range(3)]
    s4 = hi.atom(u, "O4")
    s4.name, s4.element = "S4", "S"
    s4.tail = s4.tail[:3] + "".join(f"{c4[k] + 1.67 * d[k]:8.3f}" for k in range(3)) + s4.tail[27:]
    u.name = "4SU"
    hi.residue(s, "A", 3).name = "XYZ"  # a modification MDATK does not know, bonded in the chain
    text = hi.add_lines(hi.text_of(s), ["TER"] + [hi.hetatm(n, "GTP", "C", 1, (40 + k, 0.0, 0.0), n[0])
                                                  for k, n in enumerate(("PA", "O5'", "C5'", "C4'", "O4'", "C1'"))])
    r = hygiene.prepare(text, {"modified": "convert", "ligands": "remove"})
    u2 = hi.residue(r.structure, "A", 5)
    assert u2.name == "U" and abs(math.dist(hi.atom(u2, "O4").xyz, c4) - 1.23) < 0.002
    assert "1 modified residue(s) not converted: A:3 XYZ (not among the modifications MDATK converts)" in r.refusals
    assert "C:1 GTP" in " ".join(r.report.lines["removed"])  # a free nucleotide is a ligand
    assert hygiene.scan(text)["modified_unknown"] == ["XYZ"]


def test_protonated_cytidines_are_converted_only_when_asked():
    text = builder.build_helix("GAGAG", pairing="hoogsteen", partner="CUCUC", hydrogens=True)
    assert "CH" in text
    r = hygiene.prepare(text, {"refuse_ch": True})
    assert r.facts["protonated_c"] and any("CH" in x for x in r.refusals)
    r = hygiene.prepare(text, {"protonated_c": "convert", "refuse_ch": True})
    assert r.refusals == [] and "protonated_c" not in r.facts
    assert not any(a.name == "HN3" for res in r.structure.residues() for a in res.atoms)


# ------------------------------------------------------------------------------------------------ the rest
def test_models_and_alternate_locations():
    built = hi.helix("GGCAUC")
    two = hi.two_models(built)
    assert hygiene.scan(two)["models"] == 2
    first = hygiene.prepare(two).structure
    second = hygiene.prepare(two, {"model": 2}).structure
    a1, a2 = hi.atom(hi.residue(first, "A", 1), "C1'").xyz, hi.atom(hi.residue(second, "A", 1), "C1'").xyz
    assert abs(a2[0] - a1[0] - 5.0) < 1e-3
    with pytest.raises(pdbtools.PDBError, match="model 3 asked for, the file has 2"):
        hygiene.prepare(two, {"model": 3})
    with pytest.raises(pdbtools.PDBError, match="model 2 asked for, the file has 1"):
        hygiene.prepare(built, {"model": 2})
    alt = hi.with_altlocs(built, "A", 3, occupancy_a=0.3)  # B (moved 0.6 Å) is the more occupied conformer
    ref = hi.atom(hi.residue(pdbtools.read_pdb(built), "A", 3), "C1'").xyz
    for mode, dx in (("occupancy", 0.6), ("first", 0.0)):
        res = hi.residue(hygiene.prepare(alt, {"altloc": mode}).structure, "A", 3)
        assert len(res.atoms) == len(hi.residue(pdbtools.read_pdb(built), "A", 3).atoms)
        assert abs(hi.atom(res, "C1'").xyz[0] - ref[0] - dx) < 1e-3 and not any(a.alt for a in res.atoms)
    assert len(hi.residue(hygiene.prepare(alt, {"altloc": "keep"}).structure, "A", 3).atoms) == 40


def test_microheterogeneity_keeps_the_more_occupied_residue():
    s = pdbtools.read_pdb(hi.helix("GGCAUC"))
    seg = s.segments[0]
    res = seg[2]
    twin = pdbtools.Residue("U", res.chain, res.resseq, res.icode,
                            [hi.moved(a, occupancy=0.7, alt="B") for a in res.atoms])
    res.atoms = [hi.moved(a, occupancy=0.3, alt="A") for a in res.atoms]
    seg.insert(3, twin)
    r = hygiene.prepare(hi.text_of(s), {"altloc": "occupancy"})
    assert hi.residue(r.structure, "A", 3).name == "U"
    assert "modelled twice under other names" in r.report.text()


def test_waters_ions_ligands_and_the_links_to_them():
    messy = hi.with_solvent(hi.helix("GGCAUC"))
    counts = hygiene.scan(messy)
    assert (counts["waters"], counts["ions"], counts["ligands"], counts["links"]) == (2, 2, 2, 1)
    assert counts["ion_elements"] == ["MG", "MN"] and counts["ligand_names"] == ["GOL", "SO4"]
    r = hygiene.prepare(messy, {"waters": "remove", "ions": "keep", "ligands": "remove", "links": "polymer",
                                "ions_allowed": ["MG"], "keep_residues": ["SO4"]})
    kinds = sorted(res.name for res in r.structure.residues() if res.name in ("HOH", "MG", "MN", "GOL", "SO4"))
    assert kinds == ["MG", "SO4"]
    assert r.facts["links"] == 0 and "LINK record(s) to waters or ions" in r.report.text()
    r = hygiene.prepare(messy, {"waters": "keep", "ions": "remove", "ligands": "keep"})
    assert r.facts["links"] == 0  # the record of a removed ion goes with it
    assert (r.facts["waters"], r.facts["ions"], r.facts["ligands"]) == (2, 0, 2)


def test_old_names_and_the_methylene_hydrogens_of_an_l_sugar():
    built = hi.helix("GGCAUC", hand="L", hydrogens=True)
    old = hi.old_names(built)
    assert hygiene.scan(old)["old_names"] > 0
    r = hygiene.prepare(old, {"hydrogens": "keep"})
    assert hygiene.scan(r.text)["old_names"] == 0
    ref = pdbtools.read_pdb(built)
    for res in r.structure.residues():
        other = hi.residue(ref, res.chain, res.resseq)
        for a in res.atoms:  # every atom back under the builder's name, at its place
            assert math.dist(a.xyz, hi.atom(other, a.name).xyz) < 1e-3
    # H5' / H5'' given the D names on an L sugar (as OpenMM would): named by their side again
    s = pdbtools.read_pdb(built)
    for res in s.residues():
        for a in res.atoms:
            a.name = {"H5'": "H5''", "H5''": "H5'"}.get(a.name, a.name)
    r = hygiene.prepare(hi.text_of(s), {"hydrogens": "keep"})
    assert "pair(s) of methylene hydrogens named by their side" in r.report.text()
    assert all(math.dist(a.xyz, hi.atom(hi.residue(ref, res.chain, res.resseq), a.name).xyz) < 1e-3
               for res in r.structure.residues() for a in res.atoms)


def test_five_prime_phosphates_breaks_names_records_and_cryst1():
    built = hi.helix("GGCAUC", hand="L", phosphate5=True)
    s = pdbtools.read_pdb(built)
    for res in s.segments[0][3:]:  # strand A broken after residue 3
        for a in res.atoms:
            x, y, z = a.xyz
            a.tail = a.tail[:3] + f"{x + 4.0:8.3f}{y:8.3f}{z:8.3f}" + a.tail[27:]
    text = hi.add_lines(hi.text_of(s), ["CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1"],
                        "header")
    r = hygiene.prepare(text, {"breaks": True, "strip_5p": True, "scheme": "amber", "records": "atom",
                               "cryst1": "remove"})
    names = [res.name for res in r.structure.residues()]
    assert names[:6] == ["LG5", "LG", "LC3", "LA5", "LU", "LC3"]  # the break is a 3' end and a 5' end
    assert "chain break(s) end a TER segment" in r.report.text()
    assert r.facts["phosphate5"] is False and r.facts["chirality"] == "L"
    assert not any(a.name == "P" for a in hi.residue(r.structure, "A", 4).atoms)
    assert "CRYST1" not in r.text and all(ln.startswith("ATOM") for ln in r.text.splitlines()
                                          if ln.startswith(("ATOM", "HETATM")))
    r = hygiene.prepare(text, {"scheme": "ccd"})
    assert "CRYST1" in r.text and hi.residue(r.structure, "A", 1).name == "0G"  # 5' end with its phosphate
    r = hygiene.prepare(text, {"renumber": "chain", "chains": "B"})
    assert [res.resseq for res in r.structure.residues()] == [1, 2, 3, 4, 5, 6]
    assert {res.chain for res in r.structure.residues()} == {"B"}


@pytest.mark.parametrize("link", ["3'-3'", "5'-5'", "3'-5'"])
def test_d_l_chimeras_keep_their_junctions(link):
    text = chimera.build_chimera(f"D-RNA:GGCAUC {link} L-RNA:GAUGCC")
    before = [ln for ln in text.splitlines() if ln.startswith("LINK")]
    for ops in ({"scheme": "amber", "strip_5p": True, "hydrogens": "strip", "breaks": True, "modified": "convert",
                 "missing": "rebuild", "links": "polymer", "complete": True},
                {"scheme": "ccd", "altloc": "keep"}):
        r = hygiene.prepare(text, ops)
        assert r.refusals == []
        assert r.facts["chirality"] == "mixed"
        after = [ln for ln in r.text.splitlines() if ln.startswith("LINK")]
        assert len(after) == len(before)
        s = pdbtools.read_pdb(r.text)
        assert len([res for res in s.residues() if res.name == "PO2"]) == (link != "3'-5'")
        rows = pdbtools.residue_hands(s)
        assert {r2.call for r2 in rows} == {"D", "L"}
    # a target that takes no LINK records refuses them; nothing is "repaired"
    r = hygiene.prepare(text, {"refuse_links": True})
    if before:
        assert r.refusals and "D/L chimera's junctions stay as they are" in r.refusals[0]
        assert [ln for ln in r.text.splitlines() if ln.startswith("LINK")] == before


def test_refusals_of_a_d_only_target():
    r = hygiene.prepare(hi.helix("GGCAUC", hand="L"), {"refuse_l": True, "scheme": "standard"})
    assert r.refusals and "12 L nucleotide(s) (A:1-6, B:1-6)" in r.refusals[0]
    assert hygiene.prepare(hi.helix("GGCAUC"), {"refuse_l": True, "scheme": "standard"}).refusals == []


def test_facts_describe_the_result_like_the_builder_s_port_data():
    for hand, na in (("D", "rna"), ("L", "rna"), ("L", "dna")):
        seq = "GGCAUC" if na == "rna" else "GGCATC"
        f = hygiene.prepare(hi.helix(seq, hand=hand, na=na, hydrogens=True, phosphate5=True)).facts
        assert f["chirality"] == hand and f["hydrogens"] is True and f["phosphate5"] is True
        assert (f["rna"], f["dna"]) == (na == "rna", na == "dna")
        assert f["l_rna"] == (hand == "L" and na == "rna") and f["l_dna"] == (hand == "L" and na == "dna")
    f = hygiene.prepare(hi.helix("GGCAUC", hydrogens=True), {"hydrogens": "strip"}).facts
    assert f["hydrogens"] is False


# ------------------------------------------------------------------------------------------------ the helper
SETTINGS = {"target": "test", "modified": "convert", "missing": "rebuild", "scheme": "amber", "strip_5p": True,
            "hydrogens": "strip", "breaks": True, "links": "polymer", "complete": True}


def messy_l():
    t = hi.helix("GGCAUC", hand="L", phosphate5=True, hydrogens=True)
    t = hi.drop_some_hydrogens(t)
    t = hi.with_modifications(t)
    t = hi.with_altlocs(t, "A", 3)
    t = hi.with_solvent(t)
    t = hi.without_atoms(t, [("A", 4, ("O2'", "N6", "C8")), ("B", 3, ("OP1",)), ("B", 4, ("O3'",))])
    return hi.two_models(hi.old_names(t))


def test_the_embedded_helper_is_the_module(tmp_path):
    src = tmp_path / "messy.pdb"
    src.write_text(messy_l())
    helper = tmp_path / "hygiene.py"
    helper.write_text(hygienestep.helper_source(SETTINGS, "test"))
    out, report = tmp_path / "out.pdb", tmp_path / "report.txt"
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    run = subprocess.run([sys.executable, "-I", str(helper), str(src), str(out), str(report)], capture_output=True,
                         text=True, env=env, cwd=str(tmp_path))
    assert run.returncode == 0, run.stderr
    assert hygiene.HYGIENE_FINISHED in run.stdout
    assert out.read_text() == hygiene.prepare(str(src), SETTINGS).text
    text = report.read_text()
    for heading in ("Removed:", "Converted:", "Renamed:", "Added:", "Kept:"):
        assert heading in text
    assert "A:2 OMG -> 0G" in text and "A:4 0A C8 N6 O2' (L)" in text and '"chirality": "L"' in text
    # the model check's own helper takes the result (and finds its hands as they were: L)
    report2 = modelcheck.check_model(str(out))
    assert {h.call for h in report2.hands} == {"L"}
    # --scan
    run = subprocess.run([sys.executable, "-I", str(helper), "--scan", str(src)], capture_output=True, text=True,
                         env=env)
    assert json.loads(run.stdout)["models"] == 2


def test_the_helper_stops_on_refusals_and_passes_empty_slots_on(tmp_path):
    src = tmp_path / "l.pdb"
    src.write_text(hi.helix("GGCAUC", hand="L"))
    out, report = tmp_path / "out.pdb", tmp_path / "r.txt"
    settings = dict(SETTINGS, refuse_l=True, scheme="standard")
    assert hygiene.hygiene_main([str(src), str(out), str(report)], settings) == 1
    assert not out.exists() and "STOPPED: 1 refusal(s)" in report.read_text()
    assert hygiene.hygiene_main([str(src), str(out), str(report)], dict(settings, on_refusal="keep")) == 0
    assert out.exists() and "Refused:" in report.read_text()
    slot = tmp_path / "slot.pdb"
    slot.write_text(pdbtools.empty_slot_text(2, 3, 1))
    assert hygiene.hygiene_main([str(slot), str(out), str(report)], settings) == 0
    assert pdbtools.is_empty_slot(str(out)) and "empty slot" in report.read_text()
    assert hygiene.hygiene_main(["only-one"], settings) == 2
