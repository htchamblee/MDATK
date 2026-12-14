"""The mirror image (mdatk pdb mirror, pdbtools.mirror_structure, the hygiene step's 'Mirror image'): a D helix of the
structure builder reflected through x = 0 is the builder's L helix atom for atom and name for name (RNA and DNA,
plain and Amber names, both ways), inversion is the same enantiomer turned 180 degrees, twice is the input; the
crystal records follow (the space group's enantiomorph, the operators, ANISOU, SEQRES, LINK) and a reflection's cell
spans the mirrored lattice; amino acids become the CCD's D components; the hygiene step mirrors and tells the
steps after it the new hands."""

import os

import numpy as np
import pytest

from mdatk import builder as B
from mdatk import hygiene
from mdatk import pdbtools as pt
from mdatk.config import Project
from mdatk.workflows.hygienestep import mirrored_hands
from mdatk.workflows.plan import Plan, add_node, connect


def coords(s):
    return np.array([a.xyz for r in s.residues() for a in r.atoms])


def names(s):
    return [r.name for r in s.residues()], [a.name for r in s.residues() for a in r.atoms]


@pytest.mark.parametrize("na,seq,partner,scheme", [
    ("rna", "GGUAGCUACC", "GGUAGUUACC", None), ("rna", "GGUAGCUACC", "GGUAGUUACC", "amber"),
    ("dna", "GCGTGCG", "CGCACGC", None), ("dna", "GCGTGCG", "CGCACGC", "amber")])
def test_the_builders_l_helix_is_the_mirror_image_of_its_d_helix(na, seq, partner, scheme):
    d = B.build_helix(seq, partner=partner, hydrogens=True, chirality="D", na=na, scheme=scheme)
    l_ = B.build_helix(seq, partner=partner, hydrogens=True, chirality="L", na=na, scheme=scheme)
    for src, dst in ((d, l_), (l_, d)):
        res = pt.mirror(src, plane="x")
        got, want = pt.read_pdb(res.text), pt.read_pdb(dst)
        assert names(got) == names(want)
        assert np.abs(coords(got) - coords(want)).max() == 0.0
        hands = pt.residue_hands(got)
        assert {h.call for h in hands} == {"L" if dst is l_ else "D"} and {h.name_hand for h in hands} == {h.call
                                                                                                      for h in hands}
    inverted = pt.read_pdb(pt.mirror(d).text)
    reflected = pt.read_pdb(pt.mirror(d, plane="x").text)
    assert names(inverted) == names(reflected)
    assert np.abs(coords(inverted) * [1, -1, -1] - coords(reflected)).max() == 0.0  # turned 180 degrees about x
    twice = pt.read_pdb(pt.mirror(pt.mirror(d).text).text)
    assert names(twice) == names(pt.read_pdb(d)) and np.abs(coords(twice) - coords(pt.read_pdb(d))).max() == 0.0


def test_a_scheme_can_be_chosen_and_the_centre_kept():
    d = B.build_helix("GGCGC", partner="auto", chirality="D")
    res = pt.read_pdb(pt.mirror(d, scheme="amber").text)
    assert [r.name for r in res.residues()][:3] == ["LG5", "LG", "LC"]
    s = pt.read_pdb(d)
    mid = coords(s).mean(axis=0)
    kept = pt.mirror(d, centre=True)
    assert np.allclose(coords(pt.read_pdb(kept.text)).mean(axis=0), mid, atol=2e-3)
    assert "through the centre of the atoms" in kept.notes[0]


CRYSTAL_HEADER = [
    "CRYST1   52.300   52.300  120.400  90.00  90.00  90.00 P 41 21 2     8",
    "ORIGX1      1.000000  0.000000  0.000000        0.00000",
    "SCALE1      0.019120  0.000000  0.000000        0.00000",
    "MTRIX1   1  0.500000 -0.866025  0.000000       12.34500    1",
    "MTRIX2   1  0.866025  0.500000  0.000000       -1.00000    1",
    "MTRIX3   1  0.000000  0.000000  1.000000        0.00000    1",
    "REMARK 290   SMTRY1   2 -1.000000  0.000000  0.000000       26.15000",
    "REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000",
    "SEQRES   1 A    5    G   G   C   G   C",
    "SEQRES   1 P    3  ALA GLY HIS",
    "LINK         O3'   G A   1                 P     G A   2     1555   1555  1.60  ",
]
OTHER = [
    "ATOM   1001  N   ALA P   1      10.000  10.000  10.000  1.00 20.00           N",
    "ATOM   1002  CA  ALA P   1      11.000  10.500  10.000  1.00 20.00           C",
    "ATOM   1003  N   GLY P   2      12.000  11.000  10.000  1.00 20.00           N",
    "ATOM   1004  N   HIE P   3      13.000  11.000  10.000  1.00 20.00           N",
    "HETATM 1006  C1  GOL L   1      20.000  20.000  20.000  1.00 20.00           C",
    "HETATM 1007  C2  GOL L   1      21.000  20.000  20.000  1.00 20.00           C",
    "HETATM 1008  O   HOH W   1      30.000  30.000  30.000  1.00 20.00           O",
    "HETATM 1009 MG    MG M   1      31.000  30.000  30.000  1.00 20.00          MG",
]


def crystal(header=CRYSTAL_HEADER):
    atoms = [ln for ln in B.build_helix("GGCGC", partner="none").splitlines() if ln.startswith("ATOM")]
    anisou = "ANISOU" + atoms[0][6:28] + "   1234   2345   3456    -12    345    -67" + atoms[0][70:]
    return "\n".join(list(header) + [atoms[0], anisou] + atoms[1:] + ["TER"] + OTHER + ["END"]) + "\n"


def records(text, *starts):
    return [ln for ln in text.splitlines() if ln.startswith(starts)]


def test_the_crystal_records_follow_an_inversion():
    res = pt.mirror(crystal())
    text = res.text
    assert records(text, "CRYST1") == ["CRYST1   52.300   52.300  120.400  90.00  90.00  90.00 P 43 21 2     8"]
    assert not records(text, "SCALE", "ORIGX")
    assert records(text, "MTRIX1")[0] == "MTRIX1   1  0.500000 -0.866025  0.000000      -12.34500    1"
    assert records(text, "MTRIX2")[0] == "MTRIX2   1  0.866025  0.500000  0.000000        1.00000    1"
    assert records(text, "REMARK 290")[0].endswith("-26.15000")
    assert records(text, "SEQRES") == ["SEQRES   1 A    5   0G  0G  0C  0G  0C", "SEQRES   1 P    3  DAL GLY DHI"]
    assert "0G A   1" in records(text, "LINK")[0] and "0G A   2" in records(text, "LINK")[0]
    assert records(text, "ANISOU")[0][28:70] == "   1234   2345   3456    -12    345    -67"  # U is even
    s = pt.read_pdb(text)
    by = {r.chain: r.name for r in s.residues()}
    assert [r.name for r in s.residues() if r.chain == "P"] == ["DAL", "GLY", "HIE"]
    assert by["L"] == "GOL" and by["W"] == "HOH" and by["M"] == "MG"
    assert any("HIE" in n and n.startswith("WARNING") for n in res.notes)
    assert any("GOL" in n and n.startswith("WARNING") for n in res.notes)
    assert any("P 43 21 2 (its enantiomorph)" in n for n in res.notes)
    back = pt.mirror(text)
    assert records(back.text, "CRYST1", "MTRIX", "REMARK 290", "REMARK 350", "SEQRES", "ANISOU") == \
        records(pt.clean(crystal()).text, "CRYST1", "MTRIX", "REMARK 290", "REMARK 350", "SEQRES", "ANISOU")


def test_a_reflection_writes_p1_and_negates_what_mixes_its_axis():
    res = pt.mirror(crystal(), plane="x")
    assert records(res.text, "CRYST1")[0][55:66].strip() == "P 1"
    assert any(n.startswith("WARNING: CRYST1") for n in res.notes)
    assert records(res.text, "MTRIX1")[0] == "MTRIX1   1  0.500000  0.866025  0.000000      -12.34500    1"
    assert records(res.text, "MTRIX2")[0] == "MTRIX2   1 -0.866025  0.500000  0.000000       -1.00000    1"
    assert records(res.text, "ANISOU")[0][28:70] == "   1234   2345   3456     12   -345    -67"  # U12, U13
    z = pt.mirror(crystal(), plane="z")
    assert records(z.text, "ANISOU")[0][28:70] == "   1234   2345   3456    -12   -345     67"  # U13, U23
    shifted = [ln.replace("P 41 21 2", "I 41 2 2 ") for ln in CRYSTAL_HEADER]
    res = pt.mirror(crystal(shifted))
    assert records(res.text, "CRYST1")[0][55:66].strip() == "P 1" and any("origin" in n for n in res.notes)
    res = pt.mirror(crystal(), centre=True)
    assert records(res.text, "CRYST1")[0][55:66].strip() == "P 1"


def _cell_vectors(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0], [cx, cy, np.sqrt(c * c - cx * cx - cy * cy)]])


def test_a_reflected_cell_spans_the_mirrored_lattice():
    rng = np.random.default_rng(5)
    for _ in range(100):
        cell = (*rng.uniform(20, 90, 3), *rng.uniform(70, 110, 3))
        line = "CRYST1{:9.3f}{:9.3f}{:9.3f}{:7.2f}{:7.2f}{:7.2f} P 1           1".format(*cell)
        read = lambda ln: [float(ln[k:k + 9]) for k in (6, 15, 24)] + [float(ln[k:k + 7]) for k in (33, 40, 47)]  # noqa
        v = _cell_vectors(*read(line))
        assert pt._cell_line(line, None, False, [])[6:54] == line[6:54]  # inversion: the same cell
        for k, plane in enumerate("xyz"):
            flip = np.ones(3)
            flip[k] = -1
            w = _cell_vectors(*read(pt._cell_line(line, plane, False, [])))
            n = np.linalg.solve((v * flip).T, w.T)
            assert np.allclose(n, np.round(n), atol=1e-9) and abs(abs(np.linalg.det(np.round(n))) - 1) < 1e-9


def test_d_amino_acids_are_polymer_and_map_back():
    text = "\n".join(OTHER[:3] + ["END"]) + "\n"
    s = pt.read_pdb(pt.mirror(text).text)
    assert [r.name for r in s.residues()] == ["DAL", "GLY"]
    assert all(pt._is_polymer(r) for r in s.residues()) and pt._code(next(s.residues())) == "A"
    assert set(hygiene.classify(s).values()) == {"polymer"}
    assert [r.name for r in pt.read_pdb(pt.mirror(pt.write_pdb(s)).text).residues()] == ["ALA", "GLY"]


def test_coordinates_that_do_not_fit_are_refused():
    line = "ATOM      1  CA  ALA A   1    1000.000  10.000  10.000  1.00 20.00           C\nEND\n"
    with pytest.raises(pt.PDBError, match="centre"):
        pt.mirror(line, plane="x")
    assert pt.mirror(line, plane="x", centre=True).text


def test_the_command(tmp_path, capsys):
    src = tmp_path / "d.pdb"
    src.write_text(B.build_helix("GGCGC", partner="auto"))
    out = tmp_path / "l.pdb"
    assert pt.main(["mirror", str(src), "-o", str(out), "--plane", "x"]) == 0
    s = pt.read_pdb(str(out))
    pt.assign_chirality(s)
    assert {r.chirality for r in s.residues()} == {"L"} and {r.name for r in s.residues()} == {"0G", "0C"}
    assert "Mirror image (reflection through the plane x" in capsys.readouterr().err


def test_hygiene_mirrors_before_the_names():
    d = B.build_helix("GGUAGCUACC", partner="auto", hydrogens=True)
    res = hygiene.prepare(d, {"mirror": "invert", "scheme": "amber"})
    assert res.facts["chirality"] == "L" and res.facts["l_rna"]
    assert [r.name for r in res.structure.residues()][:2] == ["LG5", "LG"]
    assert any(line.startswith("Mirror image (inversion") for line in res.report.lines["converted"])
    plain = hygiene.prepare(d)
    assert plain.facts["chirality"] == "D"
    with pytest.raises(pt.PDBError):
        hygiene.prepare(d, {"mirror": "w"})


def test_the_hygiene_step_passes_the_new_hands_on(tmp_path):
    assert mirrored_hands({"chirality": "D", "rna": True, "l_rna": False}) == {"chirality": "L", "l_rna": True}
    assert mirrored_hands({"chirality": "L", "rna": True, "l_rna": True}) == {"chirality": "D", "l_rna": False}
    assert mirrored_hands({"chirality": "mixed", "rna": True, "l_rna": True})["l_rna"] is True
    p = Project()
    wf = p.workflow
    b = add_node(wf, "structure-builder", settings=dict(mode="helix", sequence="GGUAGCUACC", chirality="D",
                                                        hydrogens=True))
    h = add_node(wf, "pdb-hygiene", settings=dict(mirror="invert"))
    o = add_node(wf, "openmm-md", settings=dict(source="amoeba", stages=[dict(name="min", kind="min",
                                                                              distres=False)]))
    connect(wf, b.id, "pdb", h.id, "structure")
    connect(wf, h.id, "structure", o.id, "structure")
    plan = Plan(wf, root=str(tmp_path), stamp="t")
    assert not [i for s in plan.steps.values() for i in s.issues if i.level == "error"]
    data = plan.steps[o.id].ctx.data("structure")
    assert data["chirality"] == "L" and data["l_rna"] is True
    files = plan.generate()[h.id]
    helper = next(f for f in files if f.name.endswith(".py"))
    assert "'mirror': 'invert'" in helper.content and "def mirror_structure" in helper.content
    assert os.path.basename(helper.name)
