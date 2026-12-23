"""Nucleotides of the other hand in the builder's helices (mdatk.handswap): the (L) / (D) marks, DL7."""

import numpy as np
import pytest

from mdatk import builder, handswap, pdbtools


def _hands(pdb):
    s = pdbtools.read_pdb(pdb)
    out = []
    for r in s.residues():
        nt = pdbtools.nucleotide(r, infer=True)
        out.append(pdbtools.sugar_chirality(r.coords(), nt.base)[0] or "?")
    return "".join(out), s


def _xyz(res, name):
    return np.array(res.coords()[name])


def _vol(res, c, a, b, d):
    c, a, b, d = (_xyz(res, n) for n in (c, a, b, d))
    return float(np.dot(a - c, np.cross(b - c, d - c)))


def test_parse_marks():
    m = handswap.parse_marks("GCG(L)TGCG")
    assert m.text == "GCGTGCG" and m.positions == {3: "L"}
    m = handswap.parse_marks("5'-GC ( d ) A-u-3'", "partner")
    assert m.text == "5'-GC A-u-3'" and m.positions == {2: "D"}
    assert builder.parse_sequence(m.text)[0] == "GCAU"
    assert handswap.parse_marks("GGCAU").positions == {}
    with pytest.raises(builder.BuildError, match="before a base letter"):
        handswap.parse_marks("GCGTGCG(L)")
    with pytest.raises(builder.BuildError, match="before a base letter"):
        handswap.parse_marks("GC(L)(L)G")


def test_check_marks_and_check_helix():
    marks = handswap.parse_marks("GCG(L)TGCG")
    assert "L nucleotide(s) at 4 in the D helix" in handswap.check_marks(marks, "D", 7)[0]
    with pytest.raises(builder.BuildError, match="the hand of the whole helix"):
        handswap.check_marks(marks, "L", 7)
    msgs = builder.check_helix("GCG(L)TGCG", na="dna", chirality="D")
    assert not [m for m in msgs if m[0] == "error"]
    assert any("L nucleotide(s) at 4" in text for _level, text in msgs)
    assert builder.check_helix("GCG(L)TGCG", na="dna", chirality="L")[0][0] == "error"
    assert builder.check_helix("GG(L)CC", pairing="hoogsteen")[0][0] == "error"
    # the plain sequences, for every caller that only needs those
    assert builder.resolve_partner("GCG(L)TGCG", na="dna")[:2] == ("GCGTGCG", "CGCACGC")
    assert builder.marked_hands("GCG(L)TGCG") == {"L"}
    assert builder.marked_hands("GCGTGCG", "CGC(L)ACGC") == {"L"}
    assert builder.marked_hands("GCG(L") == set()


def test_refusals():
    with pytest.raises(builder.BuildError, match="the hand of the whole helix"):
        builder.build_helix("GCG(D)TGCG", na="dna")
    with pytest.raises(builder.BuildError, match="5'-phosphate"):
        builder.build_helix("(L)GCGC", na="dna", phosphate5=True)
    with pytest.raises(builder.BuildError, match="Watson-Crick duplexes and single strands"):
        builder.build_helix("GG(L)CC", pairing="hoogsteen")


@pytest.fixture(scope="module")
def dl7():
    notes = []
    pdb = builder.build_helix("GCG(L)TGCG", na="dna", hydrogens=True, scheme="amber", start=(1, 8), notes=notes)
    return pdb, notes


def test_dl7(dl7):
    pdb, notes = dl7
    hands, s = _hands(pdb)
    assert hands == "DDDLDDDDDDDDDD"
    res = list(s.residues())
    assert res[3].name == "LDT"
    assert "REMARK 951 L-NUCLEOTIDE A4" in pdb
    note = [n for n in notes if n.startswith("L nucleotide A4")]
    assert note and not any(n.startswith("WARNING: junction not closed") for n in notes)
    # both phosphodiesters closed
    t4, g3, g5 = res[3], res[2], res[4]
    assert np.linalg.norm(_xyz(g3, "O3'") - _xyz(t4, "P")) == pytest.approx(1.60, abs=0.05)
    assert np.linalg.norm(_xyz(t4, "O3'") - _xyz(g5, "P")) == pytest.approx(1.60, abs=0.05)
    # epsilon trans at the junctions (B-form; Blommers et al.), alpha trans at P4 and P5 (their 31P reading)
    from mdatk.handswap import _dihedral
    eps = _dihedral(*(_xyz(r, n) for r, n in ((t4, "C4'"), (t4, "C3'"), (t4, "O3'"), (g5, "P"))))
    assert abs(eps) > 120
    for a, b in ((g3, t4), (t4, g5)):
        alpha = _dihedral(*(_xyz(r, n) for r, n in ((a, "O3'"), (b, "P"), (b, "O5'"), (b, "C5'"))))
        assert abs(alpha) > 120
    # t4 pairs with A11 as built: N3-H3...N1
    a11 = res[10]
    assert np.linalg.norm(_xyz(t4, "N3") - _xyz(a11, "N1")) < 3.2
    # every name of t4 is the mirror image of its neighbours': H2' / H2'', H5' / H5'', OP1 / OP2
    for c, a, b, d in (("C2'", "C1'", "C3'", "H2'"), ("C5'", "C4'", "O5'", "H5'"), ("P", "O5'", "OP2", "OP1")):
        assert _vol(t4, c, a, b, d) * _vol(g3, c, a, b, d) < 0
        assert _vol(g5, c, a, b, d) * _vol(g3, c, a, b, d) > 0
    # bonds in the relaxed backbone stay bonds
    for r in res[1:6]:
        x = r.coords()
        for a, b in (("C3'", "O3'"), ("C4'", "C3'"), ("C5'", "C4'"), ("O5'", "C5'"), ("P", "O5'"), ("C1'", "O4'")):
            assert 1.35 < np.linalg.norm(np.array(x[a]) - np.array(x[b])) < 1.60


def test_l_helix_with_a_d_nucleotide_and_a_marked_partner():
    hands, s = _hands(builder.build_helix("GC(D)GC", partner="none", chirality="L", na="dna", hydrogens=True))
    assert hands == "LLDL"
    hands, _s = _hands(builder.build_helix("GCGTGCG", partner="CGC(L)ACGC", na="dna"))
    assert hands == "DDDDDDDDDDLDDD"


def test_port_data_and_checks_of_a_marked_helix():
    from mdatk.workflows import TOOLS
    from mdatk.workflows.base import StepContext

    tool = TOOLS["structure-builder"]
    ctx = StepContext("p", 1, "s", tool.tag)
    s = tool.normalise(dict(sequence="GCG(L)TGCG", nucleic_acid="dna"))
    values = tool.output_values(s, ctx)
    assert values["pdb"].data == {"chirality": "mixed", "l_rna": False, "dna": True, "l_dna": True, "rna": False,
                                  "build": "helix"}
    model = values["secstruct"].data["rna_model"]
    assert model.sequence == "GCGUGCGCGCACGC"  # the pairs as the RNA model reads them
    assert not [i for i in tool.check(s, ctx) if i.level == "error"]
    wrong = tool.normalise(dict(sequence="GCG(L)TGCG", nucleic_acid="dna", chirality="L"))
    assert [i for i in tool.check(wrong, ctx) if i.level == "error"]
    assert "GCG(L)TGCG" in tool.command(s, ctx)  # passed through to the build
