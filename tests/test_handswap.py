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


def test_rna_monomer_is_the_crystal_s():
    """The nucleotide an RNA helix mirrors: 36LL's C2'-endo, anti L-uridine as a D nucleotide, on every base."""
    for base in "ACGU":
        m = handswap.monomer(base, True, "rna")
        assert set(m) == set(builder.template(base, True, "rna"))
        n, ref, _b = builder.GLYCOSIDIC[base]
        chi = handswap._dihedral(m["O4'"], m["C1'"], m[n], m[ref])
        nu2 = handswap._dihedral(m["C1'"], m["C2'"], m["C3'"], m["C4'"])
        gamma = handswap._dihedral(m["O5'"], m["C5'"], m["C4'"], m["C3'"])
        assert chi == pytest.approx(-133, abs=2) and nu2 < -25 and gamma == pytest.approx(47, abs=2)
        assert pdbtools.sugar_chirality(m, base)[0] == "D"
        # OP1 / OP2 by the hand, as in the builder's own monomer
        d = builder.template(base, False, "rna")
        assert all(np.dot(x["OP1"] - x["P"], np.cross(x["OP2"] - x["P"], x["O5'"] - x["P"])) < 0 for x in (m, d))
    assert handswap.monomer("G", True, "dna").keys() == builder.template("G", True, "dna").keys()


@pytest.fixture(scope="module")
def rna_l():
    notes = []
    return builder.build_helix("AUC(L)UUCU", na="rna", hydrogens=True, scheme="ccd", notes=notes), notes


def test_rna_junctions_follow_36ll(rna_l):
    """The neighbourhood of PDB 36LL's L-U11 (C10, U11, U12): the pair, the C2'-endo sugar and every torsion of the
    two junctions as in the crystal."""
    pdb, notes = rna_l
    hands, s = _hands(pdb)
    assert hands == "DDDLDDDDDDDDDD"
    res = list(s.residues())
    c, u, nxt, a = res[2], res[3], res[4], res[10]
    assert np.linalg.norm(_xyz(u, "N3") - _xyz(a, "N1")) < 3.0 and np.linalg.norm(_xyz(u, "O4") - _xyz(a, "N6")) < 3.1
    t = lambda *q: handswap._dihedral(*(_xyz(r, n) for r, n in q))  # noqa: E731
    got = {"zeta in": t((c, "C3'"), (c, "O3'"), (u, "P"), (u, "O5'")),
           "alpha in": t((c, "O3'"), (u, "P"), (u, "O5'"), (u, "C5'")),
           "gamma": t((u, "O5'"), (u, "C5'"), (u, "C4'"), (u, "C3'")),
           "chi": t((u, "O4'"), (u, "C1'"), (u, "N1"), (u, "C2")),
           "epsilon": t((u, "C4'"), (u, "C3'"), (u, "O3'"), (nxt, "P")),
           "zeta out": t((u, "C3'"), (u, "O3'"), (nxt, "P"), (nxt, "O5'")),
           "alpha out": t((u, "O3'"), (nxt, "P"), (nxt, "O5'"), (nxt, "C5'")),
           "gamma next": t((nxt, "O5'"), (nxt, "C5'"), (nxt, "C4'"), (nxt, "C3'"))}
    crystal = {"zeta in": -85, "alpha in": -163, "gamma": -47, "chi": 133, "epsilon": 83, "zeta out": -152,
               "alpha out": 76, "gamma next": -174}
    for name, value in crystal.items():
        assert abs((got[name] - value + 180) % 360 - 180) < 15, (name, got[name], value)
    assert t((u, "C1'"), (u, "C2'"), (u, "C3'"), (u, "C4'")) > 25  # nu2 of a mirrored C2'-endo sugar
    assert any("C2'-endo nucleotide of PDB 36LL" in n for n in notes)
    assert not any("not closed" in n for n in notes)


def test_rna_purine_and_an_l_helix():
    """Another base, and a D nucleotide in an L-RNA helix (the mirror image of the same junction)."""
    notes = []
    hands, s = _hands(builder.build_helix("GC(D)AGC", chirality="L", na="rna", notes=notes))
    assert hands == "LLDLLLLLLL" and not any("not closed" in n for n in notes)
    res = list(s.residues())
    assert np.linalg.norm(_xyz(res[2], "N1") - _xyz(res[7], "N3")) < 3.2
    assert np.linalg.norm(_xyz(res[2], "N6") - _xyz(res[7], "O4")) < 3.2


def test_marked_rna_cites_the_crystal():
    from mdatk import citations as C
    from mdatk.workflows import TOOLS

    assert C.helix_resources("rna", swapped=True) == ["arnott-arna", "arna-crystal", "pdb-36ll"]
    assert C.helix_resources("dna", swapped=True) == C.helix_resources("dna")
    assert list(C.RESOURCES["pdb-36ll"].keys) == ["essex2026"]
    assert C.REFERENCES["essex2026"].doi == "10.1021/jacs.6c14723"
    tool = TOOLS["structure-builder"]
    assert "pdb-36ll" in tool.resources(tool.normalise(dict(sequence="GGC(L)AUCC")))
    assert "pdb-36ll" not in tool.resources(tool.normalise(dict(sequence="GGCAUCC")))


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
