"""docs/NBFIX19.md is the record of where the NBfix19 Lennard-Jones pair values come from (Mlýnský et al., JCTC
2026). The table there, the ParmEd lines the Amber build writes and the citations must say the same."""
import os
import re

from mdatk import citations as C
from mdatk.workflows import amber

DOC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "docs", "NBFIX19.md")
PAPER_DOI = "10.1021/acs.jctc.6c00924"


def documented_pairs():
    """{(type, partner types): (rmin, eps)} from the table of docs/NBFIX19.md."""
    with open(DOC, encoding="utf-8") as fh:
        text = fh.read()
    out = {}
    for row in re.finditer(r"^\| `(\w+)` – `(\w+)`(?:, `(\w+)`)?[^|]*\|[^|]*\| ([\d.]+) \| ([\d.]+) \|", text, re.M):
        a, b, c, rmin, eps = row.groups()
        out[(a, ",".join(t for t in (b, c) if t))] = (float(rmin), float(eps))
    return out, text


def written_pairs(lines):
    out = {}
    for ln in lines:
        m = re.match(r"changeLJPair @%(\S+) @%(\S+) (\S+) (\S+)$", ln)
        if m:
            a, b, rmin, eps = m.groups()
            out[(a, b)] = (float(rmin), float(eps))
    return out


def test_the_written_pairs_are_the_documented_values():
    doc, _text = documented_pairs()
    assert len(doc) == 3
    # the default build (retyped CP library) names the phosphate oxygens OP / OR, as the paper does
    cp = written_pairs(amber._cp_masks(amber.NBFIX19_LINES))
    want = {("NB,NC", "H"): doc[("H", "NB,NC")], ("HO", "OP"): doc[("HO", "OP")], ("HO", "OR"): doc[("HO", "OR")]}
    assert cp == want
    assert "addLJType @%NB,NC" in amber.NBFIX19_LINES
    # the L-RNA library's bridging oxygen takes the bridging-oxygen value
    assert written_pairs(amber.lrna_pair_lines(True, False)) == {("HO", "LD"): doc[("HO", "OR")]}


def test_the_values_and_their_source_are_recorded():
    doc, text = documented_pairs()
    assert doc[("H", "NB,NC")] == (2.1, 0.63) and doc[("HO", "OR")] == (3.03, 0.01) and doc[("HO", "OP")] == (2.73, 0.01)
    assert PAPER_DOI in text and "CC-BY 4.0" in text and "10.1021/acs.jctc.8b00955" in text
    # the quoted sentences carry the same numbers as the table
    assert "R = 2.1 Å and ε = 0.63 kcal/mol" in text and "R = 3.03 Å" in text and "R = 2.73 Å" in text
    assert "0.01 kcal/mol" in text


def test_the_paper_the_values_come_from_is_cited_first():
    assert C.RESOURCES["nbfix19"].keys == ("mlynsky2026", "kuhrova2019")
    ref = C.REFERENCES["mlynsky2026"]
    assert ref.doi == PAPER_DOI and "2026, 22, 9154-9166" in ref.text and ref.verified.startswith("web:")
    header = "\n".join(amber.NBFIX19_LINES)
    assert PAPER_DOI in header and "JCTC 2026, 22" in header
