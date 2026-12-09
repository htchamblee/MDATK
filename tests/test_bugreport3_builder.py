"""Regression tests for the builder item of the bug report on MDATK 0.1.4.1 (addendum 3): MDATK-BUG-132, the G·U
wobble pairs of the structure builder.  0.1.4.1 turned both bases in their plane about C1' only, which turned the U
against its own sugar (C6-O5' 2.87 Å, H6-O5' 1.84 Å, O4'-C1'-N1 100.4 degrees) wherever the pair was.  Each wobble
nucleotide now gets the three turns fitted to crystal G·U pairs (builder.WOBBLE_TURNS)."""

import itertools
import math

import numpy as np
import pytest

from mdatk import builder as B
from mdatk import modelcheck as M
from mdatk import pdbtools

WC = {"A": "U", "U": "A", "G": "C", "C": "G"}


def atoms(text):
    out = {}
    for ln in text.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            out[(ln[21], int(ln[22:26]), ln[12:16].strip())] = np.array(
                [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return out


def angle(at, a, b, c):
    u, v = at[a] - at[b], at[c] - at[b]
    return math.degrees(math.acos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))


@pytest.mark.parametrize("partner, g, u", [("GGUAGUUACC", ("A", 5), ("B", 6)),   # G·U in the helix
                                           ("GGUAGCUACU", ("A", 1), ("B", 10))])  # G·U at the 3' end of B
def test_132_wobble_geometry(partner, g, u):
    at = atoms(B.build_helix("GGUAGCUACC", partner=partner, hydrogens=True))
    dist = lambda a, b: float(np.linalg.norm(at[a] - at[b]))  # noqa: E731
    assert dist(u + ("C6",), u + ("O5'",)) == pytest.approx(3.05, abs=0.01)  # 2.87 before; crystal 3.14-3.31
    assert dist(u + ("H6",), u + ("O5'",)) == pytest.approx(2.02, abs=0.01)  # 1.84 before
    assert dist(g + ("O6",), u + ("N3",)) == pytest.approx(2.78, abs=0.01)  # crystal 2.80 ± 0.08
    assert dist(g + ("N1",), u + ("O2",)) == pytest.approx(2.89, abs=0.01)  # crystal 2.88 ± 0.08
    assert angle(at, u + ("O4'",), u + ("C1'",), u + ("N1",)) == pytest.approx(104.5, abs=0.1)  # 100.4 before
    # the whole-nucleotide turn about the P-P line keeps the backbone links (O3'-P 1.6 Å)
    for chain, nums in (("A", range(1, 10)), ("B", range(1, 10))):
        for k in nums:
            if (chain, k + 1, "P") in at:
                assert dist((chain, k, "O3'"), (chain, k + 1, "P")) == pytest.approx(1.6, abs=0.03)


def _configurations():
    """Every neighbourhood of a G·U and a U·G pair: in the helix with each Watson-Crick neighbour on either side, at
    the 5' end and at the 3' end of strand A with each neighbour; with and without a 5'-phosphate."""
    seen = set()
    for w1, w2 in (("G", "U"), ("U", "G")):
        for left, right in itertools.product("ACGU", repeat=2):
            for seq, k in (("G" + left + w1 + right + "C", 2), (w1 + right + "GC", 0), ("GC" + left + w1, 3)):
                partner = "".join(WC[b] for b in seq)[::-1]
                j = len(seq) - 1 - k
                partner = partner[:j] + w2 + partner[j + 1:]
                for p5 in (False, True):
                    if (seq, partner, p5) not in seen:
                        seen.add((seq, partner, p5))
                        yield seq, partner, p5


def test_132_no_close_contact_in_any_neighbourhood():
    """MDATK's model check (heavy-atom clashes and hydrogen contacts): none in any configuration; the in-plane turns of
    0.1.4.1 gave every one of them the U's H6 against its own O5'."""
    configs = list(_configurations())
    assert len(configs) >= 60
    for seq, partner, p5 in configs:
        s = pdbtools.read_pdb(B.build_helix(seq, partner=partner, hydrogens=True, phosphate5=p5))
        assert not M.check_clashes(s).clashes, (seq, partner, p5)
        assert not M.check_hydrogen_contacts(s).clashes, (seq, partner, p5)
    # (the in-plane turns alone, as 0.1.4.1 built them)
    old = dict(B.WOBBLE_TURNS)
    try:
        B.WOBBLE_TURNS.update({"G": (-11.8, 0.0, 0.0), "U": (8.7, 0.0, 0.0)})
        s = pdbtools.read_pdb(B.build_helix("GGUAGCUACC", partner="GGUAGUUACC", hydrogens=True))
        assert any({"B:6:O5'", "B:6:H6"} == {c.first, c.second} for c in M.check_hydrogen_contacts(s).clashes)
    finally:
        B.WOBBLE_TURNS.clear()
        B.WOBBLE_TURNS.update(old)
