"""PDBs of systems past 9999 residues / 99999 atoms.  OpenMM writes residue numbers and atom serials there in
hexadecimal (10000 is 'A000') and, with its residue ids kept, the ids of its water-box tiles ('9', 'A', '100A' ...):
MDATK's PDB reader stopped ("unreadable residue number 'A000'") and MDAnalysis merged the waters (21,005 residues
read for 90,345).  The OpenMM step's helper now writes such chains numbered 1 .. 9999 again, continued in chains of
their own; the reader reads OpenMM's numbers, hybrid-36 and the tiles' ids, for files written before."""

import pytest

from mdatk import builder as B
from mdatk import pdbtools
from mdatk.workflows.scripts import openmm_md as H


def test_the_reader_reads_numbers_past_the_field():
    num = pdbtools.pdb_number
    assert [num("   7"), num("9999"), num("  -3")] == [7, 9999, -3]
    # OpenMM: 10000 + (hex value - 0xA000)
    assert [num("A000"), num("A00F"), num("A010"), num("FFFF")] == [10000, 10015, 10016, 10000 + 0x5FFF]
    # hybrid-36 (not hexadecimal digits): upper case from 10000, lower case after it
    assert num("A00G") == 10016 and num("ZZZZ") == 10000 + 26 * 36 ** 3 - 1 and num("a000") == 10000 + 26 * 36 ** 3
    # the ids of OpenMM's water-box tiles: one-to-one, residues told apart where the id changes
    assert num("   A") == 10 and num("100A") == int("100A", 36)
    for bad in ("1-2 ", "  ?!", "    "):
        with pytest.raises(ValueError):
            num(bad)


def _line(serial, name, resname, chain, number, x=0.0, record="HETATM"):
    return (f"{record:<6}{serial:>5} {name:<4} {resname:>3} {chain}{number:>4}    {x:8.3f}{0.0:8.3f}{0.0:8.3f}"
            f"  1.00  0.00           {name[0]:>2}")


def test_the_writer_numbers_overflowing_chains_again():
    solute = [_line(1, "P", "G", "A", "1", record="ATOM"), _line(2, "C1'", "G", "A", "1", record="ATOM"), "TER"]
    small = ["REMARK   1 CREATED WITH OPENMM"] + solute + [_line(3, "O", "HOH", "B", "1"), _line(4, "O", "HOH", "B", "2"),
                                                         "TER", "END"]
    assert H.fit_pdb_numbers(small) == (small, "")  # nothing to do: unchanged
    waters = [_line(3 + k, "O", "HOH", "B", n, x=float(k)) for k, n in
              enumerate(["9998", "9999", "A000", "A001", "   9", "   A", "   9"])]
    lines = ["REMARK   1 CREATED WITH OPENMM"] + solute + waters + ["TER   10      HOH B   9", "CONECT    1    2", "END"]
    out, note = H.fit_pdb_numbers(lines)
    assert "numbered again in 1 chain(s)" in note and "CONECT" not in note
    atoms = [ln for ln in out if ln.startswith(("ATOM", "HETATM"))]
    assert [a[30:38] for a in atoms] == [ln[30:38] for ln in lines if ln.startswith(("ATOM", "HETATM"))]  # order
    assert [(a[21], a[22:26]) for a in atoms] == [("A", "   1")] * 2 + [("B", f"{k:4d}") for k in range(1, 8)]
    assert "CONECT    1    2" in out and out[1].startswith("REMARK   1 MDATK: residues numbered again")
    # more than 9999 residues in one chain: continued in a chain of its own after a TER; serials past 99999 wrap
    many = solute + [_line(3 + k, "O", "HOH", "B", "A000" if k == 0 else f"{(k % 9000) + 1:4d}") for k in range(10001)]
    many[3:] = [ln[:6] + ("A0000" if k == 5000 else ln[6:11]) + ln[11:] for k, ln in enumerate(many[3:])]
    out, note = H.fit_pdb_numbers(many + ["CONECT    1    2", "END"])
    atoms = [ln for ln in out if ln.startswith(("ATOM", "HETATM"))]
    assert (atoms[2][21:26], atoms[10000][21:26], atoms[10001][21:26], atoms[10002][21:26]) == \
        ("B   1", "B9999", "W   1", "W   2")
    assert out[out.index(atoms[10001]) - 1] == "TER" and not [ln for ln in out if ln.startswith("CONECT")]
    assert "continued in chains W" in note and "atom serials past 99999 wrap" in note
    assert [int(a[6:11]) for a in atoms[:3]] == [1, 2, 3]


def test_a_large_system_pdb_is_read_whole(tmp_path):
    """A 5-nt L strand in more than 9999 waters, written by the helper as the OpenMM step writes its system PDB:
    every residue apart for MDAnalysis and for MDATK's reader, the strand's chain and numbers kept."""
    pytest.importorskip("openmm")
    from openmm import app, unit
    mda = pytest.importorskip("MDAnalysis")
    src = tmp_path / "s.pdb"
    src.write_text(B.build_helix("GCAUC", partner="none", hydrogens=True, chirality="L"))
    pdb, atoms, _residues, _links = H.load_structure(str(src), str(src))
    m = app.Modeller(pdb.topology, pdb.positions)
    H.add_solvent(m, app.ForceField(H.AMOEBA_FORCEFIELD), dict(model="tip3p", padding=4.3 * unit.nanometer,
                                                                  boxShape="cube"), None)
    H.apply_names(m.topology, atoms)
    nres = m.topology.getNumResidues()
    assert nres > 10000
    xyz = [tuple(10 * c for c in p) for p in m.positions.value_in_unit(unit.nanometer)]
    out = tmp_path / "system.pdb"
    H.write_pdb(str(out), m.topology, xyz, None, keep_ids=True)
    text = out.read_text()
    assert "REMARK   1 MDATK: residues numbered again" in text
    u = mda.Universe(str(out))
    assert len(u.residues) == nres and len(u.atoms) == m.topology.getNumAtoms()
    assert [(r.resname, int(r.resid), r.segid) for r in u.residues[:5]] == [
        (n, k + 1, "A") for k, n in enumerate(("0G", "0C", "0A", "0U", "0C"))]
    s = pdbtools.read_pdb(str(out))
    assert sum(1 for r in s.residues() if r.name.strip() == "HOH") == nres - 5
