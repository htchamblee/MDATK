"""mdatk mirror-compare: L runs mapped onto D by the sign rules (torsions negated, P + 180) agree with D within the
replica scatter when they are the exact mirror images; an 'L' run that holds D coordinates fails, with the hand
warning; one folder is one replica (segments joined); torsions are linked only through bonded O3'-P, so two strands
numbered on are not joined; the command writes the report and the table and records the run in the step log."""

import io
import os
import warnings

import numpy as np
import pytest

mda = pytest.importorskip("MDAnalysis")

from mdatk import builder as B  # noqa: E402
from mdatk import mirrorcompare as MC  # noqa: E402
from mdatk.cli import main  # noqa: E402

warnings.filterwarnings("ignore", module="MDAnalysis")


def universe(text):
    return mda.Universe(mda.lib.util.NamedStream(io.StringIO(text), "x.pdb"))


def run_folder(folder, text, frames, segments=2):
    os.makedirs(folder)
    pdb = os.path.join(folder, "t_02_system_x.pdb")
    with open(pdb, "w") as fh:
        fh.write(text)
    u = mda.Universe(pdb)
    out = []
    size = -(-len(frames) // segments)
    for k in range(segments):
        dcd = os.path.join(folder, f"t_02_prod_x_{k}.dcd")
        with mda.Writer(dcd, u.atoms.n_atoms) as w:
            for f in frames[k * size:(k + 1) * size]:
                u.atoms.positions = f
                w.write(u.atoms)
        out.append(dcd)
    return out


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("mirror")
    d_pdb = B.build_helix("GGUAGCUACC", partner="GGUAGUUACC", hydrogens=True, chirality="D")
    l_pdb = B.build_helix("GGUAGCUACC", partner="GGUAGUUACC", hydrogens=True, chirality="L")
    x0 = universe(d_pdb).atoms.positions.copy()
    assert np.allclose(universe(l_pdb).atoms.positions, x0 * [-1, 1, 1], atol=2e-3)
    rng = np.random.default_rng(1)
    d, l_, wrong = [], [], []
    for rep in range(2):
        frames = [x0 + rng.normal(0.0, 0.15, x0.shape) for _ in range(12)]
        d += run_folder(str(tmp / f"D{rep}"), d_pdb, frames)
        l_ += run_folder(str(tmp / f"L{rep}"), l_pdb, [f * [-1, 1, 1] for f in frames])
        wrong += run_folder(str(tmp / f"X{rep}"), l_pdb, frames)
    return {"d": d, "l": l_, "wrong": wrong, "tmp": tmp}


def test_exact_mirror_images_pass(runs, capsys):
    report, table = runs["tmp"] / "ok.txt", runs["tmp"] / "ok.csv"
    assert main(["mirror-compare", "-d", "\n".join(runs["d"]), "-l", ",".join(runs["l"]),
                 "-o", str(report), "--table", str(table)]) == 0
    text = report.read_text()
    assert "PASSED" in text and "(2 segments): 20 nucleotides, 12 frames" in text and "WARNING" not in text
    assert text.count("\nD ") + text.startswith("D ") == 2 and text.count("\nL ") == 2
    rows = table.read_text().splitlines()
    assert rows[0] == "torsion,jsd_d_l,replicas_d,replicas_l,mean_d,mean_l_mapped,within" and len(rows) == 9
    assert all(float(r.split(",")[1]) == 0.0 for r in rows[1:])
    assert "PASSED" in capsys.readouterr().out


def test_an_unmirrored_l_run_fails(runs, capsys):
    assert main(["mirror-compare", "-d", "\n".join(runs["d"]), "-l", "\n".join(runs["wrong"])]) == 1
    out = capsys.readouterr()
    assert "FAILED: beyond the replica scatter" in out.out and "not L by the C4' centre" in out.out
    assert "residues of the other hand" in out.err


def test_replicas_by_folder_and_by_flag(runs):
    by_flag = MC.replicas([runs["d"][0], runs["d"][1], ",".join(runs["d"][2:])])
    assert [len(g) for g in by_flag] == [1, 1, 2]
    assert [len(g) for g in MC.replicas(["\n".join(runs["d"])])] == [2, 2]
    assert MC.replicas([str(runs["tmp"] / "D*" / "*.dcd")]) == MC.replicas(["\n".join(runs["d"])])


def test_strands_numbered_on_are_not_joined(runs):
    text = B.build_helix("GGCGC", partner="auto", hydrogens=True)
    plain = "\n".join(ln[:21] + " " + ln[22:] if ln.startswith(("ATOM", "HETATM")) else ln
                      for ln in text.splitlines())  # no chain ids, numbers 1-5 and 1-5
    u = universe(plain)
    nts = MC.nucleotides(u)
    tors, hands = MC.residue_torsions(nts, u.atoms.positions[None, :, :])
    assert hands == [1] * 10
    assert int(np.isnan(tors["alpha"][0]).sum()) == 2 and int(np.isnan(tors["epsilon"][0]).sum()) == 2


def test_the_sign_rule():
    rng = np.random.default_rng(3)
    nu = [rng.uniform(-40, 40, 5) for _ in range(5)]
    tors = {t: rng.uniform(-180, 180, (5, 1)) for t in MC.TORSIONS}
    tors["nu"] = [nu]
    d = MC.mapped(tors, "D")
    mirror = {t: -v for t, v in tors.items() if t != "nu"}
    mirror["nu"] = [[-x for x in nu]]
    l_ = MC.mapped(mirror, "L")
    for t in MC.TORSIONS:
        assert np.allclose(d[t], l_[t])
    raw_l = MC.mapped(mirror, "D")  # without the rule: P comes out 180 degrees away
    assert np.allclose((raw_l["P"] - d["P"]) % 360.0, 180.0)


def test_errors(runs, tmp_path):
    lone = tmp_path / "lone.dcd"
    lone.write_text("")
    assert main(["mirror-compare", "-d", str(lone), "-l", runs["l"][0]]) == 2
    assert main(["mirror-compare", "-d", runs["d"][0], "-l", runs["l"][0], "--step", "0"]) == 2
