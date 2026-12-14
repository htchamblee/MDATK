"""D against L: the same duplex simulated as D and as L with AMOEBA (validation step 2).

The L runs are mapped onto D by the sign rules of Bao, Xu & Huang (J. Chem. Theory Comput. 2026, SI "Proof of the
sign rule"): every torsion negated (phi' = -phi), so the pseudorotation phase computed from the negated ring
torsions is P + 180 degrees.  Mapped, an L ensemble must be the D ensemble: AMOEBA's D templates are
mirror-symmetric (the OpenMM step checks them, step 1 checks the solvated system), water and ions have no hand.
So every difference between D and mapped L must be within the scatter between replicas of one hand; anything
larger points to the pipeline (names, hydrogens, templates, the engine), not to the force field.

Per nucleotide: alpha, beta, gamma, delta, epsilon, zeta, chi and P (Altona & Sundaralingam), from every frame of
every production trajectory.  Per torsion, pooled over the nucleotides: the Jensen-Shannon divergence (base 2, 0 to
1, 10-degree bins) between D and mapped L, against the largest divergence between two replicas of the same hand;
the circular means; the C3'-endo / C2'-endo fractions (P in 0 +/- 90 / 180 +/- 90 degrees, after mapping).

Usage: python3 mirror_compare.py D_TRAJECTORIES L_TRAJECTORIES [REPORT] [TABLE]
Each trajectory list: one path per line (as $MDATK_IN_<NAME> holds them) or separated by commas.  One folder is
one replica (one OpenMM step): its files are joined in the order given (the segments of a production run), and
its topology is the *_system_*.pdb there.  Needs MDAnalysis and numpy.  Exit status 0: every torsion within the
replica scatter; 1: one or more beyond it; 2: wrong arguments.  A hand with fewer than two replicas has no
scatter to compare with and passes on the divergence alone being reported (the report says so).
"""

import csv
import glob
import math
import os
import sys

import numpy as np

TORSIONS = ("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "chi", "P")
BINS = np.linspace(0.0, 360.0, 37)


def paths(text):
    return [p.strip() for p in text.replace(",", "\n").splitlines() if p.strip()]


def replicas(text):
    """The trajectories grouped by folder, in the order given: [[segment, ...], ...]."""
    groups = {}
    for p in paths(text):
        groups.setdefault(os.path.dirname(os.path.abspath(p)), []).append(p)
    return list(groups.values())


def system_pdb(trajectory):
    folder = os.path.dirname(os.path.abspath(trajectory))
    found = sorted(glob.glob(os.path.join(folder, "*_system_*.pdb")))
    if len(found) != 1:
        raise SystemExit(f"ERROR: {folder}: expected one *_system_*.pdb next to {os.path.basename(trajectory)}, "
                         f"found {len(found)}")
    return found[0]


def dihedral(p0, p1, p2, p3):
    """Dihedral angles (degrees, -180..180) of four (frames, 3) arrays."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - np.sum(b0 * b1n, axis=-1, keepdims=True) * b1n
    w = b2 - np.sum(b2 * b1n, axis=-1, keepdims=True) * b1n
    x = np.sum(v * w, axis=-1)
    y = np.sum(np.cross(b1n, v) * w, axis=-1)
    return np.degrees(np.arctan2(y, x))


def nucleotides(universe):
    """[(chain, resid, {atom name: index})] of the residues with a sugar, in chain order."""
    out = []
    for res in universe.residues:
        names = {a.name: a.index for a in res.atoms}
        if all(n in names for n in ("C1'", "C2'", "C3'", "C4'", "O4'")):
            chain = res.atoms[0].chainID if hasattr(res.atoms[0], "chainID") else res.segid
            out.append((chain, int(res.resid), names))
    return out


def residue_torsions(nts, xyz):
    """{torsion: (frames, residues) array (degrees), NaN where undefined}, and each residue's hand (+1 D, -1 L)
    from the sign of the C4' centre (the volume of O4', C3', C5' about C4')."""
    n = len(nts)
    out = {t: np.full((xyz.shape[0], n), np.nan) for t in TORSIONS}
    hands, rings = [], []
    for k, (chain, resid, a) in enumerate(nts):
        prev = nts[k - 1] if k > 0 and nts[k - 1][0] == chain and nts[k - 1][1] == resid - 1 else None
        nxt = nts[k + 1] if k + 1 < n and nts[k + 1][0] == chain and nts[k + 1][1] == resid + 1 else None
        pos = lambda name, r=a: xyz[:, r[name]]  # noqa: E731
        c4 = pos("C4'")
        vol = np.sum(np.cross(pos("O4'")[0] - c4[0], pos("C3'")[0] - c4[0]) * (pos("C5'")[0] - c4[0])) \
            if "C5'" in a else 0.0
        hands.append(1 if vol < 0 else -1)
        if prev and "P" in a and "O3'" in prev[2]:
            out["alpha"][:, k] = dihedral(xyz[:, prev[2]["O3'"]], pos("P"), pos("O5'"), pos("C5'"))
        if "P" in a:
            out["beta"][:, k] = dihedral(pos("P"), pos("O5'"), pos("C5'"), pos("C4'"))
        if "O5'" in a:
            out["gamma"][:, k] = dihedral(pos("O5'"), pos("C5'"), pos("C4'"), pos("C3'"))
        out["delta"][:, k] = dihedral(pos("C5'"), pos("C4'"), pos("C3'"), pos("O3'"))
        if nxt and "P" in nxt[2] and "O5'" in nxt[2]:
            out["epsilon"][:, k] = dihedral(pos("C4'"), pos("C3'"), pos("O3'"), xyz[:, nxt[2]["P"]])
            out["zeta"][:, k] = dihedral(pos("C3'"), pos("O3'"), xyz[:, nxt[2]["P"]], xyz[:, nxt[2]["O5'"]])
        base = ("N9", "C4") if "N9" in a else ("N1", "C2")
        if all(x in a for x in base):
            out["chi"][:, k] = dihedral(pos("O4'"), pos("C1'"), pos(base[0]), pos(base[1]))
        rings.append([dihedral(pos("C4'"), pos("O4'"), pos("C1'"), pos("C2'")),
                      dihedral(pos("O4'"), pos("C1'"), pos("C2'"), pos("C3'")),
                      dihedral(pos("C1'"), pos("C2'"), pos("C3'"), pos("C4'")),
                      dihedral(pos("C2'"), pos("C3'"), pos("C4'"), pos("O4'")),
                      dihedral(pos("C3'"), pos("C4'"), pos("O4'"), pos("C1'"))])
    out["nu"] = rings  # nu0..nu4 of each residue, for P after mapping
    return out, hands


def mapped(torsions, hand):
    """The torsions of one run as D values: negated for an L run (phi' = -phi); P from the (mapped) ring torsions
    (Altona & Sundaralingam), so an L residue's P comes out as P + 180."""
    sign = 1.0 if hand == "D" else -1.0
    out = {t: (sign * torsions[t]) % 360.0 for t in TORSIONS if t != "P"}
    p = np.full_like(torsions["chi"], np.nan)
    for k, nu in enumerate(torsions["nu"]):
        v0, v1, v2, v3, v4 = (sign * x for x in nu)
        p[:, k] = np.degrees(np.arctan2((v4 + v1) - (v3 + v0), 2.0 * v2 * (math.sin(math.radians(36.0))
                                                                         + math.sin(math.radians(72.0)))))
    out["P"] = p % 360.0
    return out


def histogram(values):
    v = values[np.isfinite(values)]
    h, _ = np.histogram(v, bins=BINS)
    return h / max(1, h.sum())


def jsd(p, q):
    m = 0.5 * (p + q)

    def kl(a, b):
        keep = a > 0
        return float(np.sum(a[keep] * np.log2(a[keep] / b[keep])))

    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def circular_mean(values):
    v = np.radians(values[np.isfinite(values)])
    return math.degrees(math.atan2(np.sin(v).mean(), np.cos(v).mean())) % 360.0 if v.size else float("nan")


def load(segments, hand):
    import MDAnalysis as mda

    u = mda.Universe(system_pdb(segments[0]), segments if len(segments) > 1 else segments[0])
    nts = nucleotides(u)
    idx = sorted({i for _c, _r, a in nts for i in a.values()})
    where = {i: j for j, i in enumerate(idx)}
    nts = [(c, r, {n: where[i] for n, i in a.items()}) for c, r, a in nts]
    xyz = np.array([u.atoms[idx].positions.copy() for _ts in u.trajectory])
    raw, hands = residue_torsions(nts, xyz)
    expect = 1 if hand == "D" else -1
    wrong = [f"{c}:{r}" for (c, r, _a), h in zip(nts, hands) if h != expect]
    return mapped(raw, hand), len(nts), xyz.shape[0], wrong


def main(argv):
    if len(argv) < 2 or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 2
    report = argv[2] if len(argv) > 2 and argv[2] else "mirror_compare.txt"
    table = argv[3] if len(argv) > 3 and argv[3] else "mirror_compare.csv"
    runs = {"D": [], "L": []}
    lines = []

    def say(text):
        print(text)
        lines.append(text)

    for hand, text in (("D", argv[0]), ("L", argv[1])):
        for group in replicas(text):
            tors, nres, nframes, wrong = load(group, hand)
            runs[hand].append(tors)
            name = group[0] if len(group) == 1 else f"{os.path.dirname(group[0]) or '.'} ({len(group)} segments)"
            say(f"{hand} {name}: {nres} nucleotides, {nframes} frames"
                + (f"; WARNING: not {hand} by the C4' centre: {', '.join(wrong)}" if wrong else ""))
    if not runs["D"] or not runs["L"]:
        print("ERROR: give D and L trajectories", file=sys.stderr)
        return 2
    rows, beyond = [], []
    say("")
    say(f"{'torsion':8s} {'JSD D/L':>8s} {'repl. D':>8s} {'repl. L':>8s} {'mean D':>8s} {'mean L→D':>9s}  verdict")
    for t in TORSIONS:
        hists = {h: [histogram(r[t]) for r in runs[h]] for h in runs}
        pooled = {h: histogram(np.concatenate([r[t].ravel() for r in runs[h]])) for h in runs}
        within = {h: max((jsd(a, b) for i, a in enumerate(hists[h]) for b in hists[h][i + 1:]), default=float("nan"))
                  for h in runs}
        cross = jsd(pooled["D"], pooled["L"])
        limit = np.nanmax([within["D"], within["L"]]) if any(np.isfinite(list(within.values()))) else float("nan")
        ok = not np.isfinite(limit) or cross <= limit
        means = {h: circular_mean(np.concatenate([r[t].ravel() for r in runs[h]])) for h in runs}
        verdict = "within replica scatter" if ok else "BEYOND replica scatter"
        if not ok:
            beyond.append(t)
        say(f"{t:8s} {cross:8.4f} {within['D']:8.4f} {within['L']:8.4f} {means['D']:8.1f} {means['L']:9.1f}  {verdict}")
        rows.append(dict(torsion=t, jsd_d_l=round(cross, 5), replicas_d=round(within["D"], 5),
                         replicas_l=round(within["L"], 5), mean_d=round(means["D"], 2),
                         mean_l_mapped=round(means["L"], 2), within=ok))
    for h in runs:
        p = np.concatenate([r["P"].ravel() for r in runs[h]])
        p = p[np.isfinite(p)]
        c3 = float(np.mean((p < 90) | (p >= 270))) if p.size else float("nan")
        say(f"pucker {h}{' (mapped)' if h == 'L' else ''}: C3'-endo {100 * c3:.1f} %, C2'-endo {100 * (1 - c3):.1f} %")
    if any(len(runs[h]) < 2 for h in runs):
        say("note: fewer than two replicas of a hand: no replica scatter to compare with")
    say("")
    say("PASSED: D and mapped L agree within the scatter between replicas" if not beyond else
        "FAILED: beyond the replica scatter: " + ", ".join(beyond))
    with open(report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 1 if beyond else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
