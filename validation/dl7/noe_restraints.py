"""DL7's observed NOEs (Blommers et al. 1994, Table 4) as Amber DISANG distance restraints, upper bounds only.

For the restrained arm of the follow-up plan (make_followup_plan.py): does an ensemble held to the NOE upper bounds
take the junction state the 31P shifts describe, and does it meet the data the restraints leave out (the non-NOEs,
the 200 ms intensities, the sugars and chi of Table 3)?

- Upper bounds only.  The lower bounds are Blommers et al.'s NOEFIT distances -10 %, and every arm and model misses
  most of them by less than an Å for reasons the structures may not own (dl7_analysis.py, *Intensities*); a flat-
  bottomed well from 0 to the upper bound, harmonic (``--rk``, kcal/mol/Å^2) to upper + ``--linear`` Å and linear
  beyond.  The non-NOEs are not restrained: they are the test.
- A side naming several protons (the t4 methyl) is an r^-6 group (Amber's igr / ir6=1).
- Instantaneous, not time-averaged: time-averaged restraints (DISAVE) are documented for sander, the runs use
  pmemd.cuda; so a soft force constant (default 5) keeps the bias mild, every frame held to loose bounds (NOEFIT
  +25 %).
- Atoms by residue number and name in the topology (Amber names; tleap numbers DL7's residues 1-14).  The terminal
  base-pair restraints of the run (``--merge``, the Amber restraint step's DISANG file) are kept in the same file,
  because the MD step reads one.

Usage: python3 noe_restraints.py TOPOLOGY.parm7 NOE_TABLE.csv OUTPUT.dist [--merge OTHER.dist] [--rk K]
       [--linear D]
"""

import argparse
import csv
import sys

SECTIONS = ("ATOM_NAME", "RESIDUE_LABEL", "RESIDUE_POINTER")


def read_parm7(path):
    """Atom names, residue labels and 1-based residue pointers of an Amber parm7 file."""
    data, current, width = {}, None, 4
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                name = line[5:].strip()
                current = name if name in SECTIONS else None
                if current:
                    data[current] = []
                continue
            if line.startswith("%FORMAT"):
                fmt = line[line.index("(") + 1:line.index(")")]
                pos = next(i for i, c in enumerate(fmt) if c.isalpha())
                width = int(fmt[pos + 1:].split(".")[0])
                continue
            if current is None or line.startswith("%"):
                continue
            text = line.rstrip("\n")
            if current == "RESIDUE_POINTER":
                data[current] += [int(v) for v in text.split()]
            else:
                data[current] += [text[i:i + width].strip() for i in range(0, len(text), width)]
    return data["ATOM_NAME"], data["RESIDUE_LABEL"], data["RESIDUE_POINTER"]


def atom_index(names, labels, pointers, res, atom):
    start = pointers[res - 1] - 1
    end = pointers[res] - 1 if res < len(pointers) else len(names)
    hits = [i + 1 for i in range(start, end) if names[i] == atom]
    if len(hits) != 1:
        raise SystemExit(f"ERROR: residue {res} ({labels[res - 1]}) has {len(hits)} atoms named {atom}")
    return hits[0]


def restraints(rows, names, labels, pointers, rk, linear):
    """One &rst block per observed NOE: a flat bottom from 0 to the upper bound."""
    out = []
    for r in rows:
        sides = [[atom_index(names, labels, pointers, int(r[f"res{k}"]), a) for a in r[f"atoms{k}"].split()]
                 for k in ("1", "2")]
        upper = float(r["upper"])
        iat, groups = [], []
        for k, side in enumerate(sides, 1):
            if len(side) == 1:
                iat.append(str(side[0]))
            else:
                iat.append(str(-k))
                groups.append(f"igr{k}=" + ",".join(map(str, side)) + ",")
        out.append(f"# {r['pair']} (Table 4 row {r['row']}): upper bound {upper:.2f} A")
        out.append("&rst")
        out.append(f" iat={','.join(iat)},")
        out += [f" {g}" for g in groups]
        if groups:
            out.append(" ir6=1,")
        out.append(f" r1=0.0, r2=0.0, r3={upper:.2f}, r4={upper + linear:.2f}, rk2=0.0, rk3={rk:.1f},")
        out.append("&end")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("topology")
    ap.add_argument("noe", help="Table 4 (dl7_noe_bounds.csv)")
    ap.add_argument("output")
    ap.add_argument("--merge", help="a DISANG file to keep in the output (the terminal base-pair restraints)")
    ap.add_argument("--rk", type=float, default=5.0, help="kcal/mol/A^2 beyond the upper bound (default 5)")
    ap.add_argument("--linear", type=float, default=0.5,
                    help="Å beyond the upper bound where the penalty turns linear (default 0.5)")
    args = ap.parse_args(argv)
    names, labels, pointers = read_parm7(args.topology)
    with open(args.noe, newline="") as fh:
        rows = [r for r in csv.DictReader(line for line in fh if not line.startswith("#"))
                if r["kind"] == "noe" and r["upper"] and "left out" not in (r.get("note") or "")]
    lines = [f"# DL7: {len(rows)} observed NOEs of Blommers et al. 1994 (Table 4), upper bounds only "
             f"(rk3 {args.rk:g} kcal/mol/A^2; linear from upper + {args.linear:g} A); written by noe_restraints.py"]
    lines += restraints(rows, names, labels, pointers, args.rk, args.linear)
    if args.merge:
        with open(args.merge) as fh:
            lines += ["# kept from " + args.merge] + fh.read().rstrip("\n").splitlines()
    with open(args.output, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {len(rows)} NOE restraints" + (f" and {args.merge}" if args.merge else "") + f" to {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
