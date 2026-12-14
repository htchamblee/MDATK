"""Mirror check of an Amber system: the solute and its mirror image, term by term (sander single points).

Two forms:

  python3 mirror_check_amber.py TOP CRD MIRROR_TOP MIRROR_CRD [REPORT]
      a build and the build of its mirror image (MDATK's arms: the structure mirrored first, then built with the same
      settings, so the mirror image has its own residue names and atom types).  With mirrored parameters and MDATK's
      junction convention the two must agree term by term.

  python3 mirror_check_amber.py TOP CRD [REPORT] [--expect-different]
      one topology, its coordinates and their mirror image (x -> -x) in that same topology (the paper's systems, whose
      L-thymidine has D-DNA types): the terms that depend on the hand differ, as the paper's Tables S3 / S4 report.
      --expect-different (the contrast): exit status 0 when the terms differ, 1 when they agree.

Water and ions are stripped (cpptraj), the solute is evaluated in vacuum without a cutoff (sander: ntb=0, igb=0,
cut=999), and BOND, ANGLE, DIHED, VDWAALS, EEL, 1-4 VDW and 1-4 EEL are compared.  Pass: every term within TOL
kcal/mol (default 0.01: a structure written to three decimals).  Needs AmberTools (cpptraj, sander) on PATH.  Exit
status 0: the terms agree; 1: they differ; 2: wrong arguments or a program failed.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile

STRIP = ":WAT,HOH,Na+,Cl-,K+,MG,NA,CL,SOD,CLA"
TERMS = ("BOND", "ANGLE", "DIHED", "VDWAALS", "EEL", "1-4 VDW", "1-4 EEL")
MDIN = """single point in vacuum
 &cntrl
  imin=1, maxcyc=1, ncyc=1, ntb=0, igb=0, cut=999.0, ntpr=1, ntxo=1,
 /
"""
TOL = float(os.environ.get("MIRROR_TOL", "0.01"))


def run(cmd, cwd, stdin=None):
    p = subprocess.run(cmd, cwd=cwd, input=stdin, capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(f"ERROR: {' '.join(cmd)} failed:\n{p.stdout[-2000:]}\n{p.stderr[-2000:]}")
    return p.stdout


def dry(top, crd, tag, work):
    """The solute alone: dry topology and restart (no box)."""
    run(["cpptraj"], work, f"parm {os.path.abspath(top)}\ntrajin {os.path.abspath(crd)}\n"
                           f"strip {STRIP} parmout {tag}.parm7\ntrajout {tag}.rst7 restart nobox\nrun\n")
    return os.path.join(work, f"{tag}.parm7"), os.path.join(work, f"{tag}.rst7")


def mirrored_restart(src, dst):
    """x -> -x in an Amber restart (6F12.7 per line; coordinates only: a restart written without velocities)."""
    with open(src) as fh:
        lines = fh.read().splitlines()
    natom = int(lines[1].split()[0])
    values = []
    for line in lines[2:]:
        values += [float(line[k:k + 12]) for k in range(0, len(line.rstrip()), 12)]
    coords = values[:3 * natom]
    if len(coords) != 3 * natom:
        raise SystemExit(f"ERROR: {src}: {len(coords) // 3} coordinates for {natom} atoms")
    for k in range(0, len(coords), 3):
        coords[k] = -coords[k]
    out = [lines[0], lines[1]]
    for k in range(0, len(coords), 6):
        out.append("".join(f"{v:12.7f}" for v in coords[k:k + 6]))
    with open(dst, "w") as fh:
        fh.write("\n".join(out) + "\n")
    return dst


def energies(top, crd, tag, work):
    with open(os.path.join(work, "sp.in"), "w") as fh:
        fh.write(MDIN)
    out = os.path.join(work, f"{tag}.mdout")
    run(["sander", "-O", "-i", "sp.in", "-o", out, "-p", top, "-c", crd, "-r", f"{tag}.min.rst7"], work)
    text = open(out).read()
    block = text[text.index("NSTEP       ENERGY"):]
    found = {}
    for name, value in re.findall(r"(1-4 VDW|1-4 EEL|[A-Z]+)\s*=\s*(-?\d+\.\d+)", block[:2000]):
        found.setdefault(name, float(value))
    missing = [t for t in TERMS if t not in found]
    if missing:
        raise SystemExit(f"ERROR: {out}: no {', '.join(missing)}")
    natom = int(re.search(r"NATOM\s*=\s*(\d+)", text).group(1))
    return {t: found[t] for t in TERMS}, natom


def main(argv):
    expect_different = "--expect-different" in argv
    argv = [a for a in argv if a != "--expect-different"]
    if len(argv) not in (2, 3, 4, 5) or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 2
    pair = len(argv) >= 4 and not argv[2].endswith((".txt", ".log"))
    report = argv[4] if pair and len(argv) == 5 else argv[2] if not pair and len(argv) == 3 else "mirror_check.txt"
    for program in ("cpptraj", "sander"):
        if shutil.which(program) is None:
            print(f"ERROR: {program} not found (load AmberTools)", file=sys.stderr)
            return 2
    work = tempfile.mkdtemp(prefix="mirror_check_", dir=os.getcwd())
    top, crd = dry(argv[0], argv[1], "structure", work)
    if pair:
        mtop, mcrd = dry(argv[2], argv[3], "mirror", work)
        how = f"the build of the mirror image ({argv[2]})"
    else:
        mtop, mcrd = top, mirrored_restart(crd, os.path.join(work, "mirror.rst7"))
        how = "the mirror image (x -> -x) in the same topology"
    e1, n1 = energies(top, crd, "structure", work)
    e2, n2 = energies(mtop, mcrd, "mirror", work)
    lines = [f"structure: {argv[0]} ({n1} solute atoms)", f"against:   {how} ({n2} solute atoms)",
             "vacuum, no cutoff (sander ntb=0, igb=0, cut=999); kcal/mol", "",
             f"{'term':10s} {'structure':>14s} {'mirror':>14s} {'difference':>12s}"]
    worst = 0.0
    bad = []
    if n1 != n2:
        bad.append(f"atom count {n1} / {n2}")
    for t in TERMS:
        d = e2[t] - e1[t]
        worst = max(worst, abs(d))
        if abs(d) > TOL:
            bad.append(t)
        lines.append(f"{t:10s} {e1[t]:14.4f} {e2[t]:14.4f} {d:+12.4f}")
    total1, total2 = sum(e1.values()), sum(e2.values())
    lines.append(f"{'total':10s} {total1:14.4f} {total2:14.4f} {total2 - total1:+12.4f}")
    lines.append("")
    lines.append(f"PASSED: every term within {TOL:g} kcal/mol (largest difference {worst:.4f})" if not bad else
                 f"DIFFERENT: {', '.join(bad)} differ by more than {TOL:g} kcal/mol (largest {worst:.4f})")
    if expect_different:
        lines.append("expected: the terms differ (a topology whose L residues have D types)" if bad else
                     "UNEXPECTED: the terms agree, but this topology was expected to depend on the hand")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(report, "w") as fh:
        fh.write(text)
    shutil.rmtree(work, ignore_errors=True)
    return (0 if bad else 1) if expect_different else (1 if bad else 0)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
