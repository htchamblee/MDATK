# DL7: MDATK's D/L-DNA junctions against NMR data

`dl7_validation.mdatk.toml` tests MDATK's mirrored L-DNA parameters and its D/L junction convention on DL7,
d(GCG-(L)TGCG)·d(CGCACGC): a 7-bp B-DNA duplex with one L-thymidine, t4, whose solution structure is known (Blommers,
Tondelli & Garbesi, *Biochemistry* 1994, 33, 7886). Bao, Xu & Huang (*J. Chem. Theory Comput.* 2026,
[10.1021/acs.jctc.6c01864](https://doi.org/10.1021/acs.jctc.6c01864)) simulated it with unflipped force fields; their
deposited systems are the baseline. The reasoning, the torsions that differ and the outcomes to expect are in
[docs/VALIDATION_DL7.md](../../docs/VALIDATION_DL7.md).

| Arm | Parameters | Built from |
| --- | --- | --- |
| A | OL21, MDATK's mirrored L-DNA (t4 as LDT, LS / LT twin types, junction convention) | the paper's minimised duplex, by MDATK's Amber build |
| B | OL24, the same | the same |
| C21 | OL21 unflipped (t4 with D-DNA types) | the paper's own topology and coordinates |
| C24 | OL24 unflipped | the same |

Each arm runs three replicas of the paper's protocol (298 K, 12 Å cutoff, terminal base pairs held at 5 kcal/mol/Å²,
heating at 1 fs, 10 ns NPT, 1 µs of production at 2 fs with a frame every 40 ps). That is 12 µs in all, of an
8,300-atom system.

## Before the MD: mirror checks

The plan's first steps need no MD:

- **A and B.** The duplex is mirrored (*PDB hygiene*, *Mirror image*: 13 L residues, t4 now D) and built with the same
  settings. sander single points of the two solutes, without water or ions, must agree term by term to 0.01 kcal/mol.
- **C21 and C24.** The paper's systems against their own coordinates mirrored in the same topology. Their
  dihedral term is expected to differ.

Checked in development (AmberTools 24, with MDATK's generated scripts):

| Arm | BOND | ANGLE | DIHED | VDW | EEL | 1-4 VDW | 1-4 EEL |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A (OL21) | −0.0001 | −0.0064 | +0.0010 | +0.0006 | +0.0007 | +0.0003 | −0.0017 |
| B (OL24) | 0.0000 | −0.0059 | +0.0012 | +0.0007 | +0.0007 | +0.0002 | −0.0016 |
| C21 | 0 | 0 | **+6.06** | 0 | 0 | 0 | 0 |
| C24 | 0 | 0 | **+53.43** | 0 | 0 | 0 | 0 |

Differences are in kcal/mol, mirror minus structure. The remaining ~0.006 in A and B comes from tleap rebuilding the
hydrogens on heavy atoms written to three decimals.

## The NMR data

`dl7_noe_bounds.csv` holds the 23 NOE pairs of DL7 with their bounds (Å), as Bao, Xu & Huang plot them in SI Figures
S12 and S13. `extract_noe_bounds.py` reads them off the figures' vector drawing:

- each DL7 panel's axis is calibrated on its own tick lines;
- each grey bar is matched to the pair label under it (all at the same offset);
- the bounds are rounded to 0.01 Å.

The three DL7 panels (CHARMM36, OL21, OL24), drawn at two scales, give identical bounds, or nothing is written. The
same script reads the NMR χ ranges from Figure S14's dashed lines: t4 150.0–183.0°, G3 / G5 238.0–244.0°. The
experimental C2′-endo fractions are from Table S5: t4 100 %, C12 78 %.

These are the 1994 bounds as the 2026 paper plots them. The 1994 restraint table itself has not been consulted.

- **Proton names** are Amber's: H2′ / H2″, the thymine methyl as H71, H72 and H73.
- **t4's H2′ and H2″** carry the D names on the mirrored atoms, as both MDATK and the paper's set-up name them.
- **The methyl** counts with the r⁻⁶ mean of its three protons in each frame (`--group sum` for the sum).

On the paper's starting structures the analysis gives 56.5 % of the pairs within bounds and 0.65 / 0.67 Å RMS
outside (OL21 / OL24). The violations are all below the lower bounds, as the paper notes for its MD. The starting
structures also give t4 χ of 143° / 140° (NMR 150–183°) and a t4 N3–A11 N1 distance of 2.93 Å.

## Running it

1. **Data.** `python3 validation/dl7/fetch_dl7.py` downloads the paper's Zenodo archive (record 22349124), checks its
   sha256 and the six DL7 files', and writes them to `validation/dl7/data/` (ignored by git).
2. **Environment.** Open `dl7_validation.mdatk.toml` in MDATK and set each step's *Environment*: AmberTools for the
   builds, the restraints and the mirror checks (tleap, cpptraj, sander); Amber's pmemd.cuda for the MD steps;
   Python with MDAnalysis for the analysis. Set the MD steps' cluster profile.
3. **Order.** Run the mirror checks first: they take seconds, and a failure of A or B stops the plan before any MD.
4. **Analysis.** After the production runs, the last step writes `dl7_analysis.txt` (every arm: the NOE satisfied
   fraction and RMS, per pair r_eff and 5–95 % range, t4 and G3 / G5 χ against the NMR ranges, the t4 and C12
   puckers, t4 N3–A11 N1) and `dl7_noe.csv`. For comparison with the paper's 1 µs it reads every frame; `--start`
   and `--step` in its arguments leave out the beginning or thin the frames.

`make_plan.py` writes the project again (`--check` plans it without writing). The 23 bounds and the NMR ranges are
the only inputs taken from the paper's figures.
