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

The C arms have one extra stage before the 10 ns NPT: *settle*, 200 ps of NPT as 40 pmemd runs of 5 ps. The
paper's systems start at 0.74 g/cc, and pmemd.cuda stops when the box shrinks too far within one run ("Periodic box
dimensions have changed too much"); in one 10 ns run that happened 14 ps in. Each short run starts with a new
grid for its box. See docs/VALIDATION_DL7.md, *Protocol*.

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

The whole plan has also run end to end here with tiny stages (one replica per arm, sander standing in for pmemd,
2 ps of production in two segments). Builds, mirror checks, restraints, every MD stage, the separate production
scripts and the analysis step all finished. The analysis read all four arms: t4 is the only L residue in each, and
H2′ / H2″ were swapped by position only in the paper's topologies.

## The NMR data

Both tables are transcribed from Blommers, Tondelli & Garbesi (*Biochemistry* 1994, 33, 7886):

- **`dl7_noe_bounds.csv`: Table 4 (p. 7892), row by row.**
  - 23 observed NOEs. Bounds are the NOEFIT relaxation-matrix distance −10 % / +25 %. Exchangeable protons have an
    upper bound of 4 Å.
  - 45 non-NOEs: pairs with no cross peak at up to 500 ms of mixing, lower bound 4 Å, no upper bound. Two are
    printed twice (T4H2′–G5H5′, T4H2″–G5H5″) and count once. Two contradict observed NOEs of the same table
    (G3H1′–T4H2′ and –T4H2″ are listed as both) and are left out. That leaves 41.
- **`dl7_residues_nmr.csv`: Table 3 (p. 7891).** For every residue: the coupling sums, the S-type (C2′-endo)
  fraction x(S) and the glycosidic torsion χ.

The two tables differ in places from what Bao, Xu & Huang show. `check_figures.py` reads their SI figures' vector
drawing (each panel calibrated on its own tick lines; the three DL7 panels agree) and compares:

- **The observed pairs:** the 23 plotted pairs are Table 4's observed NOEs. 22 bounds are the table's.
- **G3H3′–t4CH3:** plotted 4.68–6.30 Å, printed 4.68–**6.50**. 6.50 = 4.68 / 0.9 × 1.25, the table's own rule.
- **χ:** Figure S14 draws one range, 238–244°, for G3 and G5; Table 3 gives G5 240–245°.
- **Puckers:** Table S5 gives t4 100 % C2′-endo; Table 3 gives 0.85–1.00.
- **Not used in 2026:** the non-NOEs.

**Proton names.** Atom names are Amber's: H2′ / H2″, and the thymine methyl as H71, H72 and H73. The methyl counts
with the r⁻⁶ mean of its three protons in each frame (`--group sum` for the sum; Blommers et al. do not say).

**H2′ and H2″ of t4.** The analysis names them by position in every arm: H2″ is the C2′ hydrogen cis to O3′, as in
D-DNA. This is the NMR's convention:

- Blommers et al. identify t4's H2′ by its coupling sum (Table 3: Σ2′ = 29.2 Hz, the D residues' H2′ 28.0–29.7 Hz,
  H2″ 19.8–23.3 Hz).
- Couplings do not change in a mirror image, so the NMR's t4 H2′ is the mirror image of a D H2′.
- That is how MDATK names an L residue's hydrogens. The paper's 2026 topology names t4's the other way round
  (its H2″ trans to O3′, +152°).
- The report names every residue whose topology names it swapped. `--h2-names topology` keeps the topology's
  names, to reproduce the 2026 paper's numbers.

On the paper's starting structures (one frame each, OL21 / OL24):

| | position-based names | the topology's names |
| --- | --- | --- |
| observed NOEs within bounds | 52.2 % | 56.5 % |
| RMS outside | 0.60 / 0.62 Å | 0.65 / 0.67 Å |
| G3H1′–t4H2′ / –t4H2″ (bounds 2.85–3.96 / 3.95–5.49) | 2.70 / 3.69 Å | 3.69 / 2.70 Å |
| non-NOEs silent | 37 of 41 | 37 of 41 |

- **Observed NOEs:** all the violations are below the lower bounds, as the 2026 paper notes for its MD.
- **Non-NOEs:** four would show a cross peak with either naming. With position-based names one of them is
  G3H2″–t4H2′ (3.62 Å); with the topology's names it is t4H2′–G5H5′ (3.57 Å). They cannot decide the naming;
  the coupling sums do.
- **Starting structures:** t4 χ is 143° / 140°, against the NMR's 150–183°. G3 and G5 sit near 250°, against
  238–244° / 240–245°. The t4 N3–A11 N1 distance is 2.93 Å.

## Running it

1. **Data.** `python3 validation/dl7/fetch_dl7.py` downloads the paper's Zenodo archive (record 22349124), checks its
   sha256 and the six DL7 files', and writes them to `validation/dl7/data/` (ignored by git).
2. **Environment.** Open `dl7_validation.mdatk.toml` in MDATK and set each step's *Environment*: AmberTools for the
   builds, the restraints and the mirror checks (tleap, cpptraj, sander); Amber's pmemd.cuda for the MD steps;
   Python with MDAnalysis for the analysis. Set the MD steps' cluster profile.
3. **Order.** Run the mirror checks first: they take seconds, and a failure of A or B stops the plan before any MD.
4. **Analysis.** After the production runs, the last step writes `dl7_analysis.txt` and `dl7_noe.csv`. For every
   arm it gives:
   - the observed NOEs' satisfied fraction and RMS, as Bao, Xu & Huang;
   - per restraint, r_eff and the 5–95 % range;
   - the non-NOEs that stay silent;
   - every residue's S-type fraction and χ against Table 3;
   - t4 N3–A11 N1;
   - the junction states (`dl7_junction.csv` too; see below).

   For comparison with the paper's 1 µs it reads every frame; `--start` and `--step` in its arguments leave out
   the beginning or thin the frames. The junction analysis needs scipy and takes a few minutes for four arms of
   75,000 frames; `--no-junction` leaves it out.

### Junction states

The NOE scores of the first runs barely tell the arms apart (docs/VALIDATION_DL7.md, *Junction states*), and every arm misses the same
non-NOEs across the G3–t4 and t4–G5 steps. Blommers et al. found the ³¹P resonances of P4 and P5, the
phosphates on either side of t4, and of one partner-strand phosphate about 1 ppm downfield, and read it as one of
α / ζ trans there, where every other phosphate has gauche(−). That may be a junction state that parameters fitted to
homochiral DNA, mirrored or not, do not hold. For every arm the report gives:

- per phosphate, the rotamers of ζ and α, how often either (and both) is trans, ε and γ;
- every restraint across a phosphate, split by that phosphate's state: do the frames in the NMR's state meet the
  non-NOEs the arm misses?
- t4's H2′ / H2″ restraints with the two protons named the other way, a check of that assignment;
- a maximum-entropy reweighting of the frames to the restraints (all 64, and the 42 with t4) at increasing
  strength (`--maxent-limits`, default 0.1 0.3 1 3 10): the effective sample left, the observed-NOE fit, the
  restraints still outside and the trans populations at the flagged phosphates. At the strongest reweighting to
  t4's restraints that keeps 10 % of the frames, the free-energy change each phosphate's trans state would need
  (kcal/mol, 298 K; negative: that state must be lower).

A state the runs never visit cannot be reweighted into them: "never visited" at P4 or P5 means every parameter set
here puts the NMR's junction state too high, and short runs restrained to it (or umbrella sampling along α / ζ)
are the next step.

`make_plan.py` writes the project again (`--check` plans it without writing).
