# Validation plan: an L-thymidine in a D-DNA duplex (DL7)

**Status:** ready to run: the project is [validation/dl7](../validation/dl7/README.md), and its mirror checks have
passed (no MD yet). **Written:** 2026-12-14, for MDATK 0.1.5.

## Why this test

MDATK builds L-DNA with mirrored parameters. For the DNA force field in use (OL15, OL21 or OL24), it writes an L
library whose O5′, O4′ and O3′ get twin types (LS, LT) carrying every dihedral and improper with its phase
negated (README, [DNA and L-DNA](../README.md#l-dna)). A D molecule and its mirror image then have the same
energy, term by term.

At a D/L junction no rule can be "right": no force field was fitted for D–p–L. MDATK applies a convention
(`lrna_lib.l_handed`). A dihedral across the junction phosphate takes the hand of its inner oxygen, the one
bonded to the sugar the dihedral hangs off: ζ goes with the O3′, α with the O5′. This makes a D/L chimera and its
mirror image equal in energy, which a unit test checks. Whether it gives better junction structures than the
alternatives has never been tested.

Bao, Xu & Huang (J. Chem. Theory Comput., 2026, doi:10.1021/acs.jctc.6c01864) simulated exactly such a junction:
DL7, d(GCG-(L)TGCG)·d(CGCACGC), a 7-bp B-DNA duplex with one L-thymidine whose solution structure and NOE
distances are known (Blommers, Tondelli & Garbesi, Biochemistry 1994, 33, 7886–7896). They used the **unflipped**
force fields: their L-thymidine is the D residue DT, with D-DNA atom types and only its coordinates mirrored
(checked in their deposited topology, below). Their results are the baseline. Most fit the NMR data well; one
clearly misses:

- **L-thymidine χ.** All three force fields put t4's glycosidic torsion around 140–150° (CHARMM36 near 160°).
  The NMR has 150–183° (Blommers et al., Table 3).
- **Sugar puckers (their Table S5).** t4 is C2′-endo in every force field (C36 99.5 %, OL21 99.9 %, OL24
  100 %); Table S5 gives experiment as 100 %, Blommers et al.'s Table 3 as 85–100 %. C12, on the partner strand,
  has C36 64.5 ± 6.7 %, OL21 96.0 ± 0.1 %, OL24 82.1 ± 2.2 %, experiment 78 % (Table 3: 70–85 %).
- **NOEs (their Fig. 4D).** About 45 % of snapshots within the bounds and an RMS deviation of 0.6–0.7 Å for all
  three force fields. Distances sit below the lower bounds systematically, but follow the trends; the authors
  note that DL7's bounds were derived differently from 1FV7's and 1FV8's.
- **Stability and pairing.** OL21 and OL24 stay stable for 1 µs; CHARMM36 destabilises after about 0.8 µs (their
  Fig. S9). The t4:N3–A11:N1 hydrogen bond peaks near 2.9 Å in all three (their Fig. S10D).

The question: **with MDATK's mirrored L-DNA parameters and its junction convention, does DL7 match the NMR data
better than, as well as, or worse than with the unflipped parameters?**

## What differs between the two treatments

DL7's L residue is t4. Its own torsions all lie inside the residue (β, γ, δ, ε, χ, and in OL24 τ1). MDATK
mirrors their phases; the paper's setup keeps the D phases. Table S2 of the paper lists which of these terms break
mirror symmetry: in OL21 α, β, γ, ε, ζ and χ; OL24 adds δ and τ1.

The two junctions, G3–p–t4 and t4–p–G5, differ only where the convention puts an L oxygen inside the dihedral:

| Torsion | Atoms | Inner oxygen | MDATK | Paper |
|---|---|---|---|---|
| ζ of G3 | C3′–O3′(G3)–P–O5′(t4) | O3′ of G3 (D) | D phases | D phases |
| α of t4 | O3′(G3)–P–O5′(t4)–C5′ | O5′ of t4 (L) | **mirrored** | D phases |
| ζ of t4 | C3′–O3′(t4)–P–O5′(G5) | O3′ of t4 (L) | **mirrored** | D phases |
| α of G5 | O3′(t4)–P–O5′(G5)–C5′ | O5′ of G5 (D) | D phases | D phases |

So the arms differ in all of t4's own handedness-dependent torsions and in α and ζ around it. Everything else in
the duplex is identical.

## Data

The paper's supporting data are on Zenodo, record 22349124 (the newest version of 10.5281/zenodo.22313716,
2026-12-09). `heterochiral_helix.zip` (12.4 MB; sha256 `f1d7aec8b3f8b3fc66a480ef5dc8b3d95a8f7de29d6b7eba3b3a77f960ebaa01`)
holds for DL7:

| File | sha256 (first 16) | Content |
|---|---|---|
| `DL7/ol21/mini.pdb` | `dfee57f3436e77e8` | the minimised starting duplex (OL21), with hydrogens |
| `DL7/ol21/biochem_ol21.prmtop` / `.inpcrd` | `7029945e6b8e3fbf` / `e53fb9a1039aecf3` | their solvated OL21 system: 8,315 atoms, cubic box ≈ 46.7 Å |
| `DL7/ol24/mini.pdb` | `157b0deafdd064e7` | the same for OL24 (minimised separately, so not identical to OL21's) |
| `DL7/ol24/biochem_ol24.prmtop` / `.inpcrd` | `cf935fb0c380fc84` / `dc690fe5c103a051` | their solvated OL24 system |
| `DL7/*/rep*/rmsd.txt`, `rg.txt`, `rmsf.txt` | | their per-replica RMSD, Rg and RMSF |

Checked on `ol21/mini.pdb`:
- The residues are DG5 DC DG **DT** DG DC DG3 / DC5 DG DC DA DC DG DC3, with residue 4 named DT and typed as
  D-DNA in their topology (OS for O5′, O4′, O3′).
- MDATK's chirality assignment (`pdbtools.assign_chirality`) reads residue 4 as L and the other 13 as D.

**The NMR data** are not in the archive. They are Blommers et al.'s, transcribed from the 1994 paper:

- **Restraints.** Table 4 → `validation/dl7/dl7_noe_bounds.csv`, row by row:
  - 23 observed NOEs, with bounds of the NOEFIT relaxation-matrix distance −10 % / +25 % (exchangeable protons:
    upper bound 4 Å);
  - 45 non-NOEs, no cross peak at up to 500 ms, distance at least 4 Å. 41 are used: two rows are printed twice,
    and two contradict observed NOEs of the same table.
- **Sugars and χ.** Table 3 → `validation/dl7/dl7_residues_nmr.csv`: for every residue, the S-type fraction x(S)
  and the glycosidic torsion χ (t4: 0.85–1.00, 150–183°; C12: 0.70–0.85).
- **The 2026 paper's version.** It plots the 23 observed NOEs (SI Figures S12, S13), and
  `validation/dl7/check_figures.py` compares the figures' vector drawing with Table 4:
  - 22 bounds are the table's;
  - G3H3′–t4CH3 is plotted to 6.30 Å where the table prints 6.50 (its own −10 % / +25 % rule gives 6.50);
  - Figure S14 draws G3's χ range (238–244°) for G5 too (Table 3: 240–245°);
  - the non-NOEs are not used.

## Arms

| Arm | Parameters | Topology | Start |
|---|---|---|---|
| **A** | OL21, MDATK-mirrored L-thymidine | MDATK Amber build | `ol21/mini.pdb` |
| **B** | OL24, MDATK-mirrored L-thymidine | MDATK Amber build | `ol24/mini.pdb` |
| **C21** | OL21 unflipped (the paper's) | the paper's `biochem_ol21.prmtop` / `.inpcrd` | as deposited |
| **C24** | OL24 unflipped (the paper's) | the paper's `biochem_ol24.prmtop` / `.inpcrd` | as deposited |

The C arms rerun the paper's own systems under this plan's protocol. Comparing them with the paper's published
numbers tests the protocol; comparing them with A and B isolates the parameters. Each arm runs 3 independent
replicas.

### Building arms A and B with MDATK

An Amber build step whose *Structure* is `mini.pdb` (one per force field), with these settings (checked to plan
without errors):

- *RNA force field* **none**, *NBfix19* and *0BPh* off (DNA only; NBfix19 is fitted for RNA).
- *DNA force field* **OL21** (arm A) or **OL24** (arm B). *L-DNA library* Automatic: the build reports "MDATK
  generates the L-DNA library (LDNA.lib, frcmod.ldna) from OL21 …" because the input has one L-DNA residue.
- *Water* **TIP3P**, *Box* **cubic**, *Buffer* **16 Å**, neutralised with Na⁺, *Extra salt* as a concentration of
  **150 mM** NaCl. The paper's setup: TIP3P, at least 16 Å, neutralised, 0.15 M NaCl.
- *Prepare the PDB* on, as default: its hydrogens are removed and tleap rebuilds them from the mirrored LDNA
  templates. The naming step renames residue 4 to LDT.

**Before any MD, a mirror check on the real system.** Mirror `mini.pdb` (x → −x), build it with the same
settings, and compare sander single points of the two dry topologies term by term. The mirrored structure has 13
L residues, 1 D residue and the junctions the other way round; tleap names and protonates both itself.
- **Pass:** every term (BOND, ANGLE, DIHED, VDWAALS, EEL, 1-4 VDW, 1-4 EEL) agrees to within 0.01 kcal/mol (the
  PDB's three decimals). This is the junction convention working on DL7 itself, not only on the unit test's
  fragments.
- **For contrast:** run the same check on the paper's C topologies. Expect a gap, of the order of their Tables
  S3/S4 (OL21: about 1 kcal/mol for 2–4 bp).

**Result (2026-12-14, AmberTools 24, MDATK's generated scripts).** Arms A and B pass: every term within 0.0064
kcal/mol (OL21) and 0.0059 (OL24); DIHED differs by 0.001. That is the rounding of hydrogens tleap rebuilds on
heavy atoms written to three decimals. The paper's systems, mirrored in their own topology, differ only in DIHED:
+6.06 kcal/mol (OL21) and +53.43 (OL24), every other term to 0.0001. This is the whole duplex mirrored (13 D-typed
residues become L), hence larger than the paper's 2–4 bp numbers.

## Protocol

As the paper's, on MDATK's *Amber · MD stages* (pmemd.cuda), with the settings each stage exposes:

| Stage (in the project) | What | Settings |
|---|---|---|
| min1, min2 | minimisation, solute heavy atoms restrained (`:1-14&!@H=`, 10 kcal/mol/Å²), then released | `maxcyc` 5000 |
| heat | 200 ps NVT, Langevin γ = 1 ps⁻¹, 0 → 298 K over 100 ps, dt 1 fs, solute heavy atoms restrained | `dt` 0.001, `ramp` on, `posres` on, `posres_wt` 10 |
| eq-nvt | 400 ps NVT, dt 2 fs, restraints removed | `ensemble` nvt, `dt` 0.002, `shake` on (bonds to H) |
| settle (C arms only) | 200 ps NPT as 40 runs of 5 ps, before eq-npt (below) | `segments` 40, `nstlim` 2500, `ntwx` 0 |
| eq-npt | 10 ns NPT, Monte Carlo barostat, 1 atm | `ensemble` npt, `barostat` mc, `pres0` 1 |
| prod | 1 µs NPT per replica, frames every 40 ps (25,000), in 10 segments of 100 ns | `ntwx` 20000 at 2 fs |

Every stage has `temp0` 298, `cut` 12 and the terminal-pair restraints; heat, eq-nvt and eq-npt have their own
seeds per replica, the production none (a fixed seed would repeat in every segment).

- **The C arms' settle stage:** the paper's deposited systems start at 0.74 g/cc (MDATK's builds of A and B at
  0.81). pmemd.cuda sets up its non-bonded grid once per run and stops when the box shrinks too far from the box it
  started with ("Periodic box dimensions have changed too much from their initial values"). In a single 10 ns
  eq-npt run, the C replicas stopped 14 ps in, at 0.85 g/cc. Each of the 40 short runs starts a new pmemd.cuda
  run with a grid for its own box, so the density settles in steps. The stage only lets the box shrink; eq-npt
  that follows is the same in all four arms. It belongs in the report as a difference in equilibration only.

- **Cutoff:** 12 Å (`cut` 12). The paper used LJ-PME for the Lennard-Jones terms. MDATK's stages expose no LJ-PME
  setting, so the runs use Amber's long-range dispersion correction. That is the same in all four arms; it
  belongs in the report.
- **Terminal base pairs:** flat-bottom restraints on the Watson–Crick hydrogen bonds of the terminal pairs G1·C14
  and G7·C8, 5 kcal/mol/Å², all stages, to stop end fraying, as the paper. Use an *Amber · helix restraints*
  step on the build's topology:
  - sequence `GCGTGCG CGCACGC`;
  - dot-bracket `(.....( ).....)`, the two terminal pairs only;
  - `rk2` = `rk3` = 5, flat between the default r2–r3 (2.7–3.2 Å). The paper does not give its bounds.
- **Replicas:** different `ig` seeds, the same start.
- **Speed:** about 8,300 atoms is small. MDATK's cluster profile learns the real speed from the first runs and
  estimates the wall time. 12 µs in all is a few GPU-days on an A100-class GPU.

## Analysis

`validation/dl7/dl7_analysis.py` (the project's last step, MDAnalysis) does this for every arm, pooled and per
replica, with the conventions of the paper's SI (proof of the sign rules):

- **Torsions of an L residue** are the negated D torsions (φ′ = −φ). Report t4's raw values and compare with the
  NMR structure's t4, not with a D reference.
- **Pucker:** a pseudorotation phase P in 0 ± 90° is C3′-endo and 180 ± 90° C2′-endo; for an L residue both
  ranges shift by 180° (P′ = P ± 180°). Report C2′-endo fractions of t4 and C12 as their Table S5.
- **NOEs:** for each restraint pair, r_eff = ⟨r⁻⁶⟩^(−1/6) over the trajectory, with the 5–95 % range. Report:
  - the fraction of snapshots within the bounds;
  - the RMS violation (their Fig. 4);
  - separately, the NOEs involving t4, G3, G5, A11 and C12, where the arms differ.
  - Methyl protons (H71–H73 of thymines): the r⁻⁶ mean of the three in each frame (`--group sum` for the sum;
    the paper does not say which).
- **Proton names in an L residue.** Blommers et al. identify t4's H2′ by its coupling sum (Table 3: Σ2′ = 29.2 Hz;
  the D residues' H2′ 28.0–29.7 Hz, H2″ 19.8–23.3 Hz). Couplings do not change in a mirror image, so the NMR's t4
  H2′ is the mirror image of a D H2′: H2″ is cis to O3′, as in D-DNA. Checked on the paper's structure and MDATK's
  build of it (superposed on the heavy atoms, RMSD 0.0005 Å):
  - MDATK names t4's C2′ hydrogens by their position: H2″ cis to O3′ (dihedral H–C2′–C3′–O3′ −8°), as in every D
    residue of both structures (−2 to −40°).
  - The paper's t4 has the opposite names: its H2″ is trans to O3′ (+152°), its H2′ cis (+28°). Its H5′ / H5″
    agree with MDATK's.
  - The NOE bounds agree on the paper's own structure. G3H1′–t4H2′ (2.85–3.96 Å) and G3H1′–t4H2″ (3.95–5.49 Å)
    measure 2.70 and 3.69 Å with the position-based names: 0.15 and 0.26 Å below their bounds. Under the paper's
    names they measure 3.69 Å (inside) and 2.70 Å (1.25 Å below).
  - The non-NOEs do not decide it: one involving t4's H2 protons would show a cross peak under either naming.
  - The analysis therefore names H2′ / H2″ by position in every arm and reports where it swapped a topology's
    names; `--h2-names topology` keeps them (to reproduce the paper's own numbers).
- **Non-NOEs:** a pair is silent when its r_eff is at least 4 Å; report how many of the 41 stay silent.
- **Every residue:** S-type fraction and χ against Table 3.
- **Also report:**
  - t4's χ distribution against the NMR value (the paper's Fig. S14 left);
  - G3 and G5 χ (Fig. S14 right);
  - t4:N3–A11:N1 (Fig. S10D);
  - the RMSD of the heavy atoms against the start and against the NMR model;
  - α and ζ of G3, t4 and G5 (the junction torsions above).
- **Statistics:** replica means ± SD over the 3 replicas, and block-wise values over five 0.2 µs blocks, as the
  paper, to show drift.

## Reading the result

| Outcome | Reading |
|---|---|
| A / B bring t4's χ into the NMR range and keep or improve the NOE agreement for t4 and its neighbours, at no global cost | MDATK's mirrored parameters and junction convention are supported; say so in the README with the numbers |
| A / B ≈ C within replica spread | mirror-consistency at no cost in accuracy; document that DL7 cannot tell them apart |
| A / B worse at t4 or its junctions | test alternative junction conventions before changing anything: (i) junction α / ζ keep the D phases (only t4's internal torsions mirrored); (ii) junction torsions take the hand of the outer oxygen. Each is a small change to `l_handed`. Report any convention change to MDBridge as well |
| C21 / C24 do not reproduce the paper's numbers (Table S5, Fig. 4D, Fig. S14) | fix the protocol before reading A / B |

### Junction states (added after the first runs)

The first runs did not separate the arms. On the observed NOEs, A and C21 differ by 0.4 points and B and C24 by
1.7, in opposite directions pair by pair. Every arm misses the same non-NOEs across the two junction steps
(G3H2″–t4H2′ at 2.8–3.0 Å, t4H4′–G5H2′ at 3.0–3.2 Å, where no cross peak appeared up to 500 ms). Blommers et
al.'s ³¹P data say what the junction does: the resonances of P4 and P5, and of one partner-strand phosphate, lie
about 1 ppm downfield of the others, and they read it as one of α / ζ trans at those phosphates instead of the
gauche(−) of a regular helix. "The incorporation of the mirror image sugar has been achieved by rotations involving
only the glycosidic torsion angle and the torsion angles α/ζ around the phosphates connecting the L-nucleoside."

Every junction convention here, MDATK's and the paper's, borrows its torsion terms from homochiral DNA. A junction
state that those terms put too high would be missed by all of them. That is a different question from which
convention is right, and the analysis now asks it (validation/dl7/README.md, *Junction states*): where the
arms put α and ζ at every phosphate, whether the frames in the NMR's state meet the restraints the arms miss, and
how far a maximum-entropy reweighting of the frames to t4's restraints shifts the trans populations at P4 and P5,
as a free-energy change. If the runs never visit that state, the reweighting cannot help and the answer is that
every parameter set here puts it too high.

Two cautions. DL7 has one L residue in 14, so the paper's caution that D-residue parameters dominate such systems
applies. And the NOE bounds of DL7 are its own (derived differently from 1FV7's and 1FV8's), so absolute
satisfaction is less telling than the difference between arms.

### Results of the first runs (December 2026)

Four arms × three replicas × 1 µs, 25,000 frames per replica, scored by `dl7_analysis.py --blocks 10`.

**The bounds don't separate the arms.** Observed NOEs within bounds: A 58.0 %, B 55.6 %, C21 58.4 %, C24 57.3 %
(RMS outside 0.49–0.55 Å); non-NOEs silent: 35, 33, 35 and 33 of 41. About 35 % of all (restraint, frame) values
fall below the lower bounds (NOEFIT −10 %), and only 7–10 % above the upper bounds, so this measure is mostly about
how the bounds were made.

**The 200 ms intensities do, and the difference is at t4.** R6 against the full relaxation matrix (lower is
better; one fitted scale):

| Arm | R6, τc 1.5 ns | replicas | τc 2.5 ns | τc 3.5 ns | t4's 9 NOEs | A11's 4 H2′/H2″ NOEs | the other 7 |
|---|---|---|---|---|---|---|---|
| A (OL21, MDATK) | 0.134 | ±0.001 | 0.122 | 0.113 | **0.088** | 0.304 | 0.101 |
| B (OL24, MDATK) | 0.135 | ±0.001 | 0.123 | 0.116 | **0.079** | 0.310 | 0.113 |
| C21 (OL21, paper) | 0.141 | ±0.001 | 0.129 | 0.118 | 0.107 | 0.300 | 0.101 |
| C24 (OL24, paper) | 0.149 | ±0.004 | 0.136 | 0.125 | 0.118 | 0.300 | 0.109 |

- MDATK's topologies fit t4's intensities 20–35 % better than the paper's unflipped ones with both force fields.
  That credits everything that differs at t4: its own mirrored torsions first, and the junction rule with them
  (*What the runs test, and what they don't*, below). The rest of the duplex scores the same in all four arms. The ranking holds at every correlation
  time, and the gaps are 7–15 times the spread between replicas. (The group R6 values use the scale fitted to all
  20 NOEs.)
- Every MD ensemble fits the intensities far better than any single structure (0.16–0.19).

**A11's H2′ and H2″ resonate together.** Blommers et al.'s Table 2 puts both at 2.90 ppm (and G3's at 2.62 and
2.69), so their cross peaks overlap: how an intensity divides between the two protons is not measured, and Table 3
has no coupling sums for A11 either. As named, A11's four H2′/H2″ NOEs are the worst-fitting group in every arm
(R6 0.30–0.31). Scored as summed peaks (the observed sum of each overlapping pair against the computed sum), R6
drops in every arm and the correlation of the logarithms rises from about 0.3 to about 0.8:

| Arm | R6 as named | overlapping pairs summed | log correlation, summed |
|---|---|---|---|
| A | 0.134 | **0.093** | 0.81 |
| B | 0.135 | **0.097** | 0.77 |
| C21 | 0.141 | **0.102** | 0.79 |
| C24 | 0.149 | **0.110** | 0.72 |

That explains A11 better than swapping its two names (0.110–0.130, correlation about 0.5–0.6), an earlier reading
of the same numbers that this replaces. The bounds of those NOEs, made from the split intensities, carry the same
problem: A11H2″–C12H6 asks for 4.1 Å or more, where every arm and model has about 2.5 Å. The order of the arms is
unchanged.

**The junction state.** Every arm holds P4 in the NMR's state (91–97 % α or ζ trans) and under-populates P5
(A 18.5 %, B 21.5 %, C21 6.5 %, C24 5.7 %), while putting P6 (G5–C6), gauche(−) in the NMR, 72–86 % trans.
Reweighted to t4's restraints at the strongest reweighting that keeps 10 % of the frames, P5's trans state needs
−0.68, −0.73, −0.47 and −0.37 kcal/mol (lower bounds), and P6's goes down. MDATK's convention visits P5 trans about
three times as often as the paper's.

**P4's rotamer pair is settled.** Blommers et al. left two pairs open at P4: ζ gauche(−) / α trans, or ζ trans /
α gauche(+). Two independent observations pick the first:

- *DL7's own NOEs.* Short restrained runs of DL7 (generalized Born, 100 ps, base pairs held) with P4 in either pair
  and P5 in one of four settings, scored as the arms are. t4's intensities fit the first pair about twice as well in
  all six comparisons (R6 0.08–0.13 against 0.17–0.20; paired difference −0.092 ± 0.010). Over all NOEs it wins
  five of the six. In the sixth, with P5 in neither pair the NMR allows, the share within bounds ties and R6 is
  worse (0.208 against 0.189).
- *A crystal structure.* PDB 36LL has it: ζ −85°, α −163° on the way into its L nucleotide (*Other structures with a
  D/L junction*, below).

From the arms' ζ and α populations, A is in that pair 83–91 % of the time and B 80–90 %, C21 29–63 % and C24 at most
18 % (mostly the other pair). That is also the order of t4's R6 above. `dl7_analysis.py` now gives the joint
populations, and the scores of each pair's own frames (*junction phosphates by rotamer pair*).

**P5 stays wrong in every arm, and ε of t4 disagrees with the NMR.** The crystal has ζ trans on the way out of its L
nucleotide (−152°, with α +76°); the arms have ζ(t4) trans 17–20 % (A, B) and 3–5 % (C21, C24) of the time. Their
main pair there, ζ and α both gauche(−) as raw values (76–96 % and 87–97 %), is the one of a regular D helix. Blommers
et al. also read ε as trans in every residue, t4 included (no E.COSY-type H2′–H3′ cross peak, no H3′–P coupling near
23 Hz). In all four arms t4's ε is out of trans at least 94 % of the time. 36LL's L-uridine is too (+83°), so the
crystal sides with the runs there, and the point is open.

**What the runs test, and what they don't.** The arms differ in two things: t4's own torsions (β, γ, δ, ε, χ),
mirrored by MDATK, and the rule for the hand of the four ζ and α terms across P4 and P5. The first is right by
symmetry. The second is worth little: the two hands of a term differ by at most 0.34 (ζ) and 0.98 kcal/mol (α) in
OL21 and OL24, and at P4 MDATK's rule favours the α gauche(+) pair by about 0.8, the pair its arms hardly visit. So
the gap between the arms at P4 is the doing of t4's own torsions. DL7 has not yet tested the rule on its own;
`dl7_analysis.py` now reweights each arm to the other rules (*the junction rule*), and *The junction rule* below
tests it without DL7.

**Within each run the blocks agree.** No arm drifts over the microsecond. In arm A the blocks with more P5 trans
fit the intensities better (correlation with R6 −0.79 over 10 blocks), and so do those with more of t4's χ in the
NMR range (−0.80); more trans at P4 or P6 fits worse (+0.72, +0.62). Arm B shows the same directions more
weakly; the C arms barely visit P5 trans. The R6 range within a run is small (0.132–0.135 in A), so these show
direction, not size, and they agree with the reweighting: the data want P5 trans and less P6 trans.

**Couplings and ³¹P shifts** (added afterwards, from the same trajectories): every sugar's coupling sums
(Haasnoot–Altona; Table 3, ±1 Hz) and each phosphate's downfield offset from its α-or-ζ-trans population (about
1.6 ppm for the whole population; Blommers et al.: the bulk in a narrow band, P4 +1.0 ppm, P5 or P13 and P11
+0.6–1.0). Neither separates the conventions; both point at the force fields:

- *Couplings.* 13–15 of the 30 measured sums fall within 1 Hz in every arm, RMS deviation 2.0 Hz; A and C21 agree
  sum for sum. With OL21, Σ2′ comes out 3–5 Hz high for G1, G5, G7 and G13 (MD about 30.5 Hz, NMR 25.4–27.2): their
  sugars are more mixed than the force field's nearly pure S. With OL24, C6, G7 and C10 come out too N-type (Σ1′
  12.6–13.8 Hz against 14.8–15.7; Σ2″ 23–26 against 20–22). t4's own sums fit best with OL24 (B, C24: Σ2′ 29.7–30.2
  against 29.2; A, C21: 30.5).
- *³¹P.* Every arm puts P4 where the NMR does (+0.86 to +1.00 ppm against +1.0). None puts P5 downfield (−0.31 and
  −0.32 ppm for A and B, −0.44 for C21 and C24, against +0.6–1.0 if P5 rather than P13 is the downfield one). Every
  arm puts P6 (G5–C6) downfield (+0.58 to +0.84 ppm) where the NMR finds the bulk, which spreads over 0.85–1.0 ppm
  in every arm, against the NMR's narrow band. That is the NOE reweighting's verdict again, from an independent
  observable: the force fields put the junction's trans state at P6 instead of P5.
- *Sugar pucker and phosphate state.* Throughout the duplex a phosphate is rarely trans while its 5′ sugar is N
  (1–9 % of those frames at the D–D steps, against 20–90 % while it is S); the 3′ sugar shows no such link. G5 → P6
  follows the rule: P6 is trans in 7–19 % of the frames where G5 is N and 72–93 % where it is S. But G5 is N in
  only about 1 % of the frames (300–720 of 75,000) in every arm, where Table 3 allows 0–35 %. At the NMR's
  most N-rich G5 (65 % S), P6 would be trans about 55–60 % of the time instead of 72–86 %. That is a real share of
  the P6 error, not all of it, and it can't touch P5: t4 is S in every frame. The couplings themselves don't ask
  for that, though (next point): G5's sums are off in opposite directions for N (Σ1′ too low, Σ2′ too high), so
  its misfit lies in the S geometry, not the N fraction, and the G5 route to P6 has no support in the data.
- *Reweighting to the couplings.* Maximum-entropy weights under which each coupling sum lies within 1 Hz of
  Table 3, alone and with every NOE restraint:
  - With OL24 (B, C24) the runs already visit the puckers the NMR describes. At the strongest reweighting keeping
    10 % of the frames, the RMS deviation falls from 2.0 to 1.1 Hz: C6, G7 and C10 move toward S (50 → 76 %,
    56 → 76 %, 66–69 → 89 %; −0.55 to −0.85 kcal/mol) and G1 and G13 toward N (92–93 → 78 %, 79–85 → 69–71 %;
    +0.3 to +0.8). Opposite signs for neighbouring sugars, so no single change to the sugar terms would do it.
  - With OL21 (A, C21) the fit costs the sample: below 1 % of the frames are left by the time G1 and G7 reach
    86 % and 76–79 % S. Those puckers are rarely visited at all.
  - G5 stays 99 % S however hard the couplings pull, in every arm, and P6 barely moves (at most 81 → 77 %).
    P5's trans population rises a little (by 1–14 points).
  - With the NOEs too, fewer than 20 % of the frames are left at the weakest setting. There the NOEs drive the
    familiar shift: P5 trans up (A 18 → 37 %, B 22 → 39 %, C21 7 → 17 %, C24 6 → 11 %), P6 down, t4's χ toward
    the NMR range, and C10 toward S in every arm, as the couplings also ask. The two data sets don't conflict;
    the NOEs demand far more of the ensemble. MDATK's arms again reach P5 trans more readily than the paper's.

**What did not discriminate.** The non-NOEs computed at 500 ms (14–15 of 41 below Table 4's weakest NOE in every
arm); t4's χ (20–32 % of frames in the NMR range in every arm); the sugars, except C12, inside the NMR range only
with OL24 (B 76.6 %, C24 81.6 %; OL21 about 96 %, above it).

On the measure that does not depend on the lower bounds' calibration, MDATK's mirrored t4 fits measurably better
than the paper's unflipped one with both force fields. Every parameter set still under-weights the junction
state the ³¹P shifts describe, which the follow-up runs address.

### Other structures with a D/L junction

Every nucleic-acid-only entry of the PDB (5,205 up to 60,000 atoms, December 2026) was searched by the chirality of
its sugars' coordinates, whatever the residues are called, and so were 87 protein complexes with L-nucleosides or
related components. Five entries have a D and an L nucleotide joined by a phosphate and are worth comparing with:

| Entry | System | Junctions | What it can test | Limits |
|---|---|---|---|---|
| [36LL](https://www.rcsb.org/structure/36LL) | RNA duplex AGAGA(LNA-A)GAUC(L)UUCUCU, X-ray, 1.35 Å ([Essex et al. 2026](https://doi.org/10.1021/jacs.6c14723)) | D→L and L→D in each strand | The geometry of both steps. Every atom of both phosphates shows in omit maps (3.6–13.6 σ) and only waters touch them; the L-U·A pair is Watson-Crick | RNA. Not the junction rule: OL3's ζ has no hand, and at its α values the rule is worth 0.05–0.23 kcal/mol |
| [36LE](https://www.rcsb.org/structure/36LE) | RNA with an L-guanosine at a 3′ end, X-ray, 1.73 Å (same paper) | D→L, four copies | ζ gauche(−) in all four, α gauche(−) in three and trans in one | At a strand's end: no L→D step |
| [1FV7](https://www.rcsb.org/structure/1FV7) | d(mCGmCG(L)C(L)GmCGmCG)₂, NMR ([Mauffret et al. 2000](https://doi.org/10.1093/nar/28.22.4403)) | D→L, L→L, L→D | 186 inter-residue NOE distances, a second NOE set (its models meet 98 % of the 124 whose atom names match today's). The paper's solvated systems are in its archive (13,951 atoms, against DL7's 8,315) | The central L-C·L-G step is Z-like, not B. The L→D ζ is −35° in all 22 copies, at the edge of a restraint window, so it is no evidence (104 torsion restraints were used and are not in the deposited file) |
| [1R4D](https://www.rcsb.org/structure/1R4D) | d(C(m⁸G)CG(L)C(L)GCGCG)₂, NMR ([Cherrak et al. 2003](https://doi.org/10.1093/nar/gkg893)) | D→L, L→L, L→D | 348 proton distances; α and ζ at the junctions were left free, and scatter | Left-handed |
| [1FV8](https://www.rcsb.org/structure/1FV8) | hairpin d(TATCA(L)TCGATA), NMR | D→L→D in the loop | – | α and ζ at both junctions were restraints (275 ± 50°, 300 ± 50°) |

(Four polymerase complexes, 5TBA, 5TBB, 5TBC and 6WPH, have an L-nucleoside drug at the primer's end. Seven NMR
models of the all-D thrombin aptamer have L thymidines, evidently a modelling error.)

MDATK's builder uses 36LL for L nucleotides in RNA (README, *Single nucleotides of the other hand*).

Two kinds of solution data bear on a junction without a structure:

- **D/L dimers.** By circular dichroism ApA stacks right-handed when its 3′ residue is D and left-handed when it is
  L, whatever the 5′ residue, in RNA
  ([Urata et al. 2002](https://www.jstage.jst.go.jp/article/vivaorigino/30/4/30_173/_pdf)) and in DNA
  ([2011](https://origin-life.gr.jp/vo/3904/3904049.pdf)). Two dimers simulated under each rule would show which one
  gives that: small systems, and a yes-or-no answer.
- **Melting.** One L residue lowers a 9-mer's Tm by 3.9–9.5 °C
  ([Ogawa et al. 2012, corrected 2019](https://doi.org/10.1039/C9RA90022E)), and a D–L pair costs 1.7 kcal/mol on
  average in L-substituted Dickerson dodecamers
  ([Urata 1999](https://www.jstage.jst.go.jp/article/yakushi1947/119/10/119_10_689/_pdf)). The rule is worth 1 kcal/mol
  at most, and part of that cancels in the single strand, so computed ΔΔG values could reject a bad parameter set but
  not choose between the two rules.

Some energy models need no rule for ζ and α at all. CHARMM36 has no phase other than 0 or 180° in α, γ, ε, ζ or χ, only
in β (Bao, Xu & Huang, Table S2), and the paper's archive has DL7, 1FV7 and 1FV8 ready for it; DL7 destabilised in it
after about 0.8 µs. AMOEBA (amoeba2018) is exactly mirror-symmetric for nucleic acids (README, *OpenMM MD stages*), but
MDATK's AMOEBA step does not take a strand that mixes D and L.

### The junction rule (junction_hand.py)

A direct test needs neither NMR nor a force field: does ζ follow the sugar on its O3′ side, and α the one on its O5′
side, as MDATK's rule says? `junction_hand.py` asks it of the smallest molecule that has a junction, a
sugar–phosphate–sugar with a hydrogen in place of each base (37 atoms), once with both sugars D and once with the 3′
sugar L. Both are scanned over ζ and α with energy models that give a molecule and its mirror image the same energy
(AIMNet2, trained on ωB97M-D3 DFT, and GFN2-xTB), the other backbone torsions held at B-DNA (or A-RNA) values. The odd
part of the energy, V(x) − V(−x), is a torsion's handedness. What comes from the 5′ sugar is the same in both molecules
and what comes from the 3′ sugar changes sign, so the sum and the difference of the two scans separate them.

Size of the handedness by the sugar it comes from (r.m.s. of V(x) − V(−x) over the turn, kcal/mol; 324 points per
molecule, 20° grid, both ways round). *Resamples*: how often the larger side stays the larger when the points are
resampled, for the less certain of the two torsions.

| Backbone | Energy | ζ, O3′ side | ζ, O5′ side | α, O3′ side | α, O5′ side | Resamples |
|---|---|---|---|---|---|---|
| B-DNA | AIMNet2 | **1.57 ± 0.10** | 0.09 ± 0.07 | 0.08 ± 0.06 | **0.88 ± 0.06** | 100 % |
| B-DNA | GFN2-xTB | **1.69 ± 0.09** | 0.25 ± 0.10 | 0.04 ± 0.05 | **0.60 ± 0.07** | 100 % |
| B-DNA | AIMNet2 + water (ALPB) | **1.23 ± 0.07** | 0.03 ± 0.05 | 0.06 ± 0.05 | **0.70 ± 0.06** | 100 % |
| B-DNA | GFN2-xTB, water (ALPB) | **1.44 ± 0.08** | 0.17 ± 0.09 | 0.03 ± 0.05 | **0.42 ± 0.07** | 100 % |
| B-DNA | DFT, 72 points alone | **1.88 ± 0.43** | 0.06 ± 0.26 | 0.13 ± 0.32 | **0.59 ± 0.34** | 75 % |
| B-DNA | DFT, as a correction to AIMNet2 | **1.97 ± 0.31** | 0.18 ± 0.22 | 0.14 ± 0.18 | **0.56 ± 0.24** | 87 % |
| B-DNA | DFT, as a correction to GFN2-xTB | **2.06 ± 0.16** | 0.29 ± 0.14 | 0.09 ± 0.10 | **0.56 ± 0.12** | 100 % |
| A-RNA | AIMNet2 | **0.82 ± 0.08** | 0.09 ± 0.07 | 0.23 ± 0.09 | **0.49 ± 0.08** | 98 % |
| A-RNA | GFN2-xTB | **0.47 ± 0.12** | 0.21 ± 0.10 | 0.18 ± 0.09 | **0.50 ± 0.07** | 94 % |
| A-RNA | AIMNet2 + water (ALPB) | **0.42 ± 0.07** | 0.11 ± 0.06 | 0.08 ± 0.05 | **0.56 ± 0.06** | 100 % |
| A-RNA | GFN2-xTB, water (ALPB) | **0.72 ± 0.09** | 0.29 ± 0.10 | 0.11 ± 0.06 | **0.50 ± 0.06** | 100 % |

DFT is r2SCAN-D4/def2-SVP in the gas phase (PySCF): single points at 72 of the scan's geometries, every 60°, fitted on
their own and as a correction to each dense scan. Over the 60 points within 10 kcal/mol AIMNet2 follows DFT to 0.9
kcal/mol r.m.s. and GFN2-xTB to 0.6.

ζ takes its hand mostly from the O3′ side's sugar and α from the O5′ side's: MDATK's rule. DFT agrees; from its 72
points alone α's side is the less certain. With the A-RNA backbone (both sugars C3′-endo) the handedness is about half
as large. The errors are those of the fit (bootstrap over the points); the spread between the energies is the better
guide to the accuracy.

**What is left for the terms.** Those are whole energies. The rest of a force field (charges, radii, angles) has part of
their handedness already and needs no rule for it; its ζ and α terms supply what is missing, and the rule is about them.
`junction_hand.py amber` runs the same grid in Amber (OL21) without any term across the two P–O bonds. What is left of
each energy after subtracting it splits in the same way:

| Backbone | Energy | ζ, O3′ side | ζ, O5′ side | α, O3′ side | α, O5′ side | Resamples |
|---|---|---|---|---|---|---|
| B-DNA | AIMNet2 | **1.02 ± 0.04** | 0.12 ± 0.03 | 0.04 ± 0.03 | **0.59 ± 0.03** | 100 % |
| B-DNA | GFN2-xTB | **0.52 ± 0.05** | 0.15 ± 0.06 | 0.09 ± 0.04 | **0.96 ± 0.04** | 100 % |
| B-DNA | AIMNet2 + water (ALPB) | **0.67 ± 0.05** | 0.05 ± 0.04 | 0.06 ± 0.04 | **0.46 ± 0.04** | 100 % |
| B-DNA | GFN2-xTB, water (ALPB) | **0.50 ± 0.05** | 0.18 ± 0.06 | 0.08 ± 0.05 | **0.26 ± 0.05** | 98 % |
| B-DNA | DFT, 72 points alone | **1.19 ± 0.27** | 0.08 ± 0.15 | 0.10 ± 0.16 | **0.93 ± 0.17** | 97 % |
| B-DNA | DFT, as a correction to AIMNet2 | **1.52 ± 0.34** | 0.08 ± 0.22 | 0.10 ± 0.17 | **0.90 ± 0.25** | 96 % |
| B-DNA | DFT, as a correction to GFN2-xTB | **1.10 ± 0.17** | 0.17 ± 0.10 | 0.10 ± 0.08 | **0.99 ± 0.12** | 100 % |
| A-RNA | AIMNet2 | **0.42 ± 0.05** | 0.03 ± 0.03 | 0.15 ± 0.05 | **0.40 ± 0.03** | 100 % |
| A-RNA | GFN2-xTB | **0.49 ± 0.06** | 0.19 ± 0.06 | 0.19 ± 0.06 | **0.34 ± 0.04** | 98 % |
| A-RNA | AIMNet2 + water (ALPB) | **0.18 ± 0.04** | 0.12 ± 0.06 | 0.09 ± 0.06 | **0.50 ± 0.05** | 74 % |
| A-RNA | GFN2-xTB, water (ALPB) | **0.65 ± 0.07** | 0.32 ± 0.09 | 0.11 ± 0.05 | **0.43 ± 0.06** | 100 % |

So the rule holds for the terms as well. The least certain is ζ with the A-RNA backbone and AIMNet2 in water.

The fit is additive, but the result does not hang on that. The part of the energy that changes sign with the 5′
sugar's hand, taken point by point, follows ζ (a function of ζ alone explains 25–93 % of its variance, one of α 1–6 %),
and the 3′ sugar's follows α (25–97 %, ζ 1–22 %), over both tables' AIMNet2 and GFN2-xTB rows. The rest is coupling
between ζ and α, which no term in one torsion can hold: with α at 180° the O5′ side's part of ζ's handedness reaches
0.85 kcal/mol at ζ 80–100° (AIMNet2, B-DNA).

Limits: deoxy sugars without bases, at two backbone geometries with everything but ζ and α held, and approximate
energies. And the test says whose hand a term should take, not how large the term should be: projected on OL21's own α
term, what is left runs from −1.6 to +0.6 over the four energies (B-DNA, AIMNet2 and GFN2-xTB).

This replaces the scan project of an earlier version, which compared Amber's energies under the two typings with QM
scans of d(G-(L)T) and d((L)T-G). A trial of that comparison failed its own control: for ordinary D–D steps it did not
return the force field's hand (projections of −2.2 ± 0.7 and −0.2 ± 0.9 for α, where +1 is right, and errors above 2
for ζ). Amber and the reference scatter by 1.4–2 kcal/mol over such a scan, more than the terms in question are
worth. OL21's α / γ terms are also, in their authors' words, "a reasonable compromise within the additive force field
framework" between B- and Z-DNA ([Zgarbová et al. 2021](https://doi.org/10.1021/acs.jctc.1c00697)), not a QM profile.

### Starting models (added after the first runs)

The force field may be the weak point, so the models were scored before any MD. The published models
(`mini.pdb`, vacuum-minimised per force field, and the CHARMM36 model) are scored next to MDATK's builder model
(`mdatk build helix --seq 'GCG(L)TGCG' --na dna`; README, *Single nucleotides of the other hand*). The builder
mirrors the monomer onto the base, fits the two phosphodiesters closed, and relaxes the backbone two nucleotides
on each side with the bases fixed and each ε and ζ held to the helix's. Its DNA is the crystal-derived B-DNA unit
(README, *B-form DNA*); until 0.1.6 it was the Arnott fiber monomer, whose H1′(i)–H6/H8(i+1) of 2.72 Å fell
below the lower bounds of C10H1′–A11H8 and A11H1′–C12H6. Each model is one frame, so "within" counts restraints
and not frames. R6 is the sixth-root R of the 200 ms intensities against the full relaxation matrix at
τc 1.5 ns (dl7_analysis.py, *Intensities*; lower is better):

| Model | NOE within | non-NOEs silent | t4 χ | t4 NOEs within | t4 non-NOEs silent | R6 |
|---|---|---|---|---|---|---|
| mini-OL21 | 52.2 % | 37/41 | 143° | 5/12 | 26/30 | 0.177 |
| mini-OL24 | 52.2 % | 37/41 | 140° | 5/12 | 26/30 | 0.181 |
| CHARMM36 model | 47.8 % | 36/41 | 144° | 4/12 | 25/30 | 0.190 |
| MDATK builder, fiber B-DNA (0.1.6) | 43.5 % | 36/41 | 145° | 5/12 | 26/30 | 0.158 |
| MDATK builder, crystal B-DNA | 60.9 % | 37/41 | 160° | 7/12 | 26/30 | 0.187 |
| NMR | | silent | 150–183° | | | |

On the bounds the crystal-unit model scores best and is the only one with t4 χ in the NMR range. Its backbone is
the one Blommers et al. read from the ³¹P shifts: α trans and ζ gauche(−) at P4 and P5, ε trans throughout, both
junctions at C3′–O3′–P 122–124°. The published minimised model instead has α and ζ both trans at P4 (the state they
call high in energy), ε(t4) at +32° and C3′–O3′–P(G5) at 126°. Single-structure R6 hardly separates the models
(0.16–0.19, the fiber model lowest): it is made for ensembles, where the short excursions of a flexible duplex
count. A starting model in the NMR's junction state lets an arm start where the data say the junction is, which
the follow-up runs use.

### Follow-up runs (dl7_followup.mdatk.toml)

The first runs say the junction state of the NMR is under-populated in every arm, and their reweighting asks for
it 0.4–0.7 kcal/mol lower at P5. The follow-up project asks why, one question per arm, for 1.8 µs in all (the first
runs: 12 µs). Each arm is independent; disable the ones you don't need before writing the scripts.
`make_followup_plan.py` writes it.

| Arm | Start | Force field | Change | Length | Question |
|---|---|---|---|---|---|
| S21, S24 | builder model (NMR junction state) | OL21, OL24 | none | 3 × 50 ns | Does the force field hold the NMR state? |
| N21 | builder model | OL21 | NMR buffer: 285 mM Na⁺ (200 mM NaCl + 80 mM sodium phosphate, pH 6.0) | 3 × 50 ns | Does salt move the junction? |
| J21, J24 | paper's minimised duplex (arms A, B) | OL21, OL24 | k(1 + cos ζ) on ζ(t4) only, k 0.45 / 0.49 kcal/mol | 3 × 200 ns | Does a junction-only correction fix what it was not fitted to? |
| R21 | paper's minimised duplex (arm A) | OL21 | the 23 NOEs as upper-bound restraints | 3 × 50 ns | Which junction state does an ensemble held to the NOEs take? |

Choices behind them:

- **Stability (S).** The NPT equilibration is 1 ns instead of 10 ns, so that a fast decay of the starting state
  shows. The analysis cuts every replica into 10 blocks (`--blocks 10`): the junction states, t4 χ, the NOE
  scores and R6 per block.
- **NMR conditions (N).** Blommers et al. measured at 25 °C, the runs' 298 K, in 80 mM phosphate buffer at pH 6.0
  with 200 mM NaCl. At pH 6.0 the buffer is 94 % H₂PO₄⁻, about 85 mM Na⁺, so about 285 mM Na⁺ in all. The arm has
  285 mM NaCl, the phosphate anions as chloride; the first runs had 150 mM.
- **Junction correction (J).** One torsion term on ζ of t4 (C3′(4)–O3′(4)–P(5)–O5′(5)), added by ParmEd in the
  Amber build (*Extra ParmEd commands*: `addDihedral … k 1 0.0 1.2 2.0`). k(1 + cos ζ) lowers trans against
  gauche by 1.5 k. k is the reweighting's free-energy change at P5 over 1.5: −0.68 / 1.5 for OL21 and −0.73 / 1.5
  for OL24. The P5 trans state of arms A and B is mostly ζ(t4) trans (17–20 % ζ, 1–2 % α). The term is even in ζ,
  so it is the same for either hand. Checked with sander on the paper's OL21 system: with k = 0 every energy term
  is unchanged, so the 1-4 terms are not counted twice; with k = 0.45 only DIHED changes, by k(1 + cos ζ). It is
  fitted to t4's restraints in arms A and B, so the test is what it was not fitted to: the non-NOEs, the
  intensities, P4 and P6, χ and the sugars. The free-energy changes are lower bounds (the reweighting is limited
  by its effective sample), so k may be too small.
- **NOE restraints (R).** `noe_restraints.py` writes the 23 observed NOEs as upper-bound-only, flat-bottomed
  restraints (harmonic, 5 kcal/mol/Å², linear from 0.5 Å past the bound; the methyl an r⁻⁶ group) and keeps the
  terminal-pair restraints in the same DISANG file. The lower bounds are left out, since they are the questionable
  part of the data, and so are the non-NOEs, which are the test. The restraints are instantaneous: time-averaged
  restraints (DISAVE) are documented for sander, and the runs use pmemd.cuda (switch the arm to sander, with a
  `&wt type='DISAVE'` line in its stages' extra namelists, if your Amber's pmemd supports them or time allows), so
  the force constant is kept soft against loose bounds (NOEFIT + 25 %).

## Steps

1. ~~The NMR data~~: Blommers et al.'s Tables 3 and 4, transcribed (above).
2. `python3 validation/dl7/fetch_dl7.py`: the Zenodo archive, checked by sha256, into `validation/dl7/data/`.
3. Open `validation/dl7/dl7_validation.mdatk.toml`; set the steps' environments and the MD steps' cluster
   profile. ~~The mirror checks~~ have passed in development; they run again first.
4. Run the four arms × 3 replicas (minimisation through production).
5. The analysis step: first C against the paper (with `--h2-names topology` too), then A / B against C and the
   NMR data.
6. Write the result into this file and the README's L-DNA section.
