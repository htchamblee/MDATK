# Validation plan: an L-thymidine in a D-DNA duplex (DL7)

**Status:** planned, not run. **Written:** 2026-12-14, for MDATK 0.1.5.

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
  The NMR structure has about 150–185° (their Fig. S14; the NMR range is read off the figure's dashed lines).
- **Sugar puckers (their Table S5).** t4 is C2′-endo in every force field and in experiment (C36 99.5 %, OL21
  99.9 %, OL24 100 %, experiment 100 %). C12, on the partner strand, has C36 64.5 ± 6.7 %, OL21 96.0 ± 0.1 %,
  OL24 82.1 ± 2.2 %, experiment 78 %.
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

**Not in the archive: the NOE bounds.** They come from Blommers et al. 1994: the restraint table, the NOESY-derived
bounds (the paper says DL7's were fitted from the relaxation matrix of NOESY intensities), the NMR χ of t4 and the
puckers. The paper's Table S5 gives C12's 78 % C2′-endo and t4's 100 %. **The 1994 paper, or its tables, is the
one input still to obtain.**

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

## Protocol

As the paper's, on MDATK's *Amber · MD stages* (pmemd.cuda), with the settings each stage exposes:

| Stage (MDATK template) | What | Settings |
|---|---|---|
| min1, min2 | minimisation, heavy atoms restrained, then released | as the templates |
| heat | 200 ps NVT, Langevin γ = 1 ps⁻¹, 298 K, dt 1 fs, solute heavy atoms restrained 10 kcal/mol/Å² | `thermostat` langevin, `gamma_ln` 1, `temp0` 298, `dt` 0.001, `posres` on, `posres_wt` 10 |
| eq-free (NVT) | 400 ps NVT, dt 2 fs, restraints removed | `ensemble` nvt, `dt` 0.002, `shake` on (bonds to H) |
| eq-free (NPT) | 10 ns NPT, Monte Carlo barostat, 1 atm | `ensemble` npt, `barostat` mc, `pres0` 1 |
| prod | 3 × 1 µs NPT, frames every 40 ps (25,000 per replica) | `ntwx` 20000 at 2 fs; `segments` for the queue |

`temp0` (300 K), `cut` (10 Å) and `ntwx` (500) differ from the templates' defaults; set them in every stage.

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

MDATK has no torsion, pucker or NOE analysis of its own. Use cpptraj (`multidihedral`, `pucker`, `distance`) or
MDAnalysis on the dried production trajectories, with the conventions of the paper's SI (proof of the sign rules):

- **Torsions of an L residue** are the negated D torsions (φ′ = −φ). Report t4's raw values and compare with the
  NMR structure's t4, not with a D reference.
- **Pucker:** a pseudorotation phase P in 0 ± 90° is C3′-endo and 180 ± 90° C2′-endo; for an L residue both
  ranges shift by 180° (P′ = P ± 180°). Report C2′-endo fractions of t4 and C12 as their Table S5.
- **NOEs:** for each restraint pair, r_eff = ⟨r⁻⁶⟩^(−1/6) over the trajectory, with the 5–95 % range. Report:
  - the fraction of snapshots within the bounds;
  - the RMS violation (their Fig. 4);
  - separately, the NOEs involving t4, G3, G5, A11 and C12, where the arms differ.
  - Methyl protons (H71–H73 of thymines) as a sum over the three.
- **Proton names in an L residue:** before comparing, check that the NMR paper's H2′ / H2″ (and H5′ / H5″) of t4
  name the same protons as the topology's.
  - MDATK names them by their side: H2″ cis to O3′, as the mirrored templates give.
  - The paper's topology took its hydrogens from REDUCE, as DT.
  - A swapped pair would move t4's sugar NOEs by up to about 1.7 Å.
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

Two cautions. DL7 has one L residue in 14, so the paper's caution that D-residue parameters dominate such systems
applies. And the NOE bounds of DL7 are its own (derived differently from 1FV7's and 1FV8's), so absolute
satisfaction is less telling than the difference between arms.

## Steps

1. Obtain Blommers et al. 1994's NOE table, t4 torsions and puckers. Transcribe the bounds into a CSV (proton 1,
   proton 2, lower, upper) with the paper's page and table, as for other reference data in MDATK.
2. Download Zenodo record 22349124's `heterochiral_helix.zip` and check its sha256 against the one above.
3. Build arms A and B in RNAdo (or `mdatk workflow` with a project file), and run the mirror check of the real
   system; stop if it fails.
4. Run the four arms × 3 replicas (minimisation through production).
5. Analyse as above; first C against the paper, then A / B against C and against the NMR data.
6. Write the result into this file and the README's L-DNA section.
