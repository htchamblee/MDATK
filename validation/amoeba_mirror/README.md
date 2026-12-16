# AMOEBA mirror validation

MDATK runs L-RNA with AMOEBA on the D templates of `amoeba2018.xml`, with the L residue names kept. That is exact
only if every AMOEBA term is mirror-symmetric in the system a run actually uses. These two plans check that.

| Plan | What it runs | Passes when |
| --- | --- | --- |
| `mirror_check.mdatk.toml` (step 1) | An L duplex (10 bp, one G·U) built with hydrogens and solvated as a production run would be: AMOEBA03 water, 0.1 M NaCl plus two Mg²⁺, a truncated octahedron, PME multipoles, mutual polarisation. A short minimisation follows; `mirror_check.py` then runs on the setup state. | The energy of every force and all forces of the periodic system and its mirror image (x → −x, box mirrored) agree to 1e-8 relative on the Reference platform. |
| `mirror_compare.mdatk.toml` (step 2) | The same duplex as D and as L, three independent replicas of each (own ion placement and seeds). Each runs MDATK's AMOEBA stages without the helix-pair restraints, then a 20 ns production in 4 segments. `mirror_compare.py` reads every production frame. | After mapping L onto D (each torsion negated, so P becomes P + 180°, by the sign rules of Bao, Xu & Huang, *J. Chem. Theory Comput.* 2026, [10.1021/acs.jctc.6c01864](https://doi.org/10.1021/acs.jctc.6c01864)), the D/L Jensen–Shannon divergence of each of α, β, γ, δ, ε, ζ, χ and P is no larger than the largest divergence between two replicas of one hand. |

Open a project in MDATK, or regenerate both with `python3 validation/amoeba_mirror/make_plans.py` (`--check` plans
them without writing). Before writing the scripts, set:

* the **Environment** of the OpenMM steps (Python with OpenMM) and of the custom-script steps (OpenMM for step 1;
  MDAnalysis and numpy for step 2);
* the **cluster profile** of the OpenMM steps (they default to the CUDA platform, mixed precision).

Step 1 on the Reference platform takes about a minute per 10,000 atoms for the two evaluations. A larger box only
takes longer. To check your own L aptamer instead of the duplex, replace the builder with an Input file step (and
Add hydrogens if the structure has none).

Step 2 is about 120 ns of AMOEBA in total (6 × 20 ns). A stage runs *segments* runs of `nstlim` steps each, so the
production is 4 segments of 5,000,000 steps (5 ns at 1 fs). For 50 ns runs, give the production stage 10 segments
in every replica. Its report lists, per torsion, the D/L divergence, the replica scatter of each
hand, and the circular means, plus the C3′-endo/C2′-endo fractions. It warns when a run's residues do not have the
expected hand at C4′.

Both scripts exit with 0 when they pass and 1 when they fail, so a failed check stops the plan. Run output goes to
`MDATK_output/` next to the project files (ignored by git).

Checked in development: step 1 on a small box (8,251 atoms, 5 Å padding, CPU) gives a largest relative difference
of 9.3e-12; with the box left unmirrored it fails (vdW, multipoles, forces). `mirror_compare.py` passes exactly
mirrored synthetic ensembles and fails an "L" run that holds D coordinates
(`tests/test_amoeba_mirror_validation.py`).
