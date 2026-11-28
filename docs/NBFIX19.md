# NBfix19: the source of MDATK's Lennard-Jones pair values

The Amber build's *NBfix19* option (on by default, OL3 + CP only) changes three Lennard-Jones pairs of the
parm7 topology with ParmEd. This document records where the values come from. `tests/test_nbfix19.py` keeps the
table below and the ParmEd lines MDATK writes (`NBFIX19_LINES` and `lrna_pair_lines` in
`mdatk/workflows/amber.py`) identical.

## The values

| Pair (Amber atom types) | Interaction | Rmin (Å) | ε (kcal/mol) | OL3 value replaced |
|---|---|---|---|---|
| `H` – `NB`, `NC` | –NH···N– (amino / imino H to acceptor N) | 2.1 | 0.63 | 2.424 Å, 0.0517 kcal/mol |
| `HO` – `OR` (bridging phosphate O) | –OH···bO– | 3.03 | 0.01 | none: OL3 gives 2′-OH hydrogens no Lennard-Jones term |
| `HO` – `OP` (non-bridging phosphate O) | –OH···nbO– | 2.73 | 0.01 | none, as above |

Rmin is the pre-combined pair distance and ε the pair depth, as ParmEd's `changeLJPair` takes them.

## Source

Mlýnský V., Kührová P., Bussi G., Otyepka M., Šponer J., Banáš P. "From gHBfix to NBfix: Reweighting-Driven
Refinement of Hydrogen-Bond Interactions in RNA Force Fields". *J. Chem. Theory Comput.* 2026, 22(17),
9154–9166. doi:[10.1021/acs.jctc.6c00924](https://doi.org/10.1021/acs.jctc.6c00924). CC-BY 4.0.

The values are stated in the main text, section *Results and Discussion › Reweighting-Driven Reparameterization
of gHBfix19 into NBfix Terms*:

- "The best-performing parameters were found at R = 2.1 Å and ε = 0.63 kcal/mol, compared to the default OL3
  values of R = 2.424 Å and ε = 0.0517 kcal/mol." The pair is that "between H atoms of amino or imino groups
  (AMBER atom type H) and N acceptors capable of forming H-bonds (AMBER atom types NB and NC ...)".
- "R = 3.03 Å for the hydrogen/oxygen pair of –OH···bO– interaction" and "R = 2.73 Å for the hydrogen/oxygen
  pair of –OH···nbO– interaction", with "ε at a small but finite value of 0.01 kcal/mol".

The paper's Supporting Information also has a "ParmEd input file for the NBfix19 modification of the OL3CP FF".
MDATK's lines come from a ParmEd input whose comment block points to this paper (see *History*), and a web
search attributes `changeLJPair @%NB,NC @%H 2.1 0.63` to that Supporting Information. The PDF itself could not
be read here (see *Where and when the values were checked*), so the lines are checked against the main text's
values, not against that file.

These values replace the gHBfix19 potential of Kührová P., Mlýnský V., Zgarbová M., Krepl M., Bussi G., Best
R. B., Otyepka M., Šponer J., Banáš P., *J. Chem. Theory Comput.* 2019, 15, 3288–3305,
doi:[10.1021/acs.jctc.8b00955](https://doi.org/10.1021/acs.jctc.8b00955) (correction: *J. Chem. Theory
Comput.* 2020, 16, 818–819). That paper is the origin of gHBfix19 (+1.0 kcal/mol for –NH···N–, −0.5 kcal/mol
for –OH···bO– and –OH···nbO–), but not of these numbers. The NBfix values in its Supporting Information
(Table S4) are an earlier attempt and differ from these on every pair (read by the project's owner; not
re-checked here). The 2026 paper calls the direct mapping of the
original gHBfix work "only a proof of concept" and obtains the values above by reweighting scans over R
and ε.

## How MDATK applies them

- `addLJType @%NB,NC` first gives the acceptor nitrogens their own Lennard-Jones type, because NB / NC
  share theirs with other nitrogen types. The amino and imino hydrogens of A, C, G and U are type `H`, and
  the 2′-, 3′- and 5′-OH hydrogens are type `HO`.
- The phosphate oxygens are `OR` / `OP` with *CP parameters: Retyped library* (the default), which writes
  `RNA_CP.lib` and `frcmod.cp` (Steinbrecher, Latzer & Case, JCTC 2012). MDATK's base lines name `@%O2` /
  `@%OS` and are rewritten to `@%OP` / `@%OR`. With *Own frcmod file* they stay `@%O2` / `@%OS`.
- L-RNA: the bridging oxygens of the L-RNA library have their own type (`LD` by default), so
  `changeLJPair @%HO @%LD 3.03 0.01` is added. The base types are shared with D-RNA.
- DNA is kept out: its atoms of these types get Lennard-Jones types of their own before the pairs change
  (README, *Amber*).
- 0BPh (`H5` / `H4` – bridging O) is a separate modification (Mlýnský et al., JCTC 2023, 19, 8423–8433) and
  is not part of this table.

## Where and when the values were checked

- 2026-11-28: the PubMed Central copy of the article,
  [PMC13564359](https://pmc.ncbi.nlm.nih.gov/articles/PMC13564359): the citation line, the author list, the
  CC-BY 4.0 licence and the sentences quoted above, read verbatim.
- The Supporting Information PDF (`ct6c00924_si_001.pdf`) could not be read in full: the publisher's link
  answered 403, and PubMed Central's returned only its download page.

## History

- 0.0.2b: the three pairs and `addLJType @%NB,NC` were added with the values above, matching the reference
  protocol's ParmEd input. Its comment pointed to "Mlynsky V., Kuehrova P., Bussi G., Otyepka M., Sponer J.,
  and Banas P., 2026", but the citation list named only Kührová et al. 2019.
- 0.1.3: the values are unchanged. The citations (the build script's *Please cite* block and the project's
  citation list) name Mlýnský et al. 2026 first. The ParmEd comment gives its full reference, and this
  document records the source.
