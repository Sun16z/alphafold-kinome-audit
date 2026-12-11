# Future Research Roadmap (EXP-044 to EXP-048)

This roadmap documents five scoped, falsifiable follow-up studies designed to resolve mechanistic and prospective questions that remain non-identifiable from static post-hoc inspection of the December 10, 2026 AlphaFold Kinome (AFK) score matrices (`CDL-006 v2.2`).

## EXP-044: Cross-Species PDHK-Family Activation-Segment Audit
- **Research question:** Does the PDHK-family (`PDK1-4`, `BCKDK`) activation-segment enrichment observed in human (`23.89%` vs. `0.71%` on unannotated regions; `EXP-041`) replicate in mouse (supervised) and across the four zero-shot species (*C. elegans*, *D. melanogaster*, *S. cerevisiae*, *S. pombe*) where `PDK1`/`PDPK1` literature-alias contamination is absent or differently structured?
- **Design:** Map orthologous PDHK-family kinases (`PDK`/`PKP`/`BCKDK` orthologs) and canonical `Protein kinase` DFG/APE activation segments across all six AFK species, computing protein-clustered Top-10 rates and sibling co-ranking fractions in each species.
- **Falsification criterion:** If zero-shot invertebrates/fungi show the same activation-segment PDHK surge despite zero training examples from those species, the bias is predominantly structural/fold-driven rather than human-literature alias-driven.

## EXP-045: Per-Residue pLDDT, Disorder, and Solvent-Accessibility Stratification
- **Research question:** Do kinase self-assignment (`EXP-039`) and PDHK-family activation-segment enrichment (`EXP-041`) depend on local AlphaFoldDB structural confidence (`pLDDT`), predicted intrinsic disorder (`IUPred`/`AlphaFold-disorder`), or relative solvent accessibility (`RSA`)?
- **Design:** Join all `211,888` human AFK phosphosites to AlphaFoldDB v4 per-residue `pLDDT` and `DSSP` secondary-structure / `RSA` annotations, replacing the domain-level unannotated-region proxy in `EXP-041` with continuous structural covariates and multivariable logistic regression with substrate-protein-clustered standard errors.
- **Falsification criterion:** Distinguishes whether AFK self-assignment outside catalytic domains is concentrated in low-`pLDDT` disordered tails (homodimer/intramolecular proximity bias) versus structured accessory domains.

## EXP-046: Training-Set Overlap Stratification Against GPS 6.0 and Sugiyama et al.
- **Research question:** How much of AFK's self-assignment (`64.09%` in `Bucket B high+vh`) and `Dual-Track` external Top-1 gain (`+22.38 pp`) persists strictly on out-of-training phosphosites absent from GPS 6.0 and Sugiyama et al. (2019)?
- **Design:** Partition bidirectionally cleaned OmniPath `Bucket B` and non-kinase sites into `in_training_corpus` vs. `strictly_novel` (post-cutoff literature and non-GPS/non-Sugiyama entries) and re-evaluate `Raw`, `Dual-Track`, and `Kinase Library v1.2.0` (`EXP-043`) with protein-clustered CIs.
- **Falsification criterion:** Directly separates training-set memorization from true out-of-sample structural generalization on kinase-on-kinase cascades.

## EXP-047: Structural Co-Folding & Homodimer Control Audit (Narrowe & Elofsson 2026 Hypothesis)
- **Research question:** Does AFK's self-assignment reflect AlphaFold's elevated false-positive rate for homomeric/homodimer interfaces (Narrowe & Elofsson, *Protein Science* 2026, doi:10.1002/pro.70873) or Basu et al.'s phylogeny-aware negative sampling (excluding same-family kinases from training negatives)?
- **Design:** Compare AFK self-assignment rates across kinases stratified by (a) known physiological homodimerization status (UniProt/PDB `HOMODIMER` vs. obligate monomers), (b) family size / number of close paralogs excluded during negative sampling, and (c) direct AlphaFold3 / Boltz / Chai-1 kinase-substrate co-folding interface scores (`ipTM`, `PAE`) on a matched panel of catalytic vs. non-catalytic `Bucket B` sites.
- **Falsification criterion:** If self-assignment tracks paralog-family size and homodimerization propensity even on non-catalytic tails, it pinpoints the specific training/architectural mechanism.

## EXP-048: Prospective Biochemical & Phosphoproteomic Benchmark of `Dual-Track` and Context-Aware PDHK Flagging
- **Research question:** Do `Dual-Track` separation and context-aware PDHK-family flagging improve experimental hit rates in prospective kinase-perturbation phosphoproteomics (e.g., selective `PDPK1`, `AKT`, `MAPK`, and `BCKDK` inhibitor time-courses)?
- **Design:** Pre-register top-1 and top-3 candidate-kinase nominations under `Raw AFK`, `Dual-Track`, `Dual-Track + Context-Aware PDHK Flagging`, and `Kinase Library v1.2.0` across independent perturbation cohorts (including renal cell carcinoma and metabolic models where noncanonical `BCKDK` is active vs. inactive).
- **Falsification criterion:** Quantifies real-world precision-recall trade-offs of the candidate-presentation guidelines proposed in `CDL-006 v2.2` before any automated pipeline deployment.
