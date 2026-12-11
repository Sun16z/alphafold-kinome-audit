# Kinase self-assignment and score normalization trade-offs in AlphaFold Kinome across eukaryotes

**Code & Reproducibility Repository (`CDL-006`, `v1.0`)**
**Author:** Justin Sun (Independent Researcher, ORCID: `0009-0008-2077-3920`)
**License:** MIT (analysis scripts and aggregate summary metrics). Source AlphaFold Kinome datasets are governed by EMBL-EBI / Google DeepMind `CC BY-NC 4.0` (non-commercial), and upstream OmniPath/UniProt/Kinase Library annotations retain their respective source licenses (including `CC BY-NC-SA` for PhosphoSitePlus entries). No raw per-site AFK score tables or redistributed OmniPath benchmark lists are included in this repository.

## Overview

This repository provides an independent, proteome-wide methodological audit of the December 10, 2026 **AlphaFold Kinome (AFK)** release (Basu et al., 2026; official held-out human benchmark: `n=617` sites, `935` interactions, `MTKR=12.0` vs. Kinase Library `33.0`, Table 1 p. 12) across all six eukaryotic species (`548,045` Ser/Thr phosphosites, `1,303` kinases, `154,683,151` pairwise predictions), keyed by `(UniProt accession, TaxID, residue, position)`.

Key empirical findings verified across all 6 species, the bidirectionally cleaned human OmniPath benchmark (`6,131` sites, `12,569` kinase-site pairs, `193` kinases with `>=5` sites), UniProt catalytic-domain coordinates, HGNC nomenclature tables, and Johnson et al. (2023) Ser/Thr PSSMs:

1. **Kinase self-assignment suppresses external regulators across both catalytic and non-catalytic regions (`EXP-035`, `EXP-039`, `EXP-040`):**
   - Among `362` `high+vh` human kinase phosphosites (`152` proteins) with an annotated external kinase in cleaned OmniPath (`Bucket B`), AFK ranked the substrate kinase itself first in `64.09%` (`95% CI [56.48%, 70.91%]`), whereas an annotated external kinase ranked first in `19.06%` (`[14.15%, 24.71%]`). Separating external candidates into a dedicated track (`Dual-Track`) raised external Top-1 recall to `41.44%` (`[35.29%, 47.85%]`; gain `+22.38 pp`, `[+17.49, +27.51]`). Across all confidence tiers (`n=620` sites, `191` proteins), `Self-Top-1` was `69.03%` (`[63.13%, 74.57%]`), `Raw` external Top-1 was `14.52%` (`[10.99%, 18.31%]`), and `Dual-Track` reached `32.26%` (`[27.80%, 37.02%]`; gain `+17.74 pp`, `[+14.29, +21.32]`).
   - **Not confined to catalytic domains (`EXP-039`):** Stratifying by UniProt reviewed catalytic domains (`371/372` kinases annotated) showed that across all `high+vh` human kinase sites, `Self-Top-1` was `79.75%` (`[75.58%, 83.95%]`, `n=652`) inside catalytic domains and remained `60.07%` (`[55.27%, 65.25%]`, `n=2,742`) outside catalytic domains. On `Bucket B` (`high+vh`), external-regulator suppression was even stronger outside catalytic domains (`n=249`, `109` proteins: `Self-Top-1 70.28% [60.66%, 78.78%]`, `Raw ext Top-1 12.45%`, `Dual-Track 35.34%`, gain `+22.89 pp [+16.60, +28.76]`) than inside (`n=113`, `80` proteins: `Self-Top-1 50.44%`, `Raw ext Top-1 33.63%`, `Dual-Track 54.87%`, gain `+21.24 pp [+12.61, +30.56]`).
   - **Specific to AFK vs. sequence-motif PSSMs (`EXP-040`):** Head-to-head on the exact `K_common=302` human Ser/Thr kinase overlap with The Kinase Library (Johnson et al., *Nature* 2023, Supplementary Table 2; `302/303` mapped 1-to-1, excluding non-AFK `FAM20C`), `Bucket B` (`high+vh`, `n=338` sites, `140` proteins) showed AFK `Self-Top-1 = 65.09%` (`[57.10%, 72.37%]`) versus `1.18%` (`[0.27%, 2.50%]`) for raw PSSM log2 scores and `1.18%` (`[0.27%, 2.49%]`) for per-kinase percentile PSSMs (paired difference `+63.91 pp [+55.95, +71.43]`). `Dual-Track` had negligible effect on PSSMs (`+0.30 pp` raw / `0.00 pp` percentile) but lifted AFK external Top-1 to `42.31%` (`[36.03%, 48.73%]`), outperforming PSSM percentiles (`7.69%`) by `+34.62 pp` (`[+28.57, +41.21]`).
2. **External-only ETD threshold fragility exceeds matched Top-1 removal controls (`EXP-035`):** Excluding the self-kinase from human `high+vh` `Self-Top-1` sites (`n=2,167`, `314` proteins, `ETD >= 2.25`) moved `49.84%` below the original `2.25` threshold, exceeding ETD-bin-matched non-kinase `high+vh` sites (`41.53%`) by `+8.31 pp` (`95% CI [+7.11, +9.64]`, two-sample protein-clustered bootstrap, `B=2,000`) and ETD-bin-matched kinase `Ext-Top-1` sites (`41.94%`) by `+7.90 pp` (`[+5.61, +10.21]`).
3. **Score normalization dominance, modest logit shrinkage, and tie-breaking invariance (`EXP-035`, `EXP-039`):** Relative to `Raw` (`Site Top-10: 75.89%`, `Macro Top-10: 44.12%`), `Z-score` (`61.26%` / `41.68%`), `Lift` (`58.18%` / `42.62%`), and `Percentile` (`49.29%` / `38.14%`) were strictly dominated on both site-level and kinase-macro accuracy. Prior-shrunk `Logit` yielded only small macro gains at low `lambda` (`lambda=0.10`: `75.55%` / `+0.61 pp [+0.12, +1.10]`; `lambda=0.25`: `74.72%` / `+0.76 pp [+0.02, +1.48]`; `lambda=0.50`: `72.81%` / `+1.09 pp [-0.04, +2.21]`, crossing zero). Evaluating Basu et al. (2026) p. 22 Eq. 1 conservative worst-case tie-breaking (`1 + sum_{k'!=k} I[psi(k',s) >= psi(k,s)]`) vs. strict `>` across all `211,888` human sites (`0.0019%` Top-1 ties, `0.0038%` Top-10 boundary ties) produced `0` Top-10 flips across all `12,569` cleaned OmniPath pairs (`delta = 0.0000 pp` across Site/Pair/Macro Top-10 and `Bucket B`).
4. **Mitochondrial PDHK-family (`PDK1-4`, `BCKDK`) over-ranking on kinase activation segments vs. OmniPath alias audit (`EXP-036`, `EXP-037`, `EXP-038`, `EXP-041`):**
   - The underlying symbol collision between mitochondrial `PDK1` (`Q15118`) and cytoplasmic `PDPK1` (`O15530`) is previously documented in literature and reagent catalogs (Kociper et al., 2025, `bioRxiv 2025.12.01.691077`). Bidirectionally cleaning OmniPath (`48` forward mitochondrial `PDK1-4 -> non-PDH` rows plus `3` reverse `O15530 -> PDHA1 S232/S293/S300` rows) left aggregate benchmark metrics invariant (`<=0.1 pp`).
   - **Alias-contamination hypothesis contradicted; kinase-domain activation-segment effect supported (`EXP-036`, `EXP-037`, `EXP-041`):** Alias-free `O15530` substrates (`n=31`, `15` proteins) still showed a `32.26%` (`95% CI [15.25%, 68.42%]`) mitochondrial-PDK Top-10 rate (`EXP-036`). Using non-colliding structural siblings of `Q15118` (`PDK3`/`Q15120`, `PDK4`/`Q16654`, `BCKDK`/`O14874`) across all `211,888` human sites (`EXP-037`), clean siblings surged ~80-100x over background on AGC activation loops (`n=130` sites / `42` proteins: `PDK3` `45.38%`, `PDK4` `46.92%`, `BCKDK` `28.46%`, `PDK1` `57.69% [48.4%, 65.9%]`, outranking canonical `PDPK1` `24.62%`; e.g., on `AKT1 T308`, all five mitochondrial PDHK kinases rank `#3-#14` ahead of `PDPK1` `#28`), and `Q15118`'s excess over siblings was comparable on AGC (`+17.4 pp [11.8, 23.6]`) and non-AGC (`+19.7 pp [16.0, 23.2]`, `n=497`) activation loops. Stratifying all `211,888` human sites by structural class (`EXP-041`) showed that PDHK-family mean Top-10 rate is **kinase-domain specific and concentrated in activation segments** (`23.89% [20.9%, 27.1%]`, `n=627`; other kinase-domain positions `6.89%`, `n=824`) while dropping to background on unannotated flexible regions of the **same** kinase proteins (`0.71% [0.48%, 0.99%]`, `n=7,503`; contrast `+23.18 pp [20.22, 26.37]`) and non-kinase substrates (`0.43%`, `n=201,859`). This yields a **double dissociation** with `EXP-039`: self-assignment is stronger *outside* catalytic domains (`70.28%` vs. `50.44%`), whereas PDHK-family over-ranking is confined *inside* kinase domains (activation segments) and vanishes outside. Practically, users nominating upstream kinases for kinase-domain / activation-segment sites should filter out the entire mitochondrial PDHK family (`PDK1-4`, `BCKDK`); filtering is unnecessary outside kinase domains.
   - A full 372-kinase HGNC + UniProt alias collision scan (`EXP-038`, `372/372` mapped) identified `23` colliding intra-AFK kinase pairs (`15` sharing OmniPath sites), of which only `3` crossed kinase groups: `PDPK1`/`PDK1` (`32` shared sites), `PAK1` (`Q13153`, STE) vs. `PKN1` (`Q16512`, AGC) via HGNC alias `PAK1` (`13` shared sites, `13/13` imported into `PKN1` via `ProtMapper`, flagged as a candidate secondary cross-group collision), and `AURKA`/`PKN2` via `STK7` (`1` site).
5. **Cross-species self-assignment and autophosphorylation discrimination (`EXP-033`, `EXP-035`, `EXP-039`):** After adjusting for candidate-set size, residual self-assignment was highest in *S. pombe* under both tier definitions (`+9.93` and `+15.73 pp`). In *S. cerevisiae*, a positive residual appeared only in the `high+vh` subset (`+7.26` vs. `+0.64 pp`), indicating sensitivity to confidence-tier filtering. Using strict experimental UniProt `ECO:0000269` autophosphorylation annotations (`n=205` in AFK) with cleaned OmniPath, `Self-Top-1` was `83.22%` (`124/149`) for `A-only` vs. `58.36%` (`5,404/9,260`) for `Unlabeled`. Within `high+vh` `Self-Top-1` sites overall, raw margin `D` showed no evidence of separating `A-only` from `B-only` (`AUROC 0.5001 [0.3573, 0.5971]`); stratified across all `high+vh` sites (`EXP-039`), `margin_D` separated `A-only` from `B-only` inside catalytic domains (`AUROC 0.7837 [0.7023, 0.8638]`, `n=24` vs. `99`) but dropped to chance outside catalytic domains (`AUROC 0.5509 [0.3152, 0.6982]`, `n=32` vs. `234`).

## Six-Species Executive Summary (`high+vh` Confidence Tier)

| Species | Training Status | Kinases | Total Sites | Gini (`hvh`) | `hvh` Self-Top-1 | Size Residual (`hvh`) | All-Tier Residual | `Null 3` Ratio | Paralog Gap | Drop `< High` ETD |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *H. sapiens* | Supervised | 372 | 211,888 | 0.8571 | 63.85% | 0.00 pp | 0.00 pp | 4.594x | +0.1696 | 49.84% |
| *M. musculus* | Supervised | 338 | 146,251 | 0.8483 | 69.28% | +4.87 pp | +1.32 pp | 4.738x | +0.1630 | 47.37% |
| *C. elegans* | Zero-shot (animal) | 191 | 23,369 | 0.8177 | 58.21% | -9.79 pp | -5.58 pp | 2.261x | +0.1908 | 69.60% |
| *D. melanogaster* | Zero-shot (animal) | 166 | 36,587 | 0.8184 | 66.43% | -2.48 pp | -10.82 pp | 2.372x | +0.4191 | 64.36% |
| *S. cerevisiae* | Zero-shot (fungus) | 127 | 95,917 | 0.7460 | 77.89% | +7.26 pp | +0.64 pp | 3.155x | +0.3115 | 67.68% |
| *S. pombe* | Zero-shot (fungus) | 109 | 34,033 | 0.7176 | 87.30% | +15.73 pp | +9.93 pp | 2.316x | +0.4766 | 78.45% |

## Repository Structure

```text
alphafold-kinome-audit/
├── figures/
│   ├── Figure1_SixSpecies_and_Autophospho.svg
│   ├── Figure2_Normalization_Pareto_and_Controls.svg
│   └── Figure3_Domain_Stratification_and_CrossModel_PSSM.svg
├── results/
│   ├── exp020a_local_null_and_dualtrack.json
│   ├── exp020b_omnipath_and_yeast_verdict.json
│   ├── exp028_to_030_reconciliation_size_and_nulls.json
│   ├── exp032_bucket_a_autophospho.json
│   ├── exp033_six_species_complete.json
│   ├── exp034_v1_release_gate_qa.json
│   ├── exp035_round4_blockers_and_cis.json
│   ├── exp036_pdk_alias_audit.json
│   ├── exp037_pdhk_family_agc_motif_control.json
│   ├── exp038_hgnc_alias_collision_audit.json
│   ├── exp039_domain_stratification_and_tie_invariance.json
│   ├── exp040_kinase_library_pssm_bucket_b.json
│   └── exp041_site_class_specificity.json
├── scripts/
│   ├── run_exp020_local_null_and_dualtrack.py
│   ├── run_exp020b_omnipath_and_yeast_verdict.py
│   ├── run_exp028_to_030_reconciliation_size_and_nulls.py
│   ├── run_exp032_bucket_a_autophospho.py
│   ├── run_exp033_six_species_complete.py
│   ├── run_exp034_v1_release_gate_qa.py
│   ├── run_exp035_round4_blockers_and_cis.py
│   ├── run_exp036_pdk_alias_audit.py
│   ├── run_exp037_pdhk_family_agc_motif_control.py
│   ├── run_exp038_hgnc_alias_collision_audit.py
│   ├── run_exp039_domain_stratification_and_tie_invariance.py
│   ├── run_exp040_kinase_library_pssm_bucket_b.py
│   ├── run_exp041_site_class_specificity.py
│   └── make_publication_figures.py
├── LICENSE
├── README.md
└── requirements.txt
```

## Methodological Scope & Limitations (`v1.0-rc2`)

- Human OmniPath reference pairs (`6,131` cleaned sites) may partially overlap with AlphaFold Kinome supervised training data (GPS 6.0 and Sugiyama et al. self-training pairs; Basu et al., 2026, pp. 4, 11); OmniPath evaluations measure post-hoc ranking behavior rather than out-of-sample generalization.
- Absence of a UniProt autophosphorylation annotation on a `Bucket B` site does not exclude unannotated autophosphorylation; `Self-Top-1` on kinase substrates is reported as self-assignment rather than misassignment.
- Cross-species comparisons across six organisms cannot separate phylogenetic lineage, kinome family composition, phosphoproteome source, and species-specific ETD thresholds as independent causal factors.

## References

- Basu S et al. (2026). *Structure-based prediction of kinase signalling across evolution.* Google DeepMind & EMBL-EBI preprint.
- Johnson JL, Yaron TM et al. (2023). An atlas of substrate specificities for the human serine/threonine kinome. *Nature* 613(7945):759–766. doi:10.1038/s41586-022-05575-3.
- Kociper B et al. (2025). PDK1: one abbreviation, two kinases, relentless confusion. *bioRxiv* 2025.12.01.691077. doi:10.64898/2025.12.01.691077.
