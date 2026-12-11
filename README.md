# Kinase self-assignment and context-dependent PDHK-family ranking in AlphaFold Kinome

**Code & Reproducibility Repository (`CDL-006`, `v2.1`)**
**Author:** Justin Sun (Independent Researcher, ORCID: `0009-0008-2077-3920`)
**License:** MIT (analysis scripts and aggregate summary metrics). Source AlphaFold Kinome datasets are governed by EMBL-EBI / Google DeepMind `CC BY-NC 4.0` (non-commercial), and upstream OmniPath/UniProt/Kinase Library annotations retain their respective source licenses (including `CC BY-NC-SA` for PhosphoSitePlus entries). No raw per-site AFK score tables or redistributed OmniPath benchmark lists are included in this repository.

## Overview

This repository provides an independent, proteome-wide methodological audit of the December 10, 2026 **AlphaFold Kinome (AFK)** release (Basu et al., 2026; official held-out human benchmark: `n=617` sites, `935` interactions, `MTKR=12.0` vs. Kinase Library `33.0`, Table 1 p. 12) across all six eukaryotic species (`548,045` Ser/Thr phosphosites, `1,303` kinases, `154,683,151` pairwise predictions), keyed by `(UniProt accession, TaxID, residue, position)`.

Key empirical findings verified across all 6 species, the bidirectionally cleaned human OmniPath benchmark (`6,131` sites, `12,569` kinase-site pairs, `193` kinases with `>=5` sites), UniProt catalytic-domain coordinates, HGNC nomenclature tables, and Johnson et al. (2023) Ser/Thr PSSMs:

1. **Kinase self-assignment suppresses external regulators across both catalytic and non-catalytic regions (`EXP-035`, `EXP-039`, `EXP-040`):**
   - Among `362` `high+vh` human kinase phosphosites (`152` proteins) with an annotated external kinase in cleaned OmniPath (`Bucket B`), AFK ranked the substrate kinase itself first in `64.09%` (`95% CI [56.48%, 70.91%]`), whereas an annotated external kinase ranked first in `19.06%` (`[14.15%, 24.71%]`). Separating external candidates into a dedicated track (`Dual-Track`) raised single-slot external Top-1 recall to `41.44%` (`[35.29%, 47.85%]`; gain `+22.38 pp`, `[+17.49, +27.51]`; equal-budget two-slot `Raw Top-2` reaches `45.86%`, `+4.42 pp [+2.19, +7.17]`). Across all confidence tiers (`n=620` sites, `191` proteins), `Self-Top-1` was `69.03%` (`[63.13%, 74.57%]`), `Raw` external Top-1 was `14.52%` (`[10.99%, 18.31%]`), and `Dual-Track` reached `32.26%` (`[27.80%, 37.02%]`; gain `+17.74 pp`, `[+14.29, +21.32]`).
   - **Not confined to catalytic domains (`EXP-039`):** Stratifying by UniProt reviewed catalytic domains (`371/372` kinases annotated) showed that across all `high+vh` human kinase sites, `Self-Top-1` was `79.75%` (`[75.58%, 83.95%]`, `n=652`) inside catalytic domains and remained `60.07%` (`[55.27%, 65.25%]`, `n=2,742`) outside catalytic domains. On `Bucket B` (`high+vh`), external-regulator suppression was stronger outside catalytic domains (`n=249`, `109` proteins: `Self-Top-1 70.28% [60.66%, 78.78%]`, `Raw ext Top-1 12.45%`, `Dual-Track 35.34%`, gain `+22.89 pp [+16.60, +28.76]`) than inside (`n=113`, `80` proteins: `Self-Top-1 50.44%`, `Raw ext Top-1 33.63%`, `Dual-Track 54.87%`, gain `+21.24 pp [+12.61, +30.56]`), whereas unconditioned `Bucket B all_tiers` was nearly uniform (`68.23%` inside vs. `69.39%` outside).
   - **Specific to AFK vs. sequence-motif PSSMs (`EXP-040`):** Head-to-head on the exact `K_common=302` human Ser/Thr kinase overlap with The Kinase Library (Johnson et al., *Nature* 2023, Supplementary Table 2; `302/303` mapped 1-to-1, excluding non-AFK `FAM20C`), `Bucket B` (`high+vh`, `n=338` sites, `140` proteins) showed AFK `Self-Top-1 = 65.09%` (`[57.10%, 72.37%]`) versus `1.18%` (`[0.27%, 2.50%]`) for raw PSSM log2 scores and `1.18%` (`[0.27%, 2.49%]`) for per-kinase percentile PSSMs (paired difference `+63.91 pp [+55.95, +71.43]`). The unconditioned `all_tiers` comparison (`n=577` sites, `174` proteins) confirmed the same gap (`69.67%` vs. `1.04%`, `+68.63 pp [+62.41, +74.56]`), with equal-post-processing `Dual-Track` lifting AFK external Top-1 (`42.31%` high+vh / `32.41%` all-tier) far above PSSM `Dual-Track` percentiles (`7.69%` / `7.28%`; `+34.62 pp` / `+25.13 pp`). Zero of the `52/10,029` (`0.52%`) background central-residue mismatches entered `Bucket B`, and restricting the percentile background to the `9,977` exact matches left all contrasts invariant within `0.17 pp`.
2. **External-only ETD threshold fragility exceeds matched Top-1 removal controls (`EXP-035`):** Excluding the self-kinase from human `high+vh` `Self-Top-1` sites (`n=2,167`, `314` proteins, `ETD >= 2.25`) moved `49.84%` below the original `2.25` threshold, exceeding ETD-bin-matched non-kinase `high+vh` sites (`41.53%`) by `+8.31 pp` (`95% CI [+7.11, +9.64]`, two-sample protein-clustered bootstrap, `B=2,000`) and ETD-bin-matched kinase `Ext-Top-1` sites (`41.94%`) by `+7.90 pp` (`[+5.61, +10.21]`).
3. **Score normalization dominance, modest logit shrinkage, and tie-breaking invariance (`EXP-035`, `EXP-039`):** Relative to `Raw` (`Site Top-10: 75.89%`, `Macro Top-10: 44.12%`), `Z-score` (`61.26%` / `41.68%`), `Lift` (`58.18%` / `42.62%`), and `Percentile` (`49.29%` / `38.14%`) were strictly dominated on both site-level and kinase-macro accuracy. Prior-shrunk `Logit` yielded only small macro gains at low `lambda` (`lambda=0.10`: `75.55%` / `+0.61 pp [+0.12, +1.10]`; `lambda=0.25`: `74.72%` / `+0.76 pp [+0.02, +1.48]`; `lambda=0.50`: `72.81%` / `+1.09 pp [-0.04, +2.21]`, crossing zero). Evaluating Basu et al. (2026) p. 22 Eq. 1 conservative worst-case tie-breaking (`1 + sum_{k'!=k} I[psi(k',s) >= psi(k,s)]`) vs. strict `>` across all `211,888` human sites (`0.0019%` Top-1 ties, `0.0038%` Top-10 boundary ties) produced `0` Top-10 flips across all `12,569` cleaned OmniPath pairs (`delta = 0.0000 pp` across Site/Pair/Macro Top-10 and `Bucket B`).
4. **Context-dependent PDHK-family (`PDK1-4`, `BCKDK`) activation-segment enrichment, noncanonical `BCKDK` literature audit, and HGNC alias scan (`EXP-036`, `EXP-037`, `EXP-038`, `EXP-041`, `EXP-042`):**
   - The underlying symbol collision between mitochondrial `PDK1` (`Q15118`) and cytoplasmic `PDPK1` (`O15530`) is previously documented in literature and reagent catalogs (Kociper et al., 2026, `bioRxiv 2025.12.01.691077v2`). Bidirectionally cleaning OmniPath (`48` forward mitochondrial `PDK1-4 -> non-PDH` rows plus `3` reverse `O15530 -> PDHA1 S232/S293/S300` rows) left `Raw` benchmark metrics invariant (`<=0.1 pp`).
   - **Inconsistent with alias contamination alone; kinase-domain activation-segment enrichment supported (`EXP-036`, `EXP-037`, `EXP-041`):** On alias-free `O15530` substrates (`n=31`, `15` proteins), the best mitochondrial PDK (`Q15118|Q15119`) still showed a `32.26%` (`95% CI [15.25%, 68.42%]`) Top-10 rate vs. `1.44%` proteome-wide background (`EXP-036`; excluding `MAPT` narrows the alias-vs-control contrast to `+10.00 pp [-24.04, +40.72]`). Using non-colliding structural siblings (`PDK3`/`Q15120`, `PDK4`/`Q16654`, `BCKDK`/`O14874`) across all `211,888` human sites (`EXP-037`), clean siblings reached high Top-10 rates on AGC activation loops (`n=130` sites / `42` proteins): `PDK3` `45.38% [35.92%, 53.96%]`, `PDK4` `46.92% [38.57%, 54.31%]`, `BCKDK` `28.46% [21.90%, 35.61%]`, and `PDK1` `57.69% [48.44%, 65.87%]`, all exceeding canonical `PDPK1` (`24.62% [15.22%, 35.82%]`). Stratifying all `211,888` human sites by structural class (`EXP-041`) showed that PDHK-family mean Top-10 rate is **concentrated in kinase domains, particularly activation segments** (`23.89% [20.86%, 27.11%]`, `n=627` / `219` proteins; other kinase-domain positions `6.89% [5.73%, 8.12%]`, `n=824` / `218` proteins) while dropping to `0.71% [0.48%, 0.99%]` (`n=7,503` / `328` proteins; overall contrast `+23.18 pp [20.22, 26.37]`; strict paired `204`-protein contrast `+22.87 pp [19.77, 25.80]`), near the non-kinase baseline (`0.43% [0.41%, 0.46%]`, `n=201,859`).
   - **Noncanonical `BCKDK` literature & disjoint family co-ranking audit (`EXP-042`):** Peer-reviewed studies show cytosolic noncanonical `BCKDK` activity on `AKT1 T308/S473` (Tian et al., 2025), `MEK1 S221/S222` (Xue et al., 2017; CST #2338), and `ACLY S455` (White et al., 2018), meaning `BCKDK #3` on `AKT1 T308` cannot be blindly discarded as an error. However, `EXP-042` demonstrates that AFK misses `BCKDK` on `AKT1 S473` (`#27`), `MEK1 S218/S222` (`#36/#25`), `ACLY S455` (`#95`), and canonical `BCKDHA` (`#38-#45`), while **`96.05%` (`73/76`, `[91.43%, 100.00%]`) of activation-segment `BCKDK` Top-10 hits co-rank with `>=1` `PDK1-4` sibling** versus `23.80%` (`99/416`, `[19.06%, 30.19%]`) across the disjoint non-activation-segment proteome (`+72.25 pp [64.43, 78.69]`; `4.04x [3.17, 5.07]`). Practically, users querying kinase activation segments should **flag co-ranked PDHK-family clusters on a separate noncanonical track** rather than blindly filtering them out or allowing family co-ranking to displace canonical cytoplasmic regulators (`PDPK1 #28` on `AKT1 T308`).
   - A full 372-kinase HGNC + UniProt alias collision scan (`EXP-038`, `372/372` mapped) identified `23` colliding intra-AFK kinase pairs (`15` sharing OmniPath sites), of which only `3` crossed kinase groups: `PDPK1`/`PDK1` (`32` shared sites), `PAK1` (`Q13153`, STE) vs. `PKN1` (`Q16512`, AGC) via HGNC alias `PAK1` (`13` shared sites, `13/13` imported into `PKN1` via `ProtMapper`), and `AURKA`/`PKN2` via `STK7` (`1` site).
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
│   ├── Figure3_Domain_Stratification_and_CrossModel_PSSM.svg
│   └── Figure4_PDHK_Family_and_Double_Dissociation.svg
├── manuscript/
│   ├── CDL006_AFK_Audit_bioRxiv_v1.md
│   └── CDL006_AFK_Audit_bioRxiv_v1.html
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
│   ├── exp041_site_class_specificity.json
│   └── exp042_noncanonical_pdhk_literature_audit.json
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
│   ├── run_exp042_noncanonical_pdhk_literature_audit.py
│   ├── make_publication_figures.py
│   └── build_biorxiv_html.py
├── LICENSE
├── README.md
└── requirements.txt
```

## Reproduction & Data Layout

To regenerate all figures and the single-file bioRxiv HTML manuscript directly from the locked JSON results in `results/`:

```bash
python3 scripts/make_publication_figures.py
python3 scripts/build_biorxiv_html.py
```

To re-run end-to-end experiment scripts (`scripts/run_exp*.py`), place the raw AFK CSVs (`data/alphafold_kinome/`), OmniPath human enzsub (`data/omnipath_human_enzsub.tsv`), UniProt reviewed kinase tables (`data/uniprot_human_kinases_*.tsv`), HGNC complete set (`data/hgnc_complete_set.txt`), and Johnson et al. (2023) Supplementary Table 2 (`data/johnson2023_supp_table2.xlsx`) in the workspace data directory (SHA-256 digests listed in `manuscript/CDL006_AFK_Audit_bioRxiv_v1.md` Methods).

## Methodological Scope & Limitations (`v2.1`)

- Human OmniPath reference pairs (`6,131` cleaned sites) may partially overlap with AlphaFold Kinome supervised training data (GPS 6.0 and Sugiyama et al. self-training pairs; Basu et al., 2026, pp. 4, 11); OmniPath evaluations measure post-hoc ranking behavior rather than out-of-sample generalization.
- Absence of a UniProt autophosphorylation annotation on a `Bucket B` site does not exclude unannotated autophosphorylation; `Self-Top-1` on kinase substrates is reported as self-assignment rather than misassignment.
- Because AFK's model weights and supervised training labels are closed, both the underlying structural/training-data driver of PDHK-family activation-segment enrichment and the residual excess of `Q15118` over its clean PDHK siblings (`+17` to `+20 pp`) remain `Non-identifiable`.
- In `EXP-041`, activation segments were parsed via conserved DFG/APE sequence rules (`294/355` canonical protein kinases resolved; `61` unresolved kinases isolated in a separate stratum at `8.20%`), and unannotated regions serve as a domain-level proxy for flexibility rather than per-residue pLDDT or disorder scores.
- Cross-species comparisons across six organisms cannot separate phylogenetic lineage, kinome family composition, phosphoproteome source, and species-specific ETD thresholds as independent causal factors.

## References

- Basu S et al. (2026). *Structure-based prediction of kinase signalling across evolution.* Google DeepMind & EMBL-EBI AlphaFold Kinome preprint (released Dec 10, 2026; accessed Dec 10, 2026).
- Johnson JL, Yaron TM et al. (2023). An atlas of substrate specificities for the human serine/threonine kinome. *Nature* 613(7945):759-766. doi:10.1038/s41586-022-05575-3.
- Kociper B, Kastrin AN, Miš K, Garcia-Roves PM, Chibalin AV, Rustan AC, Gnaiger E, Dolinar K, Pollak S, Cestnik B, Kastrin A, Lavrač N, Koloski B, Pirkmajer S (2026). Ambiguity of protein abbreviation PDK1: Error categorization and propagation analysis. *bioRxiv* 2025.12.01.691077v2 (posted Aug 27, 2026; v1 posted Dec 3, 2025). doi:10.64898/2025.12.01.691077.
- Tian Q, Wang J, Li Q, Liu Y, Chen Y, Feng J, Lei ZN, Patel H, Cai CY, Xu Y, Quan C, Fei L, Xiao Z, Fang S, Lin T, Chen ZS, Liu Y, Zeng L, Pan Y (2025). Branched-Chain alpha Keto-Acid Dehydrogenase Kinase-Mediated AKT Phosphorylation Promotes RCC Tumorigenesis and Drug Resistance. *Advanced Science* 12(40):e11081. doi:10.1002/advs.202411081. PMID:40789057. PMCID:PMC12561327.
- White PJ, McGarrah RW, Grimsrud PA, Tso SC, Yang WH, Haldeman JM, Grenier-Larouche T, An J, Lapworth AL, Astapova I, Hannou SA, George T et al. (2018). The BCKDH Kinase and Phosphatase Integrate BCAA and Lipid Metabolism via Regulation of ATP-Citrate Lyase. *Cell Metabolism* 27(6):1281-1293.e7. doi:10.1016/j.cmet.2018.04.015. PMID:29779826. PMCID:PMC5990471.
- Xue P, Zeng F, Duan Q, Xiao J, Liu L, Yuan P, Fan L, Sun H, Malyarenko OS, Lu H, Xiu R, Liu S, Shao C, Zhang J, Yan W, Wang Z, Zheng J, Zhu F (2017). BCKDK of BCAA Catabolism Cross-talking With the MAPK Pathway Promotes Tumorigenesis of Colorectal Cancer. *EBioMedicine* 20:50-60. doi:10.1016/j.ebiom.2017.05.001. PMID:28501528. PMCID:PMC5478211.
