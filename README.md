# Kinase self-assignment and context-dependent PDHK-family ranking in AlphaFold Kinome

**Code & Reproducibility Repository (`CDL-006`, `v2.2`)**
**Author:** Chi Hsien Hsieh (Independent Researcher, ORCID: `0009-0008-2077-3920`)
**License:** MIT (analysis scripts and aggregate summary metrics). Source AlphaFold Kinome datasets are governed by EMBL-EBI / Google DeepMind `CC BY-NC 4.0` (non-commercial), `kinase-library==1.2.0` is governed by `CC BY-NC-SA 3.0 Unported`, and upstream OmniPath/UniProt/Kinase Library annotations retain their respective source licenses (including `CC BY-NC-SA` for PhosphoSitePlus entries). No raw per-site AFK score tables or redistributed OmniPath benchmark lists are included in this repository.

**TL;DR:** Across six eukaryotes (548,045 Ser/Thr phosphosites, 1,303 kinases), AlphaFold Kinome ranked the substrate kinase itself first on **64.09%** of high-confidence human benchmark sites with an annotated external kinase; separating external candidates into a dual track raised external Top-1 recall from **19.06% to 41.44%**. A PDK1/PDPK1 alias-propagation pattern places mitochondrial Q15118 at ranks #2–#8 on canonical PDPK1 substrates while true PDPK1 (O15530) falls to #11–#57.

![Six-species self-assignment and autophosphorylation summary](figures/Figure1_SixSpecies_and_Autophospho.svg)

## Overview

This repository provides an independent, proteome-wide methodological audit of the December 10, 2026 **AlphaFold Kinome (AFK)** release (Basu et al., 2026, Google DeepMind & The Francis Crick Institute, hosted via EMBL-EBI; official held-out human benchmark: `n=617` sites, `935` interactions, `MTKR=12.0` vs. Kinase Library `33.0` across `372` kinases and `31` on the `310`-kinase PSSM-covered subset) across all six eukaryotic species (`548,045` Ser/Thr phosphosites, `1,303` kinases, `154,683,151` pairwise predictions), keyed by `(UniProt accession, TaxID, residue, position)`.

Key empirical findings verified across all 6 species, the bidirectionally cleaned human OmniPath benchmark (`6,131` sites, `12,569` kinase-site pairs, `193` kinases with `>=5` sites), UniProt catalytic-domain coordinates, HGNC nomenclature tables, Johnson et al. (2023) Ser/Thr PSSMs (`EXP-040`), and the official `kinase-library==1.2.0` Ser/Thr PSSM baseline (`EXP-043`):

1. **Kinase self-assignment suppresses external regulators across both catalytic and non-catalytic regions (`EXP-035`, `EXP-039`, `EXP-040`, `EXP-043`):**
   - Among `362` `high+vh` human kinase phosphosites (`152` proteins) with an annotated external kinase in cleaned OmniPath (`Bucket B`), AFK ranked the substrate kinase itself first in `64.09%` (`95% CI [56.48%, 70.91%]`), whereas an annotated external kinase ranked first in `19.06%` (`[14.15%, 24.71%]`). Separating external candidates into a dedicated track (`Dual-Track`) raised single-slot external Top-1 recall to `41.44%` (`[35.29%, 47.85%]`; gain `+22.38 pp`, `[+17.49, +27.51]`; equal-budget two-slot `Raw Top-2` reaches `45.86%`, `+4.42 pp [+2.19, +7.17]`). Across all confidence tiers (`n=620` sites, `191` proteins), `Self-Top-1` was `69.03%` (`[63.13%, 74.57%]`), `Raw` external Top-1 was `14.52%` (`[10.99%, 18.31%]`), and `Dual-Track` reached `32.26%` (`[27.80%, 37.02%]`; gain `+17.74 pp`, `[+14.29, +21.32]`).
   - **Not confined to catalytic domains (`EXP-039`):** Stratifying by UniProt reviewed catalytic domains (`371/372` kinases annotated) showed that on `Bucket B` (`high+vh`), external-regulator suppression was stronger outside catalytic domains (`n=249`, `109` proteins: `Self-Top-1 70.28% [60.66%, 78.78%]`, `Raw ext Top-1 12.45%`, `Dual-Track 35.34%`, gain `+22.89 pp [+16.60, +28.76]`) than inside (`n=113`, `80` proteins: `Self-Top-1 50.44%`, `Raw ext Top-1 33.63%`, `Dual-Track 54.87%`, gain `+21.24 pp [+12.61, +30.56]`), whereas unconditioned `Bucket B all_tiers` was nearly uniform (`68.23%` inside vs. `69.39%` outside).
   - **Specific to AFK vs. official Kinase Library v1.2.0 PSSMs (`EXP-043`, `EXP-040`):** Head-to-head on the exact official `K_official = 310` overlap with `kinase-library==1.2.0` (`+S/T` favourability factor, verified to `max_abs_diff = 0.0` against `kl.Substrate.score(pp=False, st_fav=True)` and `.percentile()`), `Bucket B` (`high+vh`, `n=338`, `140` proteins) showed AFK `Self-Top-1 = 65.09% [57.10%, 72.37%]` versus `0.59% [0.00%, 1.55%]` for KL v1.2.0 Raw (`+64.50 pp [56.44, 71.96]`, `110x` higher in AFK), with equal-post-processing `Dual-Track` lifting AFK external Top-1 (`42.31%`) far above KL v1.2.0 Raw (`10.65%`; `+31.66 pp [26.09, 37.82]`), official Ochoa `82,735`-site percentiles (`5.33%`; `+36.98 pp [31.13, 43.18]`), and empirical `9,977`-site kinase percentiles (`8.88%`; `+33.43 pp [27.59, 40.00]`). Unconditioned `all_tiers` (`n=577`, `174` proteins) confirmed the same gap (`Self-Top-1 69.67%` vs. `0.69%`, `+68.98 pp [62.76, 74.96]`; Equal `Dual-Track 32.41%` vs. `10.75%` KL Raw [`+21.66 pp`] and `6.93%` Ochoa `%ile` [`+25.48 pp`]). Isolating the S/T favourability term on fixed `K_common = 302` (`EXP-043` Part A) shifted KL Raw `Self-Top-1` by `-0.59 pp` (`high+vh`) / `-0.18 pp` (`all_tiers`) and improved `T`-site external Top-1 while leaving all conclusions intact. Legacy `EXP-040` (`K_common = 302`) is preserved unmodified.
2. **External-only ETD threshold fragility exceeds matched Top-1 removal controls (`EXP-034`, `EXP-035`):** Excluding the self-kinase from human `high+vh` `Self-Top-1` sites (`n=2,167`, `314` proteins, `ETD >= 2.25`) moved `49.84%` below the `2.25` threshold, exceeding ETD-bin-matched non-kinase `high+vh` sites (`41.53%`) by `+8.31 pp [7.11, 9.64]` and ETD-bin-matched kinase `Ext-Top-1` sites (`41.94%`) by `+7.90 pp [5.61, 10.21]` (unmatched non-kinase: `43.27%`).
3. **Score normalization dominance, modest logit shrinkage, and tie-breaking invariance (`EXP-035`, `EXP-039`):** Relative to `Raw` (`Site Top-10: 75.89%`, `Macro Top-10: 44.12%`), `Z-score` (`61.26%` / `41.68%`), `Lift` (`58.18%` / `42.62%`), and `Percentile` (`49.29%` / `38.14%`) were strictly dominated on both site-level and kinase-macro accuracy. Evaluating Basu et al. (2026, p. 22, Eq. 1) conservative worst-case tie-breaking vs. strict `>` yielded `0` Top-10 flips across all `12,569` cleaned OmniPath pairs (`delta = 0.0000 pp` on AFK).
4. **Context-dependent PDHK-family (`PDK1-4`, `BCKDK`) activation-segment enrichment, noncanonical `BCKDK` literature audit, and HGNC alias scan (`EXP-036`, `EXP-037`, `EXP-038`, `EXP-041`, `EXP-042`):**
   - PDHK-family mean Top-10 rate across all `211,888` human sites (`EXP-041`) peaks inside kinase activation segments (`23.89% [20.86%, 27.11%]`, `n=627` / `219` proteins) and drops to `0.71% [0.48%, 0.99%]` (`n=7,503` / `328` proteins; strict paired `204`-protein contrast `+22.87 pp [19.77, 25.80]`), near the non-kinase baseline (`0.43% [0.41%, 0.46%]`). Supplementary subdivision of `Other annotated domains` (`n=770`, `4.65%`) separates `710` accessory-domain sites (`4.28% [3.01%, 5.88%]`) from `60` atypical catalytic-domain sites (`9.00% [3.66%, 20.01%]`).
   - `EXP-042` shows that while peer-reviewed studies document cytosolic `BCKDK` activity in specific contexts (`AKT1 T308/S473` in RCC, Tian et al., 2025; `MEK1 S221/S222`, Xue et al., 2017; `ACLY S455`, White et al., 2018), AFK misses `BCKDK` on `AKT1 S473` (`#27`), `MEK1 S218/S222` (`#36/#25`), `ACLY S455` (`#95`), and canonical `BCKDHA S337/S347` (`#45/#38`), while `96.05%` (`73/76`, `[91.43%, 100.00%]`) of activation-segment `BCKDK` Top-10 hits co-rank with `>=1` `PDK1-4` sibling versus `23.80%` (`99/416`, `[19.06%, 30.19%]`) outside activation segments (`+72.25 pp [64.43, 78.69]`; `4.04x [3.17, 5.07]`).
5. **Cross-species self-assignment and autophosphorylation discrimination (`EXP-033`, `EXP-035`, `EXP-039`):** Candidate-set-adjusted self-assignment residuals were highest in *S. pombe* (`+15.73 pp` `high+vh`, `+9.93 pp` all-tier). On `high+vh` sites, raw score margin `D(s)` separated strict UniProt `ECO:0000269` `A-only` from `B-only` inside catalytic domains (`AUROC 0.7837 [0.7023, 0.8638]`) but dropped to chance outside (`0.5509 [0.3152, 0.6982]`).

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
├── docs/
│   ├── FUTURE_RESEARCH.md
│   └── RELEASE_AUDIT_v22.md
├── figures/
│   ├── Figure1_SixSpecies_and_Autophospho.svg
│   ├── Figure2_Normalization_Pareto_and_Controls.svg
│   ├── Figure3_Domain_Stratification_and_CrossModel_PSSM.svg
│   └── Figure4_PDHK_Family_and_Regional_Patterns.svg
├── manuscript/
│   ├── CDL006_AFK_Audit_bioRxiv_v1.md
│   ├── CDL006_AFK_Audit_bioRxiv_v1.html
│   └── CDL006_AFK_Audit_bioRxiv_v2.2.pdf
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
│   ├── exp042_noncanonical_pdhk_literature_audit.json
│   ├── exp043_official_pssm_baseline_audit.json
│   └── release_gate_v22.json
├── scripts/
│   ├── paths_config.py
│   ├── preflight_check.py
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
│   ├── run_exp043_official_pssm_baseline_audit.py
│   ├── make_publication_figures.py
│   ├── build_biorxiv_html.py
│   └── validate_release_v22.py
├── data_manifest.json
├── LICENSE
├── README.md
└── requirements.txt
```

## Portable Reproduction & Preflight Verification

All scripts use `scripts/paths_config.py` and respect environment variables `AFK_AUDIT_ROOT`, `AFK_DATA_ROOT`, `AFK_RESULTS_ROOT`, and `AFK_FIGURES_ROOT` with zero hardcoded personal paths and zero writes outside the repository.

1. **Regenerate all figures, HTML, and PDF from locked JSON results (zero raw data needed):**

```bash
python3 scripts/make_publication_figures.py
python3 scripts/build_biorxiv_html.py
python3 -m weasyprint manuscript/CDL006_AFK_Audit_bioRxiv_v1.html manuscript/CDL006_AFK_Audit_bioRxiv_v2.2.pdf
```

2. **Verify all 17 raw data files against `data_manifest.json` before end-to-end re-execution:**

```bash
AFK_DATA_ROOT=/path/to/data python3 scripts/preflight_check.py --verify-sha
```

3. **Run the full v2.2 release gate validator:**

```bash
python3 scripts/validate_release_v22.py
```

## Methodological Scope & Limitations (`v2.2`)

- Human OmniPath reference pairs (`6,131` cleaned sites) may partially overlap with AlphaFold Kinome supervised training data (GPS 6.0 and Sugiyama et al.; Basu et al., 2026); OmniPath evaluations measure post-hoc ranking behavior rather than out-of-sample generalization.
- Absence of a UniProt autophosphorylation annotation on a `Bucket B` site does not exclude unannotated autophosphorylation; `Self-Top-1` on kinase substrates is reported neutrally as self-assignment rather than misassignment.
- Because AFK's model weights and supervised training labels are closed, both the underlying structural/training-data driver of PDHK-family activation-segment enrichment and the residual excess of `Q15118` over its clean PDHK siblings (`+17` to `+20 pp`) remain `Non-identifiable` (scoped follow-up hypotheses in `docs/FUTURE_RESEARCH.md`).
- In `EXP-041`, activation segments were parsed via conserved DFG/APE sequence rules (`294/355` canonical protein kinases resolved; `61` unresolved kinases isolated in a separate stratum at `8.20%`), and unannotated regions serve as a domain-level proxy for flexibility rather than per-residue pLDDT or disorder scores.
- Cross-species comparisons across six organisms cannot separate phylogenetic lineage, kinome family composition, phosphoproteome source, and species-specific ETD thresholds as independent causal factors.

## References

- Basu S et al. (2026). *Structure-based prediction of kinase signalling across evolution.* Google DeepMind & The Francis Crick Institute AlphaFold Kinome preprint (hosted via EMBL-EBI; released Dec 10, 2026; accessed Dec 10, 2026).
- Devedjiev Y, Steussy CN, Vassylyev DG (2007). Crystal structure of an asymmetric complex of pyruvate dehydrogenase kinase 3 with lipoyl domain 2 and its biological implications. *J. Mol. Biol.* 370(3):407-416. doi:10.1016/j.jmb.2007.04.083.
- Dutta R, Inouye M (2000). GHKL, an emergent ATPase/kinase superfamily. *Trends Biochem. Sci.* 25(1):24-28. doi:10.1016/s0968-0004(99)01503-0.
- Johnson JL, Yaron TM et al. (2023). An atlas of substrate specificities for the human serine/threonine kinome. *Nature* 613(7945):759-766. doi:10.1038/s41586-022-05575-3.
- Kociper B et al. (2026). Ambiguity of protein abbreviation PDK1: Error categorization and propagation analysis. *bioRxiv* 2025.12.01.691077v2. doi:10.64898/2025.12.01.691077.
- Machius M, Chuang JL, Wynn RM, Tomchick DR, Chuang DT (2001). Structure of rat BCKD kinase. *PNAS* 98(20):11218-11223. doi:10.1073/pnas.201220098.
- Narrowe S, Elofsson A (2026). Reliable identification of homodimers using AlphaFold. *Protein Science* 35(12):e70873. doi:10.1002/pro.70873. PMID:43006717. PMCID:PMC13749628.
- Tian Q et al. (2025). Branched-Chain alpha Keto-Acid Dehydrogenase Kinase-Mediated AKT Phosphorylation Promotes RCC Tumorigenesis and Drug Resistance. *Advanced Science* 12(40):e11081. doi:10.1002/advs.202411081. PMID:40789057. PMCID:PMC12561327.
- White PJ et al. (2018). The BCKDH Kinase and Phosphatase Integrate BCAA and Lipid Metabolism via Regulation of ATP-Citrate Lyase. *Cell Metabolism* 27(6):1281-1293.e7. doi:10.1016/j.cmet.2018.04.015. PMID:29779826. PMCID:PMC5990471.
- Xue P et al. (2017). BCKDK of BCAA Catabolism Cross-talking With the MAPK Pathway Promotes Tumorigenesis of Colorectal Cancer. *EBioMedicine* 20:50-60. doi:10.1016/j.ebiom.2017.05.001. PMID:28501528. PMCID:PMC5478211.

## How to cite

Chi Hsien Hsieh. *Kinase self-assignment and context-dependent PDHK-family ranking in AlphaFold Kinome* (`CDL-006`, `v2.2`). GitHub repository: https://github.com/Sun16z/alphafold-kinome-audit — see `CITATION.cff` for machine-readable metadata.
