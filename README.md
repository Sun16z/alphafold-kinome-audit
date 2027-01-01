# Kinase self-assignment and context-dependent PDHK-family ranking in AlphaFold Kinome

**CDL-006 · v2.3 · Revised preprint and software · 1 January 2027**

Chi Hsien Hsieh · Independent Researcher · [ORCID](https://orcid.org/0009-0008-2077-3920)

[Read the paper (PDF)](revisions/v2.3/manuscript/CDL006_v2.3.pdf) · [Release and downloads](https://github.com/Sun16z/alphafold-kinome-audit/releases/tag/v2.3) · [Analysis and reproducibility](revisions/v2.3/) · [Zenodo series](https://doi.org/10.5281/zenodo.25093360)

## Overview

At 362 high- or very-high-confidence human sites with an annotated external regulator, AlphaFold Kinome ranked the substrate kinase itself first at 232 sites (64.09%). Reading the first external entry recovered an annotated external regulator at 150 sites, compared with 69 for the first raw entry. These figures describe two reading rules applied to the same scores. Self-assignment alone cannot be interpreted as biological error.

![Coverage of external annotations under three reading rules](revisions/v2.3/figures/Figure1.svg)

Version 2.3 distinguishes this coverage difference from model performance. It also reports a reversal of the regional contrast across confidence strata, checks annotation discrimination under matched restrictions and updates confidence intervals for shared proteins. The study is a retrospective audit of a fixed release. Reference annotations can be incomplete and may overlap training data.

## How to cite

Please cite the version used in your study. Retain existing citations to v2.2 when reporting its results.

| Scope | Citation or permanent link |
|---|---|
| v2.3 · Revised preprint and accompanying code | [10.5281/zenodo.25870045](https://doi.org/10.5281/zenodo.25870045) · [GitHub v2.3](https://github.com/Sun16z/alphafold-kinome-audit/releases/tag/v2.3) |
| v2.2 · Original preprint and code | [10.5281/zenodo.25093361](https://doi.org/10.5281/zenodo.25093361) · [GitHub v2.2](https://github.com/Sun16z/alphafold-kinome-audit/releases/tag/v2.2) |
| All versions · Concept DOI | [10.5281/zenodo.25093360](https://doi.org/10.5281/zenodo.25093360) |

## Repository layout

The revised manuscript, figures, supplementary code, comparison report and statistics are in [revisions/v2.3](revisions/v2.3/). Its findings and interpretation supersede the v2.2 text where they differ. [The full v2.2 documentation](https://github.com/Sun16z/alphafold-kinome-audit/blob/v2.2/README.md) remains available.

The original top-level `manuscript/`, `figures/`, `scripts/`, `results/`, `docs/` and `data_manifest.json` are retained at their previous paths for earlier citations and reproducibility. Use the [v2.3 instructions](revisions/v2.3/README.md) for the updated analysis.

## License

The analysis software is distributed under the [MIT license](LICENSE). The original input data remain subject to their respective terms. No raw score matrices are redistributed.

<details>
<summary>Historical v2.2 documentation and reference tables</summary>

The sections below retain the earlier headings for existing links. They document the v2.2 snapshot. For updated uncertainty intervals and comparisons use [v2.3](revisions/v2.3/manuscript/CDL006_v2.3.pdf).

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

</details>
