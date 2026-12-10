# Kinase self-assignment and score normalization trade-offs in AlphaFold Kinome across eukaryotes

**Code & Reproducibility Repository (`CDL-006`, `v1.0-rc1`)**
**Author:** Justin Sun (Independent Researcher, ORCID: `0009-0008-2077-3920`)
**License:** MIT (analysis scripts and aggregate summary metrics). Source AlphaFold Kinome datasets are governed by EMBL-EBI / Google DeepMind `CC BY-NC 4.0` (non-commercial), and upstream OmniPath/UniProt annotations retain their respective source licenses (including `CC BY-NC-SA` for PhosphoSitePlus entries). No raw per-site AFK score tables or redistributed OmniPath benchmark lists are included in this repository.

## Overview

This repository provides a complete, proteome-wide methodological audit of the December 10, 2026 **AlphaFold Kinome (AFK)** release across all six eukaryotic species (`548,045` Ser/Thr phosphosites, `1,303` kinases, `154,683,151` pairwise predictions), keyed by `(UniProt accession, TaxID, residue, position)`.

Key empirical findings verified across all 6 species and the cleaned human OmniPath benchmark (`6,131` sites, `12,572` kinase-site pairs, `193` kinases with `>=5` sites):

1. **Kinase self-assignment suppresses external regulators on kinase substrates:** Among `362` `high+vh` human kinase phosphosites (`152` proteins) with an annotated external kinase in cleaned OmniPath (`Bucket B`), AFK ranked the substrate kinase itself first in `64.09%` (`95% CI [56.48%, 70.91%]`), whereas an annotated external kinase ranked first in `19.06%` (`[14.15%, 24.71%]`). Separating external candidates into a dedicated track (`Dual-Track`) raised external Top-1 recall to `41.44%` (`[35.29%, 47.85%]`; gain `+22.38 pp`, `[+17.49, +27.51]`). Across all confidence tiers (`n=620` sites, `191` proteins), `Self-Top-1` was `69.03%` (`[63.28%, 74.58%]`), `Raw` external Top-1 was `14.52%` (`[10.99%, 18.32%]`), and `Dual-Track` reached `32.26%` (`[27.56%, 37.00%]`; gain `+17.74 pp`, `[+14.29, +21.47]`).
2. **External-only ETD threshold fragility exceeds matched Top-1 removal controls:** Excluding the self-kinase from human `high+vh` `Self-Top-1` sites (`n=2,167`, `314` proteins, `ETD >= 2.25`) moved `49.84%` below the original `2.25` threshold, exceeding ETD-bin-matched non-kinase `high+vh` sites (`41.53%`) by `+8.31 pp` (`95% CI [+7.11, +9.64]`, two-sample protein-clustered bootstrap, `B=2,000`) and ETD-bin-matched kinase `Ext-Top-1` sites (`41.94%`) by `+7.90 pp` (`[+5.61, +10.21]`).
3. **Score normalization dominance vs. logit shrinkage trade-off:** Relative to `Raw` (`Site Top-10: 75.89%`, `Macro Top-10: 44.11%`), `Z-score` (`61.26%` / `41.68%`), `Lift` (`58.18%` / `42.61%`), and `Percentile` (`49.29%` / `38.13%`) were strictly dominated on both site-level and kinase-macro accuracy. Only prior-shrunk `Logit` traded site-level recall for modest kinase-macro gains (`λ=0.10`: `75.55%` / `+0.61 pp [+0.12, +1.10]`; `λ=0.25`: `74.72%` / `+0.76 pp [+0.02, +1.48]`; `λ=0.50`: `72.81%` / `+1.09 pp [-0.04, +2.21]`).
4. **Upstream `PDK1`/`PDPK1` alias propagation into AFK predictions:** Cleaning `48` ambiguous mitochondrial `PDK1`/`PDK2` (`Q15118`/`Q15119`) non-PDH rows from OmniPath (`44` present in human AFK CSV) left aggregate benchmark metrics invariant (`<=0.1 pp`). Notably, `24/44` (`54.55%`) of these ambiguous pairs ranked in AFK Top-10, and all `10` retained sites that flipped from Top-10 hit to miss after cleaning were canonical `PDPK1` (`O15530`) AGC-kinase substrates (`AKT1/2/3`, `SGK1/3`, `PRKCE/Z`, `PKN1/2`, `PAK1`), where AFK ranked mitochondrial `Q15118` at `#2-#8` vs. true `O15530` at `#11-#57`, despite low proteome-wide correlation between `Q15118` and `O15530` (`Pearson r=0.1192`, `Spearman rho=0.2315`, Top-10 Jaccard `0.0182`, `n=211,888`).
5. **Cross-species self-assignment and autophosphorylation discrimination:** After adjusting for candidate-set size, residual self-assignment was highest in *S. pombe* under both tier definitions (`+9.93` and `+15.73 pp`). In *S. cerevisiae*, a positive residual appeared only in the `high+vh` subset (`+7.26` vs. `+0.64 pp`), indicating sensitivity to confidence-tier filtering. With six species, residuals cannot be attributed to lineage. Using strict experimental UniProt `ECO:0000269` autophosphorylation annotations (`n=205` in AFK) with cleaned OmniPath, `Self-Top-1` was `83.22%` (`124/149`) for `A-only` vs. `58.36%` (`5,404/9,260`) for `Unlabeled` (all autocatalysis `n=272`: `167/196 = 85.20%` vs. `58.19%`), but within `high+vh` `Self-Top-1` sites (`A-only` `47` sites/`24` proteins vs. `B-only` `210` sites/`105` proteins), raw margin `D` showed no evidence of discrimination (protein-clustered AUROC `0.5001`, `95% CI [0.3573, 0.5971]`).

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
│   └── Figure2_Normalization_Pareto_and_Controls.svg
├── results/
│   ├── exp020a_local_null_and_dualtrack.json
│   ├── exp020b_omnipath_and_yeast_verdict.json
│   ├── exp028_to_030_reconciliation_size_and_nulls.json
│   ├── exp032_bucket_a_autophospho.json
│   ├── exp033_six_species_complete.json
│   ├── exp034_v1_release_gate_qa.json
│   └── exp035_round4_blockers_and_cis.json
├── scripts/
│   ├── run_exp020_local_null_and_dualtrack.py
│   ├── run_exp020b_omnipath_and_yeast_verdict.py
│   ├── run_exp028_to_030_reconciliation_size_and_nulls.py
│   ├── run_exp032_bucket_a_autophospho.py
│   ├── run_exp033_six_species_complete.py
│   ├── run_exp034_v1_release_gate_qa.py
│   ├── run_exp035_round4_blockers_and_cis.py
│   └── make_publication_figures.py
├── LICENSE
├── README.md
└── requirements.txt
```

## Methodological Scope & Limitations (`v1.0-rc1`)

- Human OmniPath reference pairs (`6,131` cleaned sites) may partially overlap with AlphaFold Kinome supervised training data; OmniPath evaluations measure post-hoc ranking behaviour, not out-of-sample generalization.
- Absence of a UniProt autophosphorylation annotation on a `Bucket B` site does not exclude unannotated autophosphorylation; `Self-Top-1` on kinase substrates is reported as self-assignment rather than misassignment.
- Cross-species comparisons across six organisms cannot separate phylogenetic lineage, kinome family composition, phosphoproteome source, and species-specific ETD thresholds as independent causal factors.
