# Kinase self-assignment and score normalization trade-offs in AlphaFold Kinome across eukaryotes

**Code & Reproducibility Repository (`CDL-006`, v1.0)**
**Author:** Justin Sun (Independent Researcher, ORCID: `0009-0008-2077-3920`)
**License:** MIT (code and summary results). Source AlphaFold Kinome datasets are governed by EMBL-EBI / Google DeepMind `CC BY-NC 4.0` (non-commercial) and are not redistributed here.

## Overview

This repository provides a complete, proteome-wide methodological audit of the December 10, 2026 **AlphaFold Kinome (AFK)** release across all six eukaryotic species (`548,045` Ser/Thr phosphosites, `1,303` kinases, `154,683,151` pairwise predictions).

Key empirical findings verified across all 6 species and human reference benchmarks:

1. **Ubiquitous kinase self-assignment above family-level null models:** Across all six species, `high+very_high` phosphosites on kinase proteins are assigned to the host kinase at rank 1 (`Self-Top-1`) in `58.21%` to `87.30%` of sites, exceeding background-weighted within-family random assignment (`Null 3`) by `2.26x` to `4.74x` (protein-clustered bootstrap, `B=2,000`).
2. **Candidate-set size and fungal elevation:** Exact hypergeometric candidate-set size controls show that invertebrate zero-shot species (*C. elegans* `-9.79 pp`, *D. melanogaster* `-2.48 pp`) do not exhibit elevated `high+vh` self-assignment relative to size-matched human baselines, whereas both fungal species (*S. cerevisiae* `+7.26 pp`, *S. pombe* `+15.73 pp`) remain elevated. Elevated self-assignment in the two fungal species cannot be fully explained by candidate-set size alone, with confidence-tier selection contributing to the observed differences.
3. **Biological signal vs. high-confidence discrimination limit:** On human kinase sites cross-referenced against UniProtKB `by autocatalysis` annotations and OmniPath external kinase-substrate records (cleaned of `48` ambiguous mitochondrial `PDK1`/`PDK2` non-PDH rows), `Self-Top-1` rate increases monotonically with autophosphorylation evidence (`A-only: 85.05%`, `A∩B: 82.05%`, `B-only: 67.64%`, `Unlabeled: 58.16%`). However, within `high+vh` `Self-Top-1` sites (`A-only` `n=63` across `35` proteins vs. `B-only` `n=201` across `101` proteins), the raw self-vs-external margin `D = p_self - p_ext` yields protein-clustered AUROC `0.4694` (`95% CI [0.3416, 0.5654]`), indicating limited power to separate autophosphorylation from externally regulated sites using raw margin alone.
4. **External-only ETD threshold crossing with matched controls:** Excluding the self-kinase from human `high+vh` `Self-Top-1` sites (`n=2,167`, `ETD >= 2.25`) causes `49.84%` to fall below the original `2.25` threshold, compared to `41.53%` when removing the Top-1 kinase from ETD-bin-matched non-kinase `high+vh` sites (`+8.31 pp` excess drop; `0` unmatched bins).
5. **Normalization Pareto frontier and fixed-budget routing:** On the cleaned human OmniPath benchmark (`6,131` sites, `12,572` pairs, `193` kinases with `>=5` sites), strong post-hoc normalizations (`Z-score`, `Lift`, `Percentile`) reduce hub concentration (`Gini: 0.8571 -> 0.3326`) at the cost of substantial micro-level `Site Top-10` recall drops (`75.89% -> 49.29%` to `61.26%`). Mild prior dampening (`Logit λ=0.25` to `0.50`) improves macro kinase recall (`+0.76 pp` to `+1.10 pp`) with smaller micro-recall loss (`-1.17 pp` to `-3.08 pp`). On fixed-budget top-2 retrieval for externally regulated kinase sites (`n=367`), `Raw Top-2` (`45.23%`) outperforms unconditional `Dual-Track` (`40.87%`).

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
│   └── exp034_v1_release_gate_qa.json
├── scripts/
│   ├── run_exp020_local_null_and_dualtrack.py
│   ├── run_exp020b_omnipath_and_yeast_verdict.py
│   ├── run_exp028_to_030_reconciliation_size_and_nulls.py
│   ├── run_exp032_bucket_a_autophospho.py
│   ├── run_exp033_six_species_complete.py
│   ├── run_exp034_v1_release_gate_qa.py
│   └── make_publication_figures.py
├── LICENSE
├── README.md
└── requirements.txt
```

## Reproducing the Audit

1. Install Python dependencies (`numpy`, `scipy`):
   ```bash
   pip install -r requirements.txt
   ```
2. Obtain the official six-species AlphaFold Kinome CSV tables from EMBL-EBI AlphaFold DB (`CC BY-NC 4.0`), plus the human enzyme-substrate table from OmniPath and reviewed human kinase `MOD_RES` annotations from UniProtKB, and place them in `data/raw/` and `data/external/`.
3. Execute the audit scripts sequentially from the repository root (`run_exp020_local_null_and_dualtrack.py` through `run_exp034_v1_release_gate_qa.py`) and regenerate the publication vector figures via `python scripts/make_publication_figures.py`.

## Methodological Scope & Limitations (v1.0)

- Human OmniPath reference pairs (`6,131` cleaned sites) may partially overlap with AlphaFold Kinome supervised training data; OmniPath evaluations measure post-hoc ranking trade-offs rather than independent out-of-sample generalization.
- Mitochondrial `PDK1`/`PDK2` (`Q15118`/`Q15119`) alias confusion with `PDPK1` (`O15530`) in upstream curated databases (`48` excluded rows) does not alter any primary conclusion (`Site Top-10`: `75.97%` uncleaned vs. `75.89%` cleaned).
- Cross-species comparisons across six organisms cannot separate phylogenetic lineage, kinome family composition, phosphoproteome source, and species-specific ETD thresholds as independent causal factors.
