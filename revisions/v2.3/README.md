# CDL-006 · v2.3

Revised preprint. Start with the [12-page manuscript](manuscript/CDL006_v2.3.pdf). The HTML file embeds all four charts. The editable Markdown uses four figure placeholders expanded by the renderer.

The v2.2 input snapshot is immutable. Version 2.3 is distributed as an additive revision. See the [v2.3 release and citation](https://github.com/Sun16z/alphafold-kinome-audit/releases/tag/v2.3) and the [Zenodo series](https://doi.org/10.5281/zenodo.25093360). The original source, supplementary results, sensitivity analyses and preprint remain available at [the pinned GitHub revision](https://github.com/Sun16z/alphafold-kinome-audit/tree/faa63188958276c62b653aec788a4d1792ed1fe0) and [the original Zenodo deposit](https://doi.org/10.5281/zenodo.25093361).

## Interpretation

The primary endpoint is reference recovery at annotated human kinase sites. The main comparison describes two readings of the same scores. The point estimate cannot decrease when a self entry ineligible for this endpoint is skipped. The new contribution of this revision is an explicit decomposition of the observed gain, a complement-stratum check, matched conditioning for the AUROCs and shared-protein inference.

The v2.2 manuscript and its original analyses remain the source for ancillary topics. The v2.3 tables and figures take precedence for conditioning, contrasts and interpretation. See Sections 4, 6, 7 and 8 for the updated intervals. The versioned JSON in `results/recount.json` contains the revised estimates. Legacy variable names, including “equal_budget” and “disjoint”, identify historical results only.

## Reproduction scope

`results/replay.json` records the archived outputs checked, input digests, environment and exceptions. Legacy outputs are compared recursively, preserving array order. Only elapsed time, local path prefixes with the same filename, declared software versions and two removed internal editorial references are distinguished from research metrics. No point estimate, confidence interval or site count is excluded from comparison against the earlier programs. Updated uncertainty estimates are computed separately.

For a local replay, use the exact v2.2 source directory and the 17 licensed files listed in `docs/input_manifest_v22.json`. No raw input files are included. The local environment used Python 3.12 for the controller and EXP-043, and a separate Python interpreter for the other archived scripts and recount. See the version records in `results/replay.json` and the two dependency lists in `docs`. The controller verifies both the snapshot and the four Kinase Library package files. Reproduction expects a POSIX filesystem with symlinks, and an empty destination. Run without Python optimization.

```sh
export CDL_STATS_PYTHON=/absolute/path/to/statistics/python
python3.12 -B scripts/replay.py /path/to/v2.2 /path/to/data /path/to/empty-output
```

The script stages all legacy outputs in a disposable directory, including the second historical EXP-042 output. Data paths point only at the existing input directories. Recounting the human endpoints uses the archived identifier filters and structural definitions. Sharing these definitions is a limitation, and execution on the same snapshot does not establish external validity.

## Manuscript build

Render the Markdown with Python-Markdown 3.11.5. To print, use Node with playwright-core and set CHROMIUM_PATH to a compatible Chromium executable. The print script checks horizontal overflow and footer clearance before producing the PDF. Browser builds, fonts and timestamps can affect binary PDF output. A print comparison is separate from the statistical replay.

```sh
python3.12 scripts/render.py
node scripts/print.cjs
```

The software license is reproduced from v2.2. Rights to underlying datasets, manuscripts and external sources remain with their respective rights holders. No publication, repository push or correspondence is implied.
