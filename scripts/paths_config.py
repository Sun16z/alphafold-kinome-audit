#!/usr/bin/env python3
"""
Portable path configuration for Sun16z/alphafold-kinome-audit (CDL-006 v2.2).

Environment variables (all optional; sensible defaults work from any checkout directory):
  AFK_AUDIT_ROOT    Root of the alphafold-kinome-audit repository (default: parent of scripts/).
  AFK_DATA_ROOT     Root directory containing alphafold_kinome/ and external/ data subdirectories.
                    Lookup order:
                      1. $AFK_DATA_ROOT (if set)
                      2. $AFK_AUDIT_ROOT/data (if alphafold_kinome/ or external/ exists there)
                      3. $CDL_BASE/data (backward-compatible workspace layout, if $CDL_BASE is set)
                      4. <repo_parent>/data (sibling workspace data/ directory, if present)
                      5. $AFK_AUDIT_ROOT/data (fallback default)
  AFK_RESULTS_ROOT  Directory for output JSON results (default: $AFK_AUDIT_ROOT/results).
  AFK_FIGURES_ROOT  Directory for output SVG figures (default: $AFK_AUDIT_ROOT/figures).

Design guarantees:
  - No hardcoded user home paths.
  - No silent writes outside AFK_RESULTS_ROOT / AFK_FIGURES_ROOT.
"""
from __future__ import annotations

import os
from pathlib import Path


def get_audit_root() -> Path:
    env = os.environ.get("AFK_AUDIT_ROOT")
    if env:
        return Path(env).expanduser().resolve()
    return Path(__file__).resolve().parent.parent


def get_data_root(audit_root: Path | None = None) -> Path:
    root = audit_root or get_audit_root()
    env_data = os.environ.get("AFK_DATA_ROOT")
    if env_data:
        return Path(env_data).expanduser().resolve()

    local_data = root / "data"
    if (local_data / "alphafold_kinome").exists() or (local_data / "external").exists():
        return local_data

    env_cdl = os.environ.get("CDL_BASE")
    if env_cdl:
        cdl_data = Path(env_cdl).expanduser().resolve() / "data"
        if cdl_data.exists():
            return cdl_data

    sibling_data = root.parent / "data"
    if (sibling_data / "alphafold_kinome").exists() or (sibling_data / "external").exists():
        return sibling_data

    return local_data


def get_results_root(audit_root: Path | None = None) -> Path:
    root = audit_root or get_audit_root()
    env_res = os.environ.get("AFK_RESULTS_ROOT")
    if env_res:
        return Path(env_res).expanduser().resolve()
    return root / "results"


def get_figures_root(audit_root: Path | None = None) -> Path:
    root = audit_root or get_audit_root()
    env_fig = os.environ.get("AFK_FIGURES_ROOT")
    if env_fig:
        return Path(env_fig).expanduser().resolve()
    return root / "figures"


AUDIT_ROOT = get_audit_root()
DATA_ROOT = get_data_root(AUDIT_ROOT)
RESULTS_ROOT = get_results_root(AUDIT_ROOT)
FIGURES_ROOT = get_figures_root(AUDIT_ROOT)

AFK_DIR = DATA_ROOT / "alphafold_kinome"
EXTERNAL_DIR = DATA_ROOT / "external"


def resolve_external_file(filename: str, alt_names: tuple[str, ...] = ()) -> Path:
    """Resolve an external reference file under DATA_ROOT/external/ or DATA_ROOT/."""
    candidates = [filename, *alt_names]
    for name in candidates:
        p1 = EXTERNAL_DIR / name
        if p1.exists():
            return p1
        p2 = DATA_ROOT / name
        if p2.exists():
            return p2
    return EXTERNAL_DIR / filename


SPECIES_PATHS = {
    "human": {
        "scores": AFK_DIR / "afk_phosphosite_kinase_prediction_score.csv",
        "metadata": AFK_DIR / "afk_predicted_kinase_metadata.csv",
    },
    "mouse": {
        "scores": AFK_DIR / "mouse" / "afk_phosphosite_kinase_prediction_score.csv",
        "metadata": AFK_DIR / "mouse" / "afk_predicted_kinase_metadata.csv",
    },
    "worm": {
        "scores": AFK_DIR / "worm" / "afk_phosphosite_kinase_prediction_score.csv",
        "metadata": AFK_DIR / "worm" / "afk_predicted_kinase_metadata.csv",
    },
    "fruit_fly": {
        "scores": AFK_DIR / "fruit_fly" / "afk_phosphosite_kinase_prediction_score.csv",
        "metadata": AFK_DIR / "fruit_fly" / "afk_predicted_kinase_metadata.csv",
    },
    "byeast": {
        "scores": AFK_DIR / "byeast" / "afk_phosphosite_kinase_prediction_score.csv",
        "metadata": AFK_DIR / "byeast" / "afk_predicted_kinase_metadata.csv",
    },
    "fyeast": {
        "scores": AFK_DIR / "fyeast" / "afk_phosphosite_kinase_prediction_score.csv",
        "metadata": AFK_DIR / "fyeast" / "afk_predicted_kinase_metadata.csv",
    },
}
