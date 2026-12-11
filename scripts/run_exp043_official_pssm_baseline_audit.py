#!/usr/bin/env python3
"""
EXP-043: Official Kinase Library v1.2.0 PSSM Baseline Audit (CDL-006 v2.2).

Extends EXP-040 (which is preserved unchanged) by auditing the exact official
Basu et al. (2026) Kinase Library v1.2.0 PSSM baseline:
  A. Isolates the central Ser/Thr favourability factor (st_fav=False vs. st_fav=True)
     on the fixed K_common = 302 Johnson et al. (2023) kinase overlap.
  B. Reproduces Basu et al. (2026, p. 11) Kinase Library v1.2.0 scoring on the exact
     K_official = 310 overlap with AFK's 372 human kinases (311 matrices minus FAM20C):
     unmodified decapeptides (-5..-1, +1..+4, pp=False) multiplied by central S/T
     favourability factor (equivalently summed in log2 space).
  C. Cross-checks vectorized scoring and Ochoa percentiles directly against the
     official `kinase-library==1.2.0` Python package (`Substrate.score` / `.percentile`).
  D. Explicitly separates self-built empirical kinase-site percentiles (9,977 exact
     central-residue matches) from official Kinase Library Ochoa 82,735-site
     phosphoproteome percentiles.
  E. Excludes all 52 central-residue mismatch background sites (9,977 exact matches).
  F. Audits strict (>) vs. conservative (>=) tie-breaking sensitivity (both full
     float64 precision and official package rounding: 4 decimals for scores, 2 for %iles).
  G. Reports central Serine vs. Threonine stratification, equal-budget Raw Top-2 vs.
     Dual-Track Top-1, and substrate-protein-clustered bootstrap 95% CIs (B=2,000, seed=42).

Usage:
  python scripts/run_exp043_official_pssm_baseline_audit.py
"""
from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import os
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=SyntaxWarning)

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc

HUMAN_CSV = pc.SPECIES_PATHS["human"]["scores"]
HUMAN_META = pc.SPECIES_PATHS["human"]["metadata"]
OMNIPATH_TSV = pc.resolve_external_file("omnipath_human_enzsub.tsv")
UNIPROT_DOM_TSV = pc.resolve_external_file("uniprot_human_kinases_domains_and_seq.tsv")
JOHNSON_XLSX = pc.resolve_external_file("johnson2023_ser_thr_pssm_supp_table2.xlsx")
EXP040_JSON = pc.RESULTS_ROOT / "exp040_kinase_library_pssm_bucket_b.json"
OUT_JSON = pc.RESULTS_ROOT / "exp043_official_pssm_baseline_audit.json"

N_BOOT = 2000
SEED = 42
POSITIONS = [-5, -4, -3, -2, -1, 1, 2, 3, 4]
PDK_MITO = {"Q15118", "Q15119", "Q15120", "Q16654"}
PDH_SUBS = {"P08559", "P29803", "P11177"}


def sha256_file(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def load_afk_meta() -> dict[str, dict]:
    meta = {}
    with open(HUMAN_META, newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                meta[r["kinase_accession"]] = r
    return meta


def load_uniprot_sequences(kin_set: set[str]) -> dict[str, str]:
    seqs = {}
    csv.field_size_limit(1 << 30)
    with open(UNIPROT_DOM_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["Entry"]
            if acc in kin_set:
                seqs[acc] = r["Sequence"]
    return seqs


def load_cleaned_omnipath(kin_set: set[str]) -> dict[tuple[str, str, int], set[str]]:
    """Bidirectionally cleaned human OmniPath S/T phosphorylation (matches EXP-036/039/040)."""
    site_to_kins: dict[tuple[str, str, int], set[str]] = defaultdict(set)
    with open(OMNIPATH_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("modification") != "phosphorylation":
                continue
            try:
                if float(r.get("curation_effort", 0)) < 1:
                    continue
            except ValueError:
                continue
            res = r.get("residue_type", "")
            if res not in ("S", "T"):
                continue
            enz = r.get("enzyme", "")
            sub = r.get("substrate", "")
            if enz not in kin_set:
                continue
            # Bidirectional PDK1/PDPK1 alias cleaning
            if enz in PDK_MITO and sub not in PDH_SUBS:
                continue
            if enz == "O15530" and sub in PDH_SUBS:
                continue
            try:
                pos = int(r["residue_offset"])
            except (ValueError, KeyError):
                continue
            site_to_kins[(sub, res, pos)].add(enz)
    return site_to_kins


def extract_window_15mer(seq: str, pos_1based: int) -> str:
    """Return 15-mer (-7..+7) centered on pos_1based, padded with '_' at termini."""
    idx0 = pos_1based - 1
    chars = []
    for delta in range(-7, 8):
        j = idx0 + delta
        if 0 <= j < len(seq):
            chars.append(seq[j].upper())
        else:
            chars.append("_")
    return "".join(chars)


def compute_rank_metrics_per_site(
    score_vec: np.ndarray,
    self_idx: int,
    ext_indices: list[int],
    conservative: bool = False,
) -> tuple[int, int, int, int, int]:
    """
    Return (self_top1, self_top10, raw_ext_top1, dual_ext_top1, raw_ext_top2) as 0/1 ints.
    strict (conservative=False): rank = 1 + sum(s > s_k)
    conservative (conservative=True): rank = 1 + sum(s >= s_k) - 1 = 1 + sum_{j!=k}(s_j >= s_k)
    """
    s_self = score_vec[self_idx]
    if not conservative:
        self_rank = int(np.sum(score_vec > s_self)) + 1
    else:
        self_rank = int(np.sum(score_vec >= s_self))  # excludes self? wait: sum(>=) includes self, so rank = sum(>=)
    self_top1 = 1 if self_rank == 1 else 0
    self_top10 = 1 if self_rank <= 10 else 0

    best_ext_rank = 10**9
    best_dual_rank = 10**9
    for ei in ext_indices:
        se = score_vec[ei]
        if not conservative:
            r_raw = int(np.sum(score_vec > se)) + 1
            r_dual = r_raw - (1 if s_self > se else 0)
        else:
            r_raw = int(np.sum(score_vec >= se))
            r_dual = r_raw - (1 if s_self >= se else 0)
        if r_raw < best_ext_rank:
            best_ext_rank = r_raw
        if r_dual < best_dual_rank:
            best_dual_rank = r_dual

    raw_ext_top1 = 1 if best_ext_rank == 1 else 0
    dual_ext_top1 = 1 if best_dual_rank == 1 else 0
    raw_ext_top2 = 1 if best_ext_rank <= 2 else 0
    return self_top1, self_top10, raw_ext_top1, dual_ext_top1, raw_ext_top2


def clustered_bootstrap_summary(
    prots: list[str],
    metrics_mat: np.ndarray,
    rng: np.random.Generator,
) -> tuple[dict, np.ndarray]:
    """
    metrics_mat: shape (N_sites, 5) -> [self_top1, self_top10, raw_ext_top1, dual_ext_top1, raw_ext_top2]
    Returns summary dict and bootstrap array of shape (N_BOOT, 7):
      [self_top1, self_top10, raw_ext_top1, dual_ext_top1, raw_ext_top2, dual_minus_raw, top2_minus_dual]
    """
    prot_to_rows: dict[str, list[int]] = defaultdict(list)
    for i, p in enumerate(prots):
        prot_to_rows[p].append(i)
    unique_prots = sorted(prot_to_rows)
    n_p = len(unique_prots)
    sums = np.array([metrics_mat[prot_to_rows[p]].sum(axis=0) for p in unique_prots], dtype=np.float64)
    counts = np.array([len(prot_to_rows[p]) for p in unique_prots], dtype=np.float64)

    tot_n = counts.sum()
    obs_5 = 100.0 * sums.sum(axis=0) / tot_n
    obs_7 = np.array([
        obs_5[0], obs_5[1], obs_5[2], obs_5[3], obs_5[4],
        obs_5[3] - obs_5[2],
        obs_5[4] - obs_5[3],
    ])

    boots = np.empty((N_BOOT, 7), dtype=np.float64)
    for b in range(N_BOOT):
        idx = rng.integers(0, n_p, n_p)
        bn = counts[idx].sum()
        b5 = 100.0 * sums[idx].sum(axis=0) / bn
        boots[b, :5] = b5
        boots[b, 5] = b5[3] - b5[2]
        boots[b, 6] = b5[4] - b5[3]

    def ci95(arr):
        return [round(float(np.percentile(arr, 2.5)), 2), round(float(np.percentile(arr, 97.5)), 2)]

    summary = {
        "n_sites": int(tot_n),
        "n_prots": n_p,
        "self_top1_pct": round(float(obs_7[0]), 2),
        "self_top1_ci95": ci95(boots[:, 0]),
        "self_top10_pct": round(float(obs_7[1]), 2),
        "self_top10_ci95": ci95(boots[:, 1]),
        "raw_ext_top1_pct": round(float(obs_7[2]), 2),
        "raw_ext_top1_ci95": ci95(boots[:, 2]),
        "dual_ext_top1_pct": round(float(obs_7[3]), 2),
        "dual_ext_top1_ci95": ci95(boots[:, 3]),
        "raw_ext_top2_pct": round(float(obs_7[4]), 2),
        "raw_ext_top2_ci95": ci95(boots[:, 4]),
        "dual_minus_raw_pp": round(float(obs_7[5]), 2),
        "dual_minus_raw_ci95": ci95(boots[:, 5]),
        "raw_top2_minus_dual_pp": round(float(obs_7[6]), 2),
        "raw_top2_minus_dual_ci95": ci95(boots[:, 6]),
    }
    return summary, boots


def paired_diff_ci(obs_a: float, obs_b: float, boot_a: np.ndarray, boot_b: np.ndarray) -> dict:
    d = boot_a - boot_b
    return {
        "diff_pp": round(float(obs_a - obs_b), 2),
        "ci95": [round(float(np.percentile(d, 2.5)), 2), round(float(np.percentile(d, 97.5)), 2)],
    }


def main() -> None:
    t0 = time.time()
    import kinase_library as kl

    kl_version = importlib.metadata.version("kinase-library")
    kl_pkg_dir = Path(kl.__file__).resolve().parent
    st_dir = kl_pkg_dir / "databases" / "matrices" / "ser_thr"
    log2_path = st_dir / "ser_thr_all_log2_matrices.tsv"
    st_fav_path = st_dir / "st_favorability.tsv"
    kinfo_path = kl_pkg_dir / "databases" / "kinase_data" / "kinome_information.tsv"
    ochoa_path = kl_pkg_dir / "databases" / "substrates" / "ochoa" / "scored_phosprots" / "ser_thr_phosphoproteome_scored.parquet"

    afk_meta = load_afk_meta()
    afk_kins = sorted(afk_meta)
    afk_kin_set = set(afk_kins)
    seqs = load_uniprot_sequences(afk_kin_set)
    omni = load_cleaned_omnipath(afk_kin_set)

    # Load official Kinase Library v1.2.0 tables
    log2_df = pd.read_csv(log2_path, sep="\t", index_col=0)
    st_fav_df = pd.read_csv(st_fav_path, sep="\t", index_col=0)
    kinfo_df = pd.read_csv(kinfo_path, sep="\t")
    ochoa_df = pd.read_parquet(ochoa_path)

    kmap = kinfo_df.set_index("MATRIX_NAME")
    kl_mat_to_acc: dict[str, str] = {}
    acc_to_kl_mat: dict[str, str] = {}
    excluded_from_afk = []
    for m in log2_df.index:
        row = kmap.loc[m]
        uid = row["UNIPROT_ID"] if isinstance(row, pd.Series) else row["UNIPROT_ID"].iloc[0]
        if uid in afk_kin_set:
            kl_mat_to_acc[m] = uid
            acc_to_kl_mat[uid] = m
        else:
            excluded_from_afk.append({"matrix_name": m, "uniprot_id": uid})

    k310_accs = sorted(acc_to_kl_mat)
    k310_mats = [acc_to_kl_mat[a] for a in k310_accs]
    k310_idx = {a: i for i, a in enumerate(k310_accs)}

    # Also load EXP-040's exact K_common = 302 list for Part A (exact S/T fav isolation)
    exp040 = json.loads(EXP040_JSON.read_text(encoding="utf-8"))
    k302_accs = sorted(exp040["mapping_audit"]["mapped_accessions"]) if "mapped_accessions" in exp040.get("mapping_audit", {}) else None
    if k302_accs is None:
        # Derive exact 302 from Johnson 2023 workbook (same as EXP-040)
        import openpyxl
        wb = openpyxl.load_workbook(JOHNSON_XLSX, read_only=True, data_only=True)
        ws = wb["ser_thr_all_norm_scaled_matrice"]
        j_names = [row[0] for idx, row in enumerate(ws.iter_rows(values_only=True)) if idx > 0 and row[0]]
        wb.close()
        # Map Johnson names using KL kinfo (exact same 302)
        j_set = {str(x).strip().upper() for x in j_names}
        k302_accs = sorted(a for a, m in acc_to_kl_mat.items() if m.upper() in j_set)

    k302_mats = [acc_to_kl_mat[a] for a in k302_accs]
    k302_idx = {a: i for i, a in enumerate(k302_accs)}
    added_in_v120 = sorted(set(k310_accs) - set(k302_accs))

    # Build fast lookup matrices for the 310 official kinases
    # Columns in log2_df are like '-5P', '-5G', ..., '+4N', ... (Note: let's check column naming!)
    col_set = set(log2_df.columns)
    pos_aa_to_col: dict[tuple[int, str], int] = {}
    col_list = list(log2_df.columns)
    col_to_j = {c: j for j, c in enumerate(col_list)}
    for p in POSITIONS:
        for aa in "ACDEFGHIKLMNPQRSTVWY":
            cname = f"{p}{aa}"
            if cname in col_to_j:
                pos_aa_to_col[(p, aa)] = col_to_j[cname]

    mat310_log2 = log2_df.loc[k310_mats, col_list].to_numpy(dtype=np.float64)  # (310, 207)
    st_fav_s_310 = np.log2(st_fav_df.loc[k310_mats, "s"].to_numpy(dtype=np.float64))
    st_fav_t_310 = np.log2(st_fav_df.loc[k310_mats, "t"].to_numpy(dtype=np.float64))

    # Pre-sort Ochoa 82,735-site official scored phosphoproteome for O(log N) exact percentile lookup
    # Note: official percentile in core.py line 281 is:
    #   round((scored_phosprot[k] <= round(score, 4)).sum() / len(scored_phosprot) * 100, 2)
    ochoa_n = len(ochoa_df)
    ochoa_sorted = np.sort(ochoa_df[k310_mats].to_numpy(dtype=np.float64), axis=0)  # (82735, 310)

    def score_310_fast(seq15: str, central_res: str) -> tuple[np.ndarray, np.ndarray]:
        """Return (raw_no_st_log2, raw_with_st_log2) of shape (310,)."""
        # seq15 index 7 is position 0; position p is at index 7 + p
        cols = []
        for p in POSITIONS:
            aa = seq15[7 + p]
            j = pos_aa_to_col.get((p, aa))
            if j is not None:
                cols.append(j)
        if cols:
            s_no_st = mat310_log2[:, cols].sum(axis=1)
        else:
            s_no_st = np.zeros(len(k310_mats), dtype=np.float64)
        s_with_st = s_no_st + (st_fav_s_310 if central_res == "S" else st_fav_t_310)
        return s_no_st, s_with_st

    def ochoa_percentiles_310(raw_with_st_log2: np.ndarray, round_official: bool = False) -> np.ndarray:
        vals = np.round(raw_with_st_log2, 4) if round_official else raw_with_st_log2
        pcts = np.empty(len(k310_mats), dtype=np.float64)
        for j in range(len(k310_mats)):
            # searchsorted(..., side='right') == count(ochoa <= val)
            cnt = np.searchsorted(ochoa_sorted[:, j], vals[j], side="right")
            pcts[j] = (cnt / ochoa_n) * 100.0
        if round_official:
            pcts = np.round(pcts, 2)
        return pcts

    # Step 1: Single pass over AFK human CSV for all human kinase sites
    bg_records = []  # (acc, res, pos, tier, seq15, central_match, afk_310_vec, no_st_310, with_st_310)
    n_total_kin_sites = 0
    n_central_mismatch = 0
    csv.field_size_limit(1 << 30)
    with open(HUMAN_CSV, newline="") as f:
        rd = csv.reader(f)
        next(rd)
        for row in rd:
            acc = row[2]
            if acc not in afk_kin_set:
                continue
            res = row[6]
            if res not in ("S", "T"):
                continue
            pos = int(row[5])
            tier = row[9].strip().lower()
            n_total_kin_sites += 1
            seq = seqs.get(acc, "")
            central_match = (1 <= pos <= len(seq) and seq[pos - 1].upper() == res)
            if not central_match:
                n_central_mismatch += 1
            seq15 = extract_window_15mer(seq, pos)
            scores_dict = json.loads(row[7])
            afk_vec = np.array([scores_dict[a] for a in k310_accs], dtype=np.float64)
            s_no_st, s_with_st = score_310_fast(seq15, res)
            bg_records.append((acc, res, pos, tier, seq15, central_match, afk_vec, s_no_st, s_with_st))

    # Build 9,977 exact-central-match empirical background (Part E)
    exact_no_st = np.vstack([r[7] for r in bg_records if r[5]])  # (9977, 310)
    exact_with_st = np.vstack([r[8] for r in bg_records if r[5]])  # (9977, 310)
    n_exact_bg = exact_no_st.shape[0]
    exact_no_st_sorted = np.sort(exact_no_st, axis=0)
    exact_with_st_sorted = np.sort(exact_with_st, axis=0)

    def emp_pct(vec: np.ndarray, sorted_bg: np.ndarray) -> np.ndarray:
        n_bg = sorted_bg.shape[0]
        out = np.empty(len(vec), dtype=np.float64)
        for j in range(len(vec)):
            out[j] = (np.searchsorted(sorted_bg[:, j], vec[j], side="right") / n_bg) * 100.0
        return out

    # Step 2: Cross-verify against official kinase_library.Substrate on 10 exact-match sites (Part C)
    pkg_verify_max_score_diff = 0.0
    pkg_verify_max_pct_diff = 0.0
    pkg_verify_samples = []
    tested = 0
    for r in bg_records:
        if not r[5]:
            continue
        acc, res, pos, tier, seq15, _, _, s_no_st, s_with_st = r
        # kinase_library.Substrate expects lowercase central s/t or uppercase? Let's pass standard 15-mer with central res
        seq15_kl = seq15[:7] + res.lower() + seq15[8:]
        sub_obj = kl.Substrate(seq15_kl)
        official_scores = sub_obj.score(kinases=k310_mats, pp=False, st_fav=True, log2_score=True, sort_by="input", round_digits=4)
        official_pcts = sub_obj.percentile(kinases=k310_mats, pp=False, st_fav=True, sort_by="input", round_digits=2)
        our_scores = np.round(s_with_st, 4)
        our_pcts = ochoa_percentiles_310(s_with_st, round_official=True)
        sd = float(np.max(np.abs(official_scores.to_numpy() - our_scores)))
        pd_diff = float(np.max(np.abs(official_pcts.to_numpy() - our_pcts)))
        pkg_verify_max_score_diff = max(pkg_verify_max_score_diff, sd)
        pkg_verify_max_pct_diff = max(pkg_verify_max_pct_diff, pd_diff)
        pkg_verify_samples.append({
            "site": f"{acc}_{res}{pos}",
            "seq15": seq15,
            "max_abs_log2_score_diff": round(sd, 6),
            "max_abs_ochoa_pct_diff": round(pd_diff, 6),
        })
        tested += 1
        if tested >= 10:
            break

    # Helper to evaluate a given kinase subset (302 or 310) on Bucket B (high+vh and all_tiers)
    def eval_subset(sub_accs: list[str], label: str) -> dict:
        sub_pos_in_310 = np.array([k310_idx[a] for a in sub_accs], dtype=np.int64)
        sub_acc_to_local = {a: i for i, a in enumerate(sub_accs)}
        sub_acc_set = set(sub_accs)

        bg_no_st_sub = exact_no_st_sorted[:, sub_pos_in_310]
        bg_with_st_sub = exact_with_st_sorted[:, sub_pos_in_310]

        models = [
            "afk",
            "kl_raw_no_st_fav",
            "kl_raw_with_st_fav",
            "kl_raw_with_st_fav_rounded4",
            "kl_emp_pct_9977_no_st_fav",
            "kl_emp_pct_9977_with_st_fav",
            "kl_ochoa_pct_82735_with_st_fav",
            "kl_ochoa_pct_82735_with_st_fav_rounded2",
        ]

        results_by_tier = {}
        for tier_name, tier_filter in [
            ("bucket_b_high_plus_vh", lambda t: t in ("high", "very high", "very_high")),
            ("bucket_b_all_tiers", lambda t: True),
        ]:
            # Collect Bucket B sites where self in sub_accs and >=1 external OmniPath kinase in sub_accs
            site_items = []
            n_mismatches_in_b = 0
            for r in bg_records:
                acc, res, pos, tier, seq15, central_match, afk_310, s_no_st_310, s_with_st_310 = r
                if not tier_filter(tier):
                    continue
                if acc not in sub_acc_set:
                    continue
                ext_kins = [k for k in omni.get((acc, res, pos), set()) if k != acc and k in sub_acc_set]
                if not ext_kins:
                    continue
                if not central_match:
                    n_mismatches_in_b += 1
                    continue
                site_items.append((acc, res, pos, ext_kins, afk_310, s_no_st_310, s_with_st_310))

            prots = [x[0] for x in site_items]
            res_list = [x[1] for x in site_items]
            n_sites = len(site_items)

            strict_mats = {m: np.zeros((n_sites, 5), dtype=np.int64) for m in models}
            cons_mats = {m: np.zeros((n_sites, 5), dtype=np.int64) for m in models}

            for i, (acc, res, pos, ext_kins, afk_310, s_no_st_310, s_with_st_310) in enumerate(site_items):
                self_i = sub_acc_to_local[acc]
                ext_i = [sub_acc_to_local[k] for k in ext_kins]

                v_afk = afk_310[sub_pos_in_310]
                v_no_st = s_no_st_310[sub_pos_in_310]
                v_with_st = s_with_st_310[sub_pos_in_310]
                v_with_st_r4 = np.round(v_with_st, 4)
                v_emp_no_st = emp_pct(v_no_st, bg_no_st_sub)
                v_emp_with_st = emp_pct(v_with_st, bg_with_st_sub)
                v_ochoa = ochoa_percentiles_310(s_with_st_310, round_official=False)[sub_pos_in_310]
                v_ochoa_r2 = ochoa_percentiles_310(s_with_st_310, round_official=True)[sub_pos_in_310]

                vecs = {
                    "afk": v_afk,
                    "kl_raw_no_st_fav": v_no_st,
                    "kl_raw_with_st_fav": v_with_st,
                    "kl_raw_with_st_fav_rounded4": v_with_st_r4,
                    "kl_emp_pct_9977_no_st_fav": v_emp_no_st,
                    "kl_emp_pct_9977_with_st_fav": v_emp_with_st,
                    "kl_ochoa_pct_82735_with_st_fav": v_ochoa,
                    "kl_ochoa_pct_82735_with_st_fav_rounded2": v_ochoa_r2,
                }
                for m, vec in vecs.items():
                    strict_mats[m][i] = compute_rank_metrics_per_site(vec, self_i, ext_i, conservative=False)
                    cons_mats[m][i] = compute_rank_metrics_per_site(vec, self_i, ext_i, conservative=True)

            # Shared RNG protein-clustered bootstrap (paired across models using identical protein resamples)
            prot_to_rows = defaultdict(list)
            for i, p in enumerate(prots):
                prot_to_rows[p].append(i)
            unique_prots = sorted(prot_to_rows)
            n_p = len(unique_prots)
            rng_shared = np.random.default_rng(SEED)
            boot_indices = rng_shared.integers(0, n_p, size=(N_BOOT, n_p))

            def summarize_with_shared_boots(mat: np.ndarray) -> tuple[dict, np.ndarray]:
                sums = np.array([mat[prot_to_rows[p]].sum(axis=0) for p in unique_prots], dtype=np.float64)
                counts = np.array([len(prot_to_rows[p]) for p in unique_prots], dtype=np.float64)
                tot_n = counts.sum()
                obs_5 = 100.0 * sums.sum(axis=0) / tot_n
                obs_7 = np.array([obs_5[0], obs_5[1], obs_5[2], obs_5[3], obs_5[4], obs_5[3] - obs_5[2], obs_5[4] - obs_5[3]])
                boots = np.empty((N_BOOT, 7), dtype=np.float64)
                for b in range(N_BOOT):
                    idx = boot_indices[b]
                    bn = counts[idx].sum()
                    b5 = 100.0 * sums[idx].sum(axis=0) / bn
                    boots[b, :5] = b5
                    boots[b, 5] = b5[3] - b5[2]
                    boots[b, 6] = b5[4] - b5[3]
                def ci95(arr):
                    return [round(float(np.percentile(arr, 2.5)), 2), round(float(np.percentile(arr, 97.5)), 2)]
                return {
                    "n_sites": int(tot_n),
                    "n_prots": n_p,
                    "self_top1_pct": round(float(obs_7[0]), 2),
                    "self_top1_ci95": ci95(boots[:, 0]),
                    "self_top10_pct": round(float(obs_7[1]), 2),
                    "self_top10_ci95": ci95(boots[:, 1]),
                    "raw_ext_top1_pct": round(float(obs_7[2]), 2),
                    "raw_ext_top1_ci95": ci95(boots[:, 2]),
                    "dual_ext_top1_pct": round(float(obs_7[3]), 2),
                    "dual_ext_top1_ci95": ci95(boots[:, 3]),
                    "raw_ext_top2_pct": round(float(obs_7[4]), 2),
                    "raw_ext_top2_ci95": ci95(boots[:, 4]),
                    "dual_minus_raw_pp": round(float(obs_7[5]), 2),
                    "dual_minus_raw_ci95": ci95(boots[:, 5]),
                    "raw_top2_minus_dual_pp": round(float(obs_7[6]), 2),
                    "raw_top2_minus_dual_ci95": ci95(boots[:, 6]),
                }, boots

            strict_summaries, strict_boots = {}, {}
            cons_summaries = {}
            tie_deltas = {}
            for m in models:
                s_sum, s_b = summarize_with_shared_boots(strict_mats[m])
                c_sum, _ = summarize_with_shared_boots(cons_mats[m])
                strict_summaries[m] = s_sum
                strict_boots[m] = s_b
                cons_summaries[m] = c_sum
                tie_deltas[m] = {
                    "self_top1_delta_pp": round(c_sum["self_top1_pct"] - s_sum["self_top1_pct"], 2),
                    "raw_ext_top1_delta_pp": round(c_sum["raw_ext_top1_pct"] - s_sum["raw_ext_top1_pct"], 2),
                    "dual_ext_top1_delta_pp": round(c_sum["dual_ext_top1_pct"] - s_sum["dual_ext_top1_pct"], 2),
                }

            # Key paired contrasts
            paired_contrasts = {
                "st_fav_effect_raw_self_top1": paired_diff_ci(
                    strict_summaries["kl_raw_with_st_fav"]["self_top1_pct"],
                    strict_summaries["kl_raw_no_st_fav"]["self_top1_pct"],
                    strict_boots["kl_raw_with_st_fav"][:, 0],
                    strict_boots["kl_raw_no_st_fav"][:, 0],
                ),
                "st_fav_effect_raw_ext_top1": paired_diff_ci(
                    strict_summaries["kl_raw_with_st_fav"]["raw_ext_top1_pct"],
                    strict_summaries["kl_raw_no_st_fav"]["raw_ext_top1_pct"],
                    strict_boots["kl_raw_with_st_fav"][:, 2],
                    strict_boots["kl_raw_no_st_fav"][:, 2],
                ),
                "st_fav_effect_dual_ext_top1": paired_diff_ci(
                    strict_summaries["kl_raw_with_st_fav"]["dual_ext_top1_pct"],
                    strict_summaries["kl_raw_no_st_fav"]["dual_ext_top1_pct"],
                    strict_boots["kl_raw_with_st_fav"][:, 3],
                    strict_boots["kl_raw_no_st_fav"][:, 3],
                ),
                "afk_minus_kl_official_raw_self_top1": paired_diff_ci(
                    strict_summaries["afk"]["self_top1_pct"],
                    strict_summaries["kl_raw_with_st_fav"]["self_top1_pct"],
                    strict_boots["afk"][:, 0],
                    strict_boots["kl_raw_with_st_fav"][:, 0],
                ),
                "afk_dual_minus_kl_official_raw_dual_ext_top1": paired_diff_ci(
                    strict_summaries["afk"]["dual_ext_top1_pct"],
                    strict_summaries["kl_raw_with_st_fav"]["dual_ext_top1_pct"],
                    strict_boots["afk"][:, 3],
                    strict_boots["kl_raw_with_st_fav"][:, 3],
                ),
                "afk_minus_kl_ochoa_pct_self_top1": paired_diff_ci(
                    strict_summaries["afk"]["self_top1_pct"],
                    strict_summaries["kl_ochoa_pct_82735_with_st_fav"]["self_top1_pct"],
                    strict_boots["afk"][:, 0],
                    strict_boots["kl_ochoa_pct_82735_with_st_fav"][:, 0],
                ),
                "afk_dual_minus_kl_ochoa_pct_dual_ext_top1": paired_diff_ci(
                    strict_summaries["afk"]["dual_ext_top1_pct"],
                    strict_summaries["kl_ochoa_pct_82735_with_st_fav"]["dual_ext_top1_pct"],
                    strict_boots["afk"][:, 3],
                    strict_boots["kl_ochoa_pct_82735_with_st_fav"][:, 3],
                ),
                "afk_dual_minus_kl_emp9977_pct_dual_ext_top1": paired_diff_ci(
                    strict_summaries["afk"]["dual_ext_top1_pct"],
                    strict_summaries["kl_emp_pct_9977_with_st_fav"]["dual_ext_top1_pct"],
                    strict_boots["afk"][:, 3],
                    strict_boots["kl_emp_pct_9977_with_st_fav"][:, 3],
                ),
            }

            # Serine vs. Threonine stratification (Part G)
            st_strat = {}
            for res_target in ("S", "T"):
                idxs = [i for i, rr in enumerate(res_list) if rr == res_target]
                sub_prots = [prots[i] for i in idxs]
                rng_st = np.random.default_rng(SEED)
                st_strat[res_target] = {
                    "n_sites": len(idxs),
                    "n_prots": len(set(sub_prots)),
                    "models": {},
                }
                for m in ("afk", "kl_raw_no_st_fav", "kl_raw_with_st_fav", "kl_ochoa_pct_82735_with_st_fav"):
                    s_m, _ = clustered_bootstrap_summary(sub_prots, strict_mats[m][idxs], np.random.default_rng(SEED))
                    st_strat[res_target]["models"][m] = s_m

            results_by_tier[tier_name] = {
                "n_sites": n_sites,
                "n_prots": n_p,
                "n_central_mismatches_in_bucket_b": n_mismatches_in_b,
                "strict_tie_breaking": strict_summaries,
                "conservative_tie_breaking": cons_summaries,
                "tie_sensitivity_cons_minus_strict": tie_deltas,
                "paired_contrasts": paired_contrasts,
                "serine_vs_threonine_stratification": st_strat,
            }

        return {
            "label": label,
            "k_overlap": len(sub_accs),
            **results_by_tier,
        }

    part_a_302 = eval_subset(k302_accs, "Fixed K_common=302 (Johnson 2023 overlap) isolating S/T favourability")
    part_b_310 = eval_subset(k310_accs, "Official Kinase Library v1.2.0 K_official=310 (Basu et al. 2026 baseline)")

    out = {
        "experiment": "EXP-043",
        "version": "CDL-006 v2.2",
        "title": "Official Kinase Library v1.2.0 PSSM Baseline & S/T Favourability Audit",
        "status": "COMPLETED",
        "provenance": {
            "kinase_library_package": "kinase-library",
            "kinase_library_version": kl_version,
            "kinase_library_license": "CC BY-NC-SA 3.0 Unported",
            "basu_2026_reference": "Basu et al. (2026) Appendix p. 11 & Table 1 p. 12: Kinase Library v1.2.0, 311 matrices (310 overlapping AFK minus FAM20C), unmodified decapeptides (-5..+4, pp=False) multiplied by central S/T favourability factor, ranked by raw product score",
            "afk_human_csv_sha256": sha256_file(HUMAN_CSV),
            "omnipath_tsv_sha256": sha256_file(OMNIPATH_TSV),
            "uniprot_dom_seq_sha256": sha256_file(UNIPROT_DOM_TSV),
            "kl_log2_matrices_sha256": sha256_file(log2_path),
            "kl_st_favorability_sha256": sha256_file(st_fav_path),
            "kl_ochoa_parquet_sha256": sha256_file(ochoa_path),
            "ochoa_background_sites": ochoa_n,
            "empirical_human_kinase_sites_total": n_total_kin_sites,
            "empirical_central_mismatches_excluded": n_central_mismatch,
            "empirical_exact_match_background_sites": n_exact_bg,
            "n_boot": N_BOOT,
            "seed": SEED,
        },
        "mapping_audit": {
            "kl_v120_total_ser_thr_matrices": len(log2_df),
            "k_official_overlap_with_afk": len(k310_accs),
            "excluded_from_afk": excluded_from_afk,
            "k_common_johnson2023_overlap": len(k302_accs),
            "added_kinases_in_v120_vs_302": [
                {"accession": a, "kl_matrix_name": acc_to_kl_mat[a]} for a in added_in_v120
            ],
            "pdk_pdpk_mapping": {
                acc_to_kl_mat[a]: a
                for a in k310_accs
                if any(tok in acc_to_kl_mat[a].upper() for tok in ("PDK", "PDHK", "BCKDK"))
            },
        },
        "official_package_equivalence_verification": {
            "n_sites_verified": len(pkg_verify_samples),
            "max_abs_log2_score_diff": round(pkg_verify_max_score_diff, 6),
            "max_abs_ochoa_percentile_diff": round(pkg_verify_max_pct_diff, 6),
            "verified_exact": bool(pkg_verify_max_score_diff <= 1e-4 and pkg_verify_max_pct_diff <= 1e-2),
            "samples": pkg_verify_samples[:5],
        },
        "part_a_k302_st_fav_isolation": part_a_302,
        "part_b_k310_official_kl_v120": part_b_310,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"EXP-043 WRITTEN -> {OUT_JSON} ({out['elapsed_sec']}s)")
    print("EQUIV:", out["official_package_equivalence_verification"]["verified_exact"],
          "max_score_diff=", out["official_package_equivalence_verification"]["max_abs_log2_score_diff"],
          "max_pct_diff=", out["official_package_equivalence_verification"]["max_abs_ochoa_percentile_diff"])
    for key in ("part_a_k302_st_fav_isolation", "part_b_k310_official_kl_v120"):
        sec = out[key]
        print(f"\n=== {sec['label']} (K={sec['k_overlap']}) ===")
        for tier in ("bucket_b_high_plus_vh", "bucket_b_all_tiers"):
            t = sec[tier]
            print(f"  [{tier}] n={t['n_sites']} ({t['n_prots']} prots), mismatches={t['n_central_mismatches_in_bucket_b']}")
            for m in ("afk", "kl_raw_no_st_fav", "kl_raw_with_st_fav", "kl_emp_pct_9977_with_st_fav", "kl_ochoa_pct_82735_with_st_fav"):
                s = t["strict_tie_breaking"][m]
                print(f"    {m:32s}: Self1={s['self_top1_pct']:5.2f}% | RawExt1={s['raw_ext_top1_pct']:5.2f}% | DualExt1={s['dual_ext_top1_pct']:5.2f}% | RawTop2={s['raw_ext_top2_pct']:5.2f}%")


if __name__ == "__main__":
    main()
