#!/usr/bin/env python3
"""
EXP-033: Complete Six-Species AlphaFold Kinome Audit (548,045 sites, 1,303 kinases, 154.68M predictions).
Processes mouse (M. musculus, 8-worker parallel), fruit_fly (D. melanogaster), and worm (C. elegans),
and combines them with the locked human, S. cerevisiae (byeast), and S. pombe (fyeast) results from EXP-028..030.
Computes for every species:
  - SHA-256, exact row/kinase counts, high+vh proteome Gini, Top-10 kinase share, zero-Top1 count
  - Three-tier family null models (Null 1, Null 2, Null 3) with protein-clustered bootstrap (B=2000)
  - Within-family paralog gap (|F|>=2 and |F|>=10)
  - Kinome size control residual vs Human analytic hypergeometric subsampling (m=338, 191, 166, 127, 109)
  - External-only ETD@10 drop-below-high rate + matched absolute ETD@10 thresholds + A/U/D distributions
"""
import csv
import hashlib
import json
import os
import pickle
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc
import numpy as np

DATA_ROOT = pc.DATA_ROOT
BASE = pc.DATA_ROOT.parent
EXP028_JSON = BASE / "results/exp028_to_030_reconciliation_size_and_nulls.json"
OUT_JSON = pc.RESULTS_ROOT / "exp033_six_species_complete.json"

NEW_SPECIES = [
    ("fruit_fly", "D. melanogaster", 1.25),
    ("worm", "C. elegans", 1.30),
    ("mouse", "M. musculus", 1.95),
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_meta(meta_path):
    acc2name, acc2group, acc2fam = {}, {}, {}
    fam_members = defaultdict(list)
    with open(meta_path, "r", newline="") as f:
        for r in csv.DictReader(f):
            acc = r["kinase_accession"]
            acc2name[acc] = r["kinase_name"]
            acc2group[acc] = r["kinase_group"]
            acc2fam[acc] = r["kinase_family"]
            fam_members[r["kinase_family"]].append(acc)
    return acc2name, acc2group, acc2fam, fam_members


def gini_coeff(counts):
    x = np.sort(np.asarray(counts, dtype=np.float64))
    n = x.size
    if n == 0 or x.sum() == 0:
        return 0.0
    idx = np.arange(1, n + 1, dtype=np.float64)
    return float((2.0 * np.sum(idx * x) / (n * np.sum(x))) - (n + 1.0) / n)


def species_worker(csv_path, start_byte, end_byte, cfg_pkl, out_pkl):
    with open(cfg_pkl, "rb") as f:
        kin_order, kin_idx, acc2fam, fam_idxs = pickle.load(f)
    n_k = len(kin_order)
    top1_hvh_cnt = np.zeros(n_k, dtype=np.int64)
    nonself_all = np.zeros(n_k, dtype=np.int64)
    nonself_hvh = np.zeros(n_k, dtype=np.int64)
    total_sites = 0
    hvh_sites = 0
    self_recs = []

    with open(csv_path, "rb") as f:
        f.seek(start_byte)
        if start_byte != 0:
            f.readline()
        while True:
            pos = f.tell()
            if pos >= end_byte:
                break
            raw = f.readline()
            if not raw:
                break
            line = raw.decode("utf-8")
            row = next(csv.reader([line]))
            if row[0] == "resource_id":
                continue
            total_sites += 1
            sub_acc = row[2]
            site = f"{row[6]}{row[5]}"
            etd10 = float(row[8])
            tier = row[9]
            is_hvh = tier in ("high", "very high")
            scores = json.loads(row[7])
            vec = np.array([scores[k] for k in kin_order], dtype=np.float64)
            top1_i = int(np.argmax(vec))
            top1_acc = kin_order[top1_i]
            if is_hvh:
                hvh_sites += 1
                top1_hvh_cnt[top1_i] += 1
            if sub_acc != top1_acc:
                nonself_all[top1_i] += 1
                if is_hvh:
                    nonself_hvh[top1_i] += 1
            if sub_acc in kin_idx:
                si = kin_idx[sub_acc]
                p_self = float(vec[si])
                self_rank = int(np.sum(vec > p_self)) + 1
                v_ext = vec.copy()
                v_ext[si] = -1.0
                ext_max = float(np.max(v_ext))
                ext_etd10 = float(np.sum(np.partition(v_ext, -10)[-10:]))
                fam = acc2fam[sub_acc]
                fam_hit = 1 if acc2fam[top1_acc] == fam else 0
                f_idxs = [j for j in fam_idxs[fam] if j != si]
                paralog_max = float(np.max(vec[f_idxs])) if f_idxs else None
                self_recs.append((sub_acc, site, tier, etd10, self_rank, p_self, ext_max, fam_hit, paralog_max, ext_etd10))

    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "total_sites": total_sites,
            "hvh_sites": hvh_sites,
            "top1_hvh_cnt": top1_hvh_cnt,
            "nonself_all": nonself_all,
            "nonself_hvh": nonself_hvh,
            "self_recs": self_recs,
        }, pf)


def summarize_three_tier_nulls(self_recs, acc2fam, fam_members, nonself_w, n_boot=2000):
    if not self_recs:
        return {}
    by_p = defaultdict(list)
    paralog_gaps_ge2 = []
    paralog_gaps_ge10 = []
    a_vals, u_vals, d_vals = [], [], []

    for r in self_recs:
        sub_acc, site, tier, etd10, self_rank, p_self, ext_max, fam_hit, paralog_max, ext_etd10 = r
        is_self = 1.0 if self_rank == 1 else 0.0
        fam = acc2fam[sub_acc]
        members = fam_members[fam]
        fsize = len(members)
        n1 = 1.0 / fsize
        n2 = float(fam_hit) / fsize
        denom_w = sum(nonself_w.get(m, 0.0) for m in members)
        w_share = (nonself_w.get(sub_acc, 0.0) / denom_w) if denom_w > 0 else (1.0 / fsize)
        n3 = float(fam_hit) * w_share
        by_p[sub_acc].append((is_self, n1, n2, n3, float(fam_hit)))
        if paralog_max is not None:
            gap = p_self - paralog_max
            paralog_gaps_ge2.append(gap)
            if fsize >= 10:
                paralog_gaps_ge10.append(gap)
        if is_self == 1.0:
            a_vals.append(p_self)
            u_vals.append(ext_max)
            d_vals.append(p_self - ext_max)

    prots = list(by_p.keys())
    arr = np.array([
        (
            len(v),
            sum(x[0] for x in v),
            sum(x[1] for x in v),
            sum(x[2] for x in v),
            sum(x[3] for x in v),
            sum(x[4] for x in v),
        )
        for v in (by_p[p] for p in prots)
    ], dtype=np.float64)
    tot_n = arr[:, 0].sum()
    obs = float(arr[:, 1].sum() / tot_n)
    e1 = float(arr[:, 2].sum() / tot_n)
    e2 = float(arr[:, 3].sum() / tot_n)
    e3 = float(arr[:, 4].sum() / tot_n)
    fam_hit_rate = float(arr[:, 5].sum() / tot_n)

    rng = np.random.default_rng(42)
    idx = rng.integers(0, len(prots), size=(n_boot, len(prots)))
    bn = arr[idx, 0].sum(axis=1)
    b_obs = arr[idx, 1].sum(axis=1) / bn
    b_e1 = arr[idx, 2].sum(axis=1) / bn
    b_e2 = arr[idx, 3].sum(axis=1) / bn
    b_e3 = arr[idx, 4].sum(axis=1) / bn

    def ratio_stats(b_e, e_val):
        if e_val <= 0:
            return None, None
        br = b_obs / np.maximum(b_e, 1e-12)
        return round(obs / e_val, 3), [round(float(np.percentile(br, 2.5)), 3), round(float(np.percentile(br, 97.5)), 3)]

    r1, ci1 = ratio_stats(b_e1, e1)
    r2, ci2 = ratio_stats(b_e2, e2)
    r3, ci3 = ratio_stats(b_e3, e3)

    def gap_stats(vals):
        if not vals:
            return {}
        a = np.asarray(vals, dtype=np.float64)
        return {
            "n_sites": int(a.size),
            "median": round(float(np.median(a)), 4),
            "iqr": [round(float(np.percentile(a, 25)), 4), round(float(np.percentile(a, 75)), 4)],
            "pct_gt_0": round(100.0 * float(np.mean(a > 0)), 2),
            "pct_gt_005": round(100.0 * float(np.mean(a > 0.05)), 2),
            "pct_gt_015": round(100.0 * float(np.mean(a > 0.15)), 2),
        }

    return {
        "n_kinase_proteins": len(prots),
        "n_sites": int(tot_n),
        "obs_self_top1_pct": round(100.0 * obs, 2),
        "obs_ci95_pct": [round(100.0 * float(np.percentile(b_obs, 2.5)), 2), round(100.0 * float(np.percentile(b_obs, 97.5)), 2)],
        "family_hit_rate_pct": round(100.0 * fam_hit_rate, 2),
        "null1_uniform_pct": round(100.0 * e1, 2),
        "null1_ratio": r1,
        "null1_ratio_ci95": ci1,
        "null2_famhit_uniform_pct": round(100.0 * e2, 2),
        "null2_ratio": r2,
        "null2_ratio_ci95": ci2,
        "null3_bg_weighted_pct": round(100.0 * e3, 2),
        "null3_ratio": r3,
        "null3_ratio_ci95": ci3,
        "median_A_on_self": round(float(np.median(a_vals)), 4) if a_vals else None,
        "median_U_on_self": round(float(np.median(u_vals)), 4) if u_vals else None,
        "median_D_on_self": round(float(np.median(d_vals)), 4) if d_vals else None,
        "pct_ext_U_ge_025_on_self": round(100.0 * float(np.mean([u >= 0.25 for u in u_vals])), 2) if u_vals else None,
        "paralog_gap_fsize_ge2": gap_stats(paralog_gaps_ge2),
        "paralog_gap_fsize_ge10": gap_stats(paralog_gaps_ge10),
    }


def run_species_parallel(org_key, latin_name, high_etd_cutoff, n_workers=8):
    csv_path = BASE / f"data/alphafold_kinome/{org_key}/afk_phosphosite_kinase_prediction_score.csv"
    meta_path = BASE / f"data/alphafold_kinome/{org_key}/afk_predicted_kinase_metadata.csv"
    acc2name, acc2group, acc2fam, fam_members = load_meta(meta_path)
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    n_k = len(kin_order)
    fam_idxs = {f: [kin_idx[a] for a in mems] for f, mems in fam_members.items()}

    tmpdir = tempfile.mkdtemp(prefix=f"exp033_{org_key}_")
    cfg_pkl = os.path.join(tmpdir, "cfg.pkl")
    with open(cfg_pkl, "wb") as f:
        pickle.dump((kin_order, kin_idx, acc2fam, fam_idxs), f)

    fsize = os.path.getsize(csv_path)
    chunk = fsize // n_workers
    procs, pkls = [], []
    for i in range(n_workers):
        s = i * chunk
        e = fsize if i == n_workers - 1 else (i + 1) * chunk
        pkl = os.path.join(tmpdir, f"w{i}.pkl")
        pkls.append(pkl)
        procs.append(subprocess.Popen([sys.executable, __file__, "--worker", str(csv_path), str(s), str(e), cfg_pkl, pkl]))
    for p in procs:
        if p.wait() != 0:
            raise RuntimeError(f"Worker failed for {org_key}")

    total_sites = 0
    hvh_sites = 0
    top1_hvh_cnt = np.zeros(n_k, dtype=np.int64)
    nonself_all = np.zeros(n_k, dtype=np.int64)
    nonself_hvh = np.zeros(n_k, dtype=np.int64)
    self_recs = []

    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_sites += d["total_sites"]
        hvh_sites += d["hvh_sites"]
        top1_hvh_cnt += d["top1_hvh_cnt"]
        nonself_all += d["nonself_all"]
        nonself_hvh += d["nonself_hvh"]
        self_recs.extend(d["self_recs"])
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    hvh_recs = [r for r in self_recs if r[2] in ("high", "very high")]
    hvh_self_t1 = [r for r in hvh_recs if r[4] == 1]
    drop_below = sum(1 for r in hvh_self_t1 if r[9] < high_etd_cutoff)

    nonself_all_dict = {kin_order[i]: float(nonself_all[i]) for i in range(n_k)}
    nonself_hvh_dict = {kin_order[i]: float(nonself_hvh[i]) for i in range(n_k)}

    etd_cutoffs = {}
    for thr in [0.95, 1.05, 1.25, 1.50, 1.95, 2.25]:
        sub = [r for r in self_recs if r[3] >= thr]
        etd_cutoffs[f"etd_ge_{thr:.2f}"] = {
            "n_sites": len(sub),
            "self_top1_pct": round(100.0 * sum(1 for r in sub if r[4] == 1) / len(sub), 2) if sub else None,
        }

    return {
        "org_key": org_key,
        "latin_name": latin_name,
        "sha256": sha256_file(csv_path),
        "n_kinases": n_k,
        "total_sites": total_sites,
        "hvh_sites": hvh_sites,
        "hvh_gini": round(gini_coeff(top1_hvh_cnt), 4),
        "hvh_top10_kinase_share_pct": round(100.0 * float(np.sort(top1_hvh_cnt)[-10:].sum() / top1_hvh_cnt.sum()), 2),
        "hvh_zero_top1_kinases": int(np.sum(top1_hvh_cnt == 0)),
        "all_tiers_3nulls": summarize_three_tier_nulls(self_recs, acc2fam, fam_members, nonself_all_dict),
        "hvh_3nulls": summarize_three_tier_nulls(hvh_recs, acc2fam, fam_members, nonself_hvh_dict),
        "hvh_self_top1_drop_below_high": {
            "high_etd_cutoff": high_etd_cutoff,
            "n_hvh_self_top1": len(hvh_self_t1),
            "n_drop_below_high": drop_below,
            "pct_drop_below_high": round(100.0 * drop_below / len(hvh_self_t1), 2) if hvh_self_t1 else None,
        },
        "matched_absolute_etd_cutoffs": etd_cutoffs,
    }


def compute_yeast_gini(org_key):
    csv_path = BASE / f"data/alphafold_kinome/{org_key}/afk_phosphosite_kinase_prediction_score.csv"
    meta_path = BASE / f"data/alphafold_kinome/{org_key}/afk_predicted_kinase_metadata.csv"
    acc2name, _, _, _ = load_meta(meta_path)
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    cnt = np.zeros(len(kin_order), dtype=np.int64)
    hvh_n = 0
    with open(csv_path, "r", newline="") as f:
        next(f)
        for line in f:
            row = next(csv.reader([line]))
            if row[9] in ("high", "very high"):
                hvh_n += 1
                sc = json.loads(row[7])
                top1_k = max(sc, key=sc.get)
                cnt[kin_idx[top1_k]] += 1
    return {
        "hvh_sites": hvh_n,
        "hvh_gini": round(gini_coeff(cnt), 4),
        "hvh_top10_kinase_share_pct": round(100.0 * float(np.sort(cnt)[-10:].sum() / cnt.sum()), 2),
        "hvh_zero_top1_kinases": int(np.sum(cnt == 0)),
    }


def main():
    if len(sys.argv) == 7 and sys.argv[1] == "--worker":
        species_worker(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6])
        return

    t0 = time.time()
    prev = json.loads(EXP028_JSON.read_text())
    size_hvh = prev["exp029_kinome_size_and_domain_shift"]["human_analytic_subsampling_hvh"]
    size_all = prev["exp029_kinome_size_and_domain_shift"]["human_analytic_subsampling_all_tiers"]

    results = {}
    for org_key, latin, cutoff in NEW_SPECIES:
        results[org_key] = run_species_parallel(org_key, latin, cutoff, n_workers=8)

    # Compute missing Gini for byeast & fyeast so all 6 species have symmetric table
    byeast_g = compute_yeast_gini("byeast")
    fyeast_g = compute_yeast_gini("fyeast")

    # Build unified 6-species executive table!
    human_hvh = prev["exp030_three_tier_nulls"]["human_hvh"]
    human_all = prev["exp030_three_tier_nulls"]["human_all_tiers"]
    byeast_hvh = prev["exp030_three_tier_nulls"]["byeast_hvh"]
    byeast_all = prev["exp030_three_tier_nulls"]["byeast_all_tiers"]
    fyeast_hvh = prev["exp030_three_tier_nulls"]["fyeast_hvh"]
    fyeast_all = prev["exp030_three_tier_nulls"]["fyeast_all_tiers"]

    six_table = [
        {
            "species": "H. sapiens (human)",
            "training_status": "Supervised training",
            "n_kinases": 372,
            "total_sites": prev["exp028_reconciliation"]["human_total_rows"],
            "hvh_gini": prev["exp030_concentration_recovery_pareto"]["raw"]["hvh_gini"],
            "hvh_top10_share_pct": prev["exp030_concentration_recovery_pareto"]["raw"]["hvh_top10_kinase_share_pct"],
            "hvh_zero_top1": prev["exp030_concentration_recovery_pareto"]["raw"]["hvh_zero_top1_kinases"],
            "hvh_self_pct": human_hvh["obs_self_top1_pct"],
            "hvh_human_size_expected_pct": size_hvh["human_372"]["expected_self_top1_pct"],
            "hvh_size_residual_pp": 0.0,
            "all_self_pct": human_all["obs_self_top1_pct"],
            "all_human_size_expected_pct": size_all["human_372"]["expected_self_top1_pct"],
            "all_size_residual_pp": 0.0,
            "hvh_null3_ratio": human_hvh["null3_ratio"],
            "hvh_paralog_gap_median": human_hvh["paralog_gap_fsize_ge2"]["median"],
            "hvh_drop_below_high_pct": prev["exp029_kinome_size_and_domain_shift"]["hvh_self_top1_drop_below_high_when_self_removed"]["human"]["pct_drop_below_high_cutoff"],
        },
        {
            "species": "M. musculus (mouse)",
            "training_status": "Supervised training",
            "n_kinases": results["mouse"]["n_kinases"],
            "total_sites": results["mouse"]["total_sites"],
            "hvh_gini": results["mouse"]["hvh_gini"],
            "hvh_top10_share_pct": results["mouse"]["hvh_top10_kinase_share_pct"],
            "hvh_zero_top1": results["mouse"]["hvh_zero_top1_kinases"],
            "hvh_self_pct": results["mouse"]["hvh_3nulls"]["obs_self_top1_pct"],
            "hvh_human_size_expected_pct": size_hvh["mouse_338"]["expected_self_top1_pct"],
            "hvh_size_residual_pp": round(results["mouse"]["hvh_3nulls"]["obs_self_top1_pct"] - size_hvh["mouse_338"]["expected_self_top1_pct"], 2),
            "all_self_pct": results["mouse"]["all_tiers_3nulls"]["obs_self_top1_pct"],
            "all_human_size_expected_pct": size_all["mouse_338"]["expected_self_top1_pct"],
            "all_size_residual_pp": round(results["mouse"]["all_tiers_3nulls"]["obs_self_top1_pct"] - size_all["mouse_338"]["expected_self_top1_pct"], 2),
            "hvh_null3_ratio": results["mouse"]["hvh_3nulls"]["null3_ratio"],
            "hvh_paralog_gap_median": results["mouse"]["hvh_3nulls"]["paralog_gap_fsize_ge2"]["median"],
            "hvh_drop_below_high_pct": results["mouse"]["hvh_self_top1_drop_below_high"]["pct_drop_below_high"],
        },
        {
            "species": "C. elegans (worm)",
            "training_status": "Zero-shot (invertebrate)",
            "n_kinases": results["worm"]["n_kinases"],
            "total_sites": results["worm"]["total_sites"],
            "hvh_gini": results["worm"]["hvh_gini"],
            "hvh_top10_share_pct": results["worm"]["hvh_top10_kinase_share_pct"],
            "hvh_zero_top1": results["worm"]["hvh_zero_top1_kinases"],
            "hvh_self_pct": results["worm"]["hvh_3nulls"]["obs_self_top1_pct"],
            "hvh_human_size_expected_pct": size_hvh["worm_191"]["expected_self_top1_pct"],
            "hvh_size_residual_pp": round(results["worm"]["hvh_3nulls"]["obs_self_top1_pct"] - size_hvh["worm_191"]["expected_self_top1_pct"], 2),
            "all_self_pct": results["worm"]["all_tiers_3nulls"]["obs_self_top1_pct"],
            "all_human_size_expected_pct": size_all["worm_191"]["expected_self_top1_pct"],
            "all_size_residual_pp": round(results["worm"]["all_tiers_3nulls"]["obs_self_top1_pct"] - size_all["worm_191"]["expected_self_top1_pct"], 2),
            "hvh_null3_ratio": results["worm"]["hvh_3nulls"]["null3_ratio"],
            "hvh_paralog_gap_median": results["worm"]["hvh_3nulls"]["paralog_gap_fsize_ge2"]["median"],
            "hvh_drop_below_high_pct": results["worm"]["hvh_self_top1_drop_below_high"]["pct_drop_below_high"],
        },
        {
            "species": "D. melanogaster (fruit_fly)",
            "training_status": "Zero-shot (invertebrate)",
            "n_kinases": results["fruit_fly"]["n_kinases"],
            "total_sites": results["fruit_fly"]["total_sites"],
            "hvh_gini": results["fruit_fly"]["hvh_gini"],
            "hvh_top10_share_pct": results["fruit_fly"]["hvh_top10_kinase_share_pct"],
            "hvh_zero_top1": results["fruit_fly"]["hvh_zero_top1_kinases"],
            "hvh_self_pct": results["fruit_fly"]["hvh_3nulls"]["obs_self_top1_pct"],
            "hvh_human_size_expected_pct": size_hvh["fly_166"]["expected_self_top1_pct"],
            "hvh_size_residual_pp": round(results["fruit_fly"]["hvh_3nulls"]["obs_self_top1_pct"] - size_hvh["fly_166"]["expected_self_top1_pct"], 2),
            "all_self_pct": results["fruit_fly"]["all_tiers_3nulls"]["obs_self_top1_pct"],
            "all_human_size_expected_pct": size_all["fly_166"]["expected_self_top1_pct"],
            "all_size_residual_pp": round(results["fruit_fly"]["all_tiers_3nulls"]["obs_self_top1_pct"] - size_all["fly_166"]["expected_self_top1_pct"], 2),
            "hvh_null3_ratio": results["fruit_fly"]["hvh_3nulls"]["null3_ratio"],
            "hvh_paralog_gap_median": results["fruit_fly"]["hvh_3nulls"]["paralog_gap_fsize_ge2"]["median"],
            "hvh_drop_below_high_pct": results["fruit_fly"]["hvh_self_top1_drop_below_high"]["pct_drop_below_high"],
        },
        {
            "species": "S. cerevisiae (byeast)",
            "training_status": "Zero-shot (fungus)",
            "n_kinases": 127,
            "total_sites": 95917,
            "hvh_gini": byeast_g["hvh_gini"],
            "hvh_top10_share_pct": byeast_g["hvh_top10_kinase_share_pct"],
            "hvh_zero_top1": byeast_g["hvh_zero_top1_kinases"],
            "hvh_self_pct": byeast_hvh["obs_self_top1_pct"],
            "hvh_human_size_expected_pct": size_hvh["byeast_127"]["expected_self_top1_pct"],
            "hvh_size_residual_pp": round(byeast_hvh["obs_self_top1_pct"] - size_hvh["byeast_127"]["expected_self_top1_pct"], 2),
            "all_self_pct": byeast_all["obs_self_top1_pct"],
            "all_human_size_expected_pct": size_all["byeast_127"]["expected_self_top1_pct"],
            "all_size_residual_pp": round(byeast_all["obs_self_top1_pct"] - size_all["byeast_127"]["expected_self_top1_pct"], 2),
            "hvh_null3_ratio": byeast_hvh["null3_ratio"],
            "hvh_paralog_gap_median": byeast_hvh["paralog_gap_fsize_ge2"]["median"],
            "hvh_drop_below_high_pct": prev["exp029_kinome_size_and_domain_shift"]["hvh_self_top1_drop_below_high_when_self_removed"]["byeast"]["pct_drop_below_high_cutoff"],
        },
        {
            "species": "S. pombe (fyeast)",
            "training_status": "Zero-shot (fungus)",
            "n_kinases": 109,
            "total_sites": 34033,
            "hvh_gini": fyeast_g["hvh_gini"],
            "hvh_top10_share_pct": fyeast_g["hvh_top10_kinase_share_pct"],
            "hvh_zero_top1": fyeast_g["hvh_zero_top1_kinases"],
            "hvh_self_pct": fyeast_hvh["obs_self_top1_pct"],
            "hvh_human_size_expected_pct": size_hvh["fyeast_109"]["expected_self_top1_pct"],
            "hvh_size_residual_pp": round(fyeast_hvh["obs_self_top1_pct"] - size_hvh["fyeast_109"]["expected_self_top1_pct"], 2),
            "all_self_pct": fyeast_all["obs_self_top1_pct"],
            "all_human_size_expected_pct": size_all["fyeast_109"]["expected_self_top1_pct"],
            "all_size_residual_pp": round(fyeast_all["obs_self_top1_pct"] - size_all["fyeast_109"]["expected_self_top1_pct"], 2),
            "hvh_null3_ratio": fyeast_hvh["null3_ratio"],
            "hvh_paralog_gap_median": fyeast_hvh["paralog_gap_fsize_ge2"]["median"],
            "hvh_drop_below_high_pct": prev["exp029_kinome_size_and_domain_shift"]["hvh_self_top1_drop_below_high_when_self_removed"]["fyeast"]["pct_drop_below_high_cutoff"],
        },
    ]

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "six_species_executive_table": six_table,
        "new_species_full_details": results,
        "yeast_gini_supplement": {"byeast": byeast_g, "fyeast": fyeast_g},
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps(six_table, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
