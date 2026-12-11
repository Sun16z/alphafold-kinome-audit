#!/usr/bin/env python3
"""
EXP-020B + EXP-021 + EXP-022 (Decisive External Ground-Truth & Cross-Species Verdict):
1. OmniPath Human Reference Benchmark (curated_ge1 & high_curation_ge3):
   - Partition kinase-protein sites into:
     Bucket A (pure_autophospho: only self annotated)
     Bucket B (pure_external_trans: only external kinase(s) annotated, NO self)
     Bucket C (both_self_and_external)
   - Measure AFK self-Top-1 rate in each bucket, true external Top-1/Top-5/Top-10 recall
     under Raw vs Dual-Track External (excluding self), and margin D(s)=A(s)-U(s) separation.
2. Large-Scale Normalization Audit across ALL matched OmniPath curated Ser/Thr sites:
   - Raw vs Column Z-score vs Lift (p / mean_k) vs Per-Kinase Percentile
   - Micro & Macro (per-kinase >=5 sites) Top-1/5/10 Recall, MTKR, auCDF@25
   - Protein-clustered paired bootstrap (B=2000) 95% CIs
3. Zero-Shot Cross-Species Self-Assignment Audit on fyeast (S. pombe) & byeast (S. cerevisiae):
   - Exact same within-family null model E[1/|F|] + protein-clustered bootstrap
   - Stratified by family size & trust tiers + Dual-Track margin D(s)
"""
import csv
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
HUMAN_CSV = DATA_ROOT / "alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = DATA_ROOT / "alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = DATA_ROOT / "external/omnipath_human_enzsub.tsv"
FYEAST_CSV = DATA_ROOT / "alphafold_kinome/fyeast/afk_phosphosite_kinase_prediction_score.csv"
FYEAST_META = DATA_ROOT / "alphafold_kinome/fyeast/afk_predicted_kinase_metadata.csv"
BYEAST_CSV = DATA_ROOT / "alphafold_kinome/byeast/afk_phosphosite_kinase_prediction_score.csv"
BYEAST_META = DATA_ROOT / "alphafold_kinome/byeast/afk_predicted_kinase_metadata.csv"
OUT_JSON = pc.RESULTS_ROOT / "exp020b_omnipath_and_yeast_verdict.json"


def load_meta(meta_path):
    acc2name, acc2group, acc2fam = {}, {}, {}
    fam_counts = Counter()
    with open(meta_path, "r", newline="") as f:
        for r in csv.DictReader(f):
            acc = r["kinase_accession"]
            acc2name[acc] = r["kinase_name"]
            acc2group[acc] = r["kinase_group"]
            acc2fam[acc] = r["kinase_family"]
            fam_counts[r["kinase_family"]] += 1
    return acc2name, acc2group, acc2fam, fam_counts


def load_omnipath(valid_kinases):
    """
    Returns dict: (sub_acc, site_str) -> dict of {enz_acc: max_curation_effort}
    Only keeps phosphorylation on S/T where enzyme is in valid_kinases.
    """
    site_map = defaultdict(dict)
    total_rows = 0
    st_phos_rows = 0
    matched_kin_rows = 0
    with open(OMNIPATH_TSV, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            total_rows += 1
            if r["modification"] != "phosphorylation":
                continue
            rt = r["residue_type"]
            if rt not in ("S", "T"):
                continue
            st_phos_rows += 1
            enz = r["enzyme"]
            if enz not in valid_kinases:
                continue
            matched_kin_rows += 1
            sub = r["substrate"]
            site = f"{rt}{r['residue_offset']}"
            ce = int(r["curation_effort"]) if r["curation_effort"].isdigit() else 0
            cur = site_map[(sub, site)].get(enz, -1)
            if ce > cur:
                site_map[(sub, site)][enz] = ce
    return site_map, {
        "total_omnipath_rows": total_rows,
        "st_phospho_rows": st_phos_rows,
        "matched_afk_kinase_rows": matched_kin_rows,
        "unique_st_sites_with_afk_kinase": len(site_map),
    }


def human_worker(start_byte, end_byte, target_sites_pkl, out_pkl):
    with open(target_sites_pkl, "rb") as f:
        kin_order, target_keys = pickle.load(f)
    n_k = len(kin_order)
    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    n_rows = 0
    # Also collect quantile histogram (1000 bins on [0,1]) per kinase for fast exact percentile!
    hist = np.zeros((n_k, 1001), dtype=np.int32)
    matched_rows = []  # (sub_acc, site, tier, etd10, vec_float32)

    with open(HUMAN_CSV, "rb") as f:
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
            sub_acc = row[2]
            site = f"{row[6]}{row[5]}"
            etd10 = float(row[8])
            tier = row[9]
            scores = json.loads(row[7])
            vec = np.array([scores[k] for k in kin_order], dtype=np.float64)
            sum_p += vec
            sum_p2 += vec * vec
            bins = np.clip((vec * 1000.0).astype(np.int32), 0, 1000)
            hist[np.arange(n_k), bins] += 1
            n_rows += 1

            # Match exact canonical accession (no isoform suffix) against OmniPath
            if (sub_acc, site) in target_keys:
                matched_rows.append((sub_acc, site, tier, etd10, vec.astype(np.float32)))

    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "n_rows": n_rows,
            "sum_p": sum_p,
            "sum_p2": sum_p2,
            "hist": hist,
            "matched_rows": matched_rows,
        }, pf)


def aucdf_at_m(ranks, m=25):
    """Same formal definition as DeepMind preprint Page 24: weight 1 at r=1, [m-(r-1)+0.5]/m for 2<=r<=m+1, 0 for r>m+1."""
    r = np.asarray(ranks, dtype=np.float64)
    w = np.where(r == 1, 1.0, np.where(r <= m + 1, (m - (r - 1.0) + 0.5) / m, 0.0))
    return float(np.mean(w)) if r.size else 0.0


def eval_rank_metrics(ranks):
    r = np.asarray(ranks, dtype=np.float64)
    if r.size == 0:
        return {}
    return {
        "n": int(r.size),
        "mtkr": round(float(np.median(r)), 2),
        "mean_rank": round(float(np.mean(r)), 2),
        "top1_pct": round(100.0 * float(np.mean(r == 1)), 2),
        "top5_pct": round(100.0 * float(np.mean(r <= 5)), 2),
        "top10_pct": round(100.0 * float(np.mean(r <= 10)), 2),
        "aucdf25": round(aucdf_at_m(r, 25), 4),
    }


def paired_cluster_bootstrap_diff(prots, r_base, r_alt, n_boot=2000, seed=42):
    """Protein-clustered bootstrap for (alt - base) on Top-10 recall, MTKR, auCDF@25."""
    by_p = defaultdict(list)
    for p, rb, ra in zip(prots, r_base, r_alt):
        by_p[p].append((rb, ra))
    p_list = list(by_p.keys())
    n_p = len(p_list)
    # Precompute arrays per protein for top10 and aucdf25; for MTKR we concatenate
    p_n = np.array([len(by_p[p]) for p in p_list], dtype=np.float64)
    p_t10_b = np.array([sum(1 for rb, _ in by_p[p] if rb <= 10) for p in p_list], dtype=np.float64)
    p_t10_a = np.array([sum(1 for _, ra in by_p[p] if ra <= 10) for p in p_list], dtype=np.float64)
    p_auc_b = np.array([sum(1.0 if rb == 1 else ((25 - (rb - 1) + 0.5) / 25.0 if rb <= 26 else 0.0) for rb, _ in by_p[p]) for p in p_list], dtype=np.float64)
    p_auc_a = np.array([sum(1.0 if ra == 1 else ((25 - (ra - 1) + 0.5) / 25.0 if ra <= 26 else 0.0) for _, ra in by_p[p]) for p in p_list], dtype=np.float64)

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_p, size=(n_boot, n_p))
    bn = p_n[idx].sum(axis=1)
    dt10 = 100.0 * (p_t10_a[idx].sum(axis=1) - p_t10_b[idx].sum(axis=1)) / bn
    dauc = (p_auc_a[idx].sum(axis=1) - p_auc_b[idx].sum(axis=1)) / bn
    obs_dt10 = 100.0 * float((p_t10_a.sum() - p_t10_b.sum()) / p_n.sum())
    obs_dauc = float((p_auc_a.sum() - p_auc_b.sum()) / p_n.sum())
    return {
        "n_proteins": n_p,
        "delta_top10_pct": round(obs_dt10, 2),
        "delta_top10_ci95": [round(float(np.percentile(dt10, 2.5)), 2), round(float(np.percentile(dt10, 97.5)), 2)],
        "delta_aucdf25": round(obs_dauc, 4),
        "delta_aucdf25_ci95": [round(float(np.percentile(dauc, 2.5)), 4), round(float(np.percentile(dauc, 97.5)), 4)],
    }


def audit_yeast_species(species_name, csv_path, meta_path):
    acc2name, acc2group, acc2fam, fam_counts = load_meta(meta_path)
    kin_set = set(acc2name.keys())
    all_recs = []
    total_sites = 0
    with open(csv_path, "r", newline="") as f:
        next(f)
        for line in f:
            row = next(csv.reader([line]))
            total_sites += 1
            sub_acc = row[2]
            if sub_acc not in kin_set:
                continue
            tier = row[9]
            scores = json.loads(row[7])
            p_self = scores[sub_acc]
            top1_k = max(scores, key=scores.get)
            ext_v = max(v for k, v in scores.items() if k != sub_acc)
            is_self = 1 if top1_k == sub_acc else 0
            all_recs.append((sub_acc, tier, p_self, ext_v, fam_counts[acc2fam[sub_acc]], is_self))

    def summarize(recs, n_boot=1000):
        by_p = defaultdict(list)
        for r in recs:
            by_p[r[0]].append((r[5], 1.0 / r[4]))
        prots = list(by_p.keys())
        if not prots:
            return {}
        arr = np.array([(len(v), sum(x[0] for x in v), sum(x[1] for x in v)) for v in [by_p[p] for p in prots]], dtype=np.float64)
        obs = float(arr[:, 1].sum() / arr[:, 0].sum())
        exp = float(arr[:, 2].sum() / arr[:, 0].sum())
        rng = np.random.default_rng(42)
        idx = rng.integers(0, len(prots), size=(n_boot, len(prots)))
        bn = arr[idx, 0].sum(axis=1)
        b_obs = arr[idx, 1].sum(axis=1) / bn
        b_rat = b_obs / (arr[idx, 2].sum(axis=1) / bn)
        self_recs = [r for r in recs if r[5] == 1]
        margins = [r[2] - r[3] for r in self_recs]
        u_vals = [r[3] for r in self_recs]
        return {
            "n_kinase_proteins": len(prots),
            "n_sites": int(arr[:, 0].sum()),
            "obs_self_top1_rate": round(obs, 4),
            "obs_ci95": [round(float(np.percentile(b_obs, 2.5)), 4), round(float(np.percentile(b_obs, 97.5)), 4)],
            "within_family_null_rate": round(exp, 4),
            "enrichment_ratio": round(obs / exp, 3) if exp > 0 else None,
            "enrichment_ci95": [round(float(np.percentile(b_rat, 2.5)), 3), round(float(np.percentile(b_rat, 97.5)), 3)],
            "median_margin_D_on_self": round(float(np.median(margins)), 4) if margins else None,
            "pct_ext_U_ge_025_on_self": round(100.0 * float(np.mean([u >= 0.25 for u in u_vals])), 2) if u_vals else None,
        }

    hvh = [r for r in all_recs if r[1] in ("high", "very high")]
    fam_bins = [("singleton_1", lambda f: f == 1), ("small_2_3", lambda f: 2 <= f <= 3), ("medium_4_9", lambda f: 4 <= f <= 9), ("large_ge10", lambda f: f >= 10)]
    return {
        "species": species_name,
        "n_kinases_in_panel": len(kin_set),
        "total_proteome_sites": total_sites,
        "all_tiers": summarize(all_recs),
        "high_plus_vh": summarize(hvh),
        "by_family_size_all": {lbl: summarize([r for r in all_recs if pred(r[4])], n_boot=500) for lbl, pred in fam_bins},
        "by_family_size_hvh": {lbl: summarize([r for r in hvh if pred(r[4])], n_boot=500) for lbl, pred in fam_bins},
    }


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--human-worker":
        human_worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
        return

    t0 = time.time()
    acc2name, acc2group, acc2fam, fam_counts = load_meta(HUMAN_META)
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    n_k = len(kin_order)

    # 1. Load OmniPath
    omni_map, omni_overview = load_omnipath(set(kin_order))
    target_keys = set(omni_map.keys())

    # 2. Parallel 8-worker scan of human AFK CSV to get exact column stats + matched OmniPath rows
    tmpdir = tempfile.mkdtemp(prefix="exp020b_")
    target_pkl = os.path.join(tmpdir, "targets.pkl")
    with open(target_pkl, "wb") as f:
        pickle.dump((kin_order, target_keys), f)

    fsize = os.path.getsize(HUMAN_CSV)
    n_workers = 8
    chunk = fsize // n_workers
    procs, pkls = [], []
    for i in range(n_workers):
        s = i * chunk
        e = fsize if i == n_workers - 1 else (i + 1) * chunk
        pkl = os.path.join(tmpdir, f"w{i}.pkl")
        pkls.append(pkl)
        procs.append(subprocess.Popen([sys.executable, __file__, "--human-worker", str(s), str(e), target_pkl, pkl]))
    for p in procs:
        if p.wait() != 0:
            raise RuntimeError("Worker failed")

    total_rows = 0
    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    hist = np.zeros((n_k, 1001), dtype=np.int64)
    matched_rows = []
    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_rows += d["n_rows"]
        sum_p += d["sum_p"]
        sum_p2 += d["sum_p2"]
        hist += d["hist"]
        matched_rows.extend(d["matched_rows"])
        os.remove(pkl)
    os.remove(target_pkl)
    os.rmdir(tmpdir)

    col_mean = sum_p / total_rows
    col_std = np.sqrt(np.maximum(sum_p2 / total_rows - col_mean ** 2, 1e-12))
    # Cumulative distribution for fast percentile rank per kinase
    cdf = np.cumsum(hist, axis=1) / float(total_rows)

    # 3. Evaluate OmniPath Reference Benchmark (curated_ge1 & high_curation_ge3)
    def run_omnipath_eval(min_ce, label):
        # Per-site best-cognate-kinase rank under Raw, Z-score, Lift, Percentile
        prots = []
        r_raw, r_z, r_lift, r_pct = [], [], [], []
        # Also per-pair for Macro (per-kinase) metrics
        per_kin_raw = defaultdict(list)
        per_kin_z = defaultdict(list)
        per_kin_lift = defaultdict(list)
        per_kin_pct = defaultdict(list)

        # Kinase-on-kinase Buckets A, B, C
        bucket_a, bucket_b, bucket_c = [], [], []

        for sub_acc, site, tier, etd10, vec in matched_rows:
            enz_dict = omni_map[(sub_acc, site)]
            true_kins = [k for k, ce in enz_dict.items() if ce >= min_ce]
            if not true_kins:
                continue
            v = vec.astype(np.float64)
            vz = (v - col_mean) / col_std
            vlift = v / np.maximum(col_mean, 1e-12)
            bins = np.clip((v * 1000.0).astype(np.int32), 0, 1000)
            vpct = cdf[np.arange(n_k), bins]

            # Conservative worst-case rank (count strictly greater + 1; for ties add ties? Use strict > + 1, standard for continuous floats)
            def get_rank(score_vec, k_idx):
                val = score_vec[k_idx]
                return int(np.sum(score_vec > val)) + 1

            t_idxs = [kin_idx[k] for k in true_kins]
            rr = min(get_rank(v, i) for i in t_idxs)
            rz = min(get_rank(vz, i) for i in t_idxs)
            rl = min(get_rank(vlift, i) for i in t_idxs)
            rp = min(get_rank(vpct, i) for i in t_idxs)

            prots.append(sub_acc)
            r_raw.append(rr)
            r_z.append(rz)
            r_lift.append(rl)
            r_pct.append(rp)

            for k, i in zip(true_kins, t_idxs):
                per_kin_raw[k].append(get_rank(v, i))
                per_kin_z[k].append(get_rank(vz, i))
                per_kin_lift[k].append(get_rank(vlift, i))
                per_kin_pct[k].append(get_rank(vpct, i))

            # Check if substrate itself is an AFK kinase
            if sub_acc in kin_idx:
                self_i = kin_idx[sub_acc]
                has_self = sub_acc in true_kins
                ext_true = [k for k in true_kins if k != sub_acc]
                p_self = float(v[self_i])
                top1_i = int(np.argmax(v))
                is_self_top1 = (top1_i == self_i)
                # External-only ranking (excluding self_i)
                v_ext = v.copy()
                v_ext[self_i] = -1.0
                u_max = float(np.max(v_ext))
                d_margin = p_self - u_max
                self_rank = get_rank(v, self_i)

                rec = {
                    "sub_acc": sub_acc,
                    "sub_name": acc2name[sub_acc],
                    "site": site,
                    "tier": tier,
                    "p_self": round(p_self, 4),
                    "u_ext_max": round(u_max, 4),
                    "margin_D": round(d_margin, 4),
                    "is_self_top1": is_self_top1,
                    "self_rank": self_rank,
                    "max_ce": max(enz_dict[k] for k in true_kins),
                }
                if has_self and not ext_true:
                    bucket_a.append(rec)
                elif (not has_self) and ext_true:
                    ext_idxs = [kin_idx[k] for k in ext_true]
                    ext_raw_rank = min(get_rank(v, i) for i in ext_idxs)
                    ext_dual_rank = min(get_rank(v_ext, i) for i in ext_idxs)
                    rec["true_ext_kinases"] = [acc2name[k] for k in ext_true]
                    rec["ext_raw_rank"] = ext_raw_rank
                    rec["ext_dual_rank"] = ext_dual_rank
                    bucket_b.append(rec)
                else:
                    ext_idxs = [kin_idx[k] for k in ext_true]
                    rec["true_ext_kinases"] = [acc2name[k] for k in ext_true]
                    rec["ext_raw_rank"] = min(get_rank(v, i) for i in ext_idxs)
                    rec["ext_dual_rank"] = min(get_rank(v_ext, i) for i in ext_idxs)
                    bucket_c.append(rec)

        # Macro metrics across kinases with >=5 sites
        qual_kins = [k for k, lst in per_kin_raw.items() if len(lst) >= 5]
        def macro_summary(pk_dict):
            if not qual_kins:
                return {}
            t10s = [100.0 * np.mean(np.array(pk_dict[k]) <= 10) for k in qual_kins]
            mtkrs = [np.median(pk_dict[k]) for k in qual_kins]
            return {
                "n_kinases_ge5_sites": len(qual_kins),
                "macro_top10_pct": round(float(np.mean(t10s)), 2),
                "macro_median_mtkr": round(float(np.median(mtkrs)), 2),
            }

        # Summarize Buckets A, B, C
        def summarize_bucket_b(b_list):
            if not b_list:
                return {}
            raw_r = np.array([x["ext_raw_rank"] for x in b_list])
            dual_r = np.array([x["ext_dual_rank"] for x in b_list])
            self_t1 = [x for x in b_list if x["is_self_top1"]]
            return {
                "n_sites": len(b_list),
                "n_self_predicted_top1": len(self_t1),
                "pct_self_predicted_top1": round(100.0 * len(self_t1) / len(b_list), 2),
                "raw_ext_top1_hits": int(np.sum(raw_r == 1)),
                "dual_ext_top1_hits": int(np.sum(dual_r == 1)),
                "new_top1_hits_rescued": int(np.sum((raw_r > 1) & (dual_r == 1))),
                "raw_ext_top1_pct": round(100.0 * float(np.mean(raw_r == 1)), 2),
                "dual_ext_top1_pct": round(100.0 * float(np.mean(dual_r == 1)), 2),
                "raw_ext_top5_pct": round(100.0 * float(np.mean(raw_r <= 5)), 2),
                "dual_ext_top5_pct": round(100.0 * float(np.mean(dual_r <= 5)), 2),
                "raw_ext_top10_pct": round(100.0 * float(np.mean(raw_r <= 10)), 2),
                "dual_ext_top10_pct": round(100.0 * float(np.mean(dual_r <= 10)), 2),
                "raw_ext_mtkr": round(float(np.median(raw_r)), 2),
                "dual_ext_mtkr": round(float(np.median(dual_r)), 2),
                "median_margin_D_when_self_top1": round(float(np.median([x["margin_D"] for x in self_t1])), 4) if self_t1 else None,
            }

        def summarize_bucket_a(a_list):
            if not a_list:
                return {}
            self_t1 = [x for x in a_list if x["is_self_top1"]]
            return {
                "n_sites": len(a_list),
                "n_self_predicted_top1": len(self_t1),
                "pct_self_predicted_top1": round(100.0 * len(self_t1) / len(a_list), 2),
                "median_margin_D_when_self_top1": round(float(np.median([x["margin_D"] for x in self_t1])), 4) if self_t1 else None,
            }

        # Top 15 highest-curation Bucket B sites where AFK predicted SELF as Top-1
        top_hijacked = sorted(
            [x for x in bucket_b if x["is_self_top1"]],
            key=lambda x: (-x["max_ce"], x["ext_raw_rank"])
        )[:15]

        # AUROC of D(s) separating Bucket A (pure_autophospho) vs Bucket B (pure_external_trans) among self-Top-1 sites
        a_d = [x["margin_D"] for x in bucket_a if x["is_self_top1"]]
        b_d = [x["margin_D"] for x in bucket_b if x["is_self_top1"]]
        auroc_d = None
        if a_d and b_d:
            wins = sum(1.0 if da > db else (0.5 if da == db else 0.0) for da in a_d for db in b_d)
            auroc_d = round(wins / (len(a_d) * len(b_d)), 4)

        return {
            "label": label,
            "min_curation_effort": min_ce,
            "n_sites_evaluated": len(r_raw),
            "n_unique_substrate_proteins": len(set(prots)),
            "n_unique_kinases_represented": len(per_kin_raw),
            "micro_metrics": {
                "raw": eval_rank_metrics(r_raw),
                "column_z_score": eval_rank_metrics(r_z),
                "lift": eval_rank_metrics(r_lift),
                "percentile": eval_rank_metrics(r_pct),
            },
            "macro_metrics": {
                "raw": macro_summary(per_kin_raw),
                "column_z_score": macro_summary(per_kin_z),
                "lift": macro_summary(per_kin_lift),
                "percentile": macro_summary(per_kin_pct),
            },
            "paired_cluster_bootstrap_vs_raw": {
                "z_score_minus_raw": paired_cluster_bootstrap_diff(prots, r_raw, r_z, n_boot=2000),
                "lift_minus_raw": paired_cluster_bootstrap_diff(prots, r_raw, r_lift, n_boot=2000),
                "percentile_minus_raw": paired_cluster_bootstrap_diff(prots, r_raw, r_pct, n_boot=2000),
            },
            "kinase_on_kinase_ground_truth": {
                "bucket_A_pure_autophospho_all_tiers": summarize_bucket_a(bucket_a),
                "bucket_A_pure_autophospho_hvh": summarize_bucket_a([x for x in bucket_a if x["tier"] in ("high", "very high")]),
                "bucket_B_pure_external_trans_all_tiers": summarize_bucket_b(bucket_b),
                "bucket_B_pure_external_trans_hvh": summarize_bucket_b([x for x in bucket_b if x["tier"] in ("high", "very high")]),
                "bucket_C_both_all_tiers": summarize_bucket_b(bucket_c),
                "margin_D_auroc_A_vs_B_among_self_top1": auroc_d,
                "top15_hijacked_pure_external_sites": top_hijacked,
            },
        }

    eval_ce1 = run_omnipath_eval(1, "omnipath_curated_ge1")
    eval_ce3 = run_omnipath_eval(3, "omnipath_high_curation_ge3")

    # 4. Cross-species zero-shot yeast audit (EXP-021)
    fyeast_res = audit_yeast_species("S. pombe (fyeast)", FYEAST_CSV, FYEAST_META)
    byeast_res = audit_yeast_species("S. cerevisiae (byeast)", BYEAST_CSV, BYEAST_META)

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "omnipath_overview": omni_overview,
        "omnipath_matched_rows_in_human_afk": len(matched_rows),
        "omnipath_curated_ge1": eval_ce1,
        "omnipath_high_curation_ge3": eval_ce3,
        "cross_species_zero_shot_yeast": {
            "fyeast_spombe": fyeast_res,
            "byeast_scerevisiae": byeast_res,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    # Print compact executive summary
    print(json.dumps({
        "omnipath_curated_ge1_micro": eval_ce1["micro_metrics"],
        "omnipath_curated_ge1_macro": eval_ce1["macro_metrics"],
        "omnipath_curated_ge1_boot": eval_ce1["paired_cluster_bootstrap_vs_raw"],
        "omnipath_curated_ge1_kok": {k: v for k, v in eval_ce1["kinase_on_kinase_ground_truth"].items() if k != "top15_hijacked_pure_external_sites"},
        "top5_hijacked": eval_ce1["kinase_on_kinase_ground_truth"]["top15_hijacked_pure_external_sites"][:5],
        "fyeast_summary": {k: v for k, v in fyeast_res.items() if k in ("n_kinases_in_panel", "total_proteome_sites", "all_tiers", "high_plus_vh")},
        "byeast_summary": {k: v for k, v in byeast_res.items() if k in ("n_kinases_in_panel", "total_proteome_sites", "all_tiers", "high_plus_vh")},
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
