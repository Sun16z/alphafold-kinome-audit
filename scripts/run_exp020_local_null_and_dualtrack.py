#!/usr/bin/env python3
"""
EXP-020A (Local Offline):
1. All-5-tier Hub Concentration & Kinase-Family-Size Confounding Audit
2. Proteome-wide Kinase-Substrate Self-Assignment Audit with Exact Denominators,
   Within-Family Null Model (Observed vs Expected 1/|F|), Stratified by Family Size
   & Kinase Group, plus Protein-Clustered Bootstrap (B=2000)
3. Dual-Track Margin Analysis: A(s)=p_self, U(s)=max_{k!=self} p(k,s), D(s)=A(s)-U(s)
4. Isoform Same-Position Flip Stability (Top1-Top2 Margin & 372-Kinase Spearman rho)
"""
import csv
import json
import math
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
AFK_CSV = DATA_ROOT / "alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
META_CSV = DATA_ROOT / "alphafold_kinome/afk_predicted_kinase_metadata.csv"
OUT_JSON = pc.RESULTS_ROOT / "exp020a_local_null_and_dualtrack.json"

TIERS = ["very low", "low", "medium", "high", "very high"]


def load_metadata():
    acc2name = {}
    acc2group = {}
    acc2fam = {}
    fam_counts = Counter()
    with open(META_CSV, "r", newline="") as f:
        for r in csv.DictReader(f):
            acc = r["kinase_accession"]
            acc2name[acc] = r["kinase_name"]
            acc2group[acc] = r["kinase_group"]
            acc2fam[acc] = r["kinase_family"]
            fam_counts[r["kinase_family"]] += 1
    return acc2name, acc2group, acc2fam, fam_counts


def gini(arr):
    a = np.asarray(arr, dtype=np.float64)
    if a.size == 0 or a.sum() == 0:
        return 0.0
    a = np.sort(a)
    n = a.size
    idx = np.arange(1, n + 1)
    return float((2.0 * np.sum(idx * a)) / (n * np.sum(a)) - (n + 1.0) / n)


def spearman_rho(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if x.size < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    rx = np.argsort(np.argsort(x)).astype(np.float64)
    ry = np.argsort(np.argsort(y)).astype(np.float64)
    return float(np.corrcoef(rx, ry)[0, 1])


def worker(start_byte, end_byte, out_pkl):
    acc2name, acc2group, acc2fam, fam_counts = load_metadata()
    kinase_accs = set(acc2name.keys())

    # Tier-specific top-1 kinase counts
    tier_top1_counts = {t: Counter() for t in TIERS}
    tier_site_counts = Counter()
    # Per-kinase ETD@10 sums for its top-1 sites (all & hvh)
    kin_etd_sum_hvh = defaultdict(float)
    kin_etd_n_hvh = Counter()

    # Self-assignment records for every site where substrate_accession (base) is a kinase in AFK
    # Store compact tuples: (sub_acc, site_str, tier, etd10, p_self, p_ext_max, ext_top1_acc, self_rank, fam_size, group, is_self_top1)
    kin_sub_records = []

    # Isoform & canonical records for stability check (only for base_accs that have isoforms)
    # We'll collect all isoform sites (acc containing '-') and we can check canonical in a fast pass or store all sites of those 135 base_accs
    iso_rows = []
    # To avoid storing all 211k vectors, we'll first scan isoform base_accs? Actually worker runs once; let's store (sub_acc, site, tier, scores_dict) ONLY for isoform rows and pass2 for their canonical partners!
    # Wait: even simpler, store isoform (base_acc, sub_acc, site, tier, top1, p1, top2, p2, scores_list)
    # We'll do a tiny 2nd pass ONLY for the ~148 canonical base_accs (takes ~1s)!
    iso_base_set = set()

    with open(AFK_CSV, "rb") as f:
        f.seek(start_byte)
        if start_byte != 0:
            f.readline()  # discard partial line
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
            res_num = row[5]
            res_name = row[6]
            site = f"{res_name}{res_num}"
            etd10 = float(row[8])
            tier = row[9]
            scores = json.loads(row[7])

            if "-" in sub_acc:
                iso_base_set.add(sub_acc.split("-")[0])

            # Find top1 and top2
            top1_k = None
            top1_v = -1.0
            for k, v in scores.items():
                if v > top1_v:
                    top1_v = v
                    top1_k = k

            tier_site_counts[tier] += 1
            tier_top1_counts[tier][top1_k] += 1
            if tier in ("high", "very high"):
                kin_etd_sum_hvh[top1_k] += etd10
                kin_etd_n_hvh[top1_k] += 1

            # Check if substrate itself is one of the 372 AFK kinases (exact accession match)
            if sub_acc in kinase_accs:
                p_self = scores[sub_acc]
                # best external kinase
                ext_k = None
                ext_v = -1.0
                better = 0
                for k, v in scores.items():
                    if k != sub_acc:
                        if v > ext_v:
                            ext_v = v
                            ext_k = k
                        if v > p_self:
                            better += 1
                self_rank = better + 1
                is_self_top1 = 1 if top1_k == sub_acc else 0
                kin_sub_records.append((
                    sub_acc, site, tier, etd10, p_self, ext_v, ext_k,
                    self_rank, fam_counts[acc2fam[sub_acc]], acc2group[sub_acc], is_self_top1
                ))

    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "tier_top1_counts": tier_top1_counts,
            "tier_site_counts": tier_site_counts,
            "kin_etd_sum_hvh": dict(kin_etd_sum_hvh),
            "kin_etd_n_hvh": dict(kin_etd_n_hvh),
            "kin_sub_records": kin_sub_records,
            "iso_base_set": iso_base_set,
        }, pf)


def isoform_stability_pass(iso_base_set, acc2name):
    """Fast single-pass over CSV extracting only rows whose base accession is in iso_base_set."""
    canon_map = {}  # (base_acc, site) -> (tier, top1, p1, top2, p2, vec)
    iso_list = []   # (base_acc, iso_acc, site, tier, top1, p1, top2, p2, vec)
    kin_order = sorted(acc2name.keys())
    with open(AFK_CSV, "r", newline="") as f:
        next(f)
        for line in f:
            # fast prefix check before csv parse
            c1 = line.find(",")
            c2 = line.find(",", c1 + 1)
            c3 = line.find(",", c2 + 1)
            sub_acc = line[c2 + 1:c3]
            base = sub_acc.split("-")[0]
            if base not in iso_base_set:
                continue
            row = next(csv.reader([line]))
            site = f"{row[6]}{row[5]}"
            tier = row[9]
            if tier not in ("high", "very high"):
                continue
            scores = json.loads(row[7])
            # top2
            k1, v1, k2, v2 = None, -1.0, None, -1.0
            for k, v in scores.items():
                if v > v1:
                    k2, v2 = k1, v1
                    k1, v1 = k, v
                elif v > v2:
                    k2, v2 = k, v
            vec = np.array([scores[k] for k in kin_order], dtype=np.float32)
            if "-" not in sub_acc:
                canon_map[(base, site)] = (tier, k1, v1, k2, v2, vec)
            else:
                iso_list.append((base, sub_acc, site, tier, k1, v1, k2, v2, vec))

    matched_same_pos = []
    flips = []
    for base, iso_acc, site, tier, k1, v1, k2, v2, vec in iso_list:
        if (base, site) in canon_map:
            ctier, ck1, cv1, ck2, cv2, cvec = canon_map[(base, site)]
            rho = spearman_rho(vec, cvec)
            # Top-10 Jaccard
            top10_iso = set(np.argsort(vec)[-10:])
            top10_can = set(np.argsort(cvec)[-10:])
            jac10 = len(top10_iso & top10_can) / len(top10_iso | top10_can)
            rec = {
                "base_acc": base,
                "isoform_acc": iso_acc,
                "site": site,
                "canon_top1": acc2name[ck1],
                "canon_p1": round(cv1, 4),
                "canon_margin_p1_p2": round(cv1 - cv2, 4),
                "iso_top1": acc2name[k1],
                "iso_p1": round(v1, 4),
                "iso_margin_p1_p2": round(v1 - v2, 4),
                "spearman_372": round(rho, 4),
                "top10_jaccard": round(jac10, 4),
                "is_flip": ck1 != k1,
            }
            matched_same_pos.append(rec)
            if ck1 != k1:
                flips.append(rec)

    return {
        "n_matched_same_pos_hvh_pairs": len(matched_same_pos),
        "n_same_pos_top1_flips": len(flips),
        "median_spearman_all_matched": round(float(np.median([r["spearman_372"] for r in matched_same_pos])), 4) if matched_same_pos else None,
        "median_top10_jaccard_all_matched": round(float(np.median([r["top10_jaccard"] for r in matched_same_pos])), 4) if matched_same_pos else None,
        "median_spearman_flips": round(float(np.median([r["spearman_372"] for r in flips])), 4) if flips else None,
        "median_iso_margin_on_flips": round(float(np.median([r["iso_margin_p1_p2"] for r in flips])), 4) if flips else None,
        "n_flips_with_margin_lt_005": sum(1 for r in flips if r["iso_margin_p1_p2"] < 0.05 and r["canon_margin_p1_p2"] < 0.05),
        "flips_detail": flips,
    }


def cluster_bootstrap_self_enrichment(records, n_boot=2000, seed=42):
    """Protein-clustered bootstrap of observed self-Top-1 rate vs within-family uniform null E[1/|F|]."""
    by_prot = defaultdict(list)
    for r in records:
        by_prot[r[0]].append((r[10], 1.0 / r[8]))  # (is_self_top1, null_prob=1/|F|)
    prots = list(by_prot.keys())
    n_p = len(prots)
    if n_p == 0:
        return {}
    # Pre-aggregate per protein: (n_sites, sum_obs, sum_exp)
    arr = np.array([(len(v), sum(x[0] for x in v), sum(x[1] for x in v)) for v in [by_prot[p] for p in prots]], dtype=np.float64)
    obs_rate = float(arr[:, 1].sum() / arr[:, 0].sum())
    exp_rate = float(arr[:, 2].sum() / arr[:, 0].sum())
    diff = obs_rate - exp_rate
    ratio = obs_rate / exp_rate if exp_rate > 0 else float("nan")

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_p, size=(n_boot, n_p))
    b_n = arr[idx, 0].sum(axis=1)
    b_obs = arr[idx, 1].sum(axis=1) / b_n
    b_exp = arr[idx, 2].sum(axis=1) / b_n
    b_diff = b_obs - b_exp
    b_ratio = b_obs / b_exp

    return {
        "n_kinase_proteins": n_p,
        "n_sites": int(arr[:, 0].sum()),
        "obs_self_top1_rate": round(obs_rate, 4),
        "obs_ci95": [round(float(np.percentile(b_obs, 2.5)), 4), round(float(np.percentile(b_obs, 97.5)), 4)],
        "within_family_null_rate": round(exp_rate, 4),
        "excess_over_null": round(diff, 4),
        "excess_ci95": [round(float(np.percentile(b_diff, 2.5)), 4), round(float(np.percentile(b_diff, 97.5)), 4)],
        "enrichment_ratio": round(ratio, 3),
        "enrichment_ci95": [round(float(np.percentile(b_ratio, 2.5)), 3), round(float(np.percentile(b_ratio, 97.5)), 3)],
    }


def main():
    if len(sys.argv) == 5 and sys.argv[1] == "--worker":
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
        return

    t0 = time.time()
    acc2name, acc2group, acc2fam, fam_counts = load_metadata()
    all_kin_accs = sorted(acc2name.keys())
    file_size = os.path.getsize(AFK_CSV)
    n_workers = 8
    chunk = file_size // n_workers

    tmpdir = tempfile.mkdtemp(prefix="exp020a_")
    procs = []
    pkls = []
    for i in range(n_workers):
        s = i * chunk
        e = file_size if i == n_workers - 1 else (i + 1) * chunk
        pkl = os.path.join(tmpdir, f"w{i}.pkl")
        pkls.append(pkl)
        p = subprocess.Popen([sys.executable, __file__, "--worker", str(s), str(e), pkl])
        procs.append(p)
    for p in procs:
        rc = p.wait()
        if rc != 0:
            raise RuntimeError(f"Worker failed with rc={rc}")

    # Merge worker outputs
    tier_top1_counts = {t: Counter() for t in TIERS}
    tier_site_counts = Counter()
    kin_etd_sum_hvh = defaultdict(float)
    kin_etd_n_hvh = Counter()
    kin_sub_records = []
    iso_base_set = set()

    for pkl in pkls:
        with open(pkl, "rb") as pf:
            d = pickle.load(pf)
        for t in TIERS:
            tier_top1_counts[t].update(d["tier_top1_counts"][t])
        tier_site_counts.update(d["tier_site_counts"])
        for k, v in d["kin_etd_sum_hvh"].items():
            kin_etd_sum_hvh[k] += v
        kin_etd_n_hvh.update(d["kin_etd_n_hvh"])
        kin_sub_records.extend(d["kin_sub_records"])
        iso_base_set.update(d["iso_base_set"])
        os.remove(pkl)
    os.rmdir(tmpdir)

    # 1. All-5-tier concentration & family-size confounding
    tier_conc = {}
    all_counts = Counter()
    hvh_counts = Counter()
    for t in TIERS:
        all_counts.update(tier_top1_counts[t])
        if t in ("high", "very high"):
            hvh_counts.update(tier_top1_counts[t])
        vec = [tier_top1_counts[t].get(k, 0) for k in all_kin_accs]
        tot = sum(vec)
        top10 = sum(sorted(vec, reverse=True)[:10])
        top20 = sum(sorted(vec, reverse=True)[:20])
        tier_conc[t] = {
            "n_sites": int(tier_site_counts[t]),
            "gini": round(gini(vec), 4),
            "top10_share_pct": round(100.0 * top10 / tot, 2) if tot else 0.0,
            "top20_share_pct": round(100.0 * top20 / tot, 2) if tot else 0.0,
            "n_zero_kinases": sum(1 for v in vec if v == 0),
        }
    for label, cnt in [("all_sites", all_counts), ("high_plus_vh", hvh_counts)]:
        vec = [cnt.get(k, 0) for k in all_kin_accs]
        tot = sum(vec)
        tier_conc[label] = {
            "n_sites": int(tot),
            "gini": round(gini(vec), 4),
            "top10_share_pct": round(100.0 * sum(sorted(vec, reverse=True)[:10]) / tot, 2),
            "top20_share_pct": round(100.0 * sum(sorted(vec, reverse=True)[:20]) / tot, 2),
            "n_zero_kinases": sum(1 for v in vec if v == 0),
        }

    # Family-size confounding correlations across 372 kinases
    fam_sizes = [fam_counts[acc2fam[k]] for k in all_kin_accs]
    hvh_top1_vec = [hvh_counts.get(k, 0) for k in all_kin_accs]
    all_top1_vec = [all_counts.get(k, 0) for k in all_kin_accs]
    mean_etd_vec = [kin_etd_sum_hvh[k] / kin_etd_n_hvh[k] for k in all_kin_accs if kin_etd_n_hvh[k] > 0]
    fam_for_etd = [fam_counts[acc2fam[k]] for k in all_kin_accs if kin_etd_n_hvh[k] > 0]
    family_confounding = {
        "spearman_fam_size_vs_hvh_top1_count": round(spearman_rho(fam_sizes, hvh_top1_vec), 4),
        "spearman_fam_size_vs_all_top1_count": round(spearman_rho(fam_sizes, all_top1_vec), 4),
        "spearman_fam_size_vs_mean_etd10_on_top1_hvh": round(spearman_rho(fam_for_etd, mean_etd_vec), 4),
        "singleton_f1_mean_hvh_top1": round(float(np.mean([hvh_counts.get(k, 0) for k in all_kin_accs if fam_counts[acc2fam[k]] == 1])), 2),
        "large_fam_ge10_mean_hvh_top1": round(float(np.mean([hvh_counts.get(k, 0) for k in all_kin_accs if fam_counts[acc2fam[k]] >= 10])), 2),
    }

    # 2. Self-assignment audit across ALL tiers and High+VH, with within-family null & cluster bootstrap
    hvh_recs = [r for r in kin_sub_records if r[2] in ("high", "very high")]
    self_by_tier = {}
    for t in TIERS:
        sub = [r for r in kin_sub_records if r[2] == t]
        self_by_tier[t] = cluster_bootstrap_self_enrichment(sub, n_boot=1000)

    self_overall_all = cluster_bootstrap_self_enrichment(kin_sub_records, n_boot=2000)
    self_overall_hvh = cluster_bootstrap_self_enrichment(hvh_recs, n_boot=2000)

    # Stratified by family size bin (on hvh_recs and all_recs)
    fam_bins = [("singleton_1", lambda f: f == 1), ("small_2_3", lambda f: 2 <= f <= 3), ("medium_4_9", lambda f: 4 <= f <= 9), ("large_ge10", lambda f: f >= 10)]
    self_by_fam_hvh = {}
    self_by_fam_all = {}
    for lbl, pred in fam_bins:
        self_by_fam_hvh[lbl] = cluster_bootstrap_self_enrichment([r for r in hvh_recs if pred(r[8])], n_boot=1000)
        self_by_fam_all[lbl] = cluster_bootstrap_self_enrichment([r for r in kin_sub_records if pred(r[8])], n_boot=1000)

    # Stratified by kinase group (on hvh_recs)
    self_by_group_hvh = {}
    for g in sorted(set(acc2group.values())):
        self_by_group_hvh[g] = cluster_bootstrap_self_enrichment([r for r in hvh_recs if r[9] == g], n_boot=1000)

    # 3. Dual-track margin D(s) = A(s) - U(s) distribution on self-Top-1 kinase-substrate sites
    def margin_summary(recs):
        self_top1 = [r for r in recs if r[10] == 1]
        margins = np.array([r[4] - r[5] for r in self_top1], dtype=np.float64)
        a_vals = np.array([r[4] for r in self_top1], dtype=np.float64)
        u_vals = np.array([r[5] for r in self_top1], dtype=np.float64)
        return {
            "n_self_top1_sites": int(len(self_top1)),
            "median_A_self": round(float(np.median(a_vals)), 4),
            "median_U_ext_max": round(float(np.median(u_vals)), 4),
            "median_margin_D": round(float(np.median(margins)), 4),
            "iqr_margin_D": [round(float(np.percentile(margins, 25)), 4), round(float(np.percentile(margins, 75)), 4)],
            "pct_razor_thin_D_le_005": round(100.0 * float(np.mean(margins <= 0.05)), 2),
            "pct_moderate_D_005_015": round(100.0 * float(np.mean((margins > 0.05) & (margins <= 0.15))), 2),
            "pct_strong_self_dom_D_gt_015": round(100.0 * float(np.mean(margins > 0.15)), 2),
            "pct_high_ext_plausibility_U_ge_025": round(100.0 * float(np.mean(u_vals >= 0.25)), 2),
        }

    # Exact denominator breakdown across all 372 kinases
    per_kin_own_all = Counter(r[0] for r in kin_sub_records)
    per_kin_own_hvh = Counter(r[0] for r in hvh_recs)
    per_kin_self_hvh = Counter(r[0] for r in hvh_recs if r[10] == 1)
    denom_audit = {
        "n_total_afk_kinases": len(all_kin_accs),
        "n_kinases_with_ge1_own_site_all": len(per_kin_own_all),
        "n_kinases_with_ge1_own_site_hvh": len(per_kin_own_hvh),
        "n_kinases_with_ge5_own_sites_hvh": sum(1 for k, c in per_kin_own_hvh.items() if c >= 5),
        "n_kinases_with_ge10_own_sites_hvh": sum(1 for k, c in per_kin_own_hvh.items() if c >= 10),
        "median_self_rate_among_ge5_own_hvh": round(float(np.median([per_kin_self_hvh[k] / c for k, c in per_kin_own_hvh.items() if c >= 5])), 4),
        "n_ge5_own_hvh_with_ge80pct_self": sum(1 for k, c in per_kin_own_hvh.items() if c >= 5 and (per_kin_self_hvh[k] / c) >= 0.8),
        "top15_highest_denom_self_dominated": sorted(
            [
                {
                    "kinase": acc2name[k],
                    "group": acc2group[k],
                    "family": acc2fam[k],
                    "fam_size": fam_counts[acc2fam[k]],
                    "own_hvh_sites": c,
                    "self_top1_hvh": per_kin_self_hvh[k],
                    "self_rate_pct": round(100.0 * per_kin_self_hvh[k] / c, 1),
                }
                for k, c in per_kin_own_hvh.items()
                if c >= 10 and (per_kin_self_hvh[k] / c) >= 0.8
            ],
            key=lambda x: (-x["own_hvh_sites"], -x["self_rate_pct"]),
        )[:15],
    }

    # 4. Isoform stability pass
    iso_stability = isoform_stability_pass(iso_base_set, acc2name)

    elapsed = round(time.time() - t0, 2)
    result = {
        "elapsed_sec": elapsed,
        "all_5_tier_concentration": tier_conc,
        "family_size_confounding": family_confounding,
        "self_assignment_vs_within_family_null": {
            "all_tiers_overall": self_overall_all,
            "high_plus_vh_overall": self_overall_hvh,
            "by_trust_tier": self_by_tier,
            "by_family_size_hvh": self_by_fam_hvh,
            "by_family_size_all": self_by_fam_all,
            "by_kinase_group_hvh": self_by_group_hvh,
        },
        "dual_track_margin_D_distribution": {
            "all_tiers": margin_summary(kin_sub_records),
            "high_plus_vh": margin_summary(hvh_recs),
        },
        "exact_denominator_audit": denom_audit,
        "isoform_stability_audit": iso_stability,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2, ensure_ascii=False))
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps({
        "family_size_confounding": family_confounding,
        "self_overall_all": self_overall_all,
        "self_overall_hvh": self_overall_hvh,
        "self_by_fam_hvh": {k: (v["obs_self_top1_rate"], v["within_family_null_rate"], v["enrichment_ratio"], v["n_sites"]) for k, v in self_by_fam_hvh.items()},
        "dual_track_margin_hvh": result["dual_track_margin_D_distribution"]["high_plus_vh"],
        "denom_audit_summary": {k: v for k, v in denom_audit.items() if k != "top15_highest_denom_self_dominated"},
        "iso_stability_summary": {k: v for k, v in iso_stability.items() if k != "flips_detail"},
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
