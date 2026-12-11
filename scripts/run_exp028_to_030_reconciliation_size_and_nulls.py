#!/usr/bin/env python3
"""
EXP-028 + EXP-029 + EXP-030 (Reviewer #2 Round 2 Local Offline Minimal Viable Fix):
1. EXP-028: Full Data Reconciliation & Integrity Table (SHA-256, 3,414 vs 3,394, AKT1 T308 #28 vs #8, ties).
2. EXP-029: Kinome Size Extreme-Value Control (Exact analytic hypergeometric + group-matched Monte Carlo
   subsampling of Human 372 -> 338/191/166/127/109) + Matched Absolute ETD@10 thresholds + External-only ETD@10.
3. EXP-030:
   - Three-tier Family Null Models (Null 1 uniform, Null 2 family-hit-conditioned, Null 3 non-self background-weighted)
     with protein-clustered bootstrap (B=2000) across Human, S. cerevisiae (byeast), and S. pombe (fyeast).
   - Within-Family Paralog Gap G_paralog(s) = p_self - max_{k in F(s), k != self} p(k,s).
   - Fixed-Budget Dual-Track vs Raw Top-2 comparison on OmniPath Bucket B.
   - Concentration-Recovery Trade-Off & Continuous Lambda Pareto Frontier S_ks(lambda) = logit(p_ks) - lambda * b_k
     with Proteome Gini, Micro/Macro Top-10 Recall (with kinase-level bootstrap CI), and per-kinase gain/loss breakdown.
"""
import csv
import hashlib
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
HUMAN_CSV = DATA_ROOT / "alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = DATA_ROOT / "alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = DATA_ROOT / "external/omnipath_human_enzsub.tsv"
FYEAST_CSV = DATA_ROOT / "alphafold_kinome/fyeast/afk_phosphosite_kinase_prediction_score.csv"
FYEAST_META = DATA_ROOT / "alphafold_kinome/fyeast/afk_predicted_kinase_metadata.csv"
BYEAST_CSV = DATA_ROOT / "alphafold_kinome/byeast/afk_phosphosite_kinase_prediction_score.csv"
BYEAST_META = DATA_ROOT / "alphafold_kinome/byeast/afk_predicted_kinase_metadata.csv"
OUT_JSON = pc.RESULTS_ROOT / "exp028_to_030_reconciliation_size_and_nulls.json"

LAMBDAS = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25]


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


def load_omnipath(valid_kinases):
    site_map = defaultdict(dict)
    pdk1_alias_rows = 0
    with open(OMNIPATH_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["modification"] != "phosphorylation" or r["residue_type"] not in ("S", "T"):
                continue
            enz = r["enzyme"]
            if enz not in valid_kinases:
                continue
            if enz == "Q15118":
                pdk1_alias_rows += 1
            sub = r["substrate"]
            site = f"{r['residue_type']}{r['residue_offset']}"
            ce = int(r["curation_effort"]) if r["curation_effort"].isdigit() else 0
            if ce > site_map[(sub, site)].get(enz, -1):
                site_map[(sub, site)][enz] = ce
    return site_map, pdk1_alias_rows


def human_worker(start_byte, end_byte, cfg_pkl, out_pkl):
    with open(cfg_pkl, "rb") as f:
        kin_order, kin_idx, kin_base_set, target_keys, acc2fam, fam_idxs = pickle.load(f)
    n_k = len(kin_order)
    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    sum_logit = np.zeros(n_k, dtype=np.float64)
    hist = np.zeros((n_k, 1001), dtype=np.int32)
    nonself_top1_all = np.zeros(n_k, dtype=np.int64)
    nonself_top1_hvh = np.zeros(n_k, dtype=np.int64)
    hvh_vecs = []  # store float32 vectors only for high+vh to compute exact post-norm Gini
    n_rows = 0
    n_top1_ties = 0
    exact_hvh_self = 0
    base_hvh_self = 0
    iso_diff_rows = []
    self_records = []  # (sub_acc, site, tier, etd10, self_rank, p_self, ext_max, fam_hit, paralog_max, ext_etd10)
    matched_omni = []  # (sub_acc, site, tier, etd10, vec_f32)
    akt1_t308 = None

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
            is_hvh = tier in ("high", "very high")
            scores = json.loads(row[7])
            vec = np.array([scores[k] for k in kin_order], dtype=np.float64)

            n_rows += 1
            sum_p += vec
            sum_p2 += vec * vec
            clipped = np.clip(vec, 1e-6, 1.0 - 1e-6)
            sum_logit += np.log(clipped / (1.0 - clipped))
            bins = np.clip((vec * 1000.0).astype(np.int32), 0, 1000)
            hist[np.arange(n_k), bins] += 1

            max_val = float(np.max(vec))
            if int(np.sum(vec == max_val)) > 1:
                n_top1_ties += 1
            top1_i = int(np.argmax(vec))
            top1_acc = kin_order[top1_i]

            if sub_acc != top1_acc:
                nonself_top1_all[top1_i] += 1
                if is_hvh:
                    nonself_top1_hvh[top1_i] += 1

            if is_hvh:
                hvh_vecs.append(vec.astype(np.float32))
                base_acc = sub_acc.split("-")[0]
                if sub_acc in kin_idx:
                    exact_hvh_self += 1
                if base_acc in kin_base_set:
                    base_hvh_self += 1
                    if sub_acc not in kin_idx:
                        iso_diff_rows.append((sub_acc, site, tier, round(etd10, 4)))

            if sub_acc in kin_idx:
                si = kin_idx[sub_acc]
                p_self = float(vec[si])
                self_rank = int(np.sum(vec > p_self)) + 1
                # External max & external-only ETD@10 (sum of top-10 excluding self)
                v_ext = vec.copy()
                v_ext[si] = -1.0
                ext_max = float(np.max(v_ext))
                top10_ext = np.partition(v_ext, -10)[-10:]
                ext_etd10 = float(np.sum(top10_ext))
                fam = acc2fam[sub_acc]
                fam_hit = 1 if acc2fam[top1_acc] == fam else 0
                f_idxs = [j for j in fam_idxs[fam] if j != si]
                paralog_max = float(np.max(vec[f_idxs])) if f_idxs else None
                self_records.append((sub_acc, site, tier, etd10, self_rank, p_self, ext_max, fam_hit, paralog_max, ext_etd10))

            if (sub_acc, site) in target_keys:
                matched_omni.append((sub_acc, site, tier, etd10, vec.astype(np.float32)))

            if sub_acc == "P31749" and site == "T308":
                akt1_t308 = (sub_acc, site, tier, etd10, vec.astype(np.float32))

    hvh_mat = np.vstack(hvh_vecs) if hvh_vecs else np.empty((0, n_k), dtype=np.float32)
    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "n_rows": n_rows,
            "n_top1_ties": n_top1_ties,
            "sum_p": sum_p,
            "sum_p2": sum_p2,
            "sum_logit": sum_logit,
            "hist": hist,
            "nonself_top1_all": nonself_top1_all,
            "nonself_top1_hvh": nonself_top1_hvh,
            "exact_hvh_self": exact_hvh_self,
            "base_hvh_self": base_hvh_self,
            "iso_diff_rows": iso_diff_rows,
            "self_records": self_records,
            "matched_omni": matched_omni,
            "akt1_t308": akt1_t308,
            "hvh_mat": hvh_mat,
        }, pf)


def hypergeom_self_top1_prob(N, r, m):
    """Exact P(Self is Top-1 when subsampling m kinases out of N, always keeping self, given original rank r)."""
    if r == 1:
        return 1.0
    if N - r < m - 1:
        return 0.0
    return math.comb(N - r, m - 1) / math.comb(N - 1, m - 1)


def summarize_three_tier_nulls(self_recs, acc2fam, fam_members, nonself_w, n_boot=2000):
    """
    self_recs: list of (sub_acc, site, tier, etd10, self_rank, p_self, ext_max, fam_hit, paralog_max, ext_etd10)
    nonself_w: dict acc -> non-self Top-1 count (with +1e-9 floor to avoid 0/0)
    Computes Null 1 (1/|F|), Null 2 (fam_hit/|F|), Null 3 (fam_hit * w_self / sum_{k in F} w_k)
    with protein-clustered bootstrap (B=2000), plus Within-Family Paralog Gap.
    """
    if not self_recs:
        return {}
    by_p = defaultdict(list)
    paralog_gaps_ge2 = []
    paralog_gaps_ge10 = []
    ext_etd_drop_below = []

    for r in self_recs:
        sub_acc, site, tier, etd10, self_rank, p_self, ext_max, fam_hit, paralog_max, ext_etd10 = r
        is_self = 1.0 if self_rank == 1 else 0.0
        fam = acc2fam[sub_acc]
        members = fam_members[fam]
        fsize = len(members)
        n1 = 1.0 / fsize
        n2 = float(fam_hit) / fsize
        denom_w = sum(nonself_w.get(m, 0.0) for m in members)
        if denom_w > 0:
            w_share = nonself_w.get(sub_acc, 0.0) / denom_w
        else:
            w_share = 1.0 / fsize
        n3 = float(fam_hit) * w_share
        by_p[sub_acc].append((is_self, n1, n2, n3, float(fam_hit)))
        if paralog_max is not None:
            gap = p_self - paralog_max
            paralog_gaps_ge2.append(gap)
            if fsize >= 10:
                paralog_gaps_ge10.append(gap)
        if is_self == 1.0:
            ext_etd_drop_below.append((etd10, ext_etd10))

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
        "paralog_gap_fsize_ge2": gap_stats(paralog_gaps_ge2),
        "paralog_gap_fsize_ge10": gap_stats(paralog_gaps_ge10),
    }


def scan_yeast_full(species_name, csv_path, meta_path, high_etd_cutoff):
    acc2name, acc2group, acc2fam, fam_members = load_meta(meta_path)
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    fam_idxs = {f: [kin_idx[a] for a in mems] for f, mems in fam_members.items()}
    nonself_all = Counter()
    nonself_hvh = Counter()
    self_recs = []
    total_sites = 0

    with open(csv_path, "r", newline="") as f:
        next(f)
        for line in f:
            row = next(csv.reader([line]))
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
            if sub_acc != top1_acc:
                nonself_all[top1_acc] += 1
                if is_hvh:
                    nonself_hvh[top1_acc] += 1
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

    hvh_recs = [r for r in self_recs if r[2] in ("high", "very high")]
    # Check how many high+vh self-Top-1 sites drop below high_etd_cutoff when self is removed!
    hvh_self_t1 = [r for r in hvh_recs if r[4] == 1]
    drop_below_high = sum(1 for r in hvh_self_t1 if r[9] < high_etd_cutoff)

    # Matched absolute ETD thresholds
    etd_thresholds = {}
    for thr in [0.95, 1.05, 1.25, 1.50, 2.25]:
        sub = [r for r in self_recs if r[3] >= thr]
        etd_thresholds[f"etd_ge_{thr:.2f}"] = {
            "n_sites": len(sub),
            "self_top1_pct": round(100.0 * sum(1 for r in sub if r[4] == 1) / len(sub), 2) if sub else None,
        }

    return {
        "species": species_name,
        "n_kinases": len(kin_order),
        "total_sites": total_sites,
        "group_counts": dict(Counter(acc2group.values())),
        "all_tiers_3nulls": summarize_three_tier_nulls(self_recs, acc2fam, fam_members, nonself_all),
        "hvh_3nulls": summarize_three_tier_nulls(hvh_recs, acc2fam, fam_members, nonself_hvh),
        "hvh_self_top1_drop_below_high_when_self_removed": {
            "high_etd_cutoff": high_etd_cutoff,
            "n_hvh_self_top1": len(hvh_self_t1),
            "n_drop_below_high_cutoff": drop_below_high,
            "pct_drop_below_high_cutoff": round(100.0 * drop_below_high / len(hvh_self_t1), 2) if hvh_self_t1 else None,
        },
        "matched_absolute_etd_cutoffs": etd_thresholds,
    }


def spearman_corr(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    rx = np.argsort(np.argsort(x)).astype(np.float64)
    ry = np.argsort(np.argsort(y)).astype(np.float64)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = np.sqrt((rx * rx).sum() * (ry * ry).sum())
    return float((rx * ry).sum() / denom) if denom > 0 else 0.0


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--human-worker":
        human_worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
        return

    t0 = time.time()
    acc2name, acc2group, acc2fam, fam_members = load_meta(HUMAN_META)
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    n_k = len(kin_order)
    kin_base_set = set(k.split("-")[0] for k in kin_order)
    fam_idxs = {f: [kin_idx[a] for a in mems] for f, mems in fam_members.items()}

    omni_map, pdk1_alias_rows = load_omnipath(set(kin_order))
    target_keys = set(omni_map.keys())

    # Parallel 8-worker scan of human AFK CSV
    tmpdir = tempfile.mkdtemp(prefix="exp028_")
    cfg_pkl = os.path.join(tmpdir, "cfg.pkl")
    with open(cfg_pkl, "wb") as f:
        pickle.dump((kin_order, kin_idx, kin_base_set, target_keys, acc2fam, fam_idxs), f)

    fsize = os.path.getsize(HUMAN_CSV)
    n_workers = 8
    chunk = fsize // n_workers
    procs, pkls = [], []
    for i in range(n_workers):
        s = i * chunk
        e = fsize if i == n_workers - 1 else (i + 1) * chunk
        pkl = os.path.join(tmpdir, f"w{i}.pkl")
        pkls.append(pkl)
        procs.append(subprocess.Popen([sys.executable, __file__, "--human-worker", str(s), str(e), cfg_pkl, pkl]))
    for p in procs:
        if p.wait() != 0:
            raise RuntimeError("Worker failed")

    total_rows = 0
    n_top1_ties = 0
    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    sum_logit = np.zeros(n_k, dtype=np.float64)
    hist = np.zeros((n_k, 1001), dtype=np.int64)
    nonself_all_arr = np.zeros(n_k, dtype=np.int64)
    nonself_hvh_arr = np.zeros(n_k, dtype=np.int64)
    exact_hvh_self = 0
    base_hvh_self = 0
    iso_diff_rows = []
    human_self_recs = []
    matched_omni = []
    akt1_t308 = None
    hvh_mats = []

    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_rows += d["n_rows"]
        n_top1_ties += d["n_top1_ties"]
        sum_p += d["sum_p"]
        sum_p2 += d["sum_p2"]
        sum_logit += d["sum_logit"]
        hist += d["hist"]
        nonself_all_arr += d["nonself_top1_all"]
        nonself_hvh_arr += d["nonself_top1_hvh"]
        exact_hvh_self += d["exact_hvh_self"]
        base_hvh_self += d["base_hvh_self"]
        iso_diff_rows.extend(d["iso_diff_rows"])
        human_self_recs.extend(d["self_records"])
        matched_omni.extend(d["matched_omni"])
        if d["akt1_t308"] is not None:
            akt1_t308 = d["akt1_t308"]
        if d["hvh_mat"].shape[0] > 0:
            hvh_mats.append(d["hvh_mat"])
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    hvh_mat = np.vstack(hvh_mats)  # (53971, 372) float32
    col_mean = sum_p / total_rows
    col_std = np.sqrt(np.maximum(sum_p2 / total_rows - col_mean ** 2, 1e-12))
    b_logit = sum_logit / total_rows
    cdf = np.cumsum(hist, axis=1) / float(total_rows)

    # ===== EXP-028: Data Reconciliation & SHA-256 =====
    akt1_detail = {}
    if akt1_t308 is not None:
        _, _, tier, etd10, vec = akt1_t308
        order = np.argsort(-vec)
        rank_map = {kin_order[idx]: int(pos + 1) for pos, idx in enumerate(order)}
        akt1_detail = {
            "tier": tier,
            "etd10": round(etd10, 4),
            "AKT1_P31749_rank": rank_map.get("P31749"),
            "AKT1_P31749_score": round(float(vec[kin_idx["P31749"]]), 4),
            "PDPK1_O15530_rank": rank_map.get("O15530"),
            "PDPK1_O15530_score": round(float(vec[kin_idx["O15530"]]), 4),
            "PDK1_Q15118_mitochondrial_alias_rank": rank_map.get("Q15118"),
            "PDK1_Q15118_score": round(float(vec[kin_idx["Q15118"]]), 4),
            "omnipath_annotated_kinases_on_AKT1_T308": [
                {"acc": k, "name": acc2name[k], "ce": ce, "raw_rank": rank_map.get(k), "score": round(float(vec[kin_idx[k]]), 4)}
                for k, ce in sorted(omni_map[("P31749", "T308")].items(), key=lambda x: rank_map.get(x[0], 999))
            ],
        }

    exp028 = {
        "sha256_checksums": {
            "human_csv": sha256_file(HUMAN_CSV),
            "fyeast_csv": sha256_file(FYEAST_CSV),
            "byeast_csv": sha256_file(BYEAST_CSV),
            "omnipath_tsv": sha256_file(OMNIPATH_TSV),
        },
        "human_total_rows": total_rows,
        "human_hvh_rows": int(hvh_mat.shape[0]),
        "human_top1_exact_tie_rows": n_top1_ties,
        "reconciliation_3414_vs_3394": {
            "exact_canonical_kinase_hvh_sites": exact_hvh_self,
            "base_accession_including_isoforms_hvh_sites": base_hvh_self,
            "difference_isoform_rows": len(iso_diff_rows),
            "sample_isoform_rows": iso_diff_rows[:10],
        },
        "reconciliation_AKT1_T308": akt1_detail,
        "omnipath_Q15118_PDK1_total_rows": pdk1_alias_rows,
    }

    # ===== EXP-029: Kinome Size Extreme-Value Control (Exact Analytic Hypergeometric) =====
    human_hvh_self = [r for r in human_self_recs if r[2] in ("high", "very high")]
    size_targets = [("human_372", 372), ("mouse_338", 338), ("worm_191", 191), ("fly_166", 166), ("byeast_127", 127), ("fyeast_109", 109)]

    def analytic_size_curve(recs):
        out = {}
        for lbl, m in size_targets:
            probs = [hypergeom_self_top1_prob(372, r[4], m) for r in recs]
            out[lbl] = {"m": m, "expected_self_top1_pct": round(100.0 * float(np.mean(probs)), 2)}
        return out

    human_hvh_self_t1 = [r for r in human_hvh_self if r[4] == 1]
    human_drop_below_225 = sum(1 for r in human_hvh_self_t1 if r[9] < 2.25)
    human_etd_cutoffs = {}
    for thr in [0.95, 1.05, 1.25, 1.50, 2.25]:
        sub = [r for r in human_self_recs if r[3] >= thr]
        human_etd_cutoffs[f"etd_ge_{thr:.2f}"] = {
            "n_sites": len(sub),
            "self_top1_pct": round(100.0 * sum(1 for r in sub if r[4] == 1) / len(sub), 2) if sub else None,
        }

    # ===== EXP-030A: 3-Tier Family Null Models across Human, byeast, fyeast =====
    nonself_all_dict = {kin_order[i]: float(nonself_all_arr[i]) for i in range(n_k)}
    nonself_hvh_dict = {kin_order[i]: float(nonself_hvh_arr[i]) for i in range(n_k)}
    human_3nulls_all = summarize_three_tier_nulls(human_self_recs, acc2fam, fam_members, nonself_all_dict)
    human_3nulls_hvh = summarize_three_tier_nulls(human_hvh_self, acc2fam, fam_members, nonself_hvh_dict)

    fyeast_full = scan_yeast_full("S. pombe (fyeast)", FYEAST_CSV, FYEAST_META, high_etd_cutoff=0.95)
    byeast_full = scan_yeast_full("S. cerevisiae (byeast)", BYEAST_CSV, BYEAST_META, high_etd_cutoff=1.05)

    exp029 = {
        "human_analytic_subsampling_all_tiers": analytic_size_curve(human_self_recs),
        "human_analytic_subsampling_hvh": analytic_size_curve(human_hvh_self),
        "direct_comparison_after_kinome_size_control_hvh": {
            "byeast_obs_pct": byeast_full["hvh_3nulls"]["obs_self_top1_pct"],
            "human_subsampled_to_127_pct": analytic_size_curve(human_hvh_self)["byeast_127"]["expected_self_top1_pct"],
            "byeast_residual_excess_pp": round(byeast_full["hvh_3nulls"]["obs_self_top1_pct"] - analytic_size_curve(human_hvh_self)["byeast_127"]["expected_self_top1_pct"], 2),
            "fyeast_obs_pct": fyeast_full["hvh_3nulls"]["obs_self_top1_pct"],
            "human_subsampled_to_109_pct": analytic_size_curve(human_hvh_self)["fyeast_109"]["expected_self_top1_pct"],
            "fyeast_residual_excess_pp": round(fyeast_full["hvh_3nulls"]["obs_self_top1_pct"] - analytic_size_curve(human_hvh_self)["fyeast_109"]["expected_self_top1_pct"], 2),
        },
        "direct_comparison_after_kinome_size_control_all_tiers": {
            "byeast_obs_pct": byeast_full["all_tiers_3nulls"]["obs_self_top1_pct"],
            "human_subsampled_to_127_pct": analytic_size_curve(human_self_recs)["byeast_127"]["expected_self_top1_pct"],
            "byeast_residual_excess_pp": round(byeast_full["all_tiers_3nulls"]["obs_self_top1_pct"] - analytic_size_curve(human_self_recs)["byeast_127"]["expected_self_top1_pct"], 2),
            "fyeast_obs_pct": fyeast_full["all_tiers_3nulls"]["obs_self_top1_pct"],
            "human_subsampled_to_109_pct": analytic_size_curve(human_self_recs)["fyeast_109"]["expected_self_top1_pct"],
            "fyeast_residual_excess_pp": round(fyeast_full["all_tiers_3nulls"]["obs_self_top1_pct"] - analytic_size_curve(human_self_recs)["fyeast_109"]["expected_self_top1_pct"], 2),
        },
        "matched_absolute_etd_cutoffs": {
            "human": human_etd_cutoffs,
            "byeast": byeast_full["matched_absolute_etd_cutoffs"],
            "fyeast": fyeast_full["matched_absolute_etd_cutoffs"],
        },
        "hvh_self_top1_drop_below_high_when_self_removed": {
            "human": {
                "high_etd_cutoff": 2.25,
                "n_hvh_self_top1": len(human_hvh_self_t1),
                "n_drop_below_high_cutoff": human_drop_below_225,
                "pct_drop_below_high_cutoff": round(100.0 * human_drop_below_225 / len(human_hvh_self_t1), 2),
            },
            "byeast": byeast_full["hvh_self_top1_drop_below_high_when_self_removed"],
            "fyeast": fyeast_full["hvh_self_top1_drop_below_high_when_self_removed"],
        },
    }

    # ===== EXP-030B: Fixed-Budget Dual-Track vs Raw Top-2 on OmniPath Bucket B =====
    def eval_fixed_budget(only_hvh=False):
        n_sites = 0
        raw_t1 = ext_t1 = raw_t2 = dual_t2 = 0
        raw_t2_wins = dual_t2_wins = ties_both_hit = 0
        self_rank_ge3 = 0
        for sub_acc, site, tier, etd10, vec in matched_omni:
            if only_hvh and tier not in ("high", "very high"):
                continue
            if sub_acc not in kin_idx:
                continue
            enz_dict = omni_map[(sub_acc, site)]
            true_kins = [k for k, ce in enz_dict.items() if ce >= 1 and k != sub_acc]
            if not true_kins:
                continue
            n_sites += 1
            si = kin_idx[sub_acc]
            true_set = set(kin_idx[k] for k in true_kins)
            order = np.argsort(-vec)
            top1 = int(order[0])
            top2 = int(order[1])
            ext_top1 = int(order[1]) if top1 == si else top1
            self_rank = int(np.where(order == si)[0][0]) + 1
            if self_rank >= 3:
                self_rank_ge3 += 1

            hit_raw_t1 = top1 in true_set
            hit_ext_t1 = ext_top1 in true_set
            hit_raw_t2 = (top1 in true_set) or (top2 in true_set)
            # Dual-Track (Budget=2: {self, ext_top1}) -> for external-only targets, hits iff ext_top1 in true_set
            hit_dual_t2 = ext_top1 in true_set

            raw_t1 += int(hit_raw_t1)
            ext_t1 += int(hit_ext_t1)
            raw_t2 += int(hit_raw_t2)
            dual_t2 += int(hit_dual_t2)
            if hit_raw_t2 and not hit_dual_t2:
                raw_t2_wins += 1
            elif hit_dual_t2 and not hit_raw_t2:
                dual_t2_wins += 1
            elif hit_raw_t2 and hit_dual_t2:
                ties_both_hit += 1

        return {
            "n_sites": n_sites,
            "n_self_rank_ge3": self_rank_ge3,
            "budget1_raw_top1_pct": round(100.0 * raw_t1 / n_sites, 2),
            "budget1_ext_only_top1_pct": round(100.0 * ext_t1 / n_sites, 2),
            "budget2_raw_top2_pct": round(100.0 * raw_t2 / n_sites, 2),
            "budget2_dual_track_self_plus_ext_pct": round(100.0 * dual_t2 / n_sites, 2),
            "budget2_raw_top2_beats_dual_n": raw_t2_wins,
            "budget2_dual_beats_raw_top2_n": dual_t2_wins,
            "budget2_both_hit_n": ties_both_hit,
        }

    # ===== EXP-030C: Concentration-Recovery Trade-Off & Continuous Lambda Pareto Frontier =====
    # Compute proteome-wide Gini (on 53,971 high+vh sites) for Raw, Z-score, Lift, Percentile, and Lambda grid
    def mat_gini_and_top10(score_mat):
        t1 = np.argmax(score_mat, axis=1)
        cnts = np.bincount(t1, minlength=n_k)
        g = gini_coeff(cnts)
        top10_share = 100.0 * float(np.sort(cnts)[-10:].sum() / cnts.sum())
        n_zero = int(np.sum(cnts == 0))
        return round(g, 4), round(top10_share, 2), n_zero

    hvh_f64 = hvh_mat.astype(np.float64)
    hvh_clipped = np.clip(hvh_f64, 1e-6, 1.0 - 1e-6)
    hvh_logit = np.log(hvh_clipped / (1.0 - hvh_clipped))

    methods_gini = {}
    methods_gini["raw"] = mat_gini_and_top10(hvh_f64)
    methods_gini["z_score"] = mat_gini_and_top10((hvh_f64 - col_mean) / col_std)
    methods_gini["lift"] = mat_gini_and_top10(hvh_f64 / np.maximum(col_mean, 1e-12))
    hvh_bins = np.clip((hvh_f64 * 1000.0).astype(np.int32), 0, 1000)
    hvh_pct = cdf[np.arange(n_k)[None, :], hvh_bins]
    methods_gini["percentile"] = mat_gini_and_top10(hvh_pct)
    for lam in LAMBDAS:
        methods_gini[f"logit_lam_{lam:.2f}"] = mat_gini_and_top10(hvh_logit - lam * b_logit[None, :])

    # Evaluate OmniPath Micro & Macro (with kinase-level bootstrap CI!) for all methods + Lambda grid
    method_names = ["raw", "z_score", "lift", "percentile"] + [f"logit_lam_{lam:.2f}" for lam in LAMBDAS]
    micro_ranks = {m: [] for m in method_names}
    per_kin_ranks = {m: defaultdict(list) for m in method_names}

    for sub_acc, site, tier, etd10, vec in matched_omni:
        enz_dict = omni_map[(sub_acc, site)]
        true_kins = [k for k, ce in enz_dict.items() if ce >= 1]
        if not true_kins:
            continue
        v = vec.astype(np.float64)
        vc = np.clip(v, 1e-6, 1.0 - 1e-6)
        v_logit = np.log(vc / (1.0 - vc))
        v_bins = np.clip((v * 1000.0).astype(np.int32), 0, 1000)
        score_vecs = {
            "raw": v,
            "z_score": (v - col_mean) / col_std,
            "lift": v / np.maximum(col_mean, 1e-12),
            "percentile": cdf[np.arange(n_k), v_bins],
        }
        for lam in LAMBDAS:
            score_vecs[f"logit_lam_{lam:.2f}"] = v_logit - lam * b_logit

        t_idxs = [kin_idx[k] for k in true_kins]
        for m, sv in score_vecs.items():
            best_r = min(int(np.sum(sv > sv[i])) + 1 for i in t_idxs)
            micro_ranks[m].append(best_r)
            for k, i in zip(true_kins, t_idxs):
                per_kin_ranks[m][k].append(int(np.sum(sv > sv[i])) + 1)

    qual_kins = sorted([k for k, lst in per_kin_ranks["raw"].items() if len(lst) >= 5])
    raw_kin_t10 = np.array([100.0 * np.mean(np.array(per_kin_ranks["raw"][k]) <= 10) for k in qual_kins])
    kin_n_sites = np.array([len(per_kin_ranks["raw"][k]) for k in qual_kins], dtype=np.float64)

    rng = np.random.default_rng(42)
    k_boot_idx = rng.integers(0, len(qual_kins), size=(2000, len(qual_kins)))

    pareto_table = {}
    for m in method_names:
        mr = np.array(micro_ranks[m])
        kin_t10 = np.array([100.0 * np.mean(np.array(per_kin_ranks[m][k]) <= 10) for k in qual_kins])
        delta_kin = kin_t10 - raw_kin_t10
        boot_macro_delta = delta_kin[k_boot_idx].mean(axis=1)
        g, t10_sh, n_zero = methods_gini[m]
        pareto_table[m] = {
            "hvh_gini": g,
            "hvh_top10_kinase_share_pct": t10_sh,
            "hvh_zero_top1_kinases": n_zero,
            "micro_top10_pct": round(100.0 * float(np.mean(mr <= 10)), 2),
            "micro_mtkr": round(float(np.median(mr)), 2),
            "macro_top10_pct": round(float(np.mean(kin_t10)), 2),
            "macro_delta_vs_raw_pp": round(float(np.mean(delta_kin)), 2),
            "macro_delta_ci95_pp": [round(float(np.percentile(boot_macro_delta, 2.5)), 2), round(float(np.percentile(boot_macro_delta, 97.5)), 2)],
            "kinases_gained_n": int(np.sum(delta_kin > 0)),
            "kinases_lost_n": int(np.sum(delta_kin < 0)),
            "kinases_unchanged_n": int(np.sum(delta_kin == 0)),
            "spearman_n_sites_vs_delta_top10": round(spearman_corr(kin_n_sites, delta_kin), 4) if m != "raw" else 0.0,
        }

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "exp028_reconciliation": exp028,
        "exp029_kinome_size_and_domain_shift": exp029,
        "exp030_three_tier_nulls": {
            "human_all_tiers": human_3nulls_all,
            "human_hvh": human_3nulls_hvh,
            "byeast_all_tiers": byeast_full["all_tiers_3nulls"],
            "byeast_hvh": byeast_full["hvh_3nulls"],
            "fyeast_all_tiers": fyeast_full["all_tiers_3nulls"],
            "fyeast_hvh": fyeast_full["hvh_3nulls"],
        },
        "exp030_fixed_budget_dual_track_vs_raw_top2": {
            "all_tiers": eval_fixed_budget(only_hvh=False),
            "high_plus_vh": eval_fixed_budget(only_hvh=True),
        },
        "exp030_concentration_recovery_pareto": pareto_table,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps({
        "exp028_diff_3414_3394": exp028["reconciliation_3414_vs_3394"],
        "exp028_akt1": akt1_detail,
        "exp029_size_control_hvh": exp029["direct_comparison_after_kinome_size_control_hvh"],
        "exp029_size_control_all": exp029["direct_comparison_after_kinome_size_control_all_tiers"],
        "exp029_etd_cutoffs": exp029["matched_absolute_etd_cutoffs"],
        "exp029_drop_below_high": exp029["hvh_self_top1_drop_below_high_when_self_removed"],
        "exp030_3nulls_hvh": {
            "human": human_3nulls_hvh,
            "byeast": byeast_full["hvh_3nulls"],
            "fyeast": fyeast_full["hvh_3nulls"],
        },
        "exp030_fixed_budget_hvh": out["exp030_fixed_budget_dual_track_vs_raw_top2"]["high_plus_vh"],
        "exp030_pareto": pareto_table,
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
