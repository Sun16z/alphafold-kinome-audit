#!/usr/bin/env python3
"""
EXP-035: Reviewer #2 Round 4 Release-Gate Blockers (B1, B3) & High-Priority CIs (Items 5, 6, 8, 10).
1. B1 & Item 6: Exact cleaned OmniPath 4-class counts/proportions + protein-clustered bootstrap AUROC CIs
   for BOTH all autocatalysis (272) and strict ECO:0000269 (205).
2. B3: Exact 48-row -> 44-pair reconciliation, 3 flipped sites audit, and proteome-wide (211,888 sites)
   Pearson/Spearman correlation between mitochondrial PDK1 (Q15118) and PDPK1 (O15530).
3. Item 5 & Item 8: Bucket B (high+vh n=362 AND all_tiers) with protein-clustered bootstrap 95% CIs;
   Logit lambda curve (0.0..1.0) Macro Top-10 gain vs Raw with kinase-clustered 95% CIs;
   ETD removal excess drop (+8.31 pp vs matched non-kinase) with protein-clustered 95% CI.
4. Item 10: Kinase-only ETD-bin-matched control (Kinase Self-Top-1 vs ETD-matched Kinase Ext-Top-1) + 95% CI.
"""
import csv
import json
import os
import pickle
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, pearsonr

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_CSV = BASE / "data/alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = BASE / "data/external/omnipath_human_enzsub.tsv"
UNIPROT_TSV = BASE / "data/external/uniprot_human_kinases_mod_res.tsv"
OUT_JSON = BASE / "alphafold-kinome-audit/results/exp035_round4_blockers_and_cis.json"
OUT_JSON_MAIN = BASE / "results/exp035_round4_blockers_and_cis.json"

MITO_PDK_ACCS = {"Q15118", "Q15119", "Q15120", "Q16654"}
MITO_TRUE_SUBS = {"P08559", "P29803", "P11177"}


def load_meta():
    acc2name = {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            acc2name[r["kinase_accession"]] = r["kinase_name"]
    return acc2name


def load_omnipath_detailed(valid_kinases):
    raw_map = defaultdict(dict)
    clean_map = defaultdict(dict)
    ambig_rows = []
    with open(OMNIPATH_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["modification"] != "phosphorylation" or r["residue_type"] not in ("S", "T"):
                continue
            enz = r["enzyme"]
            if enz not in valid_kinases:
                continue
            sub = r["substrate"]
            site = f"{r['residue_type']}{r['residue_offset']}"
            ce = int(r["curation_effort"]) if r["curation_effort"].isdigit() else 0
            if ce < 1:
                continue
            if ce > raw_map[(sub, site)].get(enz, -1):
                raw_map[(sub, site)][enz] = ce
            if enz in MITO_PDK_ACCS and sub not in MITO_TRUE_SUBS:
                ambig_rows.append((enz, sub, site, ce, r.get("sources", "")))
                continue
            if ce > clean_map[(sub, site)].get(enz, -1):
                clean_map[(sub, site)][enz] = ce
    return raw_map, clean_map, ambig_rows


def parse_uniprot_autophospho(valid_kinases):
    auto_all, auto_eco269 = {}, {}
    mod_re = re.compile(r'MOD_RES\s+(\d+);\s*/note="([^"]+)"(?:;\s*/evidence="([^"]+)")?')
    with open(UNIPROT_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["Entry"]
            if acc not in valid_kinases:
                continue
            ft = r.get("Modified residue", "")
            for m in mod_re.finditer(ft):
                pos, note, ev = m.group(1), m.group(2), m.group(3) or ""
                nl = note.lower()
                if "autocatalysis" not in nl:
                    continue
                res = "S" if "phosphoserine" in nl else ("T" if "phosphothreonine" in nl else None)
                if not res:
                    continue
                key = (acc, f"{res}{pos}")
                auto_all[key] = ev
                if "ECO:0000269" in ev:
                    auto_eco269[key] = ev
    return auto_all, auto_eco269


def worker(start_byte, end_byte, cfg_pkl, out_pkl):
    with open(cfg_pkl, "rb") as f:
        kin_order, kin_idx, target_keys = pickle.load(f)
    n_k = len(kin_order)
    idx_q15118 = kin_idx["Q15118"]
    idx_o15530 = kin_idx["O15530"]
    idx_q15119 = kin_idx["Q15119"]

    sum_logit = np.zeros(n_k, dtype=np.float64)
    n_rows = 0
    matched_omni = []
    kin_self_recs = []
    # Store (prot_acc, etd10, drop_flag) for protein-clustered bootstrap
    hvh_kin_self_t1 = []
    hvh_kin_ext_t1 = []
    hvh_nonkin = []
    pdk_scores = []  # (q15118, o15530, q15119, top10_q15118, top10_o15530)

    with open(HUMAN_CSV, "rb") as f:
        f.seek(start_byte)
        if start_byte != 0:
            f.readline()
        while True:
            if f.tell() >= end_byte:
                break
            raw = f.readline()
            if not raw:
                break
            row = next(csv.reader([raw.decode("utf-8")]))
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
            vc = np.clip(vec, 1e-6, 1.0 - 1e-6)
            sum_logit += np.log(vc / (1.0 - vc))

            # Track Q15118 vs O15530 proteome-wide
            s_q18 = float(vec[idx_q15118])
            s_o30 = float(vec[idx_o15530])
            s_q19 = float(vec[idx_q15119])
            t10_cut = float(np.partition(vec, -10)[-10])
            pdk_scores.append((s_q18, s_o30, s_q19, 1 if s_q18 >= t10_cut else 0, 1 if s_o30 >= t10_cut else 0))

            if is_hvh:
                top11 = np.sort(np.partition(vec, -11)[-11:])
                drop_flag = 1 if float(np.sum(top11[:10])) < 2.25 else 0
                if sub_acc in kin_idx:
                    si = kin_idx[sub_acc]
                    if int(np.argmax(vec)) == si:
                        hvh_kin_self_t1.append((sub_acc, etd10, drop_flag))
                    else:
                        hvh_kin_ext_t1.append((sub_acc, etd10, drop_flag))
                else:
                    hvh_nonkin.append((sub_acc, etd10, drop_flag))

            if sub_acc in kin_idx:
                si = kin_idx[sub_acc]
                p_self = float(vec[si])
                self_rank = int(np.sum(vec > p_self)) + 1
                v_ext = vec.copy()
                v_ext[si] = -1.0
                u_ext = float(np.max(v_ext))
                kin_self_recs.append((sub_acc, site, tier, etd10, self_rank, p_self, u_ext, p_self - u_ext))

            if (sub_acc, site) in target_keys:
                matched_omni.append((sub_acc, site, tier, etd10, vec.astype(np.float32)))

    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "n_rows": n_rows,
            "sum_logit": sum_logit,
            "matched_omni": matched_omni,
            "kin_self_recs": kin_self_recs,
            "hvh_kin_self_t1": hvh_kin_self_t1,
            "hvh_kin_ext_t1": hvh_kin_ext_t1,
            "hvh_nonkin": hvh_nonkin,
            "pdk_scores": np.array(pdk_scores, dtype=np.float32),
        }, pf)


def fast_auroc(x, y):
    xs = np.sort(x)
    ys = np.sort(y)
    lt = np.searchsorted(ys, xs, side="left")
    le = np.searchsorted(ys, xs, side="right")
    return float(np.sum(lt + 0.5 * (le - lt)) / (xs.size * ys.size))


def clustered_auroc_ci(a_recs, b_recs, val_idx, n_boot=2000, seed=42):
    a_by_p, b_by_p = defaultdict(list), defaultdict(list)
    for r in a_recs:
        a_by_p[r[0]].append(r[val_idx])
    for r in b_recs:
        b_by_p[r[0]].append(r[val_idx])
    a_arrs = [np.array(v, dtype=np.float64) for v in a_by_p.values()]
    b_arrs = [np.array(v, dtype=np.float64) for v in b_by_p.values()]
    all_a = np.concatenate(a_arrs)
    all_b = np.concatenate(b_arrs)
    obs = fast_auroc(all_a, all_b)
    rng = np.random.default_rng(seed)
    na, nb = len(a_arrs), len(b_arrs)
    boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        xa = np.concatenate([a_arrs[i] for i in rng.integers(0, na, size=na)])
        xb = np.concatenate([b_arrs[i] for i in rng.integers(0, nb, size=nb)])
        boots[b] = fast_auroc(xa, xb)
    return {
        "n_sites_A": int(all_a.size),
        "n_prots_A": na,
        "n_sites_B": int(all_b.size),
        "n_prots_B": nb,
        "auroc": round(obs, 4),
        "cluster_boot_ci95": [round(float(np.percentile(boots, 2.5)), 4), round(float(np.percentile(boots, 97.5)), 4)],
    }


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--worker":
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
        return

    t0 = time.time()
    acc2name = load_meta()
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    n_k = len(kin_order)
    valid_set = set(kin_order)

    raw_omni, clean_omni, ambig_rows = load_omnipath_detailed(valid_set)
    auto_all, auto_eco269 = parse_uniprot_autophospho(valid_set)
    target_keys = set(raw_omni.keys())

    tmpdir = tempfile.mkdtemp(prefix="exp035_")
    cfg_pkl = os.path.join(tmpdir, "cfg.pkl")
    with open(cfg_pkl, "wb") as f:
        pickle.dump((kin_order, kin_idx, target_keys), f)

    fsize = os.path.getsize(HUMAN_CSV)
    n_workers = 8
    chunk = fsize // n_workers
    procs, pkls = [], []
    for i in range(n_workers):
        s = i * chunk
        e = fsize if i == n_workers - 1 else (i + 1) * chunk
        pkl = os.path.join(tmpdir, f"w{i}.pkl")
        pkls.append(pkl)
        procs.append(subprocess.Popen([sys.executable, __file__, "--worker", str(s), str(e), cfg_pkl, pkl]))
    for p in procs:
        if p.wait() != 0:
            raise RuntimeError("Worker failed")

    total_rows = 0
    sum_logit = np.zeros(n_k, dtype=np.float64)
    matched_omni = []
    kin_self_recs = []
    hvh_kin_self_t1, hvh_kin_ext_t1, hvh_nonkin = [], [], []
    pdk_chunks = []

    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_rows += d["n_rows"]
        sum_logit += d["sum_logit"]
        matched_omni.extend(d["matched_omni"])
        kin_self_recs.extend(d["kin_self_recs"])
        hvh_kin_self_t1.extend(d["hvh_kin_self_t1"])
        hvh_kin_ext_t1.extend(d["hvh_kin_ext_t1"])
        hvh_nonkin.extend(d["hvh_nonkin"])
        pdk_chunks.append(d["pdk_scores"])
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    b_logit = sum_logit / total_rows
    pdk_mat = np.vstack(pdk_chunks)

    # ===== 1. B1 & Item 6: Cleaned OmniPath 4-Class Exact Counts + Strict ECO:0000269 =====
    def summarize_4class(auto_dict, recs):
        buckets = {"A_only": [], "AB_both": [], "B_only": [], "Unlabeled": []}
        for r in recs:
            key = (r[0], r[1])
            in_a = key in auto_dict
            in_b = key in clean_omni and any(k != r[0] for k in clean_omni[key])
            if in_a and not in_b:
                buckets["A_only"].append(r)
            elif in_a and in_b:
                buckets["AB_both"].append(r)
            elif (not in_a) and in_b:
                buckets["B_only"].append(r)
            else:
                buckets["Unlabeled"].append(r)
        summary = {}
        for name, lst in buckets.items():
            n = len(lst)
            st1 = sum(1 for r in lst if r[4] == 1)
            summary[name] = {
                "n_sites": n,
                "n_prots": len(set(r[0] for r in lst)),
                "self_top1_n": st1,
                "self_top1_pct": round(100.0 * st1 / n, 2) if n else None,
            }
        return buckets, summary

    hvh_recs = [r for r in kin_self_recs if r[2] in ("high", "very high")]
    b_all_272, s_all_272 = summarize_4class(auto_all, kin_self_recs)
    b_hvh_272, s_hvh_272 = summarize_4class(auto_all, hvh_recs)
    b_all_eco, s_all_eco = summarize_4class(auto_eco269, kin_self_recs)
    b_hvh_eco, s_hvh_eco = summarize_4class(auto_eco269, hvh_recs)

    b1_item6 = {
        "b1_explanation": "85.05% (165/194) was from uncleaned OmniPath (EXP-032); cleaning moved 2 sites from AB_both (78->76) into A_only (194->196).",
        "cleaned_omnipath_all_autocatalysis_272": {
            "all_tiers": s_all_272,
            "high_plus_vh": s_hvh_272,
        },
        "cleaned_omnipath_strict_eco269_205": {
            "all_tiers": s_all_eco,
            "high_plus_vh": s_hvh_eco,
            "clustered_auroc_all_tiers_A_vs_B": {
                "p_self": clustered_auroc_ci(b_all_eco["A_only"], b_all_eco["B_only"], 5),
                "margin_D": clustered_auroc_ci(b_all_eco["A_only"], b_all_eco["B_only"], 7),
            },
            "clustered_auroc_hvh_self_top1_A_vs_B": {
                "p_self": clustered_auroc_ci(
                    [r for r in b_hvh_eco["A_only"] if r[4] == 1],
                    [r for r in b_hvh_eco["B_only"] if r[4] == 1],
                    5,
                ),
                "margin_D": clustered_auroc_ci(
                    [r for r in b_hvh_eco["A_only"] if r[4] == 1],
                    [r for r in b_hvh_eco["B_only"] if r[4] == 1],
                    7,
                ),
            },
        },
    }

    # ===== 2. B3: Exact 48->44 Diff Reconciliation & Q15118 vs O15530 Proteome Correlation =====
    omni_lookup = {(sub, site): vec.astype(np.float64) for sub, site, tier, etd10, vec in matched_omni}
    unique_ambig_pairs = sorted(set((enz, sub, site) for enz, sub, site, ce, src in ambig_rows))
    in_afk_ambig = [p for p in unique_ambig_pairs if (p[1], p[2]) in omni_lookup]
    not_in_afk_ambig = [p for p in unique_ambig_pairs if (p[1], p[2]) not in omni_lookup]

    ambig_pair_hits = 0
    dropped_sites = []
    flipped_retained_sites = []
    for sub, site, tier, etd10, vec in matched_omni:
        v = vec.astype(np.float64)
        raw_kins = list(raw_omni.get((sub, site), {}).keys())
        cln_kins = list(clean_omni.get((sub, site), {}).keys())
        if len(raw_kins) == len(cln_kins):
            continue
        raw_ranks = {k: int(np.sum(v > v[kin_idx[k]])) + 1 for k in raw_kins}
        raw_hit = min(raw_ranks.values()) <= 10
        removed_kins = [k for k in raw_kins if k not in cln_kins]
        for rk in removed_kins:
            if raw_ranks[rk] <= 10:
                ambig_pair_hits += 1
        if not cln_kins:
            dropped_sites.append({
                "substrate": sub, "site": site, "removed_kinases": removed_kins,
                "removed_ranks": {k: raw_ranks[k] for k in removed_kins},
                "was_top10_hit": raw_hit,
            })
        else:
            cln_hit = min(raw_ranks[k] for k in cln_kins) <= 10
            if raw_hit and not cln_hit:
                flipped_retained_sites.append({
                    "substrate": sub, "site": site,
                    "removed_kinases": {k: raw_ranks[k] for k in removed_kins},
                    "retained_kinases": {k: raw_ranks[k] for k in cln_kins},
                })

    q18 = pdk_mat[:, 0]
    o30 = pdk_mat[:, 1]
    q19 = pdk_mat[:, 2]
    t10_q18 = pdk_mat[:, 3] == 1
    t10_o30 = pdk_mat[:, 4] == 1
    b3_audit = {
        "raw_ambiguous_omnipath_rows": len(ambig_rows),
        "unique_ambiguous_pairs_in_omnipath": len(unique_ambig_pairs),
        "ambiguous_pairs_present_in_human_afk_csv": len(in_afk_ambig),
        "ambiguous_pairs_absent_from_human_afk_csv": len(not_in_afk_ambig),
        "ambiguous_pairs_top10_hits": ambig_pair_hits,
        "ambiguous_pairs_top10_hit_rate_pct": round(100.0 * ambig_pair_hits / len(in_afk_ambig), 2),
        "n_dropped_sites": len(dropped_sites),
        "n_dropped_sites_that_were_top10_hits": sum(1 for x in dropped_sites if x["was_top10_hit"]),
        "n_retained_sites_flipped_hit_to_miss": len(flipped_retained_sites),
        "flipped_retained_sites_detail": flipped_retained_sites,
        "proteome_wide_Q15118_vs_O15530_correlation": {
            "n_sites": int(pdk_mat.shape[0]),
            "pearson_r_Q15118_vs_O15530": round(float(pearsonr(q18, o30)[0]), 4),
            "spearman_rho_Q15118_vs_O15530": round(float(spearmanr(q18, o30)[0]), 4),
            "pearson_r_Q15118_vs_Q15119": round(float(pearsonr(q18, q19)[0]), 4),
            "spearman_rho_Q15118_vs_Q15119": round(float(spearmanr(q18, q19)[0]), 4),
            "Q15118_top10_count": int(np.sum(t10_q18)),
            "O15530_top10_count": int(np.sum(t10_o30)),
            "both_in_top10_count": int(np.sum(t10_q18 & t10_o30)),
            "jaccard_top10_overlap": round(float(np.sum(t10_q18 & t10_o30) / np.sum(t10_q18 | t10_o30)), 4),
        },
    }

    # ===== 3. Item 5 & Item 8: Bucket B (hvh & all_tiers) + Logit lambda curve + ETD CIs =====
    rng = np.random.default_rng(42)
    N_BOOT = 2000

    def eval_bucket_b_ci(hvh_only=True):
        by_prot = defaultdict(list)
        for sub_acc, site, tier, etd10, vec in matched_omni:
            if sub_acc not in kin_idx:
                continue
            if hvh_only and tier not in ("high", "very high"):
                continue
            enz_dict = clean_omni.get((sub_acc, site))
            if not enz_dict:
                continue
            ext_true = [k for k in enz_dict if k != sub_acc]
            if not ext_true:
                continue
            si = kin_idx[sub_acc]
            order = np.argsort(-vec)
            top1 = int(order[0])
            ext_top1 = int(order[1]) if top1 == si else top1
            tset = set(kin_idx[k] for k in ext_true)
            by_prot[sub_acc].append((1 if top1 == si else 0, 1 if top1 in tset else 0, 1 if ext_top1 in tset else 0))

        prots = list(by_prot.keys())
        arrs = [np.array(by_prot[p], dtype=np.float64) for p in prots]
        full = np.vstack(arrs)
        obs = np.mean(full, axis=0) * 100.0
        obs_gain = obs[2] - obs[1]
        n_p = len(arrs)
        b_self, b_raw, b_dual, b_gain = np.empty(N_BOOT), np.empty(N_BOOT), np.empty(N_BOOT), np.empty(N_BOOT)
        for b in range(N_BOOT):
            m = np.vstack([arrs[i] for i in rng.integers(0, n_p, size=n_p)])
            means = np.mean(m, axis=0) * 100.0
            b_self[b], b_raw[b], b_dual[b], b_gain[b] = means[0], means[1], means[2], means[2] - means[1]
        return {
            "n_sites": int(full.shape[0]),
            "n_prots": n_p,
            "self_top1_pct": round(float(obs[0]), 2),
            "self_top1_ci95": [round(float(np.percentile(b_self, 2.5)), 2), round(float(np.percentile(b_self, 97.5)), 2)],
            "raw_ext_top1_pct": round(float(obs[1]), 2),
            "raw_ext_top1_ci95": [round(float(np.percentile(b_raw, 2.5)), 2), round(float(np.percentile(b_raw, 97.5)), 2)],
            "dual_ext_top1_pct": round(float(obs[2]), 2),
            "dual_ext_top1_ci95": [round(float(np.percentile(b_dual, 2.5)), 2), round(float(np.percentile(b_dual, 97.5)), 2)],
            "dual_minus_raw_pp": round(float(obs_gain), 2),
            "dual_minus_raw_ci95": [round(float(np.percentile(b_gain, 2.5)), 2), round(float(np.percentile(b_gain, 97.5)), 2)],
        }

    bucket_b_res = {
        "cleaned_high_plus_vh": eval_bucket_b_ci(hvh_only=True),
        "cleaned_all_tiers": eval_bucket_b_ci(hvh_only=False),
    }

    # Logit lambda curve on cleaned OmniPath with kinase-clustered 95% CIs
    lambdas = [0.0, 0.10, 0.25, 0.40, 0.50, 0.75, 1.00]
    per_kin_hit = {lam: defaultdict(list) for lam in lambdas}
    site_hit = {lam: [] for lam in lambdas}
    for sub_acc, site, tier, etd10, vec in matched_omni:
        enz_dict = clean_omni.get((sub_acc, site))
        if not enz_dict:
            continue
        true_kins = list(enz_dict.keys())
        t_idxs = [kin_idx[k] for k in true_kins]
        v = vec.astype(np.float64)
        vc = np.clip(v, 1e-6, 1.0 - 1e-6)
        vl = np.log(vc / (1.0 - vc))
        for lam in lambdas:
            sv = v if lam == 0.0 else (vl - lam * b_logit)
            rs = [int(np.sum(sv > sv[i])) + 1 for i in t_idxs]
            site_hit[lam].append(1 if min(rs) <= 10 else 0)
            for k, rval in zip(true_kins, rs):
                per_kin_hit[lam][k].append(1 if rval <= 10 else 0)

    qual_kins = sorted([k for k, lst in per_kin_hit[0.0].items() if len(lst) >= 5])
    n_qk = len(qual_kins)
    raw_k_rates = np.array([100.0 * np.mean(per_kin_hit[0.0][k]) for k in qual_kins])
    boot_k_idx = rng.integers(0, n_qk, size=(N_BOOT, n_qk))
    logit_curve = []
    for lam in lambdas:
        k_rates = np.array([100.0 * np.mean(per_kin_hit[lam][k]) for k in qual_kins])
        diffs = k_rates - raw_k_rates
        obs_macro = float(np.mean(k_rates))
        obs_diff = float(np.mean(diffs))
        b_diffs = np.mean(diffs[boot_k_idx], axis=1)
        logit_curve.append({
            "lambda": lam,
            "site_top10_pct": round(100.0 * float(np.mean(site_hit[lam])), 2),
            "macro_top10_pct": round(obs_macro, 2),
            "macro_diff_vs_raw_pp": round(obs_diff, 2),
            "macro_diff_kinase_boot_ci95": [
                round(float(np.percentile(b_diffs, 2.5)), 2),
                round(float(np.percentile(b_diffs, 97.5)), 2),
            ],
        })

    # ===== 4. Item 8 & Item 10: ETD Matched Controls (Non-Kinase AND Kinase-Only) with Protein-Clustered CIs =====
    def matched_etd_boot(case_recs, ctrl_recs, bin_w=0.05):
        ctrl_bins = defaultdict(list)
        for p, etd, flg in ctrl_recs:
            b = int(round((etd - 2.25) / bin_w))
            ctrl_bins[b].append(flg)
        ctrl_bin_mean = {b: float(np.mean(v)) for b, v in ctrl_bins.items()}

        case_by_p = defaultdict(list)
        unmatched = 0
        for p, etd, flg in case_recs:
            b = int(round((etd - 2.25) / bin_w))
            if b in ctrl_bin_mean:
                case_by_p[p].append((flg, ctrl_bin_mean[b]))
            else:
                unmatched += 1
        case_arrs = [np.array(v, dtype=np.float64) for v in case_by_p.values()]
        full_case = np.vstack(case_arrs)
        obs_case = float(np.mean(full_case[:, 0])) * 100.0
        obs_exp = float(np.mean(full_case[:, 1])) * 100.0
        obs_diff = obs_case - obs_exp

        # Two-sample protein-clustered bootstrap (resample case proteins AND ctrl proteins)
        ctrl_by_p = defaultdict(list)
        for p, etd, flg in ctrl_recs:
            b = int(round((etd - 2.25) / bin_w))
            ctrl_by_p[p].append((b, flg))
        ctrl_p_list = list(ctrl_by_p.values())
        n_cp = len(case_arrs)
        n_qp = len(ctrl_p_list)

        # Pre-index case bins per protein for fast two-sample bootstrap
        case_bins_by_p = []
        for p, etd, flg in case_recs:
            pass
        case_p_tuples = []
        for p, items in case_by_p.items():
            # rebuild with bin
            pass
        # Faster clean rebuild:
        case_p_map = defaultdict(list)
        for p, etd, flg in case_recs:
            b = int(round((etd - 2.25) / bin_w))
            if b in ctrl_bin_mean:
                case_p_map[p].append((b, flg))
        case_p_list = list(case_p_map.values())

        boots = np.empty(N_BOOT, dtype=np.float64)
        for bi in range(N_BOOT):
            # resample control proteins to get bin expectations
            c_sum = defaultdict(int)
            c_cnt = defaultdict(int)
            for idx in rng.integers(0, n_qp, size=n_qp):
                for b, flg in ctrl_p_list[idx]:
                    c_sum[b] += flg
                    c_cnt[b] += 1
            # resample case proteins
            tot_case = 0.0
            tot_exp = 0.0
            tot_n = 0
            for idx in rng.integers(0, len(case_p_list), size=len(case_p_list)):
                for b, flg in case_p_list[idx]:
                    if c_cnt[b] > 0:
                        tot_case += flg
                        tot_exp += c_sum[b] / c_cnt[b]
                        tot_n += 1
            boots[bi] = 100.0 * (tot_case - tot_exp) / tot_n

        return {
            "n_matched_case_sites": int(full_case.shape[0]),
            "n_case_prots": len(case_p_list),
            "n_ctrl_sites": len(ctrl_recs),
            "n_ctrl_prots": n_qp,
            "n_unmatched_case_sites": unmatched,
            "case_drop_pct": round(obs_case, 2),
            "matched_ctrl_expected_drop_pct": round(obs_exp, 2),
            "excess_drop_pp": round(obs_diff, 2),
            "excess_drop_two_sample_cluster_ci95": [
                round(float(np.percentile(boots, 2.5)), 2),
                round(float(np.percentile(boots, 97.5)), 2),
            ],
        }

    etd_cis = {
        "kinase_self_vs_matched_nonkinase": matched_etd_boot(hvh_kin_self_t1, hvh_nonkin, bin_w=0.05),
        "kinase_self_vs_matched_kinase_ext_item10": matched_etd_boot(hvh_kin_self_t1, hvh_kin_ext_t1, bin_w=0.05),
    }

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "b1_and_item6_autophospho_reconciliation": b1_item6,
        "b3_pdk_diff_and_proteome_correlation": b3_audit,
        "item5_and_item8_bucket_b_cis": bucket_b_res,
        "item8_logit_lambda_curve_cis": logit_curve,
        "item8_and_item10_etd_matched_cis": etd_cis,
    }
    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(txt)


if __name__ == "__main__":
    main()
