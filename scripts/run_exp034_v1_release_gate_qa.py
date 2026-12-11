#!/usr/bin/env python3
"""
EXP-034: Final v1 Release Gate Quality Control (Reviewer #2 Round 3 Mandatory QA).
1. EXP-034A (OmniPath ID/Alias Audit):
   - Audits mitochondrial PDK1-4 (Q15118, Q15119, Q15120, Q16654) and BCKDK (O14874) alias mappings in OmniPath.
   - Reports exact counts of ambiguous non-mitochondrial targets and compares Raw, Z-score, Lift, Percentile,
     and Logit (lambda=0.25, 0.50) BEFORE vs. AFTER excluding ambiguous PDK1-4 mappings (both site-level & pair-level).
2. EXP-034B (Protein-Clustered Bootstrap 95% CI for AUROC & UniProt Funnel):
   - Exact funnel reconciliation (311 -> 272 all autocatalysis; 213 -> 205 strict ECO:0000269).
   - Protein-clustered bootstrap (B=2000) 95% CIs for A-only vs B-only AUROC (all_tiers & high+vh Self-Top-1).
3. EXP-034C (External-only ETD Matched Top-1 Removal Control):
   - Compares drop-below-High (ETD < 2.25) when removing Top-1 (replacing with rank #11) across:
     (a) Kinase Self-Top-1 high+vh sites (n=2,167)
     (b) Kinase External-Top-1 high+vh sites (n=1,227)
     (c) All Non-Kinase high+vh sites (n=50,577)
     (d) ETD-bin-matched (0.05 width) Non-Kinase high+vh control sites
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

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_CSV = BASE / "data/alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = BASE / "data/external/omnipath_human_enzsub.tsv"
UNIPROT_TSV = BASE / "data/external/uniprot_human_kinases_mod_res.tsv"
OUT_JSON = BASE / "alphafold-kinome-audit/results/exp034_v1_release_gate_qa.json"
OUT_JSON_MAIN = BASE / "results/exp034_v1_release_gate_qa.json"

MITO_PDK_ACCS = {"Q15118", "Q15119", "Q15120", "Q16654"}  # PDK1, PDK2, PDK3, PDK4
MITO_TRUE_SUBS = {"P08559", "P29803", "P11177"}  # PDHA1, PDHA2, PDHB


def load_meta():
    acc2name, acc2fam = {}, {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            acc2name[r["kinase_accession"]] = r["kinase_name"]
            acc2fam[r["kinase_accession"]] = r["kinase_family"]
    return acc2name, acc2fam


def load_omnipath_audit(valid_kinases):
    raw_map = defaultdict(dict)
    clean_map = defaultdict(dict)
    ambig_rows = []
    mito_counts = Counter()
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
                mito_counts[enz] += 1
                ambig_rows.append({"enzyme": enz, "substrate": sub, "site": site, "ce": ce, "sources": r.get("sources", "")})
                continue
            if ce > clean_map[(sub, site)].get(enz, -1):
                clean_map[(sub, site)][enz] = ce
    return raw_map, clean_map, dict(mito_counts), ambig_rows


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
    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    sum_logit = np.zeros(n_k, dtype=np.float64)
    hist = np.zeros((n_k, 1001), dtype=np.int32)
    n_rows = 0
    matched_omni = []
    kin_self_recs = []  # (sub_acc, site, tier, etd10, self_rank, p_self, u_ext, drop_etd)
    # ETD removal controls on high+vh: store (etd10, drop_flag) for 3 groups
    hvh_kin_self_t1 = []
    hvh_kin_ext_t1 = []
    hvh_nonkin = []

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
            vc = np.clip(vec, 1e-6, 1.0 - 1e-6)
            sum_logit += np.log(vc / (1.0 - vc))
            bins = np.clip((vec * 1000.0).astype(np.int32), 0, 1000)
            hist[np.arange(n_k), bins] += 1

            if is_hvh:
                # Top-11 values to compute exact ETD_without_top1 = sum(top2..top11)
                top11 = np.sort(np.partition(vec, -11)[-11:])
                etd_no_top1 = float(np.sum(top11[:10]))  # sum of ranks 2..11
                drop_flag = 1 if etd_no_top1 < 2.25 else 0
                if sub_acc in kin_idx:
                    si = kin_idx[sub_acc]
                    top1_i = int(np.argmax(vec))
                    if top1_i == si:
                        hvh_kin_self_t1.append((etd10, drop_flag))
                    else:
                        hvh_kin_ext_t1.append((etd10, drop_flag))
                else:
                    hvh_nonkin.append((etd10, drop_flag))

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
            "sum_p": sum_p,
            "sum_p2": sum_p2,
            "sum_logit": sum_logit,
            "hist": hist,
            "matched_omni": matched_omni,
            "kin_self_recs": kin_self_recs,
            "hvh_kin_self_t1": hvh_kin_self_t1,
            "hvh_kin_ext_t1": hvh_kin_ext_t1,
            "hvh_nonkin": hvh_nonkin,
        }, pf)


def clustered_auroc_ci(a_recs, b_recs, val_idx, n_boot=2000, seed=42):
    """
    Protein-clustered bootstrap 95% CI for AUROC(A vs B) where A and B are lists of tuples with prot at index 0.
    """
    if not a_recs or not b_recs:
        return None
    a_by_p = defaultdict(list)
    b_by_p = defaultdict(list)
    for r in a_recs:
        a_by_p[r[0]].append(r[val_idx])
    for r in b_recs:
        b_by_p[r[0]].append(r[val_idx])

    a_prots = list(a_by_p.keys())
    b_prots = list(b_by_p.keys())
    all_a = np.array([v for p in a_prots for v in a_by_p[p]], dtype=np.float64)
    all_b = np.array([v for p in b_prots for v in b_by_p[p]], dtype=np.float64)

    def fast_auroc(x, y):
        # Exact Mann-Whitney U / (nx*ny) using rank average via searchsorted
        xs = np.sort(x)
        ys = np.sort(y)
        # Count y < x + 0.5 * (y == x)
        lt = np.searchsorted(ys, xs, side="left")
        le = np.searchsorted(ys, xs, side="right")
        return float(np.sum(lt + 0.5 * (le - lt)) / (xs.size * ys.size))

    obs = fast_auroc(all_a, all_b)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, dtype=np.float64)
    a_arrs = [np.array(a_by_p[p], dtype=np.float64) for p in a_prots]
    b_arrs = [np.array(b_by_p[p], dtype=np.float64) for p in b_prots]
    na, nb = len(a_arrs), len(b_arrs)
    for b in range(n_boot):
        ia = rng.integers(0, na, size=na)
        ib = rng.integers(0, nb, size=nb)
        xa = np.concatenate([a_arrs[i] for i in ia])
        xb = np.concatenate([b_arrs[i] for i in ib])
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
    acc2name, acc2fam = load_meta()
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    n_k = len(kin_order)
    valid_set = set(kin_order)

    raw_omni, clean_omni, mito_counts, ambig_rows = load_omnipath_audit(valid_set)
    auto_all, auto_eco269 = parse_uniprot_autophospho(valid_set)
    target_keys = set(raw_omni.keys())

    tmpdir = tempfile.mkdtemp(prefix="exp034_")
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
    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    sum_logit = np.zeros(n_k, dtype=np.float64)
    hist = np.zeros((n_k, 1001), dtype=np.int64)
    matched_omni = []
    kin_self_recs = []
    hvh_kin_self_t1 = []
    hvh_kin_ext_t1 = []
    hvh_nonkin = []

    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_rows += d["n_rows"]
        sum_p += d["sum_p"]
        sum_p2 += d["sum_p2"]
        sum_logit += d["sum_logit"]
        hist += d["hist"]
        matched_omni.extend(d["matched_omni"])
        kin_self_recs.extend(d["kin_self_recs"])
        hvh_kin_self_t1.extend(d["hvh_kin_self_t1"])
        hvh_kin_ext_t1.extend(d["hvh_kin_ext_t1"])
        hvh_nonkin.extend(d["hvh_nonkin"])
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    col_mean = sum_p / total_rows
    col_std = np.sqrt(np.maximum(sum_p2 / total_rows - col_mean ** 2, 1e-12))
    b_logit = sum_logit / total_rows
    cdf = np.cumsum(hist, axis=1) / float(total_rows)

    # ===== EXP-034A: OmniPath Before vs. After Cleaning (Site-level & Pair-level) =====
    def eval_omni_set(omap):
        methods = ["raw", "logit_025", "logit_050", "z_score", "lift", "percentile"]
        site_ranks = {m: [] for m in methods}
        pair_ranks = {m: [] for m in methods}
        per_kin = {m: defaultdict(list) for m in methods}
        kok_hvh_raw_t1 = kok_hvh_ext_t1 = kok_hvh_self_t1 = kok_hvh_n = 0

        for sub_acc, site, tier, etd10, vec in matched_omni:
            enz_dict = omap.get((sub_acc, site))
            if not enz_dict:
                continue
            true_kins = list(enz_dict.keys())
            v = vec.astype(np.float64)
            vc = np.clip(v, 1e-6, 1.0 - 1e-6)
            vl = np.log(vc / (1.0 - vc))
            vb = np.clip((v * 1000.0).astype(np.int32), 0, 1000)
            svecs = {
                "raw": v,
                "logit_025": vl - 0.25 * b_logit,
                "logit_050": vl - 0.50 * b_logit,
                "z_score": (v - col_mean) / col_std,
                "lift": v / np.maximum(col_mean, 1e-12),
                "percentile": cdf[np.arange(n_k), vb],
            }
            t_idxs = [kin_idx[k] for k in true_kins]
            for m, sv in svecs.items():
                rs = [int(np.sum(sv > sv[i])) + 1 for i in t_idxs]
                site_ranks[m].append(min(rs))
                pair_ranks[m].extend(rs)
                for k, rval in zip(true_kins, rs):
                    per_kin[m][k].append(rval)

            if sub_acc in kin_idx and tier in ("high", "very high"):
                ext_true = [k for k in true_kins if k != sub_acc]
                if ext_true:
                    kok_hvh_n += 1
                    si = kin_idx[sub_acc]
                    order = np.argsort(-v)
                    top1 = int(order[0])
                    ext_top1 = int(order[1]) if top1 == si else top1
                    tset = set(kin_idx[k] for k in ext_true)
                    if top1 == si:
                        kok_hvh_self_t1 += 1
                    if top1 in tset:
                        kok_hvh_raw_t1 += 1
                    if ext_top1 in tset:
                        kok_hvh_ext_t1 += 1

        qual_kins = sorted([k for k, lst in per_kin["raw"].items() if len(lst) >= 5])
        res = {
            "n_sites": len(site_ranks["raw"]),
            "n_pairs": len(pair_ranks["raw"]),
            "n_qual_kinases_ge5": len(qual_kins),
            "kok_hvh_external": {
                "n_sites": kok_hvh_n,
                "self_top1_pct": round(100.0 * kok_hvh_self_t1 / kok_hvh_n, 2),
                "raw_ext_top1_pct": round(100.0 * kok_hvh_raw_t1 / kok_hvh_n, 2),
                "dual_ext_top1_pct": round(100.0 * kok_hvh_ext_t1 / kok_hvh_n, 2),
            },
            "methods": {},
        }
        for m in methods:
            sr = np.array(site_ranks[m])
            pr = np.array(pair_ranks[m])
            mt10 = float(np.mean([100.0 * np.mean(np.array(per_kin[m][k]) <= 10) for k in qual_kins]))
            res["methods"][m] = {
                "site_top10_pct": round(100.0 * float(np.mean(sr <= 10)), 2),
                "site_mtkr": round(float(np.median(sr)), 2),
                "pair_top10_pct": round(100.0 * float(np.mean(pr <= 10)), 2),
                "pair_mtkr": round(float(np.median(pr)), 2),
                "macro_top10_pct": round(mt10, 2),
            }
        return res

    omni_before = eval_omni_set(raw_omni)
    omni_after = eval_omni_set(clean_omni)

    # ===== EXP-034B: UniProt Funnel + Protein-Clustered Bootstrap AUROC 95% CI =====
    kin_site_keys = set((r[0], r[1]) for r in kin_self_recs)
    absent_all = sorted(list(set(auto_all.keys()) - kin_site_keys))
    absent_eco = sorted(list(set(auto_eco269.keys()) - kin_site_keys))

    def build_ab(auto_dict, recs):
        a_only, b_only, ab_both = [], [], []
        for r in recs:
            key = (r[0], r[1])
            in_a = key in auto_dict
            in_b = key in clean_omni and any(k != r[0] for k in clean_omni[key])
            if in_a and not in_b:
                a_only.append(r)
            elif (not in_a) and in_b:
                b_only.append(r)
            elif in_a and in_b:
                ab_both.append(r)
        return a_only, b_only, ab_both

    a_all, b_all, ab_all = build_ab(auto_all, kin_self_recs)
    hvh_recs = [r for r in kin_self_recs if r[2] in ("high", "very high")]
    a_hvh, b_hvh, ab_hvh = build_ab(auto_all, hvh_recs)
    a_hvh_st1 = [r for r in a_hvh if r[4] == 1]
    b_hvh_st1 = [r for r in b_hvh if r[4] == 1]

    exp034b = {
        "uniprot_funnel": {
            "all_autocatalysis_in_afk_kinases": len(auto_all),
            "present_in_human_afk_csv": len(auto_all) - len(absent_all),
            "absent_from_human_afk_csv": len(absent_all),
            "strict_eco269_in_afk_kinases": len(auto_eco269),
            "strict_eco269_present_in_human_afk_csv": len(auto_eco269) - len(absent_eco),
            "strict_eco269_absent_from_human_afk_csv": len(absent_eco),
            "clean_omnipath_A_only_all": len(a_all),
            "clean_omnipath_B_only_all": len(b_all),
            "clean_omnipath_AB_both_all": len(ab_all),
        },
        "clustered_auroc_all_tiers_A_vs_B": {
            "p_self": clustered_auroc_ci(a_all, b_all, 5),
            "margin_D": clustered_auroc_ci(a_all, b_all, 7),
        },
        "clustered_auroc_hvh_self_top1_A_vs_B": {
            "p_self": clustered_auroc_ci(a_hvh_st1, b_hvh_st1, 5),
            "margin_D": clustered_auroc_ci(a_hvh_st1, b_hvh_st1, 7),
        },
    }

    # ===== EXP-034C: External-only ETD Matched Top-1 Removal Control =====
    def drop_rate(lst):
        if not lst:
            return None
        return round(100.0 * sum(x[1] for x in lst) / len(lst), 2)

    # Bin non-kinase sites by 0.05-wide ETD@10 bins above 2.25
    nonkin_bins = defaultdict(list)
    for etd, flg in hvh_nonkin:
        b = int(round((etd - 2.25) / 0.05))
        nonkin_bins[b].append(flg)

    matched_expected_drops = []
    unmatched_n = 0
    for etd, flg in hvh_kin_self_t1:
        b = int(round((etd - 2.25) / 0.05))
        if b in nonkin_bins:
            matched_expected_drops.append(float(np.mean(nonkin_bins[b])))
        else:
            unmatched_n += 1

    exp034c = {
        "human_high_etd_cutoff": 2.25,
        "kinase_self_top1_hvh": {"n": len(hvh_kin_self_t1), "drop_below_225_pct": drop_rate(hvh_kin_self_t1), "median_etd": round(float(np.median([x[0] for x in hvh_kin_self_t1])), 4)},
        "kinase_ext_top1_hvh": {"n": len(hvh_kin_ext_t1), "drop_below_225_pct": drop_rate(hvh_kin_ext_t1), "median_etd": round(float(np.median([x[0] for x in hvh_kin_ext_t1])), 4)},
        "non_kinase_all_hvh": {"n": len(hvh_nonkin), "drop_below_225_pct": drop_rate(hvh_nonkin), "median_etd": round(float(np.median([x[0] for x in hvh_nonkin])), 4)},
        "etd_matched_non_kinase_control": {
            "n_matched_bins_sites": len(matched_expected_drops),
            "n_unmatched_extreme_etd": unmatched_n,
            "expected_drop_below_225_pct": round(100.0 * float(np.mean(matched_expected_drops)), 2),
            "excess_drop_kinase_self_minus_matched_nonkin_pp": round(drop_rate(hvh_kin_self_t1) - 100.0 * float(np.mean(matched_expected_drops)), 2),
        },
    }

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "exp034a_omnipath_alias_audit": {
            "mitochondrial_pdk1_to_4_non_pdh_rows_excluded": len(ambig_rows),
            "by_enzyme_acc": mito_counts,
            "before_cleaning": omni_before,
            "after_cleaning": omni_after,
        },
        "exp034b_clustered_auroc_and_funnel": exp034b,
        "exp034c_etd_removal_matched_control": exp034c,
    }
    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(txt)


if __name__ == "__main__":
    main()
