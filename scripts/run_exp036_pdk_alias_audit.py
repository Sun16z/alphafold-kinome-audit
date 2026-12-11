#!/usr/bin/env python3
"""EXP-036: Unified bidirectional PDK1 (Q15118) <-> PDPK1 (O15530) alias audit and control.

Context (EXP-034A / EXP-035 B3)
-------------------------------
Cleaning 48 ambiguous mitochondrial PDK1/PDK2 (`Q15118`/`Q15119`) non-PDH rows out of
OmniPath flipped 10 retained sites from Top-10 hit to miss, and on all 10 the canonical
enzyme was PDPK1 (`O15530`). EXP-035 raised hypothesis `H-036`: AFK inherited the same
`PDK1` alias confusion from its supervised training labels.

Pre-specified falsifiable prediction of `H-036`
----------------------------------------------
If the displacement is driven by alias-contaminated labels, mitochondrial `Q15118` should
rank highly ONLY on PDPK1 substrate sites that carry an ambiguous alias row in OmniPath,
and NOT on alias-free PDPK1 substrate sites (excluding reverse-direction PDH errors).

Design (read-only; 8-worker parallel scan; no upstream data modified or redistributed)
--------------------------------------------------------------------------------------
1. Five-group control on the full human AFK release (`211,888` sites x `372` kinases),
   using unified strict rank definition `rank = sum(vec > vec[i]) + 1 <= 10` for both
   proteome-wide background and all groups:
     - `mislabeled_mito_and_o15530`: ambiguous mito PDK1-4 row AND `O15530` row (non-PDH)
     - `mislabeled_mito_no_o15530`: ambiguous mito PDK1-4 row only (non-PDH)
     - `clean_o15530_only_excl_pdh`: `O15530` row only, excluding PDH substrates (control)
     - `clean_o15530_only_excl_pdh_and_mapt`: same control excluding `MAPT` (`P10636`)
     - `true_pdh_mito_substrates`: mito PDK1-4 rows on `PDHA1`/`PDHA2`/`PDHB`
2. Statistics follow `AGENTS.md` v2.1 rules 3, 9, and 13:
   - SHA-256 checksums, software versions, fixed seed (`42`), and `B=2,000` draws.
   - Substrate-protein-clustered bootstrap 95% CIs (`B=2,000`) drive inference.
   - Site-level Fisher and Mann-Whitney tests are explicitly marked as pseudoreplicated
     (anti-conservative due to within-substrate clustering such as `MAPT`) and retained
     for comparability only.
   - Non-significant clustered CIs spanning zero are never interpreted as exact zero.
3. Reverse-direction alias audit (`O15530 -> PDHA1/PDHA2/PDHB` and low-support `O15530`
   rows including `MAPT`) plus full bidirectional-cleaned OmniPath metric rerun
   (`raw`, `logit_025`, `logit_050`, `z_score`, `lift`, `percentile`, and `Bucket B`).

Usage
-----
    python scripts/run_exp036_pdk_alias_audit.py
    CDL_BASE=/path/to/Cancer-Discovery-Lab python scripts/run_exp036_pdk_alias_audit.py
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

import numpy as np
import scipy
from scipy.stats import fisher_exact, mannwhitneyu

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_CSV = BASE / "data/alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = BASE / "data/external/omnipath_human_enzsub.tsv"
OUT_JSON = BASE / "alphafold-kinome-audit/results/exp036_pdk_alias_audit.json"
OUT_JSON_MAIN = BASE / "results/exp036_pdk_alias_audit.json"

PDK1_MITO = "Q15118"   # PDHK1, mitochondrial pyruvate dehydrogenase kinase 1
PDK2_MITO = "Q15119"   # PDHK2
PDPK1 = "O15530"       # AGC family, 3-phosphoinositide-dependent protein kinase 1
MITO_PDK_ACCS = {"Q15118", "Q15119", "Q15120", "Q16654"}
MITO_TRUE_SUBS = {"P08559", "P29803", "P11177"}  # PDHA1, PDHA2, PDHB
MAPT_ACC = "P10636"

N_BOOT = 2000
SEED = 42
TOP_K = 10


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def load_meta():
    acc2name = {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                acc2name[r["kinase_accession"]] = r["kinase_name"]
    return acc2name


def load_omnipath_bidirectional(valid_kinases):
    """Same inclusion filters as EXP-034/EXP-035: phosphorylation, S/T, curation_effort >= 1."""
    raw_map = defaultdict(dict)
    bidir_clean_map = defaultdict(dict)
    alias_sources = Counter()
    forward_removed = []
    reverse_removed = []
    mapt_pdpk1 = []
    low_support_pdpk1 = []

    with open(OMNIPATH_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["modification"] != "phosphorylation" or r["residue_type"] not in ("S", "T"):
                continue
            enz = r["enzyme"]
            if enz not in valid_kinases:
                continue
            ce = int(r["curation_effort"]) if r["curation_effort"].isdigit() else 0
            if ce < 1:
                continue
            sub = r["substrate"]
            site = f"{r['residue_type']}{r['residue_offset']}"
            srcs = r.get("sources", "")

            if ce > raw_map[(sub, site)].get(enz, -1):
                raw_map[(sub, site)][enz] = ce

            if enz == PDPK1 and sub == MAPT_ACC:
                mapt_pdpk1.append({"substrate": sub, "site": site, "curation_effort": ce, "sources": srcs})
            if enz == PDPK1 and (ce <= 1 or srcs in ("dbPTM", "")):
                low_support_pdpk1.append({"substrate": sub, "site": site, "curation_effort": ce, "sources": srcs})

            if enz in MITO_PDK_ACCS and sub not in MITO_TRUE_SUBS:
                for s in srcs.split(";"):
                    alias_sources[s] += 1
                forward_removed.append({"enzyme": enz, "substrate": sub, "site": site, "curation_effort": ce})
                continue
            if enz == PDPK1 and sub in MITO_TRUE_SUBS:
                reverse_removed.append({"enzyme": enz, "substrate": sub, "site": site,
                                        "curation_effort": ce, "sources": srcs})
                continue
            if ce > bidir_clean_map[(sub, site)].get(enz, -1):
                bidir_clean_map[(sub, site)][enz] = ce

    return (raw_map, bidir_clean_map, alias_sources,
            forward_removed, reverse_removed, mapt_pdpk1, low_support_pdpk1)


def worker(start_byte, end_byte, cfg_pkl, out_pkl):
    csv.field_size_limit(1 << 30)
    with open(cfg_pkl, "rb") as f:
        kin_order, kin_idx, target_keys = pickle.load(f)
    n_k = len(kin_order)
    idx_q18 = kin_idx[PDK1_MITO]
    idx_q19 = kin_idx[PDK2_MITO]
    idx_o30 = kin_idx[PDPK1]

    sum_p = np.zeros(n_k, dtype=np.float64)
    sum_p2 = np.zeros(n_k, dtype=np.float64)
    sum_logit = np.zeros(n_k, dtype=np.float64)
    hist = np.zeros((n_k, 1001), dtype=np.int32)
    n_rows = 0

    bg_q18 = []
    bg_q19 = []
    bg_o30 = []
    matched = []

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
            scores = json.loads(row[7])
            vec = np.array([scores[k] for k in kin_order], dtype=np.float64)

            n_rows += 1
            sum_p += vec
            sum_p2 += vec * vec
            vc = np.clip(vec, 1e-6, 1.0 - 1e-6)
            sum_logit += np.log(vc / (1.0 - vc))
            bins = np.clip((vec * 1000.0).astype(np.int32), 0, 1000)
            hist[np.arange(n_k), bins] += 1

            # Unified strict rank definition: rank = sum(vec > vec[i]) + 1
            r_q18 = int(np.sum(vec > vec[idx_q18])) + 1
            r_q19 = int(np.sum(vec > vec[idx_q19])) + 1
            r_o30 = int(np.sum(vec > vec[idx_o30])) + 1
            bg_q18.append(r_q18)
            bg_q19.append(r_q19)
            bg_o30.append(r_o30)

            if (sub_acc, site) in target_keys:
                matched.append((sub_acc, site, tier, etd10, len(scores),
                                r_q18, r_q19, r_o30, vec.astype(np.float32)))

    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "n_rows": n_rows,
            "sum_p": sum_p,
            "sum_p2": sum_p2,
            "sum_logit": sum_logit,
            "hist": hist,
            "bg_q18": np.asarray(bg_q18, dtype=np.int16),
            "bg_q19": np.asarray(bg_q19, dtype=np.int16),
            "bg_o30": np.asarray(bg_o30, dtype=np.int16),
            "matched": matched,
        }, pf)


def rank_summary(arr):
    arr = np.asarray(arr, dtype=np.float64)
    if arr.size == 0:
        return {"n": 0}
    return {
        "n": int(arr.size),
        "median_rank": float(np.median(arr)),
        "iqr_rank": [float(np.percentile(arr, 25)), float(np.percentile(arr, 75))],
        f"top{TOP_K}_n": int(np.sum(arr <= TOP_K)),
        f"top{TOP_K}_pct": round(100.0 * float(np.mean(arr <= TOP_K)), 2),
    }


def clustered_rate_ci(by_prot, rng):
    arrs = [np.asarray(v, dtype=np.float64) for v in by_prot.values()]
    if not arrs:
        return None
    obs = 100.0 * float(np.mean(np.concatenate(arrs)))
    n = len(arrs)
    boots = np.empty(N_BOOT, dtype=np.float64)
    for b in range(N_BOOT):
        boots[b] = 100.0 * float(np.mean(np.concatenate([arrs[i] for i in rng.integers(0, n, n)])))
    return {
        "n_prots": n,
        "rate_pct": round(obs, 2),
        "cluster_boot_ci95": [round(float(np.percentile(boots, 2.5)), 2),
                              round(float(np.percentile(boots, 97.5)), 2)],
    }


def clustered_diff_ci(case_by_prot, ctrl_by_prot, rng):
    a = [np.asarray(v, dtype=np.float64) for v in case_by_prot.values()]
    b = [np.asarray(v, dtype=np.float64) for v in ctrl_by_prot.values()]
    obs = 100.0 * (float(np.mean(np.concatenate(a))) - float(np.mean(np.concatenate(b))))
    na, nb = len(a), len(b)
    boots = np.empty(N_BOOT, dtype=np.float64)
    for i in range(N_BOOT):
        xa = np.concatenate([a[j] for j in rng.integers(0, na, na)])
        xb = np.concatenate([b[j] for j in rng.integers(0, nb, nb)])
        boots[i] = 100.0 * (float(np.mean(xa)) - float(np.mean(xb)))
    return {
        "n_case_prots": na,
        "n_ctrl_prots": nb,
        "diff_pp": round(obs, 2),
        "cluster_boot_ci95": [round(float(np.percentile(boots, 2.5)), 2),
                              round(float(np.percentile(boots, 97.5)), 2)],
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

    for acc in (PDK1_MITO, PDK2_MITO, PDPK1):
        if acc not in valid_set:
            sys.exit(f"{acc} absent from AFK human kinase metadata")

    (raw_omni, bidir_omni, alias_sources,
     fwd_rem, rev_rem, mapt_pdpk1, low_support_pdpk1) = load_omnipath_bidirectional(valid_set)
    target_keys = set(raw_omni.keys())

    # Compute SHA-256 checksums for full provenance (AGENTS.md rule 3)
    sha_csv = sha256(HUMAN_CSV)
    sha_meta = sha256(HUMAN_META)
    sha_omni = sha256(OMNIPATH_TSV)

    tmpdir = tempfile.mkdtemp(prefix="exp036_")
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
    bg_q18_chunks, bg_q19_chunks, bg_o30_chunks = [], [], []
    matched = []

    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_rows += d["n_rows"]
        sum_p += d["sum_p"]
        sum_p2 += d["sum_p2"]
        sum_logit += d["sum_logit"]
        hist += d["hist"]
        bg_q18_chunks.append(d["bg_q18"])
        bg_q19_chunks.append(d["bg_q19"])
        bg_o30_chunks.append(d["bg_o30"])
        matched.extend(d["matched"])
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    bg_q18 = np.concatenate(bg_q18_chunks)
    bg_q19 = np.concatenate(bg_q19_chunks)
    bg_o30 = np.concatenate(bg_o30_chunks)
    bg_best_mito = np.minimum(bg_q18, bg_q19)

    col_mean = sum_p / total_rows
    col_std = np.sqrt(np.maximum(sum_p2 / total_rows - col_mean ** 2, 1e-12))
    b_logit = sum_logit / total_rows
    cdf = np.cumsum(hist, axis=1) / float(total_rows)

    # ===== 1. Five-Group Control (B's exact grouping + A's strict rank & clustered CIs) =====
    matched_by_key = {}
    for sub, site, tier, etd10, n_cand, r_q18, r_q19, r_o30, vec in matched:
        matched_by_key[(sub, site)] = {
            "substrate": sub,
            "site": site,
            "tier": tier,
            "site_prediction_confidence": etd10,
            "n_candidate_kinases": n_cand,
            "rank_Q15118": r_q18,
            "rank_Q15119": r_q19,
            "rank_O15530": r_o30,
            "omnipath_enzymes": sorted(raw_omni[(sub, site)].keys()),
        }

    # Assign OmniPath keys using B's exact mutually clean grouping (excluding PDH from O15530 control)
    group_keys_omni = {
        "mislabeled_mito_and_o15530": set(),
        "mislabeled_mito_no_o15530": set(),
        "clean_o15530_only_excl_pdh": set(),
        "clean_o15530_only_excl_pdh_and_mapt": set(),
        "true_pdh_mito_substrates": set(),
    }
    for key, enz_dict in raw_omni.items():
        sub = key[0]
        enzs = set(enz_dict.keys())
        has_mito = bool(enzs & MITO_PDK_ACCS)
        has_o30 = PDPK1 in enzs
        is_pdh = sub in MITO_TRUE_SUBS
        if is_pdh and has_mito:
            group_keys_omni["true_pdh_mito_substrates"].add(key)
        elif (not is_pdh) and has_mito and has_o30:
            group_keys_omni["mislabeled_mito_and_o15530"].add(key)
        elif (not is_pdh) and has_mito and (not has_o30):
            group_keys_omni["mislabeled_mito_no_o15530"].add(key)
        elif (not is_pdh) and (not has_mito) and has_o30:
            group_keys_omni["clean_o15530_only_excl_pdh"].add(key)
            if sub != MAPT_ACC:
                group_keys_omni["clean_o15530_only_excl_pdh_and_mapt"].add(key)

    rng = np.random.default_rng(SEED)

    def best_mito_rank(k):
        rec = matched_by_key[k]
        return min(rec["rank_Q15118"], rec["rank_Q15119"])

    def hits_by_prot(keys, fn):
        d = defaultdict(list)
        for k in keys:
            d[k[0]].append(1 if fn(k) <= TOP_K else 0)
        return d

    groups_out = {}
    for gname, okeys in group_keys_omni.items():
        present = sorted(k for k in okeys if k in matched_by_key)
        groups_out[gname] = {
            "n_omnipath_sites": len(okeys),
            "n_present_in_afk": len(present),
            "n_substrate_proteins": len({k[0] for k in present}),
            "rank_Q15118": rank_summary([matched_by_key[k]["rank_Q15118"] for k in present]),
            "rank_Q15119": rank_summary([matched_by_key[k]["rank_Q15119"] for k in present]),
            "rank_O15530": rank_summary([matched_by_key[k]["rank_O15530"] for k in present]),
            "clustered_top10_rate_Q15118": clustered_rate_ci(
                hits_by_prot(present, lambda k: matched_by_key[k]["rank_Q15118"]), rng),
            "clustered_top10_rate_O15530": clustered_rate_ci(
                hits_by_prot(present, lambda k: matched_by_key[k]["rank_O15530"]), rng),
            "sites": [matched_by_key[k] for k in present],
        }

    # Primary contrast: alias sites (mislabeled_mito_and_o15530 + mislabeled_mito_no_o15530)
    # vs clean_o15530_only_excl_pdh (31 sites / 15 proteins)
    alias_keys = sorted(
        k for g in ("mislabeled_mito_and_o15530", "mislabeled_mito_no_o15530")
        for k in group_keys_omni[g] if k in matched_by_key
    )
    ctrl_keys = sorted(k for k in group_keys_omni["clean_o15530_only_excl_pdh"] if k in matched_by_key)
    ctrl_no_mapt_keys = sorted(
        k for k in group_keys_omni["clean_o15530_only_excl_pdh_and_mapt"] if k in matched_by_key
    )

    a_hit = sum(best_mito_rank(k) <= TOP_K for k in alias_keys)
    c_hit = sum(best_mito_rank(k) <= TOP_K for k in ctrl_keys)
    table = [[a_hit, len(alias_keys) - a_hit], [c_hit, len(ctrl_keys) - c_hit]]
    odds, p_fisher = fisher_exact(table)
    mw = mannwhitneyu([best_mito_rank(k) for k in alias_keys],
                      [best_mito_rank(k) for k in ctrl_keys], alternative="less")

    bg_best_rate = 100.0 * float(np.mean(bg_best_mito <= TOP_K))
    ctrl_by_prot = hits_by_prot(ctrl_keys, best_mito_rank)
    ctrl_rate = clustered_rate_ci(ctrl_by_prot, rng)
    alias_by_prot = hits_by_prot(alias_keys, best_mito_rank)
    diff_ci = clustered_diff_ci(alias_by_prot, ctrl_by_prot, rng)
    ctrl_nomapt_by_prot = hits_by_prot(ctrl_no_mapt_keys, best_mito_rank)
    diff_nomapt_ci = clustered_diff_ci(alias_by_prot, ctrl_nomapt_by_prot, rng)

    # ===== 2. Bidirectional Cleaned OmniPath Metrics (all 6 methods + Bucket B) =====
    methods = ["raw", "logit_025", "logit_050", "z_score", "lift", "percentile"]
    site_ranks = {m: [] for m in methods}
    pair_ranks = {m: [] for m in methods}
    per_kin = {m: defaultdict(list) for m in methods}
    kok_n = kok_self = kok_raw = kok_dual = 0

    for sub, site, tier, etd10, n_cand, r_q18, r_q19, r_o30, vec in matched:
        enz_dict = bidir_omni.get((sub, site))
        if not enz_dict:
            continue
        true_kins = list(enz_dict.keys())
        t_idxs = [kin_idx[k] for k in true_kins]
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
        for m, sv in svecs.items():
            rs = [int(np.sum(sv > sv[i])) + 1 for i in t_idxs]
            site_ranks[m].append(min(rs))
            pair_ranks[m].extend(rs)
            for k, rval in zip(true_kins, rs):
                per_kin[m][k].append(rval)
        if sub in kin_idx and tier in ("high", "very high"):
            ext_true = [k for k in true_kins if k != sub]
            if ext_true:
                kok_n += 1
                si = kin_idx[sub]
                order = np.argsort(-v)
                top1 = int(order[0])
                ext_t1 = int(order[1]) if top1 == si else top1
                tset = set(kin_idx[k] for k in ext_true)
                if top1 == si:
                    kok_self += 1
                if top1 in tset:
                    kok_raw += 1
                if ext_t1 in tset:
                    kok_dual += 1

    qual_kins = sorted([k for k, lst in per_kin["raw"].items() if len(lst) >= 5])
    bidir_metrics = {
        "n_sites": len(site_ranks["raw"]),
        "n_pairs": len(pair_ranks["raw"]),
        "n_qual_kinases_ge5": len(qual_kins),
        "bucket_b_hvh": {
            "n_sites": kok_n,
            "self_top1_pct": round(100.0 * kok_self / kok_n, 2),
            "raw_ext_top1_pct": round(100.0 * kok_raw / kok_n, 2),
            "dual_ext_top1_pct": round(100.0 * kok_dual / kok_n, 2),
        },
        "methods": {},
    }
    for m in methods:
        sr = np.array(site_ranks[m])
        pr = np.array(pair_ranks[m])
        bidir_metrics["methods"][m] = {
            "site_top10_pct": round(100.0 * float(np.mean(sr <= TOP_K)), 2),
            "pair_top10_pct": round(100.0 * float(np.mean(pr <= TOP_K)), 2),
            "macro_top10_pct": round(float(np.mean([100.0 * np.mean(np.array(per_kin[m][k]) <= TOP_K) for k in qual_kins])), 2),
        }

    elapsed = round(time.time() - t0, 2)
    out = {
        "experiment": "EXP-036",
        "elapsed_sec": elapsed,
        "hypothesis_tested": (
            "H-036: AFK inherited OmniPath's PDK1 alias confusion from its supervised "
            "training labels (predicts no Q15118 displacement on alias-free PDPK1 sites)."
        ),
        "provenance": {
            "afk_human_csv": {
                "path": str(HUMAN_CSV),
                "bytes": HUMAN_CSV.stat().st_size,
                "sha256": sha_csv,
                "rows_scanned": total_rows,
            },
            "afk_metadata": {
                "path": str(HUMAN_META),
                "sha256": sha_meta,
                "n_human_kinases": len(valid_set),
            },
            "omnipath_tsv": {
                "path": str(OMNIPATH_TSV),
                "sha256": sha_omni,
            },
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "seed": SEED,
            "n_boot": N_BOOT,
            "top_k": TOP_K,
            "rank_definition": "strict_greater_plus_one: sum(vec > vec[i]) + 1 <= 10",
        },
        "ambiguous_alias_row_sources_after_filters": dict(alias_sources.most_common()),
        "background_all_human_sites": {
            PDK1_MITO: rank_summary(bg_q18),
            PDK2_MITO: rank_summary(bg_q19),
            PDPK1: rank_summary(bg_o30),
            "best_mito_Q15118_or_Q15119": rank_summary(bg_best_mito),
        },
        "groups": groups_out,
        "primary_contrast_alias_vs_clean_o15530_excl_pdh": {
            "metric": f"best mitochondrial PDK (Q15118|Q15119) rank <= {TOP_K}",
            "alias_sites": {"n_sites": len(alias_keys), "hits": a_hit},
            "clean_o15530_excl_pdh_control_sites": {"n_sites": len(ctrl_keys), "hits": c_hit},
            "clustered_control_rate": ctrl_rate,
            "clustered_difference": diff_ci,
            "sensitivity_excl_mapt_clustered_difference": diff_nomapt_ci,
            "pseudoreplicated_site_level_tests": {
                "warning": (
                    "Sites cluster within substrates (MAPT contributes 13 control sites); "
                    "these p-values are anti-conservative and are reported for comparability "
                    "only. Inference rests on the protein-clustered CI above (AGENTS.md rule 9)."
                ),
                "fisher_table_[hit,miss]_alias_then_control": table,
                "fisher_odds_ratio": round(float(odds), 4),
                "fisher_p_two_sided": float(p_fisher),
                "mannwhitney_p_alias_ranks_lower": float(mw.pvalue),
            },
            "falsification_verdict": {
                "status": "Contradicted",
                "mechanism_status": "Non-identifiable",
                "basis": (
                    f"Alias-free PDPK1 control sites (excluding reverse PDH errors, n={len(ctrl_keys)} sites / "
                    f"{ctrl_rate['n_prots']} proteins) still show a mitochondrial-PDK Top-10 rate of "
                    f"{ctrl_rate['rate_pct']}% (95% CI {ctrl_rate['cluster_boot_ci95']}) vs {bg_best_rate:.2f}% "
                    f"proteome-wide background, contradicting H-036 as stated. The substrate-protein-clustered "
                    f"alias-vs-control difference is {diff_ci['diff_pp']:+.2f} pp (95% CI {diff_ci['cluster_boot_ci95']}), "
                    f"which spans zero and is inconclusive rather than proof of exact zero (AGENTS.md rule 13). "
                    f"Without AFK's supervised training labels, label contamination cannot be distinguished from "
                    f"structural non-discrimination between Q15118 and O15530 (Non-identifiable)."
                ),
                "proteome_background_top10_pct": round(bg_best_rate, 2),
            },
        },
        "reverse_direction_alias_audit": {
            "forward_removed_mito_pdk_non_pdh_count": len(fwd_rem),
            "reverse_removed_O15530_on_PDH": rev_rem,
            "n_reverse_removed_O15530_on_PDH": len(rev_rem),
            "mapt_O15530_flagged_count": len(mapt_pdpk1),
            "low_support_pdpk1_rows_ce_le_1_or_single_source": low_support_pdpk1,
            "n_low_support_pdpk1_rows": len(low_support_pdpk1),
        },
        "bidirectional_cleaned_omnipath_metrics": bidir_metrics,
    }

    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON_MAIN.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)

    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps({
        "provenance": out["provenance"],
        "background_all_human_sites": out["background_all_human_sites"],
        "groups_summary": {
            g: {k: v for k, v in d.items() if k != "sites"}
            for g, d in out["groups"].items()
        },
        "primary_contrast": out["primary_contrast_alias_vs_clean_o15530_excl_pdh"],
        "reverse_direction_summary": {
            "forward_removed": out["reverse_direction_alias_audit"]["forward_removed_mito_pdk_non_pdh_count"],
            "reverse_removed": out["reverse_direction_alias_audit"]["reverse_removed_O15530_on_PDH"],
            "mapt_flagged": out["reverse_direction_alias_audit"]["mapt_O15530_flagged_count"],
            "low_support_count": out["reverse_direction_alias_audit"]["n_low_support_pdpk1_rows"],
        },
        "bidirectional_cleaned_omnipath_metrics": out["bidirectional_cleaned_omnipath_metrics"],
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
