#!/usr/bin/env python3
"""
EXP-039: Kinase Catalytic-Domain Stratification & Exact Worst-Case Tie-Breaking Invariance Audit.

Part A (Catalytic-Domain Stratification):
  Uses UniProt reviewed `Domain [FT]` coordinates for all 372 human AFK kinases to stratify
  human kinase-substrate self-assignment (`all_tiers`, `high+vh`, bidirectional-cleaned
  `Bucket B`, and strict `ECO:0000269` 4-class `A_only`/`AB_both`/`B_only`/`Unlabeled`)
  into sites INSIDE vs OUTSIDE catalytic kinase domains, with protein-clustered bootstrap
  95% CIs (B=2000, seed=42).

Part B (Exact Worst-Case Tie-Breaking Invariance):
  Tests Basu et al. (2026) p.22 Eq. 1 conservative tie-breaking
      r_ge(k, s) = 1 + sum_{k' != k} I[psi(k', s) >= psi(k, s)]
  versus strict greater-than ranking
      r_gt(k, s) = 1 + sum_{k' != k} I[psi(k', s) > psi(k, s)]
  across all 211,888 human AFK sites, bidirectional-cleaned OmniPath (6,131 sites,
  12,569 pairs, 193 kinases >=5 sites), and Bucket B (high+vh n=362).
"""
import csv
import hashlib
import json
import os
import pickle
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_CSV = BASE / "data/alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = BASE / "data/external/omnipath_human_enzsub.tsv"
UNIPROT_MOD_TSV = BASE / "data/external/uniprot_human_kinases_mod_res.tsv"
UNIPROT_DOM_TSV = BASE / "data/external/uniprot_human_kinases_domains_and_seq.tsv"

OUT_JSON = BASE / "alphafold-kinome-audit/results/exp039_domain_stratification_and_tie_invariance.json"
OUT_JSON_MAIN = BASE / "results/exp039_domain_stratification_and_tie_invariance.json"

MITO_PDK_ACCS = {"Q15118", "Q15119", "Q15120", "Q16654"}
MITO_TRUE_SUBS = {"P08559", "P29803", "P11177"}
PDPK1_ACC = "O15530"

CATALYTIC_DOMAIN_NOTES = {
    "Protein kinase",
    "Protein kinase 1",
    "Protein kinase 2",
    "Alpha-type protein kinase",
    "Histidine kinase",
    "PI3K/PI4K catalytic",
}

N_BOOT = 2000
SEED = 42


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_meta():
    acc2name = {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                acc2name[r["kinase_accession"]] = r["kinase_name"]
    return acc2name


def load_catalytic_domains(valid_kinases):
    doms = defaultdict(list)
    no_cat = []
    dom_re = re.compile(r'DOMAIN\s+(\d+)\.\.(\d+);\s*/note="([^"]+)"')
    with open(UNIPROT_DOM_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["Entry"]
            if acc not in valid_kinases:
                continue
            for m in dom_re.finditer(r.get("Domain [FT]", "")):
                start, end, note = int(m.group(1)), int(m.group(2)), m.group(3)
                if note in CATALYTIC_DOMAIN_NOTES:
                    doms[acc].append((start, end, note))
            if not doms[acc]:
                no_cat.append(acc)
    return doms, sorted(no_cat)


def is_in_catalytic_domain(acc, pos_int, doms):
    for s, e, _ in doms.get(acc, ()):
        if s <= pos_int <= e:
            return True
    return False


def load_bidirectional_clean_omnipath(valid_kinases):
    clean_map = defaultdict(dict)
    n_fwd_excl = 0
    n_rev_excl = 0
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
            if enz in MITO_PDK_ACCS and sub not in MITO_TRUE_SUBS:
                n_fwd_excl += 1
                continue
            if enz == PDPK1_ACC and sub in MITO_TRUE_SUBS:
                n_rev_excl += 1
                continue
            if ce > clean_map[(sub, site)].get(enz, -1):
                clean_map[(sub, site)][enz] = ce
    return clean_map, n_fwd_excl, n_rev_excl


def parse_uniprot_autophospho(valid_kinases):
    auto_all, auto_eco269 = {}, {}
    mod_re = re.compile(r'MOD_RES\s+(\d+);\s*/note="([^"]+)"(?:;\s*/evidence="([^"]+)")?')
    with open(UNIPROT_MOD_TSV, "r", newline="") as f:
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
        kin_order, kin_idx, target_keys, doms = pickle.load(f)

    n_rows = 0
    n_top1_tie = 0
    n_top10_boundary_tie = 0
    n_any_top10_tie = 0
    matched_omni = []
    kin_recs = []  # (sub_acc, site, pos_int, in_cat, tier, r_gt, r_ge, p_self, u_ext, margin_D)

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
            pos_int = int(row[5])
            site = f"{row[6]}{pos_int}"
            tier = row[9]
            scores = json.loads(row[7])
            vec = np.array([scores[k] for k in kin_order], dtype=np.float64)
            n_rows += 1

            # Proteome-wide tie diagnostics
            s_desc = np.sort(vec)[::-1]
            if s_desc[0] == s_desc[1]:
                n_top1_tie += 1
            if s_desc[9] == s_desc[10]:
                n_top10_boundary_tie += 1
            if np.any(s_desc[:10] == s_desc[1:11]):
                n_any_top10_tie += 1

            if sub_acc in kin_idx:
                si = kin_idx[sub_acc]
                p_self = float(vec[si])
                r_gt = int(np.sum(vec > p_self)) + 1
                # Basu et al. p.22 Eq. 1: 1 + sum_{k'!=k} I[psi(k',s) >= psi(k,s)]
                r_ge = int(np.sum(vec >= p_self))  # since vec[si] >= p_self contributes 1
                v_ext = vec.copy()
                v_ext[si] = -1.0
                u_ext = float(np.max(v_ext))
                in_cat = 1 if is_in_catalytic_domain(sub_acc, pos_int, doms) else 0
                kin_recs.append((sub_acc, site, pos_int, in_cat, tier, r_gt, r_ge, p_self, u_ext, p_self - u_ext))

            if (sub_acc, site) in target_keys:
                matched_omni.append((sub_acc, site, pos_int, tier, vec.astype(np.float64)))

    with open(out_pkl, "wb") as pf:
        pickle.dump({
            "n_rows": n_rows,
            "n_top1_tie": n_top1_tie,
            "n_top10_boundary_tie": n_top10_boundary_tie,
            "n_any_top10_tie": n_any_top10_tie,
            "matched_omni": matched_omni,
            "kin_recs": kin_recs,
        }, pf)


def fast_auroc(x, y):
    xs = np.sort(x)
    ys = np.sort(y)
    lt = np.searchsorted(ys, xs, side="left")
    le = np.searchsorted(ys, xs, side="right")
    return float(np.sum(lt + 0.5 * (le - lt)) / (xs.size * ys.size))


def clustered_auroc_ci(a_recs, b_recs, val_idx, n_boot=N_BOOT, seed=SEED):
    if not a_recs or not b_recs:
        return None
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


def cluster_boot_rate_ci(by_prot, n_boot=N_BOOT, seed=SEED):
    if not by_prot:
        return {"n_sites": 0, "n_prots": 0, "rate_pct": None, "ci95": None}
    arrs = [np.array(v, dtype=np.float64) for v in by_prot.values()]
    full = np.concatenate(arrs)
    obs = float(np.mean(full)) * 100.0
    rng = np.random.default_rng(seed)
    n_p = len(arrs)
    boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        samp = np.concatenate([arrs[i] for i in rng.integers(0, n_p, size=n_p)])
        boots[b] = float(np.mean(samp)) * 100.0
    return {
        "n_sites": int(full.size),
        "n_prots": n_p,
        "hits_n": int(np.sum(full)),
        "rate_pct": round(obs, 2),
        "cluster_boot_ci95": [round(float(np.percentile(boots, 2.5)), 2), round(float(np.percentile(boots, 97.5)), 2)],
    }


def cluster_boot_diff_ci(by_prot_in, by_prot_out, n_boot=N_BOOT, seed=SEED):
    all_prots = sorted(set(by_prot_in.keys()) | set(by_prot_out.keys()))
    in_arrs = [np.array(by_prot_in[p], dtype=np.float64) if p in by_prot_in else np.empty(0) for p in all_prots]
    out_arrs = [np.array(by_prot_out[p], dtype=np.float64) if p in by_prot_out else np.empty(0) for p in all_prots]
    obs_in = float(np.mean(np.concatenate([a for a in in_arrs if a.size]))) * 100.0
    obs_out = float(np.mean(np.concatenate([a for a in out_arrs if a.size]))) * 100.0
    obs_diff = obs_in - obs_out
    rng = np.random.default_rng(seed)
    n_p = len(all_prots)
    boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idxs = rng.integers(0, n_p, size=n_p)
        si = [in_arrs[i] for i in idxs if in_arrs[i].size]
        so = [out_arrs[i] for i in idxs if out_arrs[i].size]
        boots[b] = (float(np.mean(np.concatenate(si))) - float(np.mean(np.concatenate(so)))) * 100.0 if (si and so) else np.nan
    boots = boots[~np.isnan(boots)]
    return {
        "inside_pct": round(obs_in, 2),
        "outside_pct": round(obs_out, 2),
        "inside_minus_outside_pp": round(obs_diff, 2),
        "cluster_boot_ci95": [round(float(np.percentile(boots, 2.5)), 2), round(float(np.percentile(boots, 97.5)), 2)],
    }


def eval_bucket_b_subset(records, seed=SEED):
    if not records:
        return None
    by_prot = defaultdict(list)
    for prot, s_t1, raw_e1, dual_e1, s_t10 in records:
        by_prot[prot].append((s_t1, raw_e1, dual_e1, s_t10))
    arrs = [np.array(v, dtype=np.float64) for v in by_prot.values()]
    full = np.vstack(arrs)
    obs = np.mean(full, axis=0) * 100.0
    rng = np.random.default_rng(seed)
    n_p = len(arrs)
    b_self, b_raw, b_dual, b_gain, b_st10 = [np.empty(N_BOOT) for _ in range(5)]
    for b in range(N_BOOT):
        m = np.vstack([arrs[i] for i in rng.integers(0, n_p, size=n_p)])
        means = np.mean(m, axis=0) * 100.0
        b_self[b], b_raw[b], b_dual[b], b_gain[b], b_st10[b] = means[0], means[1], means[2], means[2] - means[1], means[3]
    return {
        "n_sites": int(full.shape[0]),
        "n_prots": n_p,
        "self_top1_pct": round(float(obs[0]), 2),
        "self_top1_ci95": [round(float(np.percentile(b_self, 2.5)), 2), round(float(np.percentile(b_self, 97.5)), 2)],
        "self_top10_pct": round(float(obs[3]), 2),
        "self_top10_ci95": [round(float(np.percentile(b_st10, 2.5)), 2), round(float(np.percentile(b_st10, 97.5)), 2)],
        "raw_ext_top1_pct": round(float(obs[1]), 2),
        "raw_ext_top1_ci95": [round(float(np.percentile(b_raw, 2.5)), 2), round(float(np.percentile(b_raw, 97.5)), 2)],
        "dual_ext_top1_pct": round(float(obs[2]), 2),
        "dual_ext_top1_ci95": [round(float(np.percentile(b_dual, 2.5)), 2), round(float(np.percentile(b_dual, 97.5)), 2)],
        "dual_minus_raw_pp": round(float(obs[2] - obs[1]), 2),
        "dual_minus_raw_ci95": [round(float(np.percentile(b_gain, 2.5)), 2), round(float(np.percentile(b_gain, 97.5)), 2)],
    }


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--worker":
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
        return

    t0 = time.time()
    acc2name = load_meta()
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    valid_set = set(kin_order)

    doms, no_cat_kinases = load_catalytic_domains(valid_set)
    clean_omni, n_fwd_excl, n_rev_excl = load_bidirectional_clean_omnipath(valid_set)
    auto_all, auto_eco269 = parse_uniprot_autophospho(valid_set)
    target_keys = set(clean_omni.keys())

    tmpdir = tempfile.mkdtemp(prefix="exp039_")
    cfg_pkl = os.path.join(tmpdir, "cfg.pkl")
    with open(cfg_pkl, "wb") as f:
        pickle.dump((kin_order, kin_idx, target_keys, dict(doms)), f)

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
    n_top1_tie = 0
    n_top10_boundary_tie = 0
    n_any_top10_tie = 0
    matched_omni = []
    kin_recs = []

    for pkl in pkls:
        with open(pkl, "rb") as f:
            d = pickle.load(f)
        total_rows += d["n_rows"]
        n_top1_tie += d["n_top1_tie"]
        n_top10_boundary_tie += d["n_top10_boundary_tie"]
        n_any_top10_tie += d["n_any_top10_tie"]
        matched_omni.extend(d["matched_omni"])
        kin_recs.extend(d["kin_recs"])
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    # ===== PART A1: All Human Kinase Sites Stratified by Catalytic Domain =====
    def stratify_kin_recs(recs):
        in_t1, out_t1 = defaultdict(list), defaultdict(list)
        in_t10, out_t10 = defaultdict(list), defaultdict(list)
        in_ps, out_ps = [], []
        in_md, out_md = [], []
        for r in recs:
            acc, in_cat, r_gt, p_self, md = r[0], r[3], r[5], r[7], r[9]
            if in_cat:
                in_t1[acc].append(1 if r_gt == 1 else 0)
                in_t10[acc].append(1 if r_gt <= 10 else 0)
                in_ps.append(p_self)
                in_md.append(md)
            else:
                out_t1[acc].append(1 if r_gt == 1 else 0)
                out_t10[acc].append(1 if r_gt <= 10 else 0)
                out_ps.append(p_self)
                out_md.append(md)
        return {
            "inside_catalytic_domain": {
                "self_top1": cluster_boot_rate_ci(in_t1),
                "self_top10": cluster_boot_rate_ci(in_t10),
                "mean_p_self": round(float(np.mean(in_ps)), 4),
                "mean_margin_D": round(float(np.mean(in_md)), 4),
            },
            "outside_catalytic_domain": {
                "self_top1": cluster_boot_rate_ci(out_t1),
                "self_top10": cluster_boot_rate_ci(out_t10),
                "mean_p_self": round(float(np.mean(out_ps)), 4),
                "mean_margin_D": round(float(np.mean(out_md)), 4),
            },
            "inside_minus_outside_self_top1": cluster_boot_diff_ci(in_t1, out_t1),
            "inside_minus_outside_self_top10": cluster_boot_diff_ci(in_t10, out_t10),
        }

    hvh_kin_recs = [r for r in kin_recs if r[4] in ("high", "very high")]
    part_a1_all_kinase_sites = {
        "all_tiers": stratify_kin_recs(kin_recs),
        "high_plus_vh": stratify_kin_recs(hvh_kin_recs),
    }

    # ===== PART A2: Bidirectional-Cleaned Bucket B Stratified by Catalytic Domain =====
    def build_bucket_b(hvh_only=True, tie_mode="gt"):
        all_list, in_list, out_list = [], [], []
        for sub_acc, site, pos_int, tier, vec in matched_omni:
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
            tset = set(kin_idx[k] for k in ext_true)
            p_self = float(vec[si])
            if tie_mode == "gt":
                r_self = int(np.sum(vec > p_self)) + 1
                self_t1 = 1 if r_self == 1 else 0
                self_t10 = 1 if r_self <= 10 else 0
                # Raw ext top1: any ext true has rank 1 under strict >
                raw_e1 = 1 if any(int(np.sum(vec > vec[ti])) + 1 == 1 for ti in tset) else 0
                # Dual-track: mask self, check if any ext true has rank 1
                v_ext = vec.copy()
                v_ext[si] = -1.0
                dual_e1 = 1 if any(int(np.sum(v_ext > v_ext[ti])) + 1 == 1 for ti in tset) else 0
            else:
                # Conservative worst-case tie-breaking (Basu et al. p.22 Eq. 1)
                r_self = int(np.sum(vec >= p_self))
                self_t1 = 1 if r_self == 1 else 0
                self_t10 = 1 if r_self <= 10 else 0
                raw_e1 = 1 if any(int(np.sum(vec >= vec[ti])) == 1 for ti in tset) else 0
                v_ext = vec.copy()
                v_ext[si] = -1.0
                dual_e1 = 1 if any(int(np.sum(v_ext >= v_ext[ti])) == 1 for ti in tset) else 0

            rec = (sub_acc, self_t1, raw_e1, dual_e1, self_t10)
            all_list.append(rec)
            if is_in_catalytic_domain(sub_acc, pos_int, doms):
                in_list.append(rec)
            else:
                out_list.append(rec)
        return all_list, in_list, out_list

    bb_hvh_all, bb_hvh_in, bb_hvh_out = build_bucket_b(hvh_only=True, tie_mode="gt")
    bb_all_all, bb_all_in, bb_all_out = build_bucket_b(hvh_only=False, tie_mode="gt")
    part_a2_bucket_b_by_domain = {
        "high_plus_vh": {
            "overall": eval_bucket_b_subset(bb_hvh_all),
            "inside_catalytic_domain": eval_bucket_b_subset(bb_hvh_in),
            "outside_catalytic_domain": eval_bucket_b_subset(bb_hvh_out),
        },
        "all_tiers": {
            "overall": eval_bucket_b_subset(bb_all_all),
            "inside_catalytic_domain": eval_bucket_b_subset(bb_all_in),
            "outside_catalytic_domain": eval_bucket_b_subset(bb_all_out),
        },
    }

    # ===== PART A3: Strict ECO:0000269 4-Class Stratified by Catalytic Domain =====
    def eval_eco269_by_domain(recs):
        out_dom = {}
        for dom_label, dom_flag in (("inside_catalytic_domain", 1), ("outside_catalytic_domain", 0)):
            sub_recs = [r for r in recs if r[3] == dom_flag]
            buckets = {"A_only": [], "AB_both": [], "B_only": [], "Unlabeled": []}
            for r in sub_recs:
                key = (r[0], r[1])
                in_a = key in auto_eco269
                in_b = key in clean_omni and any(k != r[0] for k in clean_omni[key])
                if in_a and not in_b:
                    buckets["A_only"].append(r)
                elif in_a and in_b:
                    buckets["AB_both"].append(r)
                elif (not in_a) and in_b:
                    buckets["B_only"].append(r)
                else:
                    buckets["Unlabeled"].append(r)
            summ = {}
            for cname, lst in buckets.items():
                by_p = defaultdict(list)
                for r in lst:
                    by_p[r[0]].append(1 if r[5] == 1 else 0)
                summ[cname] = cluster_boot_rate_ci(by_p)
            out_dom[dom_label] = {
                "classes": summ,
                "auroc_A_only_vs_B_only_margin_D": clustered_auroc_ci(buckets["A_only"], buckets["B_only"], 9),
                "auroc_A_only_vs_B_only_p_self": clustered_auroc_ci(buckets["A_only"], buckets["B_only"], 7),
            }
        return out_dom

    part_a3_eco269_by_domain = {
        "all_tiers": eval_eco269_by_domain(kin_recs),
        "high_plus_vh": eval_eco269_by_domain(hvh_kin_recs),
    }

    # ===== PART B: Exact Worst-Case Tie-Breaking Invariance (Basu et al. p.22 Eq. 1) =====
    site_gt, site_ge = [], []
    pair_gt, pair_ge = [], []
    kin_gt, kin_ge = defaultdict(list), defaultdict(list)
    n_omni_pairs_rank_changed = 0
    n_omni_pairs_top10_changed = 0

    for sub_acc, site, pos_int, tier, vec in matched_omni:
        enz_dict = clean_omni.get((sub_acc, site))
        if not enz_dict:
            continue
        true_kins = list(enz_dict.keys())
        rs_gt = []
        rs_ge = []
        for k in true_kins:
            ki = kin_idx[k]
            s_val = float(vec[ki])
            rg = int(np.sum(vec > s_val)) + 1
            re_ = int(np.sum(vec >= s_val))
            rs_gt.append(rg)
            rs_ge.append(re_)
            if rg != re_:
                n_omni_pairs_rank_changed += 1
            if (rg <= 10) != (re_ <= 10):
                n_omni_pairs_top10_changed += 1
            pair_gt.append(1 if rg <= 10 else 0)
            pair_ge.append(1 if re_ <= 10 else 0)
            kin_gt[k].append(1 if rg <= 10 else 0)
            kin_ge[k].append(1 if re_ <= 10 else 0)
        site_gt.append(1 if min(rs_gt) <= 10 else 0)
        site_ge.append(1 if min(rs_ge) <= 10 else 0)

    qual_kins = sorted([k for k, lst in kin_gt.items() if len(lst) >= 5])
    macro_gt = float(np.mean([100.0 * np.mean(kin_gt[k]) for k in qual_kins]))
    macro_ge = float(np.mean([100.0 * np.mean(kin_ge[k]) for k in qual_kins]))
    site_gt_pct = 100.0 * float(np.mean(site_gt))
    site_ge_pct = 100.0 * float(np.mean(site_ge))
    pair_gt_pct = 100.0 * float(np.mean(pair_gt))
    pair_ge_pct = 100.0 * float(np.mean(pair_ge))

    bb_hvh_ge, _, _ = build_bucket_b(hvh_only=True, tie_mode="ge")
    bb_gt_summ = eval_bucket_b_subset(bb_hvh_all)
    bb_ge_summ = eval_bucket_b_subset(bb_hvh_ge)

    # Check kinase self-assignment tie sensitivity across all kinase sites
    n_kin_self_rank_changed = sum(1 for r in kin_recs if r[5] != r[6])
    n_kin_self_top1_changed = sum(1 for r in kin_recs if (r[5] == 1) != (r[6] == 1))

    part_b_tie_invariance = {
        "proteome_wide_211888_sites": {
            "total_sites": total_rows,
            "sites_with_exact_top1_tie": n_top1_tie,
            "sites_with_exact_top1_tie_pct": round(100.0 * n_top1_tie / total_rows, 4),
            "sites_with_exact_top10_boundary_tie": n_top10_boundary_tie,
            "sites_with_exact_top10_boundary_tie_pct": round(100.0 * n_top10_boundary_tie / total_rows, 4),
            "sites_with_any_tie_within_top10": n_any_top10_tie,
            "sites_with_any_tie_within_top10_pct": round(100.0 * n_any_top10_tie / total_rows, 4),
        },
        "omnipath_bidirectional_cleaned_benchmark": {
            "n_sites": len(site_gt),
            "n_pairs": len(pair_gt),
            "n_kinases_ge5": len(qual_kins),
            "pairs_with_rank_change_gt_vs_ge": n_omni_pairs_rank_changed,
            "pairs_with_top10_flip_gt_vs_ge": n_omni_pairs_top10_changed,
            "site_top10_gt_pct": round(site_gt_pct, 4),
            "site_top10_ge_pct": round(site_ge_pct, 4),
            "site_top10_delta_pp": round(site_ge_pct - site_gt_pct, 4),
            "pair_top10_gt_pct": round(pair_gt_pct, 4),
            "pair_top10_ge_pct": round(pair_ge_pct, 4),
            "pair_top10_delta_pp": round(pair_ge_pct - pair_gt_pct, 4),
            "macro_top10_gt_pct": round(macro_gt, 4),
            "macro_top10_ge_pct": round(macro_ge, 4),
            "macro_top10_delta_pp": round(macro_ge - macro_gt, 4),
        },
        "bucket_b_high_plus_vh_tie_check": {
            "strict_gt": bb_gt_summ,
            "conservative_ge_basu_eq1": bb_ge_summ,
            "delta_self_top1_pp": round(bb_ge_summ["self_top1_pct"] - bb_gt_summ["self_top1_pct"], 4),
            "delta_raw_ext_top1_pp": round(bb_ge_summ["raw_ext_top1_pct"] - bb_gt_summ["raw_ext_top1_pct"], 4),
            "delta_dual_ext_top1_pp": round(bb_ge_summ["dual_ext_top1_pct"] - bb_gt_summ["dual_ext_top1_pct"], 4),
        },
        "all_human_kinase_sites_self_rank_ties": {
            "n_kinase_sites": len(kin_recs),
            "self_rank_changed_n": n_kin_self_rank_changed,
            "self_top1_flipped_n": n_kin_self_top1_changed,
        },
    }

    elapsed = round(time.time() - t0, 2)
    out = {
        "experiment": "EXP-039: Kinase Catalytic-Domain Stratification & Exact Worst-Case Tie-Breaking Invariance",
        "elapsed_sec": elapsed,
        "provenance": {
            "seed": SEED,
            "n_boot": N_BOOT,
            "catalytic_domain_notes": sorted(CATALYTIC_DOMAIN_NOTES),
            "kinases_with_catalytic_domain_n": len(valid_set) - len(no_cat_kinases),
            "kinases_without_catalytic_domain": no_cat_kinases,
            "omnipath_forward_mito_pdk_excluded_rows": n_fwd_excl,
            "omnipath_reverse_o15530_pdh_excluded_rows": n_rev_excl,
            "inputs_sha256": {
                "afk_human_csv": sha256_file(HUMAN_CSV),
                "afk_metadata_csv": sha256_file(HUMAN_META),
                "omnipath_human_enzsub_tsv": sha256_file(OMNIPATH_TSV),
                "uniprot_human_kinases_mod_res_tsv": sha256_file(UNIPROT_MOD_TSV),
                "uniprot_human_kinases_domains_and_seq_tsv": sha256_file(UNIPROT_DOM_TSV),
            },
        },
        "part_a1_all_human_kinase_sites_by_domain": part_a1_all_kinase_sites,
        "part_a2_bucket_b_by_domain": part_a2_bucket_b_by_domain,
        "part_a3_strict_eco269_4class_by_domain": part_a3_eco269_by_domain,
        "part_b_tie_breaking_invariance": part_b_tie_invariance,
    }

    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps({
        "part_a1_high_plus_vh": out["part_a1_all_human_kinase_sites_by_domain"]["high_plus_vh"],
        "part_a2_bucket_b_hvh": out["part_a2_bucket_b_by_domain"]["high_plus_vh"],
        "part_b_summary": {
            "proteome_ties": out["part_b_tie_breaking_invariance"]["proteome_wide_211888_sites"],
            "omnipath": out["part_b_tie_breaking_invariance"]["omnipath_bidirectional_cleaned_benchmark"],
            "bucket_b_deltas": {
                "self_top1": out["part_b_tie_breaking_invariance"]["bucket_b_high_plus_vh_tie_check"]["delta_self_top1_pp"],
                "raw_ext_top1": out["part_b_tie_breaking_invariance"]["bucket_b_high_plus_vh_tie_check"]["delta_raw_ext_top1_pp"],
                "dual_ext_top1": out["part_b_tie_breaking_invariance"]["bucket_b_high_plus_vh_tie_check"]["delta_dual_ext_top1_pp"],
            },
        },
    }, indent=2))


if __name__ == "__main__":
    main()
