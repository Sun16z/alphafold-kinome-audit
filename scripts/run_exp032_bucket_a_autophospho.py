#!/usr/bin/env python3
"""
EXP-032: Four-Class Autophosphorylation Evidence Audit (Bucket A, B, A∩B, Unlabeled).
Uses UniProtKB reviewed human kinase MOD_RES ('by autocatalysis', all & strict ECO:0000269 experimental)
cross-referenced with OmniPath trans-phosphorylation (enzyme != substrate, ce >= 1) on the human AFK matrix.
Tests:
  1. AFK Self-Top-1 rate and A(s), U(s), D(s) distributions across A, B, A∩B, Unlabeled.
  2. Exact AUROC and Mann-Whitney U p-value of A(s), U(s), and D(s) separating Class A vs Class B
     (both all sites and restricted to Self-Top-1 sites; both all_tiers and high+vh).
  3. Checks exact evidence status of top textbook sites (CHEK2 T68, MAPK1 T185, AKT1 T308, RPS6KB1 T412, MAP2K1 S218).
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
from collections import defaultdict
from pathlib import Path
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc
import numpy as np
from scipy.stats import mannwhitneyu

DATA_ROOT = pc.DATA_ROOT
BASE = pc.DATA_ROOT.parent
HUMAN_CSV = DATA_ROOT / "alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = DATA_ROOT / "alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = DATA_ROOT / "external/omnipath_human_enzsub.tsv"
UNIPROT_TSV = DATA_ROOT / "external/uniprot_human_kinases_mod_res.tsv"
OUT_JSON = pc.RESULTS_ROOT / "exp032_bucket_a_autophospho.json"


def load_human_kinases():
    acc2name, acc2fam = {}, {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            acc2name[r["kinase_accession"]] = r["kinase_name"]
            acc2fam[r["kinase_accession"]] = r["kinase_family"]
    return acc2name, acc2fam


def parse_uniprot_autophospho(valid_kinases):
    """
    Parse MOD_RES entries with 'by autocatalysis' on S/T for valid AFK kinases.
    Returns:
      auto_all: dict (acc, site_str) -> {"eco269": bool, "note": str, "evidence": str}
    """
    auto_all = {}
    mod_re = re.compile(r'MOD_RES\s+(\d+);\s*/note="([^"]+)"(?:;\s*/evidence="([^"]+)")?')
    with open(UNIPROT_TSV, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            acc = r["Entry"]
            if acc not in valid_kinases:
                continue
            ft = r.get("Modified residue", "")
            if not ft:
                continue
            for m in mod_re.finditer(ft):
                pos, note, ev = m.group(1), m.group(2), m.group(3) or ""
                nl = note.lower()
                if "autocatalysis" not in nl:
                    continue
                if "phosphoserine" in nl:
                    res = "S"
                elif "phosphothreonine" in nl:
                    res = "T"
                else:
                    continue
                site = f"{res}{pos}"
                eco269 = ("ECO:0000269" in ev)
                auto_all[(acc, site)] = {
                    "eco269": eco269,
                    "note": note,
                    "evidence": ev,
                }
    return auto_all


def load_omnipath_ext(valid_kinases):
    ext_map = defaultdict(dict)
    with open(OMNIPATH_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["modification"] != "phosphorylation" or r["residue_type"] not in ("S", "T"):
                continue
            enz = r["enzyme"]
            sub = r["substrate"]
            if enz not in valid_kinases or sub not in valid_kinases or enz == sub:
                continue
            ce = int(r["curation_effort"]) if r["curation_effort"].isdigit() else 0
            if ce < 1:
                continue
            site = f"{r['residue_type']}{r['residue_offset']}"
            if ce > ext_map[(sub, site)].get(enz, -1):
                ext_map[(sub, site)][enz] = ce
    return ext_map


def worker(start_byte, end_byte, kin_pkl, out_pkl):
    with open(kin_pkl, "rb") as f:
        kin_order, kin_idx = pickle.load(f)
    recs = []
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
            if sub_acc not in kin_idx:
                continue
            site = f"{row[6]}{row[5]}"
            etd10 = float(row[8])
            tier = row[9]
            sc = json.loads(row[7])
            vec = np.array([sc[k] for k in kin_order], dtype=np.float64)
            si = kin_idx[sub_acc]
            p_self = float(vec[si])
            self_rank = int(np.sum(vec > p_self)) + 1
            v_ext = vec.copy()
            v_ext[si] = -1.0
            u_ext = float(np.max(v_ext))
            recs.append((sub_acc, site, tier, etd10, self_rank, p_self, u_ext, p_self - u_ext))
    with open(out_pkl, "wb") as pf:
        pickle.dump(recs, pf)


def auroc_and_mwu(pos_vals, neg_vals):
    if not pos_vals or not neg_vals:
        return None
    a = np.asarray(pos_vals, dtype=np.float64)
    b = np.asarray(neg_vals, dtype=np.float64)
    u_stat, p_val = mannwhitneyu(a, b, alternative="two-sided")
    auroc = float(u_stat / (a.size * b.size))
    return {
        "n_pos_A": int(a.size),
        "n_neg_B": int(b.size),
        "auroc": round(auroc, 4),
        "mwu_p": float(f"{p_val:.3e}"),
        "median_A": round(float(np.median(a)), 4),
        "median_B": round(float(np.median(b)), 4),
    }


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--worker":
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
        return

    t0 = time.time()
    acc2name, acc2fam = load_human_kinases()
    kin_order = sorted(acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    valid_set = set(kin_order)

    auto_all = parse_uniprot_autophospho(valid_set)
    auto_eco269 = {k: v for k, v in auto_all.items() if v["eco269"]}
    ext_map = load_omnipath_ext(valid_set)

    tmpdir = tempfile.mkdtemp(prefix="exp032_")
    kin_pkl = os.path.join(tmpdir, "kin.pkl")
    with open(kin_pkl, "wb") as f:
        pickle.dump((kin_order, kin_idx), f)

    fsize = os.path.getsize(HUMAN_CSV)
    n_workers = 8
    chunk = fsize // n_workers
    procs, pkls = [], []
    for i in range(n_workers):
        s = i * chunk
        e = fsize if i == n_workers - 1 else (i + 1) * chunk
        pkl = os.path.join(tmpdir, f"w{i}.pkl")
        pkls.append(pkl)
        procs.append(subprocess.Popen([sys.executable, __file__, "--worker", str(s), str(e), kin_pkl, pkl]))
    for p in procs:
        if p.wait() != 0:
            raise RuntimeError("Worker failed")

    all_recs = []
    for pkl in pkls:
        with open(pkl, "rb") as f:
            all_recs.extend(pickle.load(f))
        os.remove(pkl)
    os.remove(kin_pkl)
    os.rmdir(tmpdir)

    def evaluate_taxonomy(auto_dict, label):
        def run_subset(recs, sub_lbl):
            classes = {"A_auto_only": [], "B_ext_only": [], "AB_both": [], "Unlabeled": []}
            for r in recs:
                key = (r[0], r[1])
                in_a = key in auto_dict
                in_b = key in ext_map
                if in_a and not in_b:
                    classes["A_auto_only"].append(r)
                elif (not in_a) and in_b:
                    classes["B_ext_only"].append(r)
                elif in_a and in_b:
                    classes["AB_both"].append(r)
                else:
                    classes["Unlabeled"].append(r)

            summary = {}
            for cname, lst in classes.items():
                if not lst:
                    summary[cname] = {"n_sites": 0}
                    continue
                n_kin = len(set(x[0] for x in lst))
                self_t1 = [x for x in lst if x[4] == 1]
                summary[cname] = {
                    "n_sites": len(lst),
                    "n_unique_kinases": n_kin,
                    "self_top1_n": len(self_t1),
                    "self_top1_pct": round(100.0 * len(self_t1) / len(lst), 2),
                    "median_p_self_A": round(float(np.median([x[5] for x in lst])), 4),
                    "median_u_ext_U": round(float(np.median([x[6] for x in lst])), 4),
                    "median_margin_D": round(float(np.median([x[7] for x in lst])), 4),
                    "median_margin_D_among_self_top1": round(float(np.median([x[7] for x in self_t1])), 4) if self_t1 else None,
                }

            a_all = classes["A_auto_only"]
            b_all = classes["B_ext_only"]
            a_st1 = [x for x in a_all if x[4] == 1]
            b_st1 = [x for x in b_all if x[4] == 1]

            sep = {
                "all_sites_A_vs_B": {
                    "p_self": auroc_and_mwu([x[5] for x in a_all], [x[5] for x in b_all]),
                    "u_ext_inv": auroc_and_mwu([-x[6] for x in a_all], [-x[6] for x in b_all]),
                    "margin_D": auroc_and_mwu([x[7] for x in a_all], [x[7] for x in b_all]),
                },
                "among_self_top1_A_vs_B": {
                    "p_self": auroc_and_mwu([x[5] for x in a_st1], [x[5] for x in b_st1]),
                    "u_ext_inv": auroc_and_mwu([-x[6] for x in a_st1], [-x[6] for x in b_st1]),
                    "margin_D": auroc_and_mwu([x[7] for x in a_st1], [x[7] for x in b_st1]),
                },
            }
            return {"subset": sub_lbl, "classes": summary, "separation_A_vs_B": sep}

        hvh_recs = [r for r in all_recs if r[2] in ("high", "very high")]
        return {
            "label": label,
            "total_uniprot_autophospho_in_afk_kinases": len(auto_dict),
            "unique_kinases_in_uniprot_autophospho": len(set(k[0] for k in auto_dict)),
            "all_tiers": run_subset(all_recs, "all_tiers"),
            "high_plus_vh": run_subset(hvh_recs, "high_plus_vh"),
        }

    # Check the 5 textbook sites explicitly
    textbook = [
        ("O96017", "T68", "CHEK2"),
        ("P28482", "T185", "MAPK1"),
        ("P31749", "T308", "AKT1"),
        ("P23443", "T412", "RPS6KB1"),
        ("Q02750", "S218", "MAP2K1"),
    ]
    rec_map = {(r[0], r[1]): r for r in all_recs}
    tb_check = []
    for acc, site, name in textbook:
        in_a = (acc, site) in auto_all
        in_a269 = (acc, site) in auto_eco269
        in_b = (acc, site) in ext_map
        r = rec_map.get((acc, site))
        tb_check.append({
            "kinase": name,
            "acc": acc,
            "site": site,
            "uniprot_autocatalysis": in_a,
            "uniprot_eco269": in_a269,
            "omnipath_external": in_b,
            "p_self": round(r[5], 4) if r else None,
            "u_ext": round(r[6], 4) if r else None,
            "margin_D": round(r[7], 4) if r else None,
        })

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "uniprot_all_autocatalysis": evaluate_taxonomy(auto_all, "uniprot_all_autocatalysis"),
        "uniprot_strict_eco269": evaluate_taxonomy(auto_eco269, "uniprot_strict_eco269"),
        "textbook_5_sites_check": tb_check,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
