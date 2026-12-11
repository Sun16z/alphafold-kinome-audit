#!/usr/bin/env python3
"""
EXP-042: Literature-supported noncanonical PDHK/BCKDK substrates & family co-ranking audit.
Checks AFK rankings of all 5 PDHK family members (PDK1-4, BCKDK) and canonical controls on:
  1. Literature-supported noncanonical BCKDK substrates:
     - AKT1 (P31749): T308, S473 (Tian et al., Adv. Sci. 2025, PMID 40789057)
     - MEK1/MAP2K1 (Q02750): S218 (comparator), S222 (canonical UniProt S222; Xue et al. 2017 CST #2338 Ser221)
     - ACLY (P53396): S455 (human S455 / rat S454; White et al., Cell Metab. 2018, PMID 29779826)
  2. Canonical mitochondrial PDHK/BCKDK substrates:
     - PDHA1 (P08559): S232, S293, S300
     - BCKDHA (P12694): S337 (primary regulatory site, mature S293) and S347 (secondary site, mature S303)
  3. Disjoint co-ranking comparison (activation segments vs. non-activation-segment proteome)
     with substrate-protein-clustered bootstrap 95% CIs (B=2,000, seed=42).
"""
import csv
import hashlib
import json
import os
import re
import time
from collections import defaultdict
from pathlib import Path
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc
import numpy as np

t0 = time.time()
DATA_ROOT = pc.DATA_ROOT
BASE = pc.DATA_ROOT.parent
AFK_CSV = BASE / "data" / "alphafold_kinome" / "afk_phosphosite_kinase_prediction_score.csv"
META_CSV = BASE / "data" / "alphafold_kinome" / "afk_predicted_kinase_metadata.csv"
UNIPROT_DOM_TSV = BASE / "data" / "external" / "uniprot_human_kinases_domains_and_seq.tsv"
OUT_MAIN = BASE / "results" / "exp042_noncanonical_pdhk_literature_audit.json"
OUT_AUDIT = BASE / "alphafold-kinome-audit" / "results" / "exp042_noncanonical_pdhk_literature_audit.json"

PDHK = ["Q15118", "Q15119", "Q15120", "Q16654", "O14874"]
PDK14 = ["Q15118", "Q15119", "Q15120", "Q16654"]
FOCAL_NAMES = {
    "Q15118": "PDK1",
    "Q15119": "PDK2",
    "Q15120": "PDK3",
    "Q16654": "PDK4",
    "O14874": "BCKDK",
    "O15530": "PDPK1",
    "P04049": "RAF1",
    "P15056": "BRAF",
    "P31749": "AKT1",
    "P42345": "MTOR",
}

TARGET_PROTS = {
    "P31749": {"name": "AKT1", "sites": {"T308", "S473"}},
    "Q02750": {"name": "MAP2K1/MEK1", "sites": {"S218", "S221", "S222"}},
    "P53396": {"name": "ACLY", "sites": {"S454", "S455"}},
    "P08559": {"name": "PDHA1", "sites": {"S232", "S293", "S300"}},
    "P12694": {"name": "BCKDHA", "sites": {"S293", "S303", "S337", "S347"}},
}

DOMAIN_RE = re.compile(r'DOMAIN (\d+)\.\.(\d+); /note="([^"]+)"')
DFG_RE = re.compile(r"D[FLWYIM]G")
APE_RE = re.compile(r"[ASP]PE")

N_BOOT = 2000
SEED = 42


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def load_human_kinases():
    kins = []
    with META_CSV.open("r", newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                kins.append(r["kinase_accession"])
    return sorted(set(kins))


def load_act_segments(kin_set):
    act_map = {}
    csv.field_size_limit(1 << 30)
    with UNIPROT_DOM_TSV.open("r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc, seq = r["Entry"], r["Sequence"]
            if acc not in kin_set:
                continue
            doms = [(int(s), int(e), note) for s, e, note in DOMAIN_RE.findall(r["Domain [FT]"])]
            pk = [(s, e) for s, e, note in doms if note.startswith("Protein kinase")]
            act = []
            for ds, de in pk:
                dom = seq[ds - 1:de]
                for mm in DFG_RE.finditer(dom):
                    if mm.start() < 100:
                        continue
                    dfg0 = ds - 1 + mm.start()
                    am = APE_RE.search(seq, dfg0 + 15)
                    if am is not None and am.start() <= dfg0 + 45:
                        act.append((dfg0 + 1, am.end()))
                        break
            if act:
                act_map[acc] = act
    return act_map


def is_act_seg(act_map, acc, pos):
    segs = act_map.get(acc)
    if not segs:
        return False
    return any(s <= pos <= e for s, e in segs)


def cluster_boot_corank(by_prot_a, by_prot_b, seed=SEED, n_boot=N_BOOT):
    """Two-sample substrate-protein-clustered bootstrap for disjoint co-ranking rates & contrast."""
    def pack(d):
        prots = sorted(d.keys())
        hits = np.array([sum(d[p]) for p in prots], dtype=np.float64)
        tot = np.array([len(d[p]) for p in prots], dtype=np.float64)
        return len(prots), int(tot.sum()), hits, tot

    npa, nsa, ha, ta = pack(by_prot_a)
    npb, nsb, hb, tb = pack(by_prot_b)
    obs_a = 100.0 * ha.sum() / ta.sum()
    obs_b = 100.0 * hb.sum() / tb.sum()

    rng = np.random.default_rng(seed)
    ba = np.empty(n_boot)
    bb = np.empty(n_boot)
    for b in range(n_boot):
        ia = rng.integers(0, npa, npa)
        ib = rng.integers(0, npb, npb)
        ba[b] = 100.0 * ha[ia].sum() / ta[ia].sum()
        bb[b] = 100.0 * hb[ib].sum() / tb[ib].sum()
    diff = ba - bb
    ratio = ba / np.maximum(bb, 1e-9)

    def ci(arr):
        return [round(float(np.percentile(arr, 2.5)), 2), round(float(np.percentile(arr, 97.5)), 2)]

    return {
        "act_segment_bckdk_top10_n_sites": nsa,
        "act_segment_bckdk_top10_n_prots": npa,
        "act_segment_ge1_pdk14_pct": round(float(obs_a), 2),
        "act_segment_ge1_pdk14_ci95": ci(ba),
        "non_act_segment_bckdk_top10_n_sites": nsb,
        "non_act_segment_bckdk_top10_n_prots": npb,
        "non_act_segment_ge1_pdk14_pct": round(float(obs_b), 2),
        "non_act_segment_ge1_pdk14_ci95": ci(bb),
        "diff_act_minus_non_act_pp": round(float(obs_a - obs_b), 2),
        "diff_act_minus_non_act_ci95": ci(diff),
        "relative_ratio_act_over_non_act": round(float(obs_a / obs_b), 2),
        "relative_ratio_ci95": ci(ratio),
    }


def main():
    kin_order = load_human_kinases()
    idx = {k: i for i, k in enumerate(kin_order)}
    act_map = load_act_segments(set(kin_order))

    bckdk_i = idx["O14874"]
    pdk1_i = idx["Q15118"]
    pdk14_i = [idx[k] for k in PDK14]

    target_records = []
    bckdha_all = []
    acly_top_bckdk = []

    n_total = 0
    n_act_seg = 0

    def init_bucket():
        return {
            "bckdk_top10_total": 0,
            "bckdk_top10_with_ge1_pdk14_top10": 0,
            "bckdk_top10_with_ge2_pdk14_top10": 0,
            "bckdk_top10_with_all4_pdk14_top10": 0,
            "bckdk_top10_solo_no_pdk14_top10": 0,
            "pdk1_top10_total": 0,
            "pdk1_top10_with_bckdk_top10": 0,
            "any_pdhk_top10_total": 0,
            "ge2_pdhk_top10_total": 0,
            "all5_pdhk_top10_total": 0,
        }

    prot_stats = init_bucket()
    act_stats = init_bucket()
    non_act_stats = init_bucket()

    act_bckdk_by_prot = defaultdict(list)
    non_act_bckdk_by_prot = defaultdict(list)

    csv.field_size_limit(1 << 30)
    with AFK_CSV.open("r", newline="") as f:
        rd = csv.reader(f)
        next(rd)
        for row in rd:
            if row[6] not in ("S", "T"):
                continue
            n_total += 1
            acc = row[2]
            pos = int(row[5])
            res = row[6]
            site_str = f"{res}{pos}"
            in_act = is_act_seg(act_map, acc, pos)
            if in_act:
                n_act_seg += 1

            scores = json.loads(row[7])
            vec = np.fromiter((scores[k] for k in kin_order), dtype=np.float64, count=len(kin_order))

            bckdk_rank = int(np.sum(vec > vec[bckdk_i])) + 1
            pdk1_rank = int(np.sum(vec > vec[pdk1_i])) + 1
            pdk14_ranks = [int(np.sum(vec > vec[p])) + 1 for p in pdk14_i]
            n_pdk14_top10 = sum(1 for r in pdk14_ranks if r <= 10)
            n_all5_top10 = n_pdk14_top10 + (1 if bckdk_rank <= 10 else 0)

            if bckdk_rank <= 10:
                flag_ge1 = 1 if n_pdk14_top10 >= 1 else 0
                if in_act:
                    act_bckdk_by_prot[acc].append(flag_ge1)
                else:
                    non_act_bckdk_by_prot[acc].append(flag_ge1)

            targets_to_update = [prot_stats, act_stats] if in_act else [prot_stats, non_act_stats]
            for st in targets_to_update:
                if n_all5_top10 >= 1:
                    st["any_pdhk_top10_total"] += 1
                if n_all5_top10 >= 2:
                    st["ge2_pdhk_top10_total"] += 1
                if n_all5_top10 == 5:
                    st["all5_pdhk_top10_total"] += 1
                if bckdk_rank <= 10:
                    st["bckdk_top10_total"] += 1
                    if n_pdk14_top10 >= 1:
                        st["bckdk_top10_with_ge1_pdk14_top10"] += 1
                    if n_pdk14_top10 >= 2:
                        st["bckdk_top10_with_ge2_pdk14_top10"] += 1
                    if n_pdk14_top10 == 4:
                        st["bckdk_top10_with_all4_pdk14_top10"] += 1
                    if n_pdk14_top10 == 0:
                        st["bckdk_top10_solo_no_pdk14_top10"] += 1
                if pdk1_rank <= 10:
                    st["pdk1_top10_total"] += 1
                    if bckdk_rank <= 10:
                        st["pdk1_top10_with_bckdk_top10"] += 1

            if acc in TARGET_PROTS:
                info = TARGET_PROTS[acc]
                want = (site_str in info["sites"]) or (acc == "P12694")
                if want:
                    ranks = {
                        FOCAL_NAMES[k]: int(np.sum(vec > vec[idx[k]])) + 1
                        for k in FOCAL_NAMES if k in idx
                    }
                    sc_map = {
                        FOCAL_NAMES[k]: round(float(vec[idx[k]]), 6)
                        for k in FOCAL_NAMES if k in idx
                    }
                    top5_idx = np.argsort(-vec)[:5]
                    top5 = [
                        {"kinase": kin_order[j], "score": round(float(vec[j]), 5)}
                        for j in top5_idx
                    ]
                    rec = {
                        "substrate": acc,
                        "gene": info["name"],
                        "site": site_str,
                        "in_activation_segment": in_act,
                        "ranks": ranks,
                        "scores": sc_map,
                        "top5_kinases": top5,
                    }
                    if site_str in info["sites"]:
                        target_records.append(rec)
                    if acc == "P12694":
                        bckdha_all.append(rec)
            if acc == "P53396" and bckdk_rank <= 25:
                acly_top_bckdk.append({
                    "site": site_str,
                    "BCKDK_rank": bckdk_rank,
                    "PDK1_rank": pdk1_rank,
                })

    def finalize_bucket(st):
        bt = max(1, st["bckdk_top10_total"])
        pt = max(1, st["pdk1_top10_total"])
        at = max(1, st["any_pdhk_top10_total"])
        return {
            **st,
            "bckdk_top10_with_ge1_pdk14_pct": round(100.0 * st["bckdk_top10_with_ge1_pdk14_top10"] / bt, 2),
            "bckdk_top10_with_ge2_pdk14_pct": round(100.0 * st["bckdk_top10_with_ge2_pdk14_top10"] / bt, 2),
            "bckdk_top10_with_all4_pdk14_pct": round(100.0 * st["bckdk_top10_with_all4_pdk14_top10"] / bt, 2),
            "bckdk_top10_solo_pct": round(100.0 * st["bckdk_top10_solo_no_pdk14_top10"] / bt, 2),
            "pdk1_top10_with_bckdk_pct": round(100.0 * st["pdk1_top10_with_bckdk_top10"] / pt, 2),
            "ge2_among_any_pdhk_top10_pct": round(100.0 * st["ge2_pdhk_top10_total"] / at, 2),
            "all5_among_any_pdhk_top10_pct": round(100.0 * st["all5_pdhk_top10_total"] / at, 2),
        }

    disjoint_boot = cluster_boot_corank(act_bckdk_by_prot, non_act_bckdk_by_prot)

    result = {
        "experiment": "EXP-042",
        "question": "How does AFK rank all 5 PDHK family members (PDK1-4, BCKDK) on literature-supported noncanonical BCKDK substrates vs. canonical mitochondrial substrates, and how does BCKDK/PDK1-4 co-ranking differ between kinase activation segments and the disjoint non-activation-segment proteome?",
        "provenance": {
            "afk_human_csv_sha256": sha256_file(AFK_CSV),
            "afk_metadata_sha256": sha256_file(META_CSV),
            "uniprot_domains_and_seq_sha256": sha256_file(UNIPROT_DOM_TSV),
            "n_human_sites_scanned": n_total,
            "n_activation_segment_sites": n_act_seg,
            "n_human_kinases": len(kin_order),
            "seed": SEED,
            "n_boot": N_BOOT,
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "literature_noncanonical_and_canonical_sites": target_records,
        "bckdha_all_sites_in_afk": bckdha_all,
        "acly_bckdk_top25_sites": acly_top_bckdk,
        "proteome_wide_bckdk_pdk14_coranking": finalize_bucket(prot_stats),
        "activation_segment_bckdk_pdk14_coranking": finalize_bucket(act_stats),
        "non_activation_segment_bckdk_pdk14_coranking": finalize_bucket(non_act_stats),
        "disjoint_coranking_contrast_cluster_boot": disjoint_boot,
    }

    txt = json.dumps(result, indent=2, ensure_ascii=False)
    OUT_MAIN.parent.mkdir(parents=True, exist_ok=True)
    OUT_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    OUT_MAIN.write_text(txt)
    OUT_AUDIT.write_text(txt)

    print("=== DISJOINT CO-RANKING CONTRAST (CLUSTER BOOT) ===")
    print(json.dumps(disjoint_boot, indent=2))


if __name__ == "__main__":
    main()
