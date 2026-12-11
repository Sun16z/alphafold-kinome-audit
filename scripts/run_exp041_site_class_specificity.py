#!/usr/bin/env python3
"""EXP-041: Which site class does the mitochondrial PDHK family over-score in AFK?

Context
-------
`EXP-037` showed the PDHK family (`PDK1` Q15118, `PDK2` Q15119, `PDK3` Q15120, `PDK4` Q16654,
`BCKDK` O14874) enters the AFK Top-10 on 25-58% of kinase activation-segment sites against a
proteome background below 1.5%, and on canonical AGC activation loops routinely outranks the true
upstream kinase PDPK1 (`O15530`). `EXP-037`'s stated open control: is this specific to kinase
activation segments, or generic to flexible / disordered loops?

Design (read-only; one pass over the full human AFK release)
------------------------------------------------------------
Every AFK Ser/Thr site is assigned to exactly one class. Classes 1-4 lie inside the 372 human AFK
kinases, so substrate-protein composition is held roughly constant across them; class 5 is the
non-kinase remainder of the proteome.

  1. `act_segment`            - S/T in a kinase activation segment (same rule as `EXP-037`:
                                first C-lobe `D[FLWYIM]G` in a `Protein kinase` domain that is
                                followed by `[ASP]PE` 15-45 aa downstream, through that `[ASP]PE`).
  2. `pk_domain_other`        - S/T elsewhere inside a `Protein kinase` domain (structured core),
                                only for kinases whose activation segment was resolved.
     `pk_domain_act_unresolved` - kinase-domain S/T of kinases whose activation segment could not
                                be resolved (kept separate so their loop sites cannot leak into
                                the structured-core comparator).
  3. `other_domain`           - S/T inside a non-kinase annotated `DOMAIN` (PH, SH2, AGC-kinase
                                C-terminal, ...): structured but non-catalytic.
  4. `unannotated_region`     - S/T in a kinase protein outside every annotated `DOMAIN`: the
                                flexible-tail / linker proxy, i.e. the comparator this experiment
                                exists for.
  5. `nonkinase_substrate`    - S/T whose substrate is not one of the 372 AFK kinases (no
                                structural resolution available locally; coarse baseline).

Reading
-------
  - `act_segment` >> `unannotated_region`  -> the effect is activation-segment-specific.
  - `act_segment` ~ `unannotated_region`   -> the effect is a generic flexible-loop effect and the
                                             `EXP-037` framing must be rewritten.
  - `act_segment` ~ `pk_domain_other`      -> the effect is kinase-domain-wide, not loop-specific.

Top-10 definition matches `EXP-036`/`EXP-037`: `rank = 1 + #{strictly greater} <= 10`.
Every rate carries a substrate-protein-clustered bootstrap 95% CI (`B=2,000`, seed `42`) on the
ratio estimator (total hits / total sites over resampled proteins); cross-class contrasts resample
both classes' proteins independently, and paired within-protein contrasts resample shared
substrate proteins jointly across both compared regions.

Usage
-----
    python scripts/run_exp041_site_class_specificity.py
    AFK_DATA_ROOT=/path/to/data python scripts/run_exp041_site_class_specificity.py
"""
import csv
import hashlib
import json
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc

HUMAN_CSV = pc.SPECIES_PATHS["human"]["scores"]
HUMAN_META = pc.SPECIES_PATHS["human"]["metadata"]
UNIPROT_DOM_TSV = pc.resolve_external_file("uniprot_human_kinases_domains_and_seq.tsv")
OUT_JSON = pc.RESULTS_ROOT / "exp041_site_class_specificity.json"

PDHK_FAMILY = ["Q15118", "Q15119", "Q15120", "Q16654", "O14874"]
FOCAL = PDHK_FAMILY + ["O15530"]
LABEL = {"Q15118": "PDK1/PDHK1", "Q15119": "PDK2/PDHK2", "Q15120": "PDK3/PDHK3",
         "Q16654": "PDK4/PDHK4", "O14874": "BCKDK", "O15530": "PDPK1 (true AGC upstream)"}
CLASSES = ["act_segment", "pk_domain_other", "pk_domain_act_unresolved", "other_domain",
           "unannotated_region", "nonkinase_substrate"]

N_BOOT = 2000
SEED = 42
TOP_K = 10

DOMAIN_RE = re.compile(r'DOMAIN (\d+)\.\.(\d+); /note="([^"]+)"')
DFG_RE = re.compile(r"D[FLWYIM]G")
APE_RE = re.compile(r"[ASP]PE")

SANITY_EXPECT = {
    ("P31749", 308): "act_segment",        # AKT1 T308, activation loop
    ("P31749", 473): "other_domain",       # AKT1 S473, AGC-kinase C-terminal domain
    ("P31749", 124): "unannotated_region",  # AKT1 S124, PH-kinase linker
    ("O00141", 256): "act_segment",        # SGK1 T256
    ("P05771", 500): "act_segment",        # PRKCB T500
}


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def load_meta():
    group = {}
    with open(HUMAN_META, newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                group[r["kinase_accession"]] = r["kinase_group"]
    return group


ATYPICAL_CATALYTIC_NOTES = {"Alpha-type protein kinase", "Histidine kinase", "PI3K/PI4K catalytic"}


def build_region_map(kin_set):
    """{acc: (act_ranges, pk_ranges, other_ranges, atypical_cat_ranges)} as 1-based inclusive intervals."""
    regions = {}
    audit = {"kinases_in_tsv": 0, "with_pk_domain": 0, "act_resolved": 0, "act_unresolved": [],
             "with_atypical_catalytic_domain": 0}
    csv.field_size_limit(1 << 30)
    with open(UNIPROT_DOM_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc, seq = r["Entry"], r["Sequence"]
            if acc not in kin_set:
                continue
            audit["kinases_in_tsv"] += 1
            doms = [(int(s), int(e), note) for s, e, note in DOMAIN_RE.findall(r["Domain [FT]"])]
            pk = [(s, e) for s, e, note in doms if note.startswith("Protein kinase")]
            other = [(s, e) for s, e, note in doms if not note.startswith("Protein kinase")]
            atypical_cat = [(s, e) for s, e, note in doms if note in ATYPICAL_CATALYTIC_NOTES]
            if atypical_cat:
                audit["with_atypical_catalytic_domain"] += 1
            act = []
            if pk:
                audit["with_pk_domain"] += 1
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
                    audit["act_resolved"] += 1
                else:
                    audit["act_unresolved"].append(acc)
            regions[acc] = (act, pk, other, atypical_cat)
    return regions, audit


def classify(regions, acc, pos):
    reg = regions.get(acc)
    if reg is None:
        return "nonkinase_substrate", None
    act, pk, other, atypical_cat = reg
    if any(s <= pos <= e for s, e in act):
        return "act_segment", None
    if any(s <= pos <= e for s, e in pk):
        return ("pk_domain_other" if act else "pk_domain_act_unresolved"), None
    if any(s <= pos <= e for s, e in other):
        sub = "other_domain_atypical_catalytic" if any(s <= pos <= e for s, e in atypical_cat) else "other_domain_accessory"
        return "other_domain", sub
    return "unannotated_region", None


def scan(kin_order, regions):
    idx = {k: i for i, k in enumerate(kin_order)}
    f_idx = np.array([idx[k] for k in FOCAL])
    # per class: {protein: [hit_counts(6), n_sites]}
    agg = {c: defaultdict(lambda: [np.zeros(len(FOCAL), dtype=np.int64), 0]) for c in CLASSES}
    agg_other_sub = {
        "other_domain_accessory": defaultdict(lambda: [np.zeros(len(FOCAL), dtype=np.int64), 0]),
        "other_domain_atypical_catalytic": defaultdict(lambda: [np.zeros(len(FOCAL), dtype=np.int64), 0]),
    }
    bg_hits = np.zeros(len(FOCAL), dtype=np.int64)
    n_rows = 0
    examples = []
    csv.field_size_limit(1 << 30)
    with open(HUMAN_CSV, newline="") as f:
        rd = csv.reader(f)
        next(rd)
        for row in rd:
            if row[6] not in ("S", "T"):
                continue
            scores = json.loads(row[7])
            if n_rows == 0 and set(scores) != set(kin_order):
                sys.exit("AFK score keys do not match the human kinase metadata")
            vec = np.fromiter((scores[k] for k in kin_order), dtype=np.float64, count=len(kin_order))
            fv = vec[f_idx]
            flags = np.array([int(np.sum(vec > x)) + 1 <= TOP_K for x in fv], dtype=np.int64)
            bg_hits += flags
            n_rows += 1
            acc, pos = row[2], int(row[5])
            cls, sub_cls = classify(regions, acc, pos)
            slot = agg[cls][acc]
            slot[0] += flags
            slot[1] += 1
            if sub_cls is not None:
                s2 = agg_other_sub[sub_cls][acc]
                s2[0] += flags
                s2[1] += 1
            if (acc, pos) in SANITY_EXPECT:
                examples.append({"substrate": acc, "site": f"{row[6]}{pos}", "assigned": cls,
                                 "expected": SANITY_EXPECT[(acc, pos)],
                                 "ok": cls == SANITY_EXPECT[(acc, pos)]})
    return n_rows, bg_hits, agg, agg_other_sub, examples


def class_rates(agg_cls, rng):
    """Protein-clustered bootstrap on the ratio estimator; returns obs, boot matrix, counts."""
    prots = list(agg_cls)
    hits = np.vstack([agg_cls[p][0] for p in prots]).astype(np.float64)
    nsite = np.array([agg_cls[p][1] for p in prots], dtype=np.float64)
    obs = 100.0 * hits.sum(axis=0) / nsite.sum()
    n = len(prots)
    boots = np.empty((N_BOOT, hits.shape[1]))
    for b in range(N_BOOT):
        i = rng.integers(0, n, n)
        boots[b] = 100.0 * hits[i].sum(axis=0) / nsite[i].sum()
    return obs, boots, n, int(nsite.sum())


def ci(arr):
    return [round(float(np.percentile(arr, 2.5)), 2), round(float(np.percentile(arr, 97.5)), 2)]


def main():
    t0 = time.time()
    group = load_meta()
    kin_order = sorted(group)
    for a in FOCAL:
        if a not in group:
            sys.exit(f"{a} missing from AFK human metadata")
    regions, region_audit = build_region_map(set(kin_order))
    n_rows, bg_hits, agg, agg_other_sub, examples = scan(kin_order, regions)
    rng = np.random.default_rng(SEED)

    bg_rate = 100.0 * bg_hits / n_rows
    out = {
        "experiment": "EXP-041",
        "question": "Is the PDHK-family Top-10 enrichment specific to kinase activation segments, "
                    "or generic to flexible / disordered loops?",
        "focal_kinases": {a: LABEL[a] for a in FOCAL},
        "provenance": {
            "afk_human_csv": {"bytes": HUMAN_CSV.stat().st_size, "sha256": sha256(HUMAN_CSV),
                              "ser_thr_rows_scanned": n_rows},
            "afk_metadata_sha256": sha256(HUMAN_META),
            "uniprot_domains_and_seq_sha256": sha256(UNIPROT_DOM_TSV),
            "numpy": np.__version__, "seed": SEED, "n_boot": N_BOOT, "top_k": TOP_K,
            "n_human_kinases": len(kin_order),
        },
        "region_parser_audit": {**{k: v for k, v in region_audit.items() if k != "act_unresolved"},
                                "n_act_unresolved": len(region_audit["act_unresolved"]),
                                "act_unresolved": region_audit["act_unresolved"]},
        "site_class_sanity_check": sorted(examples, key=lambda x: x["substrate"]),
        "background_top10_pct_all_ser_thr_sites": {a: round(float(r), 3)
                                                   for a, r in zip(FOCAL, bg_rate)},
        "classes": {},
    }

    boots_by_class, obs_by_class = {}, {}
    for c in CLASSES:
        if not agg[c]:
            out["classes"][c] = {"n_sites": 0}
            continue
        obs, boots, n_prot, n_site = class_rates(agg[c], rng)
        obs_by_class[c], boots_by_class[c] = obs, boots
        pdhk_idx = [FOCAL.index(a) for a in PDHK_FAMILY]
        fam_obs = float(obs[pdhk_idx].mean())
        fam_boot = boots[:, pdhk_idx].mean(axis=1)
        out["classes"][c] = {
            "n_sites": n_site,
            "n_substrate_proteins": n_prot,
            "pdhk_family_mean_top10_pct": round(fam_obs, 2),
            "pdhk_family_mean_cluster_boot_ci95": ci(fam_boot),
            "per_kinase": {
                a: {"top10_pct": round(float(obs[j]), 2),
                    "cluster_boot_ci95": ci(boots[:, j]),
                    "fold_vs_background": (round(float(obs[j] / bg_rate[j]), 2)
                                           if bg_rate[j] > 0 else None)}
                for j, a in enumerate(FOCAL)},
        }

    # Cross-class contrasts against act_segment (unpaired: independent protein resamples).
    if "act_segment" in boots_by_class:
        ref_b, ref_o = boots_by_class["act_segment"], obs_by_class["act_segment"]
        pdhk_idx = [FOCAL.index(a) for a in PDHK_FAMILY]
        contrasts = {}
        for c in CLASSES:
            if c == "act_segment" or c not in boots_by_class:
                continue
            d_fam = ref_b[:, pdhk_idx].mean(axis=1) - boots_by_class[c][:, pdhk_idx].mean(axis=1)
            contrasts[f"act_segment_minus_{c}"] = {
                "pdhk_family_mean_diff_pp": round(
                    float(ref_o[pdhk_idx].mean() - obs_by_class[c][pdhk_idx].mean()), 2),
                "cluster_boot_ci95": ci(d_fam),
                "per_kinase_diff_pp": {
                    a: {"diff_pp": round(float(ref_o[j] - obs_by_class[c][j]), 2),
                        "cluster_boot_ci95": ci(ref_b[:, j] - boots_by_class[c][:, j])}
                    for j, a in enumerate(FOCAL)},
            }
        out["contrasts_vs_act_segment"] = contrasts

        # Paired within-protein clustered bootstrap restricted to kinases present in BOTH classes
        paired_contrasts = {}
        rng_pair = np.random.default_rng(SEED)
        for c in ("unannotated_region", "pk_domain_other", "other_domain"):
            shared_prots = sorted(set(agg["act_segment"]) & set(agg[c]))
            if not shared_prots:
                continue
            h_a = np.vstack([agg["act_segment"][p][0] for p in shared_prots]).astype(np.float64)
            n_a = np.array([agg["act_segment"][p][1] for p in shared_prots], dtype=np.float64)
            h_c = np.vstack([agg[c][p][0] for p in shared_prots]).astype(np.float64)
            n_c = np.array([agg[c][p][1] for p in shared_prots], dtype=np.float64)
            obs_a = 100.0 * h_a.sum(axis=0) / n_a.sum()
            obs_c = 100.0 * h_c.sum(axis=0) / n_c.sum()
            n_sh = len(shared_prots)
            b_diff = np.empty((N_BOOT, len(FOCAL)))
            for b in range(N_BOOT):
                ii = rng_pair.integers(0, n_sh, n_sh)
                ra = 100.0 * h_a[ii].sum(axis=0) / n_a[ii].sum()
                rc = 100.0 * h_c[ii].sum(axis=0) / n_c[ii].sum()
                b_diff[b] = ra - rc
            d_fam_p = b_diff[:, pdhk_idx].mean(axis=1)
            paired_contrasts[f"paired_act_segment_minus_{c}"] = {
                "n_shared_substrate_proteins": n_sh,
                "n_act_segment_sites": int(n_a.sum()),
                "n_comparator_sites": int(n_c.sum()),
                "act_segment_pdhk_mean_pct": round(float(obs_a[pdhk_idx].mean()), 2),
                "comparator_pdhk_mean_pct": round(float(obs_c[pdhk_idx].mean()), 2),
                "pdhk_family_mean_diff_pp": round(float(obs_a[pdhk_idx].mean() - obs_c[pdhk_idx].mean()), 2),
                "paired_cluster_boot_ci95": ci(d_fam_p),
            }
        out["paired_within_protein_contrasts_vs_act_segment"] = paired_contrasts

    # Supplementary breakdown of other_domain (separate RNG stream to preserve v2.1 regression benchmarks)
    rng_supp = np.random.default_rng(SEED)
    pdhk_idx = [FOCAL.index(a) for a in PDHK_FAMILY]
    other_supp = {}
    for sc in ("other_domain_accessory", "other_domain_atypical_catalytic"):
        obs_s, boots_s, n_prot_s, n_site_s = class_rates(agg_other_sub[sc], rng_supp)
        fam_obs_s = float(obs_s[pdhk_idx].mean())
        fam_boot_s = boots_s[:, pdhk_idx].mean(axis=1)
        other_supp[sc] = {
            "n_sites": n_site_s,
            "n_substrate_proteins": n_prot_s,
            "pdhk_family_mean_top10_pct": round(fam_obs_s, 2),
            "pdhk_family_mean_cluster_boot_ci95": ci(fam_boot_s),
            "per_kinase": {
                a: {"top10_pct": round(float(obs_s[j]), 2),
                    "cluster_boot_ci95": ci(boots_s[:, j])}
                for j, a in enumerate(FOCAL)},
        }
    out["other_domain_supplementary_breakdown"] = other_supp

    out["elapsed_sec"] = round(time.time() - t0, 2)
    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(txt)
    print(f"EXP-041 -> {OUT_JSON}")
    print(txt)


if __name__ == "__main__":
    main()
