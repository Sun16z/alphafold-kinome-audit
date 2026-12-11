#!/usr/bin/env python3
"""EXP-037: PDHK-family fold-sibling control for Q15118 enrichment on AGC activation-loop /
hydrophobic-motif sites (proteome-wide, 211,888 human AFK sites).

Question
--------
EXP-036 showed mitochondrial PDK1 (`Q15118`, Atypical / GHKL-fold PDHK family) enters the AFK
Top-10 on PDPK1 (`O15530`, AGC fold) substrate sites far above its proteome background, including
sites never carrying the `PDK1` alias. Q15118 and O15530 are structurally unrelated folds, so the
cleanest negative control is Q15118's own fold siblings that never carried an alias row in OmniPath:
PDK3 (`Q15120`), PDK4 (`Q16654`) and BCKDK (`O14874`).

  - If the siblings are equally enriched on AGC activation-loop / hydrophobic-motif sites, the
    behaviour is a PDHK-fold-level property of AFK, not specific to the `PDK1` alias.
  - If Q15118 is enriched and the clean siblings are not, the alias-contamination explanation
    (specific to the `PDK1` symbol) regains support (still non-identifiable without AFK labels).

`Q15119` (PDK2) is reported separately: same fold, but it carried 5 ambiguous OmniPath rows.
`O15530` (PDPK1) is the positive control: these motifs are its genuine biological targets.

Site classes (derived from UniProt reviewed sequence + `Domain [FT]`, no external motif database)
-----------------------------------------------------------------------------------------------
  - `AGC_AL`  : any S/T inside the activation segment (first C-lobe `D[FLWYIM]G` in a `Protein
                kinase` domain that is followed by an `[ASP]PE` 15-45 aa downstream, through that
                `[ASP]PE`) of an AGC-group kinase substrate.
  - `AGC_HM`  : the S/T of a hydrophobic motif `F-x-x-[FY]-[ST]-[FY]` within 130 aa C-terminal to
                the first `Protein kinase` domain of an AGC-group kinase substrate.
  - `nonAGC_AL`: same activation-segment rule on non-AGC kinase substrates (comparator: is any
                enrichment AGC-specific or generic to activation loops?).
Group assignment comes from AFK's own `kinase_group` metadata.

Top-10 definition: `rank = 1 + #{kinases with strictly greater score} <= 10`, identical to EXP-036
(equivalently `score >= 10th-largest score`, ties included).

Statistics follow `AGENTS.md` v2.1 rule 9: Top-10 rates on class sites carry substrate-protein-
clustered bootstrap 95% CIs (`B=2,000`, seed `42`); the headline Q15118-minus-sibling contrasts are
PAIRED (same sites, same protein resamples). Results are written to the repository's `results/`
directories and are not committed by this script.

Usage
-----
    python scripts/run_exp037_pdhk_family_agc_motif_control.py
    CDL_BASE=/path/to/Cancer-Discovery-Lab python scripts/run_exp037_pdhk_family_agc_motif_control.py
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

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_CSV = BASE / "data/alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
UNIPROT_DOM_TSV = BASE / "data/external/uniprot_human_kinases_domains_and_seq.tsv"
OUT_JSON = BASE / "alphafold-kinome-audit/results/exp037_pdhk_family_agc_motif_control.json"
OUT_JSON_MAIN = BASE / "results/exp037_pdhk_family_agc_motif_control.json"

FOCAL = {
    "Q15118": "PDK1 / PDHK1 (focal; alias-exposed, 43 ambiguous rows)",
    "Q15119": "PDK2 / PDHK2 (same fold; alias-exposed, 5 ambiguous rows)",
    "Q15120": "PDK3 / PDHK3 (clean fold sibling, negative control)",
    "Q16654": "PDK4 / PDHK4 (clean fold sibling, negative control)",
    "O14874": "BCKDK (clean fold sibling, negative control)",
    "O15530": "PDPK1 (AGC fold, positive control)",
}
FOCAL_ORDER = list(FOCAL)
CLEAN_SIBLINGS = ["Q15120", "Q16654", "O14874"]
CLASSES = ["AGC_AL", "AGC_HM", "AGC_AL_or_HM", "nonAGC_AL"]

N_BOOT = 2000
SEED = 42
TOP_K = 10

DOMAIN_RE = re.compile(r'DOMAIN (\d+)\.\.(\d+); /note="([^"]+)"')
HM_RE = re.compile(r"F..[FY][ST][FY]")
DFG_RE = re.compile(r"D[FLWYIM]G")
APE_RE = re.compile(r"[ASP]PE")

# Canonical sites used only as a parser sanity check (UniProt canonical numbering).
SANITY_EXPECT = {
    ("P31749", 308): "AGC_AL",  # AKT1 T308
    ("P31749", 473): "AGC_HM",  # AKT1 S473
    ("O00141", 256): "AGC_AL",  # SGK1 T256
    ("O00141", 422): "AGC_HM",  # SGK1 S422
    ("P41743", 412): "AGC_AL",  # PRKCI T412
    ("P05771", 500): "AGC_AL",  # PRKCB T500
}


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def load_meta():
    group, name = {}, {}
    with open(HUMAN_META, newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                group[r["kinase_accession"]] = r["kinase_group"]
                name[r["kinase_accession"]] = r["kinase_name"]
    return group, name


def build_site_classes(group):
    """Return {(acc, pos): set(classes)} plus a parser audit."""
    site_cls = defaultdict(set)
    audit = {"kinases_with_pk_domain": 0, "al_resolved": 0, "al_unresolved": [],
             "agc_kinases": 0, "agc_hm_resolved": 0, "agc_hm_unresolved": []}
    csv.field_size_limit(1 << 30)
    with open(UNIPROT_DOM_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc, seq = r["Entry"], r["Sequence"]
            if acc not in group:
                continue
            is_agc = group[acc] == "AGC"
            pk = [(int(s), int(e)) for s, e, note in DOMAIN_RE.findall(r["Domain [FT]"])
                  if note.startswith("Protein kinase")]
            if not pk:
                continue
            audit["kinases_with_pk_domain"] += 1
            if is_agc:
                audit["agc_kinases"] += 1
            al_cls = "AGC_AL" if is_agc else "nonAGC_AL"
            any_al = False
            for ds, de in pk:
                dom = seq[ds - 1:de]
                seg = None
                # Try each DFG-like candidate in the C-lobe (variants DLG/DYG/DIG/DMG/DWG occur,
                # e.g. IKBKB DLG, PRKCI DYG); keep the first one followed by an APE-like motif
                # (APE/SPE/PPE, e.g. AURKA and BMPR1B use PPE) 15-45 aa downstream.
                for mm in DFG_RE.finditer(dom):
                    if mm.start() < 100:  # DFG sits in the C-lobe, well past the N-lobe
                        continue
                    dfg0 = ds - 1 + mm.start()  # 0-based index of D in full sequence
                    am = APE_RE.search(seq, dfg0 + 15)
                    if am is not None and am.start() <= dfg0 + 45:
                        seg = (dfg0, am.end())
                        break
                if seg is None:
                    continue
                any_al = True
                for i in range(*seg):
                    if seq[i] in "ST":
                        site_cls[(acc, i + 1)].add(al_cls)
            if any_al:
                audit["al_resolved"] += 1
            else:
                audit["al_unresolved"].append(acc)
            if is_agc:
                ds, de = pk[0]
                window = seq[de:de + 130]
                hm = HM_RE.search(window)
                if hm:
                    pos = de + hm.start() + 4 + 1  # S/T is the 5th residue of F..[FY][ST][FY]
                    site_cls[(acc, pos)].add("AGC_HM")
                    audit["agc_hm_resolved"] += 1
                else:
                    audit["agc_hm_unresolved"].append(acc)
    for key, cl in site_cls.items():
        if cl & {"AGC_AL", "AGC_HM"}:
            cl.add("AGC_AL_or_HM")
    audit["sanity_check"] = {
        f"{acc}:{pos}": {"expected": exp, "assigned": sorted(site_cls.get((acc, pos), set())),
                         "ok": exp in site_cls.get((acc, pos), set())}
        for (acc, pos), exp in SANITY_EXPECT.items()}
    return site_cls, audit


def scan(kin_order, site_cls):
    idx = {k: i for i, k in enumerate(kin_order)}
    f_idx = np.array([idx[k] for k in FOCAL_ORDER])
    n_rows = 0
    bg_top10 = np.zeros(len(FOCAL_ORDER), dtype=np.int64)
    class_rows = []  # (substrate_acc, pos, residue, classes, top10 flags, ranks)
    csv.field_size_limit(1 << 30)
    with open(HUMAN_CSV, newline="") as f:
        rd = csv.reader(f)
        next(rd)
        for row in rd:
            scores = json.loads(row[7])
            if n_rows == 0 and set(scores) != set(kin_order):
                sys.exit("AFK score keys do not match the 372 human kinases in metadata")
            vec = np.fromiter((scores[k] for k in kin_order), dtype=np.float64, count=len(kin_order))
            fv = vec[f_idx]
            ranks = np.array([int(np.sum(vec > x)) + 1 for x in fv])
            flags = ranks <= TOP_K
            bg_top10 += flags
            n_rows += 1
            key = (row[2], int(row[5]))
            cl = site_cls.get(key)
            if cl and row[6] in ("S", "T"):
                class_rows.append((row[2], int(row[5]), row[6], sorted(cl), flags.astype(np.int8),
                                   ranks.astype(np.int32)))
    return n_rows, bg_top10, class_rows


def clustered_rates(rows_by_prot, rng):
    """Paired protein-clustered bootstrap over the focal kinases on one site class."""
    prots = list(rows_by_prot)
    arrs = [np.vstack(rows_by_prot[p]).astype(np.float64) for p in prots]
    full = np.vstack(arrs)
    obs = 100.0 * full.mean(axis=0)
    n = len(arrs)
    boots = np.empty((N_BOOT, full.shape[1]))
    for b in range(N_BOOT):
        boots[b] = 100.0 * np.vstack([arrs[i] for i in rng.integers(0, n, n)]).mean(axis=0)
    return obs, boots, n, full.shape[0]


def main():
    t0 = time.time()
    group, name = load_meta()
    kin_order = sorted(group)
    for acc in FOCAL_ORDER:
        if acc not in group:
            sys.exit(f"{acc} missing from AFK human metadata")
    site_cls, parser_audit = build_site_classes(group)
    n_rows, bg_top10, class_rows = scan(kin_order, site_cls)
    rng = np.random.default_rng(SEED)

    bg_rate = 100.0 * bg_top10 / n_rows
    out = {
        "experiment": "EXP-037",
        "question": "Is Q15118's Top-10 enrichment on AGC activation-loop / hydrophobic-motif sites "
                    "shared by its clean GHKL/PDHK-fold siblings (PDK3, PDK4, BCKDK)?",
        "focal_kinases": {a: {"label": FOCAL[a], "afk_name": name[a], "afk_group": group[a]}
                          for a in FOCAL_ORDER},
        "provenance": {
            "afk_human_csv": {"bytes": HUMAN_CSV.stat().st_size, "sha256": sha256(HUMAN_CSV),
                              "rows_scanned": n_rows},
            "afk_metadata_sha256": sha256(HUMAN_META),
            "uniprot_domains_and_seq_sha256": sha256(UNIPROT_DOM_TSV),
            "numpy": np.__version__, "seed": SEED, "n_boot": N_BOOT, "top_k": TOP_K,
            "n_human_kinases": len(kin_order),
        },
        "site_class_parser_audit": {**parser_audit,
                                    "al_unresolved": parser_audit["al_unresolved"],
                                    "n_al_unresolved": len(parser_audit["al_unresolved"]),
                                    "n_agc_hm_unresolved": len(parser_audit["agc_hm_unresolved"])},
        "background_top10_pct_all_sites": {a: round(float(r), 3) for a, r in zip(FOCAL_ORDER, bg_rate)},
        "classes": {},
    }

    for cname in CLASSES:
        by_prot = defaultdict(list)
        for acc, pos, res, cl, flags, ranks in class_rows:
            if cname in cl:
                by_prot[acc].append(flags)
        if not by_prot:
            out["classes"][cname] = {"n_sites": 0}
            continue
        obs, boots, n_prot, n_site = clustered_rates(by_prot, rng)
        per_kinase = {}
        for j, a in enumerate(FOCAL_ORDER):
            per_kinase[a] = {
                "top10_pct": round(float(obs[j]), 2),
                "cluster_boot_ci95": [round(float(np.percentile(boots[:, j], 2.5)), 2),
                                      round(float(np.percentile(boots[:, j], 97.5)), 2)],
                "background_top10_pct": round(float(bg_rate[j]), 3),
                "fold_enrichment_vs_background": (round(float(obs[j] / bg_rate[j]), 2)
                                                  if bg_rate[j] > 0 else None),
            }
        q = FOCAL_ORDER.index("Q15118")
        paired = {}
        for sib in CLEAN_SIBLINGS + ["Q15119"]:
            s = FOCAL_ORDER.index(sib)
            d = boots[:, q] - boots[:, s]
            paired[f"Q15118_minus_{sib}"] = {
                "diff_pp": round(float(obs[q] - obs[s]), 2),
                "paired_cluster_boot_ci95": [round(float(np.percentile(d, 2.5)), 2),
                                             round(float(np.percentile(d, 97.5)), 2)],
            }
        sib_idx = [FOCAL_ORDER.index(s) for s in CLEAN_SIBLINGS]
        sib_mean_obs = float(obs[sib_idx].mean())
        d_mean = boots[:, q] - boots[:, sib_idx].mean(axis=1)
        paired["Q15118_minus_mean_clean_siblings"] = {
            "diff_pp": round(float(obs[q] - sib_mean_obs), 2),
            "paired_cluster_boot_ci95": [round(float(np.percentile(d_mean, 2.5)), 2),
                                         round(float(np.percentile(d_mean, 97.5)), 2)],
        }
        out["classes"][cname] = {"n_sites": n_site, "n_substrate_proteins": n_prot,
                                 "per_kinase": per_kinase, "paired_contrasts": paired}

    # Ranks (not scores) on AGC class sites, for audit; consistent with EXP-035/036 outputs.
    out["agc_site_ranks"] = [
        {"substrate": acc, "substrate_name": name.get(acc), "site": f"{res}{pos}",
         "classes": [c for c in cl if c != "AGC_AL_or_HM"],
         **{f"rank_{a}": int(r) for a, r in zip(FOCAL_ORDER, ranks)}}
        for acc, pos, res, cl, flags, ranks in sorted(class_rows, key=lambda x: (x[0], x[1]))
        if "AGC_AL_or_HM" in cl
    ]
    out["elapsed_sec"] = round(time.time() - t0, 2)

    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON_MAIN.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)
    print(f"EXP-037 -> {OUT_JSON}")
    print(json.dumps({k: v for k, v in out.items() if k != "agc_site_ranks"}, indent=1,
                     ensure_ascii=False))


if __name__ == "__main__":
    main()
