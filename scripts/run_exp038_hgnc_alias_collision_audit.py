#!/usr/bin/env python3
"""EXP-038: Full 372-kinase HGNC + UniProt symbol/alias collision audit in human OmniPath.

Purpose
-------
EXP-034A / EXP-035 / EXP-036 identified and quantified the bidirectional `PDK1` (Q15118)
<-> `PDPK1` (O15530) abbreviation collision in human OmniPath (`48` forward + `3` reverse
rows). To verify whether `PDK1`/`PDPK1` is an isolated event or part of a broader symbol
collision pattern across the 372 human AFK Ser/Thr kinases, EXP-038 performs an exhaustive
proteome-wide HGNC (`symbol`, `prev_symbol`, `alias_symbol`) and UniProt (`Gene Names`)
collision audit across:
  1. All 372 human AFK kinases (intra-AFK collisions: shared approved/previous/alias symbols
     between >=2 distinct AFK UniProt accessions).
  2. All 372 human AFK kinases vs the entire HGNC human genome (~44,000 genes) to detect
     cross-family collisions (e.g., `CHEK1`/`CHK1` vs `CHKA`/`CHK`, `MAP3K7`/`TAK1` vs
     `NR2C2`/`TAK1`).
  3. Bidirectional OmniPath enzyme-substrate audit (`omnipath_human_enzsub.tsv`) for every
     intra-AFK colliding pair: row counts, unique sites, overlapping substrates/sites,
     curation effort, source provenance, and specific audit of high-risk pairs.

Provenance & Standards (`AGENTS.md` v2.1)
-----------------------------------------
- Read-only; no upstream data modified or redistributed.
- Logs SHA-256 checksums of all 4 input files.
"""
import csv
import hashlib
import json
import os
import time
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
HGNC_TSV = BASE / "data/external/hgnc_complete_set.txt"
UNIPROT_TSV = BASE / "data/external/uniprot_human_kinases_mod_res.tsv"
OMNIPATH_TSV = BASE / "data/external/omnipath_human_enzsub.tsv"
OUT_JSON = BASE / "alphafold-kinome-audit/results/exp038_hgnc_alias_collision_audit.json"
OUT_JSON_MAIN = BASE / "results/exp038_hgnc_alias_collision_audit.json"


def sha256(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def split_pipe(val: str):
    if not val:
        return []
    return [x.strip() for x in val.strip('"').split("|") if x.strip()]


def load_afk_human_kinases():
    acc2meta = {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                acc2meta[r["kinase_accession"]] = {
                    "accession": r["kinase_accession"],
                    "afk_name": r["kinase_name"],
                    "family": r.get("kinase_family", ""),
                    "group": r.get("kinase_group", ""),
                }
    return acc2meta


def load_uniprot_synonyms(afk_accs):
    acc2syns = defaultdict(set)
    with open(UNIPROT_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["Entry"].strip()
            if acc not in afk_accs:
                continue
            gn = r.get("Gene Names", "").strip()
            if gn:
                for tok in gn.replace(";", " ").split():
                    t = tok.strip()
                    if t:
                        acc2syns[acc].add(t.upper())
    return acc2syns


def load_hgnc(afk_accs):
    """Map HGNC approved/prev/alias symbols for all human genes and for the 372 AFK kinases."""
    sym_to_hgnc_all = defaultdict(list)  # UPPER_SYM -> list of (hgnc_id, symbol, role, uniprot_ids, locus_group)
    afk_hgnc_records = {}  # acc -> dict
    with open(HGNC_TSV, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            if r.get("status") != "Approved":
                continue
            hid = r["hgnc_id"]
            sym = r["symbol"].strip()
            u_ids = split_pipe(r.get("uniprot_ids", ""))
            prevs = split_pipe(r.get("prev_symbol", ""))
            aliases = split_pipe(r.get("alias_symbol", ""))
            lgroup = r.get("locus_group", "")
            rec_info = {
                "hgnc_id": hid,
                "symbol": sym,
                "prev_symbol": prevs,
                "alias_symbol": aliases,
                "uniprot_ids": u_ids,
                "locus_group": lgroup,
                "name": r.get("name", ""),
            }
            sym_to_hgnc_all[sym.upper()].append((hid, sym, "approved", u_ids, lgroup))
            for ps in prevs:
                sym_to_hgnc_all[ps.upper()].append((hid, sym, "prev_symbol", u_ids, lgroup))
            for al in aliases:
                sym_to_hgnc_all[al.upper()].append((hid, sym, "alias_symbol", u_ids, lgroup))
            for u in u_ids:
                if u in afk_accs:
                    afk_hgnc_records[u] = rec_info
    return sym_to_hgnc_all, afk_hgnc_records


def load_omnipath_by_enzyme(afk_accs):
    """Load OmniPath human S/T phosphorylation rows (ce >= 1) indexed by enzyme accession."""
    enz_rows = defaultdict(list)
    enz_sites = defaultdict(set)
    enz_subs = defaultdict(set)
    with open(OMNIPATH_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["modification"] != "phosphorylation" or r["residue_type"] not in ("S", "T"):
                continue
            enz = r["enzyme"]
            if enz not in afk_accs:
                continue
            ce = int(r["curation_effort"]) if r["curation_effort"].isdigit() else 0
            if ce < 1:
                continue
            sub = r["substrate"]
            site = f"{r['residue_type']}{r['residue_offset']}"
            srcs = r.get("sources", "")
            enz_rows[enz].append((sub, site, ce, srcs))
            enz_sites[enz].add((sub, site))
            enz_subs[enz].add(sub)
    return enz_rows, enz_sites, enz_subs


def main():
    t0 = time.time()
    acc2meta = load_afk_human_kinases()
    afk_accs = set(acc2meta.keys())

    sym_to_hgnc_all, afk_hgnc = load_hgnc(afk_accs)
    uniprot_syns = load_uniprot_synonyms(afk_accs)
    enz_rows, enz_sites, enz_subs = load_omnipath_by_enzyme(afk_accs)

    # Check coverage of 372 AFK kinases in HGNC
    unmapped_hgnc = sorted(a for a in afk_accs if a not in afk_hgnc)

    # Build symbol -> AFK accessions map from HGNC (distinguishing approved / prev / alias)
    # and separately from UniProt Gene Names
    hgnc_sym_to_afk = defaultdict(list)  # UPPER_SYM -> list of (acc, approved_sym, role)
    all_sym_to_afk = defaultdict(list)   # UPPER_SYM -> list of (acc, approved_sym, source_role)

    for acc in sorted(afk_accs):
        rec = afk_hgnc.get(acc)
        if rec:
            asym = rec["symbol"]
            hgnc_sym_to_afk[asym.upper()].append((acc, asym, "hgnc_approved"))
            all_sym_to_afk[asym.upper()].append((acc, asym, "hgnc_approved"))
            for ps in rec["prev_symbol"]:
                hgnc_sym_to_afk[ps.upper()].append((acc, asym, "hgnc_prev"))
                all_sym_to_afk[ps.upper()].append((acc, asym, "hgnc_prev"))
            for al in rec["alias_symbol"]:
                hgnc_sym_to_afk[al.upper()].append((acc, asym, "hgnc_alias"))
                all_sym_to_afk[al.upper()].append((acc, asym, "hgnc_alias"))
        else:
            asym = acc2meta[acc]["afk_name"]
        for us in sorted(uniprot_syns.get(acc, set())):
            existing_accs = {x[0] for x in all_sym_to_afk[us]}
            if acc not in existing_accs:
                all_sym_to_afk[us].append((acc, asym, "uniprot_synonym"))

    # 1. Intra-AFK collisions (same symbol maps to >=2 distinct AFK accessions)
    def collect_intra_collisions(sym_map):
        collisions = []
        pair_to_syms = defaultdict(list)
        for sym, entries in sorted(sym_map.items()):
            # Deduplicate by accession (keeping strongest role)
            by_acc = {}
            for acc, asym, role in entries:
                if acc not in by_acc:
                    by_acc[acc] = (asym, role)
            if len(by_acc) < 2:
                continue
            accs_sorted = sorted(by_acc.keys())
            roles = {a: by_acc[a][1] for a in accs_sorted}
            # Classify severity: approved-vs-alias/prev is highest risk (like PDK1 vs PDPK1)
            has_approved = any(r == "hgnc_approved" for r in roles.values())
            ctype = "approved_vs_alias_or_prev" if has_approved else "shared_alias_or_prev"
            entry_detail = []
            for a in accs_sorted:
                entry_detail.append({
                    "accession": a,
                    "hgnc_symbol": by_acc[a][0],
                    "afk_name": acc2meta[a]["afk_name"],
                    "afk_group": acc2meta[a]["group"],
                    "role": by_acc[a][1],
                    "omnipath_st_rows": len(enz_rows[a]),
                    "omnipath_unique_sites": len(enz_sites[a]),
                    "omnipath_unique_substrates": len(enz_subs[a]),
                })
            collisions.append({
                "colliding_symbol": sym,
                "collision_type": ctype,
                "n_afk_kinases": len(accs_sorted),
                "kinases": entry_detail,
            })
            for i in range(len(accs_sorted)):
                for j in range(i + 1, len(accs_sorted)):
                    pair_to_syms[(accs_sorted[i], accs_sorted[j])].append((sym, ctype))
        return collisions, pair_to_syms

    hgnc_intra, hgnc_pairs = collect_intra_collisions(hgnc_sym_to_afk)
    combined_intra, combined_pairs = collect_intra_collisions(all_sym_to_afk)

    # 2. Detailed OmniPath overlap & cross-assignment audit for every colliding AFK pair
    pair_audits = []
    for (a1, a2), sym_list in sorted(combined_pairs.items()):
        s1, s2 = enz_sites[a1], enz_sites[a2]
        sub1, sub2 = enz_subs[a1], enz_subs[a2]
        shared_sites = sorted(s1 & s2)
        shared_subs = sorted(sub1 & sub2)
        sym1 = afk_hgnc[a1]["symbol"] if a1 in afk_hgnc else acc2meta[a1]["afk_name"]
        sym2 = afk_hgnc[a2]["symbol"] if a2 in afk_hgnc else acc2meta[a2]["afk_name"]
        grp1 = acc2meta[a1]["group"]
        grp2 = acc2meta[a2]["group"]
        cross_group = (grp1 != grp2)
        has_approved_collision = any(ct == "approved_vs_alias_or_prev" for _, ct in sym_list)

        # Source breakdown for shared sites
        src_a1 = Counter()
        src_a2 = Counter()
        shared_set = set(shared_sites)
        for sub, site, ce, srcs in enz_rows[a1]:
            if (sub, site) in shared_set:
                for sc in srcs.split(";"):
                    src_a1[sc] += 1
        for sub, site, ce, srcs in enz_rows[a2]:
            if (sub, site) in shared_set:
                for sc in srcs.split(";"):
                    src_a2[sc] += 1

        pair_audits.append({
            "pair": [a1, a2],
            "symbols": [sym1, sym2],
            "groups": [grp1, grp2],
            "cross_kinase_group": cross_group,
            "has_approved_vs_alias_collision": has_approved_collision,
            "colliding_symbols": [s for s, _ in sym_list],
            "omnipath_sites_a1": len(s1),
            "omnipath_sites_a2": len(s2),
            "omnipath_shared_sites_n": len(shared_sites),
            "omnipath_shared_substrates_n": len(shared_subs),
            "shared_site_sources_a1": dict(src_a1.most_common(6)),
            "shared_site_sources_a2": dict(src_a2.most_common(6)),
            "sample_shared_sites": [f"{u}:{st}" for u, st in shared_sites[:10]],
        })

    # Sort pair_audits: highest risk first (approved_vs_alias + shared sites > 0 + cross_group)
    pair_audits.sort(key=lambda x: (
        -int(x["has_approved_vs_alias_collision"]),
        -int(x["cross_kinase_group"]),
        -x["omnipath_shared_sites_n"],
        -(x["omnipath_sites_a1"] + x["omnipath_sites_a2"]),
    ))

    # 3. AFK vs non-AFK genome-wide HGNC approved-vs-alias collisions (for kinases present in OmniPath)
    external_collisions = []
    for acc in sorted(afk_accs):
        rec = afk_hgnc.get(acc)
        if not rec:
            continue
        asym = rec["symbol"]
        # Check if AFK's approved symbol is an alias/prev of another non-AFK protein-coding gene
        for hid, gsym, role, uids, lgroup in sym_to_hgnc_all.get(asym.upper(), []):
            if hid == rec["hgnc_id"] or lgroup != "protein-coding gene":
                continue
            if any(u in afk_accs for u in uids):
                continue
            external_collisions.append({
                "afk_accession": acc,
                "afk_symbol": asym,
                "afk_omnipath_sites": len(enz_sites[acc]),
                "colliding_symbol": asym,
                "direction": "afk_approved_is_other_alias_or_prev",
                "other_hgnc_symbol": gsym,
                "other_role": role,
                "other_uniprot_ids": uids,
            })
        # Check if any of AFK's alias/prev symbols is the APPROVED symbol of a non-AFK protein-coding gene
        for al in set(rec["alias_symbol"] + rec["prev_symbol"]):
            for hid, gsym, role, uids, lgroup in sym_to_hgnc_all.get(al.upper(), []):
                if hid == rec["hgnc_id"] or role != "approved" or lgroup != "protein-coding gene":
                    continue
                if any(u in afk_accs for u in uids):
                    continue
                external_collisions.append({
                    "afk_accession": acc,
                    "afk_symbol": asym,
                    "afk_omnipath_sites": len(enz_sites[acc]),
                    "colliding_symbol": al,
                    "direction": "afk_alias_or_prev_is_other_approved",
                    "other_hgnc_symbol": gsym,
                    "other_role": role,
                    "other_uniprot_ids": uids,
                })

    elapsed = round(time.time() - t0, 2)
    out = {
        "experiment": "EXP-038",
        "elapsed_sec": elapsed,
        "provenance": {
            "afk_metadata": {"path": str(HUMAN_META), "sha256": sha256(HUMAN_META), "n_human_kinases": len(afk_accs)},
            "hgnc_complete_set": {"path": str(HGNC_TSV), "sha256": sha256(HGNC_TSV)},
            "uniprot_mod_res": {"path": str(UNIPROT_TSV), "sha256": sha256(UNIPROT_TSV)},
            "omnipath_tsv": {"path": str(OMNIPATH_TSV), "sha256": sha256(OMNIPATH_TSV)},
        },
        "coverage": {
            "n_afk_human_kinases": len(afk_accs),
            "n_mapped_to_hgnc": len(afk_hgnc),
            "unmapped_to_hgnc": unmapped_hgnc,
            "n_afk_kinases_with_omnipath_st_rows": sum(1 for a in afk_accs if len(enz_sites[a]) > 0),
        },
        "summary": {
            "n_hgnc_intra_afk_colliding_symbols": len(hgnc_intra),
            "n_hgnc_intra_afk_approved_vs_alias_symbols": sum(
                1 for x in hgnc_intra if x["collision_type"] == "approved_vs_alias_or_prev"
            ),
            "n_combined_hgnc_uniprot_intra_afk_colliding_symbols": len(combined_intra),
            "n_combined_intra_afk_colliding_pairs": len(pair_audits),
            "n_pairs_with_approved_vs_alias": sum(1 for x in pair_audits if x["has_approved_vs_alias_collision"]),
            "n_pairs_with_both_in_omnipath": sum(
                1 for x in pair_audits if x["omnipath_sites_a1"] > 0 and x["omnipath_sites_a2"] > 0
            ),
            "n_pairs_with_shared_omnipath_sites": sum(1 for x in pair_audits if x["omnipath_shared_sites_n"] > 0),
            "n_cross_group_pairs_with_shared_omnipath_sites": sum(
                1 for x in pair_audits if x["cross_kinase_group"] and x["omnipath_shared_sites_n"] > 0
            ),
            "n_afk_vs_non_afk_protein_coding_collisions": len(external_collisions),
        },
        "hgnc_intra_afk_approved_vs_alias_detail": [
            x for x in hgnc_intra if x["collision_type"] == "approved_vs_alias_or_prev"
        ],
        "all_intra_afk_pair_audits": pair_audits,
        "afk_vs_non_afk_external_collisions_sample_top30": sorted(
            external_collisions, key=lambda x: -x["afk_omnipath_sites"]
        )[:30],
    }

    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON_MAIN.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)

    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print(json.dumps({
        "coverage": out["coverage"],
        "summary": out["summary"],
        "approved_vs_alias": out["hgnc_intra_afk_approved_vs_alias_detail"],
        "top_15_pair_audits": out["all_intra_afk_pair_audits"][:15],
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
