#!/usr/bin/env python3
"""
EXP-040: Cross-Model Comparison on Bucket B (AlphaFold Kinome vs The Kinase Library Ser/Thr PSSMs).

Tests whether kinase self-assignment suppressing external upstream regulators on human
kinase substrates (Bucket B) is specific to structure-based AFK or shared by sequence-motif
PSSMs from Johnson et al. (Nature 2023, Supplementary Table 2, `ser_thr_all_norm_scaled_matrice`).

Reports BOTH:
  1. Raw PSSM log2 score ranking (sum of log2 scaled values across positions -5..-1, +1..+4).
  2. Per-kinase empirical background percentile ranking (calibrated across all AFK-scored
     human kinase phosphosites, matching The Kinase Library's percentile ranking paradigm).

Compares AFK vs Kinase Library PSSM head-to-head on the EXACT SAME covered kinase subset
(K_common = overlap between AFK 372 human kinases and Johnson 2023 303 Ser/Thr kinases),
with protein-clustered bootstrap 95% CIs (B=2000, seed=42), plus inside vs outside catalytic
domain stratification.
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
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
import numpy as np

BASE = Path(os.environ.get("CDL_BASE", Path(__file__).resolve().parent.parent.parent))
HUMAN_CSV = BASE / "data/alphafold_kinome/afk_phosphosite_kinase_prediction_score.csv"
HUMAN_META = BASE / "data/alphafold_kinome/afk_predicted_kinase_metadata.csv"
OMNIPATH_TSV = BASE / "data/external/omnipath_human_enzsub.tsv"
UNIPROT_DOM_TSV = BASE / "data/external/uniprot_human_kinases_domains_and_seq.tsv"
HGNC_TSV = BASE / "data/external/hgnc_complete_set.txt"
JOHNSON_XLSX = BASE / "data/external/johnson2023_ser_thr_pssm_supp_table2.xlsx"

OUT_JSON = BASE / "alphafold-kinome-audit/results/exp040_kinase_library_pssm_bucket_b.json"
OUT_JSON_MAIN = BASE / "results/exp040_kinase_library_pssm_bucket_b.json"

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

# Explicit verified disambiguation for Johnson 2023 kinase names that are non-HGNC synonyms or ambiguous
EXPLICIT_JOHNSON_TO_HGNC = {
    "NIK": "MAP3K14",
    "PAK5": "PAK5",       # AFK name PAK7, HGNC approved PAK5 (Q9P286)
    "TAO1": "TAOK1",
    "ALPHAK3": "ALPK3",
    "CAMK1A": "CAMK1",
    "CK1A2": "CSNK1A1L",
    "CK1D": "CSNK1D",
    "CK1E": "CSNK1E",
    "CK1G1": "CSNK1G1",
    "CK1G3": "CSNK1G3",
    "DMPK1": "DMPK",
    "KHS2": "MAP4K3",
    "P38A": "MAPK14",
    "P38B": "MAPK11",
    "P38D": "MAPK13",
    "P38G": "MAPK12",
    "P70S6K": "RPS6KB1",
    "PKCH": "PRKCH",
    "PKCT": "PRKCQ",
    "PKCZ": "PRKCZ",
    "STLK3": "STK39",
    "TAO3": "TAOK3",
    "PDHK1": "PDK1",      # Q15118 mitochondrial pyruvate dehydrogenase kinase 1
    "PDK1": "PDPK1",      # O15530 3-phosphoinositide-dependent protein kinase 1 (Johnson et al. 2023 uses PDK1 for PDPK1 and PDHK1 for mitochondrial PDK1)
}

FLANK_POSITIONS = [-5, -4, -3, -2, -1, 1, 2, 3, 4]
STD_AAS = list("ACDEFGHIKLMNPQRSTVWY")
AA_TO_IDX = {aa: i for i, aa in enumerate(STD_AAS)}

N_BOOT = 2000
SEED = 42


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_afk_meta():
    acc2name = {}
    with open(HUMAN_META, "r", newline="") as f:
        for r in csv.DictReader(f):
            if r["kinase_taxid"] == "9606":
                acc2name[r["kinase_accession"]] = r["kinase_name"]
    return acc2name


def load_uniprot_seq_and_domains(valid_kinases):
    seqs = {}
    doms = defaultdict(list)
    gene_names = {}
    dom_re = re.compile(r'DOMAIN\s+(\d+)\.\.(\d+);\s*/note="([^"]+)"')
    with open(UNIPROT_DOM_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["Entry"]
            if acc not in valid_kinases:
                continue
            seqs[acc] = r["Sequence"].strip().upper()
            gene_names[acc] = r["Gene Names"].split()
            for m in dom_re.finditer(r.get("Domain [FT]", "")):
                s, e, note = int(m.group(1)), int(m.group(2)), m.group(3)
                if note in CATALYTIC_DOMAIN_NOTES:
                    doms[acc].append((s, e))
    return seqs, doms, gene_names


def load_bidirectional_clean_omnipath(valid_kinases):
    clean_map = defaultdict(dict)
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
                continue
            if enz == PDPK1_ACC and sub in MITO_TRUE_SUBS:
                continue
            if ce > clean_map[(sub, site)].get(enz, -1):
                clean_map[(sub, site)][enz] = ce
    return clean_map


def parse_johnson_sheet4():
    """Parse Sheet 4 (ser_thr_all_norm_scaled_matrice) strictly by Excel cell column coordinates."""
    z = zipfile.ZipFile(JOHNSON_XLSX)
    ss = []
    root_ss = ET.fromstring(z.read("xl/sharedStrings.xml"))
    ns_m = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    for si in root_ss.findall(f"{{{ns_m}}}si"):
        ss.append("".join(t.text or "" for t in si.iter(f"{{{ns_m}}}t")))

    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    rid_to_target = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
    ns_r = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    s4_path = None
    for sh in wb.findall(f".//{{{ns_m}}}sheet"):
        if "scaled" in sh.attrib["name"]:
            s4_path = "xl/" + rid_to_target[sh.attrib[f"{{{ns_r}}}id"]]
            break
    if not s4_path:
        raise RuntimeError("Could not find ser_thr_all_norm_scaled_matrice sheet")

    root = ET.fromstring(z.read(s4_path))
    rows = []
    for row in root.findall(f".//{{{ns_m}}}row"):
        r_dict = {}
        for c in row.findall(f"{{{ns_m}}}c"):
            col = re.match(r"([A-Z]+)", c.attrib["r"]).group(1)
            t = c.attrib.get("t")
            v = c.find(f"{{{ns_m}}}v")
            if v is None:
                continue
            r_dict[col] = ss[int(v.text)] if t == "s" else v.text
        rows.append(r_dict)

    hdr = rows[0]
    # Map (pos_int, aa_char) -> col_letter for standard 20 AAs
    pos_aa_to_col = {}
    for col, label in hdr.items():
        m = re.match(r"^(-?\d+)([A-Z])$", label)
        if m:
            pos_int = int(m.group(1))
            aa = m.group(2)
            if pos_int in FLANK_POSITIONS and aa in AA_TO_IDX:
                pos_aa_to_col[(pos_int, aa)] = col
    assert len(pos_aa_to_col) == 9 * 20, f"Expected 180 standard (pos, AA) cols, got {len(pos_aa_to_col)}"

    pssms = {}  # johnson_name -> np.ndarray shape (9, 20) of log2(val)
    for r in rows[1:]:
        kname = r.get("A")
        if not kname:
            continue
        mat = np.zeros((9, 20), dtype=np.float64)
        for pi, pos in enumerate(FLANK_POSITIONS):
            for ai, aa in enumerate(STD_AAS):
                col = pos_aa_to_col[(pos, aa)]
                val = float(r[col])
                # Guard against 0 if any (none expected in scaled matrices, clip at 1e-6)
                mat[pi, ai] = np.log2(max(val, 1e-6))
        pssms[kname] = mat
    return pssms


def map_johnson_to_afk(j_names, afk_acc2name, uniprot_gene_names):
    sym_to_accs = defaultdict(set)
    hgnc_approved_to_acc = {}

    for acc, nm in afk_acc2name.items():
        sym_to_accs[nm.upper()].add(acc)
    for acc, toks in uniprot_gene_names.items():
        for tok in toks:
            sym_to_accs[tok.upper()].add(acc)

    with open(HGNC_TSV, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            u = r.get("uniprot_ids", "")
            if not u:
                continue
            accs = [a for a in u.split("|") if a in afk_acc2name]
            if not accs:
                continue
            app = r.get("symbol", "").strip().upper()
            if app and len(accs) == 1:
                hgnc_approved_to_acc[app] = accs[0]
            for field in ("symbol", "alias_symbol", "prev_symbol"):
                val = r.get(field, "")
                if not val:
                    continue
                for tok in val.split("|"):
                    tok = tok.strip().strip('"').upper()
                    if tok:
                        for a in accs:
                            sym_to_accs[tok].add(a)

    j_to_acc = {}
    acc_to_j = {}
    unmapped = []
    for jn in sorted(j_names):
        ju = jn.upper()
        acc = None
        if ju in EXPLICIT_JOHNSON_TO_HGNC:
            target_hgnc = EXPLICIT_JOHNSON_TO_HGNC[ju]
            acc = hgnc_approved_to_acc.get(target_hgnc)
        if acc is None:
            hits = sym_to_accs.get(ju, set())
            if len(hits) == 1:
                acc = next(iter(hits))
            elif len(hits) > 1:
                if ju in hgnc_approved_to_acc and hgnc_approved_to_acc[ju] in hits:
                    acc = hgnc_approved_to_acc[ju]
                else:
                    exact = [a for a in hits if afk_acc2name[a].upper() == ju]
                    if len(exact) == 1:
                        acc = exact[0]
        if acc is not None:
            j_to_acc[jn] = acc
            acc_to_j[acc] = jn
        else:
            unmapped.append(jn)
    return j_to_acc, acc_to_j, unmapped


def worker(start_byte, end_byte, cfg_pkl, out_pkl):
    with open(cfg_pkl, "rb") as f:
        kin_order, kin_idx = pickle.load(f)

    kin_site_rows = []  # (sub_acc, site, pos_int, res, tier, vec_float32)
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
            if sub_acc not in kin_idx:
                continue
            pos_int = int(row[5])
            res = row[6]
            site = f"{res}{pos_int}"
            tier = row[9]
            scores = json.loads(row[7])
            vec = np.array([scores[k] for k in kin_order], dtype=np.float32)
            kin_site_rows.append((sub_acc, site, pos_int, res, tier, vec))

    with open(out_pkl, "wb") as pf:
        pickle.dump(kin_site_rows, pf)


def score_site_pssm(seq, pos_1based, pssm_tensor):
    """Score a single site against all K_common kinases. pssm_tensor: shape (K, 9, 20)."""
    L = len(seq)
    idx0 = pos_1based - 1
    out = np.zeros(pssm_tensor.shape[0], dtype=np.float64)
    for pi, rel in enumerate(FLANK_POSITIONS):
        p = idx0 + rel
        if 0 <= p < L:
            aa = seq[p]
            ai = AA_TO_IDX.get(aa)
            if ai is not None:
                out += pssm_tensor[:, pi, ai]
    return out


def eval_paired_bucket_b(recs, seed=SEED):
    """
    recs: list of dicts with keys:
      prot, afk_self_t1, afk_self_t10, afk_raw_e1, afk_dual_e1,
            pr_self_t1, pr_self_t10, pr_raw_e1, pr_dual_e1,   (raw PSSM log2)
            pp_self_t1, pp_self_t10, pp_raw_e1, pp_dual_e1    (percentile PSSM)
    """
    if not recs:
        return None
    by_prot = defaultdict(list)
    for r in recs:
        by_prot[r["prot"]].append([
            r["afk_self_t1"], r["afk_self_t10"], r["afk_raw_e1"], r["afk_dual_e1"],
            r["pr_self_t1"], r["pr_self_t10"], r["pr_raw_e1"], r["pr_dual_e1"],
            r["pp_self_t1"], r["pp_self_t10"], r["pp_raw_e1"], r["pp_dual_e1"],
        ])
    arrs = [np.array(v, dtype=np.float64) for v in by_prot.values()]
    full = np.vstack(arrs)
    obs = np.mean(full, axis=0) * 100.0
    n_p = len(arrs)
    rng = np.random.default_rng(seed)
    boot_m = np.empty((N_BOOT, 12), dtype=np.float64)
    for b in range(N_BOOT):
        m = np.vstack([arrs[i] for i in rng.integers(0, n_p, size=n_p)])
        boot_m[b] = np.mean(m, axis=0) * 100.0

    def summarize_model(offset):
        s1, s10, r1, d1 = offset, offset + 1, offset + 2, offset + 3
        gain_obs = obs[d1] - obs[r1]
        gain_b = boot_m[:, d1] - boot_m[:, r1]
        return {
            "self_top1_pct": round(float(obs[s1]), 2),
            "self_top1_ci95": [round(float(np.percentile(boot_m[:, s1], 2.5)), 2), round(float(np.percentile(boot_m[:, s1], 97.5)), 2)],
            "self_top10_pct": round(float(obs[s10]), 2),
            "self_top10_ci95": [round(float(np.percentile(boot_m[:, s10], 2.5)), 2), round(float(np.percentile(boot_m[:, s10], 97.5)), 2)],
            "raw_ext_top1_pct": round(float(obs[r1]), 2),
            "raw_ext_top1_ci95": [round(float(np.percentile(boot_m[:, r1], 2.5)), 2), round(float(np.percentile(boot_m[:, r1], 97.5)), 2)],
            "dual_ext_top1_pct": round(float(obs[d1]), 2),
            "dual_ext_top1_ci95": [round(float(np.percentile(boot_m[:, d1], 2.5)), 2), round(float(np.percentile(boot_m[:, d1], 97.5)), 2)],
            "dual_minus_raw_pp": round(float(gain_obs), 2),
            "dual_minus_raw_ci95": [round(float(np.percentile(gain_b, 2.5)), 2), round(float(np.percentile(gain_b, 97.5)), 2)],
        }

    def diff_block(a_col, b_col):
        d_obs = obs[a_col] - obs[b_col]
        d_b = boot_m[:, a_col] - boot_m[:, b_col]
        return {
            "diff_pp": round(float(d_obs), 2),
            "ci95": [round(float(np.percentile(d_b, 2.5)), 2), round(float(np.percentile(d_b, 97.5)), 2)],
        }

    return {
        "n_sites": int(full.shape[0]),
        "n_prots": n_p,
        "afk_on_k_common": summarize_model(0),
        "pssm_raw_log2_on_k_common": summarize_model(4),
        "pssm_percentile_on_k_common": summarize_model(8),
        "paired_differences": {
            "afk_minus_pssm_raw_self_top1": diff_block(0, 4),
            "afk_minus_pssm_pct_self_top1": diff_block(0, 8),
            "afk_minus_pssm_raw_self_top10": diff_block(1, 5),
            "afk_minus_pssm_pct_self_top10": diff_block(1, 9),
            "afk_minus_pssm_raw_ext_top1": diff_block(2, 6),
            "afk_minus_pssm_pct_ext_top1": diff_block(2, 10),
            "afk_dual_minus_pssm_pct_raw_ext_top1": diff_block(3, 10),
            "afk_dual_minus_pssm_pct_dual_ext_top1": diff_block(3, 11),
            "afk_dual_minus_pssm_raw_dual_ext_top1": diff_block(3, 7),
        },
    }


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--worker":
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
        return

    t0 = time.time()
    afk_acc2name = load_afk_meta()
    kin_order = sorted(afk_acc2name.keys())
    kin_idx = {k: i for i, k in enumerate(kin_order)}
    valid_set = set(kin_order)

    seqs, doms, gene_names = load_uniprot_seq_and_domains(valid_set)
    clean_omni = load_bidirectional_clean_omnipath(valid_set)
    pssms_by_jname = parse_johnson_sheet4()
    j_to_acc, acc_to_j, unmapped_j = map_johnson_to_afk(pssms_by_jname.keys(), afk_acc2name, gene_names)

    common_accs = sorted(acc_to_j.keys())
    common_idx = {a: i for i, a in enumerate(common_accs)}
    common_afk_indices = np.array([kin_idx[a] for a in common_accs], dtype=np.int64)
    pssm_tensor = np.stack([pssms_by_jname[acc_to_j[a]] for a in common_accs], axis=0)  # (K_common, 9, 20)

    # Parallel scan of human AFK CSV to extract all human kinase sites
    tmpdir = tempfile.mkdtemp(prefix="exp040_")
    cfg_pkl = os.path.join(tmpdir, "cfg.pkl")
    with open(cfg_pkl, "wb") as f:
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
        procs.append(subprocess.Popen([sys.executable, __file__, "--worker", str(s), str(e), cfg_pkl, pkl]))
    for p in procs:
        if p.wait() != 0:
            raise RuntimeError("Worker failed")

    kin_site_rows = []
    for pkl in pkls:
        with open(pkl, "rb") as f:
            kin_site_rows.extend(pickle.load(f))
        os.remove(pkl)
    os.remove(cfg_pkl)
    os.rmdir(tmpdir)

    # Score all AFK human kinase sites with PSSMs to build exact empirical per-kinase background percentiles
    n_ksites = len(kin_site_rows)
    n_kc = len(common_accs)
    raw_pssm_mat = np.empty((n_ksites, n_kc), dtype=np.float64)
    res_match_mask = np.zeros(n_ksites, dtype=bool)
    n_res_match = 0
    n_res_mismatch = 0
    mismatch_samples = []
    for idx_r, (sub_acc, site, pos_int, res, tier, vec) in enumerate(kin_site_rows):
        seq = seqs[sub_acc]
        if 1 <= pos_int <= len(seq) and seq[pos_int - 1] == res:
            n_res_match += 1
            res_match_mask[idx_r] = True
        else:
            n_res_mismatch += 1
            if len(mismatch_samples) < 15:
                obs_aa = seq[pos_int - 1] if 1 <= pos_int <= len(seq) else "OUT_OF_RANGE"
                mismatch_samples.append({"substrate": sub_acc, "site": site, "uniprot_len": len(seq), "uniprot_aa_at_pos": obs_aa})
        raw_pssm_mat[idx_r] = score_site_pssm(seq, pos_int, pssm_tensor)

    def build_pct_mat(mat, valid_mask=None):
        pct = np.empty_like(mat)
        ref = mat[valid_mask] if valid_mask is not None else mat
        n_ref = ref.shape[0]
        for k in range(mat.shape[1]):
            col_ref = np.sort(ref[:, k], kind="mergesort")
            col = mat[:, k]
            left = np.searchsorted(col_ref, col, side="left")
            right = np.searchsorted(col_ref, col, side="right")
            pct[:, k] = 100.0 * (0.5 * (left + right)) / n_ref
        return pct

    pct_pssm_mat = build_pct_mat(raw_pssm_mat)
    pct_pssm_mat_exact = build_pct_mat(raw_pssm_mat, valid_mask=res_match_mask)

    def is_in_cat(acc, pos_int):
        for s, e in doms.get(acc, ()):
            if s <= pos_int <= e:
                return True
        return False

    def eval_vec(vec, si, tset):
        p_self = float(vec[si])
        r_self = int(np.sum(vec > p_self)) + 1
        self_t1 = 1 if r_self == 1 else 0
        self_t10 = 1 if r_self <= 10 else 0
        raw_e1 = 1 if any(int(np.sum(vec > vec[ti])) + 1 == 1 for ti in tset) else 0
        v_ext = vec.copy()
        v_ext[si] = -1e18
        dual_e1 = 1 if any(int(np.sum(v_ext > v_ext[ti])) + 1 == 1 for ti in tset) else 0
        return self_t1, self_t10, raw_e1, dual_e1

    # Collect head-to-head Bucket B records (high+vh and all_tiers), plus mismatch counts & exact-only sensitivity
    def collect_records(hvh_only=True, exact_only=False, pct_mat=pct_pssm_mat):
        all_recs, in_recs, out_recs = [], [], []
        n_total_bb = 0
        n_mismatch_in_bb = 0
        for idx_r, (sub_acc, site, pos_int, res, tier, vec_full) in enumerate(kin_site_rows):
            if hvh_only and tier not in ("high", "very high"):
                continue
            enz_dict = clean_omni.get((sub_acc, site))
            if not enz_dict:
                continue
            ext_true = [k for k in enz_dict if k != sub_acc]
            if not ext_true:
                continue
            n_total_bb += 1
            if sub_acc not in common_idx:
                continue
            ext_common = [k for k in ext_true if k in common_idx]
            if not ext_common:
                continue
            if not res_match_mask[idx_r]:
                n_mismatch_in_bb += 1
                if exact_only:
                    continue

            si = common_idx[sub_acc]
            tset = set(common_idx[k] for k in ext_common)
            afk_v = vec_full[common_afk_indices].astype(np.float64)
            pr_v = raw_pssm_mat[idx_r]
            pp_v = pct_mat[idx_r]

            a_s1, a_s10, a_r1, a_d1 = eval_vec(afk_v, si, tset)
            r_s1, r_s10, r_r1, r_d1 = eval_vec(pr_v, si, tset)
            p_s1, p_s10, p_r1, p_d1 = eval_vec(pp_v, si, tset)

            rec = {
                "prot": sub_acc,
                "site": site,
                "afk_self_t1": a_s1, "afk_self_t10": a_s10, "afk_raw_e1": a_r1, "afk_dual_e1": a_d1,
                "pr_self_t1": r_s1, "pr_self_t10": r_s10, "pr_raw_e1": r_r1, "pr_dual_e1": r_d1,
                "pp_self_t1": p_s1, "pp_self_t10": p_s10, "pp_raw_e1": p_r1, "pp_dual_e1": p_d1,
            }
            all_recs.append(rec)
            if is_in_cat(sub_acc, pos_int):
                in_recs.append(rec)
            else:
                out_recs.append(rec)
        return n_total_bb, n_mismatch_in_bb, all_recs, in_recs, out_recs

    n_bb_hvh_tot, n_mis_hvh, hvh_all, hvh_in, hvh_out = collect_records(hvh_only=True, exact_only=False, pct_mat=pct_pssm_mat)
    n_bb_all_tot, n_mis_all, all_all, all_in, all_out = collect_records(hvh_only=False, exact_only=False, pct_mat=pct_pssm_mat)
    _, _, hvh_exact, _, _ = collect_records(hvh_only=True, exact_only=True, pct_mat=pct_pssm_mat_exact)
    _, _, all_exact, _, _ = collect_records(hvh_only=False, exact_only=True, pct_mat=pct_pssm_mat_exact)

    # Equal-budget comparison on full 372-kinase cleaned Bucket B (Raw Top-1, Dual-Track Ext Top-1, Raw Top-2)
    def eval_equal_budget(hvh_only=True):
        by_prot = defaultdict(list)
        for sub_acc, site, pos_int, res, tier, vec_full in kin_site_rows:
            if hvh_only and tier not in ("high", "very high"):
                continue
            enz_dict = clean_omni.get((sub_acc, site))
            if not enz_dict:
                continue
            ext_true = [k for k in enz_dict if k != sub_acc]
            if not ext_true:
                continue
            vec = vec_full.astype(np.float64)
            si = kin_idx[sub_acc]
            tset = [kin_idx[k] for k in ext_true]
            raw_t1 = 1 if any(int(np.sum(vec > vec[ti])) + 1 == 1 for ti in tset) else 0
            raw_t2 = 1 if any(int(np.sum(vec > vec[ti])) + 1 <= 2 for ti in tset) else 0
            v_ext = vec.copy()
            v_ext[si] = -1e18
            dual_t1 = 1 if any(int(np.sum(v_ext > v_ext[ti])) + 1 == 1 for ti in tset) else 0
            by_prot[sub_acc].append([raw_t1, dual_t1, raw_t2])
        arrs = [np.array(v, dtype=np.float64) for v in by_prot.values()]
        full = np.vstack(arrs)
        obs = np.mean(full, axis=0) * 100.0
        n_p = len(arrs)
        rng = np.random.default_rng(SEED)
        bm = np.empty((N_BOOT, 3), dtype=np.float64)
        for b in range(N_BOOT):
            bm[b] = np.mean(np.vstack([arrs[i] for i in rng.integers(0, n_p, size=n_p)]), axis=0) * 100.0
        d_raw2_minus_dual1 = bm[:, 2] - bm[:, 1]
        return {
            "n_sites": int(full.shape[0]),
            "n_prots": n_p,
            "raw_top1_ext_pct": round(float(obs[0]), 2),
            "raw_top1_ext_ci95": [round(float(np.percentile(bm[:, 0], 2.5)), 2), round(float(np.percentile(bm[:, 0], 97.5)), 2)],
            "dual_track_ext_top1_pct": round(float(obs[1]), 2),
            "dual_track_ext_top1_ci95": [round(float(np.percentile(bm[:, 1], 2.5)), 2), round(float(np.percentile(bm[:, 1], 97.5)), 2)],
            "raw_top2_ext_pct": round(float(obs[2]), 2),
            "raw_top2_ext_ci95": [round(float(np.percentile(bm[:, 2], 2.5)), 2), round(float(np.percentile(bm[:, 2], 97.5)), 2)],
            "raw_top2_minus_dual_top1_pp": round(float(obs[2] - obs[1]), 2),
            "raw_top2_minus_dual_top1_ci95": [round(float(np.percentile(d_raw2_minus_dual1, 2.5)), 2), round(float(np.percentile(d_raw2_minus_dual1, 97.5)), 2)],
        }

    eq_budget_hvh = eval_equal_budget(hvh_only=True)
    eq_budget_all = eval_equal_budget(hvh_only=False)

    # Also compute all-human-kinase-sites Self-Top-1 for AFK vs PSSM on K_common
    all_k_hvh_afk_s1, all_k_hvh_pr_s1, all_k_hvh_pp_s1 = defaultdict(list), defaultdict(list), defaultdict(list)
    for idx_r, (sub_acc, site, pos_int, res, tier, vec_full) in enumerate(kin_site_rows):
        if sub_acc not in common_idx or tier not in ("high", "very high"):
            continue
        si = common_idx[sub_acc]
        afk_v = vec_full[common_afk_indices].astype(np.float64)
        all_k_hvh_afk_s1[sub_acc].append(1 if int(np.sum(afk_v > afk_v[si])) + 1 == 1 else 0)
        pr_v = raw_pssm_mat[idx_r]
        all_k_hvh_pr_s1[sub_acc].append(1 if int(np.sum(pr_v > pr_v[si])) + 1 == 1 else 0)
        pp_v = pct_pssm_mat[idx_r]
        all_k_hvh_pp_s1[sub_acc].append(1 if int(np.sum(pp_v > pp_v[si])) + 1 == 1 else 0)

    def quick_rate(d):
        arr = np.concatenate([np.array(v, dtype=np.float64) for v in d.values()])
        return {"n_sites": int(arr.size), "n_prots": len(d), "self_top1_pct": round(100.0 * float(np.mean(arr)), 2)}

    elapsed = round(time.time() - t0, 2)
    out = {
        "experiment": "EXP-040: Cross-Model Bucket B Comparison (AFK vs Johnson et al. 2023 Kinase Library PSSMs)",
        "elapsed_sec": elapsed,
        "provenance": {
            "seed": SEED,
            "n_boot": N_BOOT,
            "johnson_total_pssms": len(pssms_by_jname),
            "k_common_overlap_with_afk_372": len(common_accs),
            "unmapped_johnson_kinases": unmapped_j,
            "background_human_kinase_sites_scored_for_percentiles": n_ksites,
            "central_residue_exact_matches": n_res_match,
            "central_residue_mismatches": n_res_mismatch,
            "central_residue_mismatches_in_bucket_b_hvh": n_mis_hvh,
            "central_residue_mismatches_in_bucket_b_all_tiers": n_mis_all,
            "central_residue_mismatch_samples": mismatch_samples,
            "inputs_sha256": {
                "johnson2023_supp_table2_xlsx": sha256_file(JOHNSON_XLSX),
                "uniprot_human_kinases_domains_and_seq_tsv": sha256_file(UNIPROT_DOM_TSV),
                "hgnc_complete_set_txt": sha256_file(HGNC_TSV),
                "omnipath_human_enzsub_tsv": sha256_file(OMNIPATH_TSV),
                "afk_metadata_csv": sha256_file(HUMAN_META),
                "afk_human_csv": sha256_file(HUMAN_CSV),
            },
        },
        "all_high_plus_vh_human_kinase_sites_on_k_common": {
            "afk_self_top1": quick_rate(all_k_hvh_afk_s1),
            "pssm_raw_log2_self_top1": quick_rate(all_k_hvh_pr_s1),
            "pssm_percentile_self_top1": quick_rate(all_k_hvh_pp_s1),
        },
        "bucket_b_high_plus_vh": {
            "total_bucket_b_sites_in_afk_372": n_bb_hvh_tot,
            "covered_bucket_b_sites_in_k_common": len(hvh_all),
            "overall": eval_paired_bucket_b(hvh_all),
            "inside_catalytic_domain": eval_paired_bucket_b(hvh_in),
            "outside_catalytic_domain": eval_paired_bucket_b(hvh_out),
            "exact_central_residue_match_only_sensitivity": eval_paired_bucket_b(hvh_exact),
        },
        "bucket_b_all_tiers": {
            "total_bucket_b_sites_in_afk_372": n_bb_all_tot,
            "covered_bucket_b_sites_in_k_common": len(all_all),
            "overall": eval_paired_bucket_b(all_all),
            "inside_catalytic_domain": eval_paired_bucket_b(all_in),
            "outside_catalytic_domain": eval_paired_bucket_b(all_out),
            "exact_central_residue_match_only_sensitivity": eval_paired_bucket_b(all_exact),
        },
        "equal_budget_cleaned_afk_372": {
            "bucket_b_high_plus_vh": eq_budget_hvh,
            "bucket_b_all_tiers": eq_budget_all,
        },
    }

    txt = json.dumps(out, indent=2, ensure_ascii=False)
    OUT_JSON.write_text(txt)
    OUT_JSON_MAIN.write_text(txt)
    print(f"DONE in {elapsed}s -> {OUT_JSON}")
    print("MISMATCHES:", n_res_mismatch, "in hvh:", n_mis_hvh, "in all_tiers:", n_mis_all)
    print("EQUAL_BUDGET_HVH:", json.dumps(eq_budget_hvh))
    print("EXACT_ONLY_HVH_AFK_VS_PSSM_DUAL:", json.dumps(out["bucket_b_high_plus_vh"]["exact_central_residue_match_only_sensitivity"]["paired_differences"]["afk_dual_minus_pssm_pct_dual_ext_top1"]))
    print("ALL_TIERS_AFK_VS_PSSM_DUAL:", json.dumps(out["bucket_b_all_tiers"]["overall"]["paired_differences"]["afk_dual_minus_pssm_pct_dual_ext_top1"]))
    print("EXACT_ONLY_ALL_TIERS:", json.dumps({
        "n_sites": out["bucket_b_all_tiers"]["exact_central_residue_match_only_sensitivity"]["n_sites"],
        "afk_self1": out["bucket_b_all_tiers"]["exact_central_residue_match_only_sensitivity"]["afk_on_k_common"]["self_top1_pct"],
        "pssm_pct_self1": out["bucket_b_all_tiers"]["exact_central_residue_match_only_sensitivity"]["pssm_percentile_on_k_common"]["self_top1_pct"],
        "afk_dual_vs_pssm_dual": out["bucket_b_all_tiers"]["exact_central_residue_match_only_sensitivity"]["paired_differences"]["afk_dual_minus_pssm_pct_dual_ext_top1"],
    }))


if __name__ == "__main__":
    main()
