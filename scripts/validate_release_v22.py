#!/usr/bin/env python3
"""
CDL-006 v2.2 bioRxiv Final Release Candidate Validator (Gates 1-8).
Generates results/release_gate_v22.json and docs/RELEASE_AUDIT_v22.md.
"""
from __future__ import annotations

import hashlib
import json
import os
import py_compile
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc

ROOT = pc.AUDIT_ROOT
RES = pc.RESULTS_ROOT
FIG = pc.FIGURES_ROOT
MAN = ROOT / "manuscript"
DOCS = ROOT / "docs"
DOCS.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def gate1_data_manifest() -> dict:
    manifest_path = ROOT / "data_manifest.json"
    assert manifest_path.exists(), "data_manifest.json missing"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    n_files = len(manifest.get("files", []))
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "preflight_check.py"), "--verify-sha"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    ok = proc.returncode == 0 and n_files == 17
    return {
        "gate": "Gate 1: Data Provenance & Manifest Integrity",
        "passed": ok,
        "n_manifest_files": n_files,
        "preflight_exit_code": proc.returncode,
        "preflight_summary": proc.stdout.strip().splitlines()[-3:] if proc.stdout.strip() else [],
    }


def gate2_v21_regression() -> dict:
    e39 = json.loads((RES / "exp039_domain_stratification_and_tie_invariance.json").read_text())
    e40 = json.loads((RES / "exp040_kinase_library_pssm_bucket_b.json").read_text())
    e41 = json.loads((RES / "exp041_site_class_specificity.json").read_text())
    e42 = json.loads((RES / "exp042_noncanonical_pdhk_literature_audit.json").read_text())

    act_co = e42["activation_segment_bckdk_pdk14_coranking"]
    non_co = e42["non_activation_segment_bckdk_pdk14_coranking"]
    disj = e42["disjoint_coranking_contrast_cluster_boot"]
    all39 = e39["part_a2_bucket_b_by_domain"]["all_tiers"]
    p204 = e41["paired_within_protein_contrasts_vs_act_segment"]["paired_act_segment_minus_unannotated_region"]
    p181 = e41["paired_within_protein_contrasts_vs_act_segment"]["paired_act_segment_minus_pk_domain_other"]
    sub41 = e41["other_domain_supplementary_breakdown"]
    e40_hvh = e40["bucket_b_high_plus_vh"]["overall"]
    e40_all = e40["bucket_b_all_tiers"]["overall"]
    e40_eb = e40["equal_budget_cleaned_afk_372"]

    checks = {
        "exp042_act_corank_96_05": act_co["bckdk_top10_with_ge1_pdk14_pct"] == 96.05 and act_co["bckdk_top10_with_ge1_pdk14_top10"] == 73 and act_co["bckdk_top10_total"] == 76,
        "exp042_nonact_corank_23_80": non_co["bckdk_top10_with_ge1_pdk14_pct"] == 23.80 and non_co["bckdk_top10_with_ge1_pdk14_top10"] == 99 and non_co["bckdk_top10_total"] == 416,
        "exp042_diff_72_25": disj["diff_act_minus_non_act_pp"] == 72.25 and disj["diff_act_minus_non_act_ci95"] == [64.43, 78.69],
        "exp042_ratio_4_04": disj["relative_ratio_act_over_non_act"] == 4.04 and disj["relative_ratio_ci95"] == [3.17, 5.07],
        "exp039_all_tiers_domain_uniform": all39["inside_catalytic_domain"]["self_top1_pct"] == 68.23 and all39["outside_catalytic_domain"]["self_top1_pct"] == 69.39,
        "exp040_zero_mismatches_bucket_b": e40["bucket_b_high_plus_vh"]["exact_central_residue_match_only_sensitivity"]["n_sites"] == e40_hvh["n_sites"] and e40["bucket_b_all_tiers"]["exact_central_residue_match_only_sensitivity"]["n_sites"] == e40_all["n_sites"],
        "exp040_equal_dual_hvh_34_62": e40_hvh["paired_differences"]["afk_dual_minus_pssm_pct_dual_ext_top1"]["diff_pp"] == 34.62,
        "exp040_equal_dual_all_25_13": e40_all["paired_differences"]["afk_dual_minus_pssm_pct_dual_ext_top1"]["diff_pp"] == 25.13,
        "exp040_raw_top2_45_86_and_36_13": e40_eb["bucket_b_high_plus_vh"]["raw_top2_ext_pct"] == 45.86 and e40_eb["bucket_b_all_tiers"]["raw_top2_ext_pct"] == 36.13,
        "exp041_paired_204_22_87": p204["n_shared_substrate_proteins"] == 204 and p204["pdhk_family_mean_diff_pp"] == 22.87 and p204["paired_cluster_boot_ci95"] == [19.77, 25.80],
        "exp041_paired_181_17_49": p181["n_shared_substrate_proteins"] == 181 and p181["pdhk_family_mean_diff_pp"] == 17.49 and p181["paired_cluster_boot_ci95"] == [14.29, 21.02],
        "exp041_other_domain_710_60": sub41["other_domain_accessory"]["n_sites"] == 710 and sub41["other_domain_atypical_catalytic"]["n_sites"] == 60,
    }
    return {
        "gate": "Gate 2: v2.1 Regression Benchmarks & EXP-041 Breakdown",
        "passed": all(checks.values()),
        "checks": checks,
    }


def gate3_exp043_official_pssm() -> dict:
    e43 = json.loads((RES / "exp043_official_pssm_baseline_audit.json").read_text())
    ver = e43["official_package_equivalence_verification"]
    k310_hvh = e43["part_b_k310_official_kl_v120"]["bucket_b_high_plus_vh"]
    k310_all = e43["part_b_k310_official_kl_v120"]["bucket_b_all_tiers"]
    st_hvh = k310_hvh["strict_tie_breaking"]
    pc_hvh = k310_hvh["paired_contrasts"]
    pc_all = k310_all["paired_contrasts"]
    checks = {
        "verified_exact": ver["verified_exact"] is True,
        "zero_log2_diff": ver["max_abs_log2_score_diff"] == 0.0,
        "zero_ochoa_pct_diff": ver["max_abs_ochoa_percentile_diff"] == 0.0,
        "k_official_310": e43["mapping_audit"]["k_official_overlap_with_afk"] == 310,
        "zero_bucket_b_mismatches": k310_hvh["n_central_mismatches_in_bucket_b"] == 0 and k310_all["n_central_mismatches_in_bucket_b"] == 0,
        "hvh_afk_self_65_09": st_hvh["afk"]["self_top1_pct"] == 65.09,
        "hvh_kl_raw_self_0_59": st_hvh["kl_raw_with_st_fav"]["self_top1_pct"] == 0.59,
        "hvh_diff_64_50": pc_hvh["afk_minus_kl_official_raw_self_top1"]["diff_pp"] == 64.50,
        "hvh_equal_dual_raw_31_66": pc_hvh["afk_dual_minus_kl_official_raw_dual_ext_top1"]["diff_pp"] == 31.66,
        "hvh_equal_dual_ochoa_36_98": pc_hvh["afk_dual_minus_kl_ochoa_pct_dual_ext_top1"]["diff_pp"] == 36.98,
        "all_diff_68_98": pc_all["afk_minus_kl_official_raw_self_top1"]["diff_pp"] == 68.98,
        "all_equal_dual_raw_21_66": pc_all["afk_dual_minus_kl_official_raw_dual_ext_top1"]["diff_pp"] == 21.66,
        "all_equal_dual_ochoa_25_48": pc_all["afk_dual_minus_kl_ochoa_pct_dual_ext_top1"]["diff_pp"] == 25.48,
    }
    return {
        "gate": "Gate 3: EXP-043 Official Kinase Library v1.2.0 Audit",
        "passed": all(checks.values()),
        "checks": checks,
    }


def gate4_script_portability_hygiene() -> dict:
    py_files = sorted((ROOT / "scripts").glob("*.py"))
    compile_errors = []
    personal_path_hits = []
    out_json_main_hits = []
    agents_md_hits = []
    for p in py_files:
        try:
            py_compile.compile(str(p), doraise=True)
        except Exception as exc:
            compile_errors.append(f"{p.name}: {exc}")
        txt = p.read_text(encoding="utf-8")
        if p.name == "validate_release_v22.py":
            continue
        if "/Users/justin" in txt:
            personal_path_hits.append(p.name)
        if "OUT_JSON_MAIN" in txt:
            out_json_main_hits.append(p.name)
        if "AGENTS.md" in txt:
            agents_md_hits.append(p.name)
    ok = not (compile_errors or personal_path_hits or out_json_main_hits or agents_md_hits)
    return {
        "gate": "Gate 4: Script Portability & Hygiene",
        "passed": ok,
        "n_scripts_checked": len(py_files),
        "compile_errors": compile_errors,
        "personal_path_hits": personal_path_hits,
        "out_json_main_hits": out_json_main_hits,
        "agents_md_hits": agents_md_hits,
    }


def gate5_manuscript_html_readme() -> dict:
    md_path = MAN / "CDL006_AFK_Audit_bioRxiv_v1.md"
    html_path = MAN / "CDL006_AFK_Audit_bioRxiv_v1.html"
    readme_path = ROOT / "README.md"
    future_path = DOCS / "FUTURE_RESEARCH.md"
    md_txt = md_path.read_text(encoding="utf-8")
    html_txt = html_path.read_text(encoding="utf-8")
    readme_txt = readme_path.read_text(encoding="utf-8")
    future_txt = future_path.read_text(encoding="utf-8")

    old_fig4 = FIG / "Figure4_PDHK_Family_and_Double_Dissociation.svg"
    new_fig4 = FIG / "Figure4_PDHK_Family_and_Regional_Patterns.svg"

    checks = {
        "md_v22": "`v2.2`" in md_txt,
        "readme_v22": "`v2.2`" in readme_txt,
        "future_research_exists": future_path.exists() and "EXP-044" in future_txt and "EXP-048" in future_txt,
        "no_personal_path_in_docs": all("/Users/justin" not in t for t in (md_txt, html_txt, readme_txt, future_txt)),
        "no_em_dash_in_docs": all(("—" not in t and "——" not in t) for t in (md_txt, html_txt, readme_txt, future_txt)),
        "html_4_inline_svgs": html_txt.count('<svg class="pub-svg"') == 4,
        "html_no_raw_latex": "$$" not in html_txt and "\\text{" not in html_txt and "\\sum_" not in html_txt,
        "new_fig4_exists": new_fig4.exists(),
        "old_fig4_removed": not old_fig4.exists(),
        "etd_43_27_synced": "43.27%" in md_txt and "43.27%" in html_txt and "43.27%" in readme_txt and "38.30%" not in md_txt,
    }
    return {
        "gate": "Gate 5: Manuscript, HTML, README & Figure Consistency",
        "passed": all(checks.values()),
        "checks": checks,
    }


def gate6_svg_geometry() -> dict:
    results = {}
    all_ok = True
    for svg_path in sorted(FIG.glob("*.svg")):
        tree = ET.parse(svg_path)
        root = tree.getroot()
        W = float(root.attrib["width"])
        H = float(root.attrib["height"])
        bars, boxes, circles, texts = [], [], [], []
        for el in root.iter():
            tag = el.tag.split("}")[-1]
            if tag == "rect":
                x = float(el.attrib.get("x", 0)); y = float(el.attrib.get("y", 0))
                w = float(el.attrib.get("width", 0)); h = float(el.attrib.get("height", 0))
                if w == W and h == H:
                    continue
                if "rx" in el.attrib:
                    boxes.append((x, y, x + w, y + h))
                elif w > 15 and h > 5:
                    bars.append((x, y, x + w, y + h))
            elif tag == "circle":
                cx = float(el.attrib.get("cx", 0)); cy = float(el.attrib.get("cy", 0))
                r = float(el.attrib.get("r", 0))
                circles.append((cx, cy, r))
            elif tag == "text":
                if "rotate(" in el.attrib.get("transform", ""):
                    continue
                x = float(el.attrib.get("x", 0)); y = float(el.attrib.get("y", 0))
                fs = float(el.attrib.get("font-size", 11))
                t = "".join(el.itertext())
                anchor = el.attrib.get("text-anchor", "start")
                tw = len(t) * fs * 0.52
                if anchor == "middle":
                    x0, x1 = x - tw / 2, x + tw / 2
                elif anchor == "end":
                    x0, x1 = x - tw, x
                else:
                    x0, x1 = x, x + tw
                texts.append((x0, y - fs * 0.85, x1, y + fs * 0.2))
        oob = sum(1 for (x0, y0, x1, y1) in texts if x0 < -5 or x1 > W + 5 or y0 < -5 or y1 > H + 5)
        box_bar = sum(1 for bx0, by0, bx1, by1 in boxes for rx0, ry0, rx1, ry1 in bars if bx0 < rx1 and bx1 > rx0 and by0 < ry1 and by1 > ry0)
        dot_txt = sum(1 for cx, cy, r in circles for tx0, ty0, tx1, ty1 in texts if tx0 - r < cx < tx1 + r and ty0 - r < cy < ty1 + r)
        ok = (oob == 0 and box_bar == 0 and dot_txt == 0)
        all_ok = all_ok and ok
        results[svg_path.name] = {"oob": oob, "box_bar_overlaps": box_bar, "dot_text_overlaps": dot_txt, "passed": ok}
    return {
        "gate": "Gate 6: SVG Geometric Collision QA",
        "passed": all_ok and len(results) == 4,
        "figures": results,
    }


def gate7_pdf_quality() -> dict:
    import pymupdf

    pdf_repo = MAN / "CDL006_AFK_Audit_bioRxiv_v2.2.pdf"
    desktop_candidate = Path(
        os.environ.get(
            "AFK_DESKTOP_PDF",
            str(ROOT.parent.parent / "CDL006_AFK_Audit_bioRxiv_v2.2_2026-12-11.pdf"),
        )
    )
    sha_repo = sha256_file(pdf_repo) if pdf_repo.exists() else None
    sha_desk = sha256_file(desktop_candidate) if desktop_candidate.exists() else None
    doc = pymupdf.open(pdf_repo)
    full_txt = "\n".join(p.get_text("text") for p in doc)
    checks = {
        "pdf_repo_exists": pdf_repo.exists(),
        "pdf_desk_exists": desktop_candidate.exists(),
        "pdf_sha_identical": sha_repo is not None and sha_repo == sha_desk,
        "no_users_justin": "/Users/justin" not in full_txt,
        "no_file_url": "file:///" not in full_txt,
        "no_em_dash": "—" not in full_txt and "——" not in full_txt,
        "has_v22": "v2.2" in full_txt,
        "has_exp043": "EXP-043" in full_txt,
        "has_64_50": "+64.50 pp" in full_txt,
        "has_31_66": "+31.66 pp" in full_txt,
        "has_36_98": "+36.98 pp" in full_txt,
        "has_43_27": "43.27%" in full_txt and "38.30%" not in full_txt,
        "has_96_05": "96.05%" in full_txt,
        "has_crick": "The Francis Crick Institute" in full_txt,
    }
    return {
        "gate": "Gate 7: Headless PDF Quality & Text-Layer Audit",
        "passed": all(checks.values()),
        "n_pages": len(doc),
        "pdf_bytes": pdf_repo.stat().st_size,
        "pdf_sha256": sha_repo,
        "checks": checks,
    }


def gate8_fresh_clone_reproducibility() -> dict:
    tmp_repo = Path("/tmp/afk_repro_test_v22")
    if tmp_repo.exists():
        shutil.rmtree(tmp_repo)
    shutil.copytree(
        ROOT,
        tmp_repo,
        ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pdf"),
    )
    env = os.environ.copy()
    env["AFK_AUDIT_ROOT"] = str(tmp_repo)
    env["AFK_DATA_ROOT"] = str(pc.DATA_ROOT)
    env["AFK_RESULTS_ROOT"] = str(tmp_repo / "results")
    env["AFK_FIGURES_ROOT"] = str(tmp_repo / "figures")

    r_pre = subprocess.run([sys.executable, str(tmp_repo / "scripts" / "preflight_check.py"), "--verify-sha"], cwd=str(tmp_repo), env=env, capture_output=True, text=True)
    r_fig = subprocess.run([sys.executable, str(tmp_repo / "scripts" / "make_publication_figures.py")], cwd=str(tmp_repo), env=env, capture_output=True, text=True)
    r_html = subprocess.run([sys.executable, str(tmp_repo / "scripts" / "build_biorxiv_html.py")], cwd=str(tmp_repo), env=env, capture_output=True, text=True)

    artifact_matches = {}
    for rel in [
        "figures/Figure1_SixSpecies_and_Autophospho.svg",
        "figures/Figure2_Normalization_Pareto_and_Controls.svg",
        "figures/Figure3_Domain_Stratification_and_CrossModel_PSSM.svg",
        "figures/Figure4_PDHK_Family_and_Regional_Patterns.svg",
        "manuscript/CDL006_AFK_Audit_bioRxiv_v1.html",
    ]:
        h_main = sha256_file(ROOT / rel)
        h_tmp = sha256_file(tmp_repo / rel)
        artifact_matches[rel] = {"sha256": h_main, "byte_identical": h_main == h_tmp}

    ok = (
        r_pre.returncode == 0
        and r_fig.returncode == 0
        and r_html.returncode == 0
        and all(v["byte_identical"] for v in artifact_matches.values())
    )
    shutil.rmtree(tmp_repo, ignore_errors=True)
    return {
        "gate": "Gate 8: Fresh-Clone Renamed-Directory Byte-for-Byte Reproducibility",
        "passed": ok,
        "exit_codes": {"preflight": r_pre.returncode, "figures": r_fig.returncode, "html": r_html.returncode},
        "artifact_matches": artifact_matches,
    }


def write_audit_markdown(report: dict) -> Path:
    lines = [
        "# CDL-006 v2.2 Release Gate Audit Report",
        "",
        f"- **Generated (UTC):** `{report['timestamp_utc']}`",
        f"- **Overall Verdict:** `{report['verdict']}`",
        f"- **Gates Passed:** `{report['gates_passed']} / {report['gates_total']}`",
        "",
        "## Gate Summary",
        "",
        "| Gate | Status |",
        "| :--- | :--- |",
    ]
    for g in report["gates"]:
        status = "PASS" if g["passed"] else "FAIL"
        lines.append(f"| {g['gate']} | **{status}** |")
    lines.extend([
        "",
        "## Byte-for-Byte Artifact SHA-256 Verification (Gate 8)",
        "",
        "| Artifact | SHA-256 | Byte-Identical |",
        "| :--- | :--- | :--- |",
    ])
    g8 = report["gates"][7]
    for rel, info in g8["artifact_matches"].items():
        lines.append(f"| `{rel}` | `{info['sha256']}` | `{info['byte_identical']}` |")
    g7 = report["gates"][6]
    lines.extend([
        "",
        "## Headless PDF Verification (Gate 7)",
        "",
        f"- **PDF Path:** `manuscript/CDL006_AFK_Audit_bioRxiv_v2.2.pdf`",
        f"- **Pages:** `{g7['n_pages']}` (`{g7['pdf_bytes']:,}` bytes)",
        f"- **SHA-256:** `{g7['pdf_sha256']}`",
    ])
    out_md = DOCS / "RELEASE_AUDIT_v22.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_md


def main() -> int:
    gates = [
        gate1_data_manifest(),
        gate2_v21_regression(),
        gate3_exp043_official_pssm(),
        gate4_script_portability_hygiene(),
        gate5_manuscript_html_readme(),
        gate6_svg_geometry(),
        gate7_pdf_quality(),
        gate8_fresh_clone_reproducibility(),
    ]
    passed = sum(1 for g in gates if g["passed"])
    total = len(gates)
    verdict = "PASS - Ready for bioRxiv submission" if passed == total else "HOLD - Unresolved release blockers"
    report = {
        "version": "CDL-006 v2.2",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "verdict": verdict,
        "gates_passed": passed,
        "gates_total": total,
        "gates": gates,
    }
    out_json = RES / "release_gate_v22.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    out_md = write_audit_markdown(report)
    print(f"RELEASE_GATE_VERDICT: {verdict} ({passed}/{total})")
    for g in gates:
        print(f"  [{'PASS' if g['passed'] else 'FAIL'}] {g['gate']}")
    print(f"WROTE: {out_json}")
    print(f"WROTE: {out_md}")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
