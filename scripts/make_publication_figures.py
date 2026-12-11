#!/usr/bin/env python3
"""
Zero-dependency publication-grade SVG figure generator for CDL-006 v2.2:
'Kinase self-assignment and context-dependent PDHK-family ranking in AlphaFold Kinome'
Reads strictly from locked JSON files in AFK_RESULTS_ROOT (default: results/).
"""
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc

RES = pc.RESULTS_ROOT
FIG = pc.FIGURES_ROOT
FIG.mkdir(parents=True, exist_ok=True)

exp028 = json.loads((RES / "exp028_to_030_reconciliation_size_and_nulls.json").read_text())
exp033 = json.loads((RES / "exp033_six_species_complete.json").read_text())
exp034 = json.loads((RES / "exp034_v1_release_gate_qa.json").read_text())
exp035 = json.loads((RES / "exp035_round4_blockers_and_cis.json").read_text())
exp036 = json.loads((RES / "exp036_pdk_alias_audit.json").read_text())
exp037 = json.loads((RES / "exp037_pdhk_family_agc_motif_control.json").read_text())
exp039 = json.loads((RES / "exp039_domain_stratification_and_tie_invariance.json").read_text())
exp040 = json.loads((RES / "exp040_kinase_library_pssm_bucket_b.json").read_text())
exp041 = json.loads((RES / "exp041_site_class_specificity.json").read_text())
exp042 = json.loads((RES / "exp042_noncanonical_pdhk_literature_audit.json").read_text())
exp043 = json.loads((RES / "exp043_official_pssm_baseline_audit.json").read_text())


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def build_figure1():
    W, H = 1440, 580
    six = exp033["six_species_executive_table"]
    sp_labels = [
        ("H. sapiens", "372, train"),
        ("M. musculus", "338, train"),
        ("C. elegans", "191, 0-shot"),
        ("D. melano.", "166, 0-shot"),
        ("S. cerevis.", "127, 0-shot"),
        ("S. pombe", "109, 0-shot"),
    ]
    colors = ["#2B5B84", "#4A7FA7", "#7AA6A1", "#5E918B", "#D97736", "#B84A27"]

    # Panel A coords: x in [72, 762], y in [80, 470] (y=0% at 470, y=105% at 80 for top label headroom)
    ax1_x0, ax1_x1, ax1_y0, ax1_y1 = 72, 762, 80, 470

    def y1(pct):
        return ax1_y1 - (pct / 105.0) * (ax1_y1 - ax1_y0)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text { font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; fill: #111827; }</style>',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
        f'<text x="{ax1_x0}" y="42" font-size="16" font-weight="700">A. Six-Eukaryote Self-Assignment vs. Kinome Size Control (High/VH)</text>',
        f'<line x1="{ax1_x0}" y1="{ax1_y0}" x2="{ax1_x0}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax1_x0}" y1="{ax1_y1}" x2="{ax1_x1}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="22" y="{(ax1_y0+ax1_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 22 {(ax1_y0+ax1_y1)/2})">Kinase Self-Top-1 Rate (%)</text>',
    ]
    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y1(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax1_x0}" y1="{yy:.1f}" x2="{ax1_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax1_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    step = (ax1_x1 - ax1_x0) / len(six)
    bw = 64
    poly_pts = []
    bar_label_specs = []
    for i, (row, (sp, sub), col) in enumerate(zip(six, sp_labels, colors)):
        cx = ax1_x0 + step * (i + 0.5)
        val = row["hvh_self_pct"]
        expv = row["hvh_human_size_expected_pct"]
        n3 = row["hvh_null3_ratio"]
        top_y = y1(val)
        dot_y = y1(expv)
        parts.append(f'<rect x="{cx-bw/2:.1f}" y="{top_y:.1f}" width="{bw}" height="{ax1_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<text x="{cx:.1f}" y="{ax1_y1+20}" font-size="11.5" font-weight="700" font-style="italic" text-anchor="middle">{esc(sp)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax1_y1+35}" font-size="10.5" fill="#4B5563" text-anchor="middle">({esc(sub)})</text>')
        poly_pts.append((cx, dot_y))

        # Collision-free vertical placement for bar value + (Null 3) label relative to dot_y:
        # Place labels cleanly above BOTH the bar top and the dashed curve dot whenever the dot
        # lies near or above the bar top (fixes D. melano. and H. sapiens dot-label proximity).
        if dot_y <= top_y + 6 and (top_y - dot_y) < 38:
            lbl_bot_y = min(top_y, dot_y) - 12.0
        elif dot_y < top_y and (top_y - dot_y) >= 38:
            # C. elegans: dot sits well above bar top; keep labels right above bar top with >=14px gap below dot
            lbl_bot_y = top_y - 8.0
        else:
            lbl_bot_y = top_y - 8.0
        bar_label_specs.append((cx, lbl_bot_y, val, n3))

    pts_str = " ".join(f"{px:.1f},{py:.1f}" for px, py in poly_pts)
    parts.append(f'<polyline points="{pts_str}" fill="none" stroke="#111827" stroke-width="2.2" stroke-dasharray="6,4"/>')
    for px, py in poly_pts:
        parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.5" fill="#111827" stroke="#FFFFFF" stroke-width="1.2"/>')

    # Render bar labels after curve so text is crisp and unobstructed
    for cx, lbl_bot_y, val, n3 in bar_label_specs:
        parts.append(f'<text x="{cx:.1f}" y="{lbl_bot_y-14:.1f}" font-size="11.5" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{cx:.1f}" y="{lbl_bot_y:.1f}" font-size="10" fill="#374151" text-anchor="middle">({n3:.2f}x Null 3)</text>')

    parts.append('<rect x="84" y="86" width="302" height="38" rx="6" fill="#FFFFFF" fill-opacity="0.94" stroke="#CBD5E1"/>')
    parts.append('<line x1="97" y1="105" x2="131" y2="105" stroke="#111827" stroke-width="2.2" stroke-dasharray="6,4"/>')
    parts.append('<circle cx="114" cy="105" r="4" fill="#111827"/>')
    parts.append('<text x="141" y="109" font-size="11" font-weight="600">Human size-matched curve (analytic)</text>')

    # Panel B: Four-Class Evidence Taxonomy on Cleaned OmniPath (EXP-035 strict ECO:0000269)
    # Use y in [80, 470] scaled to 0..115% (ticks 0..100%) so the AUROC summary box sits cleanly
    # in open whitespace above B-only (67.9%) and Unlabeled (58.4%) with zero overlap on A∩B (80.4%).
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 858, 1408, 80, 470

    def y2(pct):
        return ax2_y1 - (pct / 115.0) * (ax2_y1 - ax2_y0)

    strict_eco = exp035["b1_and_item6_autophospho_reconciliation"]["cleaned_omnipath_strict_eco269_205"]
    cls = strict_eco["all_tiers"]
    c_items = [
        ("A-only", "ECO:269 Auto", f"n={cls['A_only']['n_sites']}", cls["A_only"]["self_top1_pct"], "#1D4ED8"),
        ("A∩B", "Dual Evid.", f"n={cls['AB_both']['n_sites']}", cls["AB_both"]["self_top1_pct"], "#6D28D9"),
        ("B-only", "External", f"n={cls['B_only']['n_sites']}", cls["B_only"]["self_top1_pct"], "#DC2626"),
        ("Unlabeled", "Other Kinase", f"n={cls['Unlabeled']['n_sites']:,}", cls["Unlabeled"]["self_top1_pct"], "#9CA3AF"),
    ]
    parts.append(f'<text x="{ax2_x0}" y="42" font-size="15.5" font-weight="700">B. UniProt ECO:0000269 vs. OmniPath (EXP-035)</text>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<text x="808" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 808 {(ax2_y0+ax2_y1)/2})">Self-Top-1 Rate, All Tiers (%)</text>')

    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y2(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    step2 = (ax2_x1 - ax2_x0) / 4.0
    bw2 = 64
    for i, (t1, t2, t3, val, col) in enumerate(c_items):
        cx = ax2_x0 + step2 * (i + 0.5)
        top_y = y2(val)
        parts.append(f'<rect x="{cx-bw2/2:.1f}" y="{top_y:.1f}" width="{bw2}" height="{ax2_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<text x="{cx:.1f}" y="{top_y-8:.1f}" font-size="12" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+20}" font-size="11.5" font-weight="700" text-anchor="middle">{esc(t1)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+35}" font-size="10.5" fill="#4B5563" text-anchor="middle">{esc(t2)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+49}" font-size="10" fill="#6B7280" text-anchor="middle">({esc(t3)})</text>')

    # AUROC box positioned strictly right of A∩B (right edge=1096.25) and well above B-only label (y=231.7)
    au_all = strict_eco["clustered_auroc_all_tiers_A_vs_B"]["margin_D"]
    au_ps = strict_eco["clustered_auroc_hvh_self_top1_A_vs_B"]["p_self"]
    au_d = strict_eco["clustered_auroc_hvh_self_top1_A_vs_B"]["margin_D"]
    parts.append('<rect x="1114" y="84" width="290" height="94" rx="7" fill="#F8FAFC" stroke="#64748B" stroke-width="1.1"/>')
    parts.append('<text x="1124" y="103" font-size="10.5" font-weight="700">A-only vs. B-only AUROC (95% CI)</text>')
    parts.append(f'<text x="1124" y="122" font-size="10">All tiers D(s): <tspan font-weight="700">{au_all["auroc"]:.3f}</tspan> [{au_all["cluster_boot_ci95"][0]:.3f}, {au_all["cluster_boot_ci95"][1]:.3f}]</text>')
    parts.append(f'<text x="1124" y="140" font-size="10">High/VH Self-1 p_self: <tspan font-weight="700">{au_ps["auroc"]:.3f}</tspan> [{au_ps["cluster_boot_ci95"][0]:.3f}, {au_ps["cluster_boot_ci95"][1]:.3f}]</text>')
    parts.append(f'<text x="1124" y="158" font-size="10" fill="#B91C1C">High/VH Self-1 D(s): <tspan font-weight="700">{au_d["auroc"]:.3f}</tspan> [{au_d["cluster_boot_ci95"][0]:.3f}, {au_d["cluster_boot_ci95"][1]:.3f}]</text>')

    parts.append("</svg>")
    out = FIG / "Figure1_SixSpecies_and_Autophospho.svg"
    out.write_text("\n".join(parts))
    return out


def build_figure2():
    W, H = 1400, 560
    pareto = exp028["exp030_concentration_recovery_pareto"]
    clean_curve = {row["lambda"]: row for row in exp035["item8_logit_lambda_curve_cis"]}
    clean_methods = exp036["bidirectional_cleaned_omnipath_metrics"]["methods"]
    etd_c = exp034["exp034c_etd_removal_matched_control"]
    etd_35 = exp035["item8_and_item10_etd_matched_cis"]

    # Panel A: Gini [0.28, 0.92] -> x [80, 740]; Recall [32, 84] -> y [455, 75]
    ax1_x0, ax1_x1, ax1_y0, ax1_y1 = 80, 740, 75, 455

    def gx(g):
        return ax1_x0 + ((g - 0.28) / (0.92 - 0.28)) * (ax1_x1 - ax1_x0)

    def ry(r):
        return ax1_y1 - ((r - 32.0) / (84.0 - 32.0)) * (ax1_y1 - ax1_y0)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text { font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; fill: #111827; }</style>',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
        f'<text x="{ax1_x0}" y="42" font-size="15.5" font-weight="700">A. Concentration-Recovery Trade-Off (6,131 Cleaned OmniPath Sites)</text>',
        f'<line x1="{ax1_x0}" y1="{ax1_y0}" x2="{ax1_x0}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax1_x0}" y1="{ax1_y1}" x2="{ax1_x1}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="{(ax1_x0+ax1_x1)/2}" y="505" font-size="12.5" font-weight="700" text-anchor="middle">Proteome High/VH Concentration (Gini; lower = more balanced)</text>',
        f'<text x="26" y="{(ax1_y0+ax1_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 26 {(ax1_y0+ax1_y1)/2})">Reference Top-10 Recall (%)</text>',
    ]
    for gt in [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]:
        xx = gx(gt)
        parts.append(f'<line x1="{xx:.1f}" y1="{ax1_y0}" x2="{xx:.1f}" y2="{ax1_y1}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{xx:.1f}" y="{ax1_y1+20}" font-size="11" text-anchor="middle">{gt:.1f}</text>')
    for rt in [35, 45, 55, 65, 75, 80]:
        yy = ry(rt)
        parts.append(f'<line x1="{ax1_x0}" y1="{yy:.1f}" x2="{ax1_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax1_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{rt}%</text>')

    lam_pairs = [
        (0.0, "logit_lam_0.00"),
        (0.25, "logit_lam_0.25"),
        (0.5, "logit_lam_0.50"),
        (0.75, "logit_lam_0.75"),
        (1.0, "logit_lam_1.00"),
    ]
    mi_pts = [(gx(pareto[k]["hvh_gini"]), ry(clean_curve[lam]["site_top10_pct"])) for lam, k in lam_pairs]
    ma_pts = [(gx(pareto[k]["hvh_gini"]), ry(clean_curve[lam]["macro_top10_pct"])) for lam, k in lam_pairs]
    parts.append(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in mi_pts)}" fill="none" stroke="#1D4ED8" stroke-width="2.5"/>')
    parts.append(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in ma_pts)}" fill="none" stroke="#059669" stroke-width="2.5"/>')
    for x, y in mi_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="#1D4ED8" stroke="#FFFFFF" stroke-width="1.2"/>')
    for x, y in ma_pts:
        parts.append(f'<rect x="{x-4.5:.1f}" y="{y-4.5:.1f}" width="9" height="9" fill="#059669" stroke="#FFFFFF" stroke-width="1.2"/>')

    p0 = mi_pts[0]; p25 = mi_pts[1]; p50 = mi_pts[2]; p100 = mi_pts[4]
    parts.append(f'<text x="{p0[0]-5:.1f}" y="{p0[1]-12:.1f}" font-size="11" font-weight="700" fill="#1E3A8A" text-anchor="middle">Raw (λ=0)</text>')
    parts.append(f'<text x="{p25[0]:.1f}" y="{p25[1]-12:.1f}" font-size="10.5" font-weight="700" fill="#1E3A8A" text-anchor="middle">λ=0.25</text>')
    parts.append(f'<text x="{p50[0]-12:.1f}" y="{p50[1]-12:.1f}" font-size="10.5" font-weight="700" fill="#1E3A8A" text-anchor="middle">λ=0.50</text>')
    parts.append(f'<text x="{p100[0]-10:.1f}" y="{p100[1]+18:.1f}" font-size="10" fill="#1E3A8A" text-anchor="middle">λ=1.00</text>')

    m50 = ma_pts[2]
    parts.append(f'<text x="{m50[0]-18:.1f}" y="{m50[1]-18:.1f}" font-size="10.8" font-weight="700" fill="#065F46" text-anchor="middle">Macro +1.09 pp (λ=0.50, CI spans 0)</text>')

    for k, name, dy_lbl in [("z_score", "Z-score", -12), ("lift", "Lift", -12), ("percentile", "Percentile", -12)]:
        xx = gx(pareto[k]["hvh_gini"])
        ymi = ry(clean_methods[k]["site_top10_pct"])
        yma = ry(clean_methods[k]["macro_top10_pct"])
        parts.append(f'<polygon points="{xx:.1f},{ymi-6:.1f} {xx-6:.1f},{ymi+5:.1f} {xx+6:.1f},{ymi+5:.1f}" fill="#DC2626" stroke="#111827" stroke-width="0.8"/>')
        parts.append(f'<polygon points="{xx:.1f},{yma-5:.1f} {xx-5:.1f},{yma+5:.1f} {xx+5:.1f},{yma+5:.1f}" fill="#F59E0B" stroke="#111827" stroke-width="0.8"/>')
        parts.append(f'<text x="{xx:.1f}" y="{ymi+dy_lbl:.1f}" font-size="10.5" font-weight="700" fill="#991B1B" text-anchor="middle">{name} ({clean_methods[k]["site_top10_pct"]:.1f}%)</text>')

    parts.append('<rect x="92" y="88" width="235" height="86" rx="6" fill="#FFFFFF" fill-opacity="0.93" stroke="#CBD5E1"/>')
    parts.append('<line x1="104" y1="106" x2="128" y2="106" stroke="#1D4ED8" stroke-width="2.5"/><text x="136" y="110" font-size="10.5">Logit λ grid: Site Top-10</text>')
    parts.append('<line x1="104" y1="126" x2="128" y2="126" stroke="#059669" stroke-width="2.5"/><text x="136" y="130" font-size="10.5">Logit λ grid: Macro Top-10</text>')
    parts.append('<polygon points="116,141 110,151 122,151" fill="#DC2626"/><text x="136" y="150" font-size="10.5">Global Norm (Z/Lift/Pct): Site</text>')
    parts.append('<polygon points="116,159 111,168 121,168" fill="#F59E0B"/><text x="136" y="167" font-size="10.5">Global Norm (Z/Lift/Pct): Macro</text>')

    # Panel B: Both ETD-Matched Controls (41.53%, 41.94%) + Unmatched Control (38.30%)
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 850, 1365, 75, 455

    def y2(pct):
        return ax2_y1 - (pct / 72.0) * (ax2_y1 - ax2_y0)

    m_nk = etd_35["kinase_self_vs_matched_nonkinase"]
    m_ke = etd_35["kinase_self_vs_matched_kinase_ext_item10"]
    e_items = [
        ("Kinase", "Self-Top-1", f"n={m_nk['n_matched_case_sites']:,}", m_nk["case_drop_pct"], "#B91C1C"),
        ("ETD-Matched", "Non-Kinase", f"n={m_nk['n_ctrl_sites']:,}", m_nk["matched_ctrl_expected_drop_pct"], "#4B5563"),
        ("ETD-Matched", "Kin. Ext-Top-1", f"n={m_ke['n_ctrl_sites']:,}", m_ke["matched_ctrl_expected_drop_pct"], "#2563EB"),
        ("Unmatched", "All Non-Kinase", f"n={etd_c['non_kinase_all_hvh']['n']:,}", etd_c["non_kinase_all_hvh"]["drop_below_225_pct"], "#9CA3AF"),
    ]
    parts.append(f'<text x="{ax2_x0}" y="42" font-size="15.5" font-weight="700">B. Top-1 Removal ETD Controls (Human, ETD ≥ 2.25)</text>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<text x="802" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 802 {(ax2_y0+ax2_y1)/2})">Sites Crossing Below ETD = 2.25 (%)</text>')

    for tick in [0, 10, 20, 30, 40, 50, 60, 70]:
        yy = y2(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    step2 = (ax2_x1 - ax2_x0) / 4.0
    bw2 = 64
    for i, (t1, t2, t3, val, col) in enumerate(e_items):
        cx = ax2_x0 + step2 * (i + 0.5)
        top_y = y2(val)
        parts.append(f'<rect x="{cx-bw2/2:.1f}" y="{top_y:.1f}" width="{bw2}" height="{ax2_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<text x="{cx:.1f}" y="{top_y-8:.1f}" font-size="12" font-weight="700" text-anchor="middle">{val:.2f}%</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+20}" font-size="11" font-weight="700" text-anchor="middle">{esc(t1)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+35}" font-size="10.2" fill="#4B5563" text-anchor="middle">{esc(t2)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+49}" font-size="9.8" fill="#6B7280" text-anchor="middle">({esc(t3)})</text>')

    parts.append('<rect x="1032" y="86" width="322" height="58" rx="7" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.1"/>')
    parts.append(f'<text x="1044" y="107" font-size="10.8" font-weight="700" fill="#991B1B">vs. Matched Non-Kinase: +{m_nk["excess_drop_pp"]:.2f} pp [{m_nk["excess_drop_two_sample_cluster_ci95"][0]:.2f}, {m_nk["excess_drop_two_sample_cluster_ci95"][1]:.2f}]</text>')
    parts.append(f'<text x="1044" y="128" font-size="10.8" font-weight="700" fill="#1E3A8A">vs. Matched Kin. Ext-1: +{m_ke["excess_drop_pp"]:.2f} pp [{m_ke["excess_drop_two_sample_cluster_ci95"][0]:.2f}, {m_ke["excess_drop_two_sample_cluster_ci95"][1]:.2f}]</text>')

    parts.append("</svg>")
    out = FIG / "Figure2_Normalization_Pareto_and_Controls.svg"
    out.write_text("\n".join(parts))
    return out


def build_figure3():
    W, H = 1400, 580
    bb_in = exp039["part_a2_bucket_b_by_domain"]["high_plus_vh"]["inside_catalytic_domain"]
    bb_out = exp039["part_a2_bucket_b_by_domain"]["high_plus_vh"]["outside_catalytic_domain"]
    k310_hvh = exp043["part_b_k310_official_kl_v120"]["bucket_b_high_plus_vh"]
    st310 = k310_hvh["strict_tie_breaking"]
    pc310 = k310_hvh["paired_contrasts"]

    def draw_errbar(parts, cx, lo_y, hi_y, cap=5.0):
        parts.append(f'<line x1="{cx:.1f}" y1="{lo_y:.1f}" x2="{cx:.1f}" y2="{hi_y:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<line x1="{cx-cap:.1f}" y1="{lo_y:.1f}" x2="{cx+cap:.1f}" y2="{lo_y:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<line x1="{cx-cap:.1f}" y1="{hi_y:.1f}" x2="{cx+cap:.1f}" y2="{hi_y:.1f}" stroke="#111827" stroke-width="1.6"/>')

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text { font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; fill: #111827; }</style>',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
    ]

    ax1_x0, ax1_x1, ax1_y0, ax1_y1 = 75, 655, 82, 462

    def y1(pct):
        return ax1_y1 - (pct / 100.0) * (ax1_y1 - ax1_y0)

    parts.extend([
        f'<text x="{ax1_x0}" y="40" font-size="15.5" font-weight="700">A. Catalytic-Domain Stratification on Bucket B (High/VH, n=362)</text>',
        f'<text x="{ax1_x0}" y="60" font-size="11" fill="#4B5563">Protein-clustered 95% CIs (B=2,000); Inside: n=113 (80 prots) vs. Outside: n=249 (109 prots)</text>',
        f'<line x1="{ax1_x0}" y1="{ax1_y0}" x2="{ax1_x0}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax1_x0}" y1="{ax1_y1}" x2="{ax1_x1}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="24" y="{(ax1_y0+ax1_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 24 {(ax1_y0+ax1_y1)/2})">Top-1 Rate (%)</text>',
    ])
    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y1(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax1_x0}" y1="{yy:.1f}" x2="{ax1_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax1_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    groups_a = [
        ("Inside Catalytic Domain", f"n={bb_in['n_sites']} ({bb_in['n_prots']} prots)", bb_in),
        ("Outside Catalytic Domain", f"n={bb_out['n_sites']} ({bb_out['n_prots']} prots)", bb_out),
    ]
    metrics_a = [
        ("self_top1_pct", "self_top1_ci95", "Self-Top-1", "#B91C1C"),
        ("raw_ext_top1_pct", "raw_ext_top1_ci95", "Raw Ext Top-1", "#64748B"),
        ("dual_ext_top1_pct", "dual_ext_top1_ci95", "Dual-Track Ext", "#1D4ED8"),
    ]
    g_step_a = (ax1_x1 - ax1_x0) / 2.0
    bw_a = 56
    gap_a = 12
    for gi, (gtitle, gsub, gd) in enumerate(groups_a):
        gcx = ax1_x0 + g_step_a * (gi + 0.5)
        start_x = gcx - (3 * bw_a + 2 * gap_a) / 2.0
        for mi, (vk, ck, mname, col) in enumerate(metrics_a):
            bx = start_x + mi * (bw_a + gap_a)
            cx = bx + bw_a / 2.0
            val = gd[vk]
            ci_lo, ci_hi = gd[ck]
            top_y = y1(val)
            parts.append(f'<rect x="{bx:.1f}" y="{top_y:.1f}" width="{bw_a}" height="{ax1_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
            draw_errbar(parts, cx, y1(ci_hi), y1(ci_lo))
            parts.append(f'<text x="{cx:.1f}" y="{y1(ci_hi)-8:.1f}" font-size="11" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{gcx:.1f}" y="{ax1_y1+22}" font-size="12" font-weight="700" text-anchor="middle">{esc(gtitle)}</text>')
        parts.append(f'<text x="{gcx:.1f}" y="{ax1_y1+38}" font-size="10.5" fill="#4B5563" text-anchor="middle">{esc(gsub)}</text>')

    parts.append('<rect x="88" y="92" width="166" height="72" rx="6" fill="#FFFFFF" fill-opacity="0.94" stroke="#CBD5E1"/>')
    for mi, (_, _, mname, col) in enumerate(metrics_a):
        ly = 110 + mi * 20
        parts.append(f'<rect x="98" y="{ly-9}" width="12" height="12" fill="{col}" stroke="#1F2937" stroke-width="0.7"/>')
        parts.append(f'<text x="116" y="{ly+1}" font-size="10.5" font-weight="600">{esc(mname)}</text>')
    parts.append('<rect x="372" y="92" width="272" height="48" rx="6" fill="#EFF6FF" stroke="#1D4ED8" stroke-width="1.1"/>')
    parts.append(f'<text x="384" y="112" font-size="10.8" font-weight="700" fill="#1E3A8A">Dual-Track Gain: Inside +{bb_in["dual_minus_raw_pp"]:.2f} pp</text>')
    parts.append(f'<text x="384" y="130" font-size="10.8" font-weight="700" fill="#1E3A8A">Outside +{bb_out["dual_minus_raw_pp"]:.2f} pp (stronger masking)</text>')

    # Panel B: Official Kinase Library v1.2.0 (K_official=310, EXP-043) with equal-post-processing Dual-Track contrast
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 760, 1365, 82, 462
    parts.extend([
        f'<text x="{ax2_x0}" y="40" font-size="15.5" font-weight="700">B. AFK vs. Official Kinase Library v1.2.0 (K=310, n=338)</text>',
        f'<text x="{ax2_x0}" y="60" font-size="11" fill="#4B5563">Basu et al. (2026) exact KL v1.2.0 overlap (+S/T fav, Ochoa 82,735-site %ile; EXP-043)</text>',
        f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="712" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 712 {(ax2_y0+ax2_y1)/2})">Top-1 Rate (%)</text>',
    ])
    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y1(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    models_b = [
        ("AFK", "(Structure)", st310["afk"]),
        ("KL v1.2.0 Raw", "(+S/T fav, Basu)", st310["kl_raw_with_st_fav"]),
        ("KL v1.2.0 %ile", "(Ochoa 82,735)", st310["kl_ochoa_pct_82735_with_st_fav"]),
    ]
    g_step_b = (ax2_x1 - ax2_x0) / 3.0
    bw_b = 46
    gap_b = 8
    for gi, (mtitle, msub, md) in enumerate(models_b):
        gcx = ax2_x0 + g_step_b * (gi + 0.5)
        start_x = gcx - (3 * bw_b + 2 * gap_b) / 2.0
        for mi, (vk, ck, mname, col) in enumerate(metrics_a):
            bx = start_x + mi * (bw_b + gap_b)
            cx = bx + bw_b / 2.0
            val = md[vk]
            ci_lo, ci_hi = md[ck]
            top_y = y1(val)
            parts.append(f'<rect x="{bx:.1f}" y="{top_y:.1f}" width="{bw_b}" height="{ax2_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
            draw_errbar(parts, cx, y1(ci_hi), y1(ci_lo), cap=4.0)
            parts.append(f'<text x="{cx:.1f}" y="{y1(ci_hi)-8:.1f}" font-size="10.5" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{gcx:.1f}" y="{ax2_y1+22}" font-size="12" font-weight="700" text-anchor="middle">{esc(mtitle)}</text>')
        parts.append(f'<text x="{gcx:.1f}" y="{ax2_y1+38}" font-size="10.5" fill="#4B5563" text-anchor="middle">{esc(msub)}</text>')

    parts.append('<rect x="978" y="92" width="376" height="84" rx="6" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.1"/>')
    parts.append(f'<text x="990" y="112" font-size="10.8" font-weight="700" fill="#991B1B">AFK vs. KL v1.2.0 Raw Self-Top-1: +{pc310["afk_minus_kl_official_raw_self_top1"]["diff_pp"]:.2f} pp</text>')
    parts.append(f'<text x="990" y="130" font-size="10.2" fill="#7F1D1D">95% CI [{pc310["afk_minus_kl_official_raw_self_top1"]["ci95"][0]:+.2f}, {pc310["afk_minus_kl_official_raw_self_top1"]["ci95"][1]:+.2f}] (110x higher in AFK)</text>')
    parts.append(f'<text x="990" y="149" font-size="10.5" font-weight="700" fill="#1E3A8A">Equal Dual-Track vs. KL Raw: +{pc310["afk_dual_minus_kl_official_raw_dual_ext_top1"]["diff_pp"]:.2f} pp [{pc310["afk_dual_minus_kl_official_raw_dual_ext_top1"]["ci95"][0]:+.2f}, {pc310["afk_dual_minus_kl_official_raw_dual_ext_top1"]["ci95"][1]:+.2f}]</text>')
    parts.append(f'<text x="990" y="166" font-size="10.3" font-weight="700" fill="#1E3A8A">Equal Dual-Track vs. Ochoa %ile: +{pc310["afk_dual_minus_kl_ochoa_pct_dual_ext_top1"]["diff_pp"]:.2f} pp</text>')

    parts.append("</svg>")
    out = FIG / "Figure3_Domain_Stratification_and_CrossModel_PSSM.svg"
    out.write_text("\n".join(parts))
    return out


def build_figure4():
    W, H = 1380, 580
    cls41 = exp041["classes"]
    bb_in = exp039["part_a2_bucket_b_by_domain"]["high_plus_vh"]["inside_catalytic_domain"]
    bb_out = exp039["part_a2_bucket_b_by_domain"]["high_plus_vh"]["outside_catalytic_domain"]
    act_co = exp042["activation_segment_bckdk_pdk14_coranking"]
    non_act_co = exp042["non_activation_segment_bckdk_pdk14_coranking"]

    akt1_t308 = next(
        r for r in exp037["agc_site_ranks"]
        if r["substrate"] == "P31749" and r["site"] == "T308"
    )

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text { font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; fill: #111827; }</style>',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
    ]

    # ===== Panel A: PDHK-Family Mean Top-10 Rate by Structural Class (EXP-041 & EXP-042) =====
    ax1_x0, ax1_x1, ax1_y0, ax1_y1 = 245, 745, 88, 472

    def x1(pct):
        return ax1_x0 + (pct / 32.0) * (ax1_x1 - ax1_x0)

    parts.extend([
        '<text x="42" y="40" font-size="15.5" font-weight="700">A. PDHK-Family Enrichment by Structural Region (EXP-041 &amp; EXP-042)</text>',
        '<text x="42" y="60" font-size="11" fill="#4B5563">Mean Top-10 rate across PDK1-4 &amp; BCKDK on all 211,888 human sites (protein-clustered 95% CIs)</text>',
        f'<line x1="{ax1_x0}" y1="{ax1_y0}" x2="{ax1_x0}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax1_x0}" y1="{ax1_y1}" x2="{ax1_x1}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="{(ax1_x0+ax1_x1)/2}" y="515" font-size="12.5" font-weight="700" text-anchor="middle">PDHK-Family Mean Top-10 Rate (%)</text>',
    ])
    for tick in [0, 5, 10, 15, 20, 25, 30]:
        xx = x1(tick)
        if tick > 0:
            parts.append(f'<line x1="{xx:.1f}" y1="{ax1_y0}" x2="{xx:.1f}" y2="{ax1_y1}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{xx:.1f}" y="{ax1_y1+20}" font-size="11" text-anchor="middle">{tick}%</text>')

    rows_4a = [
        ("Activation segment", f"n={cls41['act_segment']['n_sites']:,} ({cls41['act_segment']['n_substrate_proteins']} prots)", cls41["act_segment"], "#B91C1C"),
        ("Kinase dom. (unres.)", f"n={cls41['pk_domain_act_unresolved']['n_sites']:,} ({cls41['pk_domain_act_unresolved']['n_substrate_proteins']} prots)", cls41["pk_domain_act_unresolved"], "#D97706"),
        ("Kinase dom. (other)", f"n={cls41['pk_domain_other']['n_sites']:,} ({cls41['pk_domain_other']['n_substrate_proteins']} prots)", cls41["pk_domain_other"], "#F59E0B"),
        ("Other annotated domains", f"n={cls41['other_domain']['n_sites']:,} (710 acc. + 60 atyp.)", cls41["other_domain"], "#64748B"),
        ("Unannotated flexible", f"n={cls41['unannotated_region']['n_sites']:,} ({cls41['unannotated_region']['n_substrate_proteins']} prots)", cls41["unannotated_region"], "#2563EB"),
        ("Non-kinase substrates", f"n={cls41['nonkinase_substrate']['n_sites']:,} ({cls41['nonkinase_substrate']['n_substrate_proteins']:,} prots)", cls41["nonkinase_substrate"], "#9CA3AF"),
    ]
    row_step = (ax1_y1 - ax1_y0) / len(rows_4a)
    bh = 34
    for i, (lbl, sub, d, col) in enumerate(rows_4a):
        cy = ax1_y0 + row_step * (i + 0.5)
        val = d["pdhk_family_mean_top10_pct"]
        lo, hi = d["pdhk_family_mean_cluster_boot_ci95"]
        bw = x1(val) - ax1_x0
        parts.append(f'<rect x="{ax1_x0}" y="{cy-bh/2:.1f}" width="{bw:.1f}" height="{bh}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<line x1="{x1(lo):.1f}" y1="{cy:.1f}" x2="{x1(hi):.1f}" y2="{cy:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<line x1="{x1(lo):.1f}" y1="{cy-5:.1f}" x2="{x1(lo):.1f}" y2="{cy+5:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<line x1="{x1(hi):.1f}" y1="{cy-5:.1f}" x2="{x1(hi):.1f}" y2="{cy+5:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<text x="{x1(hi)+8:.1f}" y="{cy+4:.1f}" font-size="11" font-weight="700">{val:.2f}%</text>')
        parts.append(f'<text x="{ax1_x0-10}" y="{cy-1:.1f}" font-size="11.5" font-weight="700" text-anchor="end">{esc(lbl)}</text>')
        parts.append(f'<text x="{ax1_x0-10}" y="{cy+13:.1f}" font-size="9.8" fill="#4B5563" text-anchor="end">{esc(sub)}</text>')

    # Inset box: AKT1 T308 ranks with BCKDK literature context + EXP-042 co-ranking summary
    parts.append('<rect x="448" y="256" width="288" height="202" rx="7" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.1"/>')
    parts.append('<text x="460" y="276" font-size="11.2" font-weight="700" fill="#991B1B">Example: AKT1 T308 (Activation Loop)</text>')
    parts.append('<text x="460" y="292" font-size="9.6" fill="#7F1D1D">Family co-ranking displaces canonical PDPK1:</text>')
    inset_ranks = [
        ("BCKDK (lit.: Tian et al. 2025)", f'#{akt1_t308["rank_O14874"]}', "#6D28D9"),
        ("PDK1 (Q15118)", f'#{akt1_t308["rank_Q15118"]}', "#991B1B"),
        ("PDK4 (sibling)", f'#{akt1_t308["rank_Q16654"]}', "#991B1B"),
        ("PDK3 (sibling)", f'#{akt1_t308["rank_Q15120"]}', "#991B1B"),
        ("PDK2 (Q15119)", f'#{akt1_t308["rank_Q15119"]}', "#991B1B"),
        ("PDPK1 (canonical upstream)", f'#{akt1_t308["rank_O15530"]}', "#1D4ED8"),
    ]
    for idx, (kname, rstr, kcol) in enumerate(inset_ranks):
        ry_pos = 311 + idx * 18.5
        parts.append(f'<text x="464" y="{ry_pos:.1f}" font-size="10.2" font-weight="600" fill="{kcol}">{esc(kname)}</text>')
        parts.append(f'<text x="724" y="{ry_pos:.1f}" font-size="10.2" font-weight="700" fill="{kcol}" text-anchor="end">{rstr}</text>')
    parts.append('<line x1="460" y1="416" x2="724" y2="416" stroke="#FCA5A5" stroke-width="0.9"/>')
    parts.append(f'<text x="460" y="432" font-size="9.4" font-weight="700" fill="#7F1D1D">EXP-042: {act_co["bckdk_top10_with_ge1_pdk14_pct"]:.2f}% ({act_co["bckdk_top10_with_ge1_pdk14_top10"]}/{act_co["bckdk_top10_total"]}) act.-seg. BCKDK Top-10</text>')
    parts.append(f'<text x="460" y="446" font-size="9.4" fill="#7F1D1D">co-rank with ≥1 PDK1-4 (vs. {non_act_co["bckdk_top10_with_ge1_pdk14_pct"]:.2f}% outside).</text>')

    # ===== Panel B: Contrasting Regional Ranking Patterns (EXP-039 vs EXP-041) =====
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 848, 1340, 88, 472

    def y2(pct):
        return ax2_y1 - (pct / 90.0) * (ax2_y1 - ax2_y0)

    parts.extend([
        f'<text x="{ax2_x0-25}" y="40" font-size="15.5" font-weight="700">B. Contrasting Regional Ranking Patterns</text>',
        f'<text x="{ax2_x0-25}" y="60" font-size="11" fill="#4B5563">Distinct subsets: Bucket B High/VH (n=362) vs. all human sites (EXP-041)</text>',
        f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="800" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 800 {(ax2_y0+ax2_y1)/2})">Rate (%)</text>',
    ])
    for tick in [0, 20, 40, 60, 80]:
        yy = y2(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    cx_in = ax2_x0 + (ax2_x1 - ax2_x0) * 0.28
    cx_out = ax2_x0 + (ax2_x1 - ax2_x0) * 0.72
    parts.append(f'<text x="{cx_in:.1f}" y="{ax2_y1+22}" font-size="12" font-weight="700" text-anchor="middle">Inside Kinase Domain</text>')
    parts.append(f'<text x="{cx_in:.1f}" y="{ax2_y1+38}" font-size="10.2" fill="#4B5563" text-anchor="middle">(Catalytic / Act. Segment)</text>')
    parts.append(f'<text x="{cx_out:.1f}" y="{ax2_y1+22}" font-size="12" font-weight="700" text-anchor="middle">Outside Kinase Domain</text>')
    parts.append(f'<text x="{cx_out:.1f}" y="{ax2_y1+38}" font-size="10.2" fill="#4B5563" text-anchor="middle">(Non-Catalytic / Unannot. Flex.)</text>')

    def draw_v_err(cx, lo_v, hi_v, col):
        parts.append(f'<line x1="{cx:.1f}" y1="{y2(hi_v):.1f}" x2="{cx:.1f}" y2="{y2(lo_v):.1f}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<line x1="{cx-5:.1f}" y1="{y2(hi_v):.1f}" x2="{cx+5:.1f}" y2="{y2(hi_v):.1f}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<line x1="{cx-5:.1f}" y1="{y2(lo_v):.1f}" x2="{cx+5:.1f}" y2="{y2(lo_v):.1f}" stroke="{col}" stroke-width="2"/>')

    s1_in, s1_in_ci = bb_in["self_top1_pct"], bb_in["self_top1_ci95"]
    s1_out, s1_out_ci = bb_out["self_top1_pct"], bb_out["self_top1_ci95"]
    parts.append(f'<line x1="{cx_in:.1f}" y1="{y2(s1_in):.1f}" x2="{cx_out:.1f}" y2="{y2(s1_out):.1f}" stroke="#1D4ED8" stroke-width="3"/>')
    draw_v_err(cx_in, s1_in_ci[0], s1_in_ci[1], "#1D4ED8")
    draw_v_err(cx_out, s1_out_ci[0], s1_out_ci[1], "#1D4ED8")
    parts.append(f'<circle cx="{cx_in:.1f}" cy="{y2(s1_in):.1f}" r="6" fill="#1D4ED8" stroke="#FFFFFF" stroke-width="1.5"/>')
    parts.append(f'<circle cx="{cx_out:.1f}" cy="{y2(s1_out):.1f}" r="6" fill="#1D4ED8" stroke="#FFFFFF" stroke-width="1.5"/>')
    parts.append(f'<text x="{cx_in-12:.1f}" y="{y2(s1_in)-10:.1f}" font-size="11.5" font-weight="700" fill="#1E3A8A" text-anchor="end">{s1_in:.2f}%</text>')
    parts.append(f'<text x="{cx_out+12:.1f}" y="{y2(s1_out)-6:.1f}" font-size="11.5" font-weight="700" fill="#1E3A8A" text-anchor="start">{s1_out:.2f}%</text>')
    parts.append(f'<text x="{(cx_in+cx_out)/2:.1f}" y="{y2((s1_in+s1_out)/2)-32:.1f}" font-size="10.8" font-weight="700" fill="#1D4ED8" text-anchor="middle">Self-Assignment (+19.84 pp outside)</text>')

    s2_in, s2_in_ci = cls41["act_segment"]["pdhk_family_mean_top10_pct"], cls41["act_segment"]["pdhk_family_mean_cluster_boot_ci95"]
    s2_out, s2_out_ci = cls41["unannotated_region"]["pdhk_family_mean_top10_pct"], cls41["unannotated_region"]["pdhk_family_mean_cluster_boot_ci95"]
    parts.append(f'<line x1="{cx_in:.1f}" y1="{y2(s2_in):.1f}" x2="{cx_out:.1f}" y2="{y2(s2_out):.1f}" stroke="#B91C1C" stroke-width="3"/>')
    draw_v_err(cx_in, s2_in_ci[0], s2_in_ci[1], "#B91C1C")
    draw_v_err(cx_out, s2_out_ci[0], s2_out_ci[1], "#B91C1C")
    parts.append(f'<rect x="{cx_in-5.5:.1f}" y="{y2(s2_in)-5.5:.1f}" width="11" height="11" fill="#B91C1C" stroke="#FFFFFF" stroke-width="1.5"/>')
    parts.append(f'<rect x="{cx_out-5.5:.1f}" y="{y2(s2_out)-5.5:.1f}" width="11" height="11" fill="#B91C1C" stroke="#FFFFFF" stroke-width="1.5"/>')
    parts.append(f'<text x="{cx_in-12:.1f}" y="{y2(s2_in)+4:.1f}" font-size="11.5" font-weight="700" fill="#991B1B" text-anchor="end">{s2_in:.2f}%</text>')
    parts.append(f'<text x="{cx_out+12:.1f}" y="{y2(s2_out)-4:.1f}" font-size="11.5" font-weight="700" fill="#991B1B" text-anchor="start">{s2_out:.2f}%</text>')
    parts.append(f'<text x="{(cx_in+cx_out)/2:.1f}" y="{y2((s2_in+s2_out)/2)-18:.1f}" font-size="10.8" font-weight="700" fill="#B91C1C" text-anchor="middle">PDHK Family (-23.18 pp outside)</text>')

    parts.append('<rect x="860" y="96" width="308" height="52" rx="6" fill="#FFFFFF" fill-opacity="0.94" stroke="#CBD5E1"/>')
    parts.append('<circle cx="876" cy="113" r="5" fill="#1D4ED8"/><text x="888" y="117" font-size="10.5" font-weight="600">Bucket B Self-Top-1 (EXP-039, High/VH)</text>')
    parts.append('<rect x="871" y="128" width="10" height="10" fill="#B91C1C"/><text x="888" y="137" font-size="10.5" font-weight="600">PDHK-Family Mean Top-10 (EXP-041, all sites)</text>')

    parts.append("</svg>")
    out = FIG / "Figure4_PDHK_Family_and_Regional_Patterns.svg"
    out.write_text("\n".join(parts))
    return out


if __name__ == "__main__":
    f1 = build_figure1()
    f2 = build_figure2()
    f3 = build_figure3()
    f4 = build_figure4()
    print(f"GENERATED:\n  {f1}\n  {f2}\n  {f3}\n  {f4}")
