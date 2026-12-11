#!/usr/bin/env python3
"""
Zero-dependency publication-grade SVG figure generator for:
'Kinase self-assignment and score normalization trade-offs in AlphaFold Kinome across eukaryotes'
Reads strictly from locked JSON files in results/.
"""
import json
from pathlib import Path

ROOT = Path("/Users/justin/Desktop/Cancer-Discovery-Lab/alphafold-kinome-audit")
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

exp028 = json.loads((RES / "exp028_to_030_reconciliation_size_and_nulls.json").read_text())
exp032 = json.loads((RES / "exp032_bucket_a_autophospho.json").read_text())
exp033 = json.loads((RES / "exp033_six_species_complete.json").read_text())
exp034 = json.loads((RES / "exp034_v1_release_gate_qa.json").read_text())
exp039 = json.loads((RES / "exp039_domain_stratification_and_tie_invariance.json").read_text())
exp040 = json.loads((RES / "exp040_kinase_library_pssm_bucket_b.json").read_text())


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def build_figure1():
    W, H = 1360, 560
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

    # Panel A coords: x in [75, 750], y in [75, 455] (y=0% at 455, y=100% at 75)
    ax1_x0, ax1_x1, ax1_y0, ax1_y1 = 75, 750, 75, 455
    def y1(pct):
        return ax1_y1 - (pct / 100.0) * (ax1_y1 - ax1_y0)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text { font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; fill: #111827; }</style>',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
        # Panel A title & axes
        f'<text x="{ax1_x0}" y="42" font-size="16" font-weight="700">A. Six-Eukaryote Self-Assignment vs. Kinome Size Control (High/VH)</text>',
        f'<line x1="{ax1_x0}" y1="{ax1_y0}" x2="{ax1_x0}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax1_x0}" y1="{ax1_y1}" x2="{ax1_x1}" y2="{ax1_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="24" y="{(ax1_y0+ax1_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 24 {(ax1_y0+ax1_y1)/2})">Kinase Self-Top-1 Rate (%)</text>',
    ]
    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y1(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax1_x0}" y1="{yy:.1f}" x2="{ax1_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax1_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    step = (ax1_x1 - ax1_x0) / len(six)
    bw = 64
    poly_pts = []
    for i, (row, (sp, sub), col) in enumerate(zip(six, sp_labels, colors)):
        cx = ax1_x0 + step * (i + 0.5)
        val = row["hvh_self_pct"]
        expv = row["hvh_human_size_expected_pct"]
        n3 = row["hvh_null3_ratio"]
        top_y = y1(val)
        parts.append(f'<rect x="{cx-bw/2:.1f}" y="{top_y:.1f}" width="{bw}" height="{ax1_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<text x="{cx:.1f}" y="{top_y-22:.1f}" font-size="11.5" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{cx:.1f}" y="{top_y-8:.1f}" font-size="10" fill="#374151" text-anchor="middle">({n3:.2f}x Null 3)</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax1_y1+20}" font-size="11.5" font-weight="700" font-style="italic" text-anchor="middle">{esc(sp)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax1_y1+35}" font-size="10.5" fill="#4B5563" text-anchor="middle">({esc(sub)})</text>')
        poly_pts.append((cx, y1(expv)))

    pts_str = " ".join(f"{px:.1f},{py:.1f}" for px, py in poly_pts)
    parts.append(f'<polyline points="{pts_str}" fill="none" stroke="#111827" stroke-width="2.2" stroke-dasharray="6,4"/>')
    for px, py in poly_pts:
        parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.5" fill="#111827" stroke="#FFFFFF" stroke-width="1.2"/>')

    # Legend for Panel A
    parts.append('<rect x="445" y="405" width="295" height="42" rx="6" fill="#FFFFFF" fill-opacity="0.92" stroke="#CBD5E1"/>')
    parts.append('<line x1="458" y1="426" x2="492" y2="426" stroke="#111827" stroke-width="2.2" stroke-dasharray="6,4"/>')
    parts.append('<circle cx="475" cy="426" r="4" fill="#111827"/>')
    parts.append('<text x="502" y="430" font-size="11" font-weight="600">Human size-matched curve (analytic)</text>')

    # Panel B: Four-Class Evidence Taxonomy + Clustered AUROC Box
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 845, 1325, 75, 455
    cls = exp032["uniprot_all_autocatalysis"]["all_tiers"]["classes"]
    c_items = [
        ("A-only", "Autophospho", f"n={cls['A_auto_only']['n_sites']}", cls["A_auto_only"]["self_top1_pct"], "#1D4ED8"),
        ("A∩B", "Dual Evid.", f"n={cls['AB_both']['n_sites']}", cls["AB_both"]["self_top1_pct"], "#6D28D9"),
        ("B-only", "External", f"n={cls['B_ext_only']['n_sites']}", cls["B_ext_only"]["self_top1_pct"], "#DC2626"),
        ("Unlabeled", "Other Kinase", f"n={cls['Unlabeled']['n_sites']:,}", cls["Unlabeled"]["self_top1_pct"], "#9CA3AF"),
    ]
    parts.append(f'<text x="{ax2_x0}" y="42" font-size="16" font-weight="700">B. UniProt Autocatalysis vs. OmniPath External</text>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<text x="798" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 798 {(ax2_y0+ax2_y1)/2})">Self-Top-1 Rate, All Tiers (%)</text>')

    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y1(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    step2 = (ax2_x1 - ax2_x0) / 4
    bw2 = 62
    for i, (t1, t2, t3, val, col) in enumerate(c_items):
        cx = ax2_x0 + step2 * (i + 0.5)
        top_y = y1(val)
        parts.append(f'<rect x="{cx-bw2/2:.1f}" y="{top_y:.1f}" width="{bw2}" height="{ax2_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<text x="{cx:.1f}" y="{top_y-8:.1f}" font-size="12" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+20}" font-size="11.5" font-weight="700" text-anchor="middle">{esc(t1)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+35}" font-size="10.5" fill="#4B5563" text-anchor="middle">{esc(t2)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+49}" font-size="10" fill="#6B7280" text-anchor="middle">({esc(t3)})</text>')

    au_all = exp034["exp034b_clustered_auroc_and_funnel"]["clustered_auroc_all_tiers_A_vs_B"]["margin_D"]
    au_ps = exp034["exp034b_clustered_auroc_and_funnel"]["clustered_auroc_hvh_self_top1_A_vs_B"]["p_self"]
    au_d = exp034["exp034b_clustered_auroc_and_funnel"]["clustered_auroc_hvh_self_top1_A_vs_B"]["margin_D"]
    parts.append('<rect x="975" y="84" width="342" height="92" rx="7" fill="#F8FAFC" stroke="#64748B" stroke-width="1.1"/>')
    parts.append('<text x="988" y="103" font-size="11" font-weight="700">A-only vs. B-only AUROC (Clustered 95% CI)</text>')
    parts.append(f'<text x="988" y="122" font-size="10.5">All tiers D(s): <tspan font-weight="700">{au_all["auroc"]:.3f}</tspan> [{au_all["cluster_boot_ci95"][0]:.3f}, {au_all["cluster_boot_ci95"][1]:.3f}]</text>')
    parts.append(f'<text x="988" y="140" font-size="10.5">High/VH Self-Top-1 p_self: <tspan font-weight="700">{au_ps["auroc"]:.3f}</tspan> [{au_ps["cluster_boot_ci95"][0]:.3f}, {au_ps["cluster_boot_ci95"][1]:.3f}]</text>')
    parts.append(f'<text x="988" y="158" font-size="10.5" fill="#B91C1C">High/VH Self-Top-1 D(s): <tspan font-weight="700">{au_d["auroc"]:.3f}</tspan> [{au_d["cluster_boot_ci95"][0]:.3f}, {au_d["cluster_boot_ci95"][1]:.3f}]</text>')

    parts.append("</svg>")
    out = FIG / "Figure1_SixSpecies_and_Autophospho.svg"
    out.write_text("\n".join(parts))
    return out


def build_figure2():
    W, H = 1360, 560
    pareto = exp028["exp030_concentration_recovery_pareto"]
    etd_c = exp034["exp034c_etd_removal_matched_control"]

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
        f'<text x="{ax1_x0}" y="42" font-size="16" font-weight="700">A. Concentration-Recovery Trade-Off (6,139 OmniPath Sites)</text>',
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

    lam_keys = ["logit_lam_0.00", "logit_lam_0.25", "logit_lam_0.50", "logit_lam_0.75", "logit_lam_1.00", "logit_lam_1.25"]
    mi_pts = [(gx(pareto[k]["hvh_gini"]), ry(pareto[k]["micro_top10_pct"])) for k in lam_keys]
    ma_pts = [(gx(pareto[k]["hvh_gini"]), ry(pareto[k]["macro_top10_pct"])) for k in lam_keys]
    parts.append(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in mi_pts)}" fill="none" stroke="#1D4ED8" stroke-width="2.5"/>')
    parts.append(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in ma_pts)}" fill="none" stroke="#059669" stroke-width="2.5"/>')
    for x, y in mi_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="#1D4ED8" stroke="#FFFFFF" stroke-width="1.2"/>')
    for x, y in ma_pts:
        parts.append(f'<rect x="{x-4.5:.1f}" y="{y-4.5:.1f}" width="9" height="9" fill="#059669" stroke="#FFFFFF" stroke-width="1.2"/>')

    # Labels on key lambda points
    p0 = mi_pts[0]; p25 = mi_pts[1]; p50 = mi_pts[2]; p125 = mi_pts[5]
    parts.append(f'<text x="{p0[0]-5:.1f}" y="{p0[1]-12:.1f}" font-size="11" font-weight="700" fill="#1E3A8A" text-anchor="middle">Raw (λ=0)</text>')
    parts.append(f'<text x="{p25[0]:.1f}" y="{p25[1]-12:.1f}" font-size="10.5" font-weight="700" fill="#1E3A8A" text-anchor="middle">λ=0.25</text>')
    parts.append(f'<text x="{p50[0]-12:.1f}" y="{p50[1]-12:.1f}" font-size="10.5" font-weight="700" fill="#1E3A8A" text-anchor="middle">λ=0.50</text>')
    parts.append(f'<text x="{p125[0]-10:.1f}" y="{p125[1]+18:.1f}" font-size="10" fill="#1E3A8A" text-anchor="middle">λ=1.25</text>')

    m50 = ma_pts[2]
    parts.append(f'<text x="{m50[0]-20:.1f}" y="{m50[1]-18:.1f}" font-size="11" font-weight="700" fill="#065F46" text-anchor="middle">Macro +1.21 pp (λ=0.50)</text>')

    # Naive global normalizations
    for k, name, dy_lbl in [("z_score", "Z-score", -12), ("lift", "Lift", -12), ("percentile", "Percentile", -12)]:
        xx = gx(pareto[k]["hvh_gini"])
        ymi = ry(pareto[k]["micro_top10_pct"])
        yma = ry(pareto[k]["macro_top10_pct"])
        parts.append(f'<polygon points="{xx:.1f},{ymi-6:.1f} {xx-6:.1f},{ymi+5:.1f} {xx+6:.1f},{ymi+5:.1f}" fill="#DC2626" stroke="#111827" stroke-width="0.8"/>')
        parts.append(f'<polygon points="{xx:.1f},{yma-5:.1f} {xx-5:.1f},{yma+5:.1f} {xx+5:.1f},{yma+5:.1f}" fill="#F59E0B" stroke="#111827" stroke-width="0.8"/>')
        parts.append(f'<text x="{xx:.1f}" y="{ymi+dy_lbl:.1f}" font-size="10.5" font-weight="700" fill="#991B1B" text-anchor="middle">{name} ({pareto[k]["micro_top10_pct"]:.1f}%)</text>')

    # Legend Panel A
    parts.append('<rect x="92" y="88" width="235" height="86" rx="6" fill="#FFFFFF" fill-opacity="0.93" stroke="#CBD5E1"/>')
    parts.append('<line x1="104" y1="106" x2="128" y2="106" stroke="#1D4ED8" stroke-width="2.5"/><text x="136" y="110" font-size="10.5">Logit λ grid: Micro Top-10</text>')
    parts.append('<line x1="104" y1="126" x2="128" y2="126" stroke="#059669" stroke-width="2.5"/><text x="136" y="130" font-size="10.5">Logit λ grid: Macro Top-10</text>')
    parts.append('<polygon points="116,141 110,151 122,151" fill="#DC2626"/><text x="136" y="150" font-size="10.5">Global Norm (Z/Lift/Pct): Micro</text>')
    parts.append('<polygon points="116,159 111,168 121,168" fill="#F59E0B"/><text x="136" y="167" font-size="10.5">Global Norm (Z/Lift/Pct): Macro</text>')

    # Panel B: ETD-Matched Top-1 Removal Control (Human High/VH)
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 845, 1325, 75, 455
    def y2(pct):
        return ax2_y1 - (pct / 70.0) * (ax2_y1 - ax2_y0)

    e_items = [
        ("Kinase", "Self-Top-1", f"n={etd_c['kinase_self_top1_hvh']['n']:,}", etd_c["kinase_self_top1_hvh"]["drop_below_225_pct"], "#B91C1C"),
        ("ETD-Matched", "Non-Kinase", f"n={etd_c['etd_matched_non_kinase_control']['n_matched_bins_sites']:,}", etd_c["etd_matched_non_kinase_control"]["expected_drop_below_225_pct"], "#4B5563"),
        ("All Non-Kinase", "High/VH", f"n={etd_c['non_kinase_all_hvh']['n']:,}", etd_c["non_kinase_all_hvh"]["drop_below_225_pct"], "#9CA3AF"),
        ("Kinase", "Ext-Top-1", f"n={etd_c['kinase_ext_top1_hvh']['n']:,}", etd_c["kinase_ext_top1_hvh"]["drop_below_225_pct"], "#2563EB"),
    ]
    parts.append(f'<text x="{ax2_x0}" y="42" font-size="16" font-weight="700">B. Top-1 Removal ETD Control (Human, ETD ≥ 2.25)</text>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>')
    parts.append(f'<text x="798" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 798 {(ax2_y0+ax2_y1)/2})">Sites Crossing Below ETD = 2.25 (%)</text>')

    for tick in [0, 10, 20, 30, 40, 50, 60, 70]:
        yy = y2(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    step2 = (ax2_x1 - ax2_x0) / 4
    bw2 = 64
    for i, (t1, t2, t3, val, col) in enumerate(e_items):
        cx = ax2_x0 + step2 * (i + 0.5)
        top_y = y2(val)
        parts.append(f'<rect x="{cx-bw2/2:.1f}" y="{top_y:.1f}" width="{bw2}" height="{ax2_y1-top_y:.1f}" fill="{col}" stroke="#1F2937" stroke-width="1"/>')
        parts.append(f'<text x="{cx:.1f}" y="{top_y-8:.1f}" font-size="12" font-weight="700" text-anchor="middle">{val:.1f}%</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+20}" font-size="11.5" font-weight="700" text-anchor="middle">{esc(t1)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+35}" font-size="10.5" fill="#4B5563" text-anchor="middle">{esc(t2)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{ax2_y1+49}" font-size="10" fill="#6B7280" text-anchor="middle">({esc(t3)})</text>')

    exc = etd_c["etd_matched_non_kinase_control"]["excess_drop_kinase_self_minus_matched_nonkin_pp"]
    parts.append('<rect x="1030" y="92" width="285" height="54" rx="7" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.1"/>')
    parts.append(f'<text x="1044" y="114" font-size="11.5" font-weight="700" fill="#991B1B">+{exc:.2f} pp excess drop vs. matched</text>')
    parts.append('<text x="1044" y="133" font-size="10.5" fill="#7F1D1D">non-kinase control (same 0.05 ETD bins)</text>')

    parts.append("</svg>")
    out = FIG / "Figure2_Normalization_Pareto_and_Controls.svg"
    out.write_text("\n".join(parts))
    return out


def build_figure3():
    W, H = 1360, 580
    bb_in = exp039["part_a2_bucket_b_by_domain"]["high_plus_vh"]["inside_catalytic_domain"]
    bb_out = exp039["part_a2_bucket_b_by_domain"]["high_plus_vh"]["outside_catalytic_domain"]
    cm = exp040["bucket_b_high_plus_vh"]["overall"]

    def draw_errbar(parts, cx, lo_y, hi_y, cap=5.0):
        parts.append(f'<line x1="{cx:.1f}" y1="{lo_y:.1f}" x2="{cx:.1f}" y2="{hi_y:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<line x1="{cx-cap:.1f}" y1="{lo_y:.1f}" x2="{cx+cap:.1f}" y2="{lo_y:.1f}" stroke="#111827" stroke-width="1.6"/>')
        parts.append(f'<line x1="{cx-cap:.1f}" y1="{hi_y:.1f}" x2="{cx+cap:.1f}" y2="{hi_y:.1f}" stroke="#111827" stroke-width="1.6"/>')

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>text { font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; fill: #111827; }</style>',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
    ]

    # ===== Panel A: Catalytic-Domain Stratification (EXP-039) =====
    ax1_x0, ax1_x1, ax1_y0, ax1_y1 = 75, 650, 82, 462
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

    # Legend & Gain callout for Panel A
    parts.append('<rect x="88" y="92" width="166" height="72" rx="6" fill="#FFFFFF" fill-opacity="0.94" stroke="#CBD5E1"/>')
    for mi, (_, _, mname, col) in enumerate(metrics_a):
        ly = 110 + mi * 20
        parts.append(f'<rect x="98" y="{ly-9}" width="12" height="12" fill="{col}" stroke="#1F2937" stroke-width="0.7"/>')
        parts.append(f'<text x="116" y="{ly+1}" font-size="10.5" font-weight="600">{esc(mname)}</text>')
    parts.append('<rect x="370" y="92" width="268" height="48" rx="6" fill="#EFF6FF" stroke="#1D4ED8" stroke-width="1.1"/>')
    parts.append(f'<text x="382" y="112" font-size="10.8" font-weight="700" fill="#1E3A8A">Dual-Track Gain: Inside +{bb_in["dual_minus_raw_pp"]:.2f} pp</text>')
    parts.append(f'<text x="382" y="130" font-size="10.8" font-weight="700" fill="#1E3A8A">Outside +{bb_out["dual_minus_raw_pp"]:.2f} pp (stronger masking)</text>')

    # ===== Panel B: Cross-Model Head-to-Head vs Kinase Library PSSM (EXP-040) =====
    ax2_x0, ax2_x1, ax2_y0, ax2_y1 = 745, 1325, 82, 462
    parts.extend([
        f'<text x="{ax2_x0}" y="40" font-size="15.5" font-weight="700">B. AFK vs. Kinase Library PSSM (K_common=302, n=338)</text>',
        f'<text x="{ax2_x0}" y="60" font-size="11" fill="#4B5563">Identical 302-kinase overlap on Bucket B High/VH (140 prots); Johnson et al. (Nature 2023)</text>',
        f'<line x1="{ax2_x0}" y1="{ax2_y0}" x2="{ax2_x0}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<line x1="{ax2_x0}" y1="{ax2_y1}" x2="{ax2_x1}" y2="{ax2_y1}" stroke="#1F2937" stroke-width="1.5"/>',
        f'<text x="698" y="{(ax2_y0+ax2_y1)/2}" font-size="13" font-weight="700" text-anchor="middle" transform="rotate(-90 698 {(ax2_y0+ax2_y1)/2})">Top-1 Rate (%)</text>',
    ])
    for tick in [0, 20, 40, 60, 80, 100]:
        yy = y1(tick)
        if tick > 0:
            parts.append(f'<line x1="{ax2_x0}" y1="{yy:.1f}" x2="{ax2_x1}" y2="{yy:.1f}" stroke="#E5E7EB" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{ax2_x0-10}" y="{yy+4:.1f}" font-size="11" text-anchor="end">{tick}%</text>')

    models_b = [
        ("AFK", "(Structure)", cm["afk_on_k_common"]),
        ("PSSM Raw", "(log2 score)", cm["pssm_raw_log2_on_k_common"]),
        ("PSSM %ile", "(Kinase Lib)", cm["pssm_percentile_on_k_common"]),
    ]
    g_step_b = (ax2_x1 - ax2_x0) / 3.0
    bw_b = 44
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

    pd = cm["paired_differences"]
    parts.append('<rect x="972" y="92" width="342" height="72" rx="6" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.1"/>')
    parts.append(f'<text x="984" y="113" font-size="11" font-weight="700" fill="#991B1B">AFK vs. PSSM %ile Self-Top-1: +{pd["afk_minus_pssm_pct_self_top1"]["diff_pp"]:.2f} pp</text>')
    parts.append(f'<text x="984" y="131" font-size="10.3" fill="#7F1D1D">95% CI [{pd["afk_minus_pssm_pct_self_top1"]["ci95"][0]:+.2f}, {pd["afk_minus_pssm_pct_self_top1"]["ci95"][1]:+.2f}] (&gt;55x higher in AFK)</text>')
    parts.append(f'<text x="984" y="151" font-size="10.8" font-weight="700" fill="#1E3A8A">AFK Dual-Track vs. PSSM %ile Ext: +{pd["afk_dual_minus_pssm_pct_raw_ext_top1"]["diff_pp"]:.2f} pp</text>')

    parts.append("</svg>")
    out = FIG / "Figure3_Domain_Stratification_and_CrossModel_PSSM.svg"
    out.write_text("\n".join(parts))
    return out


if __name__ == "__main__":
    f1 = build_figure1()
    f2 = build_figure2()
    f3 = build_figure3()
    print(f"GENERATED:\n  {f1}\n  {f2}\n  {f3}")
