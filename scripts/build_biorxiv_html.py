#!/usr/bin/env python3
"""
Zero-dependency, offline-ready bioRxiv preprint HTML compiler.
Converts manuscript/CDL006_AFK_Audit_bioRxiv_v1.md + inline Figures 1-4 SVGs
into a single self-contained, print-to-PDF ready HTML file.
"""
import html
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc

ROOT = pc.AUDIT_ROOT
MD_PATH = ROOT / "manuscript" / "CDL006_AFK_Audit_bioRxiv_v1.md"
FIG_DIR = pc.FIGURES_ROOT
OUT_HTML = ROOT / "manuscript" / "CDL006_AFK_Audit_bioRxiv_v1.html"

FIGURES = [
    (
        "Figure 1",
        "Figure1_SixSpecies_and_Autophospho.svg",
        "(A) Six-eukaryote kinase Self-Top-1 rates (high+vh tier, 548,045 sites across six species; EXP-033) compared against the analytic human kinome-size-matched curve. (B) Four-class evidence taxonomy (A-only strict UniProt ECO:0000269 autocatalysis vs. B-only forward-cleaned OmniPath external regulators; EXP-035, noting that reverse PDHA1 cleaning affects only a non-kinase substrate and leaves all kinase-substrate strata identical) and protein-clustered AUROCs.",
    ),
    (
        "Figure 2",
        "Figure2_Normalization_Pareto_and_Controls.svg",
        "(A) Global score normalization concentration-recovery trade-off on the bidirectionally cleaned 6,131-site OmniPath benchmark (Raw, Logit shrinkage grid, Z-score, Lift, Percentile; EXP-028 Gini paired with EXP-035 and EXP-036 cleaned recall). (B) Top-1 removal ETD threshold-fragility controls (ETD >= 2.25, 0.05 ETD bins; EXP-034, EXP-035), comparing Kinase Self-Top-1 (49.84%) against ETD-bin-matched Non-Kinase (41.53%), ETD-bin-matched Kinase Ext-Top-1 (41.94%), and unmatched Non-Kinase (43.27%).",
    ),
    (
        "Figure 3",
        "Figure3_Domain_Stratification_and_CrossModel_PSSM.svg",
        "(A) Catalytic-domain stratification of Bucket B (high+vh, n=362, 152 proteins; EXP-039), showing stronger external-regulator suppression outside catalytic domains (70.28% vs. 50.44%). (B) Head-to-head comparison of AFK vs. the official Kinase Library v1.2.0 Ser/Thr PSSM baseline (+S/T favourability factor, K_official = 310 exact overlap, Ochoa 82,735-site percentiles; Bucket B high+vh, n=338; EXP-043; unconditioned all_tiers, n=577, and K_common = 302 sensitivity in Table 1).",
    ),
    (
        "Figure 4",
        "Figure4_PDHK_Family_and_Regional_Patterns.svg",
        "(A) PDHK-family (PDK1-4, BCKDK) mean Top-10 rates with protein-clustered 95% CIs across all 211,888 human sites stratified into six structural regions (EXP-041; exact substrate protein counts shown, with Other annotated domains comprising 710 accessory-domain sites at 4.28% and 60 atypical catalytic-domain sites at 9.00%), with an inset showing AKT1 T308 ranks (EXP-037, EXP-042: BCKDK #3 is supported by Tian et al. 2025 in RCC, yet all four PDK1-4 siblings co-rank #8-#14 ahead of canonical PDPK1 #28; 96.05% [73/76] of activation-segment BCKDK Top-10 hits co-rank with >=1 PDK1-4 sibling vs. 23.80% [99/416] outside activation segments). (B) Contrasting regional ranking patterns across two distinct evaluation subsets: Bucket B high+vh kinase self-assignment (n=362, EXP-039: 50.44% inside vs. 70.28% outside catalytic domains, +19.84 pp, noting all_tiers is nearly uniform at 68.23% vs. 69.39%) versus PDHK-family enrichment across all human sites (EXP-041: 23.89% in activation segments vs. 0.71% on unannotated flexible regions, -23.18 pp overall and -22.87 pp paired across 204 shared proteins).",
    ),
]


def render_inline_math(text: str) -> str:
    """Convert known LaTeX math expressions to clean offline HTML math."""
    replacements = [
        (
            r"$$\text{Ext-rank}(k, s) = 1 + \sum_{k' \neq k_{\text{self}}(s),\, k' \neq k} \mathbb{I}[\psi(k', s) > \psi(k, s)]$$",
            '<div class="eq-block">Ext-rank(<i>k</i>, <i>s</i>) = 1 + &sum;<sub><i>k</i>&prime; &ne; <i>k</i><sub>self</sub>(<i>s</i>), <i>k</i>&prime; &ne; <i>k</i></sub> &#120128;[&psi;(<i>k</i>&prime;, <i>s</i>) &gt; &psi;(<i>k</i>, <i>s</i>)]</div>',
        ),
        (
            r"$r(k,s) = 1 + \sum_{k'\neq k}\mathbb{I}[\psi(k',s)\ge\psi(k,s)]$",
            '<span class="math"><i>r</i>(<i>k</i>, <i>s</i>) = 1 + &sum;<sub><i>k</i>&prime;&ne;<i>k</i></sub> &#120128;[&psi;(<i>k</i>&prime;, <i>s</i>) &ge; &psi;(<i>k</i>, <i>s</i>)]</span>',
        ),
        (
            r"$D(s) = p_{\text{self}} - \max_{k \neq \text{self}} p_k$",
            '<span class="math"><i>D</i>(<i>s</i>) = <i>p</i><sub>self</sub> &minus; max<sub><i>k</i> &ne; self</sub> <i>p</i><sub><i>k</i></sub></span>',
        ),
        (r"$\psi(k_{\text{self}}(s), s)$", '<span class="math">&psi;(<i>k</i><sub>self</sub>(<i>s</i>), <i>s</i>)</span>'),
        (r"$k \neq k_{\text{self}}(s)$", '<span class="math"><i>k</i> &ne; <i>k</i><sub>self</sub>(<i>s</i>)</span>'),
        (r"$k_{\text{self}}(s)$", '<span class="math"><i>k</i><sub>self</sub>(<i>s</i>)</span>'),
        (r"$\psi(k, s)$", '<span class="math">&psi;(<i>k</i>, <i>s</i>)</span>'),
        (r"$k \in \mathcal{K}$", '<span class="math"><i>k</i> &isin; <i>K</i></span>'),
        (r"$\log_2$", '<span class="math">log<sub>2</sub></span>'),
        (r"$D(s)$", '<span class="math"><i>D</i>(<i>s</i>)</span>'),
        (r"$\ge$", '<span class="math">&ge;</span>'),
        (r"$>$", '<span class="math">&gt;</span>'),
        (r"$s$", '<span class="math"><i>s</i></span>'),
    ]
    for src, dst in replacements:
        text = text.replace(src, dst)
    return text


def format_inline(raw: str) -> str:
    """Escape HTML, convert inline math, code spans, bold, and italic."""
    # Protect math expressions first with placeholders
    math_tokens = []

    def stash_math(m):
        math_tokens.append(render_inline_math(m.group(0)))
        return f"@@MATH{len(math_tokens)-1}@@"

    s = re.sub(r"\$\$.+?\$\$|\$[^$]+?\$", stash_math, raw)

    # Protect inline code spans
    code_tokens = []

    def stash_code(m):
        code_tokens.append(f"<code>{html.escape(m.group(1))}</code>")
        return f"@@CODE{len(code_tokens)-1}@@"

    s = re.sub(r"`([^`]+)`", stash_code, s)
    s = html.escape(s)
    # Bold and italic
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", s)

    for idx, tok in enumerate(code_tokens):
        s = s.replace(f"@@CODE{idx}@@", tok)
    for idx, tok in enumerate(math_tokens):
        s = s.replace(f"@@MATH{idx}@@", tok)
    return s


def parse_markdown_body(lines):
    """Parse markdown sections into clean HTML."""
    out = []
    i = 0
    n = len(lines)
    in_abstract = False
    skip_fig_legends = False

    while i < n:
        line = lines[i].rstrip("\n")
        stripped = line.strip()

        if not stripped:
            i += 1
            continue

        # Headings
        if stripped.startswith("## "):
            if in_abstract:
                out.append("</div>")
                in_abstract = False
            heading = stripped[3:].strip()
            if heading == "Figure Legends":
                skip_fig_legends = True
                i += 1
                continue
            else:
                skip_fig_legends = False
            if heading == "Abstract":
                out.append('<div class="abstract-box"><h2>Abstract</h2>')
                in_abstract = True
            else:
                if heading == "References":
                    out.append(build_figures_section())
                out.append(f"<h2>{format_inline(heading)}</h2>")
            i += 1
            continue

        if skip_fig_legends:
            i += 1
            continue

        if stripped.startswith("### "):
            out.append(f"<h3>{format_inline(stripped[4:].strip())}</h3>")
            i += 1
            continue

        # Display equation line
        if stripped.startswith("$$") and stripped.endswith("$$"):
            out.append(render_inline_math(stripped))
            i += 1
            continue

        # Markdown table
        if stripped.startswith("|") and i + 1 < n and lines[i + 1].strip().startswith("|"):
            tbl_lines = []
            while i < n and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            headers = [c.strip() for c in tbl_lines[0].strip("|").split("|")]
            aligns = [c.strip() for c in tbl_lines[1].strip("|").split("|")]
            col_cls = ["num" if a.endswith(":") and not a.startswith(":") else "txt" for a in aligns]
            out.append("<table><thead><tr>")
            for h, cls in zip(headers, col_cls):
                out.append(f'<th class="{cls}">{format_inline(h)}</th>')
            out.append("</tr></thead><tbody>")
            for row_line in tbl_lines[2:]:
                cells = [c.strip() for c in row_line.strip("|").split("|")]
                out.append("<tr>")
                for c, cls in zip(cells, col_cls):
                    out.append(f'<td class="{cls}">{format_inline(c)}</td>')
                out.append("</tr>")
            out.append("</tbody></table>")
            continue

        # Unordered list
        if stripped.startswith("- "):
            out.append("<ul>")
            while i < n and lines[i].strip().startswith("- "):
                out.append(f"<li>{format_inline(lines[i].strip()[2:])}</li>")
                i += 1
            out.append("</ul>")
            continue

        # Ordered list
        if re.match(r"^\d+\.\s+", stripped):
            out.append("<ol>")
            while i < n and re.match(r"^\d+\.\s+", lines[i].strip()):
                item = re.sub(r"^\d+\.\s+", "", lines[i].strip())
                out.append(f"<li>{format_inline(item)}</li>")
                i += 1
            out.append("</ol>")
            continue

        # Paragraph
        para = [stripped]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if (
                not nxt
                or nxt.startswith("#")
                or nxt.startswith("|")
                or nxt.startswith("- ")
                or nxt.startswith("$$")
                or re.match(r"^\d+\.\s+", nxt)
            ):
                break
            para.append(nxt)
            i += 1
        joined_p = ' '.join(para)
        if joined_p.startswith("**Table "):
            out.append(f'<p class="table-caption">{format_inline(joined_p)}</p>')
        else:
            out.append(f"<p>{format_inline(joined_p)}</p>")

    if in_abstract:
        out.append("</div>")
    return "\n".join(out)


def build_figures_section() -> str:
    blocks = ['<div class="figures-section"><h2>Figures</h2>']
    for title, fname, caption in FIGURES:
        svg_path = FIG_DIR / fname
        svg_raw = svg_path.read_text().strip()
        # Ensure responsive sizing while preserving viewBox
        svg_raw = re.sub(r'\s+width="[^"]+"', "", svg_raw, count=1)
        svg_raw = re.sub(r'\s+height="[^"]+"', "", svg_raw, count=1)
        svg_raw = svg_raw.replace("<svg ", '<svg class="pub-svg" ', 1)
        blocks.append(
            f'<figure class="pub-figure">'
            f'<div class="svg-wrap">{svg_raw}</div>'
            f'<figcaption><strong>{html.escape(title)}.</strong> {html.escape(caption)}</figcaption>'
            f"</figure>"
        )
    blocks.append("</div>")
    return "\n".join(blocks)


def main():
    raw_lines = MD_PATH.read_text().splitlines()
    title = raw_lines[0].lstrip("# ").strip()

    # Extract header metadata lines until ## Abstract
    meta_lines = []
    body_start = 1
    for idx in range(1, len(raw_lines)):
        if raw_lines[idx].strip().startswith("## "):
            body_start = idx
            break
        if raw_lines[idx].strip():
            meta_lines.append(raw_lines[idx].strip())

    body_html = parse_markdown_body(raw_lines[body_start:])

    css = """
    @page {
      size: letter;
      margin: 0.78in 0.8in 0.82in 0.8in;
      @bottom-center {
        content: counter(page);
        font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
        font-size: 8.5pt;
        color: #64748b;
      }
    }
    * { box-sizing: border-box; }
    body {
      font-family: Georgia, "Times New Roman", Times, serif;
      font-size: 10.4pt;
      line-height: 1.54;
      color: #111827;
      background: #f3f4f6;
      margin: 0;
      padding: 28px 16px;
    }
    .page-container {
      max-width: 820px;
      margin: 0 auto;
      background: #ffffff;
      padding: 46px 56px 56px 56px;
      box-shadow: 0 4px 20px rgba(0,0,0,0.08);
      border-radius: 4px;
    }
    .print-bar {
      max-width: 820px;
      margin: 0 auto 14px auto;
      display: flex;
      justify-content: space-between;
      align-items: center;
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 12.5px;
      color: #374151;
    }
    .print-btn {
      background: #1d4ed8;
      color: #ffffff;
      border: none;
      padding: 8px 16px;
      border-radius: 6px;
      font-weight: 600;
      font-size: 13px;
      cursor: pointer;
    }
    .print-btn:hover { background: #1e40af; }
    .preprint-badge {
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 8.5pt;
      font-weight: 700;
      letter-spacing: 0.08em;
      text-transform: uppercase;
      color: #991b1b;
      margin-bottom: 8px;
    }
    h1 {
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 18.5pt;
      line-height: 1.24;
      font-weight: 700;
      color: #0f172a;
      margin: 0 0 14px 0;
    }
    .meta-block {
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 9.5pt;
      line-height: 1.5;
      color: #374151;
      margin-bottom: 20px;
      padding-bottom: 14px;
      border-bottom: 1.5px solid #cbd5e1;
    }
    .meta-block div { margin-bottom: 2px; }
    .abstract-box {
      background: #f8fafc;
      border-left: 3.5px solid #1e3a8a;
      padding: 14px 18px 10px 18px;
      margin: 18px 0 22px 0;
      border-radius: 0 4px 4px 0;
    }
    .abstract-box h2 {
      margin-top: 0;
      border-bottom: none;
      padding-bottom: 0;
      font-size: 11.5pt;
      color: #1e3a8a;
    }
    .abstract-box p {
      font-size: 9.7pt;
      line-height: 1.5;
      margin-bottom: 4px;
    }
    h2 {
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 13pt;
      font-weight: 700;
      color: #0f172a;
      margin: 24px 0 10px 0;
      padding-bottom: 4px;
      border-bottom: 1px solid #e2e8f0;
      break-after: avoid;
      page-break-after: avoid;
    }
    h3 {
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 10.8pt;
      font-weight: 700;
      color: #1e293b;
      margin: 16px 0 6px 0;
      break-after: avoid;
      page-break-after: avoid;
    }
    p {
      margin: 0 0 10px 0;
      text-align: justify;
      hyphens: auto;
    }
    ul, ol {
      margin: 6px 0 12px 0;
      padding-left: 22px;
    }
    li {
      margin-bottom: 6px;
      text-align: left;
    }
    code {
      font-family: "SFMono-Regular", Menlo, Consolas, monospace;
      font-size: 8.8pt;
      background: #f1f5f9;
      padding: 1px 4px;
      border-radius: 3px;
      color: #0f172a;
    }
    .math {
      font-family: Georgia, "Times New Roman", serif;
      white-space: nowrap;
    }
    .eq-block {
      text-align: center;
      font-family: Georgia, "Times New Roman", serif;
      font-size: 10.5pt;
      margin: 12px 0;
      padding: 8px 12px;
      background: #f8fafc;
      border-radius: 4px;
    }
    .table-caption {
      break-after: avoid;
      page-break-after: avoid;
      margin-bottom: 6px;
    }
    table {
      width: 100%;
      border-collapse: collapse;
      margin: 14px 0 16px 0;
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 8.6pt;
      break-inside: avoid;
      page-break-inside: avoid;
    }
    th, td {
      padding: 6px 8px;
      border-bottom: 1px solid #e2e8f0;
    }
    thead th {
      border-top: 1.5px solid #1e293b;
      border-bottom: 1.5px solid #1e293b;
      font-weight: 700;
      background: #f8fafc;
    }
    tbody tr:last-child td {
      border-bottom: 1.5px solid #1e293b;
    }
    th.txt, td.txt { text-align: left; }
    th.num, td.num { text-align: right; font-variant-numeric: tabular-nums; }
    .figures-section {
      margin-top: 24px;
    }
    .pub-figure {
      margin: 18px 0 24px 0;
      padding: 10px 12px;
      border: 1px solid #e2e8f0;
      border-radius: 4px;
      background: #ffffff;
      break-inside: avoid;
      page-break-inside: avoid;
    }
    .svg-wrap {
      width: 100%;
      margin-bottom: 8px;
    }
    .pub-svg {
      width: 100%;
      height: auto;
      display: block;
    }
    figcaption {
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 8.8pt;
      line-height: 1.45;
      color: #334155;
      text-align: left;
    }
    @media print {
      body { background: #ffffff; padding: 0; font-size: 9.8pt; }
      .print-bar { display: none !important; }
      .page-container {
        max-width: none;
        padding: 0;
        box-shadow: none;
        border-radius: 0;
      }
      .abstract-box { background: #f8fafc !important; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
      code { background: #f1f5f9 !important; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
    }
    """

    meta_html = "\n".join(f"<div>{format_inline(m)}</div>" for m in meta_lines)
    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>{html.escape(title)}</title>
  <style>{css}</style>
</head>
<body>
  <div class="print-bar">
    <span><strong>CDL-006 bioRxiv Preprint Preview</strong> (Figures 1-4 embedded as lossless vector SVGs)</span>
    <button class="print-btn" onclick="window.print()">Print / Save as PDF (Cmd+P)</button>
  </div>
  <article class="page-container">
    <div class="preprint-badge">bioRxiv Preprint Manuscript &bull; Independent Methodological Audit</div>
    <h1>{html.escape(title)}</h1>
    <div class="meta-block">
      {meta_html}
    </div>
    {body_html}
  </article>
</body>
</html>
"""
    OUT_HTML.write_text(full_html, encoding="utf-8")
    print(f"BUILT_HTML: {OUT_HTML} ({OUT_HTML.stat().st_size:,} bytes)")

    # Verify zero leftover raw LaTeX/Markdown tokens and all 4 SVGs embedded
    assert full_html.count('<svg class="pub-svg"') == 4, "Expected 4 inline SVGs"
    assert "$$" not in full_html, "Leftover $$ in HTML"
    assert "\\text{" not in full_html, "Leftover LaTeX \\text in HTML"
    assert "\\sum_" not in full_html, "Leftover LaTeX \\sum in HTML"
    assert "—" not in full_html and "——" not in full_html, "Em-dash found in HTML"
    print("HTML_VERIFICATION_PASSED: 4_INLINE_SVGS, ZERO_RAW_LATEX, ZERO_EM_DASH")


if __name__ == "__main__":
    main()
