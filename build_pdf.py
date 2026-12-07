"""Compile ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.md into a typeset 300-DPI preprint PDF."""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.md"
PDF_PATH = BASE_DIR / "ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_SOD1_23WU_Interface_and_Variants.png": (
        "Figure 1. 160-Point Shrake–Rupley SASA Ablation of PDB 23WU (#313-604 Monomeric SOD1 Binder), Clinical Variant Contact Audit, "
        "and Homodimer / Cys111 Rigid-Overlay Competition. (A) Per-residue SOD1 buried surface area (ΔSASA) across all 22 mature 23WU_A_C (NCS1) "
        "epitope residues (728.72 Å² SOD1 BSA, 1,412.33 Å² total; Takahashi et al., Commun Chem Sept 10, 2026, DOI:10.1038/s42004-026-02200-6), "
        "overlaid with resolved 23WU_B_D (NCS2, diamonds; 619.55 Å² across 20 residues; net 109.17 Å² drop = 129.78 Å² disordered high-B Q153 [132.6 Å²] "
        "minus 20.61 Å² offsetting gains). Direct ClinVar fALS contact hotspots V148 (V148G/I: 67.15 Å², 3.64 Å to Tyr24, 3.90 Å to Phe22) and "
        "I113 (I113T: 50.87 Å², 3.35 Å to Arg6) are colored crimson; both also overlap the native 2C9V WT homodimer alongside the 12 royal-blue "
        "residues (2 crimson + 12 royal blue = 14/22 native dimer overlap, Jaccard 0.5000). Engineered construct mutations at the interface "
        "(C111S [18.18 Å², 3.36 Å to Arg6] and C146S [2.68 Å² NCS1 / 0.00 Å² NCS2]) are amber; 22/22 (100.0%) lie inside the 7VZF full-length "
        "amyloid fibril core (14/22 in 8IHV). (B) Minimum heavy-atom distance to #313-604 vs. 23WU BSA across 11 ClinVar-annotated ALS SOD1 variants "
        "(7 Pathogenic, 2 Pathogenic/Likely pathogenic, 1 Likely pathogenic [V148I], 1 Conflicting [D90A]) separating direct contacts (V148G/I, I113T), "
        "second-shell A4V (7.01 Å), and distal alleles (10.62–19.76 Å). (C) 4-decimal interface Jaccard overlap vs. 23WU_A_C confirming rigid homodimer "
        "capping (0.4815–0.5185) and rigid-overlay pocket overlap with covalent Cys111 stabilizers ebselen (5O40 dual 0.2917 / chain-A 0.2500; two-sided "
        "BSA 307.93 / 248.81 Å²) and S-XL6 (8CCX 0.1667; two-sided BSA 171.35 Å²)."
    ),
    "figures/Figure2_ALS_MultiCohort_Transcriptomics_Subtypes.png": (
        "Figure 2. Multi-Cohort Exact DESeq2 Batch-Adjusted Human Postmortem ALS Transcriptomics (GSE124439 & GSE153960) and Cortical-vs-Spinal "
        "Pathway Dissociation. (A) 24-gene donor-collapsed differential expression heatmap (exact default DESeq2 median-of-ratios across 17,230 / 14,557 "
        "strictly positive genes; HC3-robust platform/libprep + project batch-adjusted OLS in GSE153960; *q < 0.05, **q < 0.01, ***q < 0.001 BH-FDR) "
        "across GSE124439 Cortex (76 vs. 12), GSE153960 Spinal Cord (163 vs. 56; Non-Overlapping 109 vs. 46 excluding all 79 shared donors), Motor Cortex "
        "(140 vs. 30), Frontal Cortex (154 vs. 56), and Cerebellum comparator (147 vs. 38; zero glial increases pass FDR, while residual oxidative/NRF2 "
        "and UNC13A FDR signals flag potential RIN/PMI confounding). Spinal cord shows massive microglial induction (CHIT1 +3.48***, CD68 +1.21***, "
        "TYROBP +1.16***, TREM2 +1.09***), while Motor Cortex shows modest PRDX1 (+0.28*) and TXNRD1 (+0.20*) induction (7-gene Ox mean +0.041). "
        "(B) Batch-residualized GSE153960 Spinal Cord donor scatter using properly Control-standardized composite pathway Z-scores (Control mean = 0.0, "
        "SD = 1.0; n = 163 ALS vs. 56 Controls; Spearman ρ = +0.511) showing 60.1% Ox-High, 25.8% Ox-Low / Glia-High, and 14.1% Low-Sig. "
        "(C) Cross-region prevalences (including non-overlapping donor checks across all regions) showing the cortical-vs-spinal dissociation: "
        "Oxidative/NRF2 true pathway Z > +1.0 is a minority in Motor Cortex (13.6%; 11.2% non-ov), Frontal Cortex (30.5%; 37.4% non-ov), and GSE124439 "
        "(35.5%), but a majority in end-stage Spinal Cord (60.1%; 60.6% non-ov)."
    ),
    "figures/Figure3_ALS_FAERS_Safety_and_DDI_Forest.png": (
        "Figure 3. Deduplicated FDA FAERS QDE (2017Q1–2026Q3, N = 13,781,596 Global; N = 4,666 ALS-Stratified) Suspect Disproportionality and Exact "
        "Fisher DDI Forest Audit. (A) Dual-stratum Suspect ROR (95% CI, log scale up to 75,000 so no upper CI is clipped) comparing Global FAERS "
        "(open diamonds) and Strictly ALS-Stratified Report-Level FAERS (solid circles; †zero non-tofersen ALS cases, Haldane +0.5 applied to ALS ROR) "
        "across Single-PT Pure, Narrow Multi-PT, and Broad Composite endpoints (*Broad Hypersensitivity excludes ALS-confounded DYSPNOEA). Intrathecal "
        "tofersen accounts for 100.0% (90/90) of ALS neuro-inflammatory/CSF reports (21.58%; Global ROR 193.75, IC025 +6.20), decomposing into 53.3% "
        "(48/90) Intrinsic CNS Inflammatory/ICP events (ROR 1,115.57; incl. Radiculopathy 10 [0 Radiculitis] and deduplicated Papilloedema/ICP 12), "
        "6.7% CSF WBC/pleocytosis-only, and 40.0% procedural/surveillance-only (Post-LP/CSF protein). ALS stratification unmasks riluzole Neutropenia "
        "(0.86 → 7.64) and amplifies ILD (4.93 → 44.06) and DILI (2.33 → 3.85), while edaravone shows null disproportionality. (B) Deduplicated exact "
        "two-sided Fisher DDI Odds Ratios and Proportion Ratios (zero-event NA rows omitted; colored by BH-FDR q < 0.05 red, nominal p < 0.05 amber, "
        "NS slate): Eda+Ril vs. Eda elevates DILI (OR 3.24, PR 3.21, q = 0.035) alongside baseline riluzole DILI (Ril+Eda vs. Ril OR 1.25 [0.57–2.77], "
        "PR 1.24, q = 0.94), whereas Eda+Ril Fatal (OR 0.37, PR 0.48) and Tof+Ril/Eda Neuro (OR 2.63, PR 2.05) reflect reporting-completeness confounding."
    ),
    "figures/Figure4_ALS_CNS_MPO_and_2D_Structures.png": (
        "Figure 4. RDKit Proxy Pfizer 6-Component CNS MPO Space (Exact Wager Table 1 HBD 0.5/3.5 Breakpoints), Clinical Benchmarks, and Six "
        "Zero-PAINS/Zero-Brenk 2D Hypotheses. (A) TPSA vs. Crippen cLogP mapping eight PubChem-verified clinical ALS benchmarks — highlighting edaravone "
        "(CID 4021; proxy MPO 5.63; RADICAVA ORS §12.3 documents 57% oral bioavailability, 4.5–9 h t1/2, and Phase II UGT/sulfate conjugation; distinct "
        "solid oral FNP122 100 mg/day was negative in ADORE) and riluzole (CID 5070; MPO 5.44) — alongside six untested 2D ligand-based hypotheses "
        "(ALS-OX-1..3 and ALS-GLU-1..3) centered within the Pfizer CNS zone (TPSA 40–90 Å², cLogP ≤ 4.0). (B) Stacked 6-component proxy CNS MPO "
        "breakdown (strict 0–6 scale; dashed threshold at 4.0; cLogD* and pKa* are documented SMARTS-tier proxies) flagging Brenk alerts on ebselen "
        "(heavy_metal Se) and taurursodiol (Sulfonic_acid_2). (C) RDKit rdCoordGen 2D structures of edaravone, riluzole, and ALS-OX-1..3 / ALS-GLU-1..3 "
        "(zero PAINS/Brenk, QED 0.794–0.880, MPO 5.38–5.83; metabolic/structural caveats detailed in Section 3.4)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_SOD1_23WU_Interface_and_Variants\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_SOD1_23WU_Interface_and_Variants.png", 3.30),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_ALS_MultiCohort_Transcriptomics_Subtypes\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_ALS_MultiCohort_Transcriptomics_Subtypes.png", 3.75),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_ALS_FAERS_Safety_and_DDI_Forest\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_ALS_FAERS_Safety_and_DDI_Forest.png", 3.25),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>Figure4_ALS_CNS_MPO_and_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure4_ALS_CNS_MPO_and_2D_Structures.png", 4.70),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def postprocess_html(html: str) -> str:
    # Tag Page 1 metadata header paragraph
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)

    # Tag table titles and footnotes cleanly
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(?:Note:|\*)", lambda m: f'<p class="table-footnote"><em>{m.group(0)[7:]}', html)

    # Tag References ordered list cleanly
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="ref-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Merge Table 3 section-divider subheader rows cleanly into colspan="6"
    html = re.sub(
        r"<tr>\s*<td>(<strong>[^<]+(?:<code>[^<]+</code>[^<]*)*</strong>)</td>\s*<td></td>\s*<td></td>\s*<td></td>\s*<td></td>\s*<td></td>\s*</tr>",
        r'<tr class="subhead-row"><td colspan="6">\1</td></tr>',
        html,
    )

    # Protect CIs, p/q/OR/PR/ROR/IC025/rho, scientific exponents, and Å ranges from ugly mid-token line breaks
    # Strictly operate on text segments OUTSIDE HTML tags (never modifying attributes or data URIs!)
    nowrap_patterns = [
        r"(\b(?:p|q|OR|PR|ROR|IC025|ρ)(?:\s*[=≤<]\s*|\s+)[+−\-]?\d+(?:\.\d+)?(?:\s*×\s*10[⁻−][⁰¹²³⁴⁵⁶⁷⁸⁹]+|×)?)",
        r"(\(\d+(?:,\d+)*(?:\.\d+)?–\d+(?:,\d+)*(?:\.\d+)?\)|\[\d+(?:,\d+)*(?:\.\d+)?–\d+(?:,\d+)*(?:\.\d+)?\])",
        r"((?<!class=\"nw\">)\d+\.\d+\s*×\s*10[⁻−\d⁰¹²³⁴⁵⁶⁷⁸⁹]+|(?<!×\s)10[⁻−][⁰¹²³⁴⁵⁶⁷⁸⁹]+)",
        r"(\d+(?:\.\d+)?(?:–\d+(?:\.\d+)?)?\s*Å²?)",
    ]

    def _apply_outside_tags(src: str, pattern: str) -> str:
        parts = re.split(r"(<[^>]+>)", src)
        for i in range(0, len(parts), 2):
            parts[i] = re.sub(pattern, r'<span class="nw">\1</span>', parts[i])
        return "".join(parts)

    for pat in nowrap_patterns:
        html = _apply_outside_tags(html, pat)

    # Keep short <code> pills and ALL numeric/CI ranges inside <code> non-wrapping while letting long SMILES wrap cleanly
    num_range_re = re.compile(r"^[+−\-]?\d[\d,\.]*(?:[–\-][+−\-]?\d[\d,\.]*)?%?(?:d)?$")
    short_stat_re = re.compile(r"^(?:IC025|OR|PR|ROR|p|q|n)\s*[=≤<]?\s*[+−\-]?\d[\d,\.\s×⁻−⁰¹²³⁴⁵⁶⁷⁸⁹–\-/]*$")

    def wrap_short_code(m):
        inner = m.group(1)
        plain = re.sub(r"<[^>]+>", "", inner).strip()
        if num_range_re.match(plain) or short_stat_re.match(plain):
            return f'<code class="nowrap">{plain}</code>'
        if len(plain) <= 22 and " " not in plain.replace("\u00a0", "") and "/" not in plain:
            return f'<code class="nowrap">{plain}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>(.*?)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.54in 0.54in 0.58in 0.54in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.65pt;
  line-height: 1.38;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.2pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6.0pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.3pt;
  color: #0f172a;
  margin: 9.0pt 0 4.2pt 0;
  padding-bottom: 2.0pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.15pt;
  color: #1e3a8a;
  margin: 7.4pt 0 3.0pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.0pt 0; text-align: justify; hyphens: none; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.38; font-size: 7.85pt; }
p.meta-block a { white-space: nowrap; }
p.table-title { margin: 7.2pt 0 2.4pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 8.0pt; }
p.table-footnote { font-size: 6.85pt; line-height: 1.26; color: #334155; text-align: left; hyphens: none; margin: -4.2pt 0 6.5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 6.5pt 0; }
ul, ol { margin: 2.5pt 0 5.2pt 0; padding-left: 15.0pt; }
li { margin-bottom: 2.4pt; text-align: left; hyphens: none; }
ol.ref-list { font-size: 7.55pt; line-height: 1.28; }
ol.ref-list li { margin-bottom: 1.7pt; }
span.nw { white-space: nowrap; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.95pt;
  background: #f1f5f9;
  padding: 0.3pt 1.0pt;
  border-radius: 1.8pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap, table.tbl td code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  word-break: normal;
}
a { color: #1d4ed8; text-decoration: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.6pt 0 7.6pt 0;
  font-size: 6.55pt;
  line-height: 1.22;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.8pt 3.0pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code, table.tbl th code.nowrap { white-space: normal; overflow-wrap: anywhere; }
table.tbl td {
  padding: 2.4pt 3.0pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl tr.subhead-row {
  break-after: avoid;
  page-break-after: avoid;
}
table.tbl tr.subhead-row td {
  background: #e8eef7 !important;
  color: #0f172a;
  font-weight: 700;
  padding: 3.0pt 4.0pt;
  border-top: 0.8pt solid #94a3b8;
  border-bottom: 0.7pt solid #94a3b8;
  text-align: left;
}

/* Table 1: 7 columns (SOD1 PDB Structural Comparison) */
table.tbl-1 { font-size: 6.15pt; break-inside: avoid; page-break-inside: avoid; }
table.tbl-1 th:nth-child(1) { width: 20.2%; }
table.tbl-1 th:nth-child(2) { width: 11.2%; }
table.tbl-1 th:nth-child(3) { width: 16.0%; }
table.tbl-1 th:nth-child(4) { width: 10.4%; }
table.tbl-1 th:nth-child(5) { width: 8.4%; }
table.tbl-1 th:nth-child(6) { width: 11.5%; }
table.tbl-1 th:nth-child(7) { width: 22.3%; }

/* Table 2: 7 columns (GEO 24-gene Multi-Cohort Transcriptomics) */
table.tbl-2 { font-size: 6.25pt; line-height: 1.15; }
table.tbl-2 th, table.tbl-2 td { padding: 1.85pt 2.6pt; }
table.tbl-2 th:nth-child(1) { width: 19.0%; }
table.tbl-2 th:nth-child(n+2) { width: 13.5%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 6 columns (FAERS & Exact Fisher DDIs) */
table.tbl-3 { font-size: 6.00pt; line-height: 1.24; }
table.tbl-3 code { font-size: 5.80pt; background: transparent; padding: 0; }
table.tbl-3 th:nth-child(1) { width: 15.0%; }
table.tbl-3 th:nth-child(2) { width: 16.0%; }
table.tbl-3 th:nth-child(3) { width: 11.5%; }
table.tbl-3 th:nth-child(4) { width: 19.5%; }
table.tbl-3 th:nth-child(5) { width: 18.0%; }
table.tbl-3 th:nth-child(6) { width: 20.0%; }

/* Table 4: 10 columns (RDKit CNS MPO + SMILES) */
table.tbl-4 { font-size: 5.70pt; line-height: 1.15; }
table.tbl-4 th, table.tbl-4 td { padding: 1.70pt 2.0pt; }
table.tbl-4 code { font-size: 4.95pt; padding: 0.2pt 0.7pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 11.5%; }
table.tbl-4 th:nth-child(2) { width: 13.5%; }
table.tbl-4 th:nth-child(3) { width: 26.5%; }
table.tbl-4 th:nth-child(4) { width: 6.0%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.5%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.0%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 6.4%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.4%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 5.8%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 14.4%; text-align: right; }
table.tbl-4 td:nth-child(n+4) { text-align: right; white-space: nowrap; }

figure.pub-fig {
  margin: 5.5pt 0 7.0pt 0;
  padding: 4.0pt 5.0pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 3.5pt auto; }
figure.pub-fig figcaption { font-size: 6.95pt; line-height: 1.26; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = postprocess_html(body)
    body = inject_figures(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>ALS SOD1 ADORE Tofersen Translational Audit Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
