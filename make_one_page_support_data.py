"""
One-Page Technical Support Data Sheet Generator (PDF + DOCX)
============================================================
Builds an executive, strictly one-page (8.5 x 11 in) support data document
summarizing the entire TrueBeam Segmented Collimator VMAT study:
  - one_page_support_data.pdf  (exact 1-page vector/300-DPI layout)
  - one_page_support_data.png  (preview verification)
  - one_page_support_data.docx (compact 1-page Word document)
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

BASE_DIR = Path(__file__).resolve().parent


def build_pdf_one_pager():
    """Render an exact 8.5 x 11 inch 1-page publication-grade PDF summary sheet."""
    fig = plt.figure(figsize=(8.5, 11.0), dpi=300, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 8.5)
    ax.set_ylim(0, 11.0)
    ax.axis("off")

    navy = "#1B365D"
    blue = "#2C5282"
    teal = "#1F7A8C"
    red = "#C0392B"
    slate = "#4A5568"
    light_bg = "#F4F7FB"
    border = "#CBD5E0"

    # 1. Header Banner
    ax.add_patch(Rectangle((0, 10.05), 8.5, 0.95, facecolor=navy, edgecolor="none"))
    ax.text(
        0.38, 10.68,
        "Segmented Collimator Optimization for Clinical TrueBeam VMAT",
        color="white", fontsize=14.5, fontweight="bold", va="center",
    )
    ax.text(
        0.38, 10.37,
        "One-Page Technical Support Data Sheet  |  6 MV Millennium 120 MLC  |  Prostate (78 Gy) & Head-and-Neck (70 Gy)",
        color="#D9E2F3", fontsize=8.6, va="center",
    )
    ax.text(
        0.38, 10.17,
        "8 In-House Digital Phantoms (AAPM TG-119 / RTOG Benchmarks)  •  80 Optimized VMAT Plans  •  Standard Clinical TrueBeam AFS Deliverable",
        color="#A8C0E0", fontsize=7.6, va="center",
    )

    # 2. Four KPI Callout Cards
    kpis = [
        ("+18.3% CI  |  -19.3% MU", "1-Arc Seg20 vs. Fixed 0°", "Rectum -16.8% | Cord -25.8%\nAll p ≤ 0.015 (8/8 cases)", navy),
        ("30° Sectors (5–7 Changes)", "Optimal Clinical Pareto Knee", "12 sub-arcs (6–8 merged)\n99.6% max CI | 332 s AFS", teal),
        ("+4.3% CI  |  -10.7% Rectum", "2-Arc Seg30 vs. Clinical 30°/330°", "CI p=0.031 | NT -3.7% (p=0.039)\nRectum reduced in 4/4 Prostate", red),
        ("-25.8% Cord  |  +13.5% CI", "Peak H&N (Nasopharynx)", "Cord Dmax: 20.7 → 15.4 Gy\nParotids: 20.1 → 17.0 Gy", blue),
    ]
    card_w = 1.86
    gap = 0.10
    x0 = 0.38
    y_card = 9.02
    for i, (big, sub, det, col) in enumerate(kpis):
        cx = x0 + i * (card_w + gap)
        ax.add_patch(FancyBboxPatch((cx, y_card), card_w, 0.88, boxstyle="round,pad=0.02,rounding_size=0.06",
                                    facecolor=light_bg, edgecolor=col, linewidth=1.1))
        ax.add_patch(Rectangle((cx, y_card + 0.83), card_w, 0.05, facecolor=col, edgecolor="none"))
        ax.text(cx + card_w / 2, y_card + 0.65, big, color=col, fontsize=8.8, fontweight="bold", ha="center", va="center")
        ax.text(cx + card_w / 2, y_card + 0.45, sub, color="#1A202C", fontsize=7.1, fontweight="bold", ha="center", va="center")
        ax.text(cx + card_w / 2, y_card + 0.19, det, color=slate, fontsize=6.6, ha="center", va="center", linespacing=1.25)

    # Helper to draw clean compact tables
    def draw_table(x_left, y_top, col_widths, headers, rows, row_h=0.22, hdr_h=0.26, font_sz=6.9, bold_rows=None):
        bold_rows = bold_rows or set()
        total_w = sum(col_widths)
        # Header
        ax.add_patch(Rectangle((x_left, y_top - hdr_h), total_w, hdr_h, facecolor=navy, edgecolor="none"))
        cx = x_left
        for w, htxt in zip(col_widths, headers):
            ax.text(cx + w / 2, y_top - hdr_h / 2, htxt, color="white", fontsize=font_sz, fontweight="bold",
                    ha="center", va="center")
            cx += w
        # Rows
        cur_y = y_top - hdr_h
        for r_i, rvals in enumerate(rows):
            bg = "#EBF2FA" if r_i in bold_rows else ("#F8FAFC" if r_i % 2 == 1 else "white")
            ax.add_patch(Rectangle((x_left, cur_y - row_h), total_w, row_h, facecolor=bg, edgecolor=border, linewidth=0.35))
            cx = x_left
            for c_i, (w, val) in enumerate(zip(col_widths, rvals)):
                ha = "left" if c_i == 0 else "center"
                tx = (cx + 0.05) if c_i == 0 else (cx + w / 2)
                fw = "bold" if (r_i in bold_rows or c_i == 0) else "normal"
                col_t = navy if r_i in bold_rows else "#1A202C"
                ax.text(tx, cur_y - row_h / 2, val, color=col_t, fontsize=font_sz, fontweight=fw, ha=ha, va="center")
                cx += w
            cur_y -= row_h
        return cur_y

    # 3. Section 1: Single-Arc & Two-Arc Dosimetric Summary Table
    ax.text(0.38, 8.78, "1. PROSTATE & HEAD-AND-NECK DOSIMETRIC SUMMARY (Normalized to PTV D95% = 100% Rx)",
            color=navy, fontsize=8.8, fontweight="bold", va="center")
    ax.plot([0.38, 8.12], [8.68, 8.68], color=navy, lw=0.8)

    t1_headers = ["Site / Strategy", "Arcs / Fields", "Paddick CI", "HI", "NT Dmean", "Primary OAR Sparing", "MU / fx", "AFS Time"]
    t1_widths = [1.58, 0.80, 0.68, 0.56, 0.68, 2.08, 0.64, 0.72]
    t1_rows = [
        ["Prostate: 1Arc_Coll0", "1 / 1", "0.652", "0.336", "9.11 Gy", "Rect 11.01 Gy (V50 4.1%) | Blad 15.66 Gy", "4027", "403 s"],
        ["Prostate: 1Arc_Coll30", "1 / 1", "0.751", "0.300", "8.75 Gy", "Rect 9.67 Gy (V50 2.6%) | Blad 13.74 Gy", "3300", "330 s"],
        ["Prostate: Seg20_OptColl", "1 / 18", "0.768", "0.283", "8.64 Gy", "Rect 9.16 Gy (V50 2.3%) | Blad 13.61 Gy", "3199", "391 s"],
        ["Prostate: 2Arc_Fixed30_330", "2 / 2", "0.774", "0.294", "8.63 Gy", "Rect 9.24 Gy | Blad 13.15 Gy", "4496", "456 s"],
        ["Prostate: 2Arc_Seg30_OptColl", "2 / 24", "0.809*", "0.268", "8.47 Gy*", "Rect 8.25 Gy (-10.7%) | Blad 12.89 Gy", "4332", "526 s†"],
        ["H&N: 1Arc_Coll0", "1 / 1", "0.578", "0.473", "13.96 Gy", "Cord 25.87 Gy | Parotid 19.1 / 14.8 Gy", "3501", "350 s"],
        ["H&N: 1Arc_Coll30", "1 / 1", "0.673", "0.410", "12.97 Gy", "Cord 20.09 Gy | Parotid 15.6 / 12.6 Gy", "2867", "287 s"],
        ["H&N: Seg20_OptColl", "1 / 18", "0.688", "0.392", "12.40 Gy", "Cord 19.20 Gy | Par 16.0 / 11.9 Gy", "2873", "371 s"],
        ["H&N: 2Arc_Fixed30_330", "2 / 2", "0.692", "0.404", "12.61 Gy", "Cord 18.86 Gy | Par 15.3 / 11.8 Gy", "3904", "397 s"],
        ["H&N: 2Arc_Seg30_OptColl", "2 / 24", "0.720*", "0.369", "11.98 Gy*", "Cord 18.90 (NPC 15.4) | Par 14.9 / 11.3", "3894", "494 s†"],
    ]
    y_after_t1 = draw_table(0.38, 8.62, t1_widths, t1_headers, t1_rows, row_h=0.215, hdr_h=0.25, font_sz=6.6, bold_rows={2, 4, 7, 9})
    ax.text(0.38, y_after_t1 - 0.11,
            "*Statistically significant vs. clinical 2Arc_Fixed30_330 across all 8 cases: CI +4.3% (p_t=0.031, p_w=0.039), NT Dmean -3.7% (p_w=0.039).  †Plateau-merged AFS time.",
            color=slate, fontsize=6.4, style="italic", va="center")

    # 4. Section 2 (Left): Sector-Width Granularity & Frequency Table + Section 2 (Right): Embedded Mini Pareto Chart
    y_sec2 = y_after_t1 - 0.34
    ax.text(0.38, y_sec2, "2. OPTIMAL SECTOR WIDTH (10°–60°) & CHANGE FREQUENCY (Controlled 36-CP Sweep, n=4)",
            color=navy, fontsize=8.8, fontweight="bold", va="center")
    ax.plot([0.38, 8.12], [y_sec2 - 0.09, y_sec2 - 0.09], color=navy, lw=0.8)

    t2_headers = ["Width", "Arcs", "Chg", "All CI", "Pr Rect", "HN Cord", "AFS (Unm/Mrg)"]
    t2_widths = [0.54, 0.44, 0.44, 0.48, 0.60, 0.62, 0.90]
    t2_rows = [
        ["10°", "36", "15.5", "0.739", "6.06 Gy", "20.05 Gy", "413 / 365 s"],
        ["20°", "18", "9.3", "0.745", "6.02 Gy", "19.26 Gy", "357 / 338 s"],
        ["30° ★", "12", "7.0", "0.742", "6.00 Gy", "19.66 Gy", "332 / 322 s"],
        ["45°", "8", "5.3", "0.739", "5.82 Gy", "19.86 Gy", "321 / 317 s"],
        ["60°", "6", "4.3", "0.704", "5.91 Gy", "22.28 Gy", "335 / 333 s"],
        ["Fix 30°", "1", "0.0", "0.695", "6.94 Gy", "22.40 Gy", "304 / 304 s"],
    ]
    y_after_t2 = draw_table(0.38, y_sec2 - 0.15, t2_widths, t2_headers, t2_rows, row_h=0.22, hdr_h=0.25, font_sz=6.5, bold_rows={2})

    # Compact takeaway box directly under Table 2
    ax.add_patch(FancyBboxPatch((0.38, y_after_t2 - 0.62), 4.02, 0.54, boxstyle="round,pad=0.02,rounding_size=0.05",
                                facecolor="#EDF7F6", edgecolor=teal, linewidth=0.9))
    ax.text(0.46, y_after_t2 - 0.18, "Recommended Collimator Update Policy:", color=teal, fontsize=6.9, fontweight="bold", va="center")
    ax.text(0.46, y_after_t2 - 0.42,
            "• General Sweet Spot: 30° sectors (12 sub-arcs; 5–7 actual changes ≥10°).\n"
            "• Complex H&N: 20° (peak cord sparing) | Prostate: 45° (zero time penalty).\n"
            "• Avoid 10° (+56 s overhead, no gain) and 60° (H&N cliff: CI 0.619→0.555).",
            color="#1A202C", fontsize=6.2, va="center", linespacing=1.25)

    # Embedded Mini Pareto Plot on Right side of Section 2 (clear margins from Table 2 and Section 3)
    ax_p = fig.add_axes([0.615, (y_after_t2 - 0.30) / 11.0, 0.338, 1.78 / 11.0])
    df_sw = pd.read_csv(BASE_DIR / "sector_width_sweep.csv")
    w_ord = [10, 20, 30, 45, 60, 358]
    g_sw = df_sw.groupby("Sector_Width_deg").mean(numeric_only=True).reindex(w_ord)
    cols_p = ["#8e44ad", "#c0392b", "#1f7a8c", "#d35400", "#2980b9", "#555555"]
    for i, wd in enumerate(w_ord):
        tu = g_sw.loc[wd, "AFS_Unmerged_sec"]
        ci = g_sw.loc[wd, "CI_Paddick"]
        lbl = f"{wd}°" if wd < 358 else "Fix 30°"
        ax_p.scatter(tu, ci, s=45, color=cols_p[i], zorder=4)
        dx, dy = (4, 3) if wd not in (30, 45) else (4, -9 if wd == 45 else 3)
        ax_p.annotate(lbl, (tu, ci), xytext=(dx, dy), textcoords="offset points",
                      fontsize=6.8, fontweight="bold", color=cols_p[i])
    ax_p.set_title("Pareto Frontier: CI vs. TrueBeam AFS Time", fontsize=7.6, fontweight="bold", color=navy, pad=4)
    ax_p.set_xlabel("AFS Delivery Time (s)", fontsize=6.8)
    ax_p.set_ylabel("Mean Paddick CI", fontsize=6.8)
    ax_p.set_xlim(295, 435)
    ax_p.set_ylim(0.688, 0.752)
    ax_p.tick_params(labelsize=6.5)
    ax_p.grid(alpha=0.25)
    ax_p.spines["top"].set_visible(False)
    ax_p.spines["right"].set_visible(False)

    # 5. Section 3: Clinical Workflow, Physics Guardrails & Exported TrueBeam Artifacts
    y_sec3 = y_after_t2 - 0.85
    ax.text(0.38, y_sec3, "3. CLINICAL TRUEBEAM IMPLEMENTATION, ALGORITHMIC GUARDRAILS & DATA ARTIFACTS",
            color=navy, fontsize=8.8, fontweight="bold", va="center")
    ax.plot([0.38, 8.12], [y_sec3 - 0.09, y_sec3 - 0.09], color=navy, lw=0.8)

    # Two side-by-side info boxes
    box_h = 1.62
    y_box = y_sec3 - 0.16 - box_h
    ax.add_patch(FancyBboxPatch((0.38, y_box), 3.75, box_h, boxstyle="round,pad=0.02,rounding_size=0.05",
                                facecolor=light_bg, edgecolor=border, linewidth=0.8))
    ax.text(0.48, y_box + box_h - 0.18, "Clinical TrueBeam Delivery & Physics Rules", color=navy, fontsize=7.5, fontweight="bold", va="center")
    ax.text(0.48, y_box + box_h - 0.34,
            "• 100% Standard Clinical Mode: Uses contiguous static-collimator\n"
            "  RapidArc sub-arcs delivered via Auto-Field Sequencing (AFS);\n"
            "  no Developer Mode XML or hardware modification required.\n"
            "• Oblique-Angle Floor (≥15°): Prevents coplanar 0° interleaf-\n"
            "  leakage stacking on vertically elongated nodal chains.\n"
            "• Complementary 2-Arc Rule (≥25°): Arc 2 CCW maintains ≥25°\n"
            "  separation from Arc 1 CW per sector for orthogonal leaf sampling.\n"
            "• Plateau Merging: Merging consecutive sectors with |Δθc| < 10°\n"
            "  cuts sub-arc count to 6–8 fields/arc while preserving 100% trajectory.",
            color="#1A202C", fontsize=6.5, va="top", linespacing=1.28)

    ax.add_patch(FancyBboxPatch((4.33, y_box), 3.79, box_h, boxstyle="round,pad=0.02,rounding_size=0.05",
                                facecolor=light_bg, edgecolor=border, linewidth=0.8))
    ax.text(4.43, y_box + box_h - 0.18, "Reproducible Dataset & Clinical Machine Exports", color=navy, fontsize=7.5, fontweight="bold", va="center")
    ax.text(4.43, y_box + box_h - 0.34,
            "• Cohort: 4 Prostate (Simple, SV, PelvicNodes, AsymSV; 57–242 cc)\n"
            "  + 4 H&N (Oropharynx, Nasopharynx, Larynx, Tonsil; 116–231 cc).\n"
            "• Machine Files: 176 Varian Millennium 120 .mlc files (File Rev H,\n"
            "  2° CP spacing, ≤2.5 cm/s leaf speed, ≤14.5 cm carriage span),\n"
            "  32 DICOM-RT Plan (.dcm) files, & 8 TrueBeam DevMode (.xml) files.\n"
            "• Visual Evidence: 7 publication figures (300 DPI) + 4 HD .mov\n"
            "  side-by-side MLC comparison animations (0° & 30° vs. Seg20).\n"
            "• Key Citations: Otto 2008; Zhang 2010; Bortfeld 1994; Ezzell 2009\n"
            "  (AAPM TG-119); Lawton 2009; Brouwer 2015; Marks 2010 (QUANTEC).",
            color="#1A202C", fontsize=6.5, va="top", linespacing=1.28)

    # Footer
    ax.plot([0.38, 8.12], [0.46, 0.46], color=border, lw=0.7)
    ax.text(0.38, 0.30,
            "GitHub: https://github.com/longhuangut-oss/Truebeam-Vamat-collimator-optimization-study",
            color=blue, fontsize=6.4, fontweight="bold", va="center")
    ax.text(8.12, 0.30,
            "Page 1 of 1  |  TrueBeam VMAT Study",
            color=slate, fontsize=6.4, ha="right", va="center")

    pdf_path = BASE_DIR / "one_page_support_data.pdf"
    png_path = BASE_DIR / "one_page_support_data.png"
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=200)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


def _set_cell_bg(cell, fill_hex: str):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill_hex)
    tcPr.append(shd)


def _set_compact_borders(table):
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for bname, sz, color in [
        ("top", "6", "1B365D"), ("bottom", "6", "1B365D"),
        ("insideH", "3", "CBD5E0"), ("left", "0", "FFFFFF"),
        ("right", "0", "FFFFFF"), ("insideV", "0", "FFFFFF"),
    ]:
        b = OxmlElement(f"w:{bname}")
        b.set(qn("w:val"), "single" if sz != "0" else "none")
        b.set(qn("w:sz"), sz)
        b.set(qn("w:space"), "0")
        b.set(qn("w:color"), color)
        borders.append(b)
    tblPr.append(borders)


def build_docx_one_pager():
    """Build a compact, strictly 1-page Word version (one_page_support_data.docx)."""
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.42)
        sec.bottom_margin = Inches(0.42)
        sec.left_margin = Inches(0.50)
        sec.right_margin = Inches(0.50)

    normal = doc.styles["Normal"]
    normal.font.name = "Calibri"
    normal.font.size = Pt(8.5)
    normal.paragraph_format.space_after = Pt(2)
    normal.paragraph_format.line_spacing = 1.05

    # Title
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(1)
    r = p.add_run("Segmented Collimator Optimization for Clinical TrueBeam VMAT — One-Page Support Data Sheet")
    r.bold = True; r.font.size = Pt(12.5); r.font.color.rgb = RGBColor(0x1B, 0x36, 0x5D)

    p2 = doc.add_paragraph()
    p2.paragraph_format.space_after = Pt(4)
    r2 = p2.add_run("6 MV TrueBeam Millennium 120 MLC  |  8 In-House Digital Phantoms (4 Prostate 78 Gy, 4 H&N 70 Gy; AAPM TG-119 / RTOG)  |  80 Plans  |  Standard Clinical AFS Deliverable")
    r2.italic = True; r2.font.size = Pt(8.0); r2.font.color.rgb = RGBColor(0x4A, 0x55, 0x68)

    # KPI Banner Table (4 cols)
    kt = doc.add_table(rows=1, cols=4)
    kt.alignment = WD_TABLE_ALIGNMENT.CENTER
    kpi_items = [
        ("+18.3% CI | -19.3% MU", "1-Arc Seg20 vs. Fixed 0°\nRectum -16.8% | Cord -25.8%"),
        ("30° Sectors (5–7 Chg)", "Optimal Clinical Pareto Knee\n12 sub-arcs (6–8 merged) | 332s"),
        ("+4.3% CI | -10.7% Rect", "2-Arc Seg30 vs. Clinical 30°/330°\nCI p=0.031 | NT -3.7% (p=0.039)"),
        ("-25.8% Cord | +13.5% CI", "Peak Concave H&N (Nasopharynx)\nCord 20.7→15.4 Gy | Par 20.1→17.0"),
    ]
    for c_i, (head, body) in enumerate(kpi_items):
        cell = kt.rows[0].cells[c_i]
        _set_cell_bg(cell, "EBF2FA")
        cp = cell.paragraphs[0]
        cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        cp.paragraph_format.space_after = Pt(1)
        rh = cp.add_run(head + "\n")
        rh.bold = True; rh.font.size = Pt(8.5); rh.font.color.rgb = RGBColor(0x1B, 0x36, 0x5D)
        rb = cp.add_run(body)
        rb.font.size = Pt(7.2)

    def add_section_hdr(title):
        ps = doc.add_paragraph()
        ps.paragraph_format.space_before = Pt(5)
        ps.paragraph_format.space_after = Pt(2)
        rs = ps.add_run(title)
        rs.bold = True; rs.font.size = Pt(9.2); rs.font.color.rgb = RGBColor(0x1B, 0x36, 0x5D)

    def add_data_table(headers, rows, bold_rows=None):
        bold_rows = bold_rows or set()
        tb = doc.add_table(rows=1 + len(rows), cols=len(headers))
        tb.alignment = WD_TABLE_ALIGNMENT.CENTER
        _set_compact_borders(tb)
        for c_i, h in enumerate(headers):
            cell = tb.rows[0].cells[c_i]
            _set_cell_bg(cell, "1B365D")
            cp = cell.paragraphs[0]
            cp.alignment = WD_ALIGN_PARAGRAPH.LEFT if c_i == 0 else WD_ALIGN_PARAGRAPH.CENTER
            cp.paragraph_format.space_after = Pt(1)
            r = cp.add_run(h)
            r.bold = True; r.font.size = Pt(7.4); r.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
        for r_i, rvals in enumerate(rows):
            bg = "EBF2FA" if r_i in bold_rows else ("F8FAFC" if r_i % 2 == 1 else "FFFFFF")
            for c_i, v in enumerate(rvals):
                cell = tb.rows[r_i + 1].cells[c_i]
                _set_cell_bg(cell, bg)
                cp = cell.paragraphs[0]
                cp.alignment = WD_ALIGN_PARAGRAPH.LEFT if c_i == 0 else WD_ALIGN_PARAGRAPH.CENTER
                cp.paragraph_format.space_after = Pt(0.5)
                r = cp.add_run(v)
                r.bold = (r_i in bold_rows or c_i == 0)
                r.font.size = Pt(7.3)

    add_section_hdr("1. Prostate & Head-and-Neck Dosimetric Summary (Normalized to PTV D95% = 100% Rx)")
    add_data_table(
        ["Site / Strategy", "Arcs/Flds", "CI", "HI", "NT Dmean", "Primary OAR Sparing", "MU/fx", "AFS Time"],
        [
            ["Prostate: 1Arc_Coll0", "1 / 1", "0.652", "0.336", "9.11 Gy", "Rect 11.01 Gy (V50 4.1%) | Blad 15.66 Gy", "4027", "403 s"],
            ["Prostate: 1Arc_Coll30", "1 / 1", "0.751", "0.300", "8.75 Gy", "Rect 9.67 Gy (V50 2.6%) | Blad 13.74 Gy", "3300", "330 s"],
            ["Prostate: Seg20_OptColl", "1 / 18", "0.768", "0.283", "8.64 Gy", "Rect 9.16 Gy (V50 2.3%) | Blad 13.61 Gy", "3199", "391 s"],
            ["Prostate: 2Arc_Fixed30_330", "2 / 2", "0.774", "0.294", "8.63 Gy", "Rect 9.24 Gy | Blad 13.15 Gy", "4496", "456 s"],
            ["Prostate: 2Arc_Seg30_OptColl", "2 / 24", "0.809*", "0.268", "8.47 Gy*", "Rect 8.25 Gy (-10.7%) | Blad 12.89 Gy", "4332", "526 s†"],
            ["H&N: 1Arc_Coll0", "1 / 1", "0.578", "0.473", "13.96 Gy", "Cord 25.87 Gy | Parotid 19.1 / 14.8 Gy", "3501", "350 s"],
            ["H&N: 1Arc_Coll30", "1 / 1", "0.673", "0.410", "12.97 Gy", "Cord 20.09 Gy | Parotid 15.6 / 12.6 Gy", "2867", "287 s"],
            ["H&N: Seg20_OptColl", "1 / 18", "0.688", "0.392", "12.40 Gy", "Cord 19.20 Gy (Dmean 6.4) | Par 16.0/11.9", "2873", "371 s"],
            ["H&N: 2Arc_Fixed30_330", "2 / 2", "0.692", "0.404", "12.61 Gy", "Cord 18.86 Gy | Parotid 15.3 / 11.8 Gy", "3904", "397 s"],
            ["H&N: 2Arc_Seg30_OptColl", "2 / 24", "0.720*", "0.369", "11.98 Gy*", "Cord 18.90 (NPC 15.4) | Par 14.9/11.3 Gy", "3894", "494 s†"],
        ],
        bold_rows={2, 4, 7, 9},
    )

    add_section_hdr("2. Sector-Width Granularity (10°–60°) & True Collimator Change Frequency (36-CP Controlled Sweep, n=4)")
    add_data_table(
        ["Sector Width", "Nominal Sub-Arcs", "Actual Changes (≥10°)", "Merged Fields", "All-Case CI", "Prostate Rectum", "H&N Cord Dmax", "AFS Time (Unm/Mrg)"],
        [
            ["10°", "36", "15.5", "16.5", "0.739", "6.06 Gy", "20.05 Gy", "413 / 365 s"],
            ["20°", "18", "9.3", "10.3", "0.745", "6.02 Gy", "19.26 Gy", "357 / 338 s"],
            ["30° (Sweet Spot)", "12", "7.0", "8.0", "0.742", "6.00 Gy", "19.66 Gy", "332 / 322 s"],
            ["45° (Prostate Opt)", "8", "5.3", "6.3", "0.739", "5.82 Gy", "19.86 Gy", "321 / 317 s"],
            ["60° (H&N Cliff)", "6", "4.3", "5.3", "0.704", "5.91 Gy", "22.28 Gy", "335 / 333 s"],
            ["Fixed 30°", "1", "0.0", "1.0", "0.695", "6.94 Gy", "22.40 Gy", "304 / 304 s"],
        ],
        bold_rows={2},
    )

    add_section_hdr("3. Clinical TrueBeam Feasibility, Guardrails & Reproducible Deliverables")
    bullets = [
        "Standard Clinical Delivery: 100% compatible with clinical Varian TrueBeam + Auto-Field Sequencing (AFS); no Developer Mode XML or hardware changes required.",
        "Algorithmic Guardrails: Enforce ≥15° oblique-angle floor (prevents coplanar 0° interleaf-leakage stacking on vertical nodal chains) and ≥25° Arc 1–Arc 2 complementary separation in two-arc plans; plateau merging (|Δθc|<10°) trims delivery to 6–8 sub-arcs/arc.",
        "Exported Machine & Study Files: 176 Varian Millennium 120 .mlc files (File Rev H, 2° CP spacing, ≤2.5 cm/s leaf speed), 32 DICOM-RT Plans (.dcm), 8 TrueBeam Developer Mode XMLs, 7 publication figures (300 DPI), and 4 HD side-by-side .mov MLC comparison animations.",
        "Repository & Benchmarks: https://github.com/longhuangut-oss/Truebeam-Vamat-collimator-optimization-study  |  Benchmarks: AAPM TG-119 (Ezzell 2009), RTOG (Lawton 2009), H&N OAR Consensus (Brouwer 2015), QUANTEC (Marks 2010).",
    ]
    for b in bullets:
        pb = doc.add_paragraph()
        pb.paragraph_format.space_after = Pt(1.5)
        pb.paragraph_format.left_indent = Inches(0.15)
        rb = pb.add_run("• " + b)
        rb.font.size = Pt(7.8)

    out_docx = BASE_DIR / "one_page_support_data.docx"
    doc.save(str(out_docx))
    print(f"Saved {out_docx}")


if __name__ == "__main__":
    build_pdf_one_pager()
    build_docx_one_pager()
