"""
Convert paper_draft.md to a publication-formatted Microsoft Word document (paper_draft.docx)
with embedded 300 DPI PNG figures, styled clinical tables, and clean academic typography.
"""

import os
import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "paper_draft.md"
DOCX_PATH = BASE_DIR / "paper_draft.docx"


def _set_cell_shading(cell, fill_hex: str):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill_hex)
    tcPr.append(shd)


def _set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for bname, sz, color in [
        ("top", "8", "333333"),
        ("bottom", "8", "333333"),
        ("insideH", "4", "CCCCCC"),
        ("left", "0", "FFFFFF"),
        ("right", "0", "FFFFFF"),
        ("insideV", "0", "FFFFFF"),
    ]:
        b = OxmlElement(f"w:{bname}")
        b.set(qn("w:val"), "single" if sz != "0" else "none")
        b.set(qn("w:sz"), sz)
        b.set(qn("w:space"), "0")
        b.set(qn("w:color"), color)
        borders.append(b)
    tblPr.append(borders)


def _clean_latex_inline(text: str) -> str:
    """Convert common inline LaTeX math tokens to clean Unicode for Word prose/tables."""
    replacements = [
        (r"\\text\{([^}]*)\}", r"\1"),
        (r"\\operatorname\{([^}]*)\}", r"\1"),
        (r"\\mathbf\{([^}]*)\}", r"\1"),
        (r"\\hat\{\\mathbf\{([^}]*)\}\}", r"\1̂"),
        (r"\\Delta", "Δ"),
        (r"\\theta", "θ"),
        (r"\\lambda", "λ"),
        (r"\\sigma", "σ"),
        (r"\\tau", "τ"),
        (r"\\mu", "μ"),
        (r"\\alpha", "α"),
        (r"\\pm", "±"),
        (r"\\times", "×"),
        (r"\\le", "≤"),
        (r"\\ge", "≥"),
        (r"\\to", "→"),
        (r"\\sim", "~"),
        (r"\\cup", "∪"),
        (r"\\in", "∈"),
        (r"\\bmod", "mod"),
        (r"\\dots", "..."),
        (r"\\sum", "Σ"),
        (r"\\min", "min"),
        (r"\\max", "max"),
        (r"\\,", " "),
        (r"\\;", " "),
        (r"\\circ", "°"),
        (r"\\left", ""),
        (r"\\right", ""),
        (r"\\bigl", ""),
        (r"\\bigr", ""),
        (r"\^\{?°\}?", "°"),
    ]
    s = text
    for pat, rep in replacements:
        s = re.sub(pat, rep, s)
    # Remove remaining $ delimiters and curly braces around simple subscripts/superscripts
    s = s.replace("$", "")
    s = re.sub(r"\_\{([^}]+)\}", r"_\1", s)
    s = re.sub(r"\^\{([^}]+)\}", r"^\1", s)
    return s


def _add_formatted_runs(p, text: str, base_size_pt: float = 10.5, base_italic: bool = False):
    """Parse **bold**, *italic*, `code`, and _sub / ^sup tokens into Word runs."""
    text = _clean_latex_inline(text)
    token_re = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)")
    parts = token_re.split(text)

    for part in parts:
        if not part:
            continue
        bold = False
        italic = base_italic
        code = False
        content = part
        if part.startswith("**") and part.endswith("**"):
            bold = True
            content = part[2:-2]
        elif part.startswith("*") and part.endswith("*"):
            italic = True
            content = part[1:-1]
        elif part.startswith("`") and part.endswith("`"):
            code = True
            content = part[1:-1]

        # Handle simple _sub (only when not a snake_case identifier in code)
        if not code:
            sub_re = re.compile(r"([A-Za-zΔθλστμ])_([A-Za-z0-9,%.\-]+)")
            pos = 0
            for m in sub_re.finditer(content):
                if m.start() > pos:
                    r = p.add_run(content[pos:m.start()])
                    r.bold = bold
                    r.italic = italic
                    r.font.size = Pt(base_size_pt)
                r0 = p.add_run(m.group(1))
                r0.bold = bold
                r0.italic = italic
                r0.font.size = Pt(base_size_pt)
                rs = p.add_run(m.group(2))
                rs.bold = bold
                rs.italic = italic
                rs.font.subscript = True
                rs.font.size = Pt(base_size_pt)
                pos = m.end()
            if pos < len(content):
                r = p.add_run(content[pos:])
                r.bold = bold
                r.italic = italic
                r.font.size = Pt(base_size_pt)
        else:
            r = p.add_run(content)
            r.font.name = "Consolas"
            r.font.size = Pt(max(base_size_pt - 1.0, 8.0))
            r.bold = bold


def convert_md_to_docx():
    doc = Document()

    # Page margins (1 inch)
    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    normal = doc.styles["Normal"]
    normal.font.name = "Calibri"
    normal.font.size = Pt(10.5)
    normal.paragraph_format.space_after = Pt(5)
    normal.paragraph_format.line_spacing = 1.15

    lines = MD_PATH.read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()

        if not line.strip() or line.strip() == "---":
            i += 1
            continue

        # Headings
        if line.startswith("# "):
            p = doc.add_heading(level=0)
            r = p.add_run(line[2:].strip())
            r.font.size = Pt(16)
            r.font.color.rgb = RGBColor(0x1B, 0x36, 0x5D)
            i += 1
            continue
        if line.startswith("## "):
            p = doc.add_heading(level=1)
            r = p.add_run(line[3:].strip())
            r.font.size = Pt(13)
            r.font.color.rgb = RGBColor(0x1B, 0x36, 0x5D)
            i += 1
            continue
        if line.startswith("### "):
            p = doc.add_heading(level=2)
            r = p.add_run(line[4:].strip())
            r.font.size = Pt(11.5)
            r.font.color.rgb = RGBColor(0x2C, 0x52, 0x82)
            i += 1
            continue

        # Display math block $$...$$
        if line.strip().startswith("$$") and line.strip().endswith("$$"):
            eq_txt = _clean_latex_inline(line.strip()[2:-2].strip())
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(6)
            r = p.add_run(eq_txt)
            r.font.name = "Cambria Math"
            r.font.size = Pt(10.5)
            r.italic = True
            i += 1
            continue

        # Image ![alt](path)
        img_m = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line.strip())
        if img_m:
            img_rel = img_m.group(2).strip()
            img_path = BASE_DIR / img_rel
            if img_path.exists():
                p_img = doc.add_paragraph()
                p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p_img.paragraph_format.space_before = Pt(6)
                p_img.paragraph_format.space_after = Pt(2)
                p_img.add_run().add_picture(str(img_path), width=Inches(6.4))
            i += 1
            continue

        # Markdown table
        if line.strip().startswith("|") and (i + 1 < len(lines)) and "---" in lines[i + 1]:
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            headers = [c.strip() for c in tbl_lines[0].strip("|").split("|")]
            data_rows = [
                [c.strip() for c in r.strip("|").split("|")]
                for r in tbl_lines[2:]
            ]
            table = doc.add_table(rows=1 + len(data_rows), cols=len(headers))
            table.alignment = WD_TABLE_ALIGNMENT.CENTER
            _set_table_borders(table)

            # Header row
            hdr_cells = table.rows[0].cells
            for c_idx, h_txt in enumerate(headers):
                _set_cell_shading(hdr_cells[c_idx], "D9E2F3")
                p = hdr_cells[c_idx].paragraphs[0]
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER if c_idx > 0 else WD_ALIGN_PARAGRAPH.LEFT
                p.paragraph_format.space_after = Pt(2)
                _add_formatted_runs(p, f"**{h_txt}**", base_size_pt=8.5)

            # Data rows
            for r_idx, r_vals in enumerate(data_rows):
                cells = table.rows[r_idx + 1].cells
                bg = "F7F9FC" if (r_idx % 2 == 1) else "FFFFFF"
                for c_idx in range(min(len(headers), len(r_vals))):
                    _set_cell_shading(cells[c_idx], bg)
                    p = cells[c_idx].paragraphs[0]
                    p.alignment = WD_ALIGN_PARAGRAPH.CENTER if c_idx > 0 else WD_ALIGN_PARAGRAPH.LEFT
                    p.paragraph_format.space_after = Pt(1.5)
                    _add_formatted_runs(p, r_vals[c_idx], base_size_pt=8.3)

            sp = doc.add_paragraph()
            sp.paragraph_format.space_after = Pt(4)
            continue

        # Bullet or numbered list
        if re.match(r"^\s*[-*]\s+", line):
            txt = re.sub(r"^\s*[-*]\s+", "", line)
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(2.5)
            _add_formatted_runs(p, txt, base_size_pt=10.0)
            i += 1
            continue
        if re.match(r"^\s*\d+\.\s+", line):
            txt = re.sub(r"^\s*\d+\.\s+", "", line)
            p = doc.add_paragraph(style="List Number")
            p.paragraph_format.space_after = Pt(2.5)
            _add_formatted_runs(p, txt, base_size_pt=10.0)
            i += 1
            continue

        # Figure caption (*Figure X...*)
        if line.strip().startswith("*Figure ") and line.strip().endswith("*"):
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(8)
            _add_formatted_runs(p, line.strip()[1:-1], base_size_pt=9.0, base_italic=True)
            i += 1
            continue

        # Regular paragraph
        p = doc.add_paragraph()
        _add_formatted_runs(p, line, base_size_pt=10.5)
        i += 1

    doc.save(str(DOCX_PATH))
    print(f"Exported Word manuscript: {DOCX_PATH}")


if __name__ == "__main__":
    convert_md_to_docx()
