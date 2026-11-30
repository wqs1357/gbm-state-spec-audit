# -*- coding: utf-8 -*-
"""manuscript_v1.md -> DOCX（学术论文规范：A4/2.5cm、五号宋体、1.5 倍行距、三线表、图注同页）。"""
import os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

MD = "manuscript_v1.md"
OUT = "manuscript_protocol_v2.docx"
FIGD = "figures_v2"
FIGS = {"1": "fig1_design_180mm.png", "2": "fig2_spec_curve_180mm.png", "3": "fig3_method_layer_180mm.png",
        "4": "fig4_transmission_180mm.png", "5": "fig5_merged_180mm.png", "6": "fig6_transfer_180mm.png",
        "S1": "figS1_sct_coverage_90mm.png",
        "S2": "figS2_modes_90mm.png", "S3": "figS3_yardsticks_90mm.png"}
TITLE = "A specification audit protocol for glioblastoma-state signature scoring: eight answers from one Methods sentence"
AUTHOR = "Qingsong Wang"
AFFIL = "1 Guangdong Provincial Key Laboratory of Traditional Chinese Medicine, Guangzhou, China   |   2 Institute of Traditional Chinese Medicine, Jinan University, Guangzhou, China"

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, m, Cm(2.5))


def set_font(run, zh="宋体", en="Times New Roman", size=10.5, bold=False, color=None):
    run.font.name = en
    run.font.size = Pt(size)
    run.font.bold = bold
    if color:
        run.font.color.rgb = color
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts"); rpr.append(rf)
    rf.set(qn("w:eastAsia"), zh)
    rf.set(qn("w:ascii"), en)
    rf.set(qn("w:hAnsi"), en)


def style_para(p, size=10.5, align=WD_ALIGN_PARAGRAPH.JUSTIFY, indent=True, spacing=1.5, before=0, after=0):
    pf = p.paragraph_format
    pf.alignment = align
    pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    pf.line_spacing = spacing
    if indent:
        pf.first_line_indent = Pt(size * 2)


def rich(p, text, size, zh_default="宋体"):
    segs = re.split(r"(`[^`]*`|\*\*[^*]*\*\*)", text)
    for s in segs:
        if not s:
            continue
        bold = s.startswith("**") and s.endswith("**")
        mono = s.startswith("`") and s.endswith("`")
        core = s[2:-2] if bold else (s[1:-1] if mono else s)
        r = p.add_run(core)
        set_font(r, zh=("黑体" if bold else zh_default), en=("Consolas" if mono else "Times New Roman"),
                 size=size, bold=bold)


def body(text, size=10.5):
    p = doc.add_paragraph(); style_para(p, size); rich(p, text, size)


def heading(text, level=1):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(12 if level == 1 else 6)
    pf.space_after = Pt(6 if level == 1 else 3)
    pf.line_spacing = 1.0
    pf.keep_with_next = True
    r = p.add_run(text)
    set_font(r, zh="黑体", en="Times New Roman", size=12 if level == 1 else 10.5, bold=True)


def caption(text, size=9):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pf.line_spacing = 1.0
    pf.space_before = Pt(4); pf.space_after = Pt(4)
    rich(p, text, size)


def set_row_flags(row, header=False):
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:cantSplit"))
    if header:
        trPr.append(OxmlElement("w:tblHeader"))


def border(cell, edge, sz):
    tcPr = cell._tc.get_or_add_tcPr()
    b = tcPr.find(qn("w:tcBorders"))
    if b is None:
        b = OxmlElement("w:tcBorders"); tcPr.append(b)
    e = OxmlElement("w:%s" % edge)
    e.set(qn("w:val"), "single"); e.set(qn("w:sz"), str(sz)); e.set(qn("w:color"), "000000")
    b.append(e)


def emit_table(rows):
    n = max(len(r) for r in rows)
    rows = [r + [""] * (n - len(r)) for r in rows]
    t = doc.add_table(rows=len(rows), cols=n)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        set_row_flags(t.rows[i], header=(i == 0))
        for j, val in enumerate(row):
            c = t.cell(i, j)
            p = c.paragraphs[0]
            pf = p.paragraph_format
            pf.line_spacing = 1.0
            pf.space_before = Pt(2); pf.space_after = Pt(2)
            pf.first_line_indent = Pt(0); pf.left_indent = Pt(0); pf.right_indent = Pt(0)
            pf.alignment = (WD_ALIGN_PARAGRAPH.CENTER if i == 0 else
                            (WD_ALIGN_PARAGRAPH.RIGHT if re.match(r"[−+-]?\d", val or "x") else WD_ALIGN_PARAGRAPH.LEFT))
            r = p.add_run((val or "").replace("**", ""))
            set_font(r, size=9, bold=(i == 0))
            if i == 0:
                border(c, "top", 12); border(c, "bottom", 6)
            if i == len(rows) - 1:
                border(c, "bottom", 12)


def emit_block(block_lines, table_caption_first=True):
    """一个表块：首行题注 → 管道表 → 其余为表注。"""
    cap = None
    rows, notes = [], []
    for ln in block_lines:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
                continue
            rows.append(cells)
        elif s.startswith("**Table") and cap is None:
            cap = s
        else:
            notes.append(s)
    if cap:
        caption(cap)
    if rows:
        emit_table(rows)
    for nt in notes:
        caption(nt)


def picture(fname, maxw_cm=16.0, maxh_cm=12.5):
    path = os.path.join(FIGD, fname)
    w, h = Image.open(path).size
    ratio = h / w
    w_cm = maxw_cm
    if w_cm * ratio > maxh_cm:
        w_cm = maxh_cm / ratio
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6)
    p.paragraph_format.space_after = Pt(2)
    p.add_run().add_picture(path, width=Cm(w_cm))


def formula(latex):
    ok = True
    try:
        fig = plt.figure(figsize=(4.6, 0.75), dpi=300)
        fig.text(0.5, 0.5, "$%s$" % latex, ha="center", va="center", fontsize=13)
        fig.savefig("_fml.png", dpi=300, facecolor="white")
        plt.close(fig)
    except Exception:
        ok = False
        try:
            plt.close("all")
        except Exception:
            pass
    if ok:
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(4)
        p.paragraph_format.space_after = Pt(4)
        p.add_run().add_picture("_fml.png", width=Cm(9.0))
    else:
        t = latex
        for a, b in [("\\bigl[", "["), ("\\bigr]", "]"), ("\\hat\\theta", "θ"), ("\\theta", "θ"),
                     ("\\overline{r}", "r̄"), ("\\mathrm{", ""), ("\\tfrac", "\\frac"),
                     ("\\,", " "), ("\\;", " "), ("\\cdot", "·"), ("\\]", " "), ("\\[", " ")]:
            t = t.replace(a, b)
        t = re.sub(r"\\(left|right|big|Big)", "", t).replace("\\", "")
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(4)
        p.paragraph_format.space_after = Pt(4)
        set_font(p.add_run(t.strip()), size=10.5)


raw = open(MD, encoding="utf-8").read()

# ---------------- 题名区 ----------------
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(18)
set_font(p.add_run(TITLE), zh="黑体", size=18, bold=True)

p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(4)
set_font(p.add_run(AUTHOR), zh="楷体", size=12)

p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(2)
set_font(p.add_run(AFFIL), zh="宋体", size=9)

p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(2)
set_font(p.add_run("Correspondence: Qingsong Wang, Institute of Traditional Chinese Medicine, Jinan University   ·   E-mail: [to be completed]   ·   ORCID iD: [to be completed]   ·   Article type: Problem solving protocol"), size=9)

# ---------------- 摘要 ----------------
heading("Abstract", 1)
abs_txt = raw.split("## Abstract")[1].split("## 1.")[0].strip()
for line in [l for l in abs_txt.split("\n") if l.strip() and l.strip() != "---"]:
    p = doc.add_paragraph(); style_para(p, 9, indent=False); rich(p, line, 9, zh_default="仿宋")

p = doc.add_paragraph(); style_para(p, 9, indent=False)
set_font(p.add_run("Keywords: "), zh="黑体", size=9, bold=True)
set_font(p.add_run("single-cell RNA sequencing; glioblastoma cellular states; gene-set scoring; "
                   "specification analysis; reproducibility; Methods reporting"), zh="仿宋", size=9)

# ---------------- Graphical abstract ----------------
heading("Graphical abstract", 1)
picture("ga_127x50.png", maxw_cm=12.7, maxh_cm=5.2)
caption("127 × 50 mm (5:2), supplied also as TIF (600 dpi) and EPS. No caption in the file itself, as required by the journal.")

# ---------------- 正文 ----------------
core = raw.split("## 1. Introduction")[1].split("## References")[0]
heading("1. Introduction", 1)
lines = core.split("\n")
buf_rows = []
i = 0
while i < len(lines):
    s = lines[i].strip()
    if s.startswith("|"):
        buf_rows.append(s); i += 1; continue
    if buf_rows:
        emit_table([r.strip("|").split("|") for r in buf_rows]); buf_rows = []
    if not s or s == "---":
        i += 1; continue
    if s.startswith("### "):
        heading(s[4:], 2)
    elif s.startswith("## "):
        heading(s[3:].strip(), 1)
    elif s.startswith("\\["):
        eq = s
        while "\\]" not in eq:
            i += 1; eq += lines[i].strip()
        formula(eq.replace("\\[", "").replace("\\]", "").strip().rstrip(","))
    elif s.startswith("```"):
        i += 1
        while i < len(lines) and not lines[i].strip().startswith("```"):
            p = doc.add_paragraph(); style_para(p, 9, indent=False, spacing=1.0)
            set_font(p.add_run(lines[i].rstrip()), en="Consolas", size=9)
            i += 1
    else:
        body(s)
    i += 1
if buf_rows:
    emit_table([r.strip("|").split("|") for r in buf_rows])

# ---------------- 参考文献 ----------------
heading("References", 1)
refs = raw.split("## References")[1].split("## Key Points")[0]
for line in [l.strip() for l in refs.split("\n") if l.strip() and l.strip() != "---"]:
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.line_spacing = 1.0
    pf.space_after = Pt(2)
    pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    pf.left_indent = Pt(21); pf.first_line_indent = Pt(-21)
    set_font(p.add_run(line), size=9)

# ---------------- Key Points ----------------
kp = raw.split("## Key Points")[1].split("## Tables")[0]
heading("Key Points", 1)
for line in [l.strip() for l in kp.split("\n") if l.strip() and l.strip() != "---"]:
    p = doc.add_paragraph()
    style_para(p, 9.5, indent=False, spacing=1.3)
    rich(p, line if line.startswith("- ") else line, 9.5)

# ---------------- 主表 ----------------
heading("Tables", 1)
main_tables = raw.split("## Tables (for typesetting)")[1].split("## Supplementary tables")[0]
blocks, cur = [], []
for ln in main_tables.split("\n"):
    if ln.strip().startswith("**Table"):
        if cur:
            blocks.append(cur)
        cur = [ln]
    elif cur is not None:
        cur.append(ln)
if cur:
    blocks.append(cur)
for b in blocks:
    if any(l.strip() for l in b):
        emit_block(b)

# ---------------- 补充表 ----------------
heading("Supplementary tables", 1)
sup_tables = raw.split("## Supplementary tables (for typesetting)")[1].split("## Table legends")[0]
blocks, cur = [], []
for ln in sup_tables.split("\n"):
    if ln.strip().startswith("**Table"):
        if cur:
            blocks.append(cur)
        cur = [ln]
    elif cur is not None:
        cur.append(ln)
if cur:
    blocks.append(cur)
for b in blocks:
    if any(l.strip() for l in b):
        emit_block(b)

# ---------------- 图 ----------------
heading("Figure legends", 1)
fig_sec = raw.split("## Figure legends")[1].split("Figure files:")[0]
figcaps, cur_key = {}, None
for ln in fig_sec.split("\n"):
    m = re.match(r"\*\*Fig (1|2|3|4|5|6|7|S1|S2|S3)\.\*\*", ln.strip())
    if m:
        cur_key = m.group(1)
        figcaps[cur_key] = [ln.strip()]
    elif cur_key and ln.strip():
        figcaps[cur_key].append(ln.strip())

for k in ["1", "2", "3", "4", "5", "6"]:
    picture(FIGS[k])
    caption(" ".join(figcaps.get(k, ["**Fig %s.**" % k])))

heading("Supplementary figures", 1)
for k in ["S1", "S2", "S3"]:
    picture(FIGS[k], maxw_cm=9.0, maxh_cm=9.0)
    caption(" ".join(figcaps.get(k, ["**Fig %s.**" % k])))

doc.save(OUT)
if os.path.exists("_fml.png"):
    os.remove("_fml.png")
print("saved", OUT, round(os.path.getsize(OUT) / 1024 / 1024, 2), "MB")
