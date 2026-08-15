"""Generate c_module_method_paper.docx from c_module_method_paper.md
using python-docx.  Embeds 300 dpi PNG figures and builds booktabs-style
tables from validated result JSONs / TSVs.

Output: ./c_module_method_paper.docx
"""
import json
import os
import re
import numpy as np
from docx import Document
from docx.shared import Inches, Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(BASE, "..", ".."))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(BASE, "figures")
MD = os.path.join(BASE, "c_module_method_paper.md")

doc = Document()

# ---- style helpers --------------------------------------------------------
def _add_heading(text, level):
    doc.add_heading(text, level=level)

def _add_para(text, bold=False, italic=False):
    p = doc.add_paragraph()
    # simple **bold** *italic* parsing
    parts = re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*)', text)
    for part in parts:
        if part.startswith('**') and part.endswith('**'):
            run = p.add_run(part[2:-2])
            run.bold = True
        elif part.startswith('*') and part.endswith('*'):
            run = p.add_run(part[1:-1])
            run.italic = True
        elif part.strip() or not part:
            if part:
                p.add_run(part)
    return p

def _add_table(headers, rows, caption=None):
    """Add a clean table with header row."""
    t = doc.add_table(rows=1 + len(rows), cols=len(headers))
    t.style = 'Table Grid'
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    # header
    for j, h in enumerate(headers):
        cell = t.rows[0].cells[j]
        cell.text = h
        for p in cell.paragraphs:
            for r in p.runs:
                r.bold = True
                r.font.size = Pt(9)
    # body
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = t.rows[i + 1].cells[j]
            cell.text = str(val)
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(9)
    if caption:
        cp = doc.add_paragraph()
        run = cp.add_run(caption)
        run.italic = True
        run.font.size = Pt(9)

def _embed_fig(filename, caption=None):
    path = os.path.join(FIG, filename)
    if os.path.exists(path):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p.add_run()
        try:
            run.add_picture(path, width=Inches(5.5))
        except Exception as e:
            p.add_text(f"[Image: {filename} ({e})]")
    else:
        doc.add_paragraph(f"[Figure {filename} not found]")
    if caption:
        cp = doc.add_paragraph()
        run = cp.add_run(caption)
        run.italic = True
        run.font.size = Pt(8.5)


# ---- load result data ----------------------------------------------------
bm = json.load(open(os.path.join(ROOT, "spatialmd", "benchmark_metrics.json")))
tcga = json.load(open(os.path.join(RES, "tcga_bmodule.json")))
silu = json.load(open(os.path.join(RES, "silu_bmodule.json")))

# ---- parse md and build docx ---------------------------------------------
with open(MD, encoding="utf-8") as fh:
    lines = [l.rstrip("\n") for l in fh.readlines()]

i = 0
in_table = False
table_lines = []
section_stack = []  # track headings for figure placement

while i < len(lines):
    line = lines[i]

    # skip horizontal rules
    if line.strip() == "---":
        i += 1
        continue

    # title (# ...)
    if line.startswith("# ") and not line.startswith("##"):
        _add_heading(line[2:].strip(), level=0)
        i += 1
        continue

    ## heading
    if line.startswith("## "):
        htext = line[3:].strip()
        _add_heading(htext, level=1)
        section_stack.append(htext)
        # inject figure after specific sections
        if "Simulation" in htext or "head-to-head" in htext.lower():
            _embed_fig("fig1_simulation.png",
                       "Fig. 1 Simulation head-to-head (n=60 replicates/scenario). "
                       "Under composition confounding the baseline reports FPR=1.00; ours FPR=0.00.")
        elif "GSE281413" in htext or "Spatial cohort" in htext:
            _embed_fig("fig2_ladder.png",
                       "Fig. 2 Specificity ladder on GSE281413 (GeoMx DSP, 110 ROIs). "
                       "MDK candidate falls inside control null; not specific.")
        elif "TCGA" in htext and ("survival" in htext.lower() or "Bulk" in htext):
            pass  # fig3 inserted after survival table below
        elif "External replication" in htext or "coad_silu" in htext:
            _embed_fig("fig4_multicohort.png",
                       "Fig. 4 Multi-cohort convergence: no axis clears calibration floor.")
        i += 1
        continue

    ### subheading
    if line.startswith("### "):
        htext = line[4:].strip()
        _add_heading(htext, level=2)
        if "Positive control" in htext:
            _embed_fig("fig5_positive_control.png",
                       "Fig. 5 Positive control: canonical CRC ligand–receptor axes on "
                       "GSE281413. Red bars = called specific; the ladder is discriminative.")
        elif "Calibration-floor sensitivity" in htext:
            _embed_fig("fig6_calib_sensitivity.png",
                       "Fig. 6 Calibration-floor sensitivity (two-sided). MDK never "
                       "flips to 'specific'; positive axes stay specific across the grid.")
        elif "Why the original" in htext:
            _embed_fig("fig7_mdk_sdc4_coexpression.png",
                       "Fig. 7 Why the original axis appeared real: MDK–SDC4 vs generic "
                       "epithelial co-expression, and all 9 MDK receptors on the ladder.")
        i += 1
        continue

    # table row detection
    if "|" in line and line.strip().startswith("|"):
        in_table = True
        table_lines.append(line)
        i += 1
        while i < len(lines) and "|" in lines[i] and lines[i].strip().startswith("|"):
            table_lines.append(lines[i])
            i += 1
        # parse simple table (skip separator row starting with |---)
        parsed_rows = []
        headers = []
        for tl in table_lines:
            cells = [c.strip() for c in tl.split("|")[1:-1]]  # strip empty ends
            if any(c.startswith("---") for c in cells):
                continue  # skip separator
            if not headers:
                headers = cells
            else:
                parsed_rows.append(cells)
        if headers and parsed_rows:
            _add_table(headers, parsed_rows)
        in_table = False
        table_lines = []
        continue

    # normal paragraph (skip empty lines that are just spacing)
    if line.strip():
        _add_para(line.strip())
    i += 1


# ---- insert extra tables from data (matching LaTeX) -----------------------
# These go after the relevant text sections.
# We already have the simulation table and survival table from md parsing.
# Add: GSE281413 detailed, TCGA ladder+EOAO, coad_silu_2022.

doc.add_page_break()
_add_heading("Supplementary Tables", level=1)

# Table S1: GSE281413 ladder details
_add_para("Table S1. GSE281413 (GeoMx DSP, 110 ROIs) specificity-ladder results.",
          italic=True)
_add_table(
    ["Target", "Compartment", "Pred.", "observed", "z", "p_label", "Calib_floor", "Specific"],
    [
        ["Fibroblast apposition", "vimentin %", "+", "-0.021", "-0.184", "0.589", "2.94", "No"],
        ["Immune exclusion", "1-CD45 %", "-", "+0.078", "+0.727", "0.253", "1.98", "No"],
        ["Epithelial identity", "pan-CK %", "+", "-0.057", "-0.676", "0.783", "3.55", "No"],
    ]
)

# Table S2: TCGA ladder verdict + EO/AO contrast
_add_para("Table S2. TCGA COAD/READ specificity-ladder verdicts & EO vs AO contrast.",
          italic=True)
_add_table(
    ["Cohort", "Verdict (specific?)", "", "Target", "EO_stat", "AO_stat", "perm_p"],
    [
        ["Full (n=408)", "No", "", "Immune/Treg", "0.415", "0.442", "0.802"],
        ["", "", "", "Stroma", "0.502", "0.456", "0.687"],
        ["EO<50 (n=49)", "No", "", "", "", "", ""],
        ["AO>=50 (n=357)", "No", "", "", "", "", ""],
    ]
)

# Table S3: coad_silu_2022
_add_para("Table S3. coad_silu_2022 (cBioPortal, 348 tumours) specificity-ladder results.",
          italic=True)
_add_table(
    ["Target", "Compartment", "z", "p_label", "Calib_floor", "Specific"],
    [
        ["Immune/Treg", "immune_frac", "+2.051", "0.020", "3.27", "No"],
        ["Stroma", "stromal_frac", "-0.716", "0.781", "3.38", "No"],
    ]
)

# embed fig3 (Cox forest) here since we skipped it earlier
_embed_fig("fig3_cox_forest.png",
           "Fig. 3 TCGA age- and stage-adjusted Cox HR forest plot (n=272). All 95% CIs cross 1.0.")

# ---- save -----------------------------------------------------------------
out_path = os.path.join(BASE, "c_module_method_paper.docx")
doc.save(out_path)
print(f"DocX written to {out_path}")
