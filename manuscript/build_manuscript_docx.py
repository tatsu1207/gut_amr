#!/usr/bin/env python3
"""Rebuild the submission manuscript.docx from manuscript.txt.

Uses an existing manuscript.docx as a style template (page setup, Normal /
Heading styles, footer page numbers), clears its body, and re-fills it from the
plain-text source. Headings are recognised from explicit lists, not guessed from
line length, so body paragraphs can never be mis-styled as headings.

Usage: python3 build_manuscript_docx.py manuscript.txt template.docx out.docx
"""
import sys
import copy
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

from inline_format import add_runs, tokenize, author_tokens, affiliation_tokens

src, template, out = sys.argv[1:4]

# Microbiome (BMC) section names, restored in the rev. 10.56 journal switch (the npj names
# Introduction / Data availability / Code availability / Author contributions were retired
# with it; any top-level section missing from H1 is silently rendered as body text).
# --- Manuscript format (author's, 2026-12-07; the conventional submission format) ---
# Times New Roman 12 pt, double spaced, NO blank line between paragraphs, first line of
# every body paragraph indented 0.5", Abstract alone on its own page, continuous line
# numbers. Set here rather than left in a template .docx: direct formatting applied in
# Word does not survive a rebuild, because the builder clears the body and refills it.
BODY_FONT = "Times New Roman"
BODY_SIZE = 12          # pt
LINE_SPACING = 2.0      # double
FIRST_LINE_INDENT = 0.5  # inches
# Narrative sections whose body paragraphs are indented. References keep a flush left
# margin and figure legends are set flush, as is conventional.
INDENT_SECTIONS = {"Background", "Results", "Discussion", "Conclusions", "Methods",
                   "Declarations"}
# Sections that start a new page. The Abstract is alone on its page, so the next
# section breaks too.
PAGE_BREAK_BEFORE = {"Abstract", "Background"}

# Microbiome (BMC) section set. The declarations subheadings are level 2 under the
# mandatory "Declarations" heading, so Declarations joins H2_SECTIONS.
H1 = {"Abstract", "Background", "Results", "Discussion", "Conclusions", "Methods",
      "List of abbreviations", "Declarations",
      "References", "Figure legends", "Additional files"}
H2_SECTIONS = {"Results", "Methods", "Declarations"}
ABSTRACT_LABELS = ("Background:", "Results:", "Conclusions:")

# --- Figures in the body (rev. 10.55) --------------------------------------------
# npj requires the manuscript as ONE EDITABLE file "with figures and tables placed in
# the body of the text where they are referenced", so the .docx -- not the PDF -- is the
# file that is submitted. Each figure is placed at the end of the subsection that
# discusses it, with its legend directly beneath, and the standalone "Figure legends"
# section is therefore NOT rendered: it would repeat every legend a second time, which
# is exactly the defect the combined PDF had until this revision.
# The legends still live in manuscript.txt and remain the single source for the text.
import os
_FIGDIR_16S = os.path.expanduser("~/vault/kjm/miseq/dada2_output/figures/")
_FIGDIR_WGS = os.path.expanduser("~/vault/kjm/hiseq/figures/")
FIGURES = {
    "Fig. 1": _FIGDIR_16S + "fig1_physiology.png",
    "Fig. 2": _FIGDIR_16S + "fig2_diversity.png",
    "Fig. 3": _FIGDIR_16S + "fig3_combined.png",
    "Fig. 4": _FIGDIR_WGS + "fig4_combined.png",
    "Fig. 5": _FIGDIR_WGS + "fig5_combined.png",
    "Fig. 6": _FIGDIR_WGS + "fig6_butyrate_capacity.png",
}
# Subsection a figure follows. Keys are PREFIXES, matched with startswith, so a reworded
# heading tail does not strand its figure; FIG_EXPECTED below catches it if one does.
FIG_AFTER = {
    "HFD-induced obesity and metabolic changes":            ["Fig. 1"],
    "Diet-associated community differences persist":         ["Fig. 2"],
    "Akkermansia increases in relative abundance":           ["Fig. 3"],
    "Lactococcus abundance correlates":                      ["Fig. 4"],
    "Plasmid analysis reveals":                              ["Fig. 5"],
    "Butyrate-synthesis capacity collapses":                 ["Fig. 6"],
}
# Microbiome (BMC) takes figures as SEPARATE graphic files and requires the titles and
# legends in the main manuscript instead, which is the opposite of npj: the figures are
# therefore NOT embedded, and the standalone "Figure legends" section IS rendered. The
# FIGURES/FIG_AFTER tables above are kept so the npj layout can be restored by setting
# FIG_EXPECTED back to 6 and SKIP_SECTIONS back to {"Figure legends"}.
FIG_AFTER = {}
FIG_EXPECTED = 0
SKIP_SECTIONS = set()


def _legends(src_lines):
    """Full legends from the 'Figure legends' section, keyed 'Fig. N'."""
    import re
    out, on = {}, False
    for ln in src_lines:
        t = ln.strip()
        if t == "Figure legends":
            on = True; continue
        if on and t == "Additional files":
            break
        m = re.match(r"(Fig\. \d+)\.", t) if on else None
        if m:
            out[m.group(1)] = t
    return out


lines = [l.rstrip("\n") for l in open(src, encoding="utf-8")]

doc = Document(template)

# Normal style: Times New Roman 12 pt, double spaced, no space between paragraphs.
_normal = doc.styles["Normal"]
_normal.font.name = BODY_FONT
_normal.font.size = Pt(BODY_SIZE)
_normal.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
_pf = _normal.paragraph_format
_pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
_pf.space_before = Pt(0)
_pf.space_after = Pt(0)

body = doc.element.body
sectPr = body.find('{http://schemas.openxmlformats.org/wordprocessingml/2006/main}sectPr')
for el in list(body):
    if el is not sectPr:
        body.remove(el)

# Continuous line numbers, every line, as reviewers expect.
if sectPr is not None:
    for old in sectPr.findall(qn("w:lnNumType")):
        sectPr.remove(old)
    _ln = OxmlElement("w:lnNumType")
    _ln.set(qn("w:countBy"), "1")
    _ln.set(qn("w:restart"), "continuous")
    _cols = sectPr.find(qn("w:cols"))
    sectPr.insert(list(sectPr).index(_cols) if _cols is not None else len(sectPr), _ln)


def para(text, style="Normal", align=None, size=None, bold=None, label=None,
         tokens=None, indent=False, page_break=False):
    """Add a paragraph. Body text goes through inline_format so that the source
    notation (10^-5, +/-, R2, log10, CO2, uL, degrees C) is rendered as real
    superscripts and symbols instead of being printed literally."""
    p = doc.add_paragraph(style=style)
    if page_break:
        p.paragraph_format.page_break_before = True
    if indent:
        p.paragraph_format.first_line_indent = Inches(FIRST_LINE_INDENT)
    if align is not None:
        p.alignment = align
    if label:  # bold run label followed by plain text
        r = p.add_run(label)
        r.bold = True
        if size: r.font.size = Pt(size)
        text = text[len(label):]
    add_runs(p, text, tokens=tokens, size=size, bold=bold)
    return p


def is_h2(text, section):
    if section not in H2_SECTIONS:
        return False
    # The real discriminator is the terminal full stop: every body paragraph ends with
    # one, every heading does not. In the current text the heading-like lines run 16-108
    # characters and the shortest body paragraph is 194, so the length test is only a
    # backstop against a body paragraph that lost its period. It was <100 until rev.
    # 10.53, which silently set the 108-character "Mobile genetic element association ..."
    # heading as body text in the .docx while the PDF rendered it as a heading.
    return (len(text) < 150 and not text.endswith(".") and not text.startswith("(")
            and ":" not in text)


# --- Title block: everything before "Abstract" ---
first_h1 = next(i for i, l in enumerate(lines) if l.strip() == "Abstract")
title_block = [l.strip() for l in lines[:first_h1] if l.strip()]
para(title_block[0], align=WD_ALIGN_PARAGRAPH.CENTER, size=16, bold=True)
for l in title_block[1:]:
    is_author_line = l.startswith("Jungman") and "@" not in l
    size = 11 if is_author_line else 10
    if is_author_line:          # raise the affiliation markers: Kim(1), Unno(2,*)
        toks = author_tokens(l)
    elif l[0].isdigit():        # "1 Jeju Institute ..." -> raised leading marker
        toks = affiliation_tokens(l)
    else:
        toks = tokenize(l)
    para(l, align=WD_ALIGN_PARAGRAPH.CENTER, size=size, tokens=toks)

LEGENDS = _legends(lines)
# The legends are parsed whether or not figures are embedded: under the BMC layout they
# are rendered as the "Figure legends" section, under the npj layout beneath each figure.
LEGENDS_EXPECTED = 6
assert len(LEGENDS) == LEGENDS_EXPECTED, f"parsed {len(LEGENDS)} legends: {sorted(LEGENDS)}"
USABLE_IN = None          # page width minus margins, computed from the template
_sec = doc.sections[0]
USABLE_IN = (_sec.page_width - _sec.left_margin - _sec.right_margin) / 914400
MAX_FIG_H_IN = 7.0        # leaves room for the legend under a full-width figure
figs_placed = []


def place_figure(key):
    """Figure then legend, kept on one page, legend flush left and not indented."""
    from PIL import Image
    path = FIGURES[key]
    if not os.path.exists(path):
        raise FileNotFoundError(f"{key}: {path}")
    with Image.open(path) as im:
        w_px, h_px = im.size
    w_in = USABLE_IN
    if h_px / w_px * w_in > MAX_FIG_H_IN:       # tall figure: cap on height instead
        w_in = MAX_FIG_H_IN * w_px / h_px
    pic_p = doc.add_paragraph()
    pic_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pic_p.paragraph_format.keep_with_next = True      # never split figure from legend
    pic_p.add_run().add_picture(path, width=Inches(w_in))
    leg = LEGENDS[key]
    para(leg, label=key + ".")                        # bold "Fig. N." then the legend
    figs_placed.append(key)


def flush_figures(sub):
    """Place any figure owed to the subsection just finished."""
    if not sub:
        return
    for prefix, keys in list(FIG_AFTER.items()):
        if sub.startswith(prefix):
            for k in keys:
                place_figure(k)
            del FIG_AFTER[prefix]
            return


section = None
pending_sub = None
counts = {"Heading 1": 0, "Heading 2": 0, "Normal": 0}
for raw in lines[first_h1:]:
    t = raw.strip()
    if not t:
        continue
    if t in H1:
        flush_figures(pending_sub); pending_sub = None
        section = t
        if section in SKIP_SECTIONS:
            continue
        para(t, style="Heading 1", page_break=(t in PAGE_BREAK_BEFORE))
        counts["Heading 1"] += 1
    elif section in SKIP_SECTIONS:
        continue                      # legends are rendered inline with their figure
    elif is_h2(t, section):
        flush_figures(pending_sub)
        pending_sub = t
        para(t, style="Heading 2"); counts["Heading 2"] += 1
    elif section == "Abstract" and t.startswith(ABSTRACT_LABELS):
        para(t, label=t.split(":")[0] + ":"); counts["Normal"] += 1
    elif t.startswith("Keywords:"):
        para(t, label="Keywords:"); counts["Normal"] += 1
    else:
        # Body paragraphs of the narrative sections carry the first-line indent;
        # the Abstract, Keywords, References and figure legends are set flush.
        para(t, indent=(section in INDENT_SECTIONS)); counts["Normal"] += 1

flush_figures(pending_sub)

# Every figure must reach the body: npj's technical check is on the editable file, and a
# figure that never got placed would leave its legend unrendered too, since the
# standalone legends section is deliberately not output.
if len(figs_placed) != FIG_EXPECTED:
    raise SystemExit(
        f"figure placement: {len(figs_placed)} of {FIG_EXPECTED} figures placed "
        f"({', '.join(figs_placed) or 'none'}); unplaced: {sorted(FIG_AFTER)}. A "
        f"subsection heading in FIG_AFTER was renamed so its prefix no longer matches."
    )

# A heading that stops being recognised silently becomes ordinary body text: it keeps
# its words, so no word count or text diff shows it, and in a 240-paragraph document it
# is easy to miss. Pin the count so drift aborts the build instead of shipping a
# flattened heading. Raise this number deliberately when a heading is added.
# The butyrate gene is literally named "but", against 24 uses of the English
# conjunction, so inline_format.py can only find it by hand-verified surrounding
# phrases. That makes it brittle against ordinary editing: rewording the text around
# the gene strands it outside every pattern and it silently loses its italics, with no
# error and nothing visible in a text diff. This happened at rev. 10.52, when the
# first-use gloss changed "(but)" to "(gene but, protein But)" and dropped the
# "(?<=\()but(?=\))" match. Pin the count so that a stranded gene symbol aborts the
# build. The capitalised protein form "But" is NOT counted and must stay roman.
EXPECTED_BUT_GENE = 25
italic_but = sum(1 for _p in doc.paragraphs for _r in _p.runs
                 if _r.italic and _r.text == "but")
if italic_but != EXPECTED_BUT_GENE:
    raise SystemExit(
        f"italics drift: {italic_but} italicised 'but' gene symbols, expected "
        f"{EXPECTED_BUT_GENE}. Either a gene use was added or removed on purpose "
        f"(update EXPECTED_BUT_GENE), or text was reworded around the gene and it no "
        f"longer matches any GENE_BUT pattern in inline_format.py, so it is now set "
        f"roman like a conjunction. Audit with character offsets, not occurrence "
        f"order: a line can hold both a conjunction and the gene."
    )

# Results 12 + Methods 18 (Ethics statement moved to Declarations in rev. 10.56)
# + Declarations 7.
EXPECTED_H2 = 37
if counts["Heading 2"] != EXPECTED_H2:
    raise SystemExit(
        f"heading drift: built {counts['Heading 2']} level-2 headings, expected "
        f"{EXPECTED_H2}. Either a heading was added or removed on purpose (update "
        f"EXPECTED_H2), or one is no longer recognised and has become body text "
        f"(fix is_h2)."
    )

doc.save(out)
print(out, counts)
