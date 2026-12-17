#!/usr/bin/env python3
"""Inline typography for the manuscript builders.

`manuscript.txt` is deliberately plain ASCII so that every audit script, grep and
stats script that reads or rewrites it keeps working. That notation must not reach
the reader: before rev. 10.50 the built .docx and PDFs showed `10^-5`, `+/-` and
`R2` literally, carets and all.

This module is the single place that turns the source notation into real
typography, and all three builders import it so they cannot drift apart:

    build_manuscript_docx.py   -> add_runs()   (python-docx superscript runs)
    generate_manuscript_pdf.py -> rl()         (reportlab <super>/<sub> markup)
    build_supplementary_pdf.py -> rl()

Two deliberate restrictions, each a false positive found in the real text:

* `C` becomes `°C` only after a digit. The reference list is full of author
  initials -- "Rinke C,", "Belzer C," -- which must not become degrees Celsius.
* Numeric ranges are left as hyphens. `(?<=\\d)-(?=\\d)` would correctly set
  `12.0-15.9 g` as an en dash but would also mangle the IACUC approval number
  `2021-0058` and the AMRFinderPlus database release `2026-03-24.1`.

The letter-x interaction operator IS converted, but only between the four factor
names (diet, antibiotic, timepoint, group), so no ordinary prose can be caught.
"""
import re

__all__ = ["tokenize", "rl", "add_runs", "author_tokens", "affiliation_tokens"]

# --- 1. plain character substitutions, applied before tokenizing -------------
# Each target glyph is in WinAnsi, so reportlab's base-14 Times/Helvetica can
# encode it without an embedded font.
_SUBS = (
    (re.compile(r"\+/-"), "±"),               # +/-  -> plus-minus
    # Multiplication: "1.5 x 10^-5", "2 x 150 bp", "3 mice per group x 8 groups",
    # "30 m x 0.25 mm". The right side must be a digit, which is what keeps this off
    # ordinary prose; the left may be a word, for "per group x 8".
    (re.compile(r"(?<=[A-Za-z0-9]) x (?=\d)"), " × "),
    (re.compile(r"(?<=\d) C\b"), " °C"),       # 4 C   -> degrees Celsius
    # Micro- units written with a plain "u". Anchored to a preceding number so the
    # English word "um" could never be caught: 0.25 um -> 0.25 µm, 20 uL -> 20 µL.
    # U+03BC GREEK SMALL LETTER MU, not U+00B5 MICRO SIGN: manuscript.txt writes the SCFA
    # concentrations as "μM" with U+03BC, and NFKC maps U+00B5 to U+03BC anyway, so emitting
    # the micro sign here left the built document carrying both codepoints for the same prefix.
    (re.compile(r"(?<=\d )u(?=[mMgLl]\b)"), "μ"),
    # Statistical interaction operator: "antibiotic x diet" -> "antibiotic × diet".
    # Restricted to the four factor names, so ordinary prose can never be caught; it
    # also chains, so "diet x antibiotic x timepoint" converts both operators.
    (re.compile(r"\b(diet|antibiotic|timepoint|group) x "
                r"(?=(?:diet|antibiotic|timepoint|group)\b)"), r"\1 × "),
)

# --- 1b. italics: taxon names and gene symbols -------------------------------
# Explicit vocabularies, never patterns. A pattern such as "genus + lowercase word"
# would italicise "Lactococcus abundance", and "J. fastp" in the reference list looks
# exactly like an abbreviated binomial.
#
# Higher taxa (Firmicutes, Enterobacterales, Lachnospiraceae, Morganellaceae,
# Erysipelotrichaceae, Bacteroidetes, Verrucomicrobia) are deliberately ABSENT:
# Nature house style sets family, order and phylum names roman, and only genus and
# species italic. The author chose that style on 2026-12-07.
GENERA = [
    "Acetatifactor", "Akkermansia", "Alistipes", "Angelakisella", "Bacteroides",
    "Bifidobacterium", "Dialister", "Enterenecus", "Enterococcus", "Escherichia",
    "Faecalibaculum", "Kineothrix", "Lactococcus", "Lawsonibacter",
    "Ligilactobacillus", "Methanosphaera", "Morganella", "Mycobacterium", "Pantoea",
    "Petralouisia", "Phocaeicola", "Prevotella", "Proteus", "Robinsoniella",
    "Roseburia", "Shigella", "Shuttleworthia",
]
# Binomials first, so the whole name is one italic run rather than an italic genus
# followed by a roman epithet. GTDB suffixes (Roseburia_B, Prevotella_7) are part of
# the name and italicise with it.
BINOMIALS = [
    "Akkermansia muciniphila", "Bacteroides ovatus", "Enterococcus gallinarum",
    "Lactococcus cremoris", "Lactococcus lactis", "Ligilactobacillus murinus",
    "Mycobacterium tuberculosis",
    "A. muciniphila", "E. casseliflavus", "L. cremoris", "L. lactis", "L. murinus",
    # the SILVA composite taxon, italicised as a unit rather than as two runs
    # split by a roman hyphen
    "Escherichia-Shigella",
]
GENES = [
    "lmrD", "rpoB", "rpoC", "ileS", "aadS", "gyrA", "gyrB", "parC", "tolC", "acrB",
    "acrEF", "mdtE", "mdtEF", "evgA", "gadX", "efrA", "emrE", "leuO",
    "qnrD1", "qnrD2", "qnrD", "lnuA", "lnuC", "bcd",
    "vanC", "vanD", "vanG", "vanH", "vanR", "vanT", "vanU", "vanW", "vanX", "vanXY",
    "vanY",
]
# The butyrate gene is literally named "but". The English conjunction occurs 23 times
# and the gene 25 times, so the gene is matched ONLY by these surrounding phrases,
# each verified by hand against the text; every lookbehind is fixed width.
GENE_BUT = [
    r"(?<=\()but(?=\))", r"\bbut(?= abundance\b)", r"\bbut(?= genes?\b)",
    r"\bbut(?= ORFs\b)", r"\bbut(?= was detected\b)", r"\bbut(?= fell below\b)",
    r"(?<=left )but(?= near\b)", r"(?<=as much )but(?= as\b)",
    r"(?<=carried )but(?= at\b)", r"(?<=regained )but(?= mainly\b)",
    r"\bbut(?= and bcd\b)", r"(?<=carrying )but(?=,)", r"(?<=For )but(?=,)",
    # "butyryl-CoA:acetate CoA-transferase (gene but, protein But)" -- the Results
    # first-use gloss added at rev. 10.52. These patterns are case-sensitive, which is
    # what keeps the protein form "But" roman, as a protein name should be.
    r"(?<=gene )but(?=,)",
]
_ITALIC = re.compile(
    "|".join(
        [r"\b(?:" + "|".join(re.escape(b) for b in BINOMIALS) + r")\b"]
        + [r"\b(?:" + "|".join(GENERA) + r")(?:_[A-Z0-9]+)?\b"]
        + [r"\btet\([^)]*\)"]
        + [r"\b(?:" + "|".join(GENES) + r")\b"]
        + GENE_BUT
    )
)


# --- 2. super/subscript tokens ----------------------------------------------
# A hyphen-minus, not U+2212: the real minus sign is absent from WinAnsi and
# would not render in the base-14 PDF fonts.
_TOKENS = re.compile(
    r"\b10\^(?P<exp>[-+]?\d+)"   # 10^-5  -> 10 superscript -5
    r"|\bR2\b"                   # R2     -> R superscript 2
    r"|\blog10\b"                # log10  -> log subscript 10
    r"|\bCO2\b"                  # CO2    -> CO subscript 2
)


def symbols(text):
    """Apply the plain character substitutions only."""
    for pat, rep in _SUBS:
        text = pat.sub(rep, text)
    return text


def tokenize(text):
    """Return [(text, style)] where style is None, 'super' or 'sub'.

    Adjacent plain pieces are merged so a line with no notation yields exactly
    one token, keeping the output identical to the pre-rev-10.50 single run.
    """
    text = symbols(text)
    out = []

    def plain(s):
        if not s:
            return
        if out and out[-1][1] is None:
            out[-1] = (out[-1][0] + s, None)
        else:
            out.append((s, None))

    # Italic spans (taxon names, gene symbols) are found first; super/subscripts are
    # then resolved inside the stretches between them. The two never overlap, since
    # one matches names and the other numbers.
    pos = 0
    for im in _ITALIC.finditer(text):
        _subsup(text[pos:im.start()], plain, out)
        out.append((im.group(0), "italic"))
        pos = im.end()
    _subsup(text[pos:], plain, out)
    return out or [("", None)]


def _subsup(text, plain, out):
    pos = 0
    for m in _TOKENS.finditer(text):
        plain(text[pos:m.start()])
        hit = m.group(0)
        if hit.startswith("10^"):
            plain("10")
            out.append((m.group("exp"), "super"))
        elif hit == "R2":
            plain("R")
            out.append(("2", "super"))
        elif hit == "log10":
            plain("log")
            out.append(("10", "sub"))
        elif hit == "CO2":
            plain("CO")
            out.append(("2", "sub"))
        pos = m.end()
    plain(text[pos:])


def author_tokens(text):
    """Superscript affiliation markers in the author line.

    'Jungman Kim1, Tatsuya Unno2,*' -> the '1' and the '2,*' are raised.
    """
    out, pos = [], 0
    for m in re.finditer(r"(?<=[A-Za-z])([\d*](?:,[\d*])*)", text):
        if text[pos:m.start()]:
            out.append((text[pos:m.start()], None))
        out.append((m.group(1), "super"))
        pos = m.end()
    if text[pos:]:
        out.append((text[pos:], None))
    return out or [(text, None)]


def affiliation_tokens(text):
    """Raise the leading marker of an affiliation line and drop its space.

    '1 Jeju Institute ...' -> superscript '1' followed by 'Jeju Institute ...'.
    A line beginning '*Corresponding author:' is left alone; there the asterisk
    reads as a sentence label rather than a marker.
    """
    m = re.match(r"^(\d+)\s+(.*)$", text)
    if not m:
        return tokenize(text)
    return [(m.group(1), "super")] + tokenize(m.group(2))


# --- backends ----------------------------------------------------------------
def _esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def rl(text, tokens=None):
    """reportlab Paragraph markup, XML-escaped, with <super>/<sub> tags."""
    parts = []
    for piece, style in (tokens if tokens is not None else tokenize(text)):
        piece = _esc(piece)
        if style == "super":
            parts.append(f"<super>{piece}</super>")
        elif style == "sub":
            parts.append(f"<sub>{piece}</sub>")
        elif style == "italic":
            parts.append(f"<i>{piece}</i>")
        else:
            parts.append(piece)
    return "".join(parts)


def add_runs(paragraph, text, tokens=None, size=None, bold=None):
    """Append super/subscript-aware runs to a python-docx paragraph."""
    from docx.shared import Pt
    for piece, style in (tokens if tokens is not None else tokenize(text)):
        if not piece:
            continue
        r = paragraph.add_run(piece)
        if style == "super":
            r.font.superscript = True
        elif style == "sub":
            r.font.subscript = True
        elif style == "italic":
            r.italic = True
        if bold:
            r.bold = True
        if size:
            r.font.size = Pt(size)
    return paragraph
