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

`diet x antibiotic` is also left alone: converting the letter-x interaction
operator is a style judgement, not a notation fix.
"""
import re

__all__ = ["tokenize", "rl", "add_runs", "author_tokens", "affiliation_tokens"]

# --- 1. plain character substitutions, applied before tokenizing -------------
# Each target glyph is in WinAnsi, so reportlab's base-14 Times/Helvetica can
# encode it without an embedded font.
_SUBS = (
    (re.compile(r"\+/-"), "±"),               # +/-  -> plus-minus
    (re.compile(r"(?<=\d) x (?=\d)"), " × "),  # 3 x 10 -> multiplication
    (re.compile(r"(?<=\d) C\b"), " °C"),       # 4 C   -> degrees Celsius
    (re.compile(r"\buL\b"), "µL"),             # uL    -> microlitre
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
    out, pos = [], 0

    def plain(s):
        if not s:
            return
        if out and out[-1][1] is None:
            out[-1] = (out[-1][0] + s, None)
        else:
            out.append((s, None))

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
    return out or [("", None)]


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
        if bold:
            r.bold = True
        if size:
            r.font.size = Pt(size)
    return paragraph
