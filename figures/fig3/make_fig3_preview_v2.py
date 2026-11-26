"""Figure 3 layout preview v2 (23-24 Nov 2026; Guanao: "move panel i up to the g-h row, enlarge j and k to fill the last
row; panel a subpanels the same size; a-c and d-f upper bounds aligned; legends of a and c horizontal").

Panels: ../ (Simulation/20261123/Fig3/), redrawn on jsb1 with 19 mm square plot panels and one-row legends
(scripts 20261123_v0.2.5.2_Fig3ae_*, _Fig3fh_*, _Fig3ijk_*; g-h with 26 mm plots, i-j maps about 33 mm).
Rows (24 Nov): a b c / d e f / g h (26 mm plots, filling the row) / i j (five 33 mm maps) / k l. All text stays 7 pt (natural size); letters 12 pt bold above each panel.
Alignment: in rows 1-3 the upper bound of every plot (its frame, or the facet strip on top of it) sits at the same
height; i, j and l are aligned by their top (titles / strips). Legends repeated within a row are cropped (d, e, the F1
and K plots of h). Writes Fig3_layout_preview_v2.tex; compile with pdflatex.
Usage: python3 make_fig3_preview_v2.py   (run from this folder; macOS sips needed)
"""
import os, re, subprocess, tempfile
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
PAN = os.path.normpath(os.path.join(HERE, ".."))
DPI = 400
PX = 25.4 / DPI


def page_mm(f):
    b = open(os.path.join(PAN, f + ".pdf"), "rb").read()
    m = re.search(rb"/MediaBox\s*\[\s*([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)", b)
    return (float(m.group(3)) - float(m.group(1))) / 72 * 25.4, (float(m.group(4)) - float(m.group(2))) / 72 * 25.4


def render(f):
    W, H = page_mm(f)
    with tempfile.TemporaryDirectory() as d:
        png = os.path.join(d, "p.png")
        subprocess.run(["sips", "-s", "format", "png", "--resampleWidth", str(int(round(W / 25.4 * DPI))),
                        os.path.join(PAN, f + ".pdf"), "--out", png], check=True, capture_output=True)
        im = Image.open(png).convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255)); bg.alpha_composite(im)
        g = np.array(bg.convert("L"))
    return W, H, g


def longest_run(row):
    best = run = 0
    for v in row:
        run = run + 1 if v else 0
        best = max(best, run)
    return best


def blocks(occ, min_gap_mm=1.0):
    """Row blocks of content separated by white gaps of at least min_gap_mm: list of (start, end) in px."""
    idx = np.where(occ)[0]
    out = []; s = idx[0]; prev = idx[0]
    for y in idx[1:]:
        if (y - prev - 1) * PX >= min_gap_mm:
            out.append((s, prev)); s = y
        prev = y
    out.append((s, prev))
    return out


def measure(f, crop_legend=False, rows_mm=None, align="frame", pad=0.3):
    """Trim box (mm from the page edges) and the upper bound (mm from the page top) of one piece.
    rows_mm: (top, bottom) mm from the page top to keep (for splitting a panel into pieces).
    align: "frame" = first row with a continuous horizontal line or strip >= 10 mm; "top" = content top."""
    W, H, g = render(f)
    ink = g < 245
    y0, y1 = 0, ink.shape[0]
    if rows_mm is not None:
        y0, y1 = int(rows_mm[0] / PX), int(rows_mm[1] / PX)
    sub = ink[y0:y1]
    bl = blocks(sub.any(1))
    if crop_legend and len(bl) > 1:
        bl = bl[:-1]                     # drop the last block (the legend)
    top, bot = bl[0][0] + y0, bl[-1][1] + y0
    cols = np.where(ink[top:bot + 1].any(0))[0]
    l, r = cols[0], cols[-1]
    ub = top
    if align == "frame":
        dark = g[top:bot + 1, l:r + 1] < 235
        for k in range(dark.shape[0]):
            if longest_run(dark[k]) * PX >= 10:
                ub = top + k; break
    return dict(file=f, l=max(0, l * PX - pad), r=max(0, W - (r + 1) * PX - pad), top=top * PX, bot=(bot + 1) * PX,
                ub=ub * PX, W=W, H=H)


def trims(m, m_above, pad=0.3):
    """\\includegraphics trim (l b r t, mm): keep m_above mm above the upper bound, the content below it."""
    t = m["ub"] - m_above   # negative = white space added above (pieces whose frame is near their top)
    b = max(0, m["H"] - m["bot"] - pad)
    return m["l"], b, m["r"], t, m["W"] - m["l"] - m["r"], m["H"] - t - b


ROWS = [
    [("a", [measure("Fig3_null_type1_error"), measure("Fig3_null_certified_domain_number")]),
     ("b", [measure("Fig3_null_root_pvalue_qq")]),
     ("c", [measure("Fig3_alt_raw_certified_oracle_ari")])],
    [("d", [measure("Fig3_alt_certified_domain_number", crop_legend=True)]),
     ("e", [measure("Fig3_alt_raw_certified_boundary_f1", crop_legend=True)]),
     ("f", [measure("K0sweep_null_fig_root_pvalue_qq")])],
    # 24 Nov (Guanao): g and h fill row 3 (26 mm plots); i and j in row 4 (five 33 mm maps); k and l in row 5
    [("g", [measure("K0sweep_null_fig_type1_error"), measure("K0sweep_null_fig_certified_domain_number")]),
     ("h", [measure("K0sweep_alt_fig_raw_certified_boundary_f1", crop_legend=True),
            measure("K0sweep_alt_fig_raw_certified_ari"),
            measure("K0sweep_alt_fig_certified_domain_number", crop_legend=True)])],
    [("i", [measure("PoissonALT_unevenSize_n1_18_true_overseg")]),
     ("j", [measure("PoissonALT_unevenSize_n1_18_certified_maps")])],
    [("k", [measure("PoissonALT_unevenSize_n1_18_certified_trees", align="top")]),
     ("l", [measure("PoissonALT_unevenSize_line_ari_k_vs_n1", align="top")])],
]


def pn(letter, m, m_above):
    l, b, r, t, w, h = trims(m, m_above)
    return r"\pn{%s}{%.2fmm %.2fmm %.2fmm %.2fmm}{%s.pdf}" % (letter, l, b, r, t, m["file"]), w


def row_groups(row, m_above):
    groups, width = [], 0
    for letter, ms in row:
        parts = []
        for k, m in enumerate(ms):
            s, w = pn(letter if k == 0 else "", m, m_above); parts.append(s); width += w
        groups.append(r"\kern0.6mm".join(parts)); width += 0.6 * (len(ms) - 1)
    return groups, width


lines = []
for row in ROWS:
    m_above = max(m["ub"] - m["top"] for _, ms in row for m in ms) + 0.3
    groups, width = row_groups(row, m_above)
    print("row %-8s width %.1f mm" % ("".join(l for l, _ in row), width))
    lines.append(r"\hbox to \textwidth{" + r"\hfill".join(groups) + r"}\par\vspace{1.5mm}")

tex = r"""\documentclass{article}
% Figure 3 layout preview v2 (Guanao, 23-24 Nov 2026). Panels from ../ (Simulation/20261123/Fig3/) at natural size
% (text 7 pt; plot panels 19 mm squares in a-f and l, 26 mm in g-h); letters 12 pt bold above each panel. Generated by make_fig3_preview_v2.py.
\usepackage[paperwidth=186mm,paperheight=200mm,margin=3mm]{geometry}
\usepackage{graphicx}
\usepackage[scaled=1]{helvet}
\renewcommand{\familydefault}{\sfdefault}
\pagestyle{empty}
\setlength{\parskip}{0pt}
\newcommand{\F}{..}
\newsavebox{\pnbox}
\newcommand{\pn}[3]{\sbox{\pnbox}{\includegraphics[trim=#2,clip]{\F/#3}}\raisebox{-\ht\pnbox}{\usebox{\pnbox}}\kern-\wd\pnbox\rlap{\raisebox{0.5mm}{\fontsize{12}{12}\selectfont\bfseries #1}}\kern\wd\pnbox}
\newcommand{\vstk}[3]{\vtop{\offinterlineskip\hbox{#1}\kern#3\hbox{#2}}}
\begin{document}
\offinterlineskip\noindent
""" + "\n".join(lines) + "\n\\end{document}\n"
open(os.path.join(HERE, "Fig3_layout_preview_v2.tex"), "w").write(tex)
print("written Fig3_layout_preview_v2.tex")
