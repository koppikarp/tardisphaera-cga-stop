#!/usr/bin/env python3
"""Generate 5 minimalist, visual-first, publication-grade 1:1 LaTeX-calibrated (7.0 in wide)
Helvetica vector PDF (+ 300 DPI PNG + SVG) figures for the Tardisphaera (f__UBA168) preprint.
Design principles:
  - Okabe-Ito palette: Vermillion (#A50F15), Blue (#0072B2), Bluish Green (#009E73),
    Orange (#E69F00), Reddish Purple (#CC79A7); Menlo monospace and Computer Modern
    math symbols to match the XeLaTeX main text
  - Minimal interior text: no prose paragraphs or multi-line boxes inside figures
  - Generous whitespace & consistent 7.0-8.5 pt Helvetica typography
"""
import csv, json, math, os, shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Circle, Ellipse, Rectangle
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = f"{ROOT}/preprint/data"
FIG_DIR = f"{ROOT}/preprint/figures"
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Helvetica Neue", "Arial", "DejaVu Sans"],
    "font.monospace": ["Menlo", "DejaVu Sans Mono"],  # = \setmonofont{Menlo} in the .tex
    "mathtext.fontset": "cm",  # Computer Modern math = what XeLaTeX uses for $...$ in the main text
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.6,
    "axes.titlesize": 8.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.6,
    "axes.linewidth": 0.65,
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "legend.fontsize": 7.0,
    "legend.frameon": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

# Okabe-Ito palette (Okabe & Ito 2008). Variable names kept from the original
# editorial palette so the drawing code is unchanged; _LT/_MD and inline tints/shades
# keep the same white/black mixing fractions as the originals, re-based on Okabe-Ito.
# Neutral greys (ink, muted, rules, cards) are unchanged.

C_TERRA     = "#A50F15"  # deep red (UBA168 / CGA accent; user-chosen, not Okabe-Ito)
C_TERRA_LT  = "#F8ECEC"
C_TERRA_MD  = "#E0ADAF"
C_PETROL    = "#0072B2"  # Okabe-Ito blue
C_PETROL_LT = "#EDF5FA"
C_PETROL_MD = "#C3DEED"
C_SAGE      = "#009E73"  # Okabe-Ito bluish green
C_SAGE_LT   = "#E7F6F2"
C_OCHRE     = "#E69F00"  # Okabe-Ito orange
C_OCHRE_LT  = "#FDF6E8"
C_PLUM      = "#CC79A7"  # Okabe-Ito reddish purple
C_PLUM_LT   = "#FBF5F8"
C_GRAY      = "#AEB8C0"
C_CARD      = "#F8F9FA"
C_RULE      = "#D6DDE3"
C_INK       = "#000000"
C_MUTED     = "#5E6C75"

def despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(C_MUTED)
    ax.spines["bottom"].set_color(C_MUTED)

def panel_label(ax, label, x=-0.14, y=1.09):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=11.0, fontweight="bold",
            va="top", ha="left", color=C_INK)

def save_fig(fig, name):
    for ext in ("pdf", "png", "svg"):
        p = f"{FIG_DIR}/{name}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    plt.close(fig)
    print(f"Saved {name}")

def wilson_ci(k, n, z=1.96):
    if n == 0: return 0.0, 0.0, 0.0
    p = k / n
    denom = 1 + z**2 / n
    center = (p + z**2 / (2*n)) / denom
    half = z * math.sqrt((p*(1-p) + z**2/(4*n)) / n) / denom
    return p, max(0.0, center - half), min(1.0, center + half)

def draw_gene_arrow(ax, x0, x1, y, h, fc, ec, label="", text_col=C_INK, fontsize=6.6, tip=0.32, lw=0.8):
    w = x1 - x0
    t = min(tip, w * 0.35)
    pts = [(x0, y-h/2), (x1-t, y-h/2), (x1, y), (x1-t, y+h/2), (x0, y+h/2)]
    ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=ec, lw=lw, zorder=3))
    if label:
        ax.text(x0 + (w - t*0.35)/2, y, label, ha="center", va="center",
                fontsize=fontsize, fontweight="bold", color=text_col, zorder=4)

def draw_trna_cloverleaf(ax, cx, cy, scale=1.0, color=C_SAGE, fill=C_SAGE_LT,
                         muted=False, mutated=False):
    s = scale
    ls = "--" if muted else "-"
    lw = 1.0 if not muted else 0.9
    alpha = 0.70 if muted else 1.0
    ax.plot([cx - 0.14*s, cx - 0.14*s], [cy + 0.55*s, cy + 1.10*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.plot([cx + 0.14*s, cx + 0.14*s], [cy + 0.55*s, cy + 1.10*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.add_patch(Circle((cx - 0.56*s, cy + 0.30*s), 0.25*s, fc=fill, ec=color, lw=lw, ls=ls, alpha=alpha, zorder=4))
    ax.plot([cx - 0.32*s, cx - 0.14*s], [cy + 0.37*s, cy + 0.37*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.plot([cx - 0.32*s, cx - 0.14*s], [cy + 0.22*s, cy + 0.22*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.add_patch(Circle((cx + 0.56*s, cy + 0.30*s), 0.25*s, fc=fill, ec=color, lw=lw, ls=ls, alpha=alpha, zorder=4))
    ax.plot([cx + 0.14*s, cx + 0.32*s], [cy + 0.37*s, cy + 0.37*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.plot([cx + 0.14*s, cx + 0.32*s], [cy + 0.22*s, cy + 0.22*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.plot([cx - 0.14*s, cx - 0.14*s], [cy - 0.35*s, cy + 0.22*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.plot([cx + 0.14*s, cx + 0.14*s], [cy - 0.35*s, cy + 0.22*s], color=color, lw=lw, ls=ls, alpha=alpha, zorder=4)
    ax.add_patch(Circle((cx, cy - 0.62*s), 0.30*s, fc=fill, ec=color, lw=lw, ls=ls, alpha=alpha, zorder=4))
    ax.text(cx, cy - 0.63*s, "UCG", ha="center", va="center", family="monospace",
            fontsize=5.8, fontweight="bold", color=C_INK, zorder=5)
    p37_x, p37_y = cx + 0.26*s, cy - 0.45*s
    ax.add_patch(Circle((p37_x, p37_y), 0.12*s, fc=C_TERRA if mutated else C_PETROL, ec="white", lw=0.65, zorder=6))
    return p37_x, p37_y

all_scan = list(csv.DictReader(open(f"{DATA_DIR}/all_2339_s2stop.tsv"), delimiter="\t"))
mars32 = list(csv.DictReader(open(f"{DATA_DIR}/marsarchaeales_32.tsv"), delimiter="\t"))
cp_data = json.load(open(f"{DATA_DIR}/cp117708_proof.json"))
arf1_sum = json.load(open(f"{DATA_DIR}/arf1_archaea_summary.json"))
autoreg = json.load(open(f"{DATA_DIR}/autoreg_proof.json"))

uba168 = [r for r in mars32 if r["family"] == "f__UBA168"]
mars_sis = [r for r in mars32 if r["family"] != "f__UBA168"]
rng = np.random.default_rng(42)

# ===========================================================================
# FIGURE 1 (7.0 x 5.4 in): MINIMALIST CONCEPTUAL OVERVIEW
# ===========================================================================
fig = plt.figure(figsize=(7.0, 5.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], width_ratios=[1.0, 1.0],
                      hspace=0.26, wspace=0.16)

# --- Panel A: Visual comparison (Ancestral Table 11 vs Tardisphaera 4-Stop) ---
axA = fig.add_subplot(gs[0, :])
axA.axis("off")
axA.set_xlim(0, 20); axA.set_ylim(0, 7.6)
panel_label(axA, "A", x=-0.02, y=1.05)
axA.text(0.45, 7.50, "CGA reassignment (Arg $\\rightarrow$ Stop) at the trpB–trpA junction",
         fontsize=8.3, fontweight="bold", color=C_INK, va="top")

# Left card: Ancestral
axA.add_patch(FancyBboxPatch((0.15, 0.25), 9.45, 6.45, boxstyle="round,pad=0.10",
                             fc="white", ec=C_INK, lw=0.9, zorder=0))
axA.add_patch(FancyBboxPatch((0.15, 5.92), 9.45, 0.78, boxstyle="round,pad=0.05",
                             fc=C_PETROL_LT, ec="none", zorder=1))
axA.text(4.87, 6.31, "Ancestral archaea (Table 11)", ha="center", va="center",
         fontsize=7.4, fontweight="bold", color=C_PETROL, zorder=2)

# Ribosome left
axA.add_patch(Ellipse((4.20, 3.60), 4.7, 2.55, fc="#E4F0F7", ec=C_PETROL_MD, lw=0.9, zorder=1))
axA.add_patch(Ellipse((4.20, 1.78), 4.3, 1.35, fc="#EDF5FA", ec=C_PETROL_MD, lw=0.9, zorder=1))
axA.text(2.25, 4.35, "50S", fontsize=6.4, fontweight="bold", color=C_INK)
axA.text(2.25, 1.42, "30S", fontsize=6.4, fontweight="bold", color=C_INK)

# mRNA left
axA.plot([0.65, 9.05], [2.05, 2.05], color=C_OCHRE, lw=2.3, solid_capstyle="round", zorder=2)
axA.text(0.52, 2.05, "5'", ha="right", va="center", fontsize=6.4, fontweight="bold", color=C_INK)
axA.text(9.18, 2.05, "3'", ha="left", va="center", fontsize=6.4, fontweight="bold", color=C_INK)
for cx_b, cod, bg, ec_b, fg in [
    (2.55, "ACG", "white", C_RULE, C_INK),
    (4.20, "CGA", C_SAGE_LT, C_SAGE, C_SAGE),
    (5.85, "UGG", "white", C_RULE, C_INK),
]:
    axA.add_patch(FancyBboxPatch((cx_b-0.64, 1.72), 1.28, 0.66, boxstyle="round,pad=0.03",
                                 fc=bg, ec=ec_b, lw=0.95 if cod=="CGA" else 0.6, zorder=3))
    axA.text(cx_b, 2.05, cod, ha="center", va="center", family="monospace",
             fontsize=7.0, fontweight="bold", color=fg, zorder=4)

p37x, p37y = draw_trna_cloverleaf(axA, 4.20, 3.60, scale=0.95, color=C_SAGE, fill=C_SAGE_LT, muted=False, mutated=False)
axA.add_patch(Circle((4.20, 4.86), 0.31, fc=C_SAGE, ec="white", lw=0.75, zorder=6))
axA.text(4.20, 4.86, "Arg", ha="center", va="center", fontsize=6.0, fontweight="bold", color="white", zorder=7)
for px, py, aa in [(3.05, 5.15, "T"), (2.48, 5.42, "I"), (1.90, 5.50, "G"), (1.32, 5.38, "E")]:
    axA.add_patch(Circle((px, py), 0.25, fc=C_PETROL_MD, ec=C_PETROL, lw=0.55, zorder=5))
    axA.text(px, py, aa, ha="center", va="center", fontsize=5.8, fontweight="bold", color=C_PETROL, zorder=6)
axA.annotate("", xy=(3.82, 4.92), xytext=(3.34, 5.08), arrowprops=dict(arrowstyle="->", color=C_SAGE, lw=0.95))

axA.annotate("tRNA-Arg(UCG)\nm$^1$G37 intact", xy=(p37x+0.05, p37y), xytext=(5.75, 3.70),
             fontsize=6.5, fontweight="bold", color=C_SAGE, va="center",
             arrowprops=dict(arrowstyle="->", color=C_SAGE, lw=0.85, connectionstyle="arc3,rad=-0.15"))

# WT aRF1 outside
axA.add_patch(FancyBboxPatch((7.15, 4.65), 1.95, 0.85, boxstyle="round,pad=0.07",
                             fc="white", ec=C_PETROL_MD, lw=0.85, ls="--", zorder=3))
axA.text(8.12, 5.08, "WT aRF1", ha="center", va="center", fontsize=6.5, fontweight="bold", color=C_PETROL)

# Right card: Tardisphaera
axA.add_patch(FancyBboxPatch((10.15, 0.25), 9.70, 6.45, boxstyle="round,pad=0.10",
                             fc=C_TERRA_LT, ec=C_INK, lw=0.9, zorder=0))
axA.add_patch(FancyBboxPatch((10.15, 5.92), 9.70, 0.78, boxstyle="round,pad=0.05",
                             fc="#EDD0D1", ec="none", zorder=1))
axA.text(15.00, 6.31, "Tardisphaera (4-stop code)", ha="center", va="center",
         fontsize=7.4, fontweight="bold", color=C_TERRA, zorder=2)

# Ribosome right
axA.add_patch(Ellipse((13.95, 3.60), 4.65, 2.55, fc="#F2DCDD", ec=C_TERRA_MD, lw=0.9, zorder=1))
axA.add_patch(Ellipse((13.95, 1.78), 4.25, 1.35, fc="#F8ECEC", ec=C_TERRA_MD, lw=0.9, zorder=1))
axA.text(15.70, 4.35, "50S", fontsize=6.4, fontweight="bold", color=C_INK)
axA.text(12.05, 1.42, "30S", fontsize=6.4, fontweight="bold", color=C_INK)

# mRNA right (true 1-nt overlapping CG[A]TG junction)
axA.plot([10.65, 17.25], [2.05, 2.05], color=C_OCHRE, lw=2.3, solid_capstyle="round", zorder=2)
# ACG upstream codon
axA.add_patch(FancyBboxPatch((11.48, 1.72), 1.24, 0.66, boxstyle="round,pad=0.03",
                             fc="white", ec=C_RULE, lw=0.6, zorder=3))
axA.text(12.10, 2.05, "ACG", ha="center", va="center", family="monospace",
         fontsize=7.0, fontweight="bold", color=C_INK, zorder=4)
# Overlapping CGA (upper-left) and ATG (lower-right) sharing the central 'A'
axA.add_patch(FancyBboxPatch((13.06, 1.88), 1.38, 0.56, boxstyle="round,pad=0.03",
                             fc=C_TERRA, ec=C_TERRA, lw=0.95, zorder=3))
axA.add_patch(FancyBboxPatch((13.96, 1.56), 1.38, 0.56, boxstyle="round,pad=0.03",
                             fc=C_SAGE_LT, ec=C_SAGE, lw=0.95, zorder=3))
axA.text(13.52, 2.16, "C G", ha="center", va="center", family="monospace",
         fontsize=6.9, fontweight="bold", color="white", zorder=5)
axA.text(14.88, 1.84, "T G", ha="center", va="center", family="monospace",
         fontsize=6.9, fontweight="bold", color=C_SAGE, zorder=5)
# Shared 'A' tile at the overlap
axA.add_patch(FancyBboxPatch((13.99, 1.62), 0.42, 0.78, boxstyle="round,pad=0.02",
                             fc=C_INK, ec="white", lw=0.75, zorder=4))
axA.text(14.20, 2.01, "A", ha="center", va="center", family="monospace",
         fontsize=7.1, fontweight="bold", color="white", zorder=6)
axA.text(14.35, 0.72, "CGATG 1-nt overlap (trpB stop / trpA start)", ha="center", va="center",
         fontsize=6.2, fontweight="bold", color=C_TERRA)

# Remodeled aRF1 docked cleanly in A-site
arf_pts = [(13.32, 2.48), (14.38, 2.48), (15.08, 3.85), (14.78, 4.82), (12.92, 4.82), (12.62, 3.85)]
axA.add_patch(Polygon(arf_pts, closed=True, fc=C_TERRA, ec="#67090D", lw=0.95, alpha=0.94, zorder=5))
axA.text(13.85, 4.10, "Remodeled\naRF1", ha="center", va="center", fontsize=6.1, fontweight="bold", color="white", zorder=6)
axA.text(13.85, 3.06, "F34 / N60\nY129", ha="center", va="center", fontsize=5.1, fontweight="bold", color="#F6E8E8", zorder=6)
axA.text(13.85, 5.04, "GGQ", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=C_TERRA)

# Released TrpB peptide
for px, py, aa in [(12.35, 5.25, "T"), (11.78, 5.42, "I"), (11.20, 5.42, "G"), (10.65, 5.25, "E")]:
    axA.add_patch(Circle((px, py), 0.24, fc=C_PETROL, ec="white", lw=0.55, zorder=5))
    axA.text(px, py, aa, ha="center", va="center", fontsize=5.7, fontweight="bold", color="white", zorder=6)
axA.annotate("trpB release", xy=(12.98, 4.78), xytext=(11.05, 4.45),
             fontsize=6.3, fontweight="bold", color=C_PETROL, ha="center", va="center",
             arrowprops=dict(arrowstyle="<-", color=C_PETROL, lw=0.9, ls="--"))

# Weakened tRNA-Arg(UCG) off to right
p37x2, p37y2 = draw_trna_cloverleaf(axA, 18.05, 4.50, scale=0.86, color=C_MUTED, fill="white", muted=True, mutated=True)
axA.annotate("Weakened tRNA\nG37$\\rightarrow$A37", xy=(p37x2, p37y2 - 0.08), xytext=(18.05, 3.02),
             fontsize=6.3, fontweight="bold", color=C_TERRA, ha="center", va="top",
             arrowprops=dict(arrowstyle="->", color=C_TERRA, lw=0.85))

# --- Panel B: Ultra-clean aRF1 Decoding Pocket Schematic ---
axB = fig.add_subplot(gs[1, 0])
axB.axis("off")
axB.set_xlim(0, 10); axB.set_ylim(0, 7.6)
panel_label(axB, "B", x=-0.04, y=1.06)
axB.text(0.45, 7.50, "aRF1 triple-loop pocket (U1 $\\rightarrow$ U1/C1)", fontsize=8.1, fontweight="bold", color=C_INK, va="top")

axB.add_patch(FancyBboxPatch((0.10, 0.15), 9.80, 6.55, boxstyle="round,pad=0.10",
                             fc="none", ec="none", lw=0, zorder=0))

# Central 3-base codon tiles
for bx, base, fc, ec, tc in [
    (2.90, "C1 / U1", C_TERRA, C_TERRA, "white"),
    (5.00, "G2",      C_PETROL_LT, C_PETROL, C_PETROL),
    (7.10, "A3",      C_PETROL_LT, C_PETROL, C_PETROL),
]:
    axB.add_patch(FancyBboxPatch((bx-0.88, 3.10), 1.76, 0.90, boxstyle="round,pad=0.06",
                                 fc=fc, ec=ec, lw=0.95, zorder=4))
    axB.text(bx, 3.55, base, ha="center", va="center", family="monospace",
             fontsize=7.3, fontweight="bold", color=tc, zorder=5)

# Top: TASNIKS
axB.add_patch(FancyBboxPatch((1.05, 5.05), 5.00, 1.18, boxstyle="round,pad=0.07",
                             fc=C_PETROL_LT, ec=C_PETROL, lw=0.95, zorder=3))
axB.text(3.55, 5.84, "TASNIKS", ha="center", va="center", fontsize=7.2, fontweight="bold", color=C_PETROL)
axB.text(3.55, 5.36, "S60 $\\rightarrow$ N / G", ha="center", va="center", fontsize=6.7, fontweight="bold", color=C_TERRA)
axB.annotate("", xy=(2.90, 4.08), xytext=(2.90, 5.00), arrowprops=dict(arrowstyle="<->", color=C_TERRA, lw=1.05))
axB.text(3.25, 4.55, "2.66 Å (K63)", ha="left", va="center", fontsize=6.1, color=C_INK)

# Right micro-badge for human homology
axB.text(8.05, 5.64, "Human eRF1\n48% Domain-1 id", ha="center", va="center", fontsize=6.1,
         color=C_INK, linespacing=1.35)

# Bottom-left: GTS
axB.add_patch(FancyBboxPatch((0.55, 0.72), 4.05, 1.32, boxstyle="round,pad=0.07",
                             fc=C_TERRA_LT, ec=C_TERRA, lw=0.95, zorder=3))
axB.text(2.58, 1.66, "GTS loop", ha="center", va="center", fontsize=7.0, fontweight="bold", color=C_TERRA)
axB.text(2.58, 1.12, "L34 $\\rightarrow$ F,  I35 $\\rightarrow$ V", ha="center", va="center", fontsize=6.6, fontweight="bold", color=C_INK)

# Bottom-right: YxCxxxF
axB.add_patch(FancyBboxPatch((5.40, 0.72), 4.05, 1.32, boxstyle="round,pad=0.07",
                             fc=C_SAGE_LT, ec=C_SAGE, lw=0.95, zorder=3))
axB.text(7.42, 1.66, "YxCxxxF loop", ha="center", va="center", fontsize=7.0, fontweight="bold", color=C_SAGE)
axB.text(7.42, 1.12, "V129 $\\rightarrow$ Y", ha="center", va="center", fontsize=6.6, fontweight="bold", color=C_INK)

# Direct packing & codon contact arrows
axB.annotate("", xy=(5.34, 1.38), xytext=(4.66, 1.38), arrowprops=dict(arrowstyle="<->", color=C_INK, lw=1.15))
axB.text(5.00, 2.38, "3.1–3.8 Å", ha="center", va="center", fontsize=6.2, fontweight="bold", color=C_INK)
axB.annotate("", xy=(5.10, 3.04), xytext=(6.65, 2.10), arrowprops=dict(arrowstyle="->", color=C_SAGE, lw=0.9))
axB.annotate("", xy=(7.10, 3.04), xytext=(7.40, 2.10), arrowprops=dict(arrowstyle="->", color=C_SAGE, lw=0.9))

# --- Panel C: Minimalist Proposed aRF1 R123 Homeostatic Clamp ---
axC = fig.add_subplot(gs[1, 1])
axC.axis("off")
axC.set_xlim(0, 10); axC.set_ylim(0, 7.6)
panel_label(axC, "C", x=-0.04, y=1.06)
axC.text(0.45, 7.50, "Proposed aRF1 negative feedback", fontsize=8.1, fontweight="bold", color=C_INK, va="top")

axC.add_patch(FancyBboxPatch((0.10, 0.15), 9.80, 6.55, boxstyle="round,pad=0.10",
                             fc="none", ec="none", lw=0, zorder=0))

# Single-copy aRF1 mRNA bar
axC.text(5.0, 6.26, "aRF1 mRNA", ha="center", va="center", fontsize=6.8, fontweight="bold", color=C_INK)
axC.add_patch(FancyBboxPatch((0.55, 5.18), 8.90, 0.72, boxstyle="round,pad=0.04",
                             fc="white", ec=C_PETROL, lw=0.85, zorder=2))
axC.text(1.98, 5.54, "Domain 1", ha="center", va="center", fontsize=6.5, fontweight="bold", color=C_PETROL, zorder=3)
axC.add_patch(FancyBboxPatch((3.55, 5.24), 2.30, 0.60, boxstyle="round,pad=0.03",
                             fc=C_TERRA, ec="#67090D", lw=0.8, zorder=3))
axC.text(4.70, 5.54, "R123 [CGA]", ha="center", va="center", family="monospace",
         fontsize=6.4, fontweight="bold", color="white", zorder=4)
axC.text(7.72, 5.54, "GGQ + C-term", ha="center", va="center", fontsize=6.5, fontweight="bold", color=C_SAGE, zorder=3)

# Two clean branches
axC.annotate("", xy=(2.60, 4.18), xytext=(4.40, 5.14),
             arrowprops=dict(arrowstyle="->", color=C_TERRA, lw=1.3, connectionstyle="arc3,rad=0.14"))
axC.annotate("", xy=(7.40, 4.18), xytext=(5.00, 5.14),
             arrowprops=dict(arrowstyle="->", color=C_SAGE, lw=1.3, connectionstyle="arc3,rad=-0.14"))

# High [aRF1] card
axC.add_patch(FancyBboxPatch((0.55, 1.35), 4.10, 2.72, boxstyle="round,pad=0.08",
                             fc=C_TERRA_LT, ec=C_TERRA, lw=0.95, zorder=2))
axC.text(2.60, 3.64, "High [aRF1]", ha="center", va="center", fontsize=7.2, fontweight="bold", color=C_TERRA)
axC.add_patch(FancyBboxPatch((1.12, 2.72), 1.65, 0.42, boxstyle="round,pad=0.02", fc=C_TERRA, ec="none", zorder=3))
axC.text(1.94, 2.93, "Truncated", ha="center", va="center", fontsize=6.0, fontweight="bold", color="white", zorder=4)
axC.text(2.90, 2.93, "no GGQ", ha="left", va="center", fontsize=5.8, fontweight="bold", color=C_TERRA)
axC.text(2.60, 1.95, "Self-termination\n$\\rightarrow$ $\\downarrow$ [aRF1]", ha="center", va="center",
         fontsize=6.6, fontweight="bold", color=C_INK, linespacing=1.35)

# Low [aRF1] card
axC.add_patch(FancyBboxPatch((5.35, 1.35), 4.10, 2.72, boxstyle="round,pad=0.08",
                             fc=C_SAGE_LT, ec=C_SAGE, lw=0.95, zorder=2))
axC.text(7.40, 3.64, "Low [aRF1]", ha="center", va="center", fontsize=7.2, fontweight="bold", color=C_SAGE)
axC.add_patch(FancyBboxPatch((5.85, 2.72), 3.10, 0.42, boxstyle="round,pad=0.02", fc=C_SAGE, ec="none", zorder=3))
axC.text(7.40, 2.93, "Full-length (+GGQ)", ha="center", va="center", fontsize=6.0, fontweight="bold", color="white", zorder=4)
axC.text(7.40, 1.95, "A37 tRNA readthrough\n$\\rightarrow$ $\\uparrow$ [aRF1]", ha="center", va="center",
         fontsize=6.6, fontweight="bold", color=C_INK, linespacing=1.35)

# Homeostasis double arrow + minimalist footer
axC.annotate("", xy=(5.30, 2.72), xytext=(4.70, 2.72), arrowprops=dict(arrowstyle="<->", color=C_INK, lw=1.15))
axC.text(5.00, 0.68, "Homeostatic clamp (inferred; analogous to bacterial RF2)",
         ha="center", va="center", fontsize=6.1, style="italic", color=C_INK)

save_fig(fig, "fig1_conceptual_overview")

# ===========================================================================
# FIGURE 2 (7.0 x 5.8 in): DISCOVERY & CLADE-WIDE VALIDATION (CLEANER LABELS)
# ===========================================================================
fig = plt.figure(figsize=(7.0, 5.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.38], width_ratios=[1.20, 1.0],
                      hspace=0.38, wspace=0.34)

axA = fig.add_subplot(gs[0, 0])
despine(axA)
bac_x, bac_y, arc_x, arc_y = [], [], [], []
tm_pt = None
for r in all_scan:
    gc = float(r["gc"]); sc = float(r["s2stop_score"])
    y = max(sc, 0.8)
    if r["ncbi_acc"] == "GCA_050886295.1":
        tm_pt = (gc, sc)
    elif r["domain"] == "Archaea":
        arc_x.append(gc); arc_y.append(y)
    else:
        bac_x.append(gc); bac_y.append(y)

bac_y_j = [y * rng.uniform(0.76, 1.12) if y <= 1.0 else y for y in bac_y]
arc_y_j = [y * rng.uniform(0.76, 1.12) if y <= 1.0 else y for y in arc_y]

axA.scatter(bac_x, bac_y_j, s=5.5, color=C_GRAY, alpha=0.45, edgecolors="none", label="Bacteria (1,843)")
axA.scatter(arc_x, arc_y_j, s=9.0, color=C_PETROL, alpha=0.68, edgecolors="none", label="Archaea (495)")
if tm_pt:
    axA.scatter([tm_pt[0]], [tm_pt[1]], s=50, color=C_TERRA, edgecolors=C_INK, lw=0.75, zorder=10,
                label="Tardisphaera")
    axA.annotate(f"T. miroshnichenkoae\nCGA: {tm_pt[1]:,.0f}$\\times$",
                 xy=tm_pt, xytext=(56.5, 780), fontsize=6.8, fontweight="bold", color=C_TERRA,
                 arrowprops=dict(arrowstyle="->", color=C_TERRA, lw=0.85, connectionstyle="arc3,rad=0.18"))

axA.axhline(100, color=C_RULE, ls="--", lw=0.7, zorder=1)
axA.text(22.0, 125, "87.6$\\times$ max bg", fontsize=6.2, color=C_INK)
axA.set_yscale("log"); axA.set_ylim(0.55, 16000); axA.set_xlim(20, 78)
axA.set_xlabel("Genome GC (%)"); axA.set_ylabel("Peak C-term enrichment ($\\times$)")
axA.set_title("Prokaryome scan (n = 2,339)")
axA.legend(loc="upper left", markerscale=1.0, fontsize=6.4, handletextpad=0.3, borderpad=0.15)
panel_label(axA, "A", x=-0.19, y=1.11)

axB = fig.add_subplot(gs[0, 1])
despine(axB)
uba_cga = [float(r["cga_pct_arg"]) for r in uba168]
sis_cga = [float(r["cga_pct_arg"]) for r in mars_sis]
_, p_mw = stats.mannwhitneyu(uba_cga, sis_cga, alternative="two-sided")

bp = axB.boxplot([sis_cga, uba_cga], positions=[0, 1], widths=0.42, patch_artist=True,
                 showfliers=False, medianprops=dict(color=C_INK, lw=1.15),
                 boxprops=dict(lw=0.75, color=C_MUTED), whiskerprops=dict(lw=0.75, color=C_MUTED),
                 capprops=dict(lw=0.75, color=C_MUTED))
bp["boxes"][0].set_facecolor(C_PETROL_LT)
bp["boxes"][1].set_facecolor(C_TERRA_LT)

axB.scatter(rng.normal(0, 0.075, size=len(sis_cga)), sis_cga, s=19, color=C_PETROL, alpha=0.88, edgecolors="white", lw=0.35, zorder=5)
axB.scatter(rng.normal(1, 0.075, size=len(uba_cga)), uba_cga, s=23, color=C_TERRA, alpha=0.92, edgecolors="white", lw=0.35, zorder=5)

axB.plot([0, 0, 1, 1], [15.5, 20, 20, 15.5], color=C_MUTED, lw=0.75)
axB.text(0.5, 23, f"~100$\\times$\nP = {p_mw:.1e}", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=C_INK)

axB.set_yscale("log"); axB.set_ylim(0.009, 68)
axB.set_xticks([0, 1])
axB.set_xticklabels([f"Sister\n(n = {len(mars_sis)})", f"f__UBA168\n(n = {len(uba168)})"], fontsize=7.0)
axB.set_ylabel("Internal CGA (% of Arg)")
axB.set_title("Internal CGA depletion")
panel_label(axB, "B", x=-0.23, y=1.11)

axC = fig.add_subplot(gs[1, :])
despine(axC)
uba_sorted = sorted(uba168, key=lambda r: float(r["cga_pct_stop"]), reverse=True)
sis_by_gen = {}
for r in mars_sis:
    sis_by_gen.setdefault(r["genus"], []).append(r)
sis_reps = []
for g in sorted(sis_by_gen.keys()):
    sis_reps.extend(sorted(sis_by_gen[g], key=lambda x: -float(x["comp"]))[:2])
sis_reps = sis_reps[:6]

plot_rows = uba_sorted + sis_reps
labels, p_cga, p_tga, p_tag, p_taa = [], [], [], [], []
for r in plot_rows:
    tot = max(int(r["stop_tot"]), 1)
    p_cga.append(100.0 * int(r["stop_CGA"]) / tot)
    p_tga.append(100.0 * int(r["stop_TGA"]) / tot)
    p_tag.append(100.0 * int(r["stop_TAG"]) / tot)
    p_taa.append(100.0 * int(r["stop_TAA"]) / tot)
    acc = r["ncbi_acc"]
    if acc == "GCA_050886295.1":
        lbl = "T. miroshnichenkoae MP-3918T*"
    elif acc == "GCA_046635845.1":
        lbl = "T. saccharovorans AK-3817T*"
    elif r["family"] == "f__UBA168":
        tag = " (TAGNIKSR)" if r["arf1_tasniks"] == "TAGNIKSR" else ""
        lbl = f"{acc}{tag}"
    else:
        lbl = f"{r['genus'].replace('g__','')} ({acc})"
    labels.append(lbl)

y_coords = np.array([i if i < len(uba_sorted) else i + 0.85 for i in range(len(plot_rows))])
p_cga = np.array(p_cga); p_tga = np.array(p_tga); p_tag = np.array(p_tag); p_taa = np.array(p_taa)

axC.barh(y_coords, p_cga, height=0.72, color=C_TERRA, label="CGA (new stop)")
axC.barh(y_coords, p_tga, left=p_cga, height=0.72, color=C_PETROL, label="TGA")
axC.barh(y_coords, p_tag, left=p_cga+p_tga, height=0.72, color=C_SAGE, label="TAG")
axC.barh(y_coords, p_taa, left=p_cga+p_tga+p_tag, height=0.72, color=C_OCHRE, label="TAA")

for yc, pc, r in zip(y_coords, p_cga, plot_rows):
    if pc >= 8.0:
        axC.text(pc / 2.0, yc, f"{pc:.1f}%", va="center", ha="center", color="white", fontsize=6.1, fontweight="bold")
    enr = float(r["s2stop_score"])
    enr_txt = f"{enr:,.0f}$\\times$" if enr >= 100 else "$\\leq$1$\\times$"
    axC.text(101.5, yc, enr_txt, va="center", ha="left", fontsize=6.2,
             fontweight="bold" if enr >= 100 else "normal",
             color=C_TERRA if enr >= 100 else C_INK)

axC.axhline(len(uba_sorted) - 0.08, color=C_MUTED, ls=":", lw=0.8)
axC.set_yticks(y_coords); axC.set_yticklabels(labels, fontsize=6.4)
for tick, r in zip(axC.get_yticklabels(), plot_rows):
    if r["ncbi_acc"] in ("GCA_050886295.1", "GCA_046635845.1"):
        tick.set_fontweight("bold"); tick.set_color(C_TERRA)
    elif r["family"] != "f__UBA168":
        tick.set_color(C_INK)

axC.invert_yaxis(); axC.set_xlim(0, 114)
axC.set_xlabel("Conserved C-terminal stop codon usage (%)")
axC.set_title("C-terminal stop composition across f__UBA168 vs. sister clade")
axC.legend(loc="upper center", bbox_to_anchor=(0.45, -0.16), ncol=4, fontsize=7.0)
panel_label(axC, "C", x=-0.10, y=1.06)

save_fig(fig, "fig2_discovery_and_clade")

# ===========================================================================
# FIGURE 3 (7.0 x 5.4 in): GENOMIC TERMINATION PROOF (DE-TEXTED & CRISP)
# ===========================================================================
fig = plt.figure(figsize=(7.0, 5.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.08], width_ratios=[1.05, 1.12],
                      hspace=0.40, wspace=0.28)

axA = fig.add_subplot(gs[0, 0])
despine(axA)
l11 = np.array(cp_data["orfs_table11_lens"])
lcga = np.array(cp_data["orfs_table11_cga_lens"])
bins = np.linspace(100, 900, 33)
axA.hist(l11, bins=bins, color=C_GRAY, alpha=0.50, edgecolor="white", lw=0.35, label="Table 11")
axA.hist(lcga, bins=bins, color=C_TERRA, alpha=0.72, edgecolor="white", lw=0.35, label="+ CGA = Stop")
axA.axvline(np.median(l11), color=C_MUTED, ls="--", lw=0.9)
axA.axvline(np.median(lcga), color=C_TERRA, ls="--", lw=0.95)
axA.annotate(f"$-${len(l11)-len(lcga)} ORFs\n174$\\rightarrow$226 aa",
             xy=(np.median(lcga), 400), xytext=(265, 455), fontsize=6.6, fontweight="bold", color=C_TERRA,
             arrowprops=dict(arrowstyle="->", color=C_TERRA, lw=0.85))

ax_in = axA.inset_axes([0.55, 0.25, 0.43, 0.37])
despine(ax_in)
st_map = cp_data["orfs_table11_cga_stops"]
st_ord = ["TGA", "CGA", "TAA", "TAG"]
st_cols = [C_PETROL, C_TERRA, C_OCHRE, C_SAGE]
st_vals = [st_map.get(k, 0) for k in st_ord]
bars = ax_in.bar(np.arange(len(st_ord)), st_vals, color=st_cols, width=0.60)
ax_in.set_xticks(np.arange(len(st_ord))); ax_in.set_xticklabels(st_ord, fontsize=6.0)
for b, v in zip(bars, st_vals):
    ax_in.text(b.get_x()+b.get_width()/2, v+22, str(v), ha="center", va="bottom", fontsize=6.0, fontweight="bold")
ax_in.set_ylim(0, max(st_vals)*1.28); ax_in.tick_params(axis="y", labelsize=5.8)

axA.set_xlabel("ORF length (aa, $\\geq$100 aa)"); axA.set_ylabel("ORFs on CP117708.1")
axA.set_title("Whole-chromosome ORF restoration")
axA.legend(loc="upper right", fontsize=6.5, borderpad=0.1)
panel_label(axA, "A", x=-0.18, y=1.10)

axB = fig.add_subplot(gs[0, 1])
despine(axB)
pt = cp_data["polyt_tm"]
cats = ["CGA", "TGA", "TAG", "TAA", "SENSE_BG"]
cat_lbls = ["CGA", "TGA", "TAG", "TAA", "Sense"]
cat_cols = [C_TERRA, C_PETROL, C_SAGE, C_OCHRE, C_GRAY]
ys, elo, ehi = [], [], []
for c in cats:
    k, n = pt.get(c, [0, 1])
    p, lo, hi = wilson_ci(k, n)
    ys.append(p*100); elo.append((p-lo)*100); ehi.append((hi-p)*100)

x_b = np.arange(len(cats))
axB.bar(x_b, ys, color=cat_cols, width=0.55, alpha=0.92, edgecolor=C_INK, lw=0.45)
axB.errorbar(x_b, ys, yerr=[elo, ehi], fmt="none", ecolor=C_INK, elinewidth=0.85, capsize=2.3)
for xi, yv, eh in zip(x_b, ys, ehi):
    axB.text(xi, yv + eh + 2.0, f"{yv:.1f}%", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_INK)

k_cga, n_cga = pt["CGA"]; k_bg, n_bg = pt["SENSE_BG"]
_, p_fish = stats.fisher_exact([[k_cga, n_cga - k_cga], [k_bg, n_bg - k_bg]], alternative="greater")
axB.plot([0, 0, 4, 4], [54, 58, 58, 54], color=C_MUTED, lw=0.75)
axB.text(2.0, 60, f"P = {p_fish:.1e}", ha="center", va="bottom", fontsize=6.8, fontweight="bold")

axB.set_xticks(x_b); axB.set_xticklabels(cat_lbls, fontsize=7.0)
axB.set_ylim(0, 70); axB.set_ylabel("Downstream TTTT (%)")
axB.set_title("Archaeal poly-T terminators")
panel_label(axB, "B", x=-0.18, y=1.10)

axC = fig.add_subplot(gs[1, 0])
despine(axC)
ctx_groups = [
    ("CGA\nMP-3918", cp_data["ctx4_tm"].get("CGA", {})),
    ("CGA\n049966815", cp_data["ctx4_81"].get("CGA", {})),
    ("TGA", cp_data["ctx4_tm"].get("TGA", {})),
    ("TAG", cp_data["ctx4_tm"].get("TAG", {})),
    ("TAA", cp_data["ctx4_tm"].get("TAA", {})),
]
bases = ["A", "C", "G", "T"]
b_cols = {"A": C_SAGE, "C": C_PETROL, "G": C_OCHRE, "T": C_TERRA}
x_c = np.arange(len(ctx_groups))
bottom = np.zeros(len(ctx_groups))
for b in bases:
    vals = np.array([100.0 * d.get(b, 0) / max(sum(d.values()), 1) for _, d in ctx_groups])
    axC.bar(x_c, vals, bottom=bottom, width=0.55, color=b_cols[b], alpha=0.92, label=f"+4 {b}")
    for xi, v, bot in zip(x_c, vals, bottom):
        if v >= 15:
            axC.text(xi, bot + v/2, f"{v:.0f}%", ha="center", va="center", color="white", fontsize=6.1, fontweight="bold")
    bottom += vals

axC.set_xticks(x_c); axC.set_xticklabels([g[0] for g in ctx_groups], fontsize=6.5)
axC.set_ylim(0, 108); axC.set_ylabel("+4 base (%)")
axC.set_title("+4 context independence")
axC.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=4, fontsize=6.7, handletextpad=0.3, columnspacing=1.0)
panel_label(axC, "C", x=-0.18, y=1.08)

# --- Panel D: Ultra-clean Genome-Browser Tracks (Zero Prose!) ---
axD = fig.add_subplot(gs[1, 1])
axD.axis("off")
axD.set_xlim(0, 10.6); axD.set_ylim(0, 10.0)
axD.set_title("Operon boundaries & stop swaps", pad=4)
panel_label(axD, "D", x=-0.09, y=1.08)

# Track 1: trpB -> trpA CGATG
axD.text(0.35, 9.36, "trpB–trpA junction", fontsize=6.8, fontweight="bold", color=C_INK, va="center")
axD.text(10.25, 9.36, "CP117708.1", fontsize=6.0, family="monospace", color=C_INK, ha="right", va="center")

axD.plot([0.35, 10.25], [8.15, 8.15], color=C_RULE, lw=1.0, zorder=1)
draw_gene_arrow(axD, 0.45, 5.28, 8.42, 0.72, fc=C_PETROL_LT, ec=C_PETROL, label="trpB", text_col=C_PETROL, fontsize=6.8, tip=0.32)
draw_gene_arrow(axD, 5.22, 10.15, 7.82, 0.72, fc=C_SAGE_LT, ec=C_SAGE, label="trpA", text_col=C_SAGE, fontsize=6.8, tip=0.32)

axD.add_patch(Rectangle((0.35, 6.08), 9.90, 0.90, fc="white", ec=C_RULE, lw=0.65, zorder=2))
seq_nt = list("GGGATCACGCGATGGC")
x_nt0 = 0.78; dx_nt = 0.58
axD.add_patch(FancyBboxPatch((x_nt0 + 9*dx_nt - 0.25, 6.48), 3*dx_nt - 0.08, 0.42, boxstyle="round,pad=0.02",
                             fc=C_TERRA, ec="none", alpha=0.92, zorder=3))
axD.add_patch(FancyBboxPatch((x_nt0 + 11*dx_nt - 0.25, 6.12), 3*dx_nt - 0.08, 0.40, boxstyle="round,pad=0.02",
                             fc=C_SAGE, ec="none", alpha=0.88, zorder=3))
for idx_b, ch in enumerate(seq_nt):
    bx = x_nt0 + idx_b * dx_nt
    col = "white" if idx_b in (9, 10, 11, 12, 13) else C_INK
    by = 6.68 if idx_b in (9, 10) else (6.32 if idx_b in (12, 13) else 6.52)
    axD.text(bx, by, ch, ha="center", va="center", family="monospace", fontsize=6.5, fontweight="bold", color=col, zorder=5)
axD.add_patch(FancyBboxPatch((x_nt0 + 11*dx_nt - 0.24, 6.13), 0.48, 0.76, boxstyle="round,pad=0.01",
                             fc=C_INK, ec="white", lw=0.6, zorder=4))
axD.text(x_nt0 + 11*dx_nt, 6.52, "A", ha="center", va="center", family="monospace", fontsize=6.7, fontweight="bold", color="white", zorder=6)

axD.text(x_nt0 + 10.0*dx_nt, 5.62, "CGA stop", ha="right", va="center", fontsize=6.1, fontweight="bold", color=C_TERRA)
axD.text(x_nt0 + 11.9*dx_nt, 5.62, "ATG start", ha="left", va="center", fontsize=6.1, fontweight="bold", color=C_SAGE)
axD.plot([5.25, x_nt0 + 11*dx_nt], [7.46, 6.98], color=C_MUTED, ls=":", lw=0.75, zorder=2)

# Track 2: Ribosomal operon stop swaps
axD.text(0.35, 4.40, "Ribosomal operon stop swaps", fontsize=6.8, fontweight="bold", color=C_INK, va="center")

y_r1 = 3.22
axD.text(0.35, y_r1, "049966815", ha="left", va="center", fontsize=6.1, fontweight="bold", color=C_TERRA)
axD.plot([2.25, 10.25], [y_r1, y_r1], color=C_RULE, lw=0.9, zorder=1)
for gx0, gx1, gnm, stp, scol in [(2.35, 4.35, "rpl7ae", "CGA", C_TERRA), (5.20, 7.20, "rps28e", "CGA", C_TERRA), (8.05, 9.75, "rpl24e", None, C_OCHRE)]:
    draw_gene_arrow(axD, gx0, gx1, y_r1, 0.68, fc=C_TERRA_LT if stp=="CGA" else C_PETROL_LT,
                    ec=C_TERRA if stp=="CGA" else C_PETROL, label=gnm, text_col=C_INK, fontsize=6.2, tip=0.25)
    if stp:
        axD.add_patch(FancyBboxPatch((gx1 + 0.06, y_r1 - 0.24), 0.72, 0.48, boxstyle="round,pad=0.02", fc=scol, ec="none", zorder=5))
        axD.text(gx1 + 0.42, y_r1, stp, ha="center", va="center", family="monospace", fontsize=5.7, fontweight="bold", color="white", zorder=6)

axD.annotate("", xy=(7.35, 2.34), xytext=(4.35, 2.34), arrowprops=dict(arrowstyle="->", color=C_TERRA, ls="--", lw=1.0), zorder=5)
axD.text(5.85, 2.08, "+249 bp readthrough (Table 11)", ha="center", va="top", fontsize=5.7, color=C_TERRA, style="italic",
         bbox=dict(fc="white", ec="none", pad=1.0), zorder=7)

y_r2 = 1.05
axD.text(0.35, y_r2, "MP-3918T", ha="left", va="center", fontsize=6.1, fontweight="bold", color=C_PETROL)
axD.plot([2.25, 10.25], [y_r2, y_r2], color=C_RULE, lw=0.9, zorder=1)
for gx0, gx1, gnm, stp, scol in [(2.35, 4.35, "rpl7ae", "TAA", C_OCHRE), (5.20, 7.20, "rps28e", "TGA", C_PETROL), (8.05, 9.75, "rpl24e", "TGA", C_PETROL)]:
    draw_gene_arrow(axD, gx0, gx1, y_r2, 0.68, fc=C_PETROL_LT, ec=C_PETROL, label=gnm, text_col=C_INK, fontsize=6.2, tip=0.25)
    axD.add_patch(FancyBboxPatch((gx1 + 0.06, y_r2 - 0.24), 0.72, 0.48, boxstyle="round,pad=0.02", fc=scol, ec="none", zorder=5))
    axD.text(gx1 + 0.42, y_r2, stp, ha="center", va="center", family="monospace", fontsize=5.7, fontweight="bold", color="white", zorder=6)

for sx in (4.77, 7.62):
    axD.plot([sx, sx], [y_r2 + 0.30, y_r1 - 0.30], color=C_MUTED, ls=":", lw=0.95, zorder=2)

save_fig(fig, "fig3_genomic_termination_proof")

# ===========================================================================
# FIGURE 4 (7.0 x 5.2 in): aRF1 TRIPLE-LOOP REMODELING & tRNA-Arg(UCG)
# ===========================================================================
fig = plt.figure(figsize=(7.0, 5.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], width_ratios=[1.0, 1.22],
                      hspace=0.42, wspace=0.26)

# Panel A: GTS pos 34 across all 418 anchored archaeal families
axA = fig.add_subplot(gs[0, 0])
despine(axA)
gts_cnt = arf1_sum.get("gts_all_pos34_counts", arf1_sum["gts_pos34_counts"])
nik_cnt = arf1_sum["tasniks_pos58_counts"]
n_gts = arf1_sum.get("n_gts_all_found", arf1_sum["n_gts_found"]); n_nik = arf1_sum["n_nik_found"]

gts_items = sorted(gts_cnt.items(), key=lambda kv: -kv[1])
aa_lbls = [k for k, _ in gts_items]; aa_vals = [v for _, v in gts_items]
aa_cols = [C_TERRA if k == "F" else C_PETROL for k in aa_lbls]
x_a = np.arange(len(aa_lbls))
bars = axA.bar(x_a, aa_vals, color=aa_cols, width=0.50, edgecolor=C_INK, lw=0.45)
for b, k, v in zip(bars, aa_lbls, aa_vals):
    axA.text(b.get_x()+b.get_width()/2, v + 8, str(v), ha="center", va="bottom",
             fontsize=6.8, fontweight="bold", color=C_TERRA if k=="F" else C_INK)

f_idx = aa_lbls.index("F")
axA.annotate("F34: 1/215 GxGTx\nF34+N/G60: 1/463\n(f__UBA168 only)", xy=(f_idx, 32), xytext=(1.85, 225),
             fontsize=6.2, fontweight="bold", color=C_TERRA, ha="center",
             arrowprops=dict(arrowstyle="->", color=C_TERRA, lw=0.9, connectionstyle="arc3,rad=-0.18"))

axA.set_xticks(x_a); axA.set_xticklabels([f"{k}34" for k in aa_lbls], fontsize=7.2)
axA.set_ylim(0, max(aa_vals)*1.20); axA.set_ylabel(f"Archaeal families (n = {n_gts})")
axA.set_title("GTS loop position 34")
panel_label(axA, "A", x=-0.20, y=1.10)

# Panel B: Clean color-tiled alignment of all 3 loops (NO redundant boxes!)
axB = fig.add_subplot(gs[0, 1])
axB.axis("off")
axB.set_xlim(0, 11.8); axB.set_ylim(0, 8.2)
axB.set_title("aRF1 decoding-loop alignment", pad=4)
panel_label(axB, "B", x=-0.06, y=1.10)

# Column headers
axB.text(0.10, 7.35, "Lineage / PDB", fontsize=6.8, fontweight="bold", color=C_INK)
axB.text(5.25, 7.35, "GTS", ha="center", fontsize=6.8, fontweight="bold", color=C_TERRA)
axB.text(7.85, 7.35, "TASNIKS", ha="center", fontsize=6.8, fontweight="bold", color=C_PETROL)
axB.text(10.45, 7.35, "YxCxxxF", ha="center", fontsize=6.8, fontweight="bold", color=C_SAGE)
axB.plot([0.10, 11.70], [6.92, 6.92], color=C_RULE, lw=0.8)

rows_aln = [
    ("Human eRF1 (3JAI)",  "GNGTSMIS", "TASNIKSR", "YLCDNKFH", C_INK,  [], [], []),
    ("A. pernix (3AGK)",   "APATVLLS", "ITDNIKLK", "YRTDKRFI", C_INK,  [], [], []),
    ("f__Marsarchaeaceae", "GRGTELIS", "TASNIKSK", "YRCDSKFV", C_PETROL, [], [], []),
    ("f__UBA168 (12/13)",  "GRGTEFVS", "TANNIKSR", "YRCDSRFY", C_TERRA,  [5,6], [2,7], [1,7]),
    ("GCA_049966815",      "GRGTEFVS", "TAGNIKSR", "YRCDSRFY", C_PLUM,   [5,6], [2,7], [1,7]),
]
char_dx = 0.27
for i, (nm, gts, nik, yxc, col, hg, hn, hy) in enumerate(rows_aln):
    yy = 6.10 - i * 1.12
    if i >= 3:
        axB.add_patch(FancyBboxPatch((0.05, yy-0.42), 11.65, 0.84, boxstyle="round,pad=0.03",
                                     fc=C_TERRA_LT if i==3 else C_PLUM_LT, ec="none", zorder=0))
    axB.text(0.12, yy, nm, fontsize=6.3, fontweight="bold" if i>=3 else "normal", color=col, va="center")
    for base_x, seq_s, hl_idx, hl_col in [(4.30, gts, hg, C_TERRA), (6.90, nik, hn, C_TERRA if i==3 else C_PLUM), (9.50, yxc, hy, C_SAGE)]:
        for j, ch in enumerate(seq_s):
            cx = base_x + j * char_dx
            if j in hl_idx:
                tile_c = C_TERRA if (seq_s==yxc and j==1) else hl_col
                axB.add_patch(FancyBboxPatch((cx-0.115, yy-0.27), 0.23, 0.54, boxstyle="round,pad=0.02",
                                             fc=tile_c, ec="none", zorder=2))
                axB.text(cx, yy, ch, ha="center", va="center", family="monospace", fontsize=6.5, fontweight="bold", color="white", zorder=3)
            else:
                axB.text(cx, yy, ch, ha="center", va="center", family="monospace", fontsize=6.4, fontweight="bold", color=col, zorder=3)

axB.text(4.30 + 5.5*char_dx, 0.55, "L34/I35", ha="center", fontsize=6.0, fontweight="bold", color=C_TERRA)
axB.text(6.90 + 2.0*char_dx, 0.55, "S60", ha="center", fontsize=6.0, fontweight="bold", color=C_PETROL)
axB.text(9.50 + 1.0*char_dx, 0.55, "R123*", ha="center", fontsize=6.0, fontweight="bold", color=C_TERRA)
axB.text(9.50 + 7.0*char_dx, 0.55, "V129", ha="center", fontsize=6.0, fontweight="bold", color=C_SAGE)

# Panel C: TASNIKS pos 60 (no giant text box!)
axC = fig.add_subplot(gs[1, 0])
despine(axC)
nik_items = sorted(nik_cnt.items(), key=lambda kv: -kv[1])[:10]
if not any(k == "N" for k, _ in nik_items) and "N" in nik_cnt:
    nik_items.append(("N", nik_cnt["N"]))
nk_lbls = [k for k, _ in nik_items]; nk_vals = [v for _, v in nik_items]
nk_cols = [C_TERRA if k == "N" else (C_PLUM if k == "G" else C_PETROL) for k in nk_lbls]
x_n = np.arange(len(nk_lbls))
bars_n = axC.bar(x_n, nk_vals, color=nk_cols, width=0.58, edgecolor=C_INK, lw=0.4)
for b, k, v in zip(bars_n, nk_lbls, nk_vals):
    axC.text(b.get_x()+b.get_width()/2, v + 4, str(v), ha="center", va="bottom",
             fontsize=6.2, fontweight="bold", color=C_TERRA if k=="N" else (C_PLUM if k=="G" else C_INK))

axC.annotate("N60 (2/452)", xy=(len(nk_lbls)-1, 18), xytext=(len(nk_lbls)-2.2, 95),
             fontsize=6.6, fontweight="bold", color=C_TERRA, ha="center",
             arrowprops=dict(arrowstyle="->", color=C_TERRA, lw=0.9))
axC.annotate("G60 (16/452)", xy=(nk_lbls.index("G"), 32), xytext=(nk_lbls.index("G")+0.8, 125),
             fontsize=6.4, fontweight="bold", color=C_PLUM, ha="center",
             arrowprops=dict(arrowstyle="->", color=C_PLUM, lw=0.85))

axC.set_xticks(x_n); axC.set_xticklabels([f"{k}60" for k in nk_lbls], fontsize=6.3)
axC.set_ylim(0, max(nk_vals)*1.22); axC.set_ylabel(f"Archaeal families (n = {n_nik})")
axC.set_title("TASNIKS position 60")
panel_label(axC, "C", x=-0.20, y=1.10)

# Panel D: Clean tRNA-Arg(UCG) alignment + minimal pos-37 tally bar (NO bullet box!)
axD = fig.add_subplot(gs[1, 1])
axD.axis("off")
axD.set_xlim(0, 11.8); axD.set_ylim(0, 8.2)
axD.set_title("tRNA-Arg(UCG) attenuation (G37 $\\rightarrow$ A37)", pad=4)
panel_label(axD, "D", x=-0.06, y=1.10)

axD.text(4.65, 7.45, "D-loop (11–25)", ha="center", fontsize=6.4, fontweight="bold", color=C_INK)
axD.text(9.15, 7.45, "Anticodon loop (31–40)", ha="center", fontsize=6.4, fontweight="bold", color=C_INK)

seq_rows = [
    ("Sister ECH-B-1", "CCCAGCCTGGATAGG", list("CCTTCGGAGC"), C_PETROL),
    ("Sister BE-D",    "CTCAGCATGGACAGA", list("CCTTCGGAGC"), C_PETROL),
    ("MP-3918T",       "CCCATTATGGATTAG", list("CCTTCGAAGC"), C_TERRA),
    ("049966815",      "CCTAACACGGGATGG", list("CCTTCGGAGC"), C_PLUM),
]
ac_x0 = 7.25; ac_dx = 0.43
for i, (nm, dloop, ac_chars, col) in enumerate(seq_rows):
    yy = 6.42 - i * 0.96
    if i >= 2:
        axD.add_patch(FancyBboxPatch((0.05, yy-0.36), 11.65, 0.72, boxstyle="round,pad=0.02",
                                     fc=C_TERRA_LT if i==2 else C_PLUM_LT, ec="none"))
    axD.text(0.12, yy, nm, fontsize=6.2, fontweight="bold", color=col, va="center")
    axD.text(3.25, yy, dloop, family="monospace", fontsize=5.9, color=col, va="center")
    for j, ch in enumerate(ac_chars):
        cx = ac_x0 + j * ac_dx
        if j == 6 and i == 2:
            axD.add_patch(FancyBboxPatch((cx-0.16, yy-0.28), 0.32, 0.56, boxstyle="round,pad=0.02", fc=C_TERRA, ec="none", zorder=2))
            axD.text(cx, yy, ch, family="monospace", fontsize=6.8, fontweight="bold", color="white", ha="center", va="center", zorder=3)
        else:
            axD.text(cx, yy, ch, family="monospace", fontsize=6.7, fontweight="bold", color=col, ha="center", va="center", zorder=3)

axD.add_patch(FancyBboxPatch((ac_x0 + 2.52*ac_dx, 3.05), 2.96*ac_dx, 3.82,
                             boxstyle="round,pad=0.02", fc="none", ec=C_SAGE, lw=0.9, ls="--"))
axD.text(ac_x0 + 4.0*ac_dx, 2.72, "UCG", ha="center", va="top", fontsize=6.2, color=C_SAGE, fontweight="bold")
axD.add_patch(FancyBboxPatch((ac_x0 + 5.54*ac_dx, 3.05), 0.92*ac_dx, 3.82,
                             boxstyle="round,pad=0.02", fc="none", ec=C_TERRA, lw=1.05))
axD.text(ac_x0 + 6.0*ac_dx, 2.72, "37", ha="center", va="top", fontsize=6.2, color=C_TERRA, fontweight="bold")

# Minimal visual stacked bar tally at bottom (instead of 6 lines of prose!)
uba_a37 = sum(1 for r in uba168 if r["trna_ucg_pos37"] == "A")
uba_det = sum(1 for r in uba168 if r["trna_ucg_present"] == "True")
sis_g37 = sum(1 for r in mars_sis if r["trna_ucg_pos37"] == "G")
sis_det = sum(1 for r in mars_sis if r["trna_ucg_present"] == "True")

for by, lbl, frac_a, txt in [
    (1.22, "Sister", 0.0, f"{sis_g37}/{sis_det} G37"),
    (0.42, "f__UBA168", uba_a37/uba_det, f"{uba_a37}/{uba_det} A37"),
]:
    axD.text(0.12, by+0.18, lbl, fontsize=6.3, fontweight="bold", color=C_TERRA if lbl=="f__UBA168" else C_PETROL, va="center")
    bx0, bw = 2.40, 5.80
    axD.add_patch(Rectangle((bx0, by), bw*(1-frac_a), 0.38, fc=C_PETROL, ec="white", lw=0.6))
    if frac_a > 0:
        axD.add_patch(Rectangle((bx0 + bw*(1-frac_a), by), bw*frac_a, 0.38, fc=C_TERRA, ec="white", lw=0.6))
    axD.text(bx0 + bw + 0.25, by+0.18, txt, fontsize=6.3, fontweight="bold",
             color=C_TERRA if frac_a>0 else C_PETROL, va="center")

save_fig(fig, "fig4_arf1_trna_mechanism")

# ===========================================================================
# FIGURE 5 (7.0 x 5.8 in): aRF1 Y-[CGA]-CDS LOCK & QUANTITATIVE DRIFT PROOF
# ===========================================================================
fig = plt.figure(figsize=(7.0, 5.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.42, 1.0],
                      hspace=0.40, wspace=0.28)

axA = fig.add_subplot(gs[:, 0])
axA.axis("off")
axA.set_title("aRF1 Y-[CGA]-C-D-S lock across species", pad=8, loc="left", x=0.05)
panel_label(axA, "A", x=-0.04, y=1.03)

uba_arf = [r for r in uba168 if r["arf1_r123_cod"]]
sis_arf = [r for r in mars_sis if r["arf1_r123_cod"]]
mat_rows = uba_arf + sis_arf[:15]
n_rows = len(mat_rows)
syn_div = autoreg["syn_div"]

axA.set_xlim(0, 10.8); axA.set_ylim(-0.6, n_rows + 2.6)
cols_x = [5.25, 6.32, 7.39, 8.46, 9.53]
col_hdrs = ["Y122", "R123*", "C124", "D125", "S126"]
axA.text(0.05, n_rows + 1.85, "Genome", fontsize=6.6, fontweight="bold", color=C_INK)
axA.text(4.55, n_rows + 1.85, r"$p_{\mathrm{cod}}$", ha="center", fontsize=6.4, fontweight="bold", color=C_INK)
for cx, ch in zip(cols_x, col_hdrs):
    axA.text(cx + 0.43, n_rows + 1.85, ch, ha="center", fontsize=6.5, fontweight="bold",
             color=C_TERRA if ch == "R123*" else C_INK)

cod_colors = {
    "CGA": (C_TERRA, "white"),
    "AGG": ("#E5F0F7", C_PETROL), "AGA": ("#F1F7FB", C_PETROL), "CGC": ("#D3E7F2", C_PETROL),
    "TAT": (C_OCHRE_LT, "#7E5700"), "TAC": ("#F9E7BF", "#6A4900"),
    "TGT": (C_PETROL_LT, C_PETROL), "TGC": ("#DAEBF4", C_PETROL),
    "GAT": (C_SAGE_LT, "#006449"), "GAC": ("#C7EAE0", "#00533D"),
    "AGC": (C_PLUM_LT, C_PLUM), "AGT": ("#F7E9F1", C_PLUM),
    "TCC": ("#F2F4F6", C_INK), "TCT": ("#F2F4F6", C_INK), "TCA": ("#F2F4F6", C_INK), "GCT": ("#F2F4F6", C_INK),
}

for idx_r, r in enumerate(mat_rows):
    yy = n_rows + 0.65 - idx_r if idx_r < len(uba_arf) else n_rows - 1.05 - idx_r
    acc = r["ncbi_acc"]
    if acc == "GCA_050886295.1": nm = "T. miroshnichenkoae*"
    elif acc == "GCA_046635845.1": nm = "T. saccharovorans*"
    elif r["family"] == "f__UBA168": nm = acc
    else: nm = f"{r['genus'].replace('g__','')} ({acc})"
    axA.text(0.05, yy, nm, va="center", ha="left", fontsize=5.7,
             fontweight="bold" if r["family"]=="f__UBA168" else "normal",
             color=C_TERRA if acc in ("GCA_050886295.1", "GCA_046635845.1") else (C_INK if r["family"]=="f__UBA168" else C_INK))

    if acc in syn_div:
        sd = syn_div[acc]["syn_pct"]
        sd_txt = "ref" if acc == "GCA_050886295.1" else f"{sd:.0f}%"
        axA.text(4.55, yy, sd_txt, va="center", ha="center", fontsize=5.6,
                 fontweight="bold" if sd >= 40 else "normal", color=C_TERRA if sd >= 40 else C_INK)

    cods = [r["arf1_y_cod"], r["arf1_r123_cod"], r["arf1_c_cod"], r["arf1_d_cod"], r["arf1_s_cod"]]
    for cx, cd in zip(cols_x, cods):
        fc, tc = cod_colors.get(cd, ("#F2F4F6", C_INK))
        axA.add_patch(FancyBboxPatch((cx, yy - 0.34), 0.86, 0.68, boxstyle="round,pad=0.02",
                                     fc=fc, ec="#67090D" if cd=="CGA" else C_RULE, lw=0.8 if cd=="CGA" else 0.35))
        axA.text(cx + 0.43, yy, cd, ha="center", va="center", family="monospace",
                 fontsize=5.8, fontweight="bold", color=tc)

div_y = n_rows - len(uba_arf) + 0.30
axA.plot([0.05, 10.40], [div_y, div_y], color=C_MUTED, ls="--", lw=0.8)
axA.text(0.05, div_y + 0.25, "f__UBA168 (13/13 CGA)", ha="left", va="bottom", fontsize=6.0, fontweight="bold", color=C_TERRA)
axA.text(0.05, div_y - 0.25, "Sister f__Marsarchaeaceae (0/19 CGA)", ha="left", va="top", fontsize=6.0, fontweight="bold", color=C_PETROL)

# Panel B: Pangenome singularity (NO text box!)
axB = fig.add_subplot(gs[0, 1])
despine(axB)
top_g = autoreg["top_pangenome_cga_genes"][:7]
g_names = ["aRF1" if g=="RF1" else g for g, _ in top_g]
g_cnts = [c for _, c in top_g]
g_cols = [C_TERRA if i == 0 else C_GRAY for i in range(len(top_g))]
yb = np.arange(len(top_g))
bars_g = axB.barh(yb, g_cnts, height=0.60, color=g_cols, edgecolor=C_INK, lw=0.45)
for b, v in zip(bars_g, g_cnts):
    axB.text(v + 0.35, b.get_y() + b.get_height()/2, f"{v}/13", va="center", ha="left",
             fontsize=6.6, fontweight="bold", color=C_TERRA if v==13 else C_INK)

axB.set_yticks(yb); axB.set_yticklabels(g_names, fontsize=6.8)
axB.get_yticklabels()[0].set_fontweight("bold"); axB.get_yticklabels()[0].set_color(C_TERRA)
axB.invert_yaxis(); axB.set_xlim(0, 15.8); axB.set_xticks([0, 3, 6, 9, 13])
axB.set_xlabel("f__UBA168 genomes (n = 13)")
axB.set_title("Pangenome internal CGA")
panel_label(axB, "B", x=-0.26, y=1.10)

# Panel C: Quantitative Arg drift vs locked R123 (NO boxed prose!)
axC = fig.add_subplot(gs[1, 1])
despine(axC)
non_ref = [(acc, d["syn_pct"], d["arg_pct"]) for acc, d in syn_div.items() if acc != "GCA_050886295.1"]
non_ref.sort(key=lambda z: z[1])
xs_syn = [z[1] for z in non_ref]; ys_arg = [z[2] for z in non_ref]

axC.plot([0, 62], [0, 62], color=C_RULE, ls=":", lw=0.9, zorder=1, label="1:1 neutral")
axC.scatter(xs_syn, ys_arg, s=34, color=C_PETROL, edgecolors="white", lw=0.5, zorder=5, label="Other 15–17 Arg sites")
axC.scatter(xs_syn, [0.0]*len(xs_syn), s=36, color=C_TERRA, marker="D", edgecolors="white", lw=0.45, zorder=6, label="R123 (CGA)")

axC.set_xlim(15, 64); axC.set_ylim(-5, 68)
axC.set_xlabel(r"aRF1 synonymous codon diff., $p_{\mathrm{cod}}$ (%)")
axC.set_ylabel("Conserved Arg mutated (%)")
axC.set_title("R123 vs. neutral Arg drift")
axC.legend(loc="upper left", fontsize=6.3, handletextpad=0.25, borderpad=0.15)
panel_label(axC, "C", x=-0.26, y=1.10)

save_fig(fig, "fig5_arf1_autoregulation")
print("ALL 5 MINIMALIST EDITORIAL FIGURES GENERATED!")
