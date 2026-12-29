"""Graph and RNA-seq figures of the citrus pangenome data paper (same citrus theme as make_figures.py).

  graph_growth.png : a) pangenome and core size as genomes are added (FULL and CLIP graphs);
                     b) sequence of the graph shared by 6, 2-5 or 1 genome (FULL and CLIP)
  genome_share.png : share of the graph reads placed on each genome, per RNA-seq group (mean of the runs):
                     Asian citrus genomes left of the centre, Australian limes right

Saved at 600 dpi, at most full page width (170 mm), text >= 7 pt; no sentence title (the message goes in
the legend). Italic species names use the same sans-serif font as the rest of the text.
Inputs (results_wf/):
  --growth graph/stats/growth_curve.tsv --growth-clip graph/stats/growth_curve_clip.tsv
  --sharing graph/stats/node_sharing.tsv --sharing-clip graph/stats/node_sharing_clip.tsv
  --share summary/genome_share.tsv
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.path import Path

p = argparse.ArgumentParser()
p.add_argument("--growth", required=True)
p.add_argument("--growth-clip", required=True)
p.add_argument("--sharing", required=True)
p.add_argument("--sharing-clip", required=True)
p.add_argument("--share", required=True)
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
FULL = 170 * MM
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
    "legend.frameon": False, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    # $\it{...}$ (species names) in the text font, not in matplotlib's default math font
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
})
GENOMES = {  # same identity colours as gene_classes.png (rind of each fruit)
    "CITMAJ": ("C. maxima", "pummelo", "#c9d94a"),
    "CITRE": ("C. reticulata", "mandarin", "#f08a1c"),
    "CITME": ("C. medica", "citron", "#f2cf1d"),
    "CITMI": ("C. micrantha", "papeda", "#6f9a2c"),
    "CITAUS": ("C. australis", "round lime", "#3f7a3a"),
    "CITAS": ("C. australasica", "finger lime", "#5b3a5e"),
}
CLASS_COL = {"core": "#e8a317", "dispensable": "#f7d774", "private": "#c2185b"}
ALBEDO = "#fffbea"
_ang = np.linspace(0, 2 * np.pi, 11)[:-1]
_v, _c = [], []
for t in _ang:
    _v += [(0.2 * np.cos(t), 0.2 * np.sin(t)), (0.8 * np.cos(t), 0.8 * np.sin(t))]
    _c += [Path.MOVETO, Path.LINETO]
SPOKES = Path(_v, _c)


def slice_marker(ax, x, y, s, color, rind):
    ax.scatter(x, y, s=s, color=rind, lw=0, zorder=4)
    ax.scatter(x, y, s=s * 0.70, color=color, lw=0, zorder=5)
    ax.scatter(x, y, s=s * 0.70, marker=SPOKES, facecolor="none", edgecolor="white", lw=0.5, zorder=6)


def panel_letter(ax, letter, x=-0.16):
    ax.text(x, 1.04, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


# ------------------------------------------------------------------ graph_growth.png
gf = pd.read_csv(a.growth, sep="\t")
gc = pd.read_csv(a.growth_clip, sep="\t")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(FULL, 62 * MM), gridspec_kw=dict(width_ratios=[1.45, 1], wspace=0.42))
x = gf.n_genomes.values
ax1.plot(x, gf.pangenome_bp / 1e6, color="#9c4f00", lw=1.2, zorder=2)
ax1.plot(x, gc.pangenome_bp / 1e6, color="#9c4f00", lw=1.2, ls=(0, (4, 2)), zorder=2)
ax1.plot(x, gc.core_bp / 1e6, color="#33521a", lw=1.2, zorder=2)
for xi, g, yf, yc, yk in zip(x, gf.added, gf.pangenome_bp / 1e6, gc.pangenome_bp / 1e6, gc.core_bp / 1e6):
    rind = GENOMES[g][2]
    for yy in (yf, yc):
        slice_marker(ax1, xi, yy, 55, "#fbe58a", rind)
    slice_marker(ax1, xi, yk, 55, "#bcd88a", rind)
ax1.text(6.15, gf.pangenome_bp.iloc[-1] / 1e6, "FULL graph", va="center", fontsize=7, color="#9c4f00")
ax1.text(6.15, gc.pangenome_bp.iloc[-1] / 1e6, "CLIP graph", va="center", fontsize=7, color="#9c4f00")
ax1.text(6.15, gc.core_bp.iloc[-1] / 1e6, "Core", va="center", fontsize=7, color="#33521a")
ax1.set_xticks(x)
ax1.set_xticklabels([f"{i}\n{g}" for i, g in zip(x, gf.added)])
ax1.set_xlim(0.6, 6.9)
ax1.set_ylim(0, max(1150, 1.08 * gf.pangenome_bp.max() / 1e6))  # never cut the FULL curve
ax1.set_ylabel("Sequence (Mb)")
ax1.set_xlabel("Genomes added, in the order of Table 1")
panel_letter(ax1, "a", x=-0.13)

ns = {"FULL": pd.read_csv(a.sharing, sep="\t").set_index("class"),
      "CLIP": pd.read_csv(a.sharing_clip, sep="\t").set_index("class")}
left = {k: 0.0 for k in ns}
above = {}  # graph -> [(segment start, label)] for the narrow segments
yy = {"FULL": 1, "CLIP": 0}
for c, lab in (("core", "Core (6)"), ("dispensable", "Dispensable (2–5)"), ("private", "Private (1)")):
    for k, t in ns.items():
        v = t.loc[c, "bp"] / 1e6
        ax2.barh(yy[k], v, left=left[k], color=CLASS_COL[c], height=0.6, edgecolor=ALBEDO, lw=1.0,
                 label=lab if k == "FULL" else None)
        if c == "private":
            ax2.text(left[k] + v / 2, yy[k], f"{t.loc[c, 'bp_percent']:.0f}%", ha="center", va="center",
                     fontsize=7, color="white")
        else:  # narrow segments: percentage above the bar, placed below once the axis is set
            above.setdefault(k, []).append((left[k], f"{t.loc[c, 'bp_percent']:.0f}%"))
        left[k] += v
ax2.set_yticks([1, 0]); ax2.set_yticklabels(["FULL", "CLIP"]); ax2.set_ylim(-0.5, 1.75)
ax2.set_xlabel("Graph sequence (Mb)")
ax2.set_xlim(0, max(1100, 1.05 * max(left.values())))  # never cut a bar
# labels above the narrow core and dispensable segments: each starts at its segment, clear of the y axis,
# and is pushed right if it would touch the previous label
pad = 0.015 * ax2.get_xlim()[1]
renderer = fig.canvas.get_renderer()
for k, items in above.items():
    end = 0.0
    for x0, txt in items:
        t = ax2.text(max(x0 + pad, end + pad), yy[k] + 0.36, txt, ha="left", va="bottom", fontsize=7)
        bb = t.get_window_extent(renderer).transformed(ax2.transData.inverted())
        end = bb.x1
ax2.legend(loc="upper center", bbox_to_anchor=(0.45, -0.28), ncol=3, handlelength=1.0, columnspacing=0.8,
           handletextpad=0.4)
panel_letter(ax2, "b", x=-0.22)
fig.savefig(os.path.join(a.out, "graph_growth.png"))
plt.close(fig)

# ------------------------------------------------------------------ genome_share.png
# Asian citrus genomes to the left of the centre, Australian limes to the right (innermost genome first):
# pure species fall on one side, hybrids with an Australian lime around 50/50
ASIA, AUS = ["CITMI", "CITME", "CITRE", "CITMAJ"], ["CITAUS", "CITAS"]
sh = pd.read_csv(a.share, sep="\t")
GROUPS = [  # (group in genome_share.tsv, label, section)
    ("PRJNA796621", "Pummelo Majiayou", "Species of the graph"),
    ("PRJNA755969_fingerlime", "Finger lime (PRJNA755969)", "Species of the graph"),
    ("PRJEB94133_father_fingerlime", "Finger lime (PRJEB94133)", "Species of the graph"),
    ("PRJEB94133_mother_Fortune", "Mandarin Fortune", "Admixed cultivars"),
    ("PRJNA755969_valencia", "Sweet orange Valencia", "Admixed cultivars"),
    ("PRJEB94133_hybrid", "Fortune × finger lime", "Hybrids with Australian limes"),
    ("PRJNA1219116", "Pummelo × finger lime", "Hybrids with Australian limes"),
    ("PRJNA1245434", "Clementine × C. australis", "Hybrids with Australian limes"),
]
DARK = {"CITAUS", "CITAS", "CITMI"}  # white text on these colours
BROWN = "#7a4a10"
fig, ax = plt.subplots(figsize=(FULL, 92 * MM))
ypos, y, prev = [], 0.0, None
for _, _, sec in GROUPS:
    if prev is not None and sec != prev:
        y += 1.0
    ypos.append(y); y += 1.0; prev = sec
for yi, (grp, lab, sec) in zip(ypos, GROUPS):
    runs = sh[sh.group == grp]
    m = runs[[f"{g}_%" for g in GENOMES]].mean()
    for side, gs in ((-1, ASIA), (1, AUS)):
        left = 0.0
        for g in gs:
            v = m[f"{g}_%"]
            ax.barh(yi, side * v, left=side * left, height=0.7, color=GENOMES[g][2], edgecolor=ALBEDO, lw=1.0)
            if v >= 8:
                ax.text(side * (left + v / 2), yi, f"{v:.0f}%", ha="center", va="center", fontsize=7,
                        color="white" if g in DARK else "black")
            left += v
        ax.text(side * (left + 1.5), yi, f"{left:.0f}%", ha="left" if side > 0 else "right", va="center",
                fontsize=7, fontweight="bold", color=BROWN)
    ax.text(105, yi, f"n = {len(runs)}", va="center", fontsize=7, color="#555555")
ax.axvline(0, color=BROWN, lw=1.0, zorder=4)
ax.set_yticks(ypos)
ax.set_yticklabels([lab.replace("C. australis", "$\\it{C.~australis}$") for _, lab, _ in GROUPS])
ax.set_ylim(max(ypos) + 0.6, min(ypos) - 1.7)
ax.set_xlim(-112, 112)
ax.spines["bottom"].set_bounds(-100, 100)
ax.set_xticks(range(-100, 101, 25))
ax.set_xticklabels([str(abs(v)) for v in range(-100, 101, 25)])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.text(-50, min(ypos) - 1.35, "←  Asian citrus genomes", ha="center", va="center", fontsize=7.5,
        color=BROWN, fontweight="bold")
ax.text(50, min(ypos) - 1.35, "Australian lime genomes  →", ha="center", va="center", fontsize=7.5,
        color=BROWN, fontweight="bold")
secs = {}
for yi, (_, _, sec) in zip(ypos, GROUPS):
    secs.setdefault(sec, []).append(yi)
for sec, ys in secs.items():  # section header above its first bar, left of the plot
    ax.text(-112, min(ys) - 0.62, sec, ha="left", va="center", fontsize=7, color=BROWN, style="italic")
ax.set_xlabel("Graph reads placed on each genome (%, mean of runs)")
handles = [Patch(facecolor=GENOMES[g][2], label=f"{g} ($\\it{{{GENOMES[g][0].replace(' ', '~')}}}$)") for g in GENOMES]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, handlelength=1.0,
          columnspacing=1.2)
fig.savefig(os.path.join(a.out, "genome_share.png"))
plt.close(fig)
print("written:", os.path.join(a.out, "graph_growth.png"), os.path.join(a.out, "genome_share.png"))
