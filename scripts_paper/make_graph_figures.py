"""Figure 5 of the citrus pangenome data paper.

  genome_share.png : share of the graph reads placed on each genome, per RNA-seq group (mean of the runs):
                     Asian citrus genomes left of the centre, Australian limes right

Saved at 600 dpi, at most full page width (170 mm), text >= 7 pt. Italic species names use the same
sans-serif font as the rest of the text. Input: --share results_wf/summary/genome_share.tsv
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

p = argparse.ArgumentParser()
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
GENOMES = {  # identity colours, the same in Figures 1, 5 and S3
    "CITMAJ": ("C. maxima", "pummelo", "#c9d94a"),
    "CITRE": ("C. reticulata", "mandarin", "#f08a1c"),
    "CITME": ("C. medica", "citron", "#f2cf1d"),
    "CITMI": ("C. micrantha", "papeda", "#6f9a2c"),
    "CITAUS": ("C. australis", "round lime", "#3f7a3a"),
    "CITAS": ("C. australasica", "finger lime", "#5b3a5e"),
}
ALBEDO = "#fffbea"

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
print("written:", os.path.join(a.out, "genome_share.png"))
