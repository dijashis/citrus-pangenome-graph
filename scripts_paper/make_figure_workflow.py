"""Schematic of the resource as one pipeline: six steps on a central line, the inputs that feed them above,
the files deposited with the paper below. No data are read.
Saved at 600 dpi, 170 mm wide. Usage: python3 make_figure_workflow.py --out results_wf/figures
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon

p = argparse.ArgumentParser()
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.04,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
INK, SOFT, LINE = "#3a2a10", "#6b5b45", "#a08a60"
# one citrus colour per step, from lemon to blood orange
STEPS = [
    ("Assemblies", "6 chromosome-scale\ngenomes", "#f6e27a"),
    ("Graph", "Minigraph-Cactus\nFULL and CLIP", "#f4cf4f"),
    ("Pantranscriptome", "vg rna\n163,438 transcripts", "#f2b33d"),
    ("Locus table", "graph links +\n1:1 orthogroups", "#ee9632"),
    ("Quantification", "vg mpmap + rpvg\nsum per locus", "#e67a2a"),
    ("Validation", "vs linear and Salmon\n2 simulated hybrids", "#d45d22"),
]
INPUTS = {2: "EuGene annotations\n6 × GFF3", 3: "OrthoFinder\northogroups", 4: "39 RNA-seq runs\n8 groups"}
FILES = {
    1: ["Graphs (GFA, GBZ)", "Alignment (HAL)", "Variants (VCF)"],
    2: ["Annotations (GFF3)", "Graph (.pg) + GBWT", "Transcript table", "Transcript FASTA"],
    3: ["gene_to_locus.tsv", "Gene classes, GO"],
    4: ["Locus × sample\nmatrices"],
    5: ["Per-run QC\n(Table S1)"],
}

fig, ax = plt.subplots(figsize=(170 * MM, 74 * MM))
fig.subplots_adjust(0, 0, 1, 1)
ax.set_xlim(0, 18.3); ax.set_ylim(-0.1, 7.75); ax.set_aspect("equal"); ax.axis("off")

XS = [1.6 + 3.02 * i for i in range(6)]
Y, W, H = 4.6, 2.78, 1.55

# spine
ax.plot([XS[0], XS[-1]], [Y, Y], color=LINE, lw=2.2, solid_capstyle="round", zorder=0)
for i, (title, sub, col) in enumerate(STEPS):
    x = XS[i]
    ax.add_patch(FancyBboxPatch((x - W / 2, Y - H / 2), W, H, boxstyle="round,pad=0,rounding_size=0.45",
                                facecolor=col, edgecolor="white", lw=1.5, zorder=2))
    ax.add_patch(Circle((x - W / 2 + 0.05, Y + H / 2 - 0.05), 0.27, facecolor="white", edgecolor=col, lw=1.3, zorder=3))
    ax.text(x - W / 2 + 0.05, Y + H / 2 - 0.05, str(i + 1), ha="center", va="center", fontsize=7, fontweight="bold",
            color=INK, zorder=4)
    ax.text(x, Y + 0.3, title, ha="center", va="center", fontsize=7, fontweight="bold", color=INK, zorder=3)
    ax.text(x, Y - 0.3, sub, ha="center", va="center", fontsize=5.8, color=INK, zorder=3, linespacing=1.05)
    if i < 5:
        ax.add_patch(FancyArrowPatch((x + W / 2, Y), (XS[i + 1] - W / 2, Y), arrowstyle="-|>", mutation_scale=9,
                                     color=LINE, lw=0, zorder=1, shrinkA=0, shrinkB=0))

# inputs above, dropping into their step
YI = 7.05
for i, txt in INPUTS.items():
    x = XS[i]
    ax.add_patch(FancyBboxPatch((x - 1.35, YI - 0.48), 2.7, 0.96, boxstyle="round,pad=0,rounding_size=0.3",
                                facecolor="white", edgecolor=LINE, lw=0.8, zorder=2))
    ax.text(x, YI, txt, ha="center", va="center", fontsize=6.3, color=INK, linespacing=1.05, zorder=3)
    ax.add_patch(FancyArrowPatch((x, YI - 0.48), (x, Y + H / 2), arrowstyle="-|>", mutation_scale=8, color=LINE,
                                 lw=0.9, zorder=1, shrinkA=0, shrinkB=1))
ax.text(0.15, YI, "Inputs", ha="left", va="center", fontsize=7, color=SOFT, style="italic")
# RNA-seq also goes to the linear validation
ax.add_patch(FancyArrowPatch((XS[4] + 1.35, YI), (XS[5], Y + H / 2), arrowstyle="-|>", mutation_scale=8,
                             color=LINE, lw=0.9, connectionstyle="angle,angleA=0,angleB=90,rad=6", zorder=1,
                             shrinkA=0, shrinkB=1))


def file_chip(x, y, txt, dashed=False):
    w, h = 2.78, 0.62 if "\n" not in txt else 0.86
    col = "#9a9a9a" if dashed else "#c2185b"
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.18",
                                facecolor="#fffaf0", edgecolor=col, lw=0.8, ls=(0, (3, 2)) if dashed else "-",
                                zorder=2))
    # small document icon
    ix, iy = x - w / 2 + 0.28, y
    ax.add_patch(Polygon([(ix - 0.13, iy - 0.17), (ix - 0.13, iy + 0.17), (ix + 0.06, iy + 0.17),
                          (ix + 0.13, iy + 0.10), (ix + 0.13, iy - 0.17)], closed=True, facecolor=col,
                         edgecolor="none", zorder=3))
    ax.text(x + 0.2, y, txt, ha="center", va="center", fontsize=6, color=INK, linespacing=1.05, zorder=3)
    return h


# deposited files below
for i, items in FILES.items():
    x, y = XS[i], Y - H / 2 - 0.3
    ax.plot([x, x], [Y - H / 2, y - 0.02], color="#c2185b", lw=0.6, ls=(0, (1, 1.5)), zorder=1)
    for t in items:
        h = 0.62 if "\n" not in t else 0.86
        file_chip(x, y - h / 2, t)
        y -= h + 0.16
    if i == 1:  # genotyping, to be added under the graph's files
        file_chip(x, y - 0.43, "Genotyping, GWAS\n[to be added]", dashed=True)
ax.text(0.15, 2.2, "Deposited", ha="left", va="center", fontsize=7, color="#c2185b", style="italic")

fig.savefig(os.path.join(a.out, "figure_workflow.png"))
print("written:", os.path.join(a.out, "figure_workflow.png"))
