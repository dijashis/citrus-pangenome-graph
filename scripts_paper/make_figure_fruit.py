"""The six citrus genomes of the graph pangenome, drawn as one fruit cut across: one segment per genome,
in that genome's rind colour, named outside the rind. No data are read: it is an illustration.
Saved at 600 dpi, 85 mm wide (one column). Usage: python3 make_figure_fruit.py --out results_wf/figures
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse, Wedge

p = argparse.ArgumentParser()
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
# clockwise from the top; the two Australian limes side by side
GENOMES = [
    ("CITMAJ", "C. maxima", "pummelo 'Majiayou'", "#c9d94a"),
    ("CITRE", "C. reticulata", "mandarin", "#f08a1c"),
    ("CITME", "C. medica", "citron", "#f2cf1d"),
    ("CITMI", "C. micrantha", "papeda", "#6f9a2c"),
    ("CITAUS", "C. australis", "round lime", "#3f7a3a"),
    ("CITAS", "C. australasica", "finger lime", "#5b3a5e"),
]
RIND, ALBEDO = "#e8a317", "#fffbea"

fig, ax = plt.subplots(figsize=(85 * MM, 80 * MM))
fig.subplots_adjust(0, 0, 1, 1)
ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-2.1, 2.1); ax.set_ylim(-1.75, 1.75)

ax.add_patch(Circle((0, 0), 1.00, color=RIND, zorder=1))          # rind
ax.add_patch(Circle((0, 0), 0.93, color=ALBEDO, zorder=2))        # albedo (white pith)
n = len(GENOMES)
for i, (code, sp, common, col) in enumerate(GENOMES):
    a1 = 90 + 30 - i * 60           # segment centred on 90 - i*60
    a0 = a1 - 60
    ax.add_patch(Wedge((0, 0), 0.88, a0 + 1.5, a1 - 1.5, width=0.74, facecolor=col, edgecolor=ALBEDO,
                       lw=2.0, zorder=3, joinstyle="round"))
    # juice vesicles: a few pale drops in each segment
    mid = np.deg2rad((a0 + a1) / 2)
    for r, d in ((0.40, 0), (0.58, -12), (0.58, 12), (0.74, -20), (0.74, 0), (0.74, 20)):
        t = mid + np.deg2rad(d)
        ax.add_patch(Ellipse((r * np.cos(t), r * np.sin(t)), 0.10, 0.045, angle=np.rad2deg(t),
                             facecolor="white", alpha=0.35, lw=0, zorder=4))
    # name outside the rind
    ha = "center" if abs(np.cos(mid)) < 0.2 else ("left" if np.cos(mid) > 0 else "right")
    rr = 1.32 if ha == "center" else 1.15
    lx, ly = rr * np.cos(mid), rr * np.sin(mid)
    ax.text(lx, ly + 0.11, sp, style="italic", ha=ha, va="center", fontsize=8)
    ax.text(lx, ly - 0.11, f"{common} · {code}", ha=ha, va="center", fontsize=7, color="#555555")
ax.add_patch(Circle((0, 0), 0.14, color=ALBEDO, zorder=5))        # core of the fruit

fig.savefig(os.path.join(a.out, "figure_fruit.png"))
print("written:", os.path.join(a.out, "figure_fruit.png"))
