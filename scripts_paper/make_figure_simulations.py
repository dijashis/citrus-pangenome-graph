"""Figure 7 of the citrus pangenome data paper: accuracy of four quantification methods on the two
simulated hybrids (values of Tables 7 and 8, read from the accuracy tables of the workflow).

  a) loci expressed in the truth whose estimate is within 2-fold of it; b) those whose orthogroup has at
  most one copy per genome; c) those of multi-copy orthogroups; d) loci called expressed but absent from
  the truth. Filled circles: parental accessions in the graph; open circles: accessions absent from it.

Each simulation takes three accuracy tables (workflow/scripts/eval_simulation.py), in this order: the
main workflow (graph and linear columns), Salmon on the two reference transcriptomes and Salmon on the
six transcriptomes, both on --keepDuplicates indexes, as in Tables 7 and 8.

Usage (project folder):
  X=results_wf/extra
  python3 with_fonts.py make_figure_simulations.py \
    --in-graph $X/simulation/accuracy/accuracy.tsv \
               $X/keepdup/parents/accuracy/SIM_pummelo_x_fingerlime/accuracy.tsv \
               $X/keepdup/accuracy/SIM_pummelo_x_fingerlime/accuracy.tsv \
    --absent $X/sim_external/accuracy/accuracy_external.tsv \
             $X/keepdup/parents/accuracy/SIMX_mandarin_x_fingerlime/accuracy.tsv \
             $X/keepdup/accuracy/SIMX_mandarin_x_fingerlime/accuracy.tsv \
    --out results_wf/figures_paper
Output: figure7.png (600 dpi, at most 180 mm wide, text 7 pt or more).
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

p = argparse.ArgumentParser()
p.add_argument("--in-graph", nargs=3, required=True, metavar=("MAIN", "SALMON_TWO", "SALMON_SIX"))
p.add_argument("--absent", nargs=3, required=True, metavar=("MAIN", "SALMON_TWO", "SALMON_SIX"))
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "xtick.major.size": 3, "axes.spines.top": False,
    "axes.spines.right": False, "axes.spines.left": False, "legend.frameon": False,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42,
})
BLUE, ORANGE, ORANGE_TXT, GREY = "#2f5d8a", "#c8701a", "#9a5210", "#555555"
# (index of the table, column of the table, label of the row)
METHODS = [(0, "graph (rpvg)", "Graph\n(vg mpmap–rpvg)"),
           (0, "linear (STAR + featureCounts)", "Two reference genomes\n(STAR–featureCounts)"),
           (1, "parental transcriptomes (Salmon)", "Two reference\ntranscriptomes (Salmon)"),
           (2, "six transcriptomes (Salmon)", "Six transcriptomes\n(Salmon)")]
PANELS = [("All expressed loci", "true loci within 2-fold"), ("At most one copy per genome", "one copy: within 2-fold"),
          ("Multi-copy orthogroups", "several copies: within 2-fold"), ("Falsely expressed loci", "false loci")]


def read(paths):
    """Values of each panel, one per method."""
    tables = []
    for f in paths:
        with open(f) as fh:
            tables.append(list(csv.DictReader(fh, delimiter="\t")))
    out = []
    for _, measure in PANELS:
        v = []
        for i, col, _ in METHODS:
            rows = [r for r in tables[i] if r["measure"] == measure or
                    (measure == "false loci" and r["measure"].startswith("false loci"))]
            if len(rows) != 1 or not rows[0].get(col):
                raise SystemExit(f"{paths[i]}: no single value for '{measure}', column '{col}'")
            v.append(float(rows[0][col].replace("%", "").strip()))
        out.append(v)
    return out


V1, V2 = read(a.in_graph), read(a.absent)
W, H = 184, 68
X0, WID, Y0, HGT = [33.5, 71, 112, 151.5], 32, 20.5, 37  # axes, in mm
fig = plt.figure(figsize=(W * MM, H * MM))
centre = []
for k, ((title, _), v1, v2) in enumerate(zip(PANELS, V1, V2)):
    ax = fig.add_axes([X0[k] / W, Y0 / H, WID / W, HGT / H])
    count = k == 3
    off = 0.15 if k == 1 else 0  # panel b: the two circles are moved apart, they would hide each other
    d, side = (130, 1) if count else (1.2, -1)
    for y, (p1, p2) in zip((3, 2, 1, 0), zip(v1, v2)):
        if not off:
            ax.plot([p1, p2], [y, y], color="#c4c4c4", lw=1.6, zorder=1, solid_capstyle="butt")
        ax.plot(p1, y + off, "o", ms=4.6, color=BLUE, mec=BLUE, zorder=3)
        ax.plot(p2, y - off, "o", ms=4.6, mfc="white", mec=ORANGE, mew=1.3, zorder=3)
        txt = (lambda s: f"{s:,.0f}") if count else (lambda s: f"{s:.1f}")
        ax.text(p1 - side * d, y + off, txt(p1), ha="right" if count else "left", va="center", color=BLUE)
        ax.text(p2 + side * d, y - off, txt(p2), ha="left" if count else "right", va="center", color=ORANGE_TXT)
    ax.set_ylim(-0.6, 3.6); ax.set_yticks([3, 2, 1, 0])
    ax.set_yticklabels([m[2] for m in METHODS] if k == 0 else []); ax.tick_params(axis="y", length=0)
    if count:
        lim, lo, hi = (-620, 2850), 0, 2200
        ax.set_xticks([0, 1000, 2000]); ax.set_xticklabels(["0", "1,000", "2,000"]); ax.set_xlabel("Number of loci")
    else:
        lim, lo, hi = (74.5, 106), 80, 100
        ax.set_xticks([80, 90, 100]); ax.set_xlabel("Within 2-fold of truth (%)")
    lowest, highest = min(v1 + v2), max(v1 + v2)
    if lowest < (0 if count else 76) or highest > (2300 if count else 100):
        raise SystemExit(f"{title}: a value falls outside the axis, {lowest} to {highest}")
    ax.set_xlim(*lim); ax.spines["bottom"].set_bounds(lo, hi)
    mm = lambda x: X0[k] + WID * (x - lim[0]) / (lim[1] - lim[0])
    centre.append((mm(lo), mm(hi)))
    fig.text((mm(lo) + mm(hi)) / 2 / W, (Y0 + HGT + 3.4) / H, title, ha="center", va="center", fontsize=7.5)
    fig.text((X0[k] - 5) / W, (Y0 + HGT + 3.4) / H, "abcd"[k], ha="left", va="center", fontsize=9, fontweight="bold")
# direction of each measure, written once for a to c and once for d
for x1, x2, t in ((centre[0][0], centre[2][1], "Higher is better"), (centre[3][0], centre[3][1], "Lower is better")):
    fig.add_artist(Line2D([x1 / W, x2 / W], [9.6 / H] * 2, color=GREY, lw=0.6))
    fig.text((x1 + x2) / 2 / W, 7.2 / H, t, ha="center", va="center", color=GREY)
fig.legend([Line2D([], [], ls="", marker="o", ms=4.6, color=BLUE),
            Line2D([], [], ls="", marker="o", ms=4.6, mfc="white", mec=ORANGE, mew=1.3)],
           ["Parental accessions in the graph (pummelo × finger lime)",
            "Parental accessions absent from the graph (clementine × finger lime)"],
           loc="center", bbox_to_anchor=(0.5, 1.5 / H), ncol=2, handletextpad=0.3, columnspacing=2)
fig.savefig(os.path.join(a.out, "figure7.png"))
plt.close(fig)
for name, v in (("in the graph", V1), ("absent", V2)):
    for (t, _), x in zip(PANELS, v):
        print(f"{name}\t{t}\t" + "\t".join(f"{i:g}" for i in x))
print("written:", os.path.join(a.out, "figure7.png"))
