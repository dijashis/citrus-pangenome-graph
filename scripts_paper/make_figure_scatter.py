"""Figure 5 of the citrus pangenome data paper: graph against linear expression, one panel per RNA-seq
group. Loci expressed by both methods, log10 mean CPM on the linear reference (x) and on the graph (y),
coloured by the copy number of the reference gene's OrthoFinder orthogroup. Solid line: equality. Dashed
lines: limits of the 2-fold criterion of compare.py, |log2((graph + 0.5) / (linear + 0.5))| = 1.

Usage (on the cluster, from the project folder):
  python3 make_figure_scatter.py \
    --panel "Pummelo 'Majiayou'=path/to/loci_comparison.tsv" \
    --panel "Finger lime=path/to/loci_comparison.tsv" \
    --panel "Pummelo × finger lime=path/to/loci_comparison.tsv" \
    --orthogroups .../Orthogroups/Orthogroups.tsv --counts .../Orthogroups/Orthogroups.GeneCount.tsv \
    --gff CITMAJ=inputs/gff/CITMAJ.gff3 ... CITAS=inputs/gff/CITAS.gff3 --out results_wf/figures
loci_comparison.tsv: columns locus, meanCPM_graph, meanCPM_linear, status, level, <GENOME>_genes.
Saved at 600 dpi, 170 mm wide; points rasterised.
"""
import argparse
import csv
import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--panel", action="append", required=True, help="LABEL=loci_comparison.tsv")
p.add_argument("--orthogroups", required=True)
p.add_argument("--counts", required=True)
p.add_argument("--gff", nargs="+", required=True, help="GENOME=file.gff3")
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42,
})
CLS_COL = {"one copy per genome": "#2f5d8a", "several copies in a genome": "#e08a2e", "no orthogroup": "#9a9a9a"}
LEGEND = {"one copy per genome": "At most one copy per genome",
          "several copies in a genome": "Multiple copies in at least one genome",
          "no orthogroup": "No orthogroup"}


def opener(f):
    return gzip.open(f, "rt") if f.endswith(".gz") else open(f)


# transcript -> gene, every genome
tx2gene = {}
for spec in a.gff:
    _, path = spec.split("=", 1)
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "mRNA":
                at = dict(x.split("=", 1) for x in f[8].strip(";").split(";") if "=" in x)
                tx2gene[at["ID"]] = at["Parent"]

gene_og = {}
with open(a.orthogroups) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        for col in rd.fieldnames[1:]:
            for pid in (r.get(col) or "").split(", "):
                if pid:
                    tx = pid.split("|", 1)[-1]
                    gene_og[tx2gene.get(tx, tx)] = r["Orthogroup"]
og_class = {}
with open(a.counts) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        n = [int(v) for k, v in r.items() if k not in ("Orthogroup", "Total")]
        og_class[r["Orthogroup"]] = "several copies in a genome" if max(n) > 1 else "one copy per genome"


def locus_class(row, gcols):
    cls = set()
    for c in gcols:
        for g in str(row[c]).split(","):
            g = g.strip()
            if g and g != "nan":
                cls.add(og_class.get(gene_og.get(g), "no orthogroup"))
    if "several copies in a genome" in cls:
        return "several copies in a genome"
    if "one copy per genome" in cls:
        return "one copy per genome"
    return "no orthogroup"


panels = [s.split("=", 1) for s in a.panel]
fig, axes = plt.subplots(1, len(panels), figsize=(170 * MM, 64 * MM), sharex=True, sharey=True)
axes = np.atleast_1d(axes)
LO, HI = -0.3, 4.6
summary = []
for k, (ax, (label, path)) in enumerate(zip(axes, panels)):
    full = pd.read_csv(path, sep="\t")
    # Spearman as in Table 6: mean CPM of the loci expressed by either method
    ex = full[full["status"].isin(["both", "graph_only", "linear_only"])]
    rho = ex[["meanCPM_graph", "meanCPM_linear"]].rank().corr().iloc[0, 1]
    d = full[full["status"] == "both"].copy()
    gcols = [c for c in d.columns if c.endswith("_genes") and d[c].notna().any()]
    d["cls"] = [locus_class(r, gcols) for _, r in d.iterrows()]
    d["x"] = np.log10(d["meanCPM_linear"].astype(float))
    d["y"] = np.log10(d["meanCPM_graph"].astype(float))
    # all classes in one random order (fixed seed), so that no class is drawn over the others
    m = d.sample(frac=1, random_state=1)
    ax.scatter(m.x, m.y, s=2.2, lw=0, c=[CLS_COL[c] for c in m.cls], alpha=0.6, rasterized=True)
    for c in LEGEND:  # legend entries only
        ax.scatter([], [], s=2.2, lw=0, color=CLS_COL[c], label=LEGEND[c])
    t = np.array([LO, HI])
    ax.plot(t, t, color="#3a2a10", lw=0.7)
    v = 10 ** np.linspace(LO, HI, 400)  # CPM on the linear reference
    for lim in (2 * (v + 0.5) - 0.5, (v + 0.5) / 2 - 0.5):  # limits of the 2-fold criterion, with its pseudocount
        ok = lim > 0
        ax.plot(np.log10(v[ok]), np.log10(lim[ok]), color="#3a2a10", lw=0.6, ls=(0, (3, 2)))
    # 2-fold calls as in compare.py: log2((graph + 0.5) / (linear + 0.5)), column 'level'
    within = (d["level"] == "same").mean() * 100
    hl = {c: ((d.cls == c) & (d["level"] == "higher_linear")).sum() / max((d.cls == c).sum(), 1) * 100
          for c in ("one copy per genome", "several copies in a genome")}
    ax.text(0.04, 0.97, f"{len(d):,} loci in both\nSpearman {rho:.3f}\n{within:.1f} % within 2-fold",
            transform=ax.transAxes, va="top", fontsize=7, linespacing=1.15)
    # loci > 2-fold higher on the linear reference, by class: under the panel, away from the points
    ax.text(0.5, -0.30, "> 2× higher on the linear reference", transform=ax.transAxes, ha="center", va="top",
            fontsize=6.5, color="#555555")
    ax.text(0.5, -0.38, f"at most one copy {hl['one copy per genome']:.1f} %", transform=ax.transAxes, ha="center",
            va="top", fontsize=6.5, color="#2f5d8a", fontweight="bold")
    ax.text(0.5, -0.46, f"multiple copies {hl['several copies in a genome']:.1f} %", transform=ax.transAxes,
            ha="center", va="top", fontsize=6.5, color="#a85a0c", fontweight="bold")
    ax.set_title(label, fontsize=8, loc="center")
    ax.set_xlim(LO, HI); ax.set_ylim(LO, HI); ax.set_aspect("equal")
    ax.set_xticks([0, 1, 2, 3, 4]); ax.set_yticks([0, 1, 2, 3, 4])
    ax.set_xticklabels(["1", "10", "10²", "10³", "10⁴"]); ax.set_yticklabels(["1", "10", "10²", "10³", "10⁴"])
    ax.set_xlabel("Linear reference (mean CPM)")
    if k == 0:
        ax.set_ylabel("Graph (mean CPM)")
    ax.text(-0.2 if k == 0 else -0.08, 1.04, "abc"[k], transform=ax.transAxes, fontweight="bold", fontsize=9)
    summary.append((label, len(d), rho, within, hl["one copy per genome"], hl["several copies in a genome"]))

h, l = axes[0].get_legend_handles_labels()
order = [l.index(LEGEND[c]) for c in ("one copy per genome", "several copies in a genome", "no orthogroup")]
fig.legend([h[i] for i in order], [l[i] for i in order], loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.33),
           markerscale=4, handletextpad=0.3, columnspacing=1.5, title="Reference gene's orthogroup", title_fontsize=7)
fig.savefig(os.path.join(a.out, "graph_vs_linear.png"))
for s in summary:
    print("%s\tloci=%d\tspearman=%.3f\twithin2x=%.1f%%\tlin>2x one=%.1f%% several=%.1f%%" % s)
print("written:", os.path.join(a.out, "graph_vs_linear.png"))
