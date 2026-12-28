"""Gene-content figures of the citrus pangenome data paper (plain matplotlib, citrus theme).

  gene_classes.png  : core / dispensable / specific genes of each genome, one citrus slice per genome
  go_classes.png    : GO terms enriched in all six genomes, compared between core, dispensable and
                      specific genes (dot plot as clusterProfiler's compareCluster: colour = FDR,
                      size = fold enrichment)
  go_core.png       : GO terms enriched in core genes in all six genomes (dot plot: x = fold enrichment)

Saved at 600 dpi, at most full page width (170 mm), sans-serif text >= 7 pt: BMC and most journals
ask for >= 300 dpi at final size (600 dpi for line art). The figures carry no sentence title: the
message goes in the legend. FDR colours use the largest FDR of the six genomes (the least
significant genome). GO terms chosen below (TERMS, PICKC) that are not enriched in all six genomes
are left out with a warning.

Inputs (from gene_classes.py and go_enrichment.py):
  --classes  results_wf/orthology/gene_classes/gene_classes_summary.tsv
  --go       results_wf/orthology/go/go_enriched_summary.tsv
Usage:
  python3 make_figures.py --classes ... --go ... --out results_wf/figures
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Circle, Patch, Wedge
from matplotlib.path import Path

p = argparse.ArgumentParser()
p.add_argument("--classes", required=True)
p.add_argument("--go", required=True)
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
FULL = 170 * MM          # full page width (BMC: 170 mm; single column 85 mm)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
    "legend.frameon": False, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

GENOMES = {  # code: (species, common name, rind colour of the fruit)
    "CITMAJ": ("C. maxima", "pummelo", "#c9d94a"),
    "CITRE": ("C. reticulata", "mandarin", "#f08a1c"),
    "CITME": ("C. medica", "citron", "#f2cf1d"),
    "CITMI": ("C. micrantha", "papeda", "#6f9a2c"),
    "CITAUS": ("C. australis", "round lime", "#3f7a3a"),
    "CITAS": ("C. australasica", "finger lime", "#5b3a5e"),
}
CLASS_COL = {"core": "#e8a317", "dispensable": "#f7d774", "specific": "#c2185b"}
CLASS_LABEL = {"core": "Core", "dispensable": "Dispensable", "specific": "Specific"}
# FDR colour scale: lemon -> orange -> blood orange
CITRUS_CMAP = LinearSegmentedColormap.from_list("citrus", ["#fbe58a", "#f6a51c", "#e0601a", "#9e2a14"])
ALBEDO = "#fffbea"

# segment lines of a citrus slice, used as a marker over a coloured dot
_ang = np.linspace(0, 2 * np.pi, 11)[:-1]
_v, _c = [], []
for t in _ang:
    _v += [(0.2 * np.cos(t), 0.2 * np.sin(t)), (0.8 * np.cos(t), 0.8 * np.sin(t))]
    _c += [Path.MOVETO, Path.LINETO]
SPOKES = Path(_v, _c)


def slice_dots(ax, x, y, size, colors, rind="#7a4a10"):
    """Dots drawn as citrus slices: dark rind ring, coloured pulp, white segment lines."""
    ax.scatter(x, y, s=size, color=rind, lw=0, zorder=3)
    ax.scatter(x, y, s=size * 0.70, c=colors, lw=0, zorder=4)
    ax.scatter(x, y, s=size * 0.70, marker=SPOKES, facecolor="none", edgecolor="white", lw=0.5, zorder=5)


# ------------------------------------------------------------------ 1. citrus slices per genome
cls = pd.read_csv(a.classes, sep="\t").set_index("genome")
fig, axes = plt.subplots(1, 6, figsize=(FULL, 2.35))
for ax, (code, (sp, common, rind)) in zip(axes, GENOMES.items()):
    r = cls.loc[code]
    n = r["genes"]
    ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Circle((0, 0), 1.0, color=rind, zorder=1))
    ax.add_patch(Circle((0, 0), 0.91, color=ALBEDO, zorder=2))
    start = 90.0
    for c in ("core", "dispensable", "specific"):
        v = r[c]
        ang = 360.0 * v / n
        ax.add_patch(Wedge((0, 0), 0.86, start - ang, start, width=0.64, facecolor=CLASS_COL[c],
                           edgecolor=ALBEDO, linewidth=1.2, zorder=3))
        mid = np.deg2rad(start - ang / 2)
        if c != "specific":
            ax.text(0.54 * np.cos(mid), 0.54 * np.sin(mid), f"{100 * v / n:.0f}%",
                    ha="center", va="center", fontsize=7, zorder=5)
        else:
            ax.annotate(f"{100 * v / n:.1f}%", xy=(0.86 * np.cos(mid), 0.86 * np.sin(mid)),
                        xytext=(0.30, 1.22), ha="left", va="center", fontsize=7, color="#8e1042",
                        arrowprops=dict(arrowstyle="-", color="#8e1042", lw=0.5), zorder=6)
        start -= ang
    ax.add_patch(Circle((0, 0), 0.20, color=ALBEDO, zorder=4))
    ax.text(0, -1.18, code, ha="center", va="top", fontsize=8, fontweight="bold")
    ax.text(0, -1.52, sp, ha="center", va="top", fontsize=7, style="italic")
    ax.text(0, -1.86, f"{int(n):,} genes", ha="center", va="top", fontsize=7, color="#555555")
    ax.set_xlim(-1.1, 1.1); ax.set_ylim(-2.25, 1.4)
fig.legend(handles=[Patch(facecolor=CLASS_COL[c], label=l) for c, l in
                    [("core", "Core (6 genomes)"), ("dispensable", "Dispensable (2–5)"), ("specific", "Specific (1)")]],
           loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.04), handlelength=1.2, columnspacing=1.5)
fig.subplots_adjust(wspace=0.08, left=0.0, right=1.0, bottom=0.12, top=1.0)
fig.savefig(os.path.join(a.out, "gene_classes.png"))
plt.close(fig)

# ------------------------------------------------------------------ GO terms enriched in all six genomes
go = pd.read_csv(a.go, sep="\t")


def shared(cls_name):
    d = go[go["class"] == cls_name]
    k = d.groupby("GO")["genome"].nunique()
    s = (d[d.GO.isin(k[k == len(GENOMES)].index)].groupby(["GO", "name", "namespace"])
         .agg(fold=("fold", "median"), fold_min=("fold", "min"), fold_max=("fold", "max"),
              fdr=("FDR", "max"), genes=("in_class", "median")).reset_index())
    return s[~s.name.str.startswith("obsolete")].set_index("GO")


def cap(n):
    return n[0].upper() + n[1:]


SHORT = {"Carboxylic acid transmembrane transporter activity": "Carboxylic acid transporter activity",
         "DNA-binding transcription factor activity": "Transcription factor activity",
         "Regulation of protein modification process": "Regulation of protein modification",
         "Protein serine/threonine kinase activity": "Ser/Thr protein kinase activity",
         "Sesquiterpene biosynthetic process": "Sesquiterpene biosynthesis",
         "Regulation of DNA-templated transcription": "Regulation of transcription",
         "Monoatomic anion transmembrane transporter activity": "Anion transmembrane transporter activity",
         "Monoatomic anion transmembrane transport": "Anion transmembrane transport",
         "Golgi apparatus subcompartment": "Golgi subcompartment"}


def label(n):
    n = cap(n)
    return SHORT.get(n, n)


def logq(q):
    return -np.log10(np.clip(q, 1e-30, 1))


# ------------------------------------------------------------------ 2. classes compared (compareCluster style)
# terms enriched in all six genomes in at least one class; a cell is drawn where the term is enriched in
# all six genomes for that class
TERMS = [  # (GO, group shown on the left)
    ("GO:0003700", "Regulation"), ("GO:0006355", "Regulation"), ("GO:0004842", "Regulation"), ("GO:0031399", "Regulation"),
    ("GO:0009965", "Development"), ("GO:0090701", "Development"), ("GO:0003777", "Development"),
    ("GO:0098656", "Transport"), ("GO:0046943", "Transport"),
    ("GO:0004674", "Signalling"), ("GO:0007165", "Signalling"),
    ("GO:0043531", "Defence"), ("GO:0051707", "Defence"), ("GO:0042742", "Defence"),
    ("GO:0080027", "Defence"), ("GO:0004364", "Defence"),
    ("GO:0010333", "Terpenes"), ("GO:0034002", "Terpenes"), ("GO:0051762", "Terpenes"),
]
tabs = {c: shared(c) for c in ("core", "dispensable", "specific")}
names = {}
for c in tabs:
    names.update(tabs[c]["name"].to_dict())
missing = [g for g, _ in TERMS if g not in names]
if missing:
    print("WARNING go_classes: not enriched in all six genomes in any class, left out:", ", ".join(missing))
TERMS = [(g, grp) for g, grp in TERMS if g in names]
rows = []
for i, (g, grp) in enumerate(TERMS):
    for j, c in enumerate(tabs):
        if g in tabs[c].index:
            r = tabs[c].loc[g]
            rows.append((i, j, r["fold"], r["fdr"], r["genes"]))
dd = pd.DataFrame(rows, columns=["i", "j", "fold", "fdr", "genes"])
vmax = np.ceil(logq(dd.fdr).max())
norm = Normalize(vmin=1.3, vmax=vmax)
fig, ax = plt.subplots(figsize=(110 * MM, 135 * MM))
ny = len(TERMS)
y = ny - 1 - dd.i.values
slice_dots(ax, dd.j.values, y, 18 + dd.fold.values ** 2 * 35, CITRUS_CMAP(norm(logq(dd.fdr.values))))
ax.set_yticks(range(ny))
ax.set_yticklabels([label(names[g]) for g, _ in TERMS][::-1])
ax.set_xticks(range(3)); ax.set_xticklabels([CLASS_LABEL[c] for c in tabs])
ax.set_ylim(-0.7, ny - 0.3)
ax.tick_params(axis="x", length=0)
ax.xaxis.tick_top()
ax.spines["bottom"].set_visible(False)
for x in (0.5, 1.5):
    ax.axvline(x, color="#e6e0cc", lw=0.5, zorder=0)
ax.set_xticks(range(3))
groups = [grp for _, grp in TERMS]
for k in range(1, ny):
    if groups[k] != groups[k - 1]:
        ax.plot([-0.5, 2.5], [ny - 1 - k + 0.5] * 2, color="#e6e0cc", lw=0.5, zorder=0)
start = 0
for k in range(1, ny + 1):  # group name right of the dots, centred on its rows
    if k == ny or groups[k] != groups[start]:
        ax.text(3.30, ny - 1 - (start + k - 1) / 2, groups[start], ha="right", va="center",
                fontsize=7, color="#7a4a10", fontweight="bold")
        start = k
ax.set_xlim(-0.6, 3.35)
sm = plt.cm.ScalarMappable(norm=norm, cmap=CITRUS_CMAP)
cb = fig.colorbar(sm, ax=ax, fraction=0.045, pad=0.02, aspect=28)
cb.set_label("−log10 FDR (least significant of 6 genomes)", fontsize=7); cb.ax.tick_params(labelsize=7, width=0.5)
cb.outline.set_linewidth(0.5)
for f in (1.2, 2.0, 2.5):
    ax.scatter([], [], s=18 + f ** 2 * 35, color="#b88a3a", label=f"{f:g}")
ax.legend(title="Fold enrichment", loc="upper center", bbox_to_anchor=(0.42, -0.05), ncol=3, title_fontsize=7,
          borderpad=0.2, handletextpad=0.3, columnspacing=1.5)
fig.savefig(os.path.join(a.out, "go_classes.png"))
plt.close(fig)

# ------------------------------------------------------------------ 3. core genes
PICKC = {"BP": ["GO:0006355", "GO:0010468", "GO:0006996", "GO:0098656", "GO:0048285", "GO:0031399", "GO:0006259", "GO:0050790"],
         "MF": ["GO:0003700", "GO:0043565", "GO:0008509", "GO:0004842", "GO:0016746", "GO:0003777"],
         "CC": ["GO:0005634", "GO:0005730", "GO:0098791"]}
NS_TITLE = {"BP": "Biological process", "MF": "Molecular function", "CC": "Cellular component"}
core = tabs["core"]
missing = [g for ids in PICKC.values() for g in ids if g not in core.index]
if missing:
    print("WARNING go_core: not enriched in core genes in all six genomes, left out:", ", ".join(missing))
PICKC = {ns: [g for g in ids if g in core.index] for ns, ids in PICKC.items()}
PICKC = {ns: ids for ns, ids in PICKC.items() if ids}
allq = logq(core.loc[sum(PICKC.values(), [])].fdr)
norm = Normalize(vmin=1.3, vmax=np.ceil(allq.max()))
counts = [len(v) for v in PICKC.values()]
fig, axes = plt.subplots(len(PICKC), 1, figsize=(120 * MM, 120 * MM), sharex=True, squeeze=False,
                         gridspec_kw=dict(height_ratios=counts, hspace=0.35))
axes = axes[:, 0]
for ax, (ns, ids) in zip(axes, PICKC.items()):
    t = core.loc[ids].sort_values("fold")
    yy = np.arange(len(t))
    ax.hlines(yy, t.fold_min, t.fold_max, color="#b88a3a", lw=0.8, zorder=2)
    slice_dots(ax, t.fold.values, yy, 14 + np.sqrt(t.genes.values) * 5.5, CITRUS_CMAP(norm(logq(t.fdr.values))))
    ax.set_yticks(yy); ax.set_yticklabels([label(n) for n in t.name])
    ax.axvline(1, color="#b5b5b5", lw=0.6, ls=(0, (3, 3)), zorder=1)
    ax.set_title(NS_TITLE[ns], fontweight="bold", color="#7a4a10", pad=2)
    ax.set_ylim(-0.7, len(t) - 0.3)
xmax = max(1.42, np.ceil(core.loc[sum(PICKC.values(), [])].fold_max.max() * 10) / 10 + 0.02)  # no bar cut
axes[-1].set_xlim(0.98, xmax); axes[-1].set_xticks(np.arange(1.0, xmax, 0.1))
axes[-1].set_xlabel("Fold enrichment in core genes (median; bar: range over 6 genomes)")
sm = plt.cm.ScalarMappable(norm=norm, cmap=CITRUS_CMAP)
cb = fig.colorbar(sm, ax=axes, fraction=0.04, pad=0.02, aspect=30)
cb.set_label("−log10 FDR (least significant of 6 genomes)", fontsize=7); cb.ax.tick_params(labelsize=7, width=0.5)
cb.outline.set_linewidth(0.5)
for g in (50, 500, 2000):
    axes[0].scatter([], [], s=14 + np.sqrt(g) * 5.5, color="#b88a3a", label=f"{g}")
axes[0].legend(title="Core genes", loc="upper left", bbox_to_anchor=(1.18, 1.0), title_fontsize=7,
               labelspacing=1.0, borderpad=0.2, handletextpad=0.4)
fig.savefig(os.path.join(a.out, "go_core.png"))
plt.close(fig)
print("written:", ", ".join(os.path.join(a.out, f) for f in ("gene_classes.png", "go_classes.png", "go_core.png")))
