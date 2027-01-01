"""Figures 1, 2, 3, S1 and S2 of the citrus pangenome data paper, in one plain style.

  figure1.png  : workflow of the resource: input data, processing, deposited data (no data are read);
                 the citrus slice has one segment per genome
  figure2.png  : a) sequence of the FULL and CLIP graphs and core sequence as genomes are added;
                 b) core, dispensable and private sequence of each graph
  figure3.png  : core, dispensable and specific genes of each genome
  figureS1.png : selected GO terms enriched in all six genomes, by gene class
  figureS2.png : selected GO terms enriched in core genes in all six genomes

Usage (project folder):
  python3 with_fonts.py make_paper_figures.py \
    --growth results_wf/graph/stats/growth_curve.tsv --growth-clip results_wf/graph/stats/growth_curve_clip.tsv \
    --sharing results_wf/graph/stats/node_sharing.tsv --sharing-clip results_wf/graph/stats/node_sharing_clip.tsv \
    --classes results_wf/orthology/gene_classes/gene_classes_summary.tsv \
    --go results_wf/orthology/go/go_enriched_summary.tsv --out results_wf/figures_paper
Saved at 600 dpi, at most 180 mm wide, text 7 pt or more.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle, Wedge

p = argparse.ArgumentParser()
for o in ("growth", "growth-clip", "sharing", "sharing-clip", "classes", "go"):
    p.add_argument(f"--{o}", required=True)
p.add_argument("--out", default=".")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3,
    "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42,
})
GENOMES = {  # identity colours, the same in Figures 1, 5 and S3
    "CITMAJ": ("C. maxima", "pummelo", "#c9d94a"), "CITRE": ("C. reticulata", "mandarin", "#f08a1c"),
    "CITME": ("C. medica", "citron", "#f2cf1d"), "CITMI": ("C. micrantha", "papeda", "#6f9a2c"),
    "CITAUS": ("C. australis", "round lime", "#3f7a3a"), "CITAS": ("C. australasica", "finger lime*", "#5b3a5e"),
}
CLASS_COL = ["#2f5d8a", "#a9c1d9", "#d9822b"]  # core, dispensable, private or specific
BLUES = LinearSegmentedColormap.from_list("blues", ["#dce8f3", "#8fb3d4", "#4a7fb0", "#1f4e79", "#0b2545"])
INK, GREY, EDGE = "#222222", "#555555", "#1f3b57"


def save(fig, name):
    fig.savefig(os.path.join(a.out, name))
    plt.close(fig)
    print("written:", os.path.join(a.out, name))


def swatches():
    return [Rectangle((0, 0), 1, 1, fc=c, lw=0) for c in CLASS_COL]


# ------------------------------------------------------------------ read everything first
gf, gc = (pd.read_csv(f, sep="\t") for f in (a.growth, a.growth_clip))
sharing = {"FULL": pd.read_csv(a.sharing, sep="\t").set_index("class"),
           "CLIP": pd.read_csv(a.sharing_clip, sep="\t").set_index("class")}
cls = pd.read_csv(a.classes, sep="\t").set_index("genome")
go = pd.read_csv(a.go, sep="\t")
n_tx = int(cls.loc[list(GENOMES), "genes"].sum())

# ------------------------------------------------------------------ Figure 1
fig = plt.figure(figsize=(177 * MM, 122 * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 180); ax.set_ylim(-4, 120); ax.axis("off")
XI, WI, XS, WS, XO, WO = 2, 53, 67, 49, 128, 50


def box(x, top, w, h, title, lines, fc="white", ec="#8c8c8c"):
    ax.add_patch(Rectangle((x, top - h), w, h, fc=fc, ec=ec, lw=0.7))
    ax.text(x + 2, top - 2, title, ha="left", va="top", fontsize=7.5, fontweight="bold", color=INK)
    for i, t in enumerate(lines):
        ax.text(x + 2, top - 6.3 - i * 3.7, t, ha="left", va="top", color=INK)


def arrow(start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=GREY,
                                 shrinkA=0, shrinkB=0))


for x, w, t in ((XI, WI, "Input data"), (XS, WS, "Processing"), (XO, WO, "Deposited data")):
    ax.text(x, 117.3, t, ha="left", va="center", fontsize=7.5, color=GREY)
    ax.plot([x, x + w], [114.6] * 2, color=GREY, lw=0.6)
TOP, HGT = [111.5, 86.5, 62, 39.5, 18], [18.5, 18.5, 15.5, 14.5, 18.5]
STEPS = [("1  Pangenome graph", ["Minigraph-Cactus,", "reference CITMAJ"]),
         ("2  Pantranscriptome", ["vg rna on the FULL graph,", f"{n_tx:,} transcripts"]),
         ("3  Cross-genome loci", ["Shared graph sequence and", "OrthoFinder, 51,687 loci"]),
         ("4  RNA-seq quantification", ["vg mpmap–rpvg, reads", "summed per locus"]),
         ("5  Technical validation", ["vg mpmap–rpvg compared with", "STAR–featureCounts and", "Salmon"])]
DEPOSIT = [("Graphs and variants", ["FULL and CLIP graphs (GFA, GBZ)", "Whole-genome alignment (HAL)",
                                    "Variants against CITMAJ (VCF)"]),
           ("Pantranscriptome and annotations", ["Spliced graph (PG) and GBWT", "Transcripts (FASTA, TSV)",
                                                 "Genes (GFF3), CITMAJ repeats (BED)"]),
           ("Loci and gene classes", ["Cross-genome locus tables (TSV)", "Orthogroups, gene classes, GO"]),
           ("Expression matrices", ["Graph: locus counts and TPM", "Salmon: locus counts"]),
           ("Validation tables", ["Simulated truth and accuracy", "Salmon against featureCounts",
                                  "Liftoff summaries"])]
mid = [t - h / 2 for t, h in zip(TOP, HGT)]
for i in range(5):
    box(XS, TOP[i], WS, HGT[i], *STEPS[i], fc="#e8eef5", ec="#2f5d8a")
    box(XO, TOP[i], WO, HGT[i], *DEPOSIT[i])
    arrow((XS + WS, mid[i]), (XO, mid[i]))
    if i < 4:
        arrow((XS + WS / 2, TOP[i] - HGT[i]), (XS + WS / 2, TOP[i + 1]))
box(XI, TOP[0], WI, 39.5, "Six chromosome-scale genomes", [])
# one citrus slice, a segment per genome, clockwise from the top in the order of the list
cx, cy, rad = XI + 9.8, TOP[0] - 19.2, 7.9
ax.add_patch(Circle((cx, cy), rad, fc="#e9a13b", lw=0))
ax.add_patch(Circle((cx, cy), rad * 0.9, fc="white", lw=0))
for j, (g, (sp, common, col)) in enumerate(GENOMES.items()):
    t = np.deg2rad(90 - 60 * j)  # segment shifted outwards: thin white gaps of even width
    ax.add_patch(Wedge((cx + 0.5 * np.cos(t), cy + 0.5 * np.sin(t)), rad * 0.79, 60 - 60 * j, 120 - 60 * j, fc=col, lw=0))
    y = TOP[0] - 8.7 - j * 4.2
    ax.add_patch(Rectangle((XI + 19.3, y - 1.1), 2.2, 2.2, fc=col, lw=0))
    ax.text(XI + 22.5, y, g, ha="left", va="center", color=INK)
    ax.text(XI + 34.3, y, sp + ("*" if g == "CITAS" else ""), ha="left", va="center", style="italic", color=INK)
ax.text(XI + 2, TOP[0] - 32.6, "* natural interspecific hybrid with", ha="left", va="top", color=GREY)
ax.text(XI + 3.6, TOP[0] - 35.9, "C. australis", ha="left", va="top", style="italic", color=GREY)
ax.text(XI + 17, TOP[0] - 35.9, "introgressions", ha="left", va="top", color=GREY)
box(XI, TOP[2] + 1, WI, 12, "Gene annotations", ["EuGene, six genomes (GFF3)"])
box(XI, TOP[3] - 1.25, WI, 12, "Public RNA-seq", ["39 runs, eight groups"])
box(XI, TOP[4] - 2, WI, 14.5, "Simulated RNA-seq", ["Two hybrids, three replicates", "of 2 million read pairs each"])
for i in (0, 3, 4):
    arrow((XI + WI, mid[i]), (XS, mid[i]))
ya = TOP[2] - 5  # the annotations feed the pantranscriptome and the loci
ax.plot([XI + WI, 61], [ya, ya], color=GREY, lw=0.8, solid_capstyle="butt")
ax.plot([61, 61], [mid[2], mid[1]], color=GREY, lw=0.8)
for i in (1, 2):
    arrow((61, mid[i]), (XS, mid[i]))
save(fig, "figure1.png")

# ------------------------------------------------------------------ Figure 2
fig = plt.figure(figsize=(176 * MM, 66 * MM))
ax = fig.add_axes([0.075, 0.2, 0.44, 0.68])
x = gf.n_genomes.values
for v, col, ls, mk, lab in ((gf.pangenome_bp, "#2f5d8a", "-", "o", "FULL graph"),
                            (gc.pangenome_bp, "#2f5d8a", (0, (4, 2)), "s", "CLIP graph"),
                            (gc.core_bp, "#6b6b6b", "-", "^", "Core")):
    v = v.values / 1e6
    ax.plot(x, v, color=col, ls=ls, lw=1.2, marker=mk, ms=4, mfc="white" if mk == "s" else col, mec=col, mew=1,
            clip_on=False)
    ax.text(x[-1] + 0.17, v[-1], lab, va="center", ha="left", fontsize=7.5, color=col)
ax.set_xticks(x); ax.set_xticklabels([f"{i}\n{g}" for i, g in zip(x, gf.added)])
ax.set_xlim(0.7, 7.15); ax.spines["bottom"].set_bounds(0.7, 6.1)
ax.set_ylim(0, max(1150, 1.07 * gf.pangenome_bp.max() / 1e6)); ax.set_yticks(range(0, 1001, 200))
ax.set_yticklabels([f"{t:,}" for t in range(0, 1001, 200)])
ax.set_ylabel("Sequence (Mb)"); ax.set_xlabel("Genomes added")
ax = fig.add_axes([0.62, 0.2, 0.375, 0.55])
for y, k in ((1, "FULL"), (0, "CLIP")):
    left = 0
    for j, c in enumerate(("core", "dispensable", "private")):
        w = sharing[k].loc[c, "bp"] / 1e6
        ax.barh(y, w, left=left, height=0.55, color=CLASS_COL[j], lw=0)
        ax.text(left + w / 2 + (4 if j == 0 else 0), y, f"{float(sharing[k].loc[c, 'bp_percent']):.0f}%", ha="center",
                va="center", color="white" if j == 0 else "black")
        left += w
    ax.text(left + 12, y, f"{left:,.0f} Mb", ha="left", va="center", color="#6b6b6b")
ax.set_yticks([1, 0]); ax.set_yticklabels(["FULL", "CLIP"]); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 1230); ax.set_ylim(-0.5, 1.5); ax.set_xticks(range(0, 1001, 250))
ax.set_xticklabels([f"{t:,}" for t in range(0, 1001, 250)]); ax.set_xlabel("Graph sequence (Mb)")
ax.legend(swatches(), ["Core (6)", "Dispensable (2–5)", "Private (1)"], loc="lower left", bbox_to_anchor=(-0.02, 1.0),
          ncol=3, handlelength=1, handleheight=1, columnspacing=1.1, handletextpad=0.5)
fig.text(0.005, 0.955, "a", fontsize=9, fontweight="bold", va="center")
fig.text(0.565, 0.955, "b", fontsize=9, fontweight="bold", va="center")
save(fig, "figure2.png")

# ------------------------------------------------------------------ Figure 3
fig, ax = plt.subplots(figsize=(120 * MM, 56 * MM))
for y, (g, (sp, _, _)) in zip(range(5, -1, -1), GENOMES.items()):
    r = cls.loc[g]; left = 0
    for j, c in enumerate(("core", "dispensable", "specific")):
        w, pc = r[c] / 1e3, f"{100 * r[c] / r['genes']:.1f}%"
        ax.barh(y, w, left=left, height=0.66, color=CLASS_COL[j], lw=0)
        if j < 2:
            ax.text(left + w / 2, y, pc, ha="center", va="center", color="white" if j == 0 else "black")
        left += w
    ax.text(left + 0.25, y, pc, ha="left", va="center", color="#8a4a0c")
    ax.text(-4.75, y, sp, ha="right", va="center", style="italic")
    ax.text(-4.35, y, f"({g})", ha="left", va="center")
ax.set_yticks([]); ax.set_xlim(0, 33); ax.set_xticks(range(0, 31, 5)); ax.set_xlabel("Number of genes (thousands)")
fig.legend(swatches(), ["Core (6 genomes)", "Dispensable (2–5)", "Specific (1) or unassigned"], loc="upper center",
           bbox_to_anchor=(0.5, 1.03), ncol=3, handlelength=1, handleheight=1, columnspacing=1.6)
save(fig, "figure3.png")


# ------------------------------------------------------------------ GO tables: terms enriched in all six genomes
def shared(name):
    d = go[go["class"] == name]
    k = d.groupby("GO")["genome"].nunique()
    s = (d[d.GO.isin(k[k == len(GENOMES)].index)].groupby(["GO", "name", "namespace"])
         .agg(fold=("fold", "median"), fold_min=("fold", "min"), fold_max=("fold", "max"), fdr=("FDR", "max"),
              genes=("in_class", "median")).reset_index())
    return s[~s.name.str.startswith("obsolete")].set_index("GO")


SHORT = {"carboxylic acid transmembrane transporter activity": "carboxylic acid transporter activity",
         "DNA-binding transcription factor activity": "transcription factor activity",
         "regulation of protein modification process": "regulation of protein modification",
         "protein serine/threonine kinase activity": "Ser/Thr protein kinase activity",
         "sesquiterpene biosynthetic process": "sesquiterpene biosynthesis",
         "regulation of DNA-templated transcription": "regulation of transcription",
         "monoatomic anion transmembrane transporter activity": "anion transmembrane transporter activity",
         "monoatomic anion transmembrane transport": "anion transmembrane transport"}


def label(n):
    n = SHORT.get(n, n)
    return n[0].upper() + n[1:]


def logq(q):  # limited to 30, shown as ">= 30" on the scale of Figure S1
    return -np.log10(np.clip(q, 1e-30, 1))


def colour_scale(fig, rect, norm, ticks, labels):
    ca = fig.add_axes(rect)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=BLUES), cax=ca)
    cb.set_ticks(ticks); cb.set_ticklabels(labels); cb.outline.set_linewidth(0.5); ca.tick_params(width=0.5, length=2)
    ca.text(0, 1.07, "−log₁₀ FDR", transform=ca.transAxes, ha="left", va="bottom")


def rings(sizes):
    return [Line2D([], [], ls="", marker="o", ms=np.sqrt(s), mfc="white", mec=EDGE, mew=0.6) for s in sizes]


tabs = {c: shared(c) for c in ("core", "dispensable", "specific")}
names = {}
for t in tabs.values():
    names.update(t["name"].to_dict())

# ------------------------------------------------------------------ Figure S1
TERMS = [("GO:0003700", "Regulation"), ("GO:0006355", "Regulation"), ("GO:0004842", "Regulation"),
         ("GO:0031399", "Regulation"), ("GO:0009965", "Development"), ("GO:0090701", "Development"),
         ("GO:0003777", "Development"), ("GO:0098656", "Transport"), ("GO:0046943", "Transport"),
         ("GO:0004674", "Signalling"), ("GO:0007165", "Signalling"), ("GO:0043531", "Defence"),
         ("GO:0051707", "Defence"), ("GO:0042742", "Defence"), ("GO:0080027", "Defence"), ("GO:0004364", "Defence"),
         ("GO:0010333", "Terpenes"), ("GO:0034002", "Terpenes"), ("GO:0051762", "Terpenes")]
lost = [g for g, _ in TERMS if g not in names]
if lost:
    print("WARNING figure S1, not enriched in all six genomes, left out:", ", ".join(lost))
TERMS = [t for t in TERMS if t[0] in names]
n, size = len(TERMS), lambda f: 26 * f ** 2
fig = plt.figure(figsize=(136 * MM, 118 * MM)); ax = fig.add_axes([0.37, 0.03, 0.36, 0.9])
norm, grp, start = Normalize(0, 30), [g for _, g in TERMS], 0
for i, (g, _) in enumerate(TERMS):
    for j, c in enumerate(tabs):
        if g in tabs[c].index:
            r = tabs[c].loc[g]
            ax.scatter(j, n - 1 - i, s=size(r.fold), color=BLUES(norm(logq(r.fdr))), edgecolor=EDGE, lw=0.6, zorder=3)
for k in range(1, n + 1):
    if k == n or grp[k] != grp[start]:
        ax.text(2.62, n - 1 - (start + k - 1) / 2, grp[start], ha="left", va="center", fontsize=7.5)
        if k < n:
            ax.axhline(n - k - 0.5, color="#c9c9c9", lw=0.6, zorder=0)
        start = k
for v in (0.5, 1.5):
    ax.axvline(v, color="#e3e3e3", lw=0.6, zorder=0)
ax.set_xlim(-0.5, 2.5); ax.set_ylim(-0.6, n - 0.4)
ax.set_yticks(range(n)); ax.set_yticklabels([label(names[g]) for g, _ in TERMS][::-1])
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Core", "Dispensable", "Specific"], fontsize=7.5)
ax.xaxis.tick_top(); ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
colour_scale(fig, [0.915, 0.56, 0.022, 0.28], norm, [0, 10, 20, 30], ["0", "10", "20", "≥30"])
fig.legend(rings([size(f) for f in (1.2, 1.8, 2.5)]), ["1.2", "1.8", "2.5"], title="Fold\nenrichment",
           loc="upper left", bbox_to_anchor=(0.885, 0.43), title_fontsize=7, labelspacing=1.1, handletextpad=0.8,
           borderpad=0)
save(fig, "figureS1.png")

# ------------------------------------------------------------------ Figure S2
PICK = {"Biological process": ["GO:0006355", "GO:0010468", "GO:0006996", "GO:0098656", "GO:0048285", "GO:0031399",
                               "GO:0006259", "GO:0050790"],
        "Molecular function": ["GO:0003700", "GO:0043565", "GO:0008509", "GO:0004842", "GO:0016746", "GO:0003777"],
        "Cellular component": ["GO:0005634", "GO:0005730", "GO:0098791"]}
core = tabs["core"]
lost = [g for v in PICK.values() for g in v if g not in core.index]
if lost:
    print("WARNING figure S2, not enriched in all six genomes, left out:", ", ".join(lost))
PICK = {k: [g for g in v if g in core.index] for k, v in PICK.items()}
sel = core.loc[sum(PICK.values(), [])]
vmax = int(np.ceil(logq(sel.fdr).max())); norm = Normalize(0, vmax); size2 = lambda g: 8 + 3.2 * np.sqrt(g)
rows = len(sel) + len(PICK)
fig = plt.figure(figsize=(150 * MM, (12 + 4.2 * rows) * MM)); ax = fig.add_axes([0.335, 0.115, 0.47, 0.86])
y, ticks, labs = 0, [], []
for title, ids in PICK.items():
    ax.text(0.985, y, title, ha="left", va="center", fontsize=7.5, fontweight="bold",
            bbox=dict(fc="white", ec="none", pad=1.5))
    y -= 1
    for _, r in core.loc[ids].sort_values("fold", ascending=False).iterrows():
        ax.plot([r.fold_min, r.fold_max], [y, y], color="#6b6b6b", lw=0.9, zorder=2, solid_capstyle="butt")
        ax.scatter(r.fold, y, s=size2(r.genes), color=BLUES(norm(logq(r.fdr))), edgecolor=EDGE, lw=0.6, zorder=3)
        ticks.append(y); labs.append(label(r["name"])); y -= 1
    y -= 0.35
xmax = max(1.42, np.ceil(sel.fold_max.max() * 10) / 10 + 0.02)  # no bar cut
ax.set_yticks(ticks); ax.set_yticklabels(labs); ax.tick_params(axis="y", length=0); ax.set_ylim(y + 0.6, 0.6)
ax.axvline(1, color="#b5b5b5", lw=0.7, ls=(0, (3, 3)), zorder=0); ax.spines["left"].set_visible(False)
ax.set_xlim(0.98, xmax); ax.set_xticks(np.arange(1, xmax, 0.1)); ax.set_xlabel("Fold enrichment in core genes")
step = max(1, round(vmax / 3)); t = [v for v in range(0, vmax + 1, step)]
colour_scale(fig, [0.86, 0.6, 0.02, 0.28], norm, t, [str(v) for v in t])
fig.legend(rings([size2(g) for g in (50, 500, 2000)]), ["50", "500", "2,000"], title="Core genes", loc="upper left",
           bbox_to_anchor=(0.835, 0.45), title_fontsize=7, labelspacing=0.9, handletextpad=0.8, borderpad=0)
save(fig, "figureS2.png")
