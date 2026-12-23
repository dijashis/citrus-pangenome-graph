"""Graph vs linear reference, per locus: which loci are expressed (mean CPM >= min),
whether the levels agree (within 2-fold), and a scatter plot.
Outputs in --out: summary.tsv, loci_comparison.tsv, scatter_graph_vs_linear.png"""
import argparse
import math
import os
from collections import defaultdict

from common import gene_to_locus, read_tsv

p = argparse.ArgumentParser()
p.add_argument("--graph", required=True, help="graph_locus_counts.tsv")
p.add_argument("--linear", required=True, help="linear gene count matrix (GENOME__gene)")
p.add_argument("--g2l", required=True)
p.add_argument("--info", required=True)
p.add_argument("--parents", required=True, help="genomes of the linear reference, e.g. CITRE+CITAS")
p.add_argument("--min-cpm", type=float, default=1)
p.add_argument("--out", required=True)
a = p.parse_args()
parents = a.parents.split("+")
g2l = gene_to_locus(a.g2l)
info = {r["locus"]: r for r in read_tsv(a.info)}

G = defaultdict(dict)
rows = list(read_tsv(a.graph))
samples = [c for c in rows[0] if c != "locus"]
for r in rows:
    for s in samples:
        G[r["locus"]][s] = float(r[s])

L = defaultdict(lambda: defaultdict(float))
lin_genome = defaultdict(float)
unlinked = 0.0
for r in read_tsv(a.linear):
    genome, gene = r["Gene"].split("__", 1)
    locus = g2l.get((genome, gene))
    n = sum(float(r[s]) for s in samples)
    lin_genome[genome] += n
    if locus is None:
        locus = f"unlinked:{genome}:{gene}"
        unlinked += n
    for s in samples:
        L[locus][s] += float(r[s])


def mean_cpm(M):
    tot = {s: sum(M[l].get(s, 0) for l in M) or 1 for s in samples}
    return {l: sum(1e6 * M[l].get(s, 0) / tot[s] for s in samples) / len(samples) for l in M}


def ranks(x):
    o = sorted(range(len(x)), key=lambda i: x[i])
    rk, i = [0.0] * len(x), 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[o[j + 1]] == x[o[i]]:
            j += 1
        for k in range(i, j + 1):
            rk[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return rk


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((v - mx) ** 2 for v in x))
    sy = math.sqrt(sum((v - my) ** 2 for v in y))
    return sum((u - mx) * (v - my) for u, v in zip(x, y)) / (sx * sy) if sx and sy else float("nan")


def has_parent(l):
    if l.startswith("unlinked:"):
        return l.split(":")[1] in parents
    return any(g in info.get(l, {}).get("genomes", "").split(",") for g in parents)


cg, cl = mean_cpm(G), mean_cpm(L)
loci = sorted(set(cg) | set(cl))
eg = {l for l in loci if cg.get(l, 0) >= a.min_cpm}
el = {l for l in loci if cl.get(l, 0) >= a.min_cpm}
either, both = sorted(eg | el), sorted(eg & el)
x, y = [cg.get(l, 0) for l in either], [cl.get(l, 0) for l in either]
lfc = sorted(math.log2((cg[l] + 0.5) / (cl[l] + 0.5)) for l in both)
same = sum(abs(v) <= 1 for v in lfc)
hi_g, hi_l = sum(v > 1 for v in lfc), sum(v < -1 for v in lfc)
only_g, only_l = eg - el, el - eg
top = lambda c: set(sorted(c, key=c.get, reverse=True)[:1000])
pct = lambda n, d: f"{n} ({100 * n / max(1, d):.1f} %)"
ref = "+".join(parents)
lin_total = sum(lin_genome.values()) or 1

lines = [
    ("samples", ", ".join(samples)),
    ("linear reference", ref),
    (f"expressed loci (mean CPM >= {a.min_cpm}), graph", len(eg)),
    ("expressed loci, linear", len(el)),
    ("expressed in both", len(both)),
    ("share of linear expressed loci also found by the graph", f"{100 * len(both) / max(1, len(el)):.1f} %"),
    ("expressed with the graph only", len(only_g)),
    (f"  of which loci with no {ref} gene", sum(not has_parent(l) for l in only_g)),
    ("expressed with the linear reference only", len(only_l)),
    ("Spearman, mean CPM, loci expressed in either", f"{pearson(ranks(x), ranks(y)):.3f}"),
    ("Pearson, log2(CPM + 1)", f"{pearson([math.log2(v + 1) for v in x], [math.log2(v + 1) for v in y]):.3f}"),
    ("top 1000 loci in common", len(top(cg) & top(cl))),
    ("loci expressed in both: same level (within 2-fold)", pct(same, len(both))),
    ("loci expressed in both: higher with the graph", pct(hi_g, len(both))),
    ("loci expressed in both: higher with the linear reference", pct(hi_l, len(both))),
    ("median graph / linear ratio", f"{2 ** lfc[len(lfc) // 2]:.2f}" if lfc else "NA"),
    ("linear counts on genes absent from the locus table", f"{unlinked:.0f}"),
] + [(f"linear counts on {g}", f"{100 * lin_genome[g] / lin_total:.1f} %") for g in parents]

os.makedirs(a.out, exist_ok=True)
with open(os.path.join(a.out, "summary.tsv"), "w") as fh:
    fh.write("measure\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in lines))

with open(os.path.join(a.out, "loci_comparison.tsv"), "w") as fh:
    fh.write("locus\tmeanCPM_graph\tmeanCPM_linear\tlog2_graph_over_linear\tstatus\tlevel\tn_genomes\tgenomes\t"
             + "\t".join(f"{g}_genes" for g in parents) + "\n")
    for l in loci:
        st = "both" if l in eg and l in el else "graph_only" if l in eg else "linear_only" if l in el else "not_expressed"
        v = math.log2((cg.get(l, 0) + 0.5) / (cl.get(l, 0) + 0.5))
        lv = ("same" if abs(v) <= 1 else "higher_graph" if v > 1 else "higher_linear") if st == "both" else ""
        i = info.get(l, {})
        fh.write(f"{l}\t{cg.get(l, 0):.3f}\t{cl.get(l, 0):.3f}\t{v:.2f}\t{st}\t{lv}\t{i.get('n_genomes', '')}\t"
                 f"{i.get('genomes', '')}\t" + "\t".join(i.get(f"{g}_genes", "") for g in parents) + "\n")
print("\n".join(f"{k}: {v}" for k, v in lines))

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 6))
    for name, ls, col in (("both", both, "#2f8a78"), ("graph only", sorted(only_g), "#c8742e"),
                          ("linear only", sorted(only_l), "#3d6f9e")):
        ax.scatter([math.log2(cl.get(l, 0) + 1) for l in ls], [math.log2(cg.get(l, 0) + 1) for l in ls],
                   s=3, alpha=0.4, c=col, label=f"{name} ({len(ls)})")
    m = max(math.log2(max(cg.values(), default=1) + 1), math.log2(max(cl.values(), default=1) + 1))
    ax.plot([0, m], [0, m], "k--", lw=1)
    ax.plot([0, m], [1, m + 1], "k:", lw=0.8)
    ax.plot([1, m + 1], [0, m], "k:", lw=0.8)
    ax.set_xlabel(f"linear {ref}: log2(mean CPM + 1)")
    ax.set_ylabel("pangenome graph: log2(mean CPM + 1)")
    ax.legend(markerscale=4, fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "scatter_graph_vs_linear.png"), dpi=200)
except ImportError as e:
    print("no plot:", e)
