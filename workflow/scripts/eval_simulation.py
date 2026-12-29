"""Accuracy of each method on the simulated hybrid: estimated against true read pairs, per locus.

Methods: the graph (rpvg, locus matrix), the linear reference of the two parents (STAR +
featureCounts, gene matrix) and Salmon on the two parental transcriptomes (gene matrix).
Levels are compared as mean CPM over the replicates (each method normalised by its own assigned
total), as in compare.py; 2-fold calls use log2((estimate + 0.5) / (truth + 0.5)).
Loci are classed by the OrthoFinder orthogroup of their genes in the two simulated genomes
(several copies in at least one genome / one copy per genome / no orthogroup).

Outputs in --out: accuracy.tsv (one column per method), loci_accuracy.tsv (per locus).
"""
import argparse
import csv
import math
import os
from collections import Counter, defaultdict

from common import gene_to_locus, genome_args, pantranscriptome_info, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--truth", required=True)
p.add_argument("--pan-info", required=True)
p.add_argument("--g2l", required=True)
p.add_argument("--info", required=True, help="locus_info.tsv")
p.add_argument("--graph", required=True, help="graph_locus_counts.tsv")
p.add_argument("--linear", required=True, help="linear gene matrix GENOME__gene")
p.add_argument("--salmon", required=True, help="Salmon gene matrix GENOME__gene (the two parental transcriptomes)")
p.add_argument("--salmon6", help="Salmon gene matrix GENOME__gene on the transcriptomes of all six genomes")
p.add_argument("--orthogroups", required=True)
p.add_argument("--counts", required=True, help="Orthogroups.GeneCount.tsv")
p.add_argument("--min-cpm", type=float, default=1)
p.add_argument("--out", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

gffs = genome_args(a.gff)
t2g = tx2gene(gffs)
g2l = gene_to_locus(a.g2l)
pan = pantranscriptome_info(a.pan_info)
linfo = {r["locus"]: r for r in read_tsv(a.info)}


def locus_of(genome, gene):
    return g2l.get((genome, gene), f"unlinked:{genome}:{gene}")


# truth: pairs per locus and per genome
truth_rows = list(read_tsv(a.truth))
runs = [c for c in truth_rows[0] if c not in ("transcript", "genome", "length", "tpm")]
sim_genomes = sorted({r["genome"] for r in truth_rows}, key=list(gffs).index)
T, t_genome = defaultdict(lambda: defaultdict(float)), defaultdict(float)
for r in truth_rows:
    genome, tx = pan.get(r["transcript"], (r["genome"], r["transcript"]))
    locus = locus_of(genome, t2g.get((genome, tx), tx))
    for s in runs:
        T[locus][s] += float(r[s])
        t_genome[genome] += float(r[s])
total_pairs = {s: sum(T[l][s] for l in T) for s in runs}


def _check_rows(path, rows, key):
    """Refuse a matrix that cannot be compared, instead of reading the gap as zero."""
    if not rows:
        raise SystemExit(f"{path}: no data row")
    missing = [s for s in runs if s not in rows[0]]
    if missing:
        raise SystemExit(f"{path}: replicate column(s) missing: {' '.join(missing)}"
                         f" (columns present: {' '.join(str(c) for c in rows[0])})")
    dup = sorted(k for k, n in Counter(r[key] for r in rows).items() if n > 1)
    if dup:
        raise SystemExit(f"{path}: {len(dup)} repeated {key} value(s), e.g. {' '.join(dup[:5])}")


def _value(path, r, key, s):
    v = float(r[s])
    if not math.isfinite(v):
        raise SystemExit(f"{path}: {r[key]}, replicate {s}: not a finite number ({r[s]!r})")
    return v


def _check_totals(path, M):
    for s in runs:
        if not sum(M[l][s] for l in M):
            raise SystemExit(f"{path}: replicate {s} sums to zero")


def gene_matrix(path):
    M, per_genome = defaultdict(lambda: defaultdict(float)), defaultdict(float)
    rows = list(read_tsv(path))
    _check_rows(path, rows, "Gene")
    for r in rows:
        genome, gene = r["Gene"].split("__", 1)
        for s in runs:
            v = _value(path, r, "Gene", s)
            M[locus_of(genome, gene)][s] += v
            per_genome[genome] += v
    _check_totals(path, M)
    return M, per_genome


def locus_matrix(path):
    M, per_genome = defaultdict(lambda: defaultdict(float)), defaultdict(float)
    rows = list(read_tsv(path))
    _check_rows(path, rows, "locus")
    for r in rows:
        l = r["locus"]
        for s in runs:
            M[l][s] += _value(path, r, "locus", s)
    _check_totals(path, M)
    return M, per_genome


methods = {"graph (rpvg)": locus_matrix(a.graph), "linear (STAR + featureCounts)": gene_matrix(a.linear),
           "parental transcriptomes (Salmon)": gene_matrix(a.salmon)}
if a.salmon6:
    methods["six transcriptomes (Salmon)"] = gene_matrix(a.salmon6)

# orthogroup copy class of each locus, from its genes in the simulated genomes
tx_gene = {}
for (g, tx), gene in t2g.items():
    tx_gene[tx] = gene
gene_og = {}
with open(a.orthogroups) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        for col in rd.fieldnames[1:]:
            for pid in (r.get(col) or "").split(", "):
                if pid:
                    tx = pid.split("|", 1)[-1]
                    gene_og[tx_gene.get(tx, tx)] = r["Orthogroup"]
og_class = {}
with open(a.counts) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        n = [int(v) for k, v in r.items() if k not in ("Orthogroup", "Total")]
        og_class[r["Orthogroup"]] = "several copies" if max(n) > 1 else "one copy"


def locus_class(l):
    i = linfo.get(l)
    genes = []
    if i:
        for g in sim_genomes:
            genes += [x for x in i.get(f"{g}_genes", "").split(",") if x]
    elif l.startswith("unlinked:"):
        genes = [l.split(":", 2)[2]]
    cls = {og_class.get(gene_og.get(x), "no orthogroup") for x in genes}
    return "several copies" if "several copies" in cls else "one copy" if "one copy" in cls else "no orthogroup"


def mean_cpm(M):
    tot = {s: sum(M[l][s] for l in M) or 1 for s in runs}
    return {l: sum(1e6 * M[l][s] / tot[s] for s in runs) / len(runs) for l in M}, tot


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
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((v - mx) ** 2 for v in x)); sy = math.sqrt(sum((v - my) ** 2 for v in y))
    return sum((u - mx) * (v - my) for u, v in zip(x, y)) / (sx * sy) if sx and sy else float("nan")


ct, _ = mean_cpm(T)
true_expr = {l for l, v in ct.items() if v >= a.min_cpm}
cls = {l: locus_class(l) for l in set(T) | {l for M, _ in methods.values() for l in M}}
pct = lambda n, d: f"{100 * n / max(d, 1):.1f} %"
res, per_locus = {}, {}
true_share = {g: 100 * t_genome[g] / (sum(t_genome.values()) or 1) for g in sim_genomes}
for name, (M, per_genome) in methods.items():
    ce, tot = mean_cpm(M)
    lfc = {l: math.log2((ce.get(l, 0) + 0.5) / (ct[l] + 0.5)) for l in true_expr}
    either = sorted(true_expr | {l for l, v in ce.items() if v >= a.min_cpm})
    rho = pearson(ranks([ce.get(l, 0) for l in either]), ranks([ct.get(l, 0) for l in either]))
    fp = [l for l, v in ce.items() if v >= a.min_cpm and ct.get(l, 0) < 0.1]
    absl = sorted(abs(v) for v in lfc.values())
    r = {
        "read pairs assigned (% of simulated pairs)": pct(sum(tot.values()), sum(total_pairs.values())),
        f"loci expressed in the truth (mean CPM >= {a.min_cpm})": len(true_expr),
        "Spearman with the truth, loci expressed in either": f"{rho:.3f}",
        "true loci within 2-fold": pct(sum(abs(v) <= 1 for v in lfc.values()), len(lfc)),
        "true loci > 2-fold too low": pct(sum(v < -1 for v in lfc.values()), len(lfc)),
        "true loci > 2-fold too high": pct(sum(v > 1 for v in lfc.values()), len(lfc)),
        "median |log2 estimate / truth|": f"{absl[len(absl) // 2]:.3f}",
        f"false loci (truth < 0.1 CPM, estimate >= {a.min_cpm} CPM)": len(fp),
    }
    # replicate by replicate (CPM within each replicate): mean and standard deviation
    rep_w, rep_r = [], []
    for s_ in runs:
        te = sum(M[l][s_] for l in M) or 1
        tt = sum(T[l][s_] for l in T) or 1
        e1 = {l: 1e6 * M[l][s_] / te for l in M}
        t1 = {l: 1e6 * T[l][s_] / tt for l in T}
        lf = [math.log2((e1.get(l, 0) + 0.5) / (t1.get(l, 0) + 0.5)) for l in true_expr]
        rep_w.append(100 * sum(abs(v) <= 1 for v in lf) / max(len(lf), 1))
        ev = sorted(true_expr | {l for l, v in e1.items() if v >= a.min_cpm})
        rep_r.append(pearson(ranks([e1.get(l, 0) for l in ev]), ranks([t1.get(l, 0) for l in ev])))
    sd = lambda x: (sum((v - sum(x) / len(x)) ** 2 for v in x) / max(len(x) - 1, 1)) ** 0.5
    r["true loci within 2-fold, per replicate (mean \u00b1 s.d.)"] = f"{sum(rep_w) / len(rep_w):.1f} \u00b1 {sd(rep_w):.1f} %"
    r["Spearman, per replicate (mean \u00b1 s.d.)"] = f"{sum(rep_r) / len(rep_r):.3f} \u00b1 {sd(rep_r):.3f}"
    # raw counts against the true read pairs, no normalisation (same number of input fragments)
    me = {l: sum(M[l][s_] for s_ in runs) / len(runs) for l in M}
    mt = {l: sum(T[l][s_] for s_ in runs) / len(runs) for l in T}
    raw = [math.log2((me.get(l, 0) + 0.5) / (mt[l] + 0.5)) for l in true_expr]
    r["raw counts: true loci within 2-fold"] = pct(sum(abs(v) <= 1 for v in raw), len(raw))
    r["raw counts: true loci > 2-fold too low"] = pct(sum(v < -1 for v in raw), len(raw))
    r["raw counts: median log2 estimate / truth"] = f"{sorted(raw)[len(raw) // 2]:.3f}"
    for lo, hi in ((1, 5), (5, 20), (20, 100), (100, float("inf"))):
        sel = [v for l, v in lfc.items() if lo <= ct[l] < hi]
        r[f"truth {lo}-{hi if hi != float('inf') else ''} CPM: within 2-fold"] = pct(sum(abs(v) <= 1 for v in sel), len(sel)) + f" (n = {len(sel)})"
    for c in ("one copy", "several copies", "no orthogroup"):
        sel = [v for l, v in lfc.items() if cls[l] == c]
        r[f"{c}: true loci"] = len(sel)
        r[f"{c}: within 2-fold"] = pct(sum(abs(v) <= 1 for v in sel), len(sel))
        r[f"{c}: > 2-fold too low"] = pct(sum(v < -1 for v in sel), len(sel))
    if per_genome:
        s = sum(per_genome.values()) or 1
        for g in sim_genomes:
            r[f"share on {g} (truth {true_share[g]:.1f} %)"] = f"{100 * per_genome.get(g, 0) / s:.1f} %"
        if len(per_genome) > len(sim_genomes):
            # References that hold genomes beyond the two parents (the six-transcriptome Salmon
            # index). The parental index holds only the two, so the row stays empty there, as the
            # remainder it would report does not exist.
            other = sum(v for k, v in per_genome.items() if k not in sim_genomes)
            r["share on the four other genomes"] = f"{100 * other / s:.1f} %"
        if len(per_genome) > len(sim_genomes):
            # References that hold genomes beyond the two parents (the six-transcriptome Salmon
            # index). The parental index holds only the two, so the row stays empty there, as the
            # remainder it would report does not exist.
            other = sum(v for k, v in per_genome.items() if k not in sim_genomes)
            r["share on the four other genomes"] = f"{100 * other / s:.1f} %"
    res[name] = r
    per_locus[name] = (ce, lfc)

graph_share = os.path.join(os.path.dirname(a.graph), "genome_share.tsv")
if os.path.exists(graph_share):
    # columns written by graph_matrix.py: run, genome, reads, percent
    gs = defaultdict(float)
    for r in read_tsv(graph_share):
        if r.get("percent") != "NA" and r.get("run") in runs:
            gs[r["genome"]] += float(r["reads"])
    s = sum(gs.values()) or 1
    for g in sim_genomes:
        res["graph (rpvg)"][f"share on {g} (truth {true_share[g]:.1f} %)"] = f"{100 * gs[g] / s:.1f} %"
    res["graph (rpvg)"]["share on the four other genomes"] = \
        f"{100 * sum(v for k, v in gs.items() if k not in sim_genomes) / s:.1f} %"

keys = list(dict.fromkeys(k for r in res.values() for k in r))
with open(os.path.join(a.out, "accuracy.tsv"), "w") as fh:
    fh.write("measure\t" + "\t".join(res) + "\n")
    for k in keys:
        fh.write(k + "\t" + "\t".join(str(res[m].get(k, "")) for m in res) + "\n")
with open(os.path.join(a.out, "loci_accuracy.tsv"), "w") as fh:
    fh.write("locus\tclass\tmeanCPM_truth\t" + "\t".join(f"meanCPM_{m.split()[0]}\tlog2_{m.split()[0]}_over_truth"
                                                           for m in per_locus) + "\n")
    for l in sorted(true_expr):
        fh.write(f"{l}\t{cls[l]}\t{ct[l]:.3f}\t" + "\t".join(
            f"{ce.get(l, 0):.3f}\t{lfc[l]:.2f}" for ce, lfc in per_locus.values()) + "\n")
for k in keys:
    print(k + "\t" + "\t".join(str(res[m].get(k, "")) for m in res))
