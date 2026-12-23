"""Loci expressed with one method only, by expression level on the method that saw them.
Input: loci_comparison.tsv of compare.py (one or more, LABEL=path). For the loci expressed on the
linear reference only, the mean CPM on the linear reference (and on the graph); for the loci
expressed on the graph only, the mean CPM on the graph. Bins of mean CPM: 1-2, 2-5, 5-10, >= 10."""
import argparse
import statistics

from common import read_tsv

p = argparse.ArgumentParser()
p.add_argument("compare", nargs="+", help="LABEL=loci_comparison.tsv")
a = p.parse_args()
BINS = [(1, 2), (2, 5), (5, 10), (10, float("inf"))]


def dist(values):
    n = len(values) or 1
    cells = [f"{sum(lo <= v < hi for v in values)} ({100 * sum(lo <= v < hi for v in values) / n:.0f} %)" for lo, hi in BINS]
    return "\t".join(cells) + f"\t{statistics.median(values) if values else float('nan'):.2f}"


print("group\tloci\tclass\tCPM 1-2\tCPM 2-5\tCPM 5-10\tCPM >=10\tmedian CPM\tmedian CPM on the other method")
for spec in a.compare:
    label, path = spec.split("=", 1)
    rows = list(read_tsv(path))
    lin_only = [r for r in rows if r["status"] == "linear_only"]
    gra_only = [r for r in rows if r["status"] == "graph_only"]
    both = [r for r in rows if r["status"] == "both"]
    for name, sel, col, other in (("linear only", lin_only, "meanCPM_linear", "meanCPM_graph"),
                                  ("graph only", gra_only, "meanCPM_graph", "meanCPM_linear"),
                                  ("both (linear CPM)", both, "meanCPM_linear", "meanCPM_graph")):
        v = [float(r[col]) for r in sel]
        o = [float(r[other]) for r in sel]
        print(f"{label}\t{len(sel)}\t{name}\t{dist(v)}\t{statistics.median(o) if o else float('nan'):.2f}")
