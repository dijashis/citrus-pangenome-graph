"""Salmon quant.sf (transcripts GENOME__transcript) -> gene x run matrix (GENOME__gene, as
linear_matrix.py) and locus x run matrix (as graph_matrix.py), estimated read counts."""
import argparse
import os
from collections import defaultdict

from common import gene_to_locus, genome_args, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--quant", nargs="+", required=True, help="RUN/quant.sf")
p.add_argument("--g2l", required=True)
p.add_argument("--genes", required=True, help="output gene matrix")
p.add_argument("--loci", required=True, help="output locus matrix")
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()
t2g = tx2gene(genome_args(a.gff))
g2l = gene_to_locus(a.g2l)

runs, G, L = [], defaultdict(dict), defaultdict(dict)
for path in a.quant:
    run = os.path.basename(os.path.dirname(path))
    runs.append(run)
    for r in read_tsv(path):
        genome, tx = r["Name"].split("__", 1)
        gene = t2g.get((genome, tx), tx)
        n = float(r["NumReads"])
        key = f"{genome}__{gene}"
        G[key][run] = G[key].get(run, 0) + n
        locus = g2l.get((genome, gene), f"unlinked:{genome}:{gene}")
        L[locus][run] = L[locus].get(run, 0) + n

with open(a.genes, "w") as fh:
    fh.write("Gene\t" + "\t".join(runs) + "\n")
    for g in sorted(G):
        fh.write(g + "\t" + "\t".join(f"{G[g].get(r, 0):.2f}" for r in runs) + "\n")
with open(a.loci, "w") as fh:
    fh.write("locus\t" + "\t".join(runs) + "\n")
    for l in sorted(L):
        fh.write(l + "\t" + "\t".join(f"{L[l].get(r, 0):.2f}" for r in runs) + "\n")
print(f"{len(G)} genes, {len(L)} loci, {len(runs)} runs")
