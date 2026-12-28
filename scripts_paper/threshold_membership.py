"""Locus membership across shared-sequence thresholds.

Loci are renumbered at each reconstruction, so locus ids cannot be compared
between tables. What is invariant is, for each gene, the set of genes sharing
its locus. This compares those sets against the 30 % table and reports, per
threshold, the share of genes whose companions are identical, merged (the
locus grew), split (it shrank) or rearranged (neither).
"""
import argparse, collections, csv

p = argparse.ArgumentParser()
p.add_argument("--ref", default="results_wf/loci/gene_to_locus.tsv")
p.add_argument("--others", nargs="+", default=[
    "results_wf/extra/threshold/0.20/loci/gene_to_locus.tsv",
    "results_wf/extra/threshold/0.50/loci/gene_to_locus.tsv"])
a = p.parse_args()

def load(path):
    g2l = {}
    with open(path) as fh:
        for x in csv.DictReader(fh, delimiter="\t"):
            g2l[(x["genome"], x["gene"])] = x["locus"]
    mem = collections.defaultdict(set)
    for k, l in g2l.items():
        mem[l].add(k)
    return g2l, mem

gr, mr = load(a.ref)
print(f"{a.ref}: {len(gr)} genes, {len(mr)} loci")
for path in a.others:
    gt, mt = load(path)
    common = set(gr) & set(gt)
    c = collections.Counter()
    for k in common:
        x, y = mr[gr[k]], mt[gt[k]]
        c["identical" if x == y else "merged" if x < y
          else "split" if y < x else "rearranged"] += 1
    print(f"\n{path}: {len(gt)} genes, {len(mt)} loci; "
          f"{len(set(gr) ^ set(gt))} genes in one table only")
    for k in ("identical", "merged", "split", "rearranged"):
        print(f"  {k:<11} {c[k]:>7}  {100 * c[k] / len(common):6.2f} %")
