"""Core / dispensable / private nodes of the graph (in nodes and in bases) and the
pangenome growth curve, from the W lines of a GFA. A node belongs to a genome when one
of its walks goes through it. Core, dispensable and private count the genomes that share a node,
one haplotype per genome."""
import argparse
import gzip
import os
import re

import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--gfa", required=True)
p.add_argument("--genomes", nargs="+", required=True, help="in the order of the growth curve")
p.add_argument("--out", required=True)
p.add_argument("--suffix", default="", help="added to the output names, e.g. _clip")
a = p.parse_args()
if len(a.genomes) > 32:
    raise SystemExit("at most 32 genomes (32-bit masks)")
bit = {g: 1 << i for i, g in enumerate(a.genomes)}

# pass 1: node lengths
lengths = {}
with gzip.open(a.gfa, "rt") as fh:
    for line in fh:
        if line[0] == "S":
            f = line.split("\t", 3)
            lengths[int(f[1])] = len(f[2].rstrip("\n"))
ids = np.fromiter(lengths.keys(), dtype=np.int64)
size = int(ids.max()) + 1
length = np.zeros(size, dtype=np.int64)
length[ids] = np.fromiter(lengths.values(), dtype=np.int64)
exists = np.zeros(size, dtype=bool)
exists[ids] = True
del lengths, ids

# pass 2: genomes through each node
mask = np.zeros(size, dtype=np.uint32)
step = re.compile(r"[<>](\d+)")
with gzip.open(a.gfa, "rt") as fh:
    for line in fh:
        if line[0] != "W":
            continue
        f = line.rstrip("\n").split("\t")
        if f[1] not in bit:
            continue
        nodes = np.array(step.findall(f[6]), dtype=np.int64)
        mask[nodes] |= bit[f[1]]

ng = len(a.genomes)
count = np.zeros(size, dtype=np.int32)
for g in a.genomes:
    count += ((mask & bit[g]) > 0).astype(np.int32)
count[~exists] = -1
in_graph = count >= 1
classes = {"core": count == ng, "dispensable": (count > 1) & (count < ng), "private": count == 1}
n_tot, bp_tot = int(in_graph.sum()), int(length[in_graph].sum())

with open(os.path.join(a.out, f"node_sharing{a.suffix}.tsv"), "w") as fh:
    fh.write("class\tnodes\tnodes_percent\tbp\tbp_percent\n")
    for name, sel in classes.items():
        n, bp = int(sel.sum()), int(length[sel].sum())
        fh.write(f"{name}\t{n}\t{100 * n / n_tot:.2f}\t{bp}\t{100 * bp / bp_tot:.2f}\n")
    fh.write(f"total\t{n_tot}\t100\t{bp_tot}\t100\n")
    for g in a.genomes:  # private sequence of each genome
        sel = classes["private"] & ((mask & bit[g]) > 0)
        fh.write(f"private_{g}\t{int(sel.sum())}\t\t{int(length[sel].sum())}\t\n")
    for k in range(1, ng + 1):
        sel = count == k
        fh.write(f"in_{k}_genomes\t{int(sel.sum())}\t\t{int(length[sel].sum())}\t\n")

# growth curve: genomes added in the given order
with open(os.path.join(a.out, f"growth_curve{a.suffix}.tsv"), "w") as fh:
    fh.write("n_genomes\tadded\tpangenome_bp\tcore_bp\n")
    acc = np.uint32(0)
    for i, g in enumerate(a.genomes, 1):
        acc |= np.uint32(bit[g])
        anyg = (mask & acc) > 0
        allg = (mask & acc) == acc
        fh.write(f"{i}\t{g}\t{int(length[anyg].sum())}\t{int(length[allg & exists].sum())}\n")
print(open(os.path.join(a.out, f"node_sharing{a.suffix}.tsv")).read())
print(open(os.path.join(a.out, f"growth_curve{a.suffix}.tsv")).read())
