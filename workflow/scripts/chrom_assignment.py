"""For every non-reference walk of the FULL graph: which reference chromosome subgraph it lies in
(by shared nodes with the reference walks). Detects contigs placed on the wrong chromosome.
Usage: python3 chrom_assignment.py full.gfa.gz REFSAMPLE out.tsv"""
import gzip
import re
import sys
from collections import Counter

import numpy as np

gfa, ref, out = sys.argv[1:4]
step = re.compile(r"[<>](\d+)")

# pass 1: max node id
maxid = 0
with gzip.open(gfa, "rt") as fh:
    for line in fh:
        if line[0] == "S":
            maxid = max(maxid, int(line.split("\t", 2)[1]))
lab = np.zeros(maxid + 1, dtype=np.int16)  # 0 = node not on the reference
names = ["none"]

# pass 2: reference walks -> chromosome label of their nodes; other walks kept for pass 3
others = []
with gzip.open(gfa, "rt") as fh:
    for line in fh:
        if line[0] != "W":
            continue
        f = line.rstrip("\n").split("\t")
        if f[1] == ref:
            names.append(f[3])
            lab[np.array(step.findall(f[6]), dtype=np.int64)] = len(names) - 1

with gzip.open(gfa, "rt") as fh, open(out, "w") as o:
    o.write("sample\tcontig\tstart\tend\tlength\tnodes\tshared_with_ref\tbest_ref_chrom\tpct_shared_on_best\tsecond_ref_chrom\tpct_second\n")
    for line in fh:
        if line[0] != "W":
            continue
        f = line.rstrip("\n").split("\t")
        if f[1] == ref:
            continue
        nodes = np.array(step.findall(f[6]), dtype=np.int64)
        c = Counter(lab[nodes].tolist())
        shared = sum(v for k, v in c.items() if k)
        top = [(k, v) for k, v in c.most_common() if k][:2] + [(0, 0), (0, 0)]
        o.write(f"{f[1]}\t{f[3]}\t{f[4]}\t{f[5]}\t{int(f[5]) - int(f[4])}\t{len(nodes)}\t{shared}\t"
                f"{names[top[0][0]]}\t{100 * top[0][1] / max(shared, 1):.1f}\t"
                f"{names[top[1][0]]}\t{100 * top[1][1] / max(shared, 1):.1f}\n")
print(open(out).read())
