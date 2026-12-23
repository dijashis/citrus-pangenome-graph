"""Reference covered by >= 1 other genome with minimap2 (primary alignments >= 1 kb)
compared with the regions aligned in the graph (HAL depth > 0), and their TE content.
Sampled every 10 bp. Arguments: the PAF files of the other genomes on the reference."""
import argparse
import gzip
import os
import re

from common import opener

p = argparse.ArgumentParser()
p.add_argument("--ref", required=True, help="FASTA of the reference")
p.add_argument("--wig", required=True)
p.add_argument("--te", required=True)
p.add_argument("--out", required=True)
p.add_argument("--min-len", type=int, default=1000)
p.add_argument("paf", nargs="+", help="GENOME.on_REF.paf.gz")
a = p.parse_args()
STEP = 10
norm = lambda c: re.split(r"[|#]", c)[-1]

L, name = {}, None
with opener(a.ref) as fh:
    for line in fh:
        if line.startswith(">"):
            name = norm(line[1:].split()[0])
            L[name] = 0
        else:
            L[name] += len(line.strip())
mask = lambda: {c: bytearray(n) for c, n in L.items()}

cov = {}
for path in a.paf:
    g = os.path.basename(path).split(".on_")[0]
    m = mask()
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if int(f[10]) < a.min_len or "tp:A:P" not in line:
                continue
            c, s, e = norm(f[5]), int(f[7]), int(f[8])
            if c in m:
                m[c][s:e] = b"\x01" * (e - s)
    cov[g] = m

hal, chrom = mask(), None
for line in open(a.wig):
    if line.startswith("fixedStep"):
        kv = dict(x.split("=", 1) for x in line.split()[1:])
        chrom, pos = norm(kv["chrom"]), int(kv["start"]) - 1
    elif line[:1].isdigit() and chrom in hal:
        if float(line) > 0:
            hal[chrom][pos:pos + STEP] = b"\x01" * max(0, min(STEP, len(hal[chrom]) - pos))
        pos += STEP

te = mask()
for line in open(a.te):
    f = line.split("\t")
    c = norm(f[0])
    if c in te:
        te[c][int(f[1]):int(f[2])] = b"\x01" * (int(f[2]) - int(f[1]))

n, per_g = 0, {g: 0 for g in cov}
tab = {(x, y): [0, 0] for x in (0, 1) for y in (0, 1)}  # (minimap2 any, graph) -> [points, TE points]
for c, length in L.items():
    for i in range(0, length, STEP):
        n += 1
        any_ = 0
        for g in cov:
            if cov[g][c][i]:
                per_g[g] += 1
                any_ = 1
        tab[(any_, hal[c][i])][0] += 1
        tab[(any_, hal[c][i])][1] += te[c][i]

pct = lambda x: f"{100 * x / n:.1f}"
mm = tab[(1, 0)][0] + tab[(1, 1)][0]
gr = tab[(0, 1)][0] + tab[(1, 1)][0]
lines = ["measure\tvalue"] + [f"covered by {g} (minimap2)\t{pct(v)} %" for g, v in per_g.items()]
lines += [f"covered by >= 1 genome, minimap2\t{pct(mm)} %", f"covered by >= 1 genome, graph (HAL)\t{pct(gr)} %",
          "", "minimap2\tgraph\tpct_of_genome\tpct_TE"]
for (x, y), (bp, t) in sorted(tab.items(), reverse=True):
    lines.append(f"{'covered' if x else 'uncovered'}\t{'aligned' if y else 'unaligned'}\t{pct(bp)}\t"
                 f"{100 * t / bp if bp else 0:.1f}")
open(a.out, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
