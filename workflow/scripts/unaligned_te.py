"""TE and gene content of the regions of the reference with no other genome aligned
(HAL depth 0) and of the aligned regions, sampled every 10 bp.
Outputs in --out: unaligned_vs_aligned.tsv, TE_classes_by_region.tsv"""
import argparse
import os
import re
from collections import defaultdict

from common import opener

p = argparse.ArgumentParser()
p.add_argument("--wig", required=True)
p.add_argument("--te", required=True, help="BED: chrom start end name class")
p.add_argument("--gff", required=True)
p.add_argument("--out", required=True)
p.add_argument("--step", type=int, default=10)
a = p.parse_args()
norm = lambda c: re.split(r"[|#]", c)[-1]  # "id=CITMAJ|chr1" or "CITMAJ#0#chr1" -> "chr1"

depth, chrom = {}, None  # 0 = unaligned, 1 = aligned, 2 = no data
for line in open(a.wig):
    if line.startswith("fixedStep"):
        kv = dict(x.split("=", 1) for x in line.split()[1:])
        chrom, pos, st = norm(kv["chrom"]), int(kv["start"]) - 1, int(kv.get("step", a.step))
        depth.setdefault(chrom, bytearray())
    elif line[:1].isdigit() and chrom:
        arr = depth[chrom]
        if len(arr) < pos + st:
            arr.extend(b"\x02" * (pos + st - len(arr)))
        arr[pos:pos + st] = (b"\x00" if float(line) == 0 else b"\x01") * st
        pos += st


def mark(intervals):
    m = {c: bytearray(len(x)) for c, x in depth.items()}
    for c, s, e in intervals:
        c = norm(c)
        if c in m:
            e = min(e, len(m[c]))
            m[c][s:e] = b"\x01" * max(0, e - s)
    return m


te_iv, te_class = [], []
for line in open(a.te):
    f = line.rstrip("\n").split("\t")
    te_iv.append((f[0], int(f[1]), int(f[2])))
    te_class.append(f[4] if len(f) > 4 else "NA")
gene_iv = []
with opener(a.gff) as fh:
    for line in fh:
        f = line.split("\t")
        if len(f) > 4 and f[2] == "gene":
            gene_iv.append((f[0], int(f[3]) - 1, int(f[4])))
TE, GENE = mark(te_iv), mark(gene_iv)
print("TE chromosomes matched:", len({norm(c) for c, _, _ in te_iv} & set(depth)), "of",
      len({norm(c) for c, _, _ in te_iv}))

tot = defaultdict(int)
for c, arr in depth.items():
    for state, name in ((0, "unaligned"), (1, "aligned")):
        sel = [i for i in range(0, len(arr), a.step) if arr[i] == state]
        tot[name] += len(sel) * a.step
        tot[name + "_TE"] += sum(TE[c][i] for i in sel) * a.step
        tot[name + "_gene"] += sum(GENE[c][i] for i in sel) * a.step

cls = defaultdict(lambda: defaultdict(int))  # TE classes, region taken at the TE start
for (c, s, e), k in zip(te_iv, te_class):
    c = norm(c)
    if c in depth and s < len(depth[c]) and depth[c][s] < 2:
        cls["unaligned" if depth[c][s] == 0 else "aligned"][k.split("/")[0]] += e - s

genome = tot["unaligned"] + tot["aligned"]
pc = lambda x, d: f"{100 * x / d:.1f}" if d else "NA"
with open(os.path.join(a.out, "unaligned_vs_aligned.tsv"), "w") as fh:
    fh.write("region\tMb\tpct_of_genome\tpct_TE\tpct_gene\n")
    for r in ("unaligned", "aligned"):
        fh.write(f"{r}\t{tot[r] / 1e6:.1f}\t{pc(tot[r], genome)}\t{pc(tot[r + '_TE'], tot[r])}\t{pc(tot[r + '_gene'], tot[r])}\n")
    fh.write(f"whole_genome\t{genome / 1e6:.1f}\t100\t{pc(tot['unaligned_TE'] + tot['aligned_TE'], genome)}\t"
             f"{pc(tot['unaligned_gene'] + tot['aligned_gene'], genome)}\n")
with open(os.path.join(a.out, "TE_classes_by_region.tsv"), "w") as fh:
    fh.write("region\tTE_class\tMb\tpct_of_region_TE\n")
    for r in ("unaligned", "aligned"):
        s = sum(cls[r].values()) or 1
        for k, v in sorted(cls[r].items(), key=lambda x: -x[1])[:10]:
            fh.write(f"{r}\t{k}\t{v / 1e6:.1f}\t{100 * v / s:.1f}\n")
print(open(os.path.join(a.out, "unaligned_vs_aligned.tsv")).read())
