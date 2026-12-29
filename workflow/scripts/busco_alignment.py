"""Are conserved genes aligned in the graph? For each CITMAJ transcript: fraction of its span with
at least one other genome aligned (HAL depth wiggle). Compares BUSCO complete single-copy genes
(conserved, present in all plants) with all genes. If the alignment had largely failed, conserved
genes would be unaligned as often as the rest of the genome.
Usage: python3 busco_alignment.py depth.wig STEP genes.gff3[.gz] busco_full_table.tsv"""
import gzip
import re
import sys

wig, step, gff, busco = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
norm = lambda c: re.split(r"[|#]", c)[-1]
depth, chrom = {}, None
for line in open(wig):
    if line.startswith("fixedStep"):
        kv = dict(x.split("=", 1) for x in line.split()[1:])
        chrom = norm(kv["chrom"])
        depth.setdefault(chrom, {})
        pos = int(kv["start"]) - 1
    elif line[:1].isdigit() and chrom:
        depth[chrom][pos // step] = float(line) > 0
        pos += step

tx = {}
op = gzip.open if gff.endswith(".gz") else open
with op(gff, "rt") as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if len(f) == 9 and f[2] in ("mRNA", "transcript"):
            i = re.search(r"ID=([^;]+)", f[8])
            if i:
                tx[i.group(1)] = (norm(f[0]), int(f[3]) - 1, int(f[4]))


def frac(c, s, e):
    d = depth.get(c, {})
    b = range(s // step, (e - 1) // step + 1)
    return sum(d.get(k, False) for k in b) / max(len(b), 1)


sc = set()
for l in open(busco):
    if l.startswith("#"):
        continue
    f = l.rstrip("\n").split("\t")
    if len(f) > 2 and f[1] == "Complete":
        sc.add(f[2].split("|", 1)[-1])


def report(name, ids):
    fr = [frac(*tx[i]) for i in ids if i in tx]
    if not fr:
        print(f"{name}: no transcript found (check IDs)")
        return
    al = sum(x >= 0.5 for x in fr)
    print(f"{name}: {len(fr)} transcripts, {100 * al / len(fr):.1f} % with >= 50 % of their span aligned to another genome, "
          f"mean aligned fraction {100 * sum(fr) / len(fr):.1f} %")


report("BUSCO complete single-copy", sc)
report("all transcripts", tx)
