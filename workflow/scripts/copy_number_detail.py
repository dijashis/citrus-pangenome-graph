"""Why does a genome have more copies than the others? Split genes or duplicated sequence.

For every genome G and every orthogroup where G has more copies than every other genome
("inflated" orthogroups), compare the protein length of each copy of G with the median length
of the proteins of the other genomes in the same orthogroup:
  fragment      length < 0.6 x the median of the others
  full length   0.8-1.2 x
Split-gene candidates: two adjacent copies of G (consecutive genes on the same chromosome) that are
both fragments and whose summed length is 0.8-1.2 x the median of the others.
Dispersed copies: on another chromosome than the first copy, or more than --window genes away.
Each genome is its own baseline: the same measures are given for all six.
"""
import argparse
import csv
import glob
import os
import statistics
from collections import defaultdict

from common import attributes, genome_args, opener

p = argparse.ArgumentParser()
p.add_argument("--orthogroups", required=True)
p.add_argument("--proteomes", required=True, help="folder of the OrthoFinder input FASTA (GENOME|transcript)")
p.add_argument("--window", type=int, default=5)
p.add_argument("--out", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()
gffs = genome_args(a.gff)
genomes = list(gffs)

order, t2g = {}, {}
for g, path in gffs.items():
    pos = defaultdict(list)
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "mRNA":
                at = attributes(f[8])
                gene = at["Parent"].split(",")[0]
                t2g[at["ID"]] = gene
                pos[f[0]].append((int(f[3]), gene))
    for chrom, lst in pos.items():
        for i, (_, gene) in enumerate(sorted(lst)):
            order[gene] = (chrom, i)

length = {}
for path in glob.glob(os.path.join(a.proteomes, "*.fa*")):
    name, n = None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    length[name] = n
                pid = line[1:].split()[0]
                tx = pid.split("|", 1)[-1]
                name, n = t2g.get(tx, tx), 0
            else:
                n += len(line.strip().rstrip("*"))
        if name:
            length[name] = n

og_genes = defaultdict(lambda: defaultdict(list))
with open(a.orthogroups) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        for col in rd.fieldnames[1:]:
            for pid in (r.get(col) or "").split(", "):
                if pid:
                    g, tx = pid.split("|", 1) if "|" in pid else (col, pid)
                    og_genes[r["Orthogroup"]][g].append(t2g.get(tx, tx))

lines = ["genome\tinflated_orthogroups\tcopies\tfragments(<0.6)\tfull_length(0.8-1.2)\t"
         "split_gene_candidates(pairs)\tdispersed_copies\tother_chromosome"]
for g in genomes:
    n_og = copies = frag = full = split = disp = other_chr = 0
    for og, per in og_genes.items():
        mine = per.get(g, [])
        others = [x for h in genomes if h != g for x in per.get(h, [])]
        if len(mine) < 2 or len(mine) <= max((len(per.get(h, [])) for h in genomes if h != g), default=0):
            continue
        ref = [length[x] for x in others if x in length]
        if not ref:
            continue
        med = statistics.median(ref)
        n_og += 1
        copies += len(mine)
        ratio = {x: length.get(x, 0) / med for x in mine}
        frag += sum(v < 0.6 for v in ratio.values())
        full += sum(0.8 <= v <= 1.2 for v in ratio.values())
        placed = sorted((order[x], x) for x in mine if x in order)
        for (p1, x1), (p2, x2) in zip(placed, placed[1:]):
            if p1[0] == p2[0] and p2[1] - p1[1] == 1 and ratio[x1] < 0.6 and ratio[x2] < 0.6 \
                    and 0.8 <= ratio[x1] + ratio[x2] <= 1.2:
                split += 1
        if placed:
            c0, i0 = placed[0][0]
            for (c, i), _ in placed[1:]:
                if c != c0 or abs(i - i0) > a.window:
                    disp += 1
                    other_chr += c != c0
    lines.append(f"{g}\t{n_og}\t{copies}\t{frag} ({100 * frag / max(copies, 1):.1f} %)\t"
                 f"{full} ({100 * full / max(copies, 1):.1f} %)\t{split}\t{disp}\t{other_chr}")

with open(a.out, "w") as fh:
    fh.write("\n".join(lines) + "\n")
print("\n".join(lines))
