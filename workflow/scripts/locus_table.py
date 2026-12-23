"""Locus table: genes of different genomes sharing >= min_shared of the graph bases
of the shorter gene are linked (union-find). With --orthogroups, loci are then joined
through one-to-one OrthoFinder orthogroups (at most one gene per genome), when the two
loci have no genome in common: copies of a gene that the graph did not align (unaligned
regions) end in the same locus, while paralogs stay apart.
Outputs: *_graph.tsv = graph links only; gene_to_locus.tsv etc. = final loci.
Usage: see the locus_table rule."""
import argparse
import gzip
import os
import re
from collections import Counter, defaultdict

from common import genome_args, pantranscriptome_info, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--gaf", required=True)
p.add_argument("--nodes", required=True)
p.add_argument("--info", required=True)
p.add_argument("--min-shared", type=float, default=0.30)
p.add_argument("--orthogroups", help="OrthoFinder Orthogroups.tsv (protein ids GENOME|transcript)")
p.add_argument("--out", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()

gffs = genome_args(a.gff)
genomes = list(gffs)
t2g = tx2gene(gffs)
name2tx = pantranscriptome_info(a.info)

nlen = {}
with gzip.open(a.nodes, "rt") as fh:
    for line in fh:
        n, length = line.split("\t")
        nlen[int(n)] = int(length)

# gene -> oriented nodes of its transcripts
step = re.compile(r"([<>])(\d+)")
gene_nodes = defaultdict(set)
missing = 0
with gzip.open(a.gaf, "rt") as fh:
    for line in fh:
        f = line.split("\t")
        hit = name2tx.get(f[0]) or name2tx.get(f[0].split("#")[0])
        if hit is None:
            missing += 1
            continue
        genome, tx = hit
        key = (genome, t2g.get((genome, tx), tx))
        for o, n in step.findall(f[5]):
            gene_nodes[key].add(int(n) if o == ">" else -int(n))
print(f"genes with a path: {len(gene_nodes)}; GAF names not found: {missing}")
gene_bp = {k: sum(nlen[abs(n)] for n in v) for k, v in gene_nodes.items()}

# shared bases between genes of different genomes
node_genes = defaultdict(list)
for k, v in gene_nodes.items():
    for n in v:
        node_genes[n].append(k)
shared = defaultdict(int)
for n, ks in node_genes.items():
    for i in range(len(ks)):
        for j in range(i + 1, len(ks)):
            x, y = ks[i], ks[j]
            if x[0] != y[0]:
                shared[(x, y) if x < y else (y, x)] += nlen[abs(n)]
del node_genes

parent = {k: k for k in gene_nodes}


def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


links = 0
for (x, y), s in shared.items():
    if s >= a.min_shared * min(gene_bp[x], gene_bp[y]):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry
        links += 1
print(f"gene pairs linked: {links}")

ref = genomes[0]  # locus ids ordered by the genes of the first genome (graph reference)


def order(members):
    r = sorted(g for gen, g in members if gen == ref)
    return (0, r[0]) if r else (1, sorted(g for _, g in members)[0])


def write_loci(suffix, extra):
    """Write the current loci (gene_to_locus, locus_table, locus_info, locus_summary + suffix)."""
    groups = defaultdict(list)
    for k in gene_nodes:
        groups[find(k)].append(k)
    summary = Counter()
    name = lambda base: os.path.join(a.out, f"{base}{suffix}.tsv")
    with open(name("gene_to_locus"), "w") as fg, open(name("locus_table"), "w") as ft, \
            open(name("locus_info"), "w") as fi:
        fg.write("genome\tgene\tlocus\n")
        ft.write("locus\tn_genomes\tone_copy_per_genome\t" + "\t".join(genomes) + "\n")
        fi.write("locus\tn_genomes\tgenomes\t" + "\t".join(f"{g}_genes" for g in genomes) + "\n")
        for i, members in enumerate(sorted(groups.values(), key=order), 1):
            lid = f"L{i:06d}"
            per = defaultdict(list)
            for gen, g in members:
                per[gen].append(g)
                fg.write(f"{gen}\t{g}\t{lid}\n")
            one = all(len(v) == 1 for v in per.values())
            cells = [",".join(sorted(per.get(g, []))) for g in genomes]
            ft.write(f"{lid}\t{len(per)}\t{int(one)}\t" + "\t".join(c or "-" for c in cells) + "\n")
            fi.write(f"{lid}\t{len(per)}\t{','.join(g for g in genomes if g in per)}\t" + "\t".join(cells) + "\n")
            summary["loci"] += 1
            summary["one_copy_per_genome"] += one
            summary[f"loci_in_{len(per)}_genomes"] += 1
            for g in per:
                summary[f"genes_{g}"] += len(per[g])
    with open(name("locus_summary"), "w") as fh:
        fh.write(f"min_shared\t{a.min_shared}\ngene_pairs_linked\t{links}\n")
        for k, v in extra.items():
            fh.write(f"{k}\t{v}\n")
        keys = ["loci", "one_copy_per_genome"] + [f"loci_in_{i}_genomes" for i in range(1, len(genomes) + 1)]
        keys += [f"genes_{g}" for g in genomes]
        for k in keys:
            fh.write(f"{k}\t{summary[k]}\n")
    print(open(name("locus_summary")).read())


if not a.orthogroups:
    write_loci("", {})
    raise SystemExit

write_loci("_graph", {})

# join loci through one-to-one orthogroups, only between loci without a common genome
root_genomes = defaultdict(set)
for k in gene_nodes:
    root_genomes[find(k)].add(k[0])
og_used = joined = refused = 0
for r in read_tsv(a.orthogroups):
    members = []
    for col, cell in r.items():
        if col == "Orthogroup" or not cell:
            continue
        for pid in cell.split(", "):
            genome, tx = pid.strip().split("|", 1)
            key = (genome, t2g.get((genome, tx), tx))
            if key in gene_nodes:
                members.append(key)
    gens = [g for g, _ in members]
    if len(set(gens)) < 2 or len(gens) != len(set(gens)):
        continue  # one genome only, or paralogs in a genome: not one-to-one
    og_used += 1
    for x in members[1:]:
        rx, ry = find(members[0]), find(x)
        if rx == ry:
            continue
        if root_genomes[rx] & root_genomes[ry]:
            refused += 1
            continue
        parent[rx] = ry
        root_genomes[ry] |= root_genomes.pop(rx)
        joined += 1
print(f"one-to-one orthogroups: {og_used}; loci joined: {joined}; refused (common genome): {refused}")
write_loci("", {"one_to_one_orthogroups": og_used, "loci_joined_by_orthogroup": joined,
                "joins_refused_common_genome": refused})
