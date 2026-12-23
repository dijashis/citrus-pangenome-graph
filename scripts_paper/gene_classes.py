"""Core, dispensable and specific genes of each genome, from the OrthoFinder orthogroups.
core = orthogroup present in all genomes; dispensable = in 2 to n-1 genomes;
specific = orthogroup of one genome only, or gene left unassigned by OrthoFinder.
Usage: python3 gene_classes.py Orthogroups.tsv Orthogroups_UnassignedGenes.tsv OUTDIR GENOME=gff3 ...
Outputs: OUTDIR/gene_classes.tsv (one row per gene) and OUTDIR/gene_classes_summary.tsv."""
import csv
import os
import sys
from collections import Counter

og_file, unassigned, out = sys.argv[1:4]
gffs = dict(a.split("=", 1) for a in sys.argv[4:])
genomes = list(gffs)

tx2gene = {}
for g, path in gffs.items():
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "mRNA":
                a = dict(x.split("=", 1) for x in f[8].strip(";").split(";") if "=" in x)
                tx2gene[(g, a["ID"])] = a["Parent"]

rows, n_genes = [], Counter()
for path in (og_file, unassigned):
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            members = []
            for col in genomes:
                for pid in (r.get(col) or "").split(", "):
                    if pid:
                        g, tx = pid.split("|", 1)
                        members.append((g, tx2gene.get((g, tx), tx)))
            present = {g for g, _ in members}
            n = len(present)
            cls = "core" if n == len(genomes) else "specific" if n == 1 else "dispensable"
            for g, gene in members:
                rows.append((g, gene, r["Orthogroup"], n, cls))

os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "gene_classes.tsv"), "w") as fh:
    fh.write("genome\tgene\torthogroup\tn_genomes\tclass\n")
    for row in rows:
        fh.write("\t".join(map(str, row)) + "\n")

count = Counter((g, c) for g, _, _, _, c in rows)
with open(os.path.join(out, "gene_classes_summary.tsv"), "w") as fh:
    fh.write("genome\tgenes\tcore\tdispensable\tspecific\tcore_%\tdispensable_%\tspecific_%\n")
    for g in genomes + ["all"]:
        c = {k: sum(v for (gg, kk), v in count.items() if kk == k and (g == "all" or gg == g))
             for k in ("core", "dispensable", "specific")}
        t = sum(c.values())
        fh.write(f"{g}\t{t}\t{c['core']}\t{c['dispensable']}\t{c['specific']}\t"
                 + "\t".join(f"{100 * c[k] / t:.1f}" for k in ("core", "dispensable", "specific")) + "\n")
print(open(os.path.join(out, "gene_classes_summary.tsv")).read())
