"""For each strict single-copy orthogroup: are all its genes in one locus of the table?

locus_orthogroup_check.py answers "is this orthogroup spread over several loci", which is
necessary but not sufficient: a gene absent from gene_to_locus.tsv is not seen at all, so an
orthogroup whose genes are partly outside the table still counts as "in a single locus".
This reads the orthogroup membership itself and reports, for each strict single-copy
orthogroup, how many of its genes are in the locus table and how many distinct loci they hold.

Genes are keyed by name, as locus_status.py and eval_simulation.py already do.
"""
import argparse
import collections
import csv

from common import genome_args, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--g2l", required=True, help="gene_to_locus.tsv")
p.add_argument("--orthogroups", required=True, help="Orthogroups.tsv")
p.add_argument("--single-copy", required=True, help="Orthogroups_SingleCopyOrthologues.txt")
p.add_argument("--out", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()

t2g = tx2gene(genome_args(a.gff))
tx_gene = {tx: gene for (g, tx), gene in t2g.items()}

gene_locus = {r["gene"]: r["locus"] for r in read_tsv(a.g2l)}
with open(a.single_copy, encoding="utf8") as fh:
    single = {line.strip() for line in fh if line.strip()}

members = collections.defaultdict(set)
with open(a.orthogroups, newline="", encoding="utf8") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        if r["Orthogroup"] not in single:
            continue
        for col in rd.fieldnames[1:]:
            for pid in (r.get(col) or "").split(", "):
                if pid:
                    tx = pid.split("|", 1)[-1]
                    members[r["Orthogroup"]].add(tx_gene.get(tx, tx))

CLASSES = ("all genes, one locus", "all genes, several loci", "genes missing from the locus table")
rows, tally = [], collections.Counter()
for og in sorted(single):
    genes = members.get(og, set())
    inloc = {x: gene_locus[x] for x in genes if x in gene_locus}
    loci = set(inloc.values())
    if not genes or len(inloc) != len(genes):
        cls = CLASSES[2]
    elif len(loci) == 1:
        cls = CLASSES[0]
    else:
        cls = CLASSES[1]
    tally[cls] += 1
    rows.append([og, len(genes), len(inloc), len(loci), cls])

tot = sum(tally.values()) or 1
for c in CLASSES:
    print(f"{c:38s}: {tally[c]} ({100 * tally[c] / tot:.1f} %)")
print(f"{'strict single-copy orthogroups':38s}: {sum(tally.values())}")
print(f"{'genes per orthogroup (min/max)':38s}: "
      f"{min((len(m) for m in members.values()), default=0)}/"
      f"{max((len(m) for m in members.values()), default=0)}")

# Does class 3 measure biology, or a key mismatch? tx_gene.get(tx, tx) falls back to the raw
# identifier, which is not in gene_locus, so a naming mismatch would be reported as
# "genes missing from the locus table". locus_status.py pairs identifiers the same way, so a low
# rate here would also invalidate its published shares.
all_genes = set().union(*members.values()) if members else set()
found = sum(1 for g in all_genes if g in gene_locus)
rate = 100 * found / (len(all_genes) or 1)
print(f"{'genes of these orthogroups in the table':38s}: {found}/{len(all_genes)} ({rate:.1f} %)")
if rate < 99:
    print("  WARNING: below 99 %. Check the identifier parsing before reading class 3 as biology.")

with open(a.out, "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["orthogroup", "n_genes", "n_genes_in_locus_table", "n_loci", "class"])
    w.writerows(rows)
print("written:", a.out)
