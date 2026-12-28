"""Do the transcripts that salmon index merges belong to the same cross-genome locus?

`salmon index` drops identical transcripts unless --keepDuplicates is given, and writes the pairs it
merged to duplicate_clusters.tsv. The dropped transcript then gets no estimate, while vg rna gives
every transcript a path and rpvg quantifies them all. Whether that matters for the locus matrices
depends on where the two transcripts sit: identical sequences share all of their graph bases, well
above the 30 % threshold of the locus table, so they are expected in the same locus, in which case
the locus counts are unaffected and only the share per genome is.

Usage:
  python3 duplicate_loci.py --duplicates <index>/duplicate_clusters.tsv \
      --info results_wf/pantranscriptome/citrus6.tsv --g2l results_wf/loci/gene_to_locus.tsv \
      CITMAJ=inputs/gff/CITMAJ.gff3 ... [--out pairs.tsv]
"""
import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import gene_to_locus, genome_args, pantranscriptome_info, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--duplicates", required=True)
p.add_argument("--info", required=True)
p.add_argument("--g2l", required=True)
p.add_argument("--out")
p.add_argument("gffs", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()

info = pantranscriptome_info(a.info)
t2g = tx2gene(genome_args(a.gffs))
g2l = gene_to_locus(a.g2l)


def resolve(entry):
    """'CITAS__CITAS_003t004150.1' -> (genome, gene, locus), any part None when not found."""
    name = entry.split("__", 1)[-1]
    hit = info.get(name)
    if hit is None:
        return None, None, None
    genome, tx = hit
    gene = t2g.get((genome, tx))
    if gene is None:
        return genome, None, None
    return genome, gene, g2l.get((genome, gene))


counts = Counter()
rows = []
for r in read_tsv(a.duplicates):
    kept, dropped = r["RetainedRef"], r["DuplicateRef"]
    g1, n1, l1 = resolve(kept)
    g2, n2, l2 = resolve(dropped)
    if l1 is None or l2 is None:
        counts["unresolved"] += 1
        state = "unresolved"
    elif l1 == l2:
        counts["same locus"] += 1
        state = "same_locus"
    else:
        counts["different loci"] += 1
        state = "different_loci"
    counts["same genome" if g1 == g2 else "two genomes"] += 1
    rows.append((kept, dropped, g1 or "", g2 or "", n1 or "", n2 or "", l1 or "", l2 or "", state))

total = sum(counts[k] for k in ("same locus", "different loci", "unresolved"))
print(f"duplicate clusters: {total}")
for k in ("same locus", "different loci", "unresolved"):
    print(f"  {k}: {counts[k]} ({100 * counts[k] / total:.1f} %)" if total else f"  {k}: 0")
print(f"  of which between two genomes: {counts['two genomes']}, within one genome: {counts['same genome']}")
if counts["different loci"]:
    print("\nthe dropped transcript is counted in another locus for these, so the locus counts of the")
    print("six-transcriptome Salmon column lose those reads; --keepDuplicates avoids this and is used in the workflow")
else:
    print("\nevery resolved pair sits in one locus, so the locus counts are unaffected and only the")
    print("share per genome is")

if a.out:
    with open(a.out, "w") as fh:
        fh.write("retained\tdropped\tgenome_retained\tgenome_dropped\tgene_retained\tgene_dropped"
                 "\tlocus_retained\tlocus_dropped\tstate\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    print(f"\nwritten: {a.out}")
