"""Are the loci higher on the linear reference mostly genes of multi-copy families?
For the loci expressed by both methods in one comparison, class the reference gene by
its OrthoFinder orthogroup (one copy per genome / several copies in a genome / none),
then count 'higher_linear' per class and per number of genomes in the locus.
Usage: python3 multicopy_test.py loci_comparison.tsv REF_GENES_COLUMN gff3 Orthogroups.tsv GeneCount.tsv"""
import csv
import sys
from collections import Counter

cmp_file, ref, gff, og_file, count_file = sys.argv[1:6]

# mRNA id -> gene id of the reference
tx2gene = {}
with open(gff) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) == 9 and f[2] == "mRNA":
            a = dict(x.split("=", 1) for x in f[8].strip(";").split(";") if "=" in x)
            tx2gene[a["ID"]] = a["Parent"]

# gene -> orthogroup
gene_og = {}
with open(og_file) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        for pid in (r.get(ref) or "").split(", "):
            if pid:
                tx = pid.split("|", 1)[1]
                gene_og[tx2gene.get(tx, tx)] = r["Orthogroup"]

# orthogroup -> class from the number of genes per genome
og_class = {}
with open(count_file) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        counts = [int(v) for k, v in r.items() if k not in ("Orthogroup", "Total")]
        og_class[r["Orthogroup"]] = "several copies in a genome" if max(counts) > 1 else "one copy per genome"

tab, tab_n = Counter(), Counter()
with open(cmp_file) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["status"] != "both":
            continue
        genes = [g for g in r[f"{ref}_genes"].split(",") if g]
        if not genes:
            continue
        cls = {og_class.get(gene_og.get(g), "no orthogroup") for g in genes}
        c = "several copies in a genome" if "several copies in a genome" in cls else sorted(cls)[0]
        tab[(c, r["level"])] += 1
        tab_n[(c, r["n_genomes"], r["level"])] += 1


def line(label, d):
    n = sum(d.values())
    hl = d.get("higher_linear", 0)
    return f"{label:32s}{n:8d}{hl:8d}{100 * hl / n if n else 0:8.1f} %"


print(f"{'reference gene':32s}{'loci':>8s}{'lin>2x':>8s}{'share':>10s}")
for c in ("one copy per genome", "several copies in a genome", "no orthogroup"):
    print(line(c, {lv: v for (cc, lv), v in tab.items() if cc == c}))
print(f"\nby genomes in the locus\n{'class / genomes':32s}{'loci':>8s}{'lin>2x':>8s}{'share':>10s}")
for c in ("one copy per genome", "several copies in a genome"):
    for n in "123456":
        d = {lv: v for (cc, nn, lv), v in tab_n.items() if cc == c and nn == n}
        if d:
            print(line(f"{c[:20]} / {n}", d))
