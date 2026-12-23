"""Is the multi-copy deficit of the graph an artefact of the CITMAJ annotation?

1. Per genome: genes in multi-copy orthogroups, and tandem copies (another gene of the same
   orthogroup within --window genes on the same chromosome).
2. CITMAJ: BUSCO duplicated genes, and orthogroups where CITMAJ has more copies than any other genome.
3. For each comparison (loci_comparison.tsv of compare.py), loci expressed by both methods split by
   the copies of their reference genes, with the share > 2-fold higher on the linear reference:
     one copy per genome | several copies elsewhere, one in the reference |
     several in the reference, tandem | several in the reference, dispersed
   If the deficit comes from CITMAJ over-annotation, it should be confined to the last two classes.
Output: tables on stdout and --out.
"""
import argparse
import csv
import glob
import os
from collections import defaultdict

from common import genome_args, opener, attributes, read_tsv

p = argparse.ArgumentParser()
p.add_argument("--orthogroups", required=True)
p.add_argument("--counts", required=True, help="Orthogroups.GeneCount.tsv")
p.add_argument("--busco-dir", required=True, help="results_wf/orthology/busco")
p.add_argument("--compare", nargs="+", required=True, help="LABEL=loci_comparison.tsv")
p.add_argument("--window", type=int, default=5)
p.add_argument("--out", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3 (first = graph reference)")
a = p.parse_args()
gffs = genome_args(a.gff)
genomes = list(gffs)
REF = genomes[0]

# genes in chromosome order, transcript -> gene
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
            order[gene] = (g, chrom, i)

gene_og, og_genes = {}, defaultdict(lambda: defaultdict(list))
with open(a.orthogroups) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        for col in rd.fieldnames[1:]:
            for pid in (r.get(col) or "").split(", "):
                if pid:
                    g, tx = pid.split("|", 1) if "|" in pid else (col, pid)
                    gene = t2g.get(tx, tx)
                    gene_og[gene] = r["Orthogroup"]
                    og_genes[r["Orthogroup"]][g].append(gene)
og_n = {}
with open(a.counts) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        og_n[r["Orthogroup"]] = {k.split(".")[0]: int(v) for k, v in r.items() if k not in ("Orthogroup", "Total")}


def n_of(og, g):
    d = og_n.get(og, {})
    return next((v for k, v in d.items() if k.startswith(g)), 0)


def tandem(gene):
    og = gene_og.get(gene)
    if og is None or gene not in order:
        return False
    g, chrom, i = order[gene]
    return any(o != gene and order.get(o, (None,))[:2] == (g, chrom) and abs(order[o][2] - i) <= a.window
               for o in og_genes[og][g])


lines = []
lines.append("genome\tgenes\tin_multicopy_orthogroups(this genome >1)\ttandem_copies")
for g in genomes:
    genes = [x for x, v in order.items() if v[0] == g]
    multi = [x for x in genes if gene_og.get(x) and n_of(gene_og[x], g) > 1]
    lines.append(f"{g}\t{len(genes)}\t{len(multi)} ({100 * len(multi) / max(len(genes), 1):.1f} %)\t"
                 f"{sum(tandem(x) for x in multi)} ({100 * sum(tandem(x) for x in multi) / max(len(genes), 1):.1f} %)")

# orthogroups where the reference has more copies than any other genome
inflated = [og for og in og_n if n_of(og, REF) > 1 and n_of(og, REF) > max(n_of(og, g) for g in genomes[1:])]
inf_genes = [x for og in inflated for x in og_genes[og][REF]]
lines.append(f"\northogroups where {REF} has more copies than every other genome: {len(inflated)} "
             f"({len(inf_genes)} {REF} genes, {sum(tandem(x) for x in inf_genes)} of them tandem)")

# BUSCO duplicated genes of the reference
bt = glob.glob(os.path.join(a.busco_dir, REF, "**", "full_table.tsv"), recursive=True)
if bt:
    dup = defaultdict(list)
    with open(bt[0]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) > 2 and f[1] == "Duplicated":
                tx = f[2].split("|", 1)[-1]
                dup[f[0]].append(t2g.get(tx, tx))
    dgenes = [x for v in dup.values() for x in v]
    lines.append(f"{REF} BUSCO duplicated: {len(dup)} BUSCOs, {len(dgenes)} genes; tandem: "
                 f"{sum(tandem(x) for x in dgenes)}; in orthogroups where {REF} has more copies than "
                 f"every other genome: {sum(gene_og.get(x) in set(inflated) for x in dgenes)}")
else:
    lines.append(f"no BUSCO full_table.tsv under {a.busco_dir}/{REF}")


def locus_class(row, ref_genomes):
    genes = []
    for g in ref_genomes:
        genes += [(g, x) for x in str(row.get(f"{g}_genes", "")).split(",") if x and x != "nan"]
    ogs = {gene_og.get(x) for _, x in genes} - {None}
    if not ogs:
        return "no orthogroup"
    if all(max(og_n.get(o, {"x": 1}).values()) <= 1 for o in ogs):
        return "one copy per genome"
    ref_multi = [(g, x) for g, x in genes if gene_og.get(x) and n_of(gene_og[x], g) > 1]
    if not ref_multi:
        return "several copies elsewhere, one in the reference"
    if any(tandem(x) for _, x in ref_multi):
        return "several in the reference, tandem"
    return "several in the reference, dispersed"


CLASSES = ["one copy per genome", "several copies elsewhere, one in the reference",
           "several in the reference, tandem", "several in the reference, dispersed", "no orthogroup"]
for spec in a.compare:
    label, path = spec.split("=", 1)
    rows = [r for r in read_tsv(path) if r["status"] == "both"]
    # genomes of the linear reference: from the label PROJECT/REF (compare.py writes only their _genes columns)
    refs = label.rsplit("/", 1)[-1].split("+") if "/" in label else [c[:-6] for c in rows[0] if c.endswith("_genes")]
    missing = [g for g in refs if f"{g}_genes" not in rows[0]]
    if missing:
        raise SystemExit(f"{path}: no column {missing[0]}_genes")
    tot, hl = defaultdict(int), defaultdict(int)
    for r in rows:
        c = locus_class(r, refs)
        tot[c] += 1
        hl[c] += r["level"] == "higher_linear"
    lines.append(f"\n{label} (reference {'+'.join(refs)}): loci expressed by both, > 2-fold higher on the linear")
    lines.append("class\tloci\thigher_on_linear\tshare_of_all_higher_on_linear")
    all_hl = sum(hl.values()) or 1
    for c in CLASSES:
        lines.append(f"{c}\t{tot[c]}\t{hl[c]} ({100 * hl[c] / max(tot[c], 1):.1f} %)\t{100 * hl[c] / all_hl:.1f} %")

os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
with open(a.out, "w") as fh:
    fh.write("\n".join(lines) + "\n")
print("\n".join(lines))
