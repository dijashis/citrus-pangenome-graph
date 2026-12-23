"""rpvg transcript estimates -> locus x run matrices (copies of all genomes summed)
and the share of reads assigned to each genome. Genes absent from the locus table
are kept as unlinked:GENOME:gene."""
import argparse
import os
from collections import defaultdict

from common import gene_to_locus, genome_args, pantranscriptome_info, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--rpvg", nargs="+", required=True)
p.add_argument("--g2l", required=True)
p.add_argument("--info", required=True)
p.add_argument("--counts", required=True)
p.add_argument("--tpm", required=True)
p.add_argument("--share", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()

gffs = genome_args(a.gff)
t2g = tx2gene(gffs)
g2l = gene_to_locus(a.g2l)
name2tx = pantranscriptome_info(a.info)

runs, counts, tpm, per_genome, not_found = [], defaultdict(dict), defaultdict(dict), {}, {}
for path in a.rpvg:
    run = os.path.basename(path).split(".rpvg_transcripts")[0]
    runs.append(run)
    pg, miss = defaultdict(float), 0.0
    for r in read_tsv(path):
        name, n, t = r["Name"], float(r["ReadCount"]), float(r["TPM"])
        if name in ("", "Unknown") or (n == 0 and t == 0):
            continue
        hit = name2tx.get(name)
        if hit is None:
            miss += n
            continue
        genome, tx = hit
        gene = t2g.get((genome, tx), tx)
        locus = g2l.get((genome, gene), f"unlinked:{genome}:{gene}")
        counts[locus][run] = counts[locus].get(run, 0) + n
        tpm[locus][run] = tpm[locus].get(run, 0) + t
        pg[genome] += n
    per_genome[run], not_found[run] = pg, miss


def write(matrix, path, fmt):
    with open(path, "w") as fh:
        fh.write("locus\t" + "\t".join(runs) + "\n")
        for locus in sorted(matrix):
            fh.write(locus + "\t" + "\t".join(fmt(matrix[locus].get(r, 0)) for r in runs) + "\n")


write(counts, a.counts, lambda x: f"{x:.2f}")
write(counts, a.counts.replace(".tsv", "_int.tsv"), lambda x: str(round(x)))  # DESeq2
write(tpm, a.tpm, lambda x: f"{x:.4f}")

with open(a.share, "w") as fh:
    fh.write("run\tgenome\treads\tpercent\n")
    for run in runs:
        total = sum(per_genome[run].values()) or 1
        for g in gffs:
            n = per_genome[run].get(g, 0)
            fh.write(f"{run}\t{g}\t{n:.0f}\t{100 * n / total:.2f}\n")
        fh.write(f"{run}\tnot_in_pantranscriptome_info\t{not_found[run]:.0f}\tNA\n")
print(f"{len(counts)} loci, {len(runs)} runs")
