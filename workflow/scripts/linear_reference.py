"""Linear reference made of one or more genomes: FASTA and GTF (exons), with sequence,
gene and transcript ids prefixed GENOME__ so that the genome of each read stays known."""
import argparse
from collections import Counter

from common import TX_TYPES, attributes, opener

p = argparse.ArgumentParser()
p.add_argument("--fasta", required=True)
p.add_argument("--gtf", required=True)
p.add_argument("genomes", nargs="+", help="GENOME=genome.fasta,annotation.gff3")
a = p.parse_args()

with open(a.fasta, "w") as fa, open(a.gtf, "w") as gtf:
    for item in a.genomes:
        g, paths = item.split("=", 1)
        fasta, gff = paths.split(",")
        seqs = set()
        with opener(fasta) as fh:
            for line in fh:
                if line.startswith(">"):
                    s = line[1:].split()[0]
                    seqs.add(s)
                    fa.write(f">{g}__{s}\n")
                else:
                    fa.write(line)
        t2g, genes, rows = {}, set(), []
        with opener(gff) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                at = attributes(f[8])
                if f[2] == "gene" and "ID" in at:
                    genes.add(at["ID"])
                elif f[2] in TX_TYPES and "ID" in at and "Parent" in at:
                    t2g[at["ID"]] = at["Parent"].split(",")[0]
                elif f[2] == "exon" and f[0] in seqs:
                    rows.append((f, at.get("Parent", "")))
        qc = Counter()
        for f, parents in rows:
            for tx in dict.fromkeys(x for x in parents.split(",") if x):
                gene = t2g.get(tx, tx if tx in genes else None)
                if gene is None:
                    qc["unresolved"] += 1
                    continue
                attr = f'gene_id "{g}__{gene}"; transcript_id "{g}__{tx}";'
                gtf.write("\t".join([f"{g}__{f[0]}", f[1], "exon", f[3], f[4], f[5], f[6], f[7], attr]) + "\n")
                qc["written"] += 1
        if not qc["written"]:
            raise SystemExit(f"ERROR: no exon written for {g} (check that FASTA and GFF use the same sequence names)")
        print(f"{g}: {len(seqs)} sequences, {qc['written']} exons, {qc['unresolved']} exons without gene")
