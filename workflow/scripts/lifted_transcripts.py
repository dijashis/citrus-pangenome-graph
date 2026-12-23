"""Rename transcripts cut from an external genome (gffread -w on a Liftoff GFF3) to their
pantranscriptome names, so that simulate_reads.py and eval_simulation.py use the existing locus table.

Liftoff keeps the source IDs (a CITRE mRNA lifted onto a mandarin genome keeps its CITRE ID); vg rna
names each transcript of genome G in the info table (columns Name, Transcripts, Haplotypes).
Transcripts with no pantranscriptome name are dropped and counted.
"""
import argparse

from common import read_tsv

p = argparse.ArgumentParser()
p.add_argument("--fasta", required=True, help="gffread -w output (headers: source transcript ID)")
p.add_argument("--info", required=True, help="pantranscriptome info (vg rna --write-info)")
p.add_argument("--genome", required=True, help="genome code of the source annotation, e.g. CITRE")
p.add_argument("--out", required=True)
a = p.parse_args()

name_of = {r["Transcripts"]: r["Name"] for r in read_tsv(a.info)
           if r["Haplotypes"].split("#", 1)[0] == a.genome}
kept = dropped = 0
with open(a.fasta) as fh, open(a.out, "w") as out:
    keep = False
    for line in fh:
        if line.startswith(">"):
            tx = line[1:].split()[0]
            keep = tx in name_of
            if keep:
                out.write(f">{name_of[tx]}\n")
                kept += 1
            else:
                dropped += 1
        elif keep:
            out.write(line)
print(f"{a.genome}: {kept} lifted transcripts written, {dropped} without a pantranscriptome name; "
      f"{len(name_of)} transcripts of {a.genome} in the pantranscriptome")
