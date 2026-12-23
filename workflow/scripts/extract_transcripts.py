"""Transcripts of some genomes from the pantranscriptome FASTA, renamed GENOME__transcript
(the transcriptomes of the parents, concatenated, for Salmon)."""
import argparse

from common import pantranscriptome_info

p = argparse.ArgumentParser()
p.add_argument("--fasta", required=True)
p.add_argument("--info", required=True)
p.add_argument("--genomes", required=True, help="e.g. CITMAJ+CITAS")
p.add_argument("--out", required=True)
a = p.parse_args()
keep = set(a.genomes.split("+"))
info = pantranscriptome_info(a.info)

n, write = 0, False
with open(a.fasta) as fh, open(a.out, "w") as out:
    for line in fh:
        if line.startswith(">"):
            hit = info.get(line[1:].split()[0])
            write = bool(hit) and hit[0] in keep
            if write:
                out.write(f">{hit[0]}__{hit[1]}\n")
                n += 1
        elif write:
            out.write(line)
print(f"{n} transcripts of {a.genomes}")
