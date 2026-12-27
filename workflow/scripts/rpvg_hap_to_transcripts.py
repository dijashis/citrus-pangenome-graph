"""Convert rpvg --inference-model haplotype-transcripts output to the transcripts-mode format.

The haplotype-transcripts model reports haplotype-specific transcripts, whose names carry a
haplotype suffix (CITAS_008t013390.1_R1), and adds a HaplotypeProbability column. This script
drops the suffix, sums the counts of the haplotypes of a transcript, and writes the columns of
the transcripts model (Name, ClusterID, Length, EffectiveLength, ReadCount, TPM), so that
graph_matrix.py and the rest of the workflow can be reused unchanged.

Usage: python3 rpvg_hap_to_transcripts.py --in RUN.rpvg_hap.txt --out RUN.rpvg_transcripts.txt
"""
import argparse
import csv
import re

p = argparse.ArgumentParser()
p.add_argument("--in", dest="inp", required=True)
p.add_argument("--out", required=True)
a = p.parse_args()

SUFFIX = re.compile(r"_R\d+$")
COLS = ["Name", "ClusterID", "Length", "EffectiveLength", "ReadCount", "TPM"]

rows, order, n_in = {}, [], 0
with open(a.inp) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        name = SUFFIX.sub("", r["Name"])
        n_in += 1
        if name not in rows:
            rows[name] = {"Name": name, "ClusterID": r["ClusterID"], "Length": r["Length"],
                          "EffectiveLength": r["EffectiveLength"], "ReadCount": 0.0, "TPM": 0.0}
            order.append(name)
        rows[name]["ReadCount"] += float(r["ReadCount"])
        rows[name]["TPM"] += float(r["TPM"])

with open(a.out, "w") as fh:
    fh.write("\t".join(COLS) + "\n")
    for name in order:
        r = rows[name]
        fh.write(f"{r['Name']}\t{r['ClusterID']}\t{r['Length']}\t{r['EffectiveLength']}\t"
                 f"{r['ReadCount']:.4f}\t{r['TPM']:.4f}\n")

total = sum(r["ReadCount"] for r in rows.values())
print(f"{n_in} haplotype-specific transcripts -> {len(rows)} transcripts, {total:.1f} read counts")
