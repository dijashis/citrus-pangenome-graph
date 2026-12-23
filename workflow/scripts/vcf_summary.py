"""Variant classes in a Minigraph-Cactus VCF (allele lengths vs REF).
Usage: python3 vcf_summary.py file.vcf.gz"""
import gzip
import sys
from collections import Counter

c, n_alt, sites = Counter(), Counter(), 0
with gzip.open(sys.argv[1], "rt") as fh:
    for line in fh:
        if line[0] == "#":
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
            continue
        f = line.split("\t", 6)
        ref, alts = f[3], f[4].split(",")
        sites += 1
        n_alt[min(len(alts), 5)] += 1
        for a in alts:
            d = abs(len(a) - len(ref))
            if len(a) == len(ref) == 1:
                c["SNP"] += 1
            elif len(a) == len(ref):
                c["MNP / complex same length"] += 1
            elif d < 50:
                c["indel < 50 bp"] += 1
            else:
                c["SV >= 50 bp"] += 1
print("samples:", " ".join(samples))
print("sites:", sites)
for k, v in c.most_common():
    print(f"{k}\t{v}")
print("ALT alleles per site (5 = 5 or more):", dict(sorted(n_alt.items())))
