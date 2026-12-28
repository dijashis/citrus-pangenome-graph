"""How well the operational loci correspond to OrthoFinder orthogroups.

The three counts asked for in the review, from the existing tables, no remapping:
  1. of the strict single-copy orthogroups, how many lie in a single locus
  2. how many loci reference more than one orthogroup
  3. how many orthogroups are spread over several loci

A locus can also hold genes of other orthogroups, and locus_status.tsv lists the
orthogroups of a locus but not which of their genes it holds. "In a single
locus" therefore means "not spread over several loci", which is what these
tables can establish; anything stronger needs the gene-to-locus table.

Usage, from the project folder:
  python3 locus_orthogroup_check.py \
    --status results_wf/extra/locus_status/locus_status.tsv \
    --single-copy results_wf/orthology/orthofinder/Results_Dec19/Orthogroups/Orthogroups_SingleCopyOrthologues.txt \
    --out results_wf/extra/locus_status/orthogroup_spread.tsv
"""
import argparse
import collections
import csv
import re

p = argparse.ArgumentParser()
p.add_argument("--status", required=True)
p.add_argument("--single-copy", required=True)
p.add_argument("--out", required=True)
a = p.parse_args()

with open(a.single_copy, encoding="utf8") as fh:
    single = {line.strip() for line in fh if line.strip()}

loci_of_og = collections.defaultdict(set)
ogs_of_locus = {}
with open(a.status, newline="", encoding="utf8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        field = (r.get("orthogroups") or "").strip()
        ogs = {x for x in re.split(r"[,;|\s]+", field) if x and x not in ("-", "NA", "none")}
        ogs_of_locus[r["locus"]] = ogs
        for og in ogs:
            loci_of_og[og].add(r["locus"])

spread = collections.Counter(len(v) for og, v in loci_of_og.items() if og in single)
seen = sum(spread.values())
united = spread[1]
mixed = sum(1 for v in ogs_of_locus.values() if len(v) > 1)
split_any = sum(1 for v in loci_of_og.values() if len(v) > 1)

print(f"loci read                                 : {len(ogs_of_locus)}")
print(f"orthogroups referenced by at least 1 locus : {len(loci_of_og)}")
print(f"strict single-copy orthogroups (OrthoFinder): {len(single)}")
print(f"  present in the locus table               : {seen}")
if seen:
    print(f"  in a single locus                        : {united} ({100 * united / seen:.1f} %)")
    for k in sorted(spread):
        if k > 1:
            print(f"  spread over {k} loci{'':<22}: {spread[k]} ({100 * spread[k] / seen:.1f} %)")
if ogs_of_locus:
    print(f"loci with more than one orthogroup         : {mixed} ({100 * mixed / len(ogs_of_locus):.1f} %)")
if loci_of_og:
    print(f"orthogroups spread over several loci (all) : {split_any} ({100 * split_any / len(loci_of_og):.1f} %)")

with open(a.out, "w", newline="", encoding="utf8") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["orthogroup", "strict_single_copy", "n_loci"])
    for og, loci in sorted(loci_of_og.items()):
        w.writerow([og, int(og in single), len(loci)])
print(f"written: {a.out}")
