"""Which genomes did rpvg infer in --inference-model haplotype-transcripts?

rpvg writes, per transcript cluster, the haplotype combinations it considered and their
probability (<prefix>_joint.txt: Name_1, Name_2, ClusterID, HaplotypingProbability, ...).
A combination pairs two haplotypes OF THE SAME TRANSCRIPT, or one haplotype and '.' (absent).

In a pantranscriptome where every transcript belongs to exactly one genome, as here, there are
no alternative haplotypes of a transcript to choose between: every combination is then a
transcript with itself or with '.', and the inference cannot tell genomes apart. The script
reports this directly (combinations pairing two different transcripts), beside the inferred
genome combinations.

Usage:
  python3 hap_summary.py --marginal RUN.rpvg_hap.txt --joint RUN.rpvg_hap_joint.txt \
      --info citrus6.tsv --expected CITMAJ,CITAS
"""
import argparse
import csv
import re
from collections import Counter, defaultdict

p = argparse.ArgumentParser()
p.add_argument("--marginal", required=True, help="<prefix>.txt of rpvg haplotype-transcripts")
p.add_argument("--joint", required=True, help="<prefix>_joint.txt")
p.add_argument("--info", required=True, help="pantranscriptome info (vg rna --write-info)")
p.add_argument("--expected", help="genomes of the sample, comma separated (e.g. CITMAJ,CITAS)")
p.add_argument("--out", help="write the combination table here (default: stdout only)")
a = p.parse_args()

SUFFIX = re.compile(r"_R\d+$")


def read_tsv(path):
    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


# transcript name -> genome, from the pantranscriptome info table
name_genome = {}
for r in read_tsv(a.info):
    genome = r["Haplotypes"].split("#", 1)[0]
    for key in (r.get("Name"), r.get("Transcripts")):
        if key:
            name_genome.setdefault(key, genome)

routes = Counter()


def genome_of(name):
    """Genome of an rpvg haplotype-transcript name, by the info table or, failing that, its prefix."""
    if name == ".":
        return None
    if name in name_genome:
        routes["info table"] += 1
        return name_genome[name]
    stripped = SUFFIX.sub("", name)
    if stripped in name_genome:
        routes["info table after dropping the _R suffix"] += 1
        return name_genome[stripped]
    routes["name prefix"] += 1
    return name.split("_", 1)[0]


# genomes present in each cluster (from the marginal file: every transcript of the pantranscriptome)
cluster_genomes = defaultdict(set)
for r in read_tsv(a.marginal):
    g = genome_of(r["Name"])
    if g:
        cluster_genomes[r["ClusterID"]].add(g)

# probability mass per genome combination, summed per cluster before the best one is taken:
# several rows of a cluster can hold the same pair of genomes with different transcripts
weighted, per_cluster = Counter(), defaultdict(Counter)
rows_total = rows_two_transcripts = rows_two_genomes = 0
for r in read_tsv(a.joint):
    n1, n2 = r["Name_1"], r["Name_2"]
    g1, g2 = genome_of(n1), genome_of(n2)
    rows_total += 1
    if n2 != "." and n1 != n2:
        rows_two_transcripts += 1
        if g1 != g2:
            rows_two_genomes += 1
    pair = tuple(sorted(x for x in (g1, g2) if x))
    prob = float(r["HaplotypingProbability"])
    weighted[pair] += prob
    per_cluster[r["ClusterID"]][pair] += prob
best = {cl: max(c.items(), key=lambda kv: kv[1]) for cl, c in per_cluster.items()}

print(f"clusters: {len(best)}")
print("transcript names resolved by: " + ", ".join(f"{k} {v}" for k, v in routes.most_common()))
print(f"\ncombinations in the joint file: {rows_total}")
print(f"  pairing two different transcripts: {rows_two_transcripts}")
print(f"  pairing two different genomes:     {rows_two_genomes}")
if rows_two_transcripts == 0:
    print("  -> every combination is a transcript with itself or with '.', so haplotype inference")
    print("     has no alternative haplotype to choose between in this pantranscriptome")

total = sum(weighted.values()) or 1
rows = [(p_, n, 100 * n / total) for p_, n in weighted.most_common()]
print("\ncombination\tprobability mass\tshare")
for pair, n, pct in rows[:15]:
    print(f"{'+'.join(pair) or '(none)'}\t{n:.1f}\t{pct:.1f} %")

if a.expected:
    exp = tuple(sorted(a.expected.split(",")))
    both = [cl for cl, gs in cluster_genomes.items() if set(exp) <= gs]
    hit = sum(1 for cl in both if best.get(cl, ((), 0))[0] == exp)
    one = sum(1 for cl in both if set(best.get(cl, ((), 0))[0]) & set(exp))
    print(f"\nexpected pair: {'+'.join(exp)}")
    print(f"clusters holding transcripts of both parents: {len(both)}")
    if both:
        print(f"  best combination is exactly the expected pair: {hit} ({100 * hit / len(both):.1f} %)")
        print(f"  best combination holds at least one parent:    {one} ({100 * one / len(both):.1f} %)")

if a.out:
    with open(a.out, "w") as fh:
        fh.write("combination\tprobability_mass\tshare_percent\n")
        for pair, n, pct in rows:
            fh.write(f"{'+'.join(pair) or 'none'}\t{n:.3f}\t{pct:.2f}\n")
    print(f"\nwritten: {a.out}")