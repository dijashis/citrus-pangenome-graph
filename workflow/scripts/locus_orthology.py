"""Graph loci against OrthoFinder orthogroups.
For each locus: the orthogroups of its genes and the genomes those orthogroups cover.
- a locus in one genome whose orthogroup has genes in other genomes = gene present
  elsewhere but not linked by the graph (usually an unaligned region of the FULL graph);
- a locus in one genome whose orthogroup is specific to that genome (or unassigned) =
  genome-specific gene by both methods;
- a locus in several genomes whose genes all fall in one orthogroup = consistent."""
import argparse
from collections import Counter, defaultdict

from common import genome_args, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--g2l", required=True)
p.add_argument("--orthogroups", required=True)
p.add_argument("--unassigned", required=True)
p.add_argument("--out-loci", required=True)
p.add_argument("--out-summary", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()

gffs = genome_args(a.gff)
genomes = list(gffs)
t2g = tx2gene(gffs)

# gene -> orthogroup; orthogroup -> genomes (protein ids are GENOME|transcript)
gene_og, og_genomes = {}, defaultdict(set)
for path in (a.orthogroups, a.unassigned):
    for r in read_tsv(path):
        og = r["Orthogroup"]
        for col, cell in r.items():
            if col == "Orthogroup" or not cell:
                continue
            for pid in cell.split(", "):
                genome, tx = pid.strip().split("|", 1)
                gene_og[(genome, t2g.get((genome, tx), tx))] = og
                og_genomes[og].add(genome)

loci = defaultdict(list)
for r in read_tsv(a.g2l):
    loci[r["locus"]].append((r["genome"], r["gene"]))

summary = Counter()
with open(a.out_loci, "w") as fh:
    fh.write("locus\tn_genomes\tgenomes\torthogroups\tog_genomes\tn_og_genomes\tclass\n")
    for lid, members in loci.items():
        gens = {g for g, _ in members}
        ogs = {gene_og.get(m, "none") for m in members}
        cover = set().union(*(og_genomes.get(o, set()) for o in ogs)) | gens
        if "none" in ogs and len(ogs) == 1:
            cls = "no_protein"  # gene without protein in OrthoFinder input (non-coding, filtered)
        elif len(gens) == 1:
            cls = "single_genome_ortholog_elsewhere" if len(cover) > 1 else "single_genome_specific"
        else:
            cls = "multi_genome_one_og" if len(ogs - {"none"}) == 1 else "multi_genome_several_og"
        summary[cls] += 1
        if len(gens) == 1 and len(cover) > 1:
            summary[f"elsewhere_in_{len(cover)}_genomes"] += 1
        if len(gens) == 1:
            summary[f"single_{next(iter(gens))}_{'elsewhere' if len(cover) > 1 else 'specific'}"] += 1
        fh.write(f"{lid}\t{len(gens)}\t{','.join(g for g in genomes if g in gens)}\t{','.join(sorted(ogs))}\t"
                 f"{','.join(g for g in genomes if g in cover)}\t{len(cover)}\t{cls}\n")

keys = ["single_genome_specific", "single_genome_ortholog_elsewhere", "multi_genome_one_og",
        "multi_genome_several_og", "no_protein"]
keys += [f"elsewhere_in_{k}_genomes" for k in range(2, len(genomes) + 1)]
keys += [f"single_{g}_{c}" for g in genomes for c in ("specific", "elsewhere")]
with open(a.out_summary, "w") as fh:
    fh.write("measure\tloci\n")
    for k in keys:
        fh.write(f"{k}\t{summary[k]}\n")
print(open(a.out_summary).read())
