"""Status of each cross-genome locus, for users of the locus table.

For each locus of gene_to_locus.tsv:
  n_genomes, n_genes, max_genes_per_genome
  graph_loci          number of loci of the graph-only table (gene_to_locus_graph.tsv) merged into it
  joined_by_orthogroup 1 if one-to-one orthogroups joined several graph-only loci
  orthogroups         OrthoFinder orthogroups of its genes; og_copies: one copy / several copies / none
  status              one of
     simple 1:1       at most one gene per genome, one graph-only locus, one orthogroup of one copy per
                      genome, and every gene of the locus assigned to that orthogroup
     joined 1:1       at most one gene per genome, several graph-only loci joined by orthogroups
     several genes    a genome has several genes in the locus (tandem copies, split genes or transitive links)
     family, one gene per genome   several genomes, one gene each, in a multi-copy orthogroup
     family, one genome            one gene of one genome, in a multi-copy orthogroup (its copies are other loci)
     one genome, no orthogroup     one gene of one genome, in no orthogroup
     other            several genomes, one gene each, several one-copy orthogroups or none
Outputs: locus_status.tsv and a summary on stdout.
"""
import argparse
import csv
from collections import Counter, defaultdict

from common import genome_args, read_tsv, tx2gene

p = argparse.ArgumentParser()
p.add_argument("--g2l", required=True, help="gene_to_locus.tsv")
p.add_argument("--g2l-graph", required=True, help="gene_to_locus_graph.tsv (graph links only)")
p.add_argument("--orthogroups", required=True)
p.add_argument("--counts", required=True, help="Orthogroups.GeneCount.tsv")
p.add_argument("--out", required=True)
p.add_argument("gff", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()
t2g = tx2gene(genome_args(a.gff))
tx_gene = {tx: gene for (g, tx), gene in t2g.items()}

locus_genes = defaultdict(list)
for r in read_tsv(a.g2l):
    locus_genes[r["locus"]].append((r["genome"], r["gene"]))
graph_locus = {(r["genome"], r["gene"]): r["locus"] for r in read_tsv(a.g2l_graph)}

gene_og = {}
with open(a.orthogroups) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        for col in rd.fieldnames[1:]:
            for pid in (r.get(col) or "").split(", "):
                if pid:
                    tx = pid.split("|", 1)[-1]
                    gene_og[tx_gene.get(tx, tx)] = r["Orthogroup"]
og_multi = {}
with open(a.counts) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        og_multi[r["Orthogroup"]] = max(int(v) for k, v in r.items() if k not in ("Orthogroup", "Total")) > 1

status_n = Counter()
with open(a.out, "w") as fh:
    fh.write("locus\tn_genomes\tn_genes\tmax_genes_per_genome\tgraph_loci\tjoined_by_orthogroup\t"
             "orthogroups\tog_copies\tgenes_without_orthogroup\tstatus\n")
    for locus, genes in sorted(locus_genes.items()):
        per = Counter(g for g, _ in genes)
        mx = max(per.values())
        gl = {graph_locus.get(x) for x in genes} - {None}
        ogs = sorted({gene_og[x] for _, x in genes if x in gene_og})
        n_no_og = sum(1 for _, x in genes if x not in gene_og)
        copies = "none" if not ogs else ("several copies" if any(og_multi.get(o) for o in ogs) else "one copy")
        if mx > 1:
            st = "several genes"
        elif len(ogs) == 1 and copies == "one copy" and n_no_og == 0:
            st = "simple 1:1" if len(gl) <= 1 else "joined 1:1"
        elif copies == "several copies":
            st = "family, one gene per genome" if len(per) > 1 else "family, one genome"
        elif copies == "none" and len(per) == 1:
            st = "one genome, no orthogroup"
        else:
            st = "other"
        status_n[st] += 1
        fh.write(f"{locus}\t{len(per)}\t{len(genes)}\t{mx}\t{len(gl)}\t{int(len(gl) > 1)}\t"
                 f"{','.join(ogs) or '-'}\t{copies}\t{n_no_og}\t{st}\n")

total = sum(status_n.values())
for st in ("simple 1:1", "joined 1:1", "several genes", "family, one gene per genome",
           "family, one genome", "one genome, no orthogroup", "other"):
    print(f"{st}\t{status_n[st]}\t{100 * status_n[st] / total:.1f} %")
print(f"total\t{total}")
