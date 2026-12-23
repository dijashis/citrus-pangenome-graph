"""Genes transferred by Liftoff, per source genome and per source chromosome.

For each pair SOURCE=gff (our annotation) and SOURCE=target genome, reads DIR/SOURCE/lifted.gff3 and
DIR/SOURCE/transcripts.fa (renamed lifted transcripts) and writes, per chromosome of the source genome:
source genes, genes lifted, percent, plus a total row per genome. With --orthogroups and --counts, also
writes the same by copy class of the gene's orthogroup (one copy per genome / several copies / none), to
check whether Liftoff loses multi-copy genes more often (a bias that would make the test too lenient).
Also writes the divergence actually tested: the distribution of Liftoff's sequence_ID and coverage
attributes of the lifted genes (OUT with _identity.tsv).
"""
import argparse
import csv
import gzip
from collections import Counter

from common import tx2gene

p = argparse.ArgumentParser()
p.add_argument("--source", nargs="+", required=True, help="GENOME=source.gff3")
p.add_argument("--target", nargs="+", required=True, help="GENOME=target genome FASTA")
p.add_argument("--dir", required=True)
p.add_argument("--orthogroups", help="OrthoFinder Orthogroups.tsv")
p.add_argument("--counts", help="Orthogroups.GeneCount.tsv")
p.add_argument("--out", required=True)
a = p.parse_args()
src = dict(x.split("=", 1) for x in a.source)
tgt = dict(x.split("=", 1) for x in a.target)


def genes(path):
    """{gene ID: seqid} of the gene features of a GFF3."""
    out = {}
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or line.startswith("#") or f[2] != "gene":
                continue
            ident = next((kv[3:] for kv in f[8].split(";") if kv.startswith("ID=")), None)
            if ident:
                out[ident] = f[0]
    return out


with open(a.out, "w") as fh:
    fh.write("source_genome\ttarget_genome\tchromosome\tsource_genes\tlifted_genes\tpercent\n")
    for g, path in src.items():
        s = genes(path)
        lifted = set(genes(f"{a.dir}/{g}/lifted.gff3"))
        n_tx = sum(1 for line in open(f"{a.dir}/{g}/transcripts.fa") if line.startswith(">"))
        per_chr, ok_chr = Counter(s.values()), Counter(c for i, c in s.items() if i in lifted)
        for c in sorted(per_chr):
            fh.write(f"{g}\t{tgt[g]}\t{c}\t{per_chr[c]}\t{ok_chr[c]}\t{100 * ok_chr[c] / per_chr[c]:.1f}\n")
        ok = sum(ok_chr.values())
        fh.write(f"{g}\t{tgt[g]}\tall\t{len(s)}\t{ok}\t{100 * ok / max(len(s), 1):.1f}\n")
        print(f"{g} -> {tgt[g]}: {ok} of {len(s)} genes lifted ({100 * ok / max(len(s), 1):.1f} %), "
              f"{n_tx} transcripts for the simulation")

if a.orthogroups and a.counts:
    t2g = tx2gene(src)
    tx_gene = {(g, tx): gene for (g, tx), gene in t2g.items()}
    gene_og = {}
    with open(a.orthogroups) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            for col in rd.fieldnames[1:]:
                for pid in (r.get(col) or "").split(", "):
                    if pid:
                        tx = pid.split("|", 1)[-1]
                        for g in src:
                            if (g, tx) in tx_gene:
                                gene_og[(g, tx_gene[(g, tx)])] = r["Orthogroup"]
    multi = {}
    with open(a.counts) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            multi[r["Orthogroup"]] = max(int(v) for k, v in r.items() if k not in ("Orthogroup", "Total")) > 1
    out = a.out.replace(".tsv", "_by_copy_class.tsv")
    with open(out, "w") as fh:
        fh.write("source_genome\tcopy_class\tsource_genes\tlifted_genes\tpercent\n")
        for g, path in src.items():
            s_ = genes(path)
            lifted = set(genes(f"{a.dir}/{g}/lifted.gff3"))
            n, ok = Counter(), Counter()
            for gene in s_:
                og = gene_og.get((g, gene))
                c = "no orthogroup" if og is None else ("several copies" if multi.get(og) else "one copy")
                n[c] += 1
                ok[c] += gene in lifted
            for c in ("one copy", "several copies", "no orthogroup"):
                fh.write(f"{g}\t{c}\t{n[c]}\t{ok[c]}\t{100 * ok[c] / max(n[c], 1):.1f}\n")
                print(f"{g} {c}: {ok[c]} of {n[c]} lifted ({100 * ok[c] / max(n[c], 1):.1f} %)")


def identity(path):
    """[(sequence_ID, coverage)] of the lifted genes (Liftoff attributes of the gene features)."""
    vals = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or line.startswith("#") or f[2] != "gene":
                continue
            kv = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            if "sequence_ID" in kv:
                vals.append((float(kv["sequence_ID"]), float(kv.get("coverage", "nan"))))
    return vals


def quantile(v, q):
    v = sorted(v)
    return v[min(len(v) - 1, int(q * (len(v) - 1) + 0.5))] if v else float("nan")


with open(a.out.replace(".tsv", "_identity.tsv"), "w") as fh:
    fh.write("source_genome\tgenes\tmedian_divergence_pct\tp90_divergence_pct\tmax_divergence_pct\t"
             "identical_pct\tdivergence_over_1pct\tdivergence_over_2pct\tdivergence_over_5pct\tmedian_coverage\n")
    for g in src:
        v = identity(f"{a.dir}/{g}/lifted.gff3")
        d = [100 * (1 - i) for i, _ in v]
        n = max(len(d), 1)
        row = (f"{g}\t{len(d)}\t{quantile(d, 0.5):.2f}\t{quantile(d, 0.9):.2f}\t{max(d, default=float('nan')):.2f}\t"
               f"{100 * sum(x == 0 for x in d) / n:.1f}\t{100 * sum(x > 1 for x in d) / n:.1f}\t"
               f"{100 * sum(x > 2 for x in d) / n:.1f}\t{100 * sum(x > 5 for x in d) / n:.1f}\t"
               f"{quantile([c for _, c in v], 0.5):.3f}")
        fh.write(row + "\n")
        print(f"{g}: divergence of lifted genes (1 - sequence_ID), median {quantile(d, 0.5):.2f} %, "
              f"90th percentile {quantile(d, 0.9):.2f} %, identical {100 * sum(x == 0 for x in d) / n:.1f} %")
