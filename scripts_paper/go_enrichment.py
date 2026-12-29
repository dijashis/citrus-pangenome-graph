"""GO enrichment of core, dispensable and specific genes, genome by genome.
GO terms come from the Ontology_term attribute of the mRNA lines of the EuGene GFF3 files.
For each genome: universe = its genes with at least one GO term; for each class (core,
dispensable, specific), each GO term is tested for over-representation in the class against
the universe (one-sided hypergeometric test), with Benjamini-Hochberg FDR per genome x class.
With --obo (go-basic.obo), terms are propagated to their ancestors (is_a, part_of) and named;
terms marked is_obsolete in the ontology are dropped before the universe and the tests are built.
Usage: python3 go_enrichment.py --classes gene_classes.tsv --out DIR [--obo go-basic.obo]
         [--min-genes 5] GENOME=gff3 ...
Outputs in DIR: go_annotation_coverage.tsv, go_<GENOME>_<class>.tsv (all tested terms),
go_enriched_summary.tsv (terms with FDR < 0.05 in each genome x class)."""
import argparse
import math
import os
from collections import defaultdict

p = argparse.ArgumentParser()
p.add_argument("--classes", required=True)
p.add_argument("--out", required=True)
p.add_argument("--obo")
p.add_argument("--min-genes", type=int, default=5, help="minimum genes of the universe with the term")
p.add_argument("--fdr", type=float, default=0.05)
p.add_argument("gff", nargs="+")
a = p.parse_args()
gffs = dict(x.split("=", 1) for x in a.gff)
os.makedirs(a.out, exist_ok=True)

# GO ontology (optional): names, namespaces, parents
names, space, parents, obsolete = {}, {}, defaultdict(set), set()
if a.obo:
    cur = None
    with open(a.obo) as fh:
        for line in fh:
            line = line.strip()
            if line == "[Term]":
                cur = None
            elif line.startswith("[") and line.endswith("]"):
                cur = None
            elif cur is None and line.startswith("id: GO:"):
                cur = line[4:]
            elif cur and line.startswith("name: "):
                names[cur] = line[6:]
            elif cur and line.startswith("namespace: "):
                space[cur] = line[11:]
            elif cur and line.startswith("is_a: "):
                parents[cur].add(line[6:16])
            elif cur and line.startswith("relationship: part_of "):
                parents[cur].add(line[22:32])
            elif cur and line.startswith("alt_id: GO:"):
                alt = line[8:]
                names.setdefault(alt, None)
                parents[alt].add(cur)
            elif cur and line == "is_obsolete: true":
                obsolete.add(cur)
    for t in obsolete:               # obsolete terms are neither tested nor propagated
        names.pop(t, None)
        space.pop(t, None)
        parents.pop(t, None)
anc_cache = {}


def ancestors(t):
    if t not in anc_cache:
        s = {t}
        for q in parents.get(t, ()):
            s |= ancestors(q)
        anc_cache[t] = s
    return anc_cache[t]


# gene -> GO terms (mRNA lines; one transcript per gene, union over transcripts otherwise)
gene_go = {}
for g, path in gffs.items():
    d = defaultdict(set)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "mRNA":
                continue
            attr = dict(x.split("=", 1) for x in f[8].strip(";").split(";") if "=" in x)
            terms = [t for t in attr.get("Ontology_term", "").split(",")
                     if t.startswith("GO:") and t not in obsolete]
            gene = attr.get("Parent", attr.get("ID"))
            for t in terms:
                d[gene] |= (ancestors(t) - obsolete) if a.obo else {t}
            d.setdefault(gene, set())
    gene_go[g] = d

classes = defaultdict(dict)  # genome -> gene -> class
with open(a.classes) as fh:
    next(fh)
    for line in fh:
        g, gene, _, _, cls = line.rstrip("\n").split("\t")
        classes[g][gene] = cls


def logC(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hyper_sf(k, M, n, N):
    """P(X >= k), X ~ hypergeometric: M universe, n with term, N drawn."""
    hi = min(n, N)
    if k > hi:
        return 0.0
    lt = [logC(n, i) + logC(M - n, N - i) - logC(M, N) for i in range(k, hi + 1)]
    m = max(lt)
    return min(1.0, math.exp(m) * sum(math.exp(x - m) for x in lt))


def bh(ps):
    n = len(ps)
    order = sorted(range(n), key=lambda i: ps[i])
    q, prev = [0.0] * n, 1.0
    for rank, i in reversed(list(enumerate(order, 1))):
        prev = min(prev, ps[i] * n / rank)
        q[i] = prev
    return q


summary = open(os.path.join(a.out, "go_enriched_summary.tsv"), "w")
summary.write("genome\tclass\tGO\tname\tnamespace\tin_class\tclass_size\tin_universe\tuniverse\tfold\tp\tFDR\n")
cov = open(os.path.join(a.out, "go_annotation_coverage.tsv"), "w")
cov.write("genome\tclass\tgenes\twith_GO\twith_GO_%\n")
for g in gffs:
    cl = classes[g]
    go = gene_go[g]
    missing = sum(1 for x in cl if x not in go)
    if missing:
        print(f"{g}: {missing} genes of gene_classes.tsv not found in the GFF")
    for cls in ("core", "dispensable", "specific", "all"):
        genes = [x for x in cl if cls == "all" or cl[x] == cls]
        w = sum(1 for x in genes if go.get(x))
        cov.write(f"{g}\t{cls}\t{len(genes)}\t{w}\t{100 * w / max(1, len(genes)):.1f}\n")
    universe = [x for x in cl if go.get(x)]
    M = len(universe)
    term_genes = defaultdict(int)
    for x in universe:
        for t in go[x]:
            term_genes[t] += 1
    for cls in ("core", "dispensable", "specific"):
        sel = [x for x in universe if cl[x] == cls]
        N = len(sel)
        k_of = defaultdict(int)
        for x in sel:
            for t in go[x]:
                k_of[t] += 1
        terms = [t for t, n in term_genes.items() if n >= a.min_genes]
        ps = [hyper_sf(k_of.get(t, 0), M, term_genes[t], N) for t in terms]
        qs = bh(ps)
        rows = []
        for t, pv, qv in zip(terms, ps, qs):
            k, n = k_of.get(t, 0), term_genes[t]
            fold = (k / N) / (n / M) if N and n else 0.0
            rows.append((qv, pv, t, k, n, fold))
        rows.sort()
        with open(os.path.join(a.out, f"go_{g}_{cls}.tsv"), "w") as fh:
            fh.write("GO\tname\tnamespace\tin_class\tclass_size\tin_universe\tuniverse\tfold\tp\tFDR\n")
            for qv, pv, t, k, n, fold in rows:
                line = (f"{t}\t{names.get(t) or ''}\t{space.get(t, '')}\t{k}\t{N}\t{n}\t{M}\t{fold:.2f}\t{pv:.3g}\t{qv:.3g}\n")
                fh.write(line)
                if qv < a.fdr and fold > 1:
                    summary.write(f"{g}\t{cls}\t" + line)
        nsig = sum(1 for r in rows if r[0] < a.fdr and r[5] > 1)
        print(f"{g} {cls}: {N} genes with GO out of {M}; {len(rows)} terms tested; {nsig} enriched (FDR < {a.fdr})")
summary.close()
cov.close()
print(open(os.path.join(a.out, "go_annotation_coverage.tsv")).read())
