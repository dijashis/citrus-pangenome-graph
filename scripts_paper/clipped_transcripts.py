"""Transcripts whose exons fall in sequence removed by the Minigraph-Cactus clip phase.

This is the figure quoted in the Methods to justify building the pantranscriptome on the FULL
graph rather than the CLIP graph: a transcript whose exons lie in clipped sequence cannot be
added to the CLIP graph by vg rna.

The clipped intervals are Cactus's own, from <name>.stats/clipped.beds.tar.gz, unpacked to a
directory holding one <GENOME>.bed per genome. Contig names there are the input FASTA names, the
same as the GFF3 seqids, so no renaming is needed.

Three criteria are reported because "carried by a clipped region" admits more than one reading;
they agree closely, since clipping removes whole regions.

Usage (cluster, project folder):
  mkdir -p /tmp/clipbeds && tar -xzf results_wf/graph/minigraph_cactus/citrus6.stats/clipped.beds.tar.gz -C /tmp/clipbeds
  python3 scripts_paper/clipped_transcripts.py --beds /tmp/clipbeds/clipped.beds \
      --out results_wf/graph/qc/clipped_transcripts.tsv \
      CITMAJ=inputs/gff/CITMAJ.gff3 CITRE=inputs/gff/CITRE.gff3 CITME=inputs/gff/CITME.gff3 \
      CITMI=inputs/gff/CITMI.gff3 CITAUS=inputs/gff/CITAUS.gff3 CITAS=inputs/gff/CITAS.gff3
"""
import argparse
import bisect
import collections
import os

p = argparse.ArgumentParser()
p.add_argument("--beds", required=True, help="directory holding <GENOME>.bed of clipped intervals")
p.add_argument("--out", required=True)
p.add_argument("gffs", nargs="+", help="GENOME=path.gff3")
a = p.parse_args()


def load_bed(path):
    by_contig = collections.defaultdict(list)
    if not os.path.exists(path):
        return {}, {}
    for line in open(path):
        f = line.split()
        if len(f) >= 3:
            by_contig[f[0]].append((int(f[1]), int(f[2])))
    merged = {}
    for c, iv in by_contig.items():
        iv.sort()
        out = []
        for s, e in iv:
            if out and s <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        merged[c] = out
    return merged, {c: [s for s, _ in v] for c, v in merged.items()}


def clipped_bp(merged, starts, c, s, e):
    v = merged.get(c)
    if not v:
        return 0
    i = max(0, bisect.bisect_right(starts[c], s) - 1)
    tot = 0
    while i < len(v) and v[i][0] < e:
        lo, hi = max(s, v[i][0]), min(e, v[i][1])
        if hi > lo:
            tot += hi - lo
        i += 1
    return tot


rows = []
for spec in a.gffs:
    genome, gff = spec.split("=", 1)
    merged, starts = load_bed(os.path.join(a.beds, genome + ".bed"))
    tx = collections.defaultdict(lambda: [0, 0])
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        c, s, e = f[0], int(f[3]) - 1, int(f[4])
        par = next((kv[7:] for kv in f[8].split(";") if kv.startswith("Parent=")), "")
        for t in filter(None, par.split(",")):
            v = tx[t]
            v[0] += e - s
            v[1] += clipped_bp(merged, starts, c, s, e)
    n = len(tx)
    anyb = sum(1 for v in tx.values() if v[1] > 0)
    half = sum(1 for v in tx.values() if v[0] and v[1] / v[0] >= 0.5)
    full = sum(1 for v in tx.values() if v[0] and v[1] == v[0])
    bp = sum(v[0] for v in tx.values())
    bpc = sum(v[1] for v in tx.values())
    rows.append((genome, n, anyb, half, full, bp, bpc))

os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
head = ["genome", "transcripts", "clipped_any", "clipped_half", "clipped_all",
        "pct_any", "pct_half", "pct_all", "exonic_bp", "clipped_exonic_bp", "pct_exonic_bp"]
with open(a.out, "w") as fh:
    fh.write("\t".join(head) + "\n")
    for g, n, anyb, half, full, bp, bpc in rows:
        fh.write(f"{g}\t{n}\t{anyb}\t{half}\t{full}\t{100*anyb/n:.1f}\t{100*half/n:.1f}\t"
                 f"{100*full/n:.1f}\t{bp}\t{bpc}\t{100*bpc/bp:.1f}\n")
print("written:", a.out)
for g, n, anyb, half, full, bp, bpc in rows:
    print(f"{g:7} {n:7} transcripts   any {100*anyb/n:5.1f} %   half {100*half/n:5.1f} %   "
          f"all {100*full/n:5.1f} %   exonic bp {100*bpc/bp:5.1f} %")
