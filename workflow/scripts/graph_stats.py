"""Graph statistics (nodes, edges, length, paths) of the FULL and CLIP graphs, and the
sequence of each genome kept in each graph (W lines intervals merged, per chromosome)."""
import argparse
import gzip
import os
from collections import defaultdict

from common import genome_args, opener

p = argparse.ArgumentParser()
p.add_argument("--full", required=True)
p.add_argument("--clip", required=True)
p.add_argument("--stats", required=True)
p.add_argument("--retention", required=True)
p.add_argument("--chromosomes", required=True)
p.add_argument("fasta", nargs="+", help="GENOME=chromosomes.fasta")
a = p.parse_args()
fastas = genome_args(a.fasta)


def fasta_lengths(path):
    out, name = {}, None
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = 0
            else:
                out[name] += len(line.strip())
    return out


def read_gfa(path):
    n = e = bp = 0
    paths, walks = set(), defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            t = line[0]
            if t == "S":
                f = line.split("\t", 3)
                n += 1
                bp += len(f[2].rstrip("\n"))
            elif t == "L":
                e += 1
            elif t == "P":
                paths.add(line.split("\t", 2)[1])
            elif t == "W":
                f = line.split("\t", 6)
                paths.add(f"{f[1]}|{f[2]}|{f[3]}")
                try:
                    walks[(f[1], f[3])].append((int(f[4]), int(f[5])))
                except ValueError:
                    pass
    return {"Nodes": n, "Edges": e, "Node_sequence_bp": bp, "Paths": len(paths),
            "Compressed_size_bytes": os.path.getsize(path)}, walks


def merged(iv):
    total, cur = 0, None
    for s, e in sorted(iv):
        if cur and s <= cur[1]:
            cur[1] = max(cur[1], e)
        else:
            total += cur[1] - cur[0] if cur else 0
            cur = [s, e]
    return total + (cur[1] - cur[0] if cur else 0)


graphs = {name: read_gfa(path) for name, path in (("FULL", a.full), ("CLIP", a.clip))}
cols = ["Nodes", "Edges", "Node_sequence_bp", "Paths", "Compressed_size_bytes"]
with open(a.stats, "w") as fh:
    fh.write("Graph\t" + "\t".join(cols) + "\n")
    for name, (st, _) in graphs.items():
        fh.write(name + "\t" + "\t".join(str(st[c]) for c in cols) + "\n")

lengths = {g: fasta_lengths(f) for g, f in fastas.items()}
with open(a.chromosomes, "w") as fc, open(a.retention, "w") as fr:
    fc.write("Graph\tGenome\tChromosome\tInput_bp\tRetained_bp\tRetained_percent\n")
    fr.write("Genome\tInput_bp\tFULL_retained_bp\tFULL_percent\tCLIP_retained_bp\tCLIP_percent\n")
    for g, chroms in lengths.items():
        kept = {}
        for name, (_, walks) in graphs.items():
            kept[name] = 0
            for c, n in chroms.items():
                k = merged(walks.get((g, c), []))
                kept[name] += k
                fc.write(f"{name}\t{g}\t{c}\t{n}\t{k}\t{100 * k / n:.3f}\n")
        tot = sum(chroms.values())
        fr.write(f"{g}\t{tot}\t{kept['FULL']}\t{100 * kept['FULL'] / tot:.3f}\t"
                 f"{kept['CLIP']}\t{100 * kept['CLIP'] / tot:.3f}\n")
print(open(a.stats).read())
print(open(a.retention).read())
