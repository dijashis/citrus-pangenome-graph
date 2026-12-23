"""Longest protein per gene from gffread -y output; ids GENOME|transcript.
Internal stops ('.' or '*') are replaced by X so that BUSCO and OrthoFinder accept them."""
import argparse

from common import TX_TYPES, attributes

p = argparse.ArgumentParser()
p.add_argument("--genome", required=True)
p.add_argument("--gff", required=True)
p.add_argument("--faa", required=True)
p.add_argument("--out", required=True)
a = p.parse_args()

t2g = {}
for line in open(a.gff):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 9 and f[2] in TX_TYPES:
        at = attributes(f[8])
        if "ID" in at:
            t2g[at["ID"]] = at.get("Parent", at["ID"]).split(",")[0]

seqs, name = {}, None
for line in open(a.faa):
    if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = []
    elif name:
        seqs[name].append(line.strip())

best = {}
for tx, parts in seqs.items():
    s = "".join(parts).rstrip(".*")
    gene = t2g.get(tx, tx)
    if s and (gene not in best or len(s) > len(best[gene][1])):
        best[gene] = (tx, s)

with open(a.out, "w") as fh:
    for tx, s in best.values():
        s = s.replace(".", "X").replace("*", "X")
        fh.write(f">{a.genome}|{tx}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")
print(f"{a.genome}: {len(best)} genes with a protein")
