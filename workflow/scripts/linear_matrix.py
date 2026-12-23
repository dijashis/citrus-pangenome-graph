"""featureCounts outputs (one per run) -> gene x run matrix (ids GENOME__gene)."""
import argparse
import os

p = argparse.ArgumentParser()
p.add_argument("--out", required=True)
p.add_argument("counts", nargs="+")
a = p.parse_args()

runs, genes, data = [], [], {}
for path in a.counts:
    run = os.path.basename(path).rsplit(".txt", 1)[0]
    runs.append(run)
    with open(path) as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if not l.startswith("#")]
    col = {r[0]: r[6] for r in rows[1:]}
    if not genes:
        genes = [r[0] for r in rows[1:]]
    data[run] = col

with open(a.out, "w") as fh:
    fh.write("Gene\t" + "\t".join(runs) + "\n")
    for g in genes:
        fh.write(g + "\t" + "\t".join(data[r].get(g, "0") for r in runs) + "\n")
print(f"{len(genes)} genes, {len(runs)} runs")
