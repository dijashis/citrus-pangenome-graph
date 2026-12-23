"""Tables for the paper: graph vs linear for every project and reference,
reads per genome, and mapping rates (graph and linear)."""
import argparse
import os
import re

from common import read_tsv

p = argparse.ArgumentParser()
p.add_argument("--samples", required=True)
p.add_argument("--outdir", required=True)
p.add_argument("--compare", nargs="+", required=True)
p.add_argument("--share", nargs="+", required=True)
p.add_argument("--vg", nargs="+", required=True)
p.add_argument("--star", nargs="+", required=True)
a = p.parse_args()
os.makedirs(a.outdir, exist_ok=True)
sam = {r["run"]: r for r in read_tsv(a.samples)}

# comparisons: one column per project / reference
cols, table = [], {}
for path in a.compare:
    project, ref = path.split(os.sep)[-3:-1]
    role = next((s["role"] for s in sam.values() if (s.get("group") or s["project"]) == project), "")
    col = f"{project} | {role} | {ref}"
    cols.append(col)
    for r in read_tsv(path):
        table.setdefault(r["measure"], {})[col] = r["value"]
with open(os.path.join(a.outdir, "comparisons.tsv"), "w") as fh:
    fh.write("measure\t" + "\t".join(cols) + "\n")
    for m, v in table.items():
        if m != "samples":
            fh.write(m + "\t" + "\t".join(v.get(c, "") for c in cols) + "\n")

# reads per genome, one row per run
with open(os.path.join(a.outdir, "genome_share.tsv"), "w") as fh:
    rows = [r for path in a.share for r in read_tsv(path) if r["percent"] != "NA"]
    genomes = list(dict.fromkeys(r["genome"] for r in rows))
    fh.write("project\tgroup\trole\trun\t" + "\t".join(f"{g}_%" for g in genomes) + "\n")
    by_run = {}
    for r in rows:
        by_run.setdefault(r["run"], {})[r["genome"]] = r["percent"]
    for run, v in by_run.items():
        s = sam.get(run, {})
        fh.write(f"{s.get('project', '')}\t{s.get('group', '')}\t{s.get('role', '')}\t{run}\t" + "\t".join(v.get(g, "") for g in genomes) + "\n")


# mapping rates
def vg_rate(path):
    t = open(path).read()
    tot, ali = re.search(r"Total primary: (\d+)", t), re.search(r"Total aligned: (\d+)", t)
    return f"{100 * int(ali.group(1)) / int(tot.group(1)):.1f}" if tot and ali and int(tot.group(1)) else ""


def star_rate(path):
    t = open(path).read()
    u = re.search(r"Uniquely mapped reads % \|\s*([\d.]+)%", t)
    m = re.search(r"% of reads mapped to multiple loci \|\s*([\d.]+)%", t)
    return f"{float(u.group(1)) + float(m.group(1)):.1f}" if u and m else ""


star = {}
for path in a.star:
    ref, run = path.split(os.sep)[-3], os.path.basename(path).split(".Log")[0]
    star.setdefault(run, {})[ref] = star_rate(path)
refs = sorted({r for v in star.values() for r in v})
with open(os.path.join(a.outdir, "mapping.tsv"), "w") as fh:
    fh.write("project\trole\trun\tgraph_mapped_%\t" + "\t".join(f"linear_{r}_mapped_%" for r in refs) + "\n")
    for path in a.vg:
        run = os.path.basename(path).split(".vg_stats")[0]
        s = sam.get(run, {})
        fh.write(f"{s.get('project', '')}\t{s.get('role', '')}\t{run}\t{vg_rate(path)}\t"
                 + "\t".join(star.get(run, {}).get(r, "") for r in refs) + "\n")
print("written:", ", ".join(sorted(os.listdir(a.outdir))))
