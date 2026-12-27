"""How many distinct read pairs does a .gamp hold, and how many carry an alignment?

vg mpmap reports up to --max-multimaps alignments per read (10 in RNA mode), so the totals of
vg stats count alignments, not reads. This counts distinct read names instead, and among them the
names with at least one non-empty subpath, which is what rpvg can use.

Reads the JSON lines of `vg view -K -j file.gamp` on stdin.

Usage: vg view -K -j RUN.gamp | python3 count_gamp_reads.py --expected 2000000 --out RUN.align.tsv
"""
import argparse
import re
import sys

p = argparse.ArgumentParser()
p.add_argument("--expected", type=int, required=True, help="read pairs in the FASTQ files")
p.add_argument("--out", required=True)
a = p.parse_args()

NAME = re.compile(rb'"name"\s*:\s*"([^"]*)"')
SUBPATH = re.compile(rb'"subpath"\s*:\s*\[\s*\{')

seen, aligned = set(), set()
records = 0
for line in sys.stdin.buffer:
    m = NAME.search(line)
    if m is None:
        continue
    # mpmap writes one record per multipath alignment; /1 and /2 of a pair share the name
    name = m.group(1).rsplit(b"/", 1)[0]
    records += 1
    seen.add(name)
    if SUBPATH.search(line):
        aligned.add(name)

n_seen, n_aligned = len(seen), len(aligned)
rows = [
    ("read pairs in the FASTQ files", a.expected, ""),
    ("multipath alignment records in the .gamp", records, ""),
    ("distinct read names", n_seen, f"{100 * n_seen / a.expected:.2f} % of the pairs"),
    ("read names with at least one aligned subpath", n_aligned, f"{100 * n_aligned / a.expected:.2f} % of the pairs"),
    ("read names with no aligned subpath", n_seen - n_aligned, ""),
    ("pairs absent from the .gamp", a.expected - n_seen, f"{100 * (a.expected - n_seen) / a.expected:.2f} % of the pairs"),
    ("alignment records per aligned read", f"{records / n_aligned:.2f}" if n_aligned else "NA", ""),
]
with open(a.out, "w") as fh:
    fh.write("measure\tvalue\tshare\n")
    for k, v, s in rows:
        fh.write(f"{k}\t{v}\t{s}\n")
        print(f"{k}\t{v}\t{s}")
