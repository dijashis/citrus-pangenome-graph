"""Unaligned fraction of the reference from a halAlignmentDepth wiggle (depth 0 = no other genome),
counting all unaligned bases or only unaligned stretches of at least N bp (Cactus refgaps uses 10 kb).
Optionally compares with the Cactus refgaps BED. Usage: python3 unaligned_runs.py depth.wig STEP [refgaps.bed.gz]"""
import gzip
import sys

wig, step = sys.argv[1], int(sys.argv[2])
total = 0
runs = []  # lengths of runs of depth 0
cur = 0
for line in open(wig):
    if line.startswith(("fixedStep", "variableStep", "track")):
        if cur:
            runs.append(cur)
        cur = 0
        continue
    total += step
    if float(line) == 0:
        cur += step
    elif cur:
        runs.append(cur)
        cur = 0
if cur:
    runs.append(cur)
print(f"reference length (wig): {total / 1e6:.1f} Mb")
for m in (0, 1000, 5000, 10000, 50000):
    s = sum(r for r in runs if r >= max(m, 1))
    print(f"unaligned in stretches >= {m:>6} bp: {s / 1e6:7.1f} Mb  {100 * s / total:5.1f} %")
if len(sys.argv) > 3:
    op = gzip.open if sys.argv[3].endswith(".gz") else open
    s = 0
    with op(sys.argv[3], "rt") as fh:
        for l in fh:
            f = l.split("\t")
            if len(f) >= 3 and f[1].isdigit():
                s += int(f[2]) - int(f[1])
    print(f"Cactus refgaps BED: {s / 1e6:.1f} Mb  {100 * s / total:.1f} %")
