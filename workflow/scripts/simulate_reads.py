"""Simulated paired-end RNA-seq of a hybrid: reads drawn from the transcripts of two genomes of the
pantranscriptome, with known abundance, to measure the accuracy of each quantification method.

Abundance profile (the same for every replicate): each transcript of length >= --min-len is expressed
with probability --p-expressed, at a TPM drawn from a log-normal (natural log mean --mu, sd --sigma);
the two parental copies of a gene are drawn independently. Each replicate draws --pairs fragments
(multinomial on TPM x effective length, length - --frag-mean). Fragment length ~ Normal(--frag-mean, --frag-sd), at least --read-len,
at most the transcript length; reads of --read-len bp, substitution errors at rate --error, library
unstranded (read 1 on either strand with probability 0.5).

Outputs in --out: SIM_rN_1.fq.gz, SIM_rN_2.fq.gz for each replicate N, and truth.tsv
(transcript, genome, length, tpm, pairs in each replicate).
"""
import argparse
import gzip
import os

import numpy as np

from common import pantranscriptome_info

p = argparse.ArgumentParser()
p.add_argument("--fasta", required=True, help="pantranscriptome FASTA (vg rna --write-fasta)")
p.add_argument("--info", required=True, help="pantranscriptome info (vg rna --write-info)")
p.add_argument("--genomes", required=True, help="two genome codes, e.g. CITMAJ,CITAS")
p.add_argument("--prefix", default="SIM")
p.add_argument("--reps", type=int, default=3)
p.add_argument("--pairs", type=int, default=2_000_000)
p.add_argument("--read-len", type=int, default=150)
p.add_argument("--frag-mean", type=float, default=250)
p.add_argument("--frag-sd", type=float, default=40)
p.add_argument("--min-len", type=int, default=300)
p.add_argument("--p-expressed", type=float, default=0.6)
p.add_argument("--mu", type=float, default=1.5)
p.add_argument("--sigma", type=float, default=1.8)
p.add_argument("--error", type=float, default=0.002)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--out", required=True)
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)
rng = np.random.default_rng(a.seed)
genomes = a.genomes.split(",")
info = pantranscriptome_info(a.info)

# transcripts of the two genomes
names, seqs, tx_genome = [], [], []
with open(a.fasta) as fh:
    name, buf = None, []
    def flush():
        if name is not None:
            hit = info.get(name)
            if hit and hit[0] in genomes:
                names.append(name); seqs.append("".join(buf).upper()); tx_genome.append(hit[0])
    for line in fh:
        if line.startswith(">"):
            flush()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    flush()
n = len(names)
lengths = np.array([len(s) for s in seqs])
print(f"{n} transcripts of {', '.join(genomes)}; {np.sum(lengths >= a.min_len)} of at least {a.min_len} bp")

expressed = (lengths >= a.min_len) & (rng.random(n) < a.p_expressed)
tpm = np.where(expressed, rng.lognormal(a.mu, a.sigma, n), 0.0)
tpm = 1e6 * tpm / tpm.sum()
weight = tpm * np.maximum(lengths - a.frag_mean, 1)
prob = weight / weight.sum()

comp = str.maketrans("ACGTN", "TGCAN")
BASES = np.array(list("ACGT"))
QUAL = "I" * a.read_len


def revcomp(s):
    return s.translate(comp)[::-1]


def mutate(s):
    k = rng.binomial(len(s), a.error)
    if k == 0:
        return s
    b = list(s)
    for i in rng.choice(len(s), k, replace=False):
        b[i] = BASES[(("ACGT".find(b[i]) + rng.integers(1, 4)) % 4)] if b[i] in "ACGT" else "A"
    return "".join(b)


truth = np.zeros((n, a.reps), dtype=np.int64)
for rep in range(a.reps):
    counts = rng.multinomial(a.pairs, prob)
    truth[:, rep] = counts
    f1 = gzip.open(os.path.join(a.out, f"{a.prefix}_r{rep + 1}_1.fq.gz"), "wt", compresslevel=3)
    f2 = gzip.open(os.path.join(a.out, f"{a.prefix}_r{rep + 1}_2.fq.gz"), "wt", compresslevel=3)
    k = 0
    for t in np.flatnonzero(counts):
        s, L = seqs[t], lengths[t]
        fl = np.clip(np.rint(rng.normal(a.frag_mean, a.frag_sd, counts[t])).astype(int), a.read_len, L)
        starts = rng.integers(0, L - fl + 1)
        flips = rng.random(counts[t]) < 0.5
        for st, f, flip in zip(starts, fl, flips):
            frag = s[st:st + f]
            r1, r2 = frag[:a.read_len], revcomp(frag[-a.read_len:])
            if flip:
                r1, r2 = r2, r1
            k += 1
            rid = f"{a.prefix}_r{rep + 1}.{k} {names[t]}"
            f1.write(f"@{rid}/1\n{mutate(r1)}\n+\n{QUAL[:len(r1)]}\n")
            f2.write(f"@{rid}/2\n{mutate(r2)}\n+\n{QUAL[:len(r2)]}\n")
    f1.close(); f2.close()
    print(f"replicate {rep + 1}: {k} pairs")

with open(os.path.join(a.out, "truth.tsv"), "w") as fh:
    fh.write("transcript\tgenome\tlength\ttpm\t" + "\t".join(f"{a.prefix}_r{r + 1}" for r in range(a.reps)) + "\n")
    for i in range(n):
        fh.write(f"{names[i]}\t{tx_genome[i]}\t{lengths[i]}\t{tpm[i]:.4f}\t" + "\t".join(map(str, truth[i])) + "\n")
