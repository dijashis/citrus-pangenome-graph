"""Per-run RNA-seq table (Supplementary Table S1) and mapping and assignment figure (Figure 4).

Public RNA-seq runs only: the simulated runs that share genome_share.tsv are excluded.

For each run: group, role, graph and linear mapping rates, read pairs assigned by rpvg (graph), featureCounts (linear) and Salmon (reference-matched transcriptomes), and the share of
assigned reads per genome. Optional --ena adds ENA metadata (sample title, organism, layout,
instrument, library strategy) fetched from the ENA portal API.

Usage (cluster, project folder):
  python3 make_rnaseq_qc.py --samples config/samples.tsv --mapping results_wf/summary/mapping.tsv \
      --share results_wf/summary/genome_share.tsv --rpvg-dir results_wf/graph/rpvg --linear-dir results_wf/linear \
      --salmon-dir results_wf/extra/salmon_parents --out results_wf/figures [--ena]
Outputs: rnaseq_runs_table.tsv, rnaseq_qc.png (600 dpi, 170 mm).
"""
import argparse
import csv
import json
import os
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

p = argparse.ArgumentParser()
p.add_argument("--samples", required=True)
p.add_argument("--mapping", required=True)
p.add_argument("--share", required=True)
p.add_argument("--rpvg-dir", required=True)
p.add_argument("--linear-dir", required=True, help="results_wf/linear: <ref>/logs/<run>.Log.final.out, <ref>/counts/<run>.txt.summary")
p.add_argument("--libtype-dir", default="", help="results_wf/libtype: Salmon on the first "
               "config[libtype_reads] read pairs of each run against the whole pantranscriptome. Reported as "
               "salmon_libtype_subsample_% for the record and never plotted: it is neither the whole run nor "
               "the reference the other rates of the figure use.")
p.add_argument("--salmon-dir", default="", help="results_wf/extra/salmon_parents: the parental Salmon quantification on the default "
               "index. Its percent_mapped is the plotted salmon_assigned_%. Tables 7, 8 and S2 use the "
               "--keepDuplicates indexes of keepdup_parents.smk; percent_mapped differs by at most "
               "0.0002 point between the two, so this figure was not regenerated.")
p.add_argument("--out", default=".")
p.add_argument("--ena", action="store_true")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
})
GENOMES = {"CITMAJ": ("C. maxima", "#c9d94a"), "CITRE": ("C. reticulata", "#f08a1c"),
           "CITME": ("C. medica", "#f2cf1d"), "CITMI": ("C. micrantha", "#6f9a2c"),
           "CITAUS": ("C. australis", "#3f7a3a"), "CITAS": ("C. australasica", "#5b3a5e")}
GROUPS = [  # group in genome_share.tsv / samples.tsv, label
    ("PRJNA796621", "Pummelo Majiayou"), ("PRJNA755969_fingerlime", "Finger lime (PRJNA755969)"),
    ("PRJEB94133_father_fingerlime", "Finger lime (PRJEB94133)"), ("PRJEB94133_mother_Fortune", "Mandarin Fortune"),
    ("PRJNA755969_valencia", "Sweet orange Valencia"), ("PRJEB94133_hybrid", "Fortune × finger lime"),
    ("PRJNA1219116", "Pummelo × finger lime"), ("PRJNA1245434", "Clementine × C. australis"),
]

samples = pd.read_csv(a.samples, sep="\t", dtype=str)
mapping = pd.read_csv(a.mapping, sep="\t", dtype={"run": str})
share = pd.read_csv(a.share, sep="\t", dtype={"run": str})
# the simulated runs share this summary file; this table and figure document the public runs only
_sim = share["project"].astype(str).str.startswith("SIM")
if _sim.any():
    print(f"excluded from the table and the figure: {_sim.sum()} simulated runs "
          f"({', '.join(sorted(set(share.loc[_sim, 'run'])))})")
share = share[~_sim].reset_index(drop=True)
lincol = [c for c in mapping.columns if c.startswith("linear_")]
mapping["linear_mapped_%"] = mapping[lincol].bfill(axis=1).iloc[:, 0] if lincol else np.nan
mapping["linear_reference"] = mapping[lincol].notna().apply(
    lambda r: ",".join(c.replace("linear_", "").replace("_mapped_%", "") for c in lincol if r[c]), axis=1) \
    if lincol else ""

# Unknown share of rpvg read counts
unk = {}
for run in share["run"].unique():
    f = os.path.join(a.rpvg_dir, f"{run}.rpvg_transcripts.txt")
    if not os.path.exists(f):
        continue
    tot = un = 0.0
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n = float(r["ReadCount"])
            tot += n
            if r["Name"] in ("", "Unknown"):
                un += n
    unk[run] = (tot, un)

pcols = [f"{g}_%" for g in GENOMES]
tab = share[["project", "group", "role", "run"] + pcols].merge(
    mapping[["run", "graph_mapped_%", "linear_mapped_%", "linear_reference"]], on="run", how="left")
import glob


def star_pairs(run):
    f = glob.glob(os.path.join(a.linear_dir, "*", "logs", f"{run}.Log.final.out"))
    for line in open(f[0]) if f else []:
        if "Number of input reads" in line:
            return float(line.split("|")[1])
    return np.nan


def fc_assigned(run, refs):
    # fragments assigned to a gene by featureCounts on the run's own linear reference: the sum of its
    # (fractional, -M --fraction) counts. The .summary file counts every alignment of a multi-mapped
    # fragment, so on two combined parental genomes it can exceed the number of read pairs.
    cands = glob.glob(os.path.join(a.linear_dir, "*", "counts", f"{run}.txt"))
    pick = [c for c in cands if c.split(os.sep)[-3] == "+".join(refs)] or \
           [c for c in cands if c.split(os.sep)[-3] in refs] or cands
    if not pick:
        return np.nan
    tot = 0.0
    with open(pick[0]) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            tot += float(line.rstrip("\n").split("\t")[-1])
    return tot


tab["input_pairs"] = tab["run"].map(star_pairs)
tab["rpvg_total"] = tab["run"].map(lambda r: unk.get(r, (np.nan, np.nan))[0])
tab["rpvg_unknown"] = tab["run"].map(lambda r: unk.get(r, (np.nan, np.nan))[1])
tab["rpvg_assigned"] = tab["rpvg_total"] - tab["rpvg_unknown"]
# with mpmap --agglomerate-alns the total reported by rpvg equals the number of read pairs, checked
# run by run in the table printed below; the assignment rate is given against the read pairs in the
# FASTQ, as for featureCounts. Without -a the total counted one unit per alignment instead.
tab["graph_assigned_%"] = 100 * tab["rpvg_assigned"] / tab["input_pairs"]
tab["featurecounts_assigned"] = [fc_assigned(r, str(ref).split("+"))
                                 for r, ref in zip(tab["run"], tab["linear_reference"])]
tab["linear_assigned_%"] = 100 * tab["featurecounts_assigned"] / tab["input_pairs"]


def salmon_assigned(run, refs):
    # Fragments assigned to a transcript by the Salmon quantification compared in this paper:
    # percent_mapped of the WHOLE run, on the run's own parental transcriptomes, picked as in
    # fc_assigned. Comparable with graph_assigned_% and linear_assigned_%, which are also whole-run
    # rates against the same reference.
    if not a.salmon_dir:
        return np.nan
    cands = glob.glob(os.path.join(a.salmon_dir, "*", "quant", run, "aux_info", "meta_info.json"))
    pick = [c for c in cands if c.split(os.sep)[-5] == "+".join(refs)] or \
           [c for c in cands if c.split(os.sep)[-5] in refs] or cands
    if not pick:
        return np.nan
    with open(pick[0]) as fh:
        return float(json.load(fh)["percent_mapped"])


def salmon_libtype_rate(run):
    # The library-type run only: the first config[libtype_reads] read pairs, against the whole
    # pantranscriptome. Kept in the table for the record, never plotted (see --libtype-dir).
    f = os.path.join(a.libtype_dir, run, "logs", "salmon_quant.log")
    if not a.libtype_dir or not os.path.exists(f):
        return np.nan
    rate = np.nan
    for line in open(f):
        if "Mapping rate" in line:
            rate = float(line.rsplit("=", 1)[1].strip().rstrip("%"))
    return rate


tab["salmon_assigned_%"] = [salmon_assigned(r, str(ref).split("+"))
                            for r, ref in zip(tab["run"], tab["linear_reference"])]
tab["salmon_libtype_subsample_%"] = tab["run"].map(salmon_libtype_rate)
keep = [c for c in ("run", "sample_title", "fastq_2") if c in samples.columns]
tab = tab.merge(samples[keep], on="run", how="left")
if "fastq_2" in tab.columns:
    tab["layout"] = np.where(tab["fastq_2"].fillna("") != "", "paired", "single")
    tab = tab.drop(columns="fastq_2")

if a.ena:
    fields = "run_accession,sample_title,scientific_name,library_layout,library_strategy,instrument_model,study_title"
    rows = []
    for run in tab["run"]:
        url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&format=json"
               f"&accession={run}&fields={fields}")
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                rows += json.loads(r.read().decode())
        except Exception as e:  # keep going without metadata
            print("ENA failed for", run, type(e).__name__)
    if rows:
        ena = pd.DataFrame(rows).rename(columns={"run_accession": "run"})
        ena = ena.add_prefix("ENA_").rename(columns={"ENA_run": "run"})
        tab = tab.merge(ena, on="run", how="left")

label = dict(GROUPS)
tab["group_label"] = tab["group"].map(label).fillna(tab["group"])
order = {g: i for i, (g, _) in enumerate(GROUPS)}
tab["_o"] = tab["group"].map(order).fillna(99)
tab = tab.sort_values(["_o", "run"]).drop(columns="_o")
tab["tissue"] = ""            # to fill from the original publications
tab["publication"] = ""
tab.to_csv(os.path.join(a.out, "rnaseq_runs_table.tsv"), sep="\t", index=False, float_format="%.2f")

# ---- figure: a mapping rates, b Unknown, c reads per genome, one row per run
runs = tab.reset_index(drop=True)
n = len(runs)
y = np.arange(n)
fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(170 * MM, max(60, 3.4 * n + 18) * MM), sharey=True,
                                    gridspec_kw={"width_ratios": [1.0, 1.0, 1.5], "wspace": 0.16})
axA.hlines(y, runs["graph_mapped_%"], runs["linear_mapped_%"], color="#d8cfb8", lw=1.0, zorder=1)
axA.scatter(runs["linear_mapped_%"], y, s=10, color="#7a4a10", zorder=2, label="Linear reference")
axA.scatter(runs["graph_mapped_%"], y, s=10, facecolor="white", edgecolor="#e07b16", lw=1.0, zorder=3,
            label="Pantranscriptome")
axA.set_xlabel("Reads aligned (%)")
axA.set_xlim(75, 100)
axA.set_xticks([80, 90, 100])
axB.hlines(y, runs["graph_assigned_%"], runs["linear_assigned_%"], color="#d8cfb8", lw=1.0, zorder=1)
axB.scatter(runs["linear_assigned_%"], y, s=10, color="#7a4a10", zorder=2)
axB.scatter(runs["graph_assigned_%"], y, s=10, facecolor="white", edgecolor="#e07b16", lw=1.0, zorder=3)
if runs["salmon_assigned_%"].notna().any():
    axB.scatter(runs["salmon_assigned_%"], y, s=9, marker="D", color="#9a8f7a", zorder=2,
                label="Salmon on reference-matched transcriptomes")
axB.set_xlim(0, 100)
axB.set_xticks([0, 50, 100])
from matplotlib.lines import Line2D
hand = [Line2D([], [], marker="o", ls="", color="#7a4a10", ms=4, label="Linear reference"),
        Line2D([], [], marker="o", ls="", mfc="white", mec="#e07b16", mew=1.0, ms=4, label="Pantranscriptome (graph)")]
if runs["salmon_assigned_%"].notna().any():
    hand.append(Line2D([], [], marker="D", ls="", color="#9a8f7a", ms=3.5, label="Salmon on reference-matched transcriptomes (b only)"))
fig.subplots_adjust(top=0.95)
fig.legend(handles=hand, loc="upper left", bbox_to_anchor=(0.12, 0.035), ncol=3, handletextpad=0.2,
           columnspacing=1.0, frameon=False)
axB.set_xlabel("Assigned read pairs (%)")
left = np.zeros(n)
for g, (sp, col) in GENOMES.items():
    v = runs[f"{g}_%"].fillna(0).values
    axC.barh(y, v, left=left, color=col, height=0.7, lw=0)
    left += v
axC.set_xlim(0, 100)
axC.set_xticks([0, 25, 50, 75, 100])
axC.set_xlabel("Assigned read pairs per genome (%)")
axC.legend(handles=[Patch(facecolor=c, label=f"{g}") for g, (s, c) in GENOMES.items()], loc="lower left",
           bbox_to_anchor=(-0.02, 0.997), ncol=6, handlelength=0.9, handletextpad=0.3, columnspacing=0.6)
axA.set_yticks(y)
axA.set_yticklabels(runs["run"], fontsize=5.5)
axA.set_ylim(n - 0.5, -0.5)
# group separators and labels
prev = None
for i, g in enumerate(runs["group_label"]):
    if g != prev:
        for ax in (axA, axB, axC):
            if i:
                ax.axhline(i - 0.5, color="#8a7a5a", lw=0.5)
        j = i + (runs["group_label"] == g).sum() / 2 - 0.5
        axC.text(101.5, j, g.replace("C. australis", "$\\it{C.~australis}$"), va="center", fontsize=6.5, color="#3a2a10")
        prev = g
for ax, l, t in zip((axA, axB, axC), "abc", ("Mapping", "Assignment", "Genome distribution")):
    ax.text(-0.02 if ax is not axA else -0.47, 1.034, l, transform=ax.transAxes, fontweight="bold", fontsize=8,
            va="bottom", ha="right")
    ax.text(0.5, 1.034, t, transform=ax.transAxes, fontsize=7.5, va="bottom", ha="center")
fig.savefig(os.path.join(a.out, "rnaseq_qc.png"))
print(tab[["group_label", "run", "input_pairs", "rpvg_total", "graph_mapped_%", "linear_mapped_%", "graph_assigned_%", "linear_assigned_%", "salmon_assigned_%", "salmon_libtype_subsample_%"]].to_string(index=False, float_format="%.1f"))
print("written:", os.path.join(a.out, "rnaseq_runs_table.tsv"), os.path.join(a.out, "rnaseq_qc.png"))
