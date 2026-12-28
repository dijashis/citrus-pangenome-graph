"""Fill the tissue, condition and publication columns of Supplementary Table S1.

make_rnaseq_qc.py leaves them empty: they come from the publications and the ENA records, not
from the workflow. This joins them on the run accession and writes the completed table.

Usage, from the project folder:
  python3 add_run_metadata.py --table results_wf/figures/rnaseq_runs_table.tsv \
      --metadata RNAseq_39_runs_verified_metadata.tsv \
      --out results_wf/figures/rnaseq_runs_table.tsv

It stops if the two run sets differ, rather than writing a table with silent gaps.
"""
import argparse
import csv
import sys

p = argparse.ArgumentParser()
p.add_argument("--table", required=True)
p.add_argument("--metadata", required=True)
p.add_argument("--out", required=True)
a = p.parse_args()


def read(path):
    with open(path, newline="", encoding="utf8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd.fieldnames), list(rd)


cols, rows = read(a.table)
meta_cols, meta = read(a.metadata)
REQUIRED = ("run_accession", "tissue", "development_stage",
            "condition", "source_paper", "paper_DOI")
absent = [c for c in REQUIRED if c not in meta_cols]
if absent:
    sys.exit(f"ABORT: colonnes absentes du fichier de metadonnees : {absent}")
by_run = {r["run_accession"]: r for r in meta if r.get("run_accession")}

only_table = sorted({r["run"] for r in rows} - set(by_run))
only_meta = sorted(set(by_run) - {r["run"] for r in rows})
if only_table or only_meta:
    sys.exit(f"ABORT\n  only in the table:    {only_table}\n  only in the metadata: {only_meta}")

for c in ("tissue", "condition", "publication"):
    if c not in cols:
        cols.append(c)

for r in rows:
    m = by_run[r["run"]]
    tissue = (m.get("tissue") or "").strip()
    stage = (m.get("development_stage") or "").strip()
    r["tissue"] = f"{tissue} ({stage})" if tissue and stage and stage != "not reported" else tissue
    r["condition"] = (m.get("condition") or "").strip()
    paper = (m.get("source_paper") or "").strip()
    doi = (m.get("paper_DOI") or "").strip()
    r["publication"] = f"{paper} https://doi.org/{doi}" if paper and doi else paper

with open(a.out, "w", newline="", encoding="utf8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"written: {a.out} ({len(rows)} runs)")
