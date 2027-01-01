# Changes to the RNA-seq quantification, December 2026

Two settings of the graph mapping step were wrong in the workflow as first published here
(commit `5dd144c`). Both were found by comparing this workflow line by line with the published
code of the Human Pangenome RNA-seq analyses and of Cochetel et al. on grapevine, after a review
pointed out that the two differ from ours. Correcting them changes the conclusion of the technical
validation, so every figure of the benchmark was recomputed. This file records what changed, what
was measured, and what is still open, so that the comparison with the earlier version can be
checked.

## The two defects

**1. `vg mpmap` was not combining the alternative alignments of a read pair.**
In RNA mode mpmap reports up to ten multipath alignments per read (`-M/--max-multimaps`, default
10) and rpvg treats each of them as a separate observation. On one simulated replicate of 2,000,000
read pairs, mpmap emitted 2,717,561 multipath alignments, 1.36 per pair, and the total `ReadCount`
that rpvg reported was exactly 2,717,561: its unit was the alignment, not the read pair. Any share
computed against the read pairs of the FASTQ files was therefore not a share of pairs, and the
library size used for CPM was wrong. With `-a/--agglomerate-alns` mpmap emits exactly one multipath
alignment per pair, and rpvg's total equals the number of pairs (1.000 of the input pairs in all 45
runs, simulated and public).

**2. The GCSA index was built from a pruned graph with the transcripts removed.**
`vg prune` with its default mode (`-P`) prunes the complex regions and, as its own help says,
removes the embedded paths. `vg paths -L` returns no path at all for `citrus6.pg`: the 163,438
transcripts of this spliced graph live in the GBWT, so `-r/--restore-paths` restores nothing here
and `-u/--unfold-paths` with the GBWT is the mode that puts them back. Unfolding 170,188 paths
raises the graph from 3,936,746 nodes, the count of the spliced graph (vg stats -z), to 4,551,146, 16 % more, so the index rebuild is
affordable.

Both are now set in the workflow: `mpmap_extra: "-a"` in `config/config.yaml`, and
`vg prune -u -g <gbwt> -m <mapping>` followed by `vg index -g ... -f <mapping>` in
`rule mpmap_index`.

## What they change

Accuracy of the graph on the two simulated hybrids, with the settings added one at a time. The
other three references in Tables 7 and 8 are unchanged and were verified cell by cell.

Its two Salmon columns are the campaign on the default `salmon index`, since superseded by
`--keepDuplicates` (below). Read against the published Tables 7 and 8 they differ at the
six-transcriptome reference: 99.4 % against 99.7 % of loci within 2-fold and 41 against 60 falsely
expressed loci on the first simulation, 2,028 against 2,055 falsely expressed loci on the second.
The graph and linear columns are identical in both campaigns.

| Measure | default | `-a` | `-a` + `-u` | linear | Salmon, 6 transcript sets |
|---|---|---|---|---|---|
| **Parents among the six genomes (Table 7)** | | | | | |
| Read pairs assigned (%) | 91.4 | 98.6 | **99.9** | 98.4 | 100.0 |
| Spearman with the truth | 0.934 | 0.961 | **0.995** | 0.938 | 0.994 |
| Loci within 2-fold (%) | 92.9 | 98.6 | **99.8** | 97.8 | 99.4 |
| Multi-copy orthogroups within 2-fold (%) | 84.7 | 96.8 | **99.4** | 95.4 | 98.6 |
| Falsely expressed loci | 383 | 564 | **85** | 856 | 41 |
| **Parents absent from the graph (Table 8)** | | | | | |
| Read pairs assigned (%) | 89.2 | 95.4 | **95.8** | 98.9 | 99.8 |
| Spearman with the truth | 0.858 | 0.843 | **0.858** | 0.911 | 0.861 |
| Loci within 2-fold (%) | 88.5 | 91.9 | **92.4** | 95.0 | 94.5 |
| Multi-copy orthogroups within 2-fold (%) | 73.0 | 80.0 | **81.5** | 87.5 | 85.4 |
| Falsely expressed loci | 1,155 | 2,015 | **1,696** | 1,105 | 2,028 |

The conclusion of the technical validation reverses for the first simulation and holds for the
second: the graph is the most accurate reference tested when the ancestry of the sample is
represented in it, and a transcript-based reference of the parental species is more accurate when
the actual accessions are not. The earlier version of this benchmark recommended Salmon in both
cases, on the basis of a graph run with the default settings.

**On real data the gain is much smaller.** rpvg assigns 34.0–58.2 % of the read pairs of the 39
public runs (50.7–54.4 % for Majiayou), against 68–88 % for featureCounts and 52–69 % for Salmon on
the transcript sequences. mpmap aligns 83–91 % of the pairs, so about half of the aligned pairs do
not lie along any annotated transcript. The simulated reads are drawn from the transcript sequences
of the pantranscriptome itself, with 0.2 % substitutions and no indel, which is why they reach
99.9 %: Table 7 is the accuracy of each method in its most favourable case, and the first
simulation is in part circular now that the index holds the transcript paths the reads were drawn
from. The honest test of the index change is the second simulation, where it is worth half a point.

## Checks run

- **Where the reads were lost.** On one replicate, mpmap aligned 1,999,936 of 2,000,000 pairs
  (99.997 %); only 64 had no aligned subpath. The loss was therefore in rpvg, not in the index, and
  the first defect was found from that (`workflow/scripts/count_gamp_reads.py`, `workflow/probe.smk`).
- **The haplotype-transcripts model of rpvg.** Every transcript of this pantranscriptome belongs to
  one genome, so the model has no alternative haplotype to choose between: none of the 73,564
  haplotype combinations it considered paired two different transcripts
  (`workflow/hapmode.smk`, `workflow/scripts/hap_summary.py`).
- **Salmon's de-duplication.** `salmon index` drops 1,960 transcripts identical to another one from
  the six-genome index; 1,592 of those pairs span two genomes. 1,446 pairs sit in one locus of the
  cross-genome table, so their counts are unaffected, and 514 do not — 359 of them tandem copies
  within one genome and 155 between genomes (`workflow/scripts/duplicate_loci.py`). Rebuilt with
  `--keepDuplicates`, the six-transcriptome reference rises from 99.4 % to 99.7 % of loci within
  2-fold on the first simulation and from 98.6 % to 99.3 % on multi-copy orthogroups. On the second
  its loci within 2-fold are unchanged at 94.5 %, while its falsely expressed loci rise from 2,028
  to 2,055 and its Spearman falls from 0.861 to 0.860 (`workflow/keepdup.smk`). Rebuilt the same
  way, the two parental transcriptomes rise from 99.5 % to 99.7 % on the first simulation and from
  96.2 % to 96.3 % on the second (`workflow/keepdup_parents.smk`).
- **Count conservation.** Every transcript reported by rpvg is in the pantranscriptome table, in all
  45 runs, and the locus matrix keeps rpvg's assigned total.
- **Cross-check of the tables.** The accuracy tables of the final pipeline were produced twice, by
  the main workflow and by `workflow/probe_index.smk`, and agree on all 27 rows of both tables.
- **`--keepDuplicates` adopted.** Both Salmon indexes of the benchmark are built with it: the
  six-transcriptome one by `workflow/keepdup.smk`, the two parental ones by
  `workflow/keepdup_parents.smk`. Every reference of Tables 7, 8 and S2 therefore holds all 163,438
  transcripts, as the graph does. The published tables are those of
  `results_wf/extra/keepdup/parents`. The parental Salmon column of Supplementary Table S1 and
  Figure 4 (formerly Supplementary Figure S3) is the one exception and stays on the default index; percent_mapped
  differs there by at most 0.0002 point over the 45 runs.

## Open

- Whether `vg autoindex --workflow mpmap` gives the same index as `vg prune -u`, and whether
  `-M/--max-multimaps` should be tuned. Neither was tested.
- The Spearman correlation obtained with graph links only, before the orthogroup join, is not
  reproducible from the workflow outputs: `rule locus_table` writes a gene-to-locus table for the
  graph-only variant but no matching locus-information file, which `compare.py` needs. The
  qualitative statement is kept, with the number removed.
- The simulations use a uniform substitution rate and no indel, and no reads outside annotated
  transcripts. A simulator with a learned error profile (`vg sim`) was not used.

## Figures redrawn, January 2027

The figures of the paper are now drawn by one command, `scripts_paper/run_figures.sh`, as PNG (600 dpi)
and vector PDF. Figures 1, 2 and 3 come from `make_paper_figures.py`, which replaces
`make_figures.py`, `make_figure_fruit.py`, `make_figure_workflow.py` and `assemble_figure1.py`. In Figure 5
the loci are drawn in random order (fixed seed) instead of one class over the other. No value changed: the
loci, correlations and percentages printed by the scripts are those of the previous figures.

Second revision, same month:

- The paper has seven figures and no supplementary figure. Supplementary Figure S3 is now Figure 4, the
  former Figures 4 and 5 are Figures 5 and 6, and Figure 7 is new: accuracy on the two simulated hybrids
  (`make_figure_simulations.py`, which reads the accuracy tables behind Tables 7 and 8).
- The two GO figures (S1 and S2) were removed with their code. The analysis is unchanged:
  `go_enrichment.py` still writes `go_enriched_summary.tsv`.
- Figure 5: the dashed lines are the limits of the 2-fold criterion of `compare.py`, pseudocount included,
  instead of an exact 2-fold ratio, and the copy-number classes are named as they are computed (at most
  one copy per genome, multiple copies in at least one genome).
- Figure 1: the simulated reads go through the same quantification step as the public ones. Labels were
  made more precise in Figures 2, 3, 4 and 6. No value changed.
