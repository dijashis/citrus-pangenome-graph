# Citrus graph pangenome and pantranscriptome

Snakemake workflow and scripts of the data paper *A graph pangenome and pantranscriptome with
cross-genome gene loci for citrus and Australian limes* (Diop et al., in preparation).

The workflow builds, from six chromosome-scale assemblies, a Minigraph-Cactus pangenome graph,
its pantranscriptome and a cross-genome locus table. It checks the graph and validates the
pantranscriptome on public RNA-seq and on two simulated hybrids, against linear references.
The results, tables and figures of the paper come from this repository and the files of `config/`,
except the gene annotations and the Mash distances, which were made beforehand.

| Code | Species | Accession | Assembly |
|---|---|---|---|
| CITMAJ | *C. maxima* 'Majiayou' (graph reference) | high-citric-acid accession | Lu et al. 2022 |
| CITRE | *C. reticulata* 'Cleopatra' mandarin | | Droc et al. 2026 |
| CITME | *C. medica* 'Corsican' citron | | Droc et al. 2026 |
| CITMI | *C. micrantha* | | Droc et al. 2026 |
| CITAUS | *C. australis* | | Nakandala et al. 2023 |
| CITAS | *C. australasica* (interspecific accession, part *C. australis*) | SRA 1002 | Hufnagel et al. 2026 |

All six genomes were re-annotated with one EuGene pipeline. Assemblies and annotations are
available from the [Citrus Genome Hub](https://citrus-genome-hub.southgreen.fr).

## What the workflow does

| Part | Tools | Main outputs (`results_wf/`) |
|---|---|---|
| Graph | Minigraph-Cactus 3.3.0, reference CITMAJ: FULL graph (no clipping) and CLIP graph (unaligned stretches > 10 kb removed) | `graph/minigraph_cactus/` (GFA, GBZ, HAL, VCF, Giraffe indexes) |
| Graph statistics and checks | vg, halStats, RepeatMasker, minimap2 | `graph/stats/` |
| Pantranscriptome | vg rna on the FULL graph, vg mpmap indexes | `pantranscriptome/` |
| Gene content | BUSCO 5.5.0, OrthoFinder 3.1.0 | `orthology/` |
| Cross-genome loci | genes sharing >= 30 % of graph bases, joined through one-to-one orthogroups | `loci/` |
| RNA-seq validation | Salmon (library type), vg mpmap + rpvg (graph), STAR + featureCounts (linear) | `matrices/`, `compare/`, `summary/` |
| Benchmark (`workflow/extra.smk`) | two simulated hybrids, Salmon on parental transcriptomes, locus threshold 20 / 50 %, copy-number checks | `extra/` |

Mash distances between the candidate assemblies were computed before this workflow, to choose
the reference and the order in which the genomes are added; the workflow does not reproduce them.

## Repository

| Path | Content |
|---|---|
| `workflow/Snakefile` | main workflow |
| `workflow/extra.smk` | benchmark of the paper (reuses the rules and outputs of the main workflow) |
| `workflow/scripts/` | scripts called by the rules (`common.py`: shared functions) |
| `workflow/profiles/slurm/` | SLURM settings of the CIRAD cluster (edit partition and account for another cluster) |
| `config/config.yaml: cactus_workdir` | scratch folder of the Cactus jobstore on our cluster: set it to a large scratch folder of yours |
| `config/config.yaml` | graph parameters, tools, thresholds, linear reference of each RNA-seq group, environment modules |
| `config/genomes.tsv` | one row per genome: code, species, chromosome FASTA, GFF3 (first row = graph reference) |
| `config/samples.tsv` | one row per RNA-seq run: project, group, role, run, sample title, FASTQ paths |
| `scripts_paper/` | analyses and figures run after the workflow (gene classes, GO enrichment, figures, run table) |

## Requirements

- Snakemake 9 (tested with 9.27.2) and its SLURM executor plugin
- Singularity, with the Cactus image `cactus_v3.3.0.sif` in `containers/` (provides vg)
- rpvg 1.0 (path in `config.yaml`)
- STAR 2.7.11a, Subread 2.0.6 (featureCounts), Salmon 1.10.3, gffread 0.12.7, samtools, BUSCO 5.5.0
  and the `eudicots_odb10` lineage, OrthoFinder 3.1.0, RepeatMasker 4.1.2-p1, minimap2 2.31,
  loaded as environment modules (names in `config.yaml`)
- Python 3 with matplotlib, numpy and pandas for `scripts_paper/`

The graph takes about 4 hours (25 cores, 300 GB of memory); the whole workflow about a day.

## Inputs

- **Genomes**: the nine chromosomes of each assembly (FASTA) and its GFF3, paths in `config/genomes.tsv`.
  The MD5 checksums of the files used for the paper are in `config/genomes.md5`.
- **RNA-seq**: 39 public paired-end runs of ENA/SRA projects PRJNA796621, PRJNA755969, PRJEB94133,
  PRJNA1219116 and PRJNA1245434, listed in `config/samples.tsv`. The FASTQ paths there are those of
  our cluster (`data/rnaseq_validation/<project>/`); `workflow/scripts/download_rnaseq_project.sh`
  downloads the runs of one ENA project into that layout (see the top of the script for its usage).
- **Repeats**: the Citrus repeat library of Giraud et al. 2025 (path in `config.yaml`).

## Run

From the project folder (the folder that holds `config/` and `workflow/`):

```bash
# main workflow
snakemake --profile workflow/profiles/slurm -n     # dry run
snakemake --profile workflow/profiles/slurm        # run (inside screen or tmux)

# benchmark of the paper, after the main workflow
snakemake -s workflow/extra.smk --profile workflow/profiles/slurm \
  --config samples=config/samples_with_sim.tsv --rerun-triggers mtime

# then Salmon with --keepDuplicates: Salmon columns of Tables 7 and 8, Table S2, Figure 7
snakemake -s workflow/keepdup.smk --profile workflow/profiles/slurm \
  --config samples=config/samples_with_sim.tsv --rerun-triggers mtime -- kd_all
snakemake -s workflow/keepdup_parents.smk --profile workflow/profiles/slurm \
  --config samples=config/samples_with_sim.tsv --rerun-triggers mtime -- kdp_all
# and the reads per genome of Salmon on the six transcriptomes, public runs
snakemake -s workflow/keepdup_real.smk --profile workflow/profiles/slurm \
  --config samples=config/samples_with_sim.tsv --rerun-triggers mtime -- kdr_all
```

`extra.smk` writes `config/samples_with_sim.tsv` (the runs of `samples.tsv` plus the simulated runs)
and simulates three replicates of 2 million read pairs of a pummelo x finger lime hybrid with a fixed
seed, so its results can be reproduced exactly.

## From outputs to the paper

| Paper | File or script |
|---|---|
| Table 3 (nodes by number of genomes) | `results_wf/graph/stats/node_sharing*.tsv` |
| Table 4 (genes, BUSCO) | `results_wf/orthology/busco_summary.tsv` |
| Table 5 (loci) | `results_wf/loci/locus_summary.tsv`, `locus_summary_graph.tsv` |
| Table 6 (graph vs linear) | `results_wf/summary/comparisons.tsv` |
| Tables 7 and 8, graph and linear columns | `results_wf/extra/simulation/accuracy/accuracy.tsv`, `results_wf/extra/sim_external/accuracy/accuracy_external.tsv` |
| Tables 7 and 8, Salmon columns as published (--keepDuplicates) | `results_wf/extra/keepdup/accuracy/<group>/accuracy.tsv` (six transcriptomes), `results_wf/extra/keepdup/parents/accuracy/<group>/accuracy.tsv` (parental) |
| Locus threshold 20 / 30 / 50 % | `results_wf/extra/threshold/threshold_summary.tsv` |
| Loci higher on the linear reference, by copy class and number of genomes (Figure 5 text) | `scripts_paper/multicopy_test.py` (command below) |
| Copy-number classes of the reference genes (one copy, tandem, dispersed) | `results_wf/extra/copy_number_check.txt` |
| Why CITMAJ has extra copies (protein length, split genes, dispersed copies) | `workflow/scripts/copy_number_detail.py` (command below) |
| Transcripts in sequence removed by clipping (Methods: why the pantranscriptome is on the FULL graph) | `scripts_paper/clipped_transcripts.py` (command below); `results_wf/graph/qc/clipped_transcripts.tsv` |
| Loci expressed on one method only, by expression level | `workflow/scripts/missed_loci.py` (command below) |
| Table S1 (runs) | `scripts_paper/make_rnaseq_qc.py` |
| Table S2 (Salmon on parental transcriptomes) | `results_wf/extra/keepdup/parents/salmon_vs_linear.tsv` |
| All figures (PNG at 600 dpi and vector PDF, in `results_wf/figures_paper/`) | `scripts_paper/run_figures.sh` (command below) |
| Figures 1, 2 and 3 (workflow, graph, gene classes) | `scripts_paper/make_paper_figures.py`, from `gene_classes.py` for 3 |
| Figure 4 (mapping and assignment per run) | `scripts_paper/make_rnaseq_qc.py` |
| Figure 5 (graph vs linear) | `scripts_paper/make_figure_scatter.py` |
| Figure 6 (reads per genome) | `scripts_paper/make_graph_figures.py` |
| Figure 7 (accuracy on the two simulated hybrids) | `scripts_paper/make_figure_simulations.py`, from the accuracy tables above |
| GO terms enriched in each gene class (`go_enriched_summary.tsv`, no figure) | `scripts_paper/go_enrichment.py` |

Figures, from the folder that holds `results_wf/` (fonts: Liberation Sans, in `scripts_paper/fonts/`
under the SIL Open Font License):

```bash
# gene classes, needed by Figure 3
OGD=$(dirname $(find results_wf/orthology/orthofinder -path "*Orthogroups/Orthogroups.tsv" | head -1))
python3 scripts_paper/gene_classes.py $OGD/Orthogroups.tsv $OGD/Orthogroups_UnassignedGenes.tsv \
  results_wf/orthology/gene_classes $(for g in CITMAJ CITRE CITME CITMI CITAUS CITAS; do echo $g=inputs/gff/$g.gff3; done)

# the seven figures
bash scripts_paper/run_figures.sh
```

Each script in `scripts_paper/` gives its usage and inputs at the top of the file. The four checks
that no rule runs, from the project folder after the workflow:

```bash
OG=$(find results_wf/orthology/orthofinder -path "*Orthogroups/Orthogroups.tsv" | head -1)
GFF="CITMAJ=inputs/gff/CITMAJ.gff3 CITRE=inputs/gff/CITRE.gff3 CITME=inputs/gff/CITME.gff3 \
     CITMI=inputs/gff/CITMI.gff3 CITAUS=inputs/gff/CITAUS.gff3 CITAS=inputs/gff/CITAS.gff3"

# loci higher on the linear reference by copy class and number of genomes (Majiayou)
python3 scripts_paper/multicopy_test.py results_wf/compare/PRJNA796621/CITMAJ/loci_comparison.tsv \
  CITMAJ_genes inputs/gff/CITMAJ.gff3 $OG $(dirname $OG)/Orthogroups.GeneCount.tsv

# extra copies: protein length, split-gene candidates, dispersed copies, for each genome
python3 workflow/scripts/copy_number_detail.py --orthogroups $OG \
  --proteomes results_wf/orthology/orthofinder_input --out results_wf/extra/copy_number_detail.txt $GFF

# loci expressed on one method only, by mean CPM
python3 workflow/scripts/missed_loci.py \
  Majiayou=results_wf/compare/PRJNA796621/CITMAJ/loci_comparison.tsv \
  Fingerlime=results_wf/compare/PRJEB94133_father_fingerlime/CITAS/loci_comparison.tsv \
  PummeloxFL=results_wf/compare/PRJNA1219116/CITMAJ+CITAS/loci_comparison.tsv

# transcripts whose exons lie in sequence removed by the clip phase, per genome
mkdir -p /tmp/clipbeds && tar -xzf results_wf/graph/minigraph_cactus/citrus6.stats/clipped.beds.tar.gz -C /tmp/clipbeds
python3 scripts_paper/clipped_transcripts.py --beds /tmp/clipbeds/clipped.beds --out results_wf/graph/qc/clipped_transcripts.tsv $GFF
```

## Updating

- **New annotations**: change the `gff` column of `genomes.tsv` and rerun; the graph is kept, the
  pantranscriptome, loci, orthology and RNA-seq steps are redone.
- **New genome**: add a row to `genomes.tsv` and its code to `graph: order` in `config.yaml`; everything is redone.
- **New RNA-seq**: add rows to `samples.tsv` (column `group` when a project holds several kinds of
  samples) and the group's reference to `linear_refs` in `config.yaml`.

Rebuilding the graph from the same inputs gives a graph identical to within 0.001 % of its nodes:
some alignment steps of Cactus run in parallel and are not strictly deterministic.

## Data

The graphs, pantranscriptome, annotations, locus tables, count matrices and variant calls are
deposited in [repository] under DOI [DOI].

## Citation

If you use this workflow or its data, please cite the data paper (reference to be added on publication).

## License

MIT (see `LICENSE`).

### Extra analyses

`workflow/extra.smk` also runs Salmon on the transcripts of all six genomes, on the simulated hybrids and on the public runs. The shares given in the paper come from the --keepDuplicates index (`results_wf/extra/keepdup/salmon_six/genome_share_salmon6_vs_graph.tsv`), produced by the kdr_all target of workflow/keepdup_real.smk; the default-index table of the same name under `results_wf/extra/salmon_six/` differs from it by up to 1.1 points. It also writes the status of each cross-genome locus (`results_wf/extra/locus_status/locus_status.tsv`): simple 1:1, joined 1:1, several genes, gene family (one gene per genome or one genome), one genome without orthogroup, other. On the simulation, `accuracy.tsv` adds the accuracy per replicate, on raw counts and by expression level.

### Second simulated hybrid (accessions absent from the graph)

Put the clementine v1.0 genome (GCA_000493195.1) at `inputs/external/mandarin.fa` and *C. australasica* 'Rainbow' haplotype 1 (GWH GWHDUEL00000000) at `inputs/external/fingerlime.fa`, uncompressed. `workflow/extra.smk` then lifts the CITRE and CITAS genes onto them (Liftoff 1.6.3), simulates a clementine x finger lime hybrid (group `SIMX_mandarin_x_fingerlime`) and writes `results_wf/extra/sim_external/accuracy/accuracy_external.tsv` and the Liftoff summaries (transfer per chromosome and copy class, divergence of the lifted genes).
