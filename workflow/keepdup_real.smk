# Does Salmon's de-duplication change the REAL-data comparison, as it changed the simulated one?
#
# workflow/keepdup.smk rebuilt the six-genome Salmon index with --keepDuplicates and reran the two
# simulations: keeping the 1,960 duplicate clusters raises Salmon on the simulated pummelo x finger
# lime from 99.4 to 99.7 % of loci within 2-fold and from 98.6 to 99.3 % on multi-copy families, and
# changes nothing on the simulation whose parents are absent from the graph.
#
# What it did NOT redo is the real data. The statement that the graph places fewer reads than Salmon
# on the two genomes that are nobody's parent (CITME, CITMI) rests on
#   results_wf/extra/salmon_six/genome_share_salmon6_vs_graph.tsv
# which was built from the DEFAULT index, i.e. on 161,478 of the 163,438 transcripts, while the graph
# column quantifies all 163,438. This file rebuilds that one table from the --keepDuplicates index,
# on the same projects, with the same graph column read unchanged from each project's official
# genome_share.tsv, so the two tables compare line for line.
#
# Nothing is overwritten: this file only ADDS rules, under the results_wf/extra/keepdup prefix that
# keepdup.smk already owns. rule salmon_index of the main workflow (the library-type index, which
# feeds rule libtype and therefore mpmap and featureCounts) is NOT touched, so the 45 graph runs
# stay valid and no mpmap or rpvg job is re-run.
#
# Cost: salmon quant on the 39 public runs; the 6 simulated runs are already quantified by
# keepdup.smk and are reused as they are. Then one matrix per project.
#
# Always keep --rerun-triggers mtime. Check the dry run names only kd_quant, kd_matrix and
# kdr_share before launching.
#
#   snakemake -s workflow/keepdup_real.smk --profile workflow/profiles/slurm \
#       --config samples=config/samples_with_sim.tsv --rerun-triggers mtime -n -- kdr_all

include: "keepdup.smk"


rule kdr_all:
    input: f"{KD}/salmon_six/genome_share_salmon6_vs_graph.tsv"


rule kdr_share:
    # rule salmon6_share of extra.smk, reading the --keepDuplicates matrices in place of the default
    # ones. The graph column is the same file the published table used, so any difference between
    # the two tables comes from the Salmon index and from nothing else.
    input: salmon=[f"{KD}/matrices/{p}/salmon_{SIX}_gene_counts.tsv" for p in PROJECTS],
           graph=[f"{OUT}/matrices/{p}/genome_share.tsv" for p in PROJECTS]
    output: f"{KD}/salmon_six/genome_share_salmon6_vs_graph.tsv"
    run:
        rows = []
        for p, sm, gr in zip(PROJECTS, input.salmon, input.graph):
            tot = {}
            for r in csv.DictReader(open(sm), delimiter="\t"):
                g = r["Gene"].split("__", 1)[0]
                for k, v in r.items():
                    if k != "Gene":
                        tot.setdefault(k, {}).setdefault(g, 0.0)
                        tot[k][g] += float(v or 0)
            sal = {g: sum(100 * t.get(g, 0) / (sum(t.values()) or 1) for t in tot.values()) / len(tot)
                   for g in GENOMES}
            gs = {}
            for r in csv.DictReader(open(gr), delimiter="\t"):
                if r["percent"] != "NA":
                    gs.setdefault(r["run"], {})[r["genome"]] = float(r["percent"])
            gra = {g: sum(v.get(g, 0) for v in gs.values()) / max(len(gs), 1) for g in GENOMES}
            rows.append((p, sal, gra))
        with open(output[0], "w") as fh:
            fh.write("group\tmethod\t" + "\t".join(GENOMES) + "\n")
            for p, sal, gra in rows:
                fh.write(f"{p}\tSalmon, six transcriptomes (--keepDuplicates)\t"
                         + "\t".join(f"{sal[g]:.1f}" for g in GENOMES) + "\n")
                fh.write(f"{p}\tgraph (rpvg)\t"
                         + "\t".join(f"{gra[g]:.1f}" for g in GENOMES) + "\n")
