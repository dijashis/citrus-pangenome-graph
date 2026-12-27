# Review point: salmon index silently drops identical transcripts, the graph keeps them all.
#
# Measured on the six-genome index: 1,960 duplicate clusters, of which 1,592 (81.2 %) hold
# transcripts from two different genomes. For each of those, salmon keeps one sequence and drops the
# other, so the dropped transcript gets no estimate at all, while vg rna gives every transcript its
# own path in the pantranscriptome and rpvg quantifies them all. The "six transcriptomes (Salmon)"
# column of Tables 7 and 8 is therefore not measured on the same transcript set as the graph column.
#
# This file rebuilds that one index with --keepDuplicates, requantifies the simulated runs of both
# hybrids and runs the same accuracy script, with --salmon6 pointing at the new matrix and every
# other column unchanged. Comparing its "six transcriptomes" column with the published one says
# whether the de-duplication helped Salmon, hurt it, or changed nothing. Nothing of the main
# workflow is overwritten: the parental (two-genome) indexes are untouched, and so is the
# six-genome index itself.
#
#   snakemake -s workflow/keepdup.smk --profile workflow/profiles/slurm \
#       --config samples=config/samples_with_sim.tsv -- kd_all

include: "extra.smk"

KD = f"{EXTRA}/keepdup"
KD_GROUPS = [SIM["group"]] + ([SIMX["group"]] if SIMX_ON else [])
KD_REF = {SIM["group"]: SIM["ref"], SIMX["group"]: SIMX["ref"]}
KD_TRUTH = {SIM["group"]: f"{SIM_DIR}/reads/truth.tsv", SIMX["group"]: f"{SIMX_DIR}/reads/truth.tsv"}


rule kd_all:
    input: [f"{KD}/accuracy/{g}/accuracy.tsv" for g in KD_GROUPS]


rule kd_index:
    # rule parental_index on the six-genome transcript set, with --keepDuplicates added
    input: f"{EXTRA}/salmon_parents/{SIX}/transcripts.fa"
    output: directory(f"{KD}/index")
    threads: 8
    resources: mem_mb=32000, runtime=120
    envmodules: *M["salmon"]
    shell:
        """
        salmon index -t {input} -i {output} -p {threads} --keepDuplicates
        n=0; [ -e {output}/duplicate_clusters.tsv ] && n=$(($(wc -l < {output}/duplicate_clusters.tsv) - 1))
        echo "duplicate clusters kept in this index: $n (0 expected with --keepDuplicates)"
        """


rule kd_quant:
    # rule parental_quant, unchanged except for the index it reads
    input: idx=rules.kd_index.output, fq=lambda w: fastq(w.run)
    output: f"{KD}/quant/{{run}}/quant.sf"
    params: reads=lambda w, input: f"-1 {input.fq[0]} -2 {input.fq[1]}" if paired(w.run) else f"-r {input.fq[0]}"
    threads: 8
    resources: mem_mb=32000, runtime=240
    envmodules: *M["salmon"]
    shell: "salmon quant -i {input.idx} -l A -p {threads} {params.reads} -o $(dirname {output})"


rule kd_matrix:
    # same script and arguments as rule parental_matrix
    input: q=lambda w: [f"{KD}/quant/{r}/quant.sf" for r in runs(w.project)],
           g2l=rules.locus_table.output.g2l
    output: genes=f"{KD}/matrices/{{project}}/salmon_{SIX}_gene_counts.tsv",
            loci=f"{KD}/matrices/{{project}}/salmon_{SIX}_locus_counts.tsv"
    resources: mem_mb=16000, runtime=60
    shell: "python3 {PY}/salmon_matrix.py --quant {input.q} --g2l {input.g2l} --genes {output.genes} --loci {output.loci} {GFFS}"


rule kd_eval:
    # rule eval_simulation; only --salmon6 changes, so the other three columns reproduce the
    # published table and act as a check that nothing else moved
    input:
        truth=lambda w: KD_TRUTH[w.group], pan=rules.vg_rna.output.info,
        g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info,
        graph=f"{OUT}/matrices/{{group}}/graph_locus_counts.tsv",
        linear=lambda w: f"{OUT}/matrices/{w.group}/linear_{KD_REF[w.group]}_gene_counts.tsv",
        salmon=lambda w: f"{EXTRA}/salmon_parents/matrices/{w.group}/salmon_{KD_REF[w.group]}_gene_counts.tsv",
        salmon6=f"{KD}/matrices/{{group}}/salmon_{SIX}_gene_counts.tsv",
    output: f"{KD}/accuracy/{{group}}/accuracy.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/eval_simulation.py --truth {input.truth} --pan-info {input.pan} --g2l {input.g2l} \
            --info {input.info} --graph {input.graph} --linear {input.linear} --salmon {input.salmon} \
            --salmon6 {input.salmon6} --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv \
            --out $(dirname {output}) {GFFS}
        """
