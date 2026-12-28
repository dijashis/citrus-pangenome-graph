# Both Salmon columns on the same footing: the parental indexes with --keepDuplicates.
#
# keepdup.smk and keepdup_real.smk rebuilt the SIX-transcriptome index with --keepDuplicates. The
# parental indexes were left on the default, so Tables 7 and 8 now compare a six-transcriptome column
# that holds all 163,438 transcripts with a parental column that does not. This file rebuilds the
# parental indexes the same way and redoes the three places that column appears: the accuracy tables
# of the two simulations (Tables 7 and 8) and the comparison with featureCounts on the public runs
# (Supplementary Table S2).
#
# Of the 1,960 duplicate pairs, 1,592 lie in two different genomes, so a two-genome index drops far
# fewer than the six-genome one. The point of this run is to measure how many, not to assume it.
#
# Nothing is overwritten: only new rules, under results_wf/extra/keepdup/parents. rule
# parental_index of extra.smk and rule salmon_index of the main workflow are untouched, so no mpmap
# or rpvg job is re-run. Keep --rerun-triggers mtime.
#
#   snakemake -s workflow/keepdup_parents.smk --profile workflow/profiles/slurm \
#       --config samples=config/samples_with_sim.tsv --rerun-triggers mtime -n -- kdp_all

include: "keepdup.smk"

KDP = f"{KD}/parents"


rule kdp_all:
    input:
        sim=[f"{KDP}/accuracy/{g}/accuracy.tsv" for g in KD_GROUPS],
        real=f"{KDP}/salmon_vs_linear.tsv",


rule kdp_index:
    # rule parental_index with --keepDuplicates added
    input: rules.parental_transcripts.output
    output: directory(f"{KDP}/{{ref}}/index")
    threads: 8
    resources: mem_mb=32000, runtime=120
    envmodules: *M["salmon"]
    shell:
        """
        salmon index -t {input} -i {output} -p {threads} --keepDuplicates
        n=0; [ -e {output}/duplicate_clusters.tsv ] && n=$(($(wc -l < {output}/duplicate_clusters.tsv) - 1))
        echo "{wildcards.ref}: duplicate clusters kept in this index: $n (0 expected with --keepDuplicates)"
        """


rule kdp_quant:
    # rule parental_quant, unchanged except for the index it reads
    input: idx=rules.kdp_index.output, fq=lambda w: fastq(w.run)
    output: f"{KDP}/{{ref}}/quant/{{run}}/quant.sf"
    params: reads=lambda w, input: f"-1 {input.fq[0]} -2 {input.fq[1]}" if paired(w.run) else f"-r {input.fq[0]}"
    threads: 8
    resources: mem_mb=32000, runtime=240
    envmodules: *M["salmon"]
    shell: "salmon quant -i {input.idx} -l A -p {threads} {params.reads} -o $(dirname {output})"


rule kdp_matrix:
    # rule parental_matrix, same script and arguments
    input: q=lambda w: [f"{KDP}/{w.ref}/quant/{r}/quant.sf" for r in runs(w.project)],
           g2l=rules.locus_table.output.g2l
    output: genes=f"{KDP}/matrices/{{project}}/salmon_{{ref}}_gene_counts.tsv",
            loci=f"{KDP}/matrices/{{project}}/salmon_{{ref}}_locus_counts.tsv"
    resources: mem_mb=16000, runtime=60
    shell: "python3 {PY}/salmon_matrix.py --quant {input.q} --g2l {input.g2l} --genes {output.genes} --loci {output.loci} {GFFS}"


rule kdp_eval:
    # rule kd_eval with BOTH Salmon columns from --keepDuplicates indexes: --salmon from this file,
    # --salmon6 from keepdup.smk. The graph and linear columns are the published ones and act as a
    # check that nothing else moved.
    input:
        truth=lambda w: KD_TRUTH[w.group], pan=rules.vg_rna.output.info,
        g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info,
        graph=f"{OUT}/matrices/{{group}}/graph_locus_counts.tsv",
        linear=lambda w: f"{OUT}/matrices/{w.group}/linear_{KD_REF[w.group]}_gene_counts.tsv",
        salmon=lambda w: f"{KDP}/matrices/{w.group}/salmon_{KD_REF[w.group]}_gene_counts.tsv",
        salmon6=f"{KD}/matrices/{{group}}/salmon_{SIX}_gene_counts.tsv",
    output: f"{KDP}/accuracy/{{group}}/accuracy.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/eval_simulation.py --truth {input.truth} --pan-info {input.pan} --g2l {input.g2l} \
            --info {input.info} --graph {input.graph} --linear {input.linear} --salmon {input.salmon} \
            --salmon6 {input.salmon6} --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv \
            --out $(dirname {output}) {GFFS}
        """


rule kdp_vs_linear:
    # rule parental_vs_linear, same script and arguments
    input: salmon=rules.kdp_matrix.output.loci, linear=rules.linear_matrix.output,
           g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info
    output: f"{KDP}/compare/{{project}}/{{ref}}/vs_linear/summary.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        "python3 {PY}/compare.py --graph {input.salmon} --linear {input.linear} --g2l {input.g2l} "
        "--info {input.info} --parents {wildcards.ref} --min-cpm {config[min_cpm]} --out $(dirname {output})"


rule kdp_summary:
    # rule parental_summary, for Supplementary Table S2
    input: cmp=[f"{KDP}/compare/{p}/{r}/vs_linear/summary.tsv" for p in REAL for r in REFS[p]]
    output: f"{KDP}/salmon_vs_linear.tsv"
    resources: mem_mb=8000, runtime=60
    run:
        cols, table = [], {}
        for path in input.cmp:
            col = "/".join(path.split(os.sep)[-4:-2])
            cols.append(col)
            for r in csv.DictReader(open(path), delimiter="\t"):
                table.setdefault(r["measure"], {})[col] = r["value"]
        with open(output[0], "w") as fh:
            fh.write("measure (Salmon --keepDuplicates on parental transcriptomes vs linear)\t"
                     + "\t".join(cols) + "\n")
            for m, v in table.items():
                if m != "samples":
                    fh.write(m + "\t" + "\t".join(v.get(c, "") for c in cols) + "\n")
