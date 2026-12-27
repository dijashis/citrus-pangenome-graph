# Does the GCSA index that `vg prune` builds cost the graph accuracy on multi-copy gene families?
#
# rule mpmap_index of the main workflow runs `vg prune` with no mode, which is -P: it prunes the
# complex regions of the graph before GCSA indexing, and those regions are where multi-copy gene
# families sit, which is where the graph loses the most. `vg paths -L` returns no path at all for
# citrus6.pg, so -r/--restore-paths would restore nothing here: the transcripts of this graph live in
# the GBWT, not as embedded paths. The mode that puts them back before indexing is -u/--unfold-paths
# with the GBWT, which is what this file tests.
#
# Caution: this GBWT holds the 163,438 transcripts of the pantranscriptome, and unfolding duplicates
# the nodes that its threads cross, so the pruned graph can be much larger than the one -P produces.
# If the job runs out of memory or time, that is the answer for -u on this graph, and the remaining
# candidate is `vg autoindex --workflow mpmap`, which builds the mpmap indexes of a spliced graph
# itself.
#
# The xg and the distance index are built from the unpruned graph and are reused unchanged; only the
# GCSA index is rebuilt, under its own prefix, so the index of the main workflow is untouched.
#
# The three replicates are requantified and run through the same matrix and accuracy scripts, so the
# table compares line for line with the one the main workflow produces for the same simulation.
#
#   snakemake -s workflow/probe_index.smk --profile workflow/profiles/slurm \
#       --config samples=config/samples_with_sim.tsv -- probe_index_all

include: "extra.smk"

PR2 = f"{EXTRA}/probe_index"
IDX2 = f"{PR2}/index/{NAME}.unfold_paths"


PR2_GROUPS = [SIM["group"]] + ([SIMX["group"]] if SIMX_ON else [])
PR2_REF = {SIM["group"]: SIM["ref"], SIMX["group"]: SIMX["ref"]}
PR2_TRUTH = {SIM["group"]: f"{SIM_DIR}/reads/truth.tsv", SIMX["group"]: f"{SIMX_DIR}/reads/truth.tsv"}


rule probe_index_all:
    # both simulations: the first says what the index costs where the parents are in the graph,
    # the second where they are not, which is where the graph still loses the most
    input: [f"{PR2}/accuracy/{g}/accuracy.tsv" for g in PR2_GROUPS]


rule probe_gcsa_unfold_paths:
    # rule mpmap_index, with the GBWT threads unfolded before indexing
    input: pg=rules.vg_rna.output.pg, gbwt=rules.vg_rna.output.gbwt
    output: gcsa=f"{IDX2}.gcsa", mapping=f"{IDX2}.node_mapping"
    threads: 25
    resources: mem_mb=400000, runtime=2880
    shell:
        """
        tmp=$(dirname {output.gcsa})/tmp; mkdir -p $tmp
        {VG} prune -t {threads} -p -u -g {input.gbwt} -m {output.mapping} {input.pg} > $tmp/pruned.pg
        ls -la $tmp/pruned.pg {output.mapping}
        {VG} index -t {threads} -b $tmp -g {output.gcsa} -f {output.mapping} $tmp/pruned.pg
        rm -rf $tmp
        """


rule probe2_mpmap:
    input: xg=rules.mpmap_index.output.xg, gcsa=rules.probe_gcsa_unfold_paths.output.gcsa,
           dist=rules.mpmap_index.output.dist, fq=lambda w: fastq(w.run)
    output: temp(f"{PR2}/gamp/{{run}}.gamp")
    params: f=lambda w, input: " ".join(f"-f {x}" for x in input.fq)
    threads: 25
    resources: mem_mb=300000, runtime=2880
    shell:
        "{VG} mpmap -n RNA -l short -e low {config[mpmap_extra]} -t {threads} -x {input.xg} "
        "-g {input.gcsa} -d {input.dist} {params.f} > {output}"


rule probe2_rpvg:
    # -o takes a prefix: rpvg appends .txt, so the prefix carries the rest of the name
    input: gamp=rules.probe2_mpmap.output, xg=rules.mpmap_index.output.xg,
           ri=rules.mpmap_index.output.ri, gbwt=rules.vg_rna.output.gbwt,
           info=rules.vg_rna.output.info, lt=rules.libtype.output
    output: f"{PR2}/rpvg/{{run}}.rpvg_transcripts.txt"
    params: se=lambda w: rpvg_single_end(w.run)
    threads: 25
    resources: mem_mb=200000, runtime=1440
    shell:
        """
        case $(cat {input.lt}) in ISR|SR) e="-e rf";; ISF|SF) e="-e fr";; *) e="";; esac
        {config[rpvg]} -t {threads} -g {input.xg} -p {input.gbwt} -f {input.info} -a {input.gamp} $e {params.se} \
            -o {PR2}/rpvg/{wildcards.run}.rpvg_transcripts --inference-model transcripts \
            2> {PR2}/rpvg/{wildcards.run}.log
        """


rule probe2_matrix:
    # same script and arguments as rule graph_matrix
    input: rpvg=lambda w: expand(rules.probe2_rpvg.output, run=runs(w.project)),
           g2l=rules.locus_table.output.g2l, info=rules.vg_rna.output.info,
           gff=[GEN[g]["gff"] for g in GENOMES]
    output: counts=f"{PR2}/matrices/{{project}}/graph_locus_counts.tsv",
            tpm=f"{PR2}/matrices/{{project}}/graph_locus_TPM.tsv",
            share=f"{PR2}/matrices/{{project}}/genome_share.tsv"
    resources: mem_mb=32000, runtime=120
    shell:
        "python3 {PY}/graph_matrix.py --rpvg {input.rpvg} --g2l {input.g2l} --info {input.info} "
        "--counts {output.counts} --tpm {output.tpm} --share {output.share} {GFFS}"


rule probe2_eval:
    # same script as rule eval_simulation; only --graph changes
    input:
        truth=lambda w: PR2_TRUTH[w.group], pan=rules.vg_rna.output.info,
        g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info,
        graph=f"{PR2}/matrices/{{group}}/graph_locus_counts.tsv",
        linear=lambda w: f"{OUT}/matrices/{w.group}/linear_{PR2_REF[w.group]}_gene_counts.tsv",
        salmon=lambda w: f"{EXTRA}/salmon_parents/matrices/{w.group}/salmon_{PR2_REF[w.group]}_gene_counts.tsv",
        salmon6=f"{EXTRA}/salmon_parents/matrices/{{group}}/salmon_{SIX}_gene_counts.tsv",
    output: f"{PR2}/accuracy/{{group}}/accuracy.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/eval_simulation.py --truth {input.truth} --pan-info {input.pan} --g2l {input.g2l} \
            --info {input.info} --graph {input.graph} --linear {input.linear} --salmon {input.salmon} \
            --salmon6 {input.salmon6} --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv \
            --out $(dirname {output}) {GFFS}
        """
