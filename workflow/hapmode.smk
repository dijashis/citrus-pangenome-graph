# Review point: is the graph penalised by --inference-model transcripts?
#
# rpvg can infer, per transcript, whether a haplotype is present (--inference-model
# haplotype-transcripts, max ploidy 2 by default) before quantifying. The main workflow uses
# --inference-model transcripts. This file reruns rpvg in haplotype-transcripts mode on the
# simulated runs, where the truth is known, converts its output to the transcripts-mode format
# and runs the same matrix and accuracy scripts, so that the two modes are compared with exactly
# the same calculations as Tables 7 and 8. Nothing in the main workflow is overwritten.
#
# mpmap alignments are temp() in the main workflow, so they are rebuilt for these runs.
#
# From the project folder (the simulated hybrid whose parents are in the graph):
#   snakemake -s workflow/hapmode.smk --profile workflow/profiles/slurm \
#       --config samples=config/samples_with_sim.tsv --rerun-triggers mtime \
#       -- results_wf/extra/rpvg_hap/accuracy/SIM_pummelo_x_fingerlime/accuracy.tsv
# and, for the hybrid of accessions absent from the graph, the same with
#       results_wf/extra/rpvg_hap/accuracy/SIMX_mandarin_x_fingerlime/accuracy.tsv

include: "extra.smk"

HAP = f"{EXTRA}/rpvg_hap"
HAP_GROUPS = [SIM["group"]] + ([SIMX["group"]] if SIMX_ON else [])
HAP_REF = {SIM["group"]: SIM["ref"], SIMX["group"]: SIMX["ref"]}


rule hap_all:
    input: [f"{HAP}/accuracy/{g}/accuracy.tsv" for g in HAP_GROUPS],
           [f"{HAP}/{r}_pairs.tsv" for r in SIM_RUNS + SIMX_RUNS]


rule rpvg_hap:
    # same inputs and options as rule rpvg of the main workflow, one argument changed
    input: gamp=rules.mpmap.output, xg=rules.mpmap_index.output.xg, ri=rules.mpmap_index.output.ri,
           gbwt=rules.vg_rna.output.gbwt, info=rules.vg_rna.output.info, lt=rules.libtype.output
    output: marginal=f"{HAP}/{{run}}.rpvg_hap.txt", joint=f"{HAP}/{{run}}.rpvg_hap_joint.txt"
    params: se=lambda w: rpvg_single_end(w.run)
    threads: 25
    resources: mem_mb=200000, runtime=1440
    shell:
        """
        if [ "{params.se}" = MISSING ]; then
            echo "ERROR: {wildcards.run} is single-end: set se_fragment_mean and se_fragment_sd in config.yaml" >&2; exit 1
        fi
        case $(cat {input.lt}) in ISR|SR) e="-e rf";; ISF|SF) e="-e fr";; *) e="";; esac
        {config[rpvg]} -t {threads} -g {input.xg} -p {input.gbwt} -f {input.info} -a {input.gamp} $e {params.se} \
            -o {HAP}/{wildcards.run}.rpvg_hap --inference-model haplotype-transcripts \
            2> {HAP}/{wildcards.run}.log
        """


rule hap_pairs:
    # which genomes the model inferred, and whether any combination pairs two transcripts
    input: marginal=rules.rpvg_hap.output.marginal, joint=rules.rpvg_hap.output.joint,
           info=rules.vg_rna.output.info
    output: f"{HAP}/{{run}}_pairs.tsv"
    params: exp=lambda w: (SIM if w.run.startswith("SIM_") else SIMX)["genomes"]
    resources: mem_mb=16000, runtime=60
    shell:
        "python3 {PY}/hap_summary.py --marginal {input.marginal} --joint {input.joint} "
        "--info {input.info} --expected {params.exp} --out {output} > {HAP}/{wildcards.run}_pairs.log"


rule hap_convert:
    # haplotype-specific transcripts -> transcripts, so that graph_matrix.py can be reused
    input: rules.rpvg_hap.output.marginal
    output: f"{HAP}/converted/{{run}}.rpvg_transcripts.txt"
    resources: mem_mb=16000, runtime=60
    shell: "python3 {PY}/rpvg_hap_to_transcripts.py --in {input} --out {output}"


rule hap_matrix:
    # same script and arguments as rule graph_matrix, on the converted files
    input: rpvg=lambda w: expand(rules.hap_convert.output, run=runs(w.project)),
           g2l=rules.locus_table.output.g2l, info=rules.vg_rna.output.info,
           gff=[GEN[g]["gff"] for g in GENOMES]
    output: counts=f"{HAP}/matrices/{{project}}/graph_locus_counts.tsv",
            tpm=f"{HAP}/matrices/{{project}}/graph_locus_TPM.tsv",
            share=f"{HAP}/matrices/{{project}}/genome_share.tsv"
    resources: mem_mb=32000, runtime=120
    shell:
        "python3 {PY}/graph_matrix.py --rpvg {input.rpvg} --g2l {input.g2l} --info {input.info} "
        "--counts {output.counts} --tpm {output.tpm} --share {output.share} {GFFS}"


def hap_truth(w):
    return f"{SIM_DIR}/reads/truth.tsv" if w.group == SIM["group"] else f"{SIMX_DIR}/reads/truth.tsv"


rule hap_eval:
    # same script as rule eval_simulation; only --graph changes, the other methods are unchanged
    input:
        truth=hap_truth, pan=rules.vg_rna.output.info,
        g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info,
        graph=f"{HAP}/matrices/{{group}}/graph_locus_counts.tsv",
        linear=lambda w: f"{OUT}/matrices/{w.group}/linear_{HAP_REF[w.group]}_gene_counts.tsv",
        salmon=lambda w: f"{EXTRA}/salmon_parents/matrices/{w.group}/salmon_{HAP_REF[w.group]}_gene_counts.tsv",
        salmon6=f"{EXTRA}/salmon_parents/matrices/{{group}}/salmon_{SIX}_gene_counts.tsv",
    output: f"{HAP}/accuracy/{{group}}/accuracy.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/eval_simulation.py --truth {input.truth} --pan-info {input.pan} --g2l {input.g2l} \
            --info {input.info} --graph {input.graph} --linear {input.linear} --salmon {input.salmon} \
            --salmon6 {input.salmon6} --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv \
            --out $(dirname {output}) {GFFS}
        """
