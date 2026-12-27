# Where do the 8.4 % of simulated pairs that no locus receives get lost?
#
# On SIM_r1 the locus matrix holds 1,832,897 of the 2,000,000 simulated pairs. The reads were drawn
# from the transcript sequences of the pantranscriptome itself, with 0.2 % substitutions and no indel,
# so almost all of them should align. This file measures the two stages separately:
#
#   alignment   how many distinct read pairs vg mpmap aligns (count_gamp_reads.py; the totals of
#               vg stats count alignments, and RNA mode reports up to 10 per read)
#   assignment  how many of them rpvg places on a transcript (its total minus the Unknown row)
#
# and it does so with the current options and with -a/--agglomerate-alns, which combines the separate
# multipath alignments of one read into a single one. rpvg handles the alignments it receives
# separately, so several alignments of one pair may be weighted differently from one that holds them
# all. Nothing of the main workflow is overwritten; the graph, the index and the reads are unchanged.
#
# The .gamp files are kept here (they are temp() in the main workflow) and are a few GB each: delete
# results_wf/extra/probe/gamp/ once the tables are read.
#
#   snakemake -s workflow/probe.smk --profile workflow/profiles/slurm \
#       --config samples=config/samples_with_sim.tsv -- probe_all

include: "extra.smk"

PROBE = f"{EXTRA}/probe"
PROBE_RUN = "SIM_r1"
PROBE_MODES = {"default": "", "agglomerate": "-a"}


rule probe_all:
    input: [f"{PROBE}/{PROBE_RUN}.{m}.align.tsv" for m in PROBE_MODES],
           [f"{PROBE}/{PROBE_RUN}.{m}.assign.tsv" for m in PROBE_MODES]


rule probe_mpmap:
    # rule mpmap of the main workflow, with one option added in the agglomerate mode
    input: xg=rules.mpmap_index.output.xg, gcsa=rules.mpmap_index.output.gcsa,
           dist=rules.mpmap_index.output.dist, fq=lambda w: fastq(PROBE_RUN)
    output: f"{PROBE}/gamp/{{run}}.{{mode}}.gamp"
    params: f=lambda w, input: " ".join(f"-f {x}" for x in input.fq),
            extra=lambda w: PROBE_MODES[w.mode]
    threads: 25
    resources: mem_mb=300000, runtime=2880
    shell:
        "{VG} mpmap -n RNA -l short -e low {params.extra} -t {threads} -x {input.xg} -g {input.gcsa} "
        "-d {input.dist} {params.f} > {output}"


rule probe_count:
    # distinct read pairs in the .gamp, and those with at least one aligned subpath
    input: rules.probe_mpmap.output
    output: f"{PROBE}/{{run}}.{{mode}}.align.tsv"
    resources: mem_mb=64000, runtime=240
    shell:
        "{VG} view -K -j {input} | python3 {PY}/count_gamp_reads.py --expected {SIM[pairs]} --out {output}"


rule probe_rpvg:
    # rule rpvg of the main workflow, on the .gamp of each mode
    input: gamp=rules.probe_mpmap.output, xg=rules.mpmap_index.output.xg,
           ri=rules.mpmap_index.output.ri, gbwt=rules.vg_rna.output.gbwt,
           info=rules.vg_rna.output.info, lt=rules.libtype.output
    output: f"{PROBE}/{{run}}.{{mode}}.rpvg_transcripts.txt"
    params: se=lambda w: rpvg_single_end(PROBE_RUN)
    threads: 25
    resources: mem_mb=200000, runtime=1440
    shell:
        """
        case $(cat {input.lt}) in ISR|SR) e="-e rf";; ISF|SF) e="-e fr";; *) e="";; esac
        {config[rpvg]} -t {threads} -g {input.xg} -p {input.gbwt} -f {input.info} -a {input.gamp} $e {params.se} \
            -o {PROBE}/{wildcards.run}.{wildcards.mode} --inference-model transcripts \
            2> {PROBE}/{wildcards.run}.{wildcards.mode}.rpvg.log
        """


rule probe_assign:
    # read pairs rpvg placed on a transcript: its total minus the Unknown row
    input: rules.probe_rpvg.output
    output: f"{PROBE}/{{run}}.{{mode}}.assign.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        awk -F'\\t' -v n={SIM[pairs]} 'NR==1{{for(i=1;i<=NF;i++) if($i=="ReadCount") c=i; next}}
            {{t+=$c; if($1=="Unknown") u=$c}}
            END{{printf "measure\\tvalue\\tshare\\n";
                 printf "read pairs in the FASTQ files\\t%d\\t\\n", n;
                 printf "rpvg total (includes secondary alignments)\\t%.1f\\t\\n", t;
                 printf "rpvg Unknown row\\t%.1f\\t%.2f %% of its own total\\n", u, 100*u/t;
                 printf "placed on a transcript\\t%.1f\\t%.2f %% of the pairs\\n", t-u, 100*(t-u)/n}}' \
            {input} > {output}
        cat {output}
        """
