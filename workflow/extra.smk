# Extra analyses for the data paper, on top of the main workflow (its rules and outputs are reused):
#   1. simulated pummelo x finger lime hybrid: accuracy of the graph, the linear reference and
#      Salmon on the parental transcriptomes, against reads of known origin and abundance
#   2. Salmon on the concatenated parental transcriptomes, on every real RNA-seq group
#   3. sensitivity of the locus table to the shared-sequence threshold (min_shared 0.20 and 0.50)
#   4. copy-number check: is the multi-copy deficit an artefact of the CITMAJ annotation?
#   5-6. Salmon on the six transcriptomes; status of each locus
#   7. simulated mandarin x finger lime hybrid from two genomes absent from the graph (M1), when
#      inputs/external/mandarin.fa and inputs/external/fingerlime.fa are present
#
# From the project folder:
#   snakemake -s workflow/extra.smk --profile workflow/profiles/slurm --config samples=config/samples_with_sim.tsv --rerun-triggers mtime -n
#   snakemake -s workflow/extra.smk --profile workflow/profiles/slurm --config samples=config/samples_with_sim.tsv --rerun-triggers mtime
# config/samples_with_sim.tsv is written at start: config/samples.tsv plus the simulated runs.
import csv, os

SIM = {"genomes": "CITMAJ,CITAS", "ref": "CITMAJ+CITAS", "group": "SIM_pummelo_x_fingerlime",
       "reps": 3, "pairs": 2_000_000, "seed": 1}
SIM_DIR = "results_wf/extra/simulation"
SIM_RUNS = [f"SIM_r{i + 1}" for i in range(SIM["reps"])]

# 7. simulated hybrid of two accessions ABSENT from the graph (review point M1): CITRE and CITAS genes
# are lifted (Liftoff) onto a mandarin and a finger lime genome that are not in the graph, the
# transcripts are extracted from these genomes under their CITRE / CITAS names, and reads are drawn
# from them. The truth per locus therefore uses the existing locus table. Enabled only when both
# genome FASTA files (uncompressed) are present; paths can be changed with --config external_sim=...
SIMX = {"genomes": "CITRE,CITAS", "ref": "CITRE+CITAS", "group": "SIMX_mandarin_x_fingerlime",
        "reps": 3, "pairs": 2_000_000, "seed": 1,
        "mandarin": "inputs/external/mandarin.fa", "fingerlime": "inputs/external/fingerlime.fa"}
SIMX.update(config.get("external_sim", {}))
SIMX_SRC = {"CITRE": SIMX["mandarin"], "CITAS": SIMX["fingerlime"]}  # source annotation -> target genome
SIMX_ON = all(os.path.exists(f) for f in SIMX_SRC.values())
SIMX_DIR = "results_wf/extra/sim_external"
SIMX_RUNS = [f"SIMX_r{i + 1}" for i in range(SIMX["reps"])] if SIMX_ON else []

# samples table with the simulated runs (needed before the main Snakefile reads the samples).
# Every SLURM job parses this file again: write only if the content changed, and atomically
# (temporary file + rename), so that a job never reads a half-written table.
with open("config/samples.tsv") as fh:
    lines = [l for l in fh]
header = next(l for l in lines if not l.startswith("#")).rstrip("\n").split("\t")
text = "".join(l for l in lines if not any(l.startswith(r + "\t") for r in SIM_RUNS + SIMX_RUNS))
for runs_, group, role, d in ((SIM_RUNS, SIM["group"], "simulated_pummelo_x_fingerlime", SIM_DIR),
                              (SIMX_RUNS, SIMX["group"], "simulated_mandarin_x_fingerlime_external", SIMX_DIR)):
    for r in runs_:
        row = {k: "" for k in header}
        row.update(run=r, project="SIM", group=group, role=role,
                   fastq_1=f"{d}/reads/{r}_1.fq.gz", fastq_2=f"{d}/reads/{r}_2.fq.gz")
        text += "\t".join(row[k] for k in header) + "\n"
target = "config/samples_with_sim.tsv"
if not os.path.exists(target) or open(target).read() != text:
    tmp = f"{target}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        fh.write(text)
    os.replace(tmp, target)

include: "Snakefile"

missing = [r for r in SIM_RUNS + SIMX_RUNS if r not in SAM]
if missing:
    raise ValueError("simulated runs not in the samples table: run with --config samples=config/samples_with_sim.tsv")

REFS[SIM["group"]] = [SIM["ref"]]
if SIMX_ON:
    REFS[SIMX["group"]] = [SIMX["ref"]]
EXTRA = f"{OUT}/extra"
THRESHOLDS = ["0.20", "0.50"]
REAL = [p for p in PROJECTS if not p.startswith("SIM")]
OG = f"{OUT}/orthology/orthofinder"  # OrthoFinder output folder (searched for Orthogroups.tsv)
GFFS = " ".join(f"{g}={GEN[g]['gff']}" for g in GENOMES)
SIX = "+".join(GENOMES)  # Salmon on the transcriptomes of all six genomes, as the graph


rule extra_all:
    input:
        sim=f"{EXTRA}/simulation/accuracy/accuracy.tsv",
        salmon=f"{EXTRA}/salmon_parents/salmon_vs_linear.tsv",
        threshold=f"{EXTRA}/threshold/threshold_summary.tsv",
        copies=f"{EXTRA}/copy_number_check.txt",
        six=f"{EXTRA}/salmon_six/genome_share_salmon6_vs_graph.tsv",
        status=f"{EXTRA}/locus_status/locus_status.tsv",
        external=[f"{SIMX_DIR}/accuracy/accuracy_external.tsv", f"{SIMX_DIR}/liftoff/liftoff_summary.tsv"] if SIMX_ON else [],


# ---------------------------------------------------------------- 1. simulation
rule simulate_reads:
    input: fa=rules.vg_rna.output.fa, info=rules.vg_rna.output.info
    output: reads=[f"{SIM_DIR}/reads/{r}_{i}.fq.gz" for r in SIM_RUNS for i in (1, 2)],
            truth=f"{SIM_DIR}/reads/truth.tsv"
    resources: mem_mb=16000, runtime=240
    shell:
        "python3 {PY}/simulate_reads.py --fasta {input.fa} --info {input.info} --genomes {SIM[genomes]} "
        "--reps {SIM[reps]} --pairs {SIM[pairs]} --seed {SIM[seed]} --out $(dirname {output.truth})"


rule eval_simulation:
    input:
        truth=rules.simulate_reads.output.truth, pan=rules.vg_rna.output.info,
        g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info,
        graph=f"{OUT}/matrices/{SIM['group']}/graph_locus_counts.tsv",
        linear=f"{OUT}/matrices/{SIM['group']}/linear_{SIM['ref']}_gene_counts.tsv",
        salmon=f"{EXTRA}/salmon_parents/matrices/{SIM['group']}/salmon_{SIM['ref']}_gene_counts.tsv",
        salmon6=f"{EXTRA}/salmon_parents/matrices/{SIM['group']}/salmon_{SIX}_gene_counts.tsv",
    output: f"{EXTRA}/simulation/accuracy/accuracy.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/eval_simulation.py --truth {input.truth} --pan-info {input.pan} --g2l {input.g2l} \
            --info {input.info} --graph {input.graph} --linear {input.linear} --salmon {input.salmon} --salmon6 {input.salmon6} \
            --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv --out $(dirname {output}) {GFFS}
        """


# ---------------------------------------------------------------- 2. Salmon on the parental transcriptomes
rule parental_transcripts:
    input: fa=rules.vg_rna.output.fa, info=rules.vg_rna.output.info
    output: f"{EXTRA}/salmon_parents/{{ref}}/transcripts.fa"
    shell: "python3 {PY}/extract_transcripts.py --fasta {input.fa} --info {input.info} --genomes {wildcards.ref} --out {output}"


rule parental_index:
    input: rules.parental_transcripts.output
    output: directory(f"{EXTRA}/salmon_parents/{{ref}}/index")
    threads: 8
    resources: mem_mb=32000, runtime=120
    envmodules: *M["salmon"]
    shell: "salmon index -t {input} -i {output} -p {threads} --keepDuplicates"


rule parental_quant:
    input: idx=rules.parental_index.output, fq=lambda w: fastq(w.run)
    output: f"{EXTRA}/salmon_parents/{{ref}}/quant/{{run}}/quant.sf"
    params: reads=lambda w, input: f"-1 {input.fq[0]} -2 {input.fq[1]}" if paired(w.run) else f"-r {input.fq[0]}"
    threads: 8
    resources: mem_mb=32000, runtime=240
    envmodules: *M["salmon"]
    shell: "salmon quant -i {input.idx} -l A -p {threads} {params.reads} -o $(dirname {output})"


def parental_quants(w):
    return [f"{EXTRA}/salmon_parents/{w.ref}/quant/{r}/quant.sf" for r in runs(w.project)]


def threshold_inputs(w):
    return {"cmp": [f"{EXTRA}/threshold/{w.t}/compare/{p}/{r}/summary.tsv" for p in REAL for r in REFS[p]],
            "share": [f"{EXTRA}/threshold/{w.t}/matrices/{p}/genome_share.tsv" for p in REAL]}


rule parental_matrix:
    input: q=parental_quants, g2l=rules.locus_table.output.g2l
    output: genes=f"{EXTRA}/salmon_parents/matrices/{{project}}/salmon_{{ref}}_gene_counts.tsv",
            loci=f"{EXTRA}/salmon_parents/matrices/{{project}}/salmon_{{ref}}_locus_counts.tsv"
    shell: "python3 {PY}/salmon_matrix.py --quant {input.q} --g2l {input.g2l} --genes {output.genes} --loci {output.loci} {GFFS}"


rule parental_vs_linear:
    # same measures as Table 6, Salmon (parental transcriptomes) in place of the graph
    input: salmon=rules.parental_matrix.output.loci, linear=rules.linear_matrix.output,
           g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info
    output: f"{EXTRA}/salmon_parents/compare/{{project}}/{{ref}}/vs_linear/summary.tsv"
    shell:
        "python3 {PY}/compare.py --graph {input.salmon} --linear {input.linear} --g2l {input.g2l} "
        "--info {input.info} --parents {wildcards.ref} --min-cpm {config[min_cpm]} --out $(dirname {output})"


rule parental_summary:
    input: cmp=[f"{EXTRA}/salmon_parents/compare/{p}/{r}/vs_linear/summary.tsv" for p in REAL for r in REFS[p]]
    output: f"{EXTRA}/salmon_parents/salmon_vs_linear.tsv"
    run:
        cols, table = [], {}
        for path in input.cmp:
            col = "/".join(path.split(os.sep)[-4:-2])
            cols.append(col)
            for r in csv.DictReader(open(path), delimiter="\t"):
                table.setdefault(r["measure"], {})[col] = r["value"]
        with open(output[0], "w") as fh:
            fh.write("measure (Salmon on parental transcriptomes vs linear)\t" + "\t".join(cols) + "\n")
            for m, v in table.items():
                if m != "samples":
                    fh.write(m + "\t" + "\t".join(v.get(c, "") for c in cols) + "\n")


# ---------------------------------------------------------------- 3. locus threshold
rule locus_table_threshold:
    input: rules.locus_table.output.g2l, info=rules.vg_rna.output.info, og=f"{OUT}/orthology/orthofinder.done"
    output: g2l=f"{EXTRA}/threshold/{{t}}/loci/gene_to_locus.tsv", info=f"{EXTRA}/threshold/{{t}}/loci/locus_info.tsv",
            summary=f"{EXTRA}/threshold/{{t}}/loci/locus_summary.tsv"
    resources: mem_mb=64000, runtime=240
    shell:
        """
        d={OUT}/loci; og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/locus_table.py --gaf $d/transcripts.gaf.gz --nodes $d/node_lengths.tsv.gz \
            --info {input.info} --min-shared {wildcards.t} --orthogroups $og --out $(dirname {output.g2l}) {GFFS}
        """


rule graph_matrix_threshold:
    input: rpvg=lambda w: expand(rules.rpvg.output, run=runs(w.project)),
           g2l=rules.locus_table_threshold.output.g2l, info=rules.vg_rna.output.info
    output: counts=f"{EXTRA}/threshold/{{t}}/matrices/{{project}}/graph_locus_counts.tsv",
            tpm=f"{EXTRA}/threshold/{{t}}/matrices/{{project}}/graph_locus_TPM.tsv",
            share=f"{EXTRA}/threshold/{{t}}/matrices/{{project}}/genome_share.tsv"
    resources: mem_mb=32000, runtime=120
    shell:
        "python3 {PY}/graph_matrix.py --rpvg {input.rpvg} --g2l {input.g2l} --info {input.info} "
        "--counts {output.counts} --tpm {output.tpm} --share {output.share} {GFFS}"


rule compare_threshold:
    input: graph=rules.graph_matrix_threshold.output.counts, linear=rules.linear_matrix.output,
           g2l=rules.locus_table_threshold.output.g2l, info=rules.locus_table_threshold.output.info
    output: f"{EXTRA}/threshold/{{t}}/compare/{{project}}/{{ref}}/summary.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        "python3 {PY}/compare.py --graph {input.graph} --linear {input.linear} --g2l {input.g2l} "
        "--info {input.info} --parents {wildcards.ref} --min-cpm {config[min_cpm]} --out $(dirname {output})"


rule summary_threshold:
    input: unpack(threshold_inputs),
           vg=[f"{OUT}/graph/stats/{r}.vg_stats.txt" for r in SAM if not r.startswith("SIM_")],
           star=[f"{OUT}/linear/{r}/logs/{run}.Log.final.out" for p in REAL for r in REFS[p] for run in runs(p)]
    output: f"{EXTRA}/threshold/{{t}}/comparisons.tsv"
    shell:
        "python3 {PY}/summarize.py --samples config/samples.tsv --outdir $(dirname {output}) "
        "--compare {input.cmp} --share {input.share} --vg {input.vg} --star {input.star}"


rule threshold_summary:
    # loci and agreement with the linear references at 0.20, 0.30 (main) and 0.50
    # the main comparisons.tsv is read as it is (not an input: the main summary must not be rerun here)
    input: loci=f"{OUT}/loci/locus_summary.tsv",
           cmp=[f"{EXTRA}/threshold/{t}/comparisons.tsv" for t in THRESHOLDS],
           ls=[f"{EXTRA}/threshold/{t}/loci/locus_summary.tsv" for t in THRESHOLDS]
    output: f"{EXTRA}/threshold/threshold_summary.tsv"
    params: main=f"{OUT}/summary/comparisons.tsv"
    run:
        sets = [("0.20", input.cmp[0], input.ls[0]), ("0.30", params.main, input.loci), ("0.50", input.cmp[1], input.ls[1])]
        keep = ["share of linear expressed loci also found by the graph", "Spearman, mean CPM, loci expressed in either",
                "loci expressed in both: same level (within 2-fold)", "loci expressed in both: higher with the linear reference"]
        with open(output[0], "w") as fh:
            for t, cmp, ls in sets:
                loc = {r[0]: r[1] for r in csv.reader(open(ls), delimiter="\t") if len(r) > 1}
                fh.write(f"## min_shared {t}\nloci\t{loc.get('loci', '')}\nloci_in_6_genomes\t{loc.get('loci_in_6_genomes', '')}\n"
                         f"one_copy_per_genome\t{loc.get('one_copy_per_genome', '')}\n")
                rows = list(csv.reader(open(cmp), delimiter="\t"))
                fh.write("\t".join(c.split(" | ")[0] for c in rows[0]) + "\n")
                fh.writelines("\t".join(r) + "\n" for r in rows[1:] if r[0] in keep)
                fh.write("\n")


# ---------------------------------------------------------------- 4. copy number (CITMAJ annotation)
rule copy_number_check:
    input: done=f"{OUT}/orthology/orthofinder.done", busco=expand(rules.busco.output, genome=GENOMES),
           cmp=[f"{OUT}/compare/{p}/{r}/summary.tsv" for p in REAL for r in REFS[p] if REF in r.split("+")]
    output: f"{EXTRA}/copy_number_check.txt"
    params: cmp=" ".join(f"{p}/{r}={OUT}/compare/{p}/{r}/loci_comparison.tsv" for p in REAL for r in REFS[p] if REF in r.split("+"))
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/copy_number_check.py --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv \\
            --busco-dir {OUT}/orthology/busco --compare {params.cmp} --out {output} {GFFS}
        """


# ---------------------------------------------------------------- 5. Salmon on the six transcriptomes, shares per genome
rule salmon6_share:
    # share of assigned reads per genome: Salmon on all six transcriptomes against the graph (rpvg)
    input: salmon=[f"{EXTRA}/salmon_parents/matrices/{p}/salmon_{SIX}_gene_counts.tsv" for p in PROJECTS],
           graph=[f"{OUT}/matrices/{p}/genome_share.tsv" for p in PROJECTS]
    output: f"{EXTRA}/salmon_six/genome_share_salmon6_vs_graph.tsv"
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
            sal = {g: sum(100 * t.get(g, 0) / (sum(t.values()) or 1) for t in tot.values()) / len(tot) for g in GENOMES}
            gs = {}
            for r in csv.DictReader(open(gr), delimiter="\t"):
                if r["percent"] != "NA":
                    gs.setdefault(r["run"], {})[r["genome"]] = float(r["percent"])
            gra = {g: sum(v.get(g, 0) for v in gs.values()) / max(len(gs), 1) for g in GENOMES}
            rows.append((p, sal, gra))
        with open(output[0], "w") as fh:
            fh.write("group\tmethod\t" + "\t".join(GENOMES) + "\n")
            for p, sal, gra in rows:
                fh.write(f"{p}\tSalmon, six transcriptomes\t" + "\t".join(f"{sal[g]:.1f}" for g in GENOMES) + "\n")
                fh.write(f"{p}\tgraph (rpvg)\t" + "\t".join(f"{gra[g]:.1f}" for g in GENOMES) + "\n")


# ---------------------------------------------------------------- 6. status of each locus
rule locus_status:
    input: g2l=rules.locus_table.output.g2l, done=f"{OUT}/orthology/orthofinder.done"
    output: f"{EXTRA}/locus_status/locus_status.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/locus_status.py --g2l {input.g2l} --g2l-graph $(dirname {input.g2l})/gene_to_locus_graph.tsv \\
            --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv --out {output} {GFFS} \\
            > $(dirname {output})/locus_status_summary.txt
        """


# ---------------------------------------------------------------- 7. simulation from parents absent from the graph
# Liftoff: environment module of the cluster (modules: liftoff in config.yaml, default below);
# another command can be given with --config liftoff="singularity exec ... liftoff"
LIFTOFF = config.get("liftoff", "liftoff")
LIFTOFF_MODULES = M.get("liftoff", ["bioinfo-ifb", "liftoff/1.6.3"])


rule liftoff:
    input: target=lambda w: SIMX_SRC[w.g], ref=lambda w: GEN[w.g]["fasta"], gff=lambda w: GEN[w.g]["gff"]
    output: gff=f"{SIMX_DIR}/liftoff/{{g}}/lifted.gff3", unmapped=f"{SIMX_DIR}/liftoff/{{g}}/unmapped_features.txt"
    wildcard_constraints: g="CITRE|CITAS"
    threads: 8
    resources: mem_mb=64000, runtime=720
    envmodules: *LIFTOFF_MODULES
    shell:
        """
        d=$(dirname {output.gff})
        gff={input.gff}
        case $gff in *.gz) zcat $gff > $d/source.gff3; gff=$d/source.gff3;; esac
        {LIFTOFF} -g $gff -o {output.gff} -u {output.unmapped} -dir $d/intermediate -p {threads} \
            -a 0.9 -s 0.9 -exclude_partial {input.target} {input.ref} > $d/liftoff.log 2>&1
        """


rule lifted_transcripts:
    # transcripts of the lifted genes, cut from the external genome, renamed as in the pantranscriptome
    input: gff=rules.liftoff.output.gff, target=lambda w: SIMX_SRC[w.g], info=rules.vg_rna.output.info
    output: f"{SIMX_DIR}/liftoff/{{g}}/transcripts.fa"
    wildcard_constraints: g="CITRE|CITAS"
    envmodules: *M["gffread"]
    shell:
        """
        gffread -w $(dirname {output})/raw.fa -g {input.target} {input.gff}
        python3 {PY}/lifted_transcripts.py --fasta $(dirname {output})/raw.fa --info {input.info} \
            --genome {wildcards.g} --out {output}
        """


rule liftoff_summary:
    input: lifted=expand(rules.liftoff.output.gff, g=list(SIMX_SRC)), fa=expand(rules.lifted_transcripts.output, g=list(SIMX_SRC)),
           done=f"{OUT}/orthology/orthofinder.done"
    output: f"{SIMX_DIR}/liftoff/liftoff_summary.tsv"
    params: src=" ".join(f"{g}={GEN[g]['gff']}" for g in SIMX_SRC),
            tgt=" ".join(f"{g}={f}" for g, f in SIMX_SRC.items())
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/liftoff_summary.py --source {params.src} --target {params.tgt} --dir {SIMX_DIR}/liftoff \
            --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv --out {output}
        """


rule simulate_reads_external:
    input: fa=expand(rules.lifted_transcripts.output, g=list(SIMX_SRC)), info=rules.vg_rna.output.info
    output: reads=[f"{SIMX_DIR}/reads/{r}_{i}.fq.gz" for r in SIMX_RUNS for i in (1, 2)],
            truth=f"{SIMX_DIR}/reads/truth.tsv"
    resources: mem_mb=16000, runtime=240
    shell:
        """
        cat {input.fa} > $(dirname {output.truth})/transcripts.fa
        python3 {PY}/simulate_reads.py --fasta $(dirname {output.truth})/transcripts.fa --info {input.info} \
            --genomes {SIMX[genomes]} --prefix SIMX --reps {SIMX[reps]} --pairs {SIMX[pairs]} --seed {SIMX[seed]} \
            --out $(dirname {output.truth})
        """


rule eval_simulation_external:
    input:
        truth=rules.simulate_reads_external.output.truth, pan=rules.vg_rna.output.info,
        g2l=rules.locus_table.output.g2l, info=rules.locus_table.output.info,
        graph=f"{OUT}/matrices/{SIMX['group']}/graph_locus_counts.tsv",
        linear=f"{OUT}/matrices/{SIMX['group']}/linear_{SIMX['ref']}_gene_counts.tsv",
        salmon=f"{EXTRA}/salmon_parents/matrices/{SIMX['group']}/salmon_{SIMX['ref']}_gene_counts.tsv",
        salmon6=f"{EXTRA}/salmon_parents/matrices/{SIMX['group']}/salmon_{SIX}_gene_counts.tsv",
    output: f"{SIMX_DIR}/accuracy/accuracy_external.tsv"
    resources: mem_mb=16000, runtime=60
    shell:
        """
        og=$(find {OG} -path "*Orthogroups/Orthogroups.tsv" | head -1)
        python3 {PY}/eval_simulation.py --truth {input.truth} --pan-info {input.pan} --g2l {input.g2l} \
            --info {input.info} --graph {input.graph} --linear {input.linear} --salmon {input.salmon} --salmon6 {input.salmon6} \
            --orthogroups $og --counts $(dirname $og)/Orthogroups.GeneCount.tsv --out $(dirname {output}) {GFFS}
        cp $(dirname {output})/accuracy.tsv {output}
        """
