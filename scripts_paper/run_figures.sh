#!/bin/bash
# Draws the seven figures of the paper into results_wf/figures_paper, each as PNG (600 dpi) and vector PDF.
# Nothing else is changed.
# Usage, from the project folder (the one that holds results_wf):  bash scripts_paper/run_figures.sh
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
R=results_wf; OUT=$R/figures_paper; TMP=$OUT/tmp; X=$R/extra
[ -d $R ] || { echo "Run this script from the folder that holds results_wf"; exit 1; }
python3 -c "import matplotlib, pandas, numpy" || { echo "Python 3 with matplotlib, numpy and pandas is needed"; exit 1; }
OG=$(find $R/orthology/orthofinder -path "*Orthogroups/Orthogroups.tsv" | sort | head -1)
GFF=""; for g in CITMAJ CITRE CITME CITMI CITAUS CITAS; do GFF="$GFF $g=inputs/gff/$g.gff3"; done
P1=$R/compare/PRJNA796621/CITMAJ/loci_comparison.tsv
P2=$R/compare/PRJEB94133_father_fingerlime/CITAS/loci_comparison.tsv
P3=$R/compare/PRJNA1219116/CITMAJ+CITAS/loci_comparison.tsv
# accuracy tables of the two simulated hybrids: main workflow, Salmon on two and on six transcriptomes
S1="$X/simulation/accuracy/accuracy.tsv $X/keepdup/parents/accuracy/SIM_pummelo_x_fingerlime/accuracy.tsv
    $X/keepdup/accuracy/SIM_pummelo_x_fingerlime/accuracy.tsv"
S2="$X/sim_external/accuracy/accuracy_external.tsv $X/keepdup/parents/accuracy/SIMX_mandarin_x_fingerlime/accuracy.tsv
    $X/keepdup/accuracy/SIMX_mandarin_x_fingerlime/accuracy.tsv"
miss=0
for f in $R/graph/stats/{growth_curve,growth_curve_clip,node_sharing,node_sharing_clip}.tsv \
         $R/orthology/gene_classes/gene_classes_summary.tsv "$OG" $P1 $P2 $P3 \
         $R/summary/genome_share.tsv $R/summary/mapping.tsv config/samples.tsv $S1 $S2; do
  [ -s "$f" ] || { echo "MISSING FILE: $f"; miss=1; }
done
[ $miss = 0 ] || exit 1
mkdir -p $TMP
run() { python3 "$here/with_fonts.py" "$@"; }

echo "== Figures 1, 2 and 3"
run "$here/make_paper_figures.py" --growth $R/graph/stats/growth_curve.tsv --growth-clip $R/graph/stats/growth_curve_clip.tsv \
  --sharing $R/graph/stats/node_sharing.tsv --sharing-clip $R/graph/stats/node_sharing_clip.tsv \
  --classes $R/orthology/gene_classes/gene_classes_summary.tsv --out $OUT

echo "== Figure 4"
run "$here/make_rnaseq_qc.py" --samples config/samples.tsv --mapping $R/summary/mapping.tsv \
  --share $R/summary/genome_share.tsv --rpvg-dir $R/graph/rpvg --linear-dir $R/linear \
  --salmon-dir $X/salmon_parents --libtype-dir $R/libtype --out $TMP > $TMP/figure4.log
for e in png pdf; do mv $TMP/rnaseq_qc.$e $OUT/figure4.$e; done

echo "== Figure 5"
run "$here/make_figure_scatter.py" --panel "Pummelo ‘Majiayou’=$P1" --panel "Finger lime=$P2" \
  --panel "Pummelo × finger lime=$P3" --orthogroups "$OG" --counts "$(dirname "$OG")/Orthogroups.GeneCount.tsv" \
  --gff $GFF --out $TMP
for e in png pdf; do mv $TMP/graph_vs_linear.$e $OUT/figure5.$e; done

echo "== Figure 6"
run "$here/make_graph_figures.py" --share $R/summary/genome_share.tsv --out $TMP
for e in png pdf; do mv $TMP/genome_share.$e $OUT/figure6.$e; done

echo "== Figure 7"
run "$here/make_figure_simulations.py" --in-graph $S1 --absent $S2 --out $OUT

rm -rf $TMP
echo "== DONE"; ls -l $OUT
