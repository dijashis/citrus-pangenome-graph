#!/bin/bash
# Draws the final figures of the paper into results_wf/figures_paper, each as PNG (600 dpi) and vector PDF.
# Nothing else is changed.
# Usage, from the project folder (the one that holds results_wf):  bash scripts_paper/run_figures.sh
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
R=results_wf; OUT=$R/figures_paper; TMP=$OUT/tmp
[ -d $R ] || { echo "Run this script from the folder that holds results_wf"; exit 1; }
python3 -c "import matplotlib, pandas, numpy" || { echo "Python 3 with matplotlib, numpy and pandas is needed"; exit 1; }
OG=$(find $R/orthology/orthofinder -path "*Orthogroups/Orthogroups.tsv" | sort | head -1)
GFF=""; for g in CITMAJ CITRE CITME CITMI CITAUS CITAS; do GFF="$GFF $g=inputs/gff/$g.gff3"; done
P1=$R/compare/PRJNA796621/CITMAJ/loci_comparison.tsv
P2=$R/compare/PRJEB94133_father_fingerlime/CITAS/loci_comparison.tsv
P3=$R/compare/PRJNA1219116/CITMAJ+CITAS/loci_comparison.tsv
miss=0
for f in $R/graph/stats/{growth_curve,growth_curve_clip,node_sharing,node_sharing_clip}.tsv \
         $R/orthology/gene_classes/gene_classes_summary.tsv $R/orthology/go/go_enriched_summary.tsv \
         "$OG" $P1 $P2 $P3 $R/summary/genome_share.tsv $R/summary/mapping.tsv config/samples.tsv; do
  [ -s "$f" ] || { echo "MISSING FILE: $f"; miss=1; }
done
[ $miss = 0 ] || exit 1
mkdir -p $TMP
run() { python3 "$here/with_fonts.py" "$@"; }

echo "== Figures 1, 2, 3, S1, S2"
run "$here/make_paper_figures.py" --growth $R/graph/stats/growth_curve.tsv --growth-clip $R/graph/stats/growth_curve_clip.tsv \
  --sharing $R/graph/stats/node_sharing.tsv --sharing-clip $R/graph/stats/node_sharing_clip.tsv \
  --classes $R/orthology/gene_classes/gene_classes_summary.tsv --go $R/orthology/go/go_enriched_summary.tsv --out $OUT

echo "== Figure 4"
run "$here/make_figure_scatter.py" --panel "Pummelo ‘Majiayou’=$P1" --panel "Finger lime=$P2" \
  --panel "Pummelo × finger lime=$P3" --orthogroups "$OG" --counts "$(dirname "$OG")/Orthogroups.GeneCount.tsv" \
  --gff $GFF --out $TMP
for e in png pdf; do mv $TMP/graph_vs_linear.$e $OUT/figure4.$e; done

echo "== Figure 5"
run "$here/make_graph_figures.py" --share $R/summary/genome_share.tsv --out $TMP
for e in png pdf; do mv $TMP/genome_share.$e $OUT/figure5.$e; done

echo "== Figure S3"
run "$here/make_rnaseq_qc.py" --samples config/samples.tsv --mapping $R/summary/mapping.tsv \
  --share $R/summary/genome_share.tsv --rpvg-dir $R/graph/rpvg --linear-dir $R/linear \
  --salmon-dir $R/extra/salmon_parents --libtype-dir $R/libtype --out $TMP > $TMP/figureS3.log
for e in png pdf; do mv $TMP/rnaseq_qc.$e $OUT/figureS3.$e; done
rm -rf $TMP
echo "== DONE"; ls -l $OUT
