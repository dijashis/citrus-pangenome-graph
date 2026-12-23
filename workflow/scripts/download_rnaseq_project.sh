#!/bin/bash
# Downloads the RNA-Seq runs of ONE ENA project (several projects can run in parallel).
# A file is written as .part and renamed only when complete.
set -euo pipefail
PRJ=$1; ROLE=$2
PROJECT=${PROJECT:-$(pwd)}   # project folder (default: current folder)
OUT=$PROJECT/data/rnaseq_validation/$PRJ
SHEET=$PROJECT/results/rnaseq_validation/samplesheet_$PRJ.tsv
mkdir -p "$OUT" "$(dirname "$SHEET")"
FIELDS=run_accession,sample_title,library_strategy,library_layout,instrument_model,read_count,fastq_ftp
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$PRJ&result=read_run&fields=$FIELDS&format=tsv" > "$OUT/filereport.tsv"
echo -e "project\trole\trun\tsample_title\tlayout\tinstrument\treads\tfastq_1\tfastq_2" > "$SHEET"
n=$(awk -F'\t' 'NR>1 && $3=="RNA-Seq"' "$OUT/filereport.tsv" | wc -l)
echo "$PRJ: $n RNA-Seq runs"
# tabs -> | so that empty fields are kept (bash merges consecutive tabs)
awk -F'\t' -v OFS='|' 'NR>1 && $3=="RNA-Seq" {$1=$1; print}' "$OUT/filereport.tsv" |
while IFS='|' read -r RUN TITLE STRAT LAYOUT INSTR NREADS FTP; do
    F1=""; F2=""
    for url in ${FTP//;/ }; do
        f=$OUT/$(basename "$url")
        if [[ ! -s "$f" ]]; then
            wget -c -q -O "$f.part" "https://$url" || wget -c -q -O "$f.part" "ftp://$url"
            gzip -t "$f.part" && mv "$f.part" "$f"
        fi
        [[ "$f" == *_2.fastq.gz ]] && F2=$f || F1=$f
    done
    [[ -z "$F1" ]] && echo "WARNING $RUN: no fastq downloaded"
    echo -e "$PRJ\t$ROLE\t$RUN\t$TITLE\t$LAYOUT\t$INSTR\t$NREADS\t$F1\t$F2" >> "$SHEET"
    echo "$(date +%H:%M) $PRJ $RUN done"
done
chmod -R g+rwX "$OUT" "$SHEET"
echo "$PRJ finished"; du -sh "$OUT"
