#!/bin/bash

set -e

BASE="$(cd "$(dirname "$0")" && pwd)"
FIMO_BASE="$BASE/fimo_results"
output="fimo_bep_positions.tsv"

echo -e "Gene\tMotif_ID\tSequence\tStart\tEnd\tStrand\tp_value\tq_value\tOccurrence_Number\tTotal_Occurrences_In_Sequence\tOccurrence_Class" > "$output"

for dir in "$BASE"/GRMZM*
do
    [ -d "$dir" ] || continue

    gene=$(basename "$dir")
    fimo_file="$FIMO_BASE/$gene/fimo.tsv"

    if [ ! -f "$fimo_file" ]; then
        echo "⚠️ Skipping $gene (fimo.tsv NOT found at $fimo_file)"
        continue
    fi

    echo "✅ Processing $gene"

    awk -v g="$gene" '
    BEGIN { FS=OFS="\t" }

    NR == 1 { next }

    {
        if (NF >= 9) {
            motif=$2
            seq=$3
            start=$4
            end=$5
            strand=$6
            pval=$8
            qval=$9

            key=motif SUBSEP seq
            count[key]++

            row_n++
            row_motif[row_n]=motif
            row_seq[row_n]=seq
            row_start[row_n]=start
            row_end[row_n]=end
            row_strand[row_n]=strand
            row_pval[row_n]=pval
            row_qval[row_n]=qval
            row_key[row_n]=key
        }
    }

    END {
        for (i=1; i<=row_n; i++) {
            key=row_key[i]
            occurrence_seen[key]++
            total=count[key]

            if (total > 1)
                class="Multiple"
            else
                class="Single"

            print g, row_motif[i], row_seq[i],
                  row_start[i], row_end[i], row_strand[i],
                  row_pval[i], row_qval[i],
                  occurrence_seen[key], total, class
        }
    }
    ' "$fimo_file" >> "$output"
done

echo "🎉 Done. Output: $output"

