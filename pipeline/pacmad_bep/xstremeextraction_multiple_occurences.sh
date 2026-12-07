#!/bin/bash

set -e

BASE="$(cd "$(dirname "$0")" && pwd)"
output="meme_positions.tsv"

echo -e "Gene\tMotif_ID\tSequence\tStrand\tStart\tp_value\tOccurrence_Number\tTotal_Occurrences_In_Sequence\tOccurrence_Class" > "$output"

for dir in "$BASE"/GRMZM*
do
    [ -d "$dir" ] || continue

    gene=$(basename "$dir")
    meme_file="$dir/${gene}_xst_out/meme_out/meme.txt"

    if [ ! -f "$meme_file" ]; then
        echo "⚠️ Skipping $gene (meme.txt NOT found at $meme_file)"
        continue
    fi

    echo "✅ Processing $gene"

    awk -v g="$gene" '
    BEGIN {
        FS="[[:space:]]+"
        OFS="\t"
        motif=""
        read_data=0
    }

    /Motif .* MEME-[0-9]+/ {
        for (i=1; i<=NF; i++) {
            if ($i ~ /^MEME-/)
                motif=$i
        }
        next
    }

    /^[-]+[[:space:]]+[-]+/ {
        read_data=1
        next
    }

    /^-+$/ && read_data == 1 {
        read_data=0
        next
    }

    read_data == 1 && NF >= 4 {
        seq=$1
        strand=$2
        start=$3
        pval=$4

        if (seq != "Sequence" && motif != "" &&
            (strand == "+" || strand == "-")) {

            key=motif SUBSEP seq
            count[key]++

            row_n++
            row_motif[row_n]=motif
            row_seq[row_n]=seq
            row_strand[row_n]=strand
            row_start[row_n]=start
            row_pval[row_n]=pval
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

            print g, row_motif[i], row_seq[i], row_strand[i],
                  row_start[i], row_pval[i],
                  occurrence_seen[key], total, class
        }
    }
    ' "$meme_file" >> "$output"
done

echo "🎉 Done. Output: $output"

