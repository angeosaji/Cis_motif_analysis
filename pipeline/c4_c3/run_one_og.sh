#!/bin/bash
# Splits one orthogroup FASTA into C4 and C3 sequences by header prefix and runs
# XSTREME (C4 = primary, C3 = control) if both groups have at least 2 sequences.
# Usage: run_one_og.sh <OG>.fasta   (called by run_pipeline.sh, one orthogroup per process)

shopt -s nullglob

# Species prefixes
C4_PREFIXES="GRM|AC1|AC2|ELE|Sev|Uro|Pah|Pav"
C3_PREFIXES="Bra|Cha|LOC|OEL"

fasta="$1"

    base="${fasta%.fasta}"

    mkdir -p "$base"

    mv "$fasta" "$base/"

    cd "$base" || exit

    c4="${base}_C4.fasta"
    c3="${base}_C3.fasta"

    > "$c4"
    > "$c3"

    awk -v c4="$C4_PREFIXES" -v c3="$C3_PREFIXES" '
    BEGIN{
        outfile=""
    }

    /^>/{
        header=$0

        if(header ~ "^>(" c4 ")"){
            outfile="'$c4'"
        }
        else if(header ~ "^>(" c3 ")"){
            outfile="'$c3'"
        }
        else{
            outfile=""
        }
    }

    {
        if(outfile!="")
            print >> outfile
    }
    ' "$base.fasta"

    c4n=$(grep -c "^>" "$c4")
    c3n=$(grep -c "^>" "$c3")

    echo "$base : C4=$c4n  C3=$c3n"

    if [[ $c4n -ge 2 && $c3n -ge 2 ]]; then

        xstreme \
            --p "$c4" \
            --n "$c3" \
            --evt 0.05 \
            --minw 5 \
            --maxw 30 \
            --meme-mod anr \
            --o "${base}_xst_out"

    else
        echo "Skipping $base (not enough sequences)"
    fi
