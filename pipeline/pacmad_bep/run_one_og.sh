#!/bin/bash
# Splits one orthogroup FASTA into PACMAD and BEP sequences by header prefix and runs
# XSTREME (PACMAD = primary, BEP = control) if both groups have at least 2 sequences.
# Usage: run_one_og.sh <OG>.fasta   (called by run_pipeline.sh, one orthogroup per process)

shopt -s nullglob

# Clade prefixes (PACMAD = primary, BEP = control)
PACMAD_PREFIXES="GRM|AC1|AC2|ELE|Sev|Uro|Pah|Pav|Cha|OEL"
BEP_PREFIXES="Bra|LOC"

fasta="$1"

    base="${fasta%.fasta}"

    mkdir -p "$base"

    mv "$fasta" "$base/"

    cd "$base" || exit

    pacmad="${base}_PACMAD.fasta"
    bep="${base}_BEP.fasta"

    > "$pacmad"
    > "$bep"

    awk -v pacmad="$PACMAD_PREFIXES" -v bep="$BEP_PREFIXES" '
    BEGIN{
        outfile=""
    }

    /^>/{
        header=$0

        if(header ~ "^>(" pacmad ")"){
            outfile="'$pacmad'"
        }
        else if(header ~ "^>(" bep ")"){
            outfile="'$bep'"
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

    pacmadn=$(grep -c "^>" "$pacmad")
    bepn=$(grep -c "^>" "$bep")

    echo "$base : PACMAD=$pacmadn  BEP=$bepn"

    if [[ $pacmadn -ge 2 && $bepn -ge 2 ]]; then

        xstreme \
            --p "$pacmad" \
            --n "$bep" \
            --evt 0.05 \
            --minw 5 \
            --maxw 30 \
            --meme-mod anr \
            --o "${base}_xst_out"

    else
        echo "Skipping $base (not enough sequences)"
    fi
