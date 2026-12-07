#!/bin/bash
# Selects the orthogroups that contain the genes of a gene list.
# A gene matches an orthogroup row when its ID appears followed by _P<number>
# (protein ID). Writes the matching orthogroup rows unchanged.
#
# Usage: control_ortho.sh <genes.csv> <orthogroups.tsv> <output.tsv>
#   genes.csv        gene IDs in column 1, with a header row
#   orthogroups.tsv  one orthogroup per line, tab-separated protein IDs

if [ $# -ne 3 ]; then
    echo "Usage: $0 <genes.csv> <orthogroups.tsv> <output.tsv>" >&2
    exit 1
fi

GENES="$1"
ORTHOGROUPS="$2"
OUTPUT="$3"

awk '
BEGIN {
    FS = "\t"
}

# Read genes from the gene list
NR == FNR {
    if (FNR > 1) {
        gsub(/\r/, "", $1)
        genes[$1] = 1
    }
    next
}

# Search the orthogroup table
{
    for (gene in genes) {
        
        # Match the gene ID followed by _P and protein number
        if ($0 ~ gene "_P[0-9]+") {
            print
            break
        }
    }
}
' "$GENES" "$ORTHOGROUPS" > "$OUTPUT"

echo "Done."
echo "Output written to: $OUTPUT"
echo "Number of lines found: $(wc -l < "$OUTPUT")"
