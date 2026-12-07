#!/bin/bash

set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

ALL="allmotifs.csv"
MEME="meme_positions.tsv"
FIMO="fimo_bep_positions.tsv"

MEME_OUT="meme_filtered.tsv"
FIMO_OUT="fimo_filtered.tsv"

for file in "$ALL" "$MEME" "$FIMO"
do
    if [[ ! -f "$file" ]]; then
        echo "ERROR: File not found:"
        echo "       $SCRIPT_DIR/$file"
        exit 1
    fi
done

echo "Working directory:"
echo "  $SCRIPT_DIR"
echo

echo "Input files:"
echo "  $ALL"
echo "  $MEME"
echo "  $FIMO"
echo

echo "Building motif lookup table..."

awk -F',' '
NR > 1 {
    gsub(/\r/, "", $1)
    gsub(/\r/, "", $2)
    gsub(/^[ \t]+|[ \t]+$/, "", $1)
    gsub(/^[ \t]+|[ \t]+$/, "", $2)
    valid[$1 "\t" $2] = 1
}
END {
    for (key in valid)
        print key
}
' "$ALL" > allmotifs_lookup.tsv

LOOKUP_N=$(wc -l < allmotifs_lookup.tsv)
echo "  Unique Orthogroup/Motif combinations: $LOOKUP_N"
echo

echo "Filtering MEME positions..."

awk -F'\t' '
NR == FNR {
    valid[$1 "\t" $2] = 1
    next
}
FNR == 1 {
    print
    next
}
{
    key=$1 "\t" $2
    if (key in valid) {
        print
        count++
    }
}
END {
    print "MEME matching rows:", count > "/dev/stderr"
}
' allmotifs_lookup.tsv "$MEME" > "$MEME_OUT"

echo "Filtering FIMO BEP positions..."

awk -F'\t' '
NR == FNR {
    valid[$1 "\t" $2] = 1
    next
}
FNR == 1 {
    print
    next
}
{
    key=$1 "\t" $2
    if (key in valid) {
        print
        count++
    }
}
END {
    print "FIMO matching rows:", count > "/dev/stderr"
}
' allmotifs_lookup.tsv "$FIMO" > "$FIMO_OUT"

rm -f allmotifs_lookup.tsv

echo
echo "=============================================="
echo "Filtering complete"
echo "=============================================="

echo
echo "MEME:"
echo "  Input : $MEME"
echo "  Output: $MEME_OUT"

echo
echo "FIMO:"
echo "  Input : $FIMO"
echo "  Output: $FIMO_OUT"

echo
echo "Number of lines:"
wc -l "$MEME_OUT" "$FIMO_OUT"
