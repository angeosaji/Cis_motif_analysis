#!/bin/bash

# Output file
output="combined_tomtom.tsv"

# Write header (we'll append Gene + Motif_ID later)
echo -e "Gene\t$(head -n 1 */tomtom_out/tomtom.tsv | head -n 1)\tMotif_ID" > "$output"

# Loop through each gene directory
for dir in */tomtom_out; do
    
    xml="$dir/tomtom.xml"
    tsv="$dir/tomtom.tsv"
    
    # Skip if missing files
    [[ -f "$xml" && -f "$tsv" ]] || continue
    
    gene=$(basename $(dirname "$dir"))
    
    # --- Step 1: build mapping ---
    # Query_ID → MEME-ID
    xmlstarlet sel -t -m "//queries/motif" \
      -v "@id" -o "," -v "@alt" -n "$xml" \
    | sed -E 's/.*,((MEME-[0-9]+))$/\1,\2/' \
    | awk -F',' '{print $1"\t"$2}' > "$dir/map.tsv"
    
    # --- Step 2: fix tomtom.tsv ---
    awk -v gene="$gene" 'BEGIN{FS=OFS="\t"}
    NR==FNR {
        map[$1]=$2
        next
    }
    FNR==1 {next}  # skip header
    {
        motif = map[$1]   # assuming Query_ID is column 1
        print gene, $0, motif
    }' "$dir/map.tsv" "$tsv" >> "$output"

done
