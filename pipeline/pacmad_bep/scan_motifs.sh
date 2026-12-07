#!/bin/bash

mkdir -p fimo_results

output="combined_motif_table.tsv"

echo -e "Gene\tMotif_ID\tMotif_Name\tTotal_BEP_promoters\tBEP_promoters_with_motif\tSequences_with_motif\tBest_pvalue\tBest_qvalue\tBradi_present\tLOC_present" > "$output"

for gene_dir in GRMZM*
do
    gene=$(basename "$gene_dir")

    motif_file="$gene_dir/${gene}_xst_out/xstreme.txt"
    BEP_fasta="$gene_dir/${gene}_BEP.fasta"

    if [ ! -f "$motif_file" ]; then
        echo "Skipping $gene (no motifs)"
        continue
    fi

    echo "Processing $gene"

    clean_fasta="$gene_dir/${gene}_BEP_clean.fasta"

    # --- Fix FASTA headers so FIMO keeps only the first token ---
    awk '/^>/ {print $1; next} {print}' "$BEP_fasta" > "$clean_fasta"

    total_promoters=$(grep -c "^>" "$clean_fasta")

    # detect ortholog presence
    grep -q "Bradi" "$clean_fasta" && bradi_status="YES" || bradi_status="NO"
    grep -q "LOC_Os" "$clean_fasta" && loc_status="YES" || loc_status="NO"

    # run FIMO
    fimo --thresh 1e-6 --oc "fimo_results/$gene" "$motif_file" "$clean_fasta"

    grep "^MOTIF" "$motif_file" | grep "MEME-" > tmp_meme_motifs.txt

    while read line
    do
        motif_name=$(echo "$line" | awk '{print $2}')
        motif_id=$(echo "$line" | awk '{print $3}')

        if [ -f "fimo_results/$gene/fimo.tsv" ]; then

            seqs=$(awk -v m="$motif_id" 'NR>1 && $2==m {print $3}' fimo_results/$gene/fimo.tsv | sort | uniq)

            count=$(echo "$seqs" | grep -c .)

            seq_list=$(echo "$seqs" | paste -sd ";" -)

            best_p=$(awk -v m="$motif_id" 'NR>1 && $2==m {print $8}' fimo_results/$gene/fimo.tsv | sort -g | head -1)

            best_q=$(awk -v m="$motif_id" 'NR>1 && $2==m {print $9}' fimo_results/$gene/fimo.tsv | sort -g | head -1)

        else
            count=0
            seq_list="NA"
            best_p="NA"
            best_q="NA"
        fi

        echo -e "$gene\t$motif_id\t$motif_name\t$total_promoters\t$count\t$seq_list\t$best_p\t$best_q\t$bradi_status\t$loc_status" >> "$output"

    done < tmp_meme_motifs.txt

done

rm tmp_meme_motifs.txt
