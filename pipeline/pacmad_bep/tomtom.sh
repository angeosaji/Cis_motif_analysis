for gene_dir in GRMZM*
do
    gene=$(basename "$gene_dir")

    motif_file="$gene_dir/${gene}_xst_out/combined.meme"
    out_dir="$gene_dir/tomtom_out"

    if [ ! -f "$motif_file" ]; then
        echo "Skipping $gene (no motif file)"
        continue
    fi

    echo "Running TOMTOM for $gene"

    tomtom \
      -oc "$out_dir" \
      -thresh 0.01 \
      -dist ed \
      -min-overlap 6 \
      -evalue \
      "$motif_file" \
      JASPAR2026_CORE_plants.meme

done
