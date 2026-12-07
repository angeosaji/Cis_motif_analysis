#!/bin/bash
# Creates a run folder for one comparison: copies the orthogroup FASTAs, the
# step scripts for that comparison, run_pipeline.sh and the JASPAR motif file,
# and writes run_config.sh (read by run_pipeline.sh).
#
# Usage: setup_run.sh <c4_c3|pacmad_bep> <fasta_dir> <run_dir> <JASPAR2026_CORE_plants.meme>
#
#   fasta_dir  folder with one FASTA per orthogroup, named GRMZM<id>_OG.fasta
#              (2 kb upstream promoters of all species; headers start with the
#              species prefix, see README.md)
#   run_dir    new folder to create (must not exist)

set -euo pipefail

if [ $# -ne 4 ]; then
    echo "Usage: $0 <c4_c3|pacmad_bep> <fasta_dir> <run_dir> <jaspar.meme>" >&2
    exit 1
fi

kind="$1" fasta_dir="$2" dir="$3" jaspar="$4"
SCRIPTS="$(cd "$(dirname "$0")" && pwd)"

case "$kind" in
    c4_c3|pacmad_bep) ;;
    *) echo "ERROR: comparison must be c4_c3 or pacmad_bep" >&2; exit 1 ;;
esac

if [ -e "$dir" ]; then
    echo "ERROR: $dir already exists" >&2
    exit 1
fi

mkdir -p "$dir"
cp -p "$SCRIPTS/$kind"/* "$dir/"
cp -p "$SCRIPTS/run_pipeline.sh" "$dir/"
cp -p "$jaspar" "$dir/JASPAR2026_CORE_plants.meme"
cp -p "$fasta_dir"/*_OG.fasta "$dir/"
chmod +x "$dir"/*.sh

# Comparison-specific settings used by run_pipeline.sh
if [ "$kind" = c4_c3 ]; then
    cat > "$dir/run_config.sh" <<EOF
COMPARISON="C4 vs C3"
PRIMARY="C4"
CONTROL="C3"
POSITIONS_SCRIPT="c3location.sh"
POSITIONS_OUT="fimo_c3_positions.tsv"
EOF
else
    cat > "$dir/run_config.sh" <<EOF
COMPARISON="PACMAD vs BEP"
PRIMARY="PACMAD"
CONTROL="BEP"
POSITIONS_SCRIPT="bep_location.sh"
POSITIONS_OUT="fimo_bep_positions.tsv"
EOF
fi

echo "$dir: $(ls "$dir"/*_OG.fasta | wc -l) orthogroup FASTAs ($kind)"
