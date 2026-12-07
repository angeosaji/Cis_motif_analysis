#!/bin/bash
# Runs clade_subtract.py for the C4-vs-C3 / PACMAD-vs-BEP run pairs of each
# gene set and writes SUBTRACTION_SUMMARY.txt.
#
# Usage: run_subtraction.sh [PROJECT_DIR]
#   PROJECT_DIR (default: current directory) holds the run folders
#   <set>_c4_c3 and <set>_pacmad_bep for set = poscontrol, test, control.
#   Results go to PROJECT_DIR/clade_subtraction/<set>/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "${1:-${PROJECT_DIR:-.}}" && pwd)"
OUT="$ROOT/clade_subtraction"
mkdir -p "$OUT/logs"
cd "$OUT"

eval "$(conda shell.bash hook)"
conda activate meme_analysis

# Sanity check: every positive-control motif must match itself
python "$SCRIPT_DIR/clade_subtract.py" --set selftest_poscontrol \
    --c4 "$ROOT/poscontrol_c4_c3" \
    --pacmad "$ROOT/poscontrol_c4_c3" \
    --out "$OUT/logs" --self-test 2>&1 | tee logs/selftest.log
rm -rf "$OUT/logs/selftest_poscontrol"

for s in poscontrol test control; do
    python "$SCRIPT_DIR/clade_subtract.py" --set "$s" \
        --c4 "$ROOT/${s}_c4_c3" \
        --pacmad "$ROOT/${s}_pacmad_bep" \
        --out "$OUT" > "logs/$s.log" 2>&1
done

{
cat <<EOF
Clade subtraction: C4-vs-C3 MEME motifs vs PACMAD-vs-BEP MEME motifs
=====================================================================
Finished : $(date '+%F %T')
Method   : per orthogroup, TomTom (MEME Suite $(tomtom -version))
           query  = all MEME motifs of the C4-vs-C3 run   (combined.meme, renamed <OG>_MEME-N)
           target = all MEME motifs of the PACMAD-vs-BEP run, same orthogroup
           options: -thresh 0.01 -dist ed -min-overlap 6 -evalue   (as tomtom.sh)
Labels   : CLADE_SHARED  matched a PACMAD-vs-BEP motif of the same orthogroup
           C4_SPECIFIC   tested, no match
           NOT_TESTED    orthogroup has no PACMAD-vs-BEP result (<2 BEP or PACMAD seqs)
Self-test: $(cat logs/selftest.log)

Outputs per set (<set>/):
  <set>_allmotifs_clade_flagged.csv   C4-vs-C3 allmotifs.csv + Clade_Status, best match
  <set>_C4_specific_motifs.csv        rows with Clade_Status = C4_SPECIFIC
  <set>_c4_vs_pacmad_tomtom.tsv       all matched motif pairs
  per_og_meme/                        the renamed MEME motif files used for TomTom

EOF
for s in poscontrol test control; do
    cat "$s/${s}_summary.txt"
    echo
done
} > SUBTRACTION_SUMMARY.txt

cat SUBTRACTION_SUMMARY.txt
