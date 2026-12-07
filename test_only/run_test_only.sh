#!/usr/bin/env bash
# Test-only motif table.
# Compares each test orthogroup's C4-vs-C3 MEME motifs (per-orthogroup query file,
# keeping its own background) with all control C4-vs-C3 MEME motifs using TomTom,
# then builds test_only_motifs.csv with build_test_only_motifs.py.
# Test orthogroups that share input sequences with a control orthogroup
# (og_sequence_overlap.csv) are left out.
#
# Usage: run_test_only.sh [PROJECT_DIR]
#   Needs: PROJECT_DIR/clade_subtraction/{test,control}/per_og_meme/   (run_subtraction.sh)
#          PROJECT_DIR/og_sequence_overlap.csv                         (og_sequence_overlap.py)
#          PROJECT_DIR/dapseq_comparison/test/test_novelty.csv          (classify_novelty.py)
#   Output: PROJECT_DIR/test_only_check/
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "${1:-${PROJECT_DIR:-.}}" && pwd)"
W="$ROOT/test_only_check"
SUB="$ROOT/clade_subtraction"
JOBS=${JOBS:-20}
mkdir -p "$W/tomtom_vs_control" "$W/logs"
cd "$W"

eval "$(conda shell.bash hook)"
conda activate meme_analysis

# Target: all control C4-vs-C3 MEME motifs in one file (uniform background).
# Query list: test orthogroups with motifs, minus those sharing sequences with control.
python - "$SUB" "$ROOT/og_sequence_overlap.csv" <<'PY'
import csv, glob, os, sys
sub, overlap = sys.argv[1], sys.argv[2]
with open("control_all.meme", "w") as out:
    out.write("MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\n")
    out.write("Background letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n")
    for p in sorted(glob.glob(f"{sub}/control/per_og_meme/*_C4vC3_MEME.meme")):
        lines = open(p).readlines()
        start = next((i for i, l in enumerate(lines) if l.startswith("MOTIF")), len(lines))
        out.writelines(lines[start:])
shared = {r["Test_OG"] for r in csv.DictReader(open(overlap))}
ogs = sorted(os.path.basename(p)[:-len("_C4vC3_MEME.meme")]
             for p in glob.glob(f"{sub}/test/per_og_meme/*_C4vC3_MEME.meme"))
with open("ogs.txt", "w") as f:
    f.writelines(og + "\n" for og in ogs if og not in shared)
PY
echo "query orthogroups: $(wc -l < ogs.txt); control motifs: $(grep -c '^MOTIF' control_all.meme)"

xargs -P "$JOBS" -I{} sh -c \
  "tomtom -no-ssc -oc tomtom_vs_control/{}_dir -text -verbosity 1 -min-overlap 6 -dist ed -evalue -thresh 0.01 \
   '$SUB/test/per_og_meme/{}_C4vC3_MEME.meme' control_all.meme > tomtom_vs_control/{}.tsv" < ogs.txt

ndone=$(grep -l '^# Tomtom (Motif Comparison Tool)' tomtom_vs_control/*.tsv | wc -l)
[ "$ndone" -eq "$(wc -l < ogs.txt)" ] || { echo "ERROR: only $ndone of $(wc -l < ogs.txt) TomTom runs completed" >&2; exit 1; }

python "$SCRIPT_DIR/build_test_only_motifs.py" "$ROOT" tomtom_vs_control 2>&1 | tee logs/build.log
