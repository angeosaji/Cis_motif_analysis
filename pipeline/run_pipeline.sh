#!/bin/bash
# Runs the motif pipeline (steps 1-9) in one run folder created by setup_run.sh.
# Comparison-specific settings (group names, positions script) are read from
# run_config.sh in the run folder. Progress: PIPELINE_STATUS and logs/.
#
# Usage: <run_dir>/run_pipeline.sh   (JOBS=<n> sets the number of parallel XSTREME jobs)

set -o pipefail

cd "$(dirname "$0")" || exit 1
RUN_DIR="$(pwd)"
RUN_NAME="$(basename "$RUN_DIR")"
JOBS=${JOBS:-20}

# Provides: COMPARISON, PRIMARY, CONTROL, POSITIONS_SCRIPT, POSITIONS_OUT
source ./run_config.sh || { echo "run_config.sh missing" >&2; exit 1; }

mkdir -p logs/xstreme

log() {
    echo "[$(date '+%F %T')] $*" | tee -a logs/pipeline.log
}

status() {
    echo "$* ($(date '+%F %T'))" > PIPELINE_STATUS
    log "STATUS: $*"
}

run_step() {
    # run_step <n> <name> <command...>
    local n="$1" name="$2"
    shift 2
    status "RUNNING step $n: $name"
    if "$@" > "logs/step${n}_${name}.log" 2>&1; then
        log "step $n ($name) finished OK"
    else
        status "FAILED at step $n: $name (see logs/step${n}_${name}.log)"
        exit 1
    fi
}

# ---------------------------------------------------------
# Environment
# ---------------------------------------------------------
eval "$(conda shell.bash hook)"
conda activate meme_analysis || { status "FAILED: could not activate meme_analysis"; exit 1; }

log "Pipeline started in $RUN_DIR - $COMPARISON"
log "xstreme $(xstreme --version), fimo $(fimo --version), tomtom $(tomtom -version)"

# ---------------------------------------------------------
# Step 1: split each orthogroup by group and run XSTREME (in parallel)
# ---------------------------------------------------------
n_fasta=$(ls *_OG.fasta 2>/dev/null | wc -l)
status "RUNNING step 1: xstreme on $n_fasta orthogroups ($JOBS in parallel)"

ls *_OG.fasta 2>/dev/null | xargs -P "$JOBS" -I{} bash -c \
    './run_one_og.sh "$1" > "logs/xstreme/${1%.fasta}.log" 2>&1; rc=$?; echo "[$(date "+%F %T")] finished ${1%.fasta} (exit $rc)" >> logs/xstreme_progress.log' _ {}

n_done=$(ls -d GRMZM*_OG/*_xst_out/xstreme.txt 2>/dev/null | wc -l)
n_skip=$(grep -l "^Skipping" logs/xstreme/*.log 2>/dev/null | wc -l)
bad_status_files() {
    # progress_log.txt files with a non-zero status, ignoring the SEA sub-steps
    # (sea_disc, distr_sea), which do not affect the MEME/STREME output.
    grep -l -E "name: [a-z_0-9]+ +status: [^0]" GRMZM*_OG/*_xst_out/progress_log.txt 2>/dev/null | while read -r f; do
        grep -E "status: [^0]" "$f" | grep -qvE "name: (sea_disc|distr_sea) " && echo "$f"
    done
}
n_bad_status=$(bad_status_files | wc -l)
log "step 1 (xstreme) finished: $n_done with xstreme.txt, $n_skip skipped, $n_bad_status with unexpected non-zero status in progress_log"

# Every input sequence must land in exactly one group
split_check() {
    for d in GRMZM*_OG; do
        t=$(grep -c "^>" "$d/$d.fasta")
        p=$(grep -c "^>" "$d/${d}_${PRIMARY}.fasta")
        c=$(grep -c "^>" "$d/${d}_${CONTROL}.fasta")
        [ $((p + c)) -eq "$t" ] || echo "    $d: total=$t ${PRIMARY}=$p ${CONTROL}=$c"
    done
}
n_split_bad=$(split_check | wc -l)
log "split check: $n_split_bad orthogroups where ${PRIMARY}+${CONTROL} != total sequences"

# ---------------------------------------------------------
# Steps 2-9: downstream steps
# ---------------------------------------------------------
run_step 2 tomtom            bash tomtom.sh
run_step 3 fixtomtomres      bash fixtomtomres.sh
run_step 4 scan_motifs       bash scan_motifs.sh
run_step 5 finalmeme         python finalmeme.py
run_step 6 allmotifs         python allmotifs.py
run_step 7 meme_positions    bash xstremeextraction_multiple_occurences.sh
run_step 8 "${POSITIONS_SCRIPT%.sh}" bash "$POSITIONS_SCRIPT"
run_step 9 cleaner_multiple  bash cleaner_multiple.sh

# ---------------------------------------------------------
# Step 10: README_run.txt with run details and checks
# ---------------------------------------------------------
status "RUNNING step 10: writing README_run.txt"
conda env export -n meme_analysis > logs/meme_analysis_env.yml 2>/dev/null

{
cat <<EOF
$COMPARISON run of the C4 cis-motif pipeline
============================================
Run folder : $RUN_NAME
Finished   : $(date '+%F %T')
Tools      : MEME Suite $(xstreme --version), xmlstarlet, python $(python --version 2>&1 | cut -d' ' -f2), pandas $(python -c 'import pandas; print(pandas.__version__)')
Conda env  : meme_analysis (full export in logs/meme_analysis_env.yml)
Comparison : primary (--p) = $PRIMARY, control (--n) = $CONTROL (prefixes in run_one_og.sh)
Input      : $n_fasta orthogroup FASTAs (2 kb upstream promoters)

Steps
-----
 1. run_one_og.sh via xargs -P $JOBS, one orthogroup per call
    (XSTREME --evt 0.05 --minw 5 --maxw 30 --meme-mod anr; default --seed 0)
 2. tomtom.sh                         -> <OG>/tomtom_out/
 3. fixtomtomres.sh                   -> combined_tomtom.tsv
 4. scan_motifs.sh                    -> fimo_results/, combined_motif_table.tsv
 5. finalmeme.py                      -> final_selected.meme
 6. allmotifs.py                      -> allmotifs.csv, motif_occurrence.csv
 7. xstremeextraction_multiple_occurences.sh -> meme_positions.tsv
 8. $POSITIONS_SCRIPT$(printf '%*s' $((30 - ${#POSITIONS_SCRIPT})) '')-> $POSITIONS_OUT
 9. cleaner_multiple.sh               -> meme_filtered.tsv, fimo_filtered.tsv
Console output for each step is in logs/.

Notes
-----
- XSTREME runs MEME on the primary sequences only; the control set is used by
  STREME and SEA.
- The SEA sub-steps inside XSTREME (sea_disc, distr_sea) may exit with a
  non-zero status; MEME, STREME, combined.meme and xstreme.txt are unaffected.

Checks
------
EOF
echo "Orthogroups with xstreme.txt      : $n_done"
echo "Orthogroups skipped (<2 $PRIMARY or $CONTROL) : $n_skip"
grep -h "^Skipping" logs/xstreme/*.log 2>/dev/null | sed 's/^/    /'
echo "progress_log.txt with unexpected non-zero status (excl. sea_disc/distr_sea): $n_bad_status"
bad_status_files | sed 's/^/    /'
echo "Orthogroups where ${PRIMARY}+${CONTROL} != total sequences: $n_split_bad"
split_check
echo "Orthogroups without xstreme.txt and not skipped:"
for d in GRMZM*_OG; do
    [ -f "$d/${d}_xst_out/xstreme.txt" ] && continue
    grep -q "^Skipping" "logs/xstreme/$d.log" 2>/dev/null && continue
    echo "    $d"
done
echo
echo "Group sizes per orthogroup are in logs/xstreme/<OG>.log (first line)."
echo
echo "Row counts (lines incl. header):"
for f in allmotifs.csv motif_occurrence.csv combined_tomtom.tsv combined_motif_table.tsv \
         meme_positions.tsv "$POSITIONS_OUT" meme_filtered.tsv fimo_filtered.tsv; do
    printf "    %-28s %s\n" "$f" "$(wc -l < "$f" 2>/dev/null || echo MISSING)"
done
echo "    final_selected.meme motifs   $(grep -c '^MOTIF' final_selected.meme 2>/dev/null)"
} > README_run.txt

log "README_run.txt written"
status "DONE"
