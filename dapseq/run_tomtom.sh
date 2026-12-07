#!/usr/bin/env bash
# TomTom of each set's C4_SPECIFIC motifs against a target database
# (the merged DAP-seq database, or JASPAR 2026 CORE plants; run separately so
# JASPAR E-values stay on the same scale as the pipeline).
# Options are the pipeline's (-dist ed -min-overlap 6 -evalue) with -thresh 0.5.
#
# One TomTom process per query motif (-m <id>), run in parallel, each on its
# own orthogroup's query file so the original background is used (TomTom
# E-values depend on the query background, not on the other queries).
#
# Usage: run_tomtom.sh <query dir or .meme file> <target.meme> <out.tsv> [threads]
set -euo pipefail
Q=$1; T=$2; OUT=$3; NP=${4:-22}
OPTS="-thresh 0.5 -dist ed -min-overlap 6 -evalue -text -verbosity 1"

if [[ -d $Q ]]; then files=("$Q"/*.meme); else files=("$Q"); fi
tmp=$(mktemp -d "${OUT}.parts.XXXX")
for f in "${files[@]}"; do
  grep '^MOTIF' "$f" | awk -v f="$f" '{print f"\t"$2}'
done > "$tmp/jobs.txt"
n_q=$(wc -l < "$tmp/jobs.txt")

mkdir "$tmp/out"
awk -F'\t' '{print $1; print $2}' "$tmp/jobs.txt" |
  xargs -d '\n' -n 2 -P "$NP" sh -c "tomtom $OPTS -m \"\$2\" \"\$1\" '$T' > '$tmp/out/'\"\$2\"'.tsv'" _

n_out=$(ls "$tmp/out" | wc -l)
[[ $n_q == "$n_out" ]] || { echo "expected $n_q outputs, got $n_out" >&2; exit 1; }

{ head -1 "$(ls "$tmp"/out/*.tsv | head -1)"
  for f in "$tmp"/out/*.tsv; do grep -v -e '^#' -e '^Query_ID' -e '^$' "$f" || true; done
} > "$OUT"
rm -r "$tmp"
echo "$(basename "$OUT"): $n_q queries, $(($(wc -l < "$OUT") - 1)) hits at E<0.5"
