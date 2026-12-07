#!/usr/bin/env bash
# Consistency check of the merged DAP-seq database (check_db_consistency.py).
# Prepares the inputs in <base>/checks/:
#   huo.meme, galli.meme          Huo and Galli motifs of db/dapseq_all.meme
#   huo_vs_galli.tsv              TomTom Huo vs Galli (run_tomtom.sh, E < 0.5)
#   jaspar_maize_dap_ids.txt      JASPAR matrices from maize DAP-seq / ampDAP-seq (metadata)
#   jaspar_maize_dap.meme         those matrices present in the JASPAR MEME file
#   jaspar_maizeDAP_vs_dapseq.tsv TomTom JASPAR maize DAP matrices vs the merged database
# then runs check_db_consistency.py.
#
# Usage: run_db_consistency.sh <dapseq_comparison dir> <JASPAR2026_CORE_plants.meme> <jaspar_plants_metadata.csv> [threads]
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE=$1; JASPAR=$2; META=$3; NP=${4:-22}
C="$BASE/checks"
mkdir -p "$C"

python - "$BASE/db/dapseq_all.meme" "$JASPAR" "$META" "$C" <<'PY'
import sys
import pandas as pd

db, jaspar, meta, c = sys.argv[1:]


def blocks(path):
    head, out, cur = [], {}, None
    for line in open(path):
        if line.startswith("MOTIF"):
            cur = line.split()[1]
            out[cur] = [line]
        elif cur is None:
            head.append(line)
        else:
            out[cur].append(line)
    return head, out


def write(path, head, bl, keep):
    with open(path, "w") as f:
        f.writelines(head)
        for k, b in bl.items():
            if keep(k):
                f.writelines(b)


head, bl = blocks(db)
write(f"{c}/huo.meme", head, bl, lambda k: k.startswith("HUO__"))
write(f"{c}/galli.meme", head, bl, lambda k: k.startswith("GALLI__"))

m = pd.read_csv(meta, sep="\t", dtype=str)
ids = m[m.species.str.contains("Zea mays", na=False) & m.type.str.contains("DAP", na=False)].matrix_id
with open(f"{c}/jaspar_maize_dap_ids.txt", "w") as f:
    f.writelines(i + "\n" for i in ids)
jhead, jbl = blocks(jaspar)
write(f"{c}/jaspar_maize_dap.meme", jhead, jbl, lambda k: k in set(ids))
PY

bash "$SCRIPT_DIR/run_tomtom.sh" "$C/huo.meme" "$C/galli.meme" "$C/huo_vs_galli.tsv" "$NP"
bash "$SCRIPT_DIR/run_tomtom.sh" "$C/jaspar_maize_dap.meme" "$BASE/db/dapseq_all.meme" "$C/jaspar_maizeDAP_vs_dapseq.tsv" "$NP"
python "$SCRIPT_DIR/check_db_consistency.py" --base "$BASE" --jaspar-meta "$META"
