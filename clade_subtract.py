#!/usr/bin/env python3
"""
Clade subtraction: label every C4-vs-C3 MEME motif by whether a similar MEME
motif was also found in the PACMAD-vs-BEP run of the same orthogroup.

For each orthogroup:
  query  = all MEME motifs in <C4 run>/<OG>/<OG>_xst_out/combined.meme
  target = all MEME motifs in <PACMAD run>/<OG>/<OG>_xst_out/combined.meme
  tomtom -thresh 0.01 -dist ed -min-overlap 6 -evalue   (same as tomtom.sh)

Motifs are renamed <OG>_MEME-N, as in finalmeme.py, so the IDs match
final_selected.meme.

Clade_Status per C4 motif:
  CLADE_SHARED  matched a PACMAD-vs-BEP motif of the same orthogroup
  C4_SPECIFIC   orthogroup ran in PACMAD vs BEP, no match
  NOT_TESTED    orthogroup has no PACMAD-vs-BEP result (skipped there)

Usage:
  clade_subtract.py --set NAME --c4 C4_RUN_DIR --pacmad PACMAD_RUN_DIR --out OUT_DIR
                    [--self-test]
"""

import argparse
import csv
import os
import re
import subprocess
import sys

TOMTOM_ARGS = ["-thresh", "0.01", "-dist", "ed", "-min-overlap", "6", "-evalue"]


# ============================================================
# MEME motif extraction
# ============================================================

def extract_meme_motifs(combined_meme, og, out_file):
    """Write the MEME motifs of combined.meme to out_file as <og>_MEME-N.
    Returns the list of new motif IDs."""

    with open(combined_meme) as f:
        lines = f.readlines()

    header = []
    i = 0
    while i < len(lines) and not lines[i].startswith("MOTIF"):
        header.append(lines[i])
        i += 1

    ids = []
    body = []
    keep = False
    for line in lines[i:]:
        if line.startswith("MOTIF"):
            match = re.search(r"MEME-\d+", line)
            keep = match is not None
            if keep:
                new_id = f"{og}_{match.group()}"
                ids.append(new_id)
                body.append(f"MOTIF {new_id}\n")
            continue
        if keep:
            body.append(line)

    with open(out_file, "w") as out:
        out.writelines(header)
        out.writelines(body)

    return ids


def run_tomtom(query, target):
    """Return tomtom rows (dicts) for query vs target."""
    result = subprocess.run(
        ["tomtom", "-text", "-verbosity", "1"] + TOMTOM_ARGS + [query, target],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(f"tomtom failed on {query} vs {target}:\n{result.stderr}")

    rows = []
    lines = [l for l in result.stdout.splitlines() if l.strip() and not l.startswith("#")]
    if not lines:
        return rows
    header = lines[0].lstrip("#").split("\t")
    for line in lines[1:]:
        rows.append(dict(zip(header, line.split("\t"))))
    return rows


# ============================================================
# Per-orthogroup comparison
# ============================================================

def og_dirs(run_dir):
    return sorted(
        d for d in os.listdir(run_dir)
        if d.endswith("_OG") and os.path.isdir(os.path.join(run_dir, d))
    )


def combined_path(run_dir, og):
    return os.path.join(run_dir, og, f"{og}_xst_out", "combined.meme")


def compare(c4_dir, pacmad_dir, work_dir, self_test=False):
    """Returns (matches, tested_ogs, c4_ids_by_og)."""

    os.makedirs(work_dir, exist_ok=True)
    matches = []
    tested = set()
    c4_ids = {}

    for og in og_dirs(c4_dir):
        c4_meme = combined_path(c4_dir, og)
        if not os.path.exists(c4_meme):
            continue

        query = os.path.join(work_dir, f"{og}_C4vC3_MEME.meme")
        c4_ids[og] = extract_meme_motifs(c4_meme, og, query)

        target_src = c4_meme if self_test else combined_path(pacmad_dir, og)
        if not os.path.exists(target_src):
            continue
        tested.add(og)

        target = os.path.join(work_dir, f"{og}_PACMADvBEP_MEME.meme")
        target_ids = extract_meme_motifs(target_src, og, target)

        if not c4_ids[og] or not target_ids:
            continue

        for row in run_tomtom(query, target):
            row["Orthogroup"] = og
            matches.append(row)

    return matches, tested, c4_ids


# ============================================================
# Output
# ============================================================

def best_matches(matches):
    """Query_ID -> (best target, E-value, number of matches)."""
    best = {}
    for row in matches:
        q, t, e = row["Query_ID"], row["Target_ID"], float(row["E-value"])
        if q not in best:
            best[q] = (t, e, 1)
        else:
            bt, be, n = best[q]
            best[q] = (t, e, n + 1) if e < be else (bt, be, n + 1)
    return best


def status_of(motif_uid, og, best, tested):
    if motif_uid in best:
        return "CLADE_SHARED"
    if og in tested:
        return "C4_SPECIFIC"
    return "NOT_TESTED"


def annotate(motif_uid, og, best, tested):
    target, e, n = best.get(motif_uid, ("", "", 0))
    return {
        "Clade_Status": status_of(motif_uid, og, best, tested),
        "Best_PACMADvBEP_Match": target,
        "Best_PACMADvBEP_Evalue": e,
        "N_PACMADvBEP_Matches": n,
    }


NEW_COLS = ["Clade_Status", "Best_PACMADvBEP_Match", "Best_PACMADvBEP_Evalue", "N_PACMADvBEP_Matches"]


def write_flagged_allmotifs(c4_dir, best, tested, out_csv, specific_csv):
    with open(os.path.join(c4_dir, "allmotifs.csv"), newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames + NEW_COLS
        rows = []
        for row in reader:
            uid = f"{row['Orthogroup']}_{row['Motif_ID']}"
            row.update(annotate(uid, row["Orthogroup"], best, tested))
            rows.append(row)

    for path, subset in ((out_csv, rows),
                         (specific_csv, [r for r in rows if r["Clade_Status"] == "C4_SPECIFIC"])):
        with open(path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(subset)
    return rows


# ============================================================
# MAIN
# ============================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--c4", required=True, help="C4-vs-C3 run folder")
    ap.add_argument("--pacmad", required=True, help="PACMAD-vs-BEP run folder")
    ap.add_argument("--out", required=True)
    ap.add_argument("--self-test", action="store_true",
                    help="compare the C4 motifs with themselves (every motif must match itself)")
    args = ap.parse_args()

    out = os.path.join(args.out, args.set)
    os.makedirs(out, exist_ok=True)

    matches, tested, c4_ids = compare(
        args.c4, args.pacmad, os.path.join(out, "per_og_meme"), self_test=args.self_test
    )
    best = best_matches(matches)
    all_ids = [u for ids in c4_ids.values() for u in ids]

    if args.self_test:
        self_hits = {m["Query_ID"] for m in matches if m["Query_ID"] == m["Target_ID"]}
        missing = [u for u in all_ids if u not in self_hits]
        print(f"self-test: {len(all_ids)} motifs, {len(missing)} without a self-match")
        for u in missing[:20]:
            print(f"    {u}")
        sys.exit(1 if missing else 0)

    # all matched pairs
    tsv_fields = ["Orthogroup", "Query_ID", "Target_ID", "Optimal_offset", "p-value",
                  "E-value", "q-value", "Overlap", "Query_consensus", "Target_consensus",
                  "Orientation"]
    with open(os.path.join(out, f"{args.set}_c4_vs_pacmad_tomtom.tsv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=tsv_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(matches)

    rows = write_flagged_allmotifs(
        args.c4, best, tested,
        os.path.join(out, f"{args.set}_allmotifs_clade_flagged.csv"),
        os.path.join(out, f"{args.set}_C4_specific_motifs.csv"),
    )

    n = {s: sum(r["Clade_Status"] == s for r in rows) for s in ("CLADE_SHARED", "C4_SPECIFIC", "NOT_TESTED")}
    c4_ogs = sorted(c4_ids)
    not_tested_ogs = [og for og in c4_ogs if og not in tested]

    lines = [
        f"Set: {args.set}",
        f"  C4-vs-C3 run      : {args.c4}",
        f"  PACMAD-vs-BEP run : {args.pacmad}",
        f"  Orthogroups with C4-vs-C3 motifs        : {len(c4_ogs)}",
        f"  ... also run in PACMAD vs BEP (tested)  : {len(tested)}",
        f"  ... not tested (no PACMAD-vs-BEP result): {len(not_tested_ogs)}",
    ]
    lines += [f"        {og}" for og in not_tested_ogs]
    lines += [
        f"  C4-vs-C3 MEME motifs (allmotifs.csv)    : {len(rows)}",
        f"    CLADE_SHARED : {n['CLADE_SHARED']:5d}" + (f"  ({100 * n['CLADE_SHARED'] / len(rows):.1f}%)" if rows else ""),
        f"    C4_SPECIFIC  : {n['C4_SPECIFIC']:5d}" + (f"  ({100 * n['C4_SPECIFIC'] / len(rows):.1f}%)" if rows else ""),
        f"    NOT_TESTED   : {n['NOT_TESTED']:5d}" + (f"  ({100 * n['NOT_TESTED'] / len(rows):.1f}%)" if rows else ""),
        f"  Matched motif pairs (TomTom)            : {len(matches)}",
    ]
    if len(rows) != len(all_ids):
        lines.append(f"  NOTE: allmotifs.csv has {len(rows)} motifs, combined.meme files have {len(all_ids)}")

    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, f"{args.set}_summary.txt"), "w") as f:
        f.write(text)
    print(text)


if __name__ == "__main__":
    main()
