#!/usr/bin/env python3
"""
Collect the C4_SPECIFIC MEME motifs of one set into a single query file.

Matrices come from clade_subtraction/<set>/per_og_meme/<OG>_C4vC3_MEME.meme,
which already use the IDs <OG>_MEME-N. Nothing is re-extracted from the runs.

Usage: build_queries.py --set NAME --subtraction clade_subtraction/<set> --out query/<set>_C4_specific.meme
"""

import argparse
import csv
import os
import sys


def read_blocks(path):
    """Return (header_lines, {motif_id: block_lines})."""
    with open(path) as f:
        lines = f.readlines()
    header, blocks, cur = [], {}, None
    for line in lines:
        if line.startswith("MOTIF"):
            cur = line.split()[1]
            blocks[cur] = [line]
        elif cur is None:
            header.append(line)
        else:
            blocks[cur].append(line)
    return header, blocks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--subtraction", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    csv_path = os.path.join(a.subtraction, f"{a.set}_C4_specific_motifs.csv")
    with open(csv_path, newline="") as f:
        wanted = [(r["Orthogroup"], f"{r['Orthogroup']}_{r['Motif_ID']}") for r in csv.DictReader(f)]

    out_blocks, header = [], None
    cache = {}
    for og, uid in wanted:
        if og not in cache:
            cache[og] = read_blocks(os.path.join(a.subtraction, "per_og_meme", f"{og}_C4vC3_MEME.meme"))
        h, blocks = cache[og]
        if uid not in blocks:
            sys.exit(f"{uid} not found in per_og_meme for {og}")
        if header is None:
            header = h
        out_blocks.append(blocks[uid])

    # TomTom E-values depend on the query file's background (via pseudocounts),
    # and each OG has its own. So TomTom runs on per-OG files that keep the
    # original header: <out without .meme>_per_og/<OG>.meme. The merged file
    # (uniform background) is only for FIMO / browsing, not for TomTom.
    per_og = a.out[:-5] + "_per_og"
    os.makedirs(per_og, exist_ok=True)
    by_og = {}
    for (og, uid), b in zip(wanted, out_blocks):
        by_og.setdefault(og, []).append(b)
    for og, blocks in by_og.items():
        with open(os.path.join(per_og, f"{og}.meme"), "w") as out:
            out.writelines(cache[og][0])
            for b in blocks:
                out.writelines(b)

    with open(a.out, "w") as out:
        out.write("MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\n")
        out.write("Background letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n")
        for b in out_blocks:
            out.writelines(b)
    print(f"{a.set}: {len(out_blocks)} motifs from {len(cache)} orthogroups -> {a.out}, {per_og}/")


if __name__ == "__main__":
    main()
