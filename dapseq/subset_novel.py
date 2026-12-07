#!/usr/bin/env python3
"""
Write the NOVEL motifs of one set as per-OG query files (original background,
for TomTom queries) and one merged file (for use as a TomTom target).

Usage: subset_novel.py --set test --base dapseq_comparison
Output: <base>/query/<set>_NOVEL_per_og/<OG>.meme, <base>/query/<set>_NOVEL.meme
"""

import argparse
import glob
import os

import pandas as pd


def blocks_of(path):
    header, blocks, cur = [], {}, None
    for line in open(path):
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
    ap.add_argument("--base", required=True)
    a = ap.parse_args()

    d = pd.read_csv(os.path.join(a.base, a.set, f"{a.set}_novelty.csv"))
    novel = set(d.loc[d.Novelty_Label == "NOVEL", "Motif_UID"])
    out_dir = os.path.join(a.base, "query", f"{a.set}_NOVEL_per_og")
    os.makedirs(out_dir, exist_ok=True)
    merged = []
    for f in sorted(glob.glob(os.path.join(a.base, "query", f"{a.set}_C4_specific_per_og", "*.meme"))):
        h, b = blocks_of(f)
        keep = [b[k] for k in b if k in novel]
        if keep:
            with open(os.path.join(out_dir, os.path.basename(f)), "w") as o:
                o.writelines(h)
                for k in keep:
                    o.writelines(k)
            merged += keep
    with open(os.path.join(a.base, "query", f"{a.set}_NOVEL.meme"), "w") as o:
        o.write("MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\n")
        o.write("Background letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n")
        for k in merged:
            o.writelines(k)
    print(f"{a.set}: {len(merged)} NOVEL motifs (expected {len(novel)})")


if __name__ == "__main__":
    main()
