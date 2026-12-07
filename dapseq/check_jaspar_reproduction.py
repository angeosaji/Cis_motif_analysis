#!/usr/bin/env python3
"""
Check that the JASPAR TomTom of the C4_SPECIFIC motifs (run_tomtom.sh), filtered at E < 0.01,
gives the same hits as the pipeline's per-OG <OG>/tomtom_out/tomtom.tsv
(MEME motifs only, mapped to <OG>_MEME-N through map.tsv).

Usage: check_jaspar_reproduction.py --set test --base dapseq_comparison --run test_c4_c3
                                    --subtraction clade_subtraction/test
"""

import argparse
import os
import re

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--subtraction", required=True)
    a = ap.parse_args()

    spec = pd.read_csv(os.path.join(a.subtraction, f"{a.set}_C4_specific_motifs.csv"))
    uids = set(spec["Orthogroup"] + "_" + spec["Motif_ID"])
    ogs = set(spec["Orthogroup"])

    old = []
    for og in sorted(ogs):
        t = os.path.join(a.run, og, "tomtom_out", "tomtom.tsv")
        m = os.path.join(a.run, og, "tomtom_out", "map.tsv")
        if not (os.path.exists(t) and os.path.exists(m)):
            continue
        mp = {}
        for line in open(m):
            k, v = line.rstrip("\n").split("\t")[:2]
            mm = re.search(r"MEME-\d+$", v)
            if mm:
                mp[k] = f"{og}_{mm.group()}"
        df = pd.read_csv(t, sep="\t", comment="#", dtype={"Query_ID": str}).dropna(subset=["Target_ID"])
        df["UID"] = df["Query_ID"].map(mp)
        old.append(df.dropna(subset=["UID"]))
    old = pd.concat(old)
    old = old[old["UID"].isin(uids) & (old["E-value"].astype(float) < 0.01)]

    new = pd.read_csv(os.path.join(a.base, a.set, "tomtom", f"{a.set}_vs_jaspar.tsv"), sep="\t", comment="#")
    new = new.dropna(subset=["Target_ID"])
    new = new[new["E-value"].astype(float) < 0.01].rename(columns={"Query_ID": "UID"})

    ko = set(zip(old["UID"], old["Target_ID"]))
    kn = set(zip(new["UID"], new["Target_ID"]))
    both = old.merge(new, on=["UID", "Target_ID"], suffixes=("_old", "_new"))
    rel = (both["E-value_old"].astype(float) - both["E-value_new"].astype(float)).abs() / both["E-value_old"].astype(float)

    print(f"== {a.set}: pipeline hits {len(ko)}, new hits {len(kn)}, shared {len(ko & kn)}")
    print(f"   only pipeline: {len(ko - kn)}  only new: {len(kn - ko)}")
    if len(both):
        print(f"   E-value relative difference: max {rel.max():.3g}, median {rel.median():.3g}")
    for x in sorted(ko ^ kn)[:10]:
        print("   differs:", x)
    ok = ko == kn and (len(both) == 0 or rel.max() < 0.05)
    print("   PASS" if ok else "   CHECK")


if __name__ == "__main__":
    main()
