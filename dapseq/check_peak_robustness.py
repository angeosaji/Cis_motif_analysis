#!/usr/bin/env python
"""Robustness of the pooled peak-support group results.

Uses the sites and summit windows of peak_support.py (peaks/all_sites.tsv) and re-tests the key groups
with two nulls:
  A. uniform: random position anywhere in the same promoter (the peak_support.py null), with N draws
     per site so the empirical p-values are stable.
  B. position-matched ("local shift"): each site is moved by a random offset of up to +/-SHIFT bp within its own
     promoter. This keeps each site's distance to the TSS, so a result cannot come only from motif sites
     sitting in TSS-proximal DNA, where DAP-seq peaks are concentrated.
Output: checks/peak_robustness.md and checks/peak_robustness.tsv.
Usage: PROJECT_DIR=<project dir> python check_peak_robustness.py   (after peak_support.py)
"""
import os, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import peak_common as pc
import peak_support as ps

N = 10000
SHIFT = 250
RNG = np.random.default_rng(7)
OUT, CHK = pc.OUT, pc.CHK


def counts(rows, v, P, mode):
    """observed near-summit count and N null counts for these sites"""
    cnt = np.zeros(N)
    obs = 0
    for r in rows.itertuples():
        ts, mask = P.masks[r.Promoter]
        s0, e0 = int(getattr(r, f"{v}_start0")), int(getattr(r, f"{v}_end"))
        w, L = e0 - s0, len(mask)
        if L <= w:
            continue
        o = s0 - ts                                   # site start in promoter (genome orientation)
        obs += bool(mask[min(L - 1, max(0, o + w // 2))]) if 0 <= o + w // 2 < L else 0
        if mode == "uniform":
            st = RNG.integers(0, L - w + 1, N)
        else:
            lo, hi = max(0, o - SHIFT), min(L - w, o + SHIFT)   # uniform within the window that fits
            st = RNG.integers(lo, max(lo, hi) + 1, N)
        cnt += mask[st + w // 2]
    return obs, cnt


def main():
    maps = {v: pc.map_promoters(v) for v in ["v4", "v5"]}
    P = {v: ps.Peaks(v, maps[v]) for v in maps}
    sites = pd.read_csv(f"{OUT}/peaks/all_sites.tsv", sep="\t")
    fc = pd.read_csv(f"{OUT}/final_candidates_test.csv")
    distinct = set(m.split("/")[0].strip() for m in fc["Motif(s)"])
    groups = []
    for s in ["test", "control"]:
        nov = pd.read_csv(f"{OUT}/{s}/{s}_novelty.csv")
        groups.append((s, "all C4_SPECIFIC", set(nov.Motif_UID)))
        groups.append((s, "NOVEL", set(nov.Motif_UID[nov.Novelty_Label == "NOVEL"])))
    groups.append(("test", "Final candidates, distinct", distinct))
    rows = []
    for s, name, ids in groups:
        for v, d in ps.DB.items():
            g = sites[(sites.Set == s) & sites.Motif_UID.isin(ids) & sites[f"{v}_chrom"].notna()]
            # observed count must equal the near-summit flags written by peak_support.py
            assert int(g[f"{d}_near_summit"].astype(bool).sum()) == counts(g, v, P[v], "uniform")[0]
            for mode in ["uniform", "local"]:
                obs, cnt = counts(g, v, P[v], mode)
                rows.append(dict(Set=s, Group=name, Database=d, Null=("uniform" if mode == "uniform" else f"local ±{SHIFT} bp"),
                                 Motifs=g.Motif_UID.nunique(), Sites=len(g), Near_summit=obs,
                                 Observed_frac=round(obs / len(g), 3), Null_frac=round(cnt.mean() / len(g), 3),
                                 Enrichment=round(obs / cnt.mean(), 2), p_enriched=(1 + (cnt >= obs).sum()) / (N + 1)))
    t = pd.DataFrame(rows)
    t.to_csv(f"{CHK}/peak_robustness.tsv", sep="\t", index=False)
    md = ["# Robustness of the peak-overlap group results\n",
          f"Sites and summit windows from `peaks/all_sites.tsv` (±{ps.HALF} bp). {N:,} null draws per site.",
          f"- **uniform**: random position anywhere in the same promoter (the peak_support.py null).",
          f"- **local ±{SHIFT} bp**: each site shifted by a random offset of up to {SHIFT} bp in its own promoter, "
          "so the distance to the TSS is kept. Tests whether enrichment is only a TSS-position effect.\n",
          "| Set | Group | Database | Null | Sites | Observed | Null | Enrichment | p |", "|---|---|---|---|---|---|---|---|---|"]
    for r in t.itertuples():
        md.append(f"| {r.Set} | {r.Group} | {r.Database} | {r.Null} | {r.Sites} | {r.Observed_frac:.3f} | {r.Null_frac:.3f} | "
                  f"{r.Enrichment:.2f}× | {r.p_enriched:.4f} |")
    open(f"{CHK}/peak_robustness.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
