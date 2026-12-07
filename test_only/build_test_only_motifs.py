#!/usr/bin/env python3
"""
Test-only motif table.

1. Drop the test orthogroups that share input sequences with a control orthogroup
   (<project_dir>/og_sequence_overlap.csv).
2. List every C4-vs-C3 MEME motif of the remaining test orthogroups, with its consensus,
   clade label and novelty label.
3. Flag motifs that resemble any control C4-vs-C3 MEME motif (TomTom, per-OG query files,
   -thresh 0.01 -dist ed -min-overlap 6 -evalue, vs all control motifs).

Usage: build_test_only_motifs.py <project_dir> <tomtom_dir>   (one <OG>.tsv per test orthogroup)
Writes <project_dir>/test_only_check/test_only_motifs.csv
"""
import glob
import sys

import pandas as pd

ROOT = sys.argv[1]
tt_dir = sys.argv[2]

shared = set(pd.read_csv(f"{ROOT}/og_sequence_overlap.csv").Test_OG)
flag = pd.read_csv(f"{ROOT}/clade_subtraction/test/test_allmotifs_clade_flagged.csv")
nov = pd.read_csv(f"{ROOT}/dapseq_comparison/test/test_novelty.csv")

df = flag[~flag.Orthogroup.isin(shared)].copy()
df["Motif"] = df.Orthogroup + "_" + df.Motif_ID

# TomTom hits vs control
hits = []
for f in glob.glob(f"{tt_dir}/*.tsv"):
    t = pd.read_csv(f, sep="\t", comment="#")
    if len(t):
        hits.append(t)
hits = pd.concat(hits) if hits else pd.DataFrame(columns=["Query_ID", "Target_ID", "E-value"])
hits = hits[hits["E-value"] < 0.01]
best = hits.sort_values("E-value").groupby("Query_ID").agg(
    Best_control_match=("Target_ID", "first"), Best_control_E=("E-value", "first"),
    N_control_matches=("Target_ID", "nunique"))
df = df.merge(best, left_on="Motif", right_index=True, how="left")
df["N_control_matches"] = df.N_control_matches.fillna(0).astype(int)
df["Similar_motif_in_control"] = df.N_control_matches > 0

df = df.merge(nov[["Motif_UID", "Novelty_Label", "Low_complexity"]], left_on="Motif", right_on="Motif_UID", how="left")

out = pd.DataFrame({
    "Orthogroup": df.Orthogroup,
    "Motif": df.Motif,
    "Consensus_Sequence": df.Consensus_Sequence,
    "Width_bp": df.Width,
    "MEME_E_value": df.E_value,
    "MEME_sites": df.MEME_Sites,
    "C4_species_with_motif_of_6": df.Species_Count,
    "In_all_6_C4_species": df.All_C4_Species_Present,
    "Clade_status": df.Clade_Status,
    "Novelty_label": df.Novelty_Label.fillna("not checked (not C4_SPECIFIC)"),
    "Low_complexity": df.Low_complexity,
    "Similar_motif_in_control": df.Similar_motif_in_control,
    "Best_control_match": df.Best_control_match,
    "Best_control_E": df.Best_control_E,
    "N_control_matches_E0.01": df.N_control_matches,
})
out = out.sort_values(["Orthogroup", "Motif"], key=lambda s: s.str.replace(r"MEME-(\d+)$", lambda m: f"MEME-{int(m[1]):04d}", regex=True))
path = f"{ROOT}/test_only_check/test_only_motifs.csv"
out.to_csv(path, index=False)

print("shared test OGs removed:", sorted(shared))
print("orthogroups:", out.Orthogroup.nunique(), " motifs:", len(out), " TomTom files:", len(glob.glob(f'{tt_dir}/*.tsv')))
print(out.Clade_status.value_counts().to_string())
print("similar motif in control:", int(out.Similar_motif_in_control.sum()))
print(pd.crosstab(out.Clade_status, out.Similar_motif_in_control).to_string())
cs = out[out.Clade_status == "C4_SPECIFIC"]
print("C4_SPECIFIC with no control match:", int((~cs.Similar_motif_in_control).sum()))
print(cs.Novelty_label.value_counts().to_string())
print("->", path)
