#!/usr/bin/env python3
"""
Select the final candidate motifs of the test set.

A test C4_SPECIFIC motif is a final candidate if it is
  - NOVEL (no DAP-seq or JASPAR match at E < 0.5; classify_novelty.py),
  - present in all six C4 species,
  - not low-complexity,
  - without a match to a control C4_SPECIFIC motif at E < 0.01 (Also_in_control),
  - not from a test orthogroup that shares input sequences with a control orthogroup
    (og_sequence_overlap.csv).
Motif records with the same consensus and MEME E-value (identical matrices from orthogroups
built from the same sequences) are merged into one distinct candidate ("Motif(s)" lists
them, separated by " / "). For each candidate, the closest control NOVEL motif is the best
TomTom pair in either direction (test NOVEL vs control NOVEL and the reverse).

Inputs (under PROJECT_DIR):
  og_sequence_overlap.csv
  dapseq_comparison/test/test_novelty.csv
  dapseq_comparison/query/test_C4_specific.meme
  dapseq_comparison/novel_overlap/test_NOVEL_vs_control_NOVEL.tsv
  dapseq_comparison/novel_overlap/control_NOVEL_vs_test_NOVEL.tsv
Outputs:
  dapseq_comparison/final_candidates_test.csv    one row per distinct candidate
  dapseq_comparison/final_candidates_test.meme   matrices of all candidate records

Usage: select_final_candidates.py [--project-dir DIR]
"""
import argparse
import os

import pandas as pd


def read_tomtom(path):
    return pd.read_csv(path, sep="\t", comment="#")


def closest_control_novel(cmp_dir):
    """Best control NOVEL match per test NOVEL motif, over both TomTom directions."""
    t2c = read_tomtom(os.path.join(cmp_dir, "novel_overlap", "test_NOVEL_vs_control_NOVEL.tsv"))
    c2t = read_tomtom(os.path.join(cmp_dir, "novel_overlap", "control_NOVEL_vs_test_NOVEL.tsv"))
    pairs = (t2c.rename(columns={"Query_ID": "Test", "Target_ID": "Control", "E-value": "E_t2c"})[["Test", "Control", "E_t2c"]]
             .merge(c2t.rename(columns={"Query_ID": "Control", "Target_ID": "Test", "E-value": "E_c2t"})[["Test", "Control", "E_c2t"]],
                    on=["Test", "Control"], how="outer"))
    pairs["E_min"] = pairs[["E_t2c", "E_c2t"]].min(axis=1)
    best_e = pairs.groupby("Test").E_min.min()
    best_id = pairs.loc[pairs.groupby("Test").E_min.idxmin()].set_index("Test").Control
    return best_id, best_e


def write_meme_subset(src, dst, keep):
    with open(src) as f:
        txt = f.read()
    head, _, body = txt.partition("\nMOTIF ")
    blocks = ("MOTIF " + body).split("\nMOTIF ")
    out = [head.rstrip("\n") + "\n"]
    for i, b in enumerate(blocks):
        b = b if i == 0 else "MOTIF " + b
        if b.split()[1] in keep:
            out.append("\n" + b.rstrip("\n") + "\n")
    with open(dst, "w") as f:
        f.write("".join(out))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-dir", default=os.environ.get("PROJECT_DIR", os.getcwd()))
    a = ap.parse_args()
    root = a.project_dir
    cmp_dir = os.path.join(root, "dapseq_comparison")

    shared_ogs = set(pd.read_csv(os.path.join(root, "og_sequence_overlap.csv")).Test_OG)
    nov = pd.read_csv(os.path.join(cmp_dir, "test", "test_novelty.csv"))
    tn = nov[nov.Novelty_Label == "NOVEL"].copy()

    # filter steps, each applied on top of the previous one
    f1 = tn[tn.All_C4_Species_Present]
    f2 = f1[~f1.Low_complexity]
    f3 = f2[~f2.Also_in_control.astype(bool)]
    core = f3[~f3.Orthogroup.isin(shared_ogs)].copy().sort_values("E_value")

    best_id, best_e = closest_control_novel(cmp_dir)
    core["Closest_control_novel"] = core.Motif_UID.map(best_id)
    core["Closest_control_novel_E"] = core.Motif_UID.map(best_e)

    cand = (core.groupby(["Consensus_Sequence", "E_value"], sort=False)
            .agg(Motifs=("Motif_UID", lambda s: " / ".join(s)),
                 Width=("Width", "first"), Sites=("MEME_Sites", "first"),
                 Close=("Closest_control_novel", "first"), CloseE=("Closest_control_novel_E", "first"),
                 MeanIC=("Mean_IC_bits", "first"), AT=("AT_fraction", "first"))
            .reset_index())
    cand.insert(0, "#", range(1, len(cand) + 1))

    table = pd.DataFrame({
        "#": cand["#"], "Motif(s)": cand.Motifs, "Consensus": cand.Consensus_Sequence, "Width (bp)": cand.Width,
        "MEME sites": cand.Sites, "MEME E-value": cand.E_value, "Mean IC (bits)": cand.MeanIC,
        "AT fraction": cand.AT, "Closest control NOVEL motif": cand.Close, "Closest control NOVEL E": cand.CloseE})
    out_csv = os.path.join(cmp_dir, "final_candidates_test.csv")
    table.to_csv(out_csv, index=False)
    write_meme_subset(os.path.join(cmp_dir, "query", "test_C4_specific.meme"),
                      os.path.join(cmp_dir, "final_candidates_test.meme"), set(core.Motif_UID))

    for label, n in [("test NOVEL motifs", len(tn)), ("present in all 6 C4 species", len(f1)),
                     ("not low-complexity", len(f2)), ("no control C4_SPECIFIC match (E < 0.01)", len(f3)),
                     ("not from an orthogroup shared with control", len(core)), ("distinct matrices", len(cand))]:
        print(f"{label:45s} {n}")
    print("->", out_csv)


if __name__ == "__main__":
    main()
