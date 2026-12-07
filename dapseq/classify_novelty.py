#!/usr/bin/env python3
"""
Label each C4_SPECIFIC motif by its similarity to published motifs.

  KNOWN_DAPSEQ  DAP-seq hit at E < 0.01
  KNOWN_JASPAR  no DAP-seq hit at E < 0.01, JASPAR hit at E < 0.01
  WEAK_MATCH    no hit at E < 0.01 in either database, a hit at 0.01 <= E < 0.5
  NOVEL         no hit at E < 0.5 in either database

Inputs (per set): <set>/tomtom/<set>_vs_dapseq.tsv, <set>_vs_jaspar.tsv (from run_tomtom.sh),
the C4_SPECIFIC CSV, the query MEME file, db annotation, JASPAR metadata.

Outputs:
  <set>/<set>_novelty.csv        C4_SPECIFIC table + novelty columns
  <set>/<set>_novel_ranked.csv   NOVEL motifs only, ranked

Usage:
  classify_novelty.py --set test --base dapseq_comparison --subtraction clade_subtraction/test
                      --jaspar-meta jaspar_plants_metadata.csv
                      [--in-control dapseq_comparison/test/tomtom/test_vs_control_C4specific.tsv]
"""

import argparse
import math
import os

import pandas as pd

KNOWN_E = 0.01
WEAK_E = 0.5


def read_tomtom(path):
    df = pd.read_csv(path, sep="\t", comment="#")
    df = df.dropna(subset=["Target_ID"])
    df["E-value"] = df["E-value"].astype(float)
    return df


def read_meme_matrices(path):
    mats, cur = {}, None
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("MOTIF"):
            cur = lines[i].split()[1]
        elif lines[i].startswith("letter-probability"):
            w = int(lines[i].split("w=")[1].split()[0])
            rows = []
            j = i + 1
            while len(rows) < w:
                t = lines[j].split()
                if t:
                    rows.append([float(x) for x in t[:4]])
                j += 1
            mats[cur] = rows
            i = j
            continue
        i += 1
    return mats


def mean_ic(rows):
    tot = 0.0
    for r in rows:
        s = sum(r)
        tot += 2 + sum((p / s) * math.log2(p / s) for p in r if p > 0)
    return tot / len(rows)


def at_fraction(rows):
    return sum(r[0] + r[3] for r in rows) / sum(sum(r) for r in rows)


def repeat_score(cons):
    """Highest fraction of positions equal to the one k steps ahead (k = 1..3)."""
    best = 0.0
    for k in (1, 2, 3):
        n = len(cons) - k
        if n > 0:
            best = max(best, sum(cons[i] == cons[i + k] for i in range(n)) / n)
    return best


def best_hits(df, prefix, annot=None, cols=None):
    """One row per Query_ID: best target, its E-value, and number of hits at E < 0.5 and < 0.01."""
    df = df.sort_values("E-value")
    g = df.groupby("Query_ID")
    best = g.head(1).set_index("Query_ID")
    out = pd.DataFrame({
        f"{prefix}_Best_ID": best["Target_ID"],
        f"{prefix}_Best_E": best["E-value"],
        f"{prefix}_Best_Overlap": best["Overlap"],
        f"{prefix}_Best_Orientation": best["Orientation"],
        f"{prefix}_Best_Target_consensus": best["Target_consensus"],
        f"{prefix}_N_hits_E0.5": g.size(),
        f"{prefix}_N_hits_E0.01": df[df["E-value"] < KNOWN_E].groupby("Query_ID").size(),
    })
    out[f"{prefix}_N_hits_E0.01"] = out[f"{prefix}_N_hits_E0.01"].fillna(0).astype(int)
    if annot is not None:
        a = annot.set_index(annot.columns[0])[cols]
        a.columns = [f"{prefix}_Best_{c}" for c in cols]
        out = out.join(a, on=f"{prefix}_Best_ID")
    return out


def tf_list(df, annot):
    """Semicolon list of distinct TF (family) with a DAP-seq hit at E < 0.01."""
    d = df[df["E-value"] < KNOWN_E].merge(annot[["Motif_ID", "TF", "Family_norm", "Source"]],
                                         left_on="Target_ID", right_on="Motif_ID")
    d = d.sort_values("E-value")
    tfs, fams = {}, {}
    for q, t, f in zip(d["Query_ID"], d["TF"], d["Family_norm"]):
        tfs.setdefault(q, {})[f"{t} ({f})"] = None
        fams.setdefault(q, {})[f] = None
    return (pd.Series({q: "; ".join(v) for q, v in tfs.items()}, dtype=object, name="DAPseq_TFs_E0.01"),
            pd.Series({q: "; ".join(v) for q, v in fams.items()}, dtype=object, name="DAPseq_Families_E0.01"))


def label(row):
    d = row.get("DAPseq_Best_E")
    j = row.get("JASPAR_Best_E")
    d = float("inf") if pd.isna(d) else d
    j = float("inf") if pd.isna(j) else j
    if d < KNOWN_E:
        return "KNOWN_DAPSEQ"
    if j < KNOWN_E:
        return "KNOWN_JASPAR"
    if min(d, j) < WEAK_E:
        return "WEAK_MATCH"
    return "NOVEL"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--subtraction", required=True)
    ap.add_argument("--jaspar-meta", required=True)
    ap.add_argument("--in-control", help="TomTom of this set's C4_SPECIFIC motifs vs the control C4_SPECIFIC motifs")
    a = ap.parse_args()

    s = a.set
    tdir = os.path.join(a.base, s, "tomtom")
    spec = pd.read_csv(os.path.join(a.subtraction, f"{s}_C4_specific_motifs.csv"))
    spec.insert(0, "Motif_UID", spec["Orthogroup"] + "_" + spec["Motif_ID"])

    annot = pd.read_csv(os.path.join(a.base, "db", "dapseq_motif_annotation.tsv"), sep="\t")
    jmeta = pd.read_csv(a.jaspar_meta, sep="\t", dtype=str)
    jmeta["matrix_id"] = jmeta["matrix_id"]
    jmeta = jmeta[["matrix_id", "name", "class", "family", "species", "type", "source"]]

    dap = read_tomtom(os.path.join(tdir, f"{s}_vs_dapseq.tsv"))
    jas = read_tomtom(os.path.join(tdir, f"{s}_vs_jaspar.tsv"))

    bd = best_hits(dap, "DAPseq", annot, ["TF", "Family", "Family_norm", "Source", "Genome"])
    bj = best_hits(jas, "JASPAR", jmeta, ["name", "family", "species", "type"])
    tfs, fams = tf_list(dap, annot)

    df = spec.join(bd, on="Motif_UID").join(bj, on="Motif_UID").join(tfs, on="Motif_UID").join(fams, on="Motif_UID")
    for c in ("DAPseq_N_hits_E0.5", "DAPseq_N_hits_E0.01", "JASPAR_N_hits_E0.5", "JASPAR_N_hits_E0.01"):
        df[c] = df[c].fillna(0).astype(int)

    df["Novelty_Label"] = df.apply(label, axis=1)
    df["Also_JASPAR"] = (df["Novelty_Label"] == "KNOWN_DAPSEQ") & (df["JASPAR_N_hits_E0.01"] > 0)

    mats = read_meme_matrices(os.path.join(a.base, "query", f"{s}_C4_specific.meme"))
    df["Mean_IC_bits"] = df["Motif_UID"].map(lambda u: round(mean_ic(mats[u]), 3))
    df["AT_fraction"] = df["Motif_UID"].map(lambda u: round(at_fraction(mats[u]), 3))
    df["Repeat_score"] = df["Consensus_Sequence"].map(lambda c: round(repeat_score(c), 3))
    df["Low_complexity"] = (df["Mean_IC_bits"] < 1.0) | (df["AT_fraction"] >= 0.8) | (df["Repeat_score"] >= 0.8)

    if a.in_control:
        cc = read_tomtom(a.in_control)
        cc = cc[cc["E-value"] < KNOWN_E].sort_values("E-value").groupby("Query_ID").head(1).set_index("Query_ID")
        df["Also_in_control"] = df["Motif_UID"].isin(cc.index)
        df["Control_Best_Match"] = df["Motif_UID"].map(cc["Target_ID"])
        df["Control_Best_E"] = df["Motif_UID"].map(cc["E-value"])

    out = os.path.join(a.base, s, f"{s}_novelty.csv")
    df.to_csv(out, index=False)

    nov = df[df["Novelty_Label"] == "NOVEL"].copy()
    # Rank: not in control, not low-complexity, in all C4 species, more species, lower MEME E-value
    keys = ["Low_complexity", "All_C4_Species_Present", "Species_Count", "E_value"]
    asc = [True, False, False, True]
    if "Also_in_control" in nov:
        nov["_ctrl"] = nov["Also_in_control"].astype(bool)
        keys.insert(0, "_ctrl")
        asc.insert(0, True)
    nov = nov.sort_values(keys, ascending=asc).drop(columns=["_ctrl"], errors="ignore")
    nov.insert(0, "Rank", range(1, len(nov) + 1))
    nov.to_csv(os.path.join(a.base, s, f"{s}_novel_ranked.csv"), index=False)

    print(f"== {s}: {len(df)} C4_SPECIFIC motifs")
    print(df["Novelty_Label"].value_counts().reindex(["KNOWN_DAPSEQ", "KNOWN_JASPAR", "WEAK_MATCH", "NOVEL"], fill_value=0).to_string())
    print(f"Low_complexity: {int(df['Low_complexity'].sum())} "
          f"(NOVEL: {int(nov['Low_complexity'].sum())} of {len(nov)})")
    if "Also_in_control" in df:
        print(f"NOVEL motifs also matched in control C4_SPECIFIC at E<0.01: {int(nov['Also_in_control'].astype(bool).sum())}")


if __name__ == "__main__":
    main()
