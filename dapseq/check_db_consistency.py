#!/usr/bin/env python3
"""
Consistency check of the merged DAP-seq database.

 a) Huo vs Galli TomTom: for TFs profiled in both papers (same name), does the
    Huo motif match the Galli motif of the same TF at E < 0.01? Otherwise, is
    the best Galli hit of the same family?
 b) Family agreement of each Huo motif's best Galli hit (all Huo motifs with a hit).
 c) JASPAR maize DAP/ampDAP matrices vs the merged database: share with a hit at
    E < 0.01, and share whose best hit is the same TF or family.

Usage: check_db_consistency.py --base dapseq_comparison --jaspar-meta jaspar_plants_metadata.csv
Writes <base>/checks/db_consistency.md
"""

import argparse
import os
import re

import pandas as pd

FAM_FROM_JASPAR = {"ARF": "ARF", "bZIP": "bZIP", "NAC": "NAC", "WRKY": "WRKY", "MYB": "MYB",
                   "GATA": "GATA", "Dof": "Dof", "TCP": "TCP", "ERF": "AP2/ERF"}


def norm_name(tf):
    tf = tf.upper()
    tf = re.sub(r"^ZM", "", tf)
    return tf.split("_")[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--jaspar-meta", required=True)
    a = ap.parse_args()
    c = os.path.join(a.base, "checks")

    ann = pd.read_csv(os.path.join(a.base, "db", "dapseq_motif_annotation.tsv"), sep="\t")
    ann["Key"] = ann["TF"].map(norm_name)
    A = ann.set_index("Motif_ID")

    hg = pd.read_csv(os.path.join(c, "huo_vs_galli.tsv"), sep="\t")
    hg["E-value"] = hg["E-value"].astype(float)
    hg["qKey"] = hg["Query_ID"].map(A["Key"])
    hg["tKey"] = hg["Target_ID"].map(A["Key"])
    hg["qFam"] = hg["Query_ID"].map(A["Family_norm"])
    hg["tFam"] = hg["Target_ID"].map(A["Family_norm"])

    huo = ann[ann.Source == "Huo2025"]
    galli = ann[ann.Source == "Galli2025"]
    shared = sorted(set(huo.Key) & set(galli.Key))
    lines = [f"# DAP-seq database consistency\n",
             f"## a) TFs profiled in both papers (by name): {len(shared)}\n",
             "| TF | Huo motif | same-TF Galli hit, best E | best Galli hit | its family | same family |",
             "|---|---|---|---|---|---|"]
    n_same, n_fam = 0, 0
    for k in shared:
        for q in huo[huo.Key == k].Motif_ID:
            h = hg[hg.Query_ID == q].sort_values("E-value")
            same = h[h.tKey == k]
            se = same["E-value"].min() if len(same) else float("nan")
            b = h.head(1)
            bt = b.Target_ID.iloc[0] if len(b) else ""
            bf = b.tFam.iloc[0] if len(b) else ""
            ok_same = se < 0.01
            ok_fam = bf == A.loc[q, "Family_norm"]
            n_same += ok_same
            n_fam += ok_fam
            lines.append(f"| {k} | {q} | {se:.2g} | {bt} | {bf} | {'yes' if ok_fam else 'no'} |")
    nq = len(huo[huo.Key.isin(shared)])
    lines.append(f"\nSame-TF match at E<0.01: **{n_same}/{nq}**; best hit in same family: **{n_fam}/{nq}**\n")

    best = hg[hg["E-value"] < 0.01].sort_values("E-value").groupby("Query_ID").head(1)
    agree = (best.qFam == best.tFam).mean()
    lines.append(f"## b) All Huo motifs: {len(best)}/{len(huo)} have a Galli hit at E<0.01; "
                 f"best hit in the same family: **{agree:.0%}**\n")
    tab = best.assign(same=best.qFam == best.tFam).groupby("qFam")["same"].agg(["size", "mean"])
    tab = tab.sort_values("size", ascending=False)
    lines.append("| Huo family | motifs with hit | best hit same family |\n|---|---|---|")
    for fam, r in tab.iterrows():
        lines.append(f"| {fam} | {int(r['size'])} | {r['mean']:.0%} |")

    jm = pd.read_csv(a.jaspar_meta, sep="\t", dtype=str).set_index("matrix_id")
    jd = pd.read_csv(os.path.join(c, "jaspar_maizeDAP_vs_dapseq.tsv"), sep="\t")
    jd["E-value"] = jd["E-value"].astype(float)
    ids = [l.split()[1] for l in open(os.path.join(c, "jaspar_maize_dap.meme")) if l.startswith("MOTIF")]
    lines.append(f"\n## c) JASPAR maize DAP/ampDAP matrices in the CORE file: {len(ids)}\n")
    n_meta = sum(1 for l in open(os.path.join(c, "jaspar_maize_dap_ids.txt")) if l.strip())
    lines.append(f"(Matrices listed in the metadata: {n_meta}; present in the JASPAR MEME file: {len(ids)}.)\n")
    lines.append("| JASPAR | name | family | best DAP-seq hit | E | hit TF | hit family | same TF |\n|---|---|---|---|---|---|---|---|")
    n_hit = n_tf = 0
    for j in ids:
        h = jd[jd.Query_ID == j].sort_values("E-value")
        nm = jm.loc[j, "name"]
        fam = jm.loc[j, "family"]
        same_tf = h[h.Target_ID.map(A["Key"]) == norm_name(nm)]
        if len(h) and h["E-value"].iloc[0] < 0.01:
            n_hit += 1
        if len(same_tf) and same_tf["E-value"].min() < 0.01:
            n_tf += 1
        if len(h):
            t = h.Target_ID.iloc[0]
            lines.append(f"| {j} | {nm} | {fam} | {t} | {h['E-value'].iloc[0]:.2g} | {A.loc[t, 'TF']} | "
                         f"{A.loc[t, 'Family_norm']} | {'yes' if len(same_tf) and same_tf['E-value'].min() < 0.01 else ''} |")
        else:
            lines.append(f"| {j} | {nm} | {fam} | none | | | | |")
    lines.append(f"\nWith a hit at E<0.01: **{n_hit}/{len(ids)}**; same-named TF hit at E<0.01: **{n_tf}/{len(ids)}**")

    out = os.path.join(c, "db_consistency.md")
    open(out, "w").write("\n".join(lines) + "\n")
    print("\n".join(l for l in lines if l.startswith(("##", "Same", "With", "\nSame", "\nWith"))))


if __name__ == "__main__":
    main()
