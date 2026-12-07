#!/usr/bin/env python3
"""
Merge the published maize DAP-seq motifs into one MEME database.

Sources (read only):
  Huo 2025      dap_seq/Huo/motifs_meme/<TF>__<family>.meme        405 motifs
  Galli 2025    dap_seq/galli_nat_plants/motifs/.../gem02_rep_memechip00_m1.txt
                                                                    412 motifs (B73 + Mo17)
  Galli Supp Table 1 (PDF, via pdftotext -layout): family, sub-family, v5 and v3 IDs

Outputs:
  db/dapseq_all.meme              letter-probability matrices, uniform background
  db/dapseq_motif_annotation.tsv  one row per motif

Motif IDs:
  HUO__<TF>__<family>
  GALLI__<original Galli ID>      e.g. GALLI__ARF10_B73_1_m1, GALLI__ARF10_Mo17_1

Usage: build_dapseq_db.py --dapseq DIR --out DIR
"""

import argparse
import csv
import glob
import os
import re
import subprocess
import sys

# Coarse family names, so Huo and Galli families can be compared.
FAMILY_NORM = {
    "BZIP": "bZIP", "WRKY": "WRKY", "NAC": "NAC",
    "ERF": "AP2/ERF", "EREB": "AP2/ERF", "AP2": "AP2/ERF", "RAV": "AP2/ERF",
    "MYB": "MYB", "MYB-RELATED": "MYB-related", "MYB_RELATED": "MYB-related", "MYBR": "MYB-related",
    "GATA": "GATA", "C2H2": "C2H2", "TRIHELIX": "Trihelix",
    "HD-ZIP": "Homeobox", "HD_ZIP": "Homeobox", "HOX": "ZF-HD", "WOX": "Homeobox",  # Huo files ZHD TFs as HOX
    "HB_OTHER": "Homeobox", "HOMEOBOX": "Homeobox", "TALE": "Homeobox",
    "ZF-HD": "ZF-HD", "ZHD": "ZF-HD",
    "G2-LIKE": "G2-like", "GLK": "G2-like", "ARR-B": "G2-like",
    "DOF": "Dof", "BHLH": "bHLH", "C3H": "C3H", "HSF": "HSF",
    "B3": "B3", "ABI3-VP1": "B3", "ARF": "ARF",
    "CPP": "CPP", "TCP": "TCP",
    "MIKC_MADS": "MADS", "M_TYPE_MADS": "MADS", "MADS": "MADS",
    "YABBY": "YABBY", "SBP": "SBP", "GRF": "GRF", "BBR_BPC": "BBR-BPC",
    "EIL": "EIL", "CAMTA": "CAMTA", "BES1": "BES1/BZR", "BZR": "BES1/BZR",
    "ATHOOK": "AT-hook", "NF-Y-ABC": "NF-Y", "LOB": "LBD", "LBD": "LBD",
    "GBP": "BBR-BPC", "ZIM": "ZIM/TIFY", "RWP-RK": "RWP-RK",
}

# Galli motifs whose names are not in Supp Table 1 (heterodimers, NF-Y combos
# and a few others): family from the name prefix.
PREFIX_FAMILY = [
    (r"^DD_BHLH", "BHLH"), (r"^(CA\d|NFY)", "NF-Y-ABC"), (r"^BHLH", "BHLH"),
    (r"^BZIP", "BZIP"), (r"^EREB", "EREB"), (r"^HB", "Homeobox"), (r"^ZHD", "ZF-HD"),
    (r"^MYBR", "MYBR"), (r"^MYB", "MYB"), (r"^NAC", "NAC"), (r"^WRKY", "WRKY"),
    (r"^TCP", "TCP"), (r"^GLK", "GLK"), (r"^GRF", "GRF"), (r"^HSF", "HSF"),
    (r"^MADS", "MADS"), (r"^SBP", "SBP"), (r"^LBD", "LOB"), (r"^ARF", "ARF"),
    (r"^ARR", "ARR-B"), (r"^GATA", "GATA"), (r"^DOF", "DOF"), (r"^GBP", "GBP"),
    (r"^THX", "Trihelix"), (r"^(IDD|CCHH)", "C2H2"), (r"^NKD", "C2H2"),
    (r"^NLP", "RWP-RK"), (r"^YAB", "YABBY"), (r"^ZIM", "ZIM"), (r"^BZR", "BZR"),
    (r"^(ABI)", "ABI3-VP1"), (r"^BAF", "ATHOOK"),
]


def norm_family(fam):
    return FAMILY_NORM.get(fam.upper(), fam)


# ------------------------------------------------------------------
# MEME parsing (letter-probability blocks only)
# ------------------------------------------------------------------

def read_meme(path):
    """Yield (motif_id, alt, rows, nsites, evalue) from a MEME file."""
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    cur_id = cur_alt = None
    while i < len(lines):
        line = lines[i]
        if line.startswith("MOTIF"):
            parts = line.split()
            cur_id = parts[1]
            cur_alt = parts[2] if len(parts) > 2 else ""
        elif line.startswith("letter-probability matrix"):
            w = int(re.search(r"w=\s*(\d+)", line).group(1))
            ns = re.search(r"nsites=\s*(\S+)", line)
            ev = re.search(r"E=\s*(\S+)", line)
            rows = []
            j = i + 1
            while len(rows) < w:
                toks = lines[j].split()
                if toks:
                    rows.append([float(x) for x in toks[:4]])
                j += 1
            yield cur_id, cur_alt, rows, (ns.group(1) if ns else "20"), (ev.group(1) if ev else "0")
            i = j
            continue
        i += 1


def write_meme(motifs, path):
    with open(path, "w") as out:
        out.write("MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\n")
        out.write("Background letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n")
        for mid, alt, rows, ns, ev in motifs:
            out.write(f"MOTIF {mid}{(' ' + alt) if alt else ''}\n")
            out.write(f"letter-probability matrix: alength= 4 w= {len(rows)} nsites= {ns} E= {ev}\n")
            for r in rows:
                s = sum(r)
                out.write(" " + "  ".join(f"{x / s:.6f}" for x in r) + "\n")
            out.write("\n")


# ------------------------------------------------------------------
# Galli Supplementary Table 1
# ------------------------------------------------------------------

ROW_RE = re.compile(
    r"^\s*(?P<tf>\S.*?)\s+(?P<v5>Zm00001eb\d+)\s+(?P<v3>\S+)\s+(?P<fam>\S+)\s+(?P<sub>.*?)\s*B73v5\s")


def parse_supp_table1(pdf):
    txt = subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True,
                         text=True, check=True).stdout
    table = {}
    for line in txt.splitlines():
        m = ROW_RE.match(line)
        if not m:
            continue
        names = [n.strip() for n in m.group("tf").split("/") if n.strip()]
        rec = {"v5": m.group("v5"), "v3": m.group("v3"), "family": m.group("fam"),
               "subfamily": m.group("sub").strip()}
        key = names[0].upper()
        table[key] = rec
        # The motif files join aliases with "_" (BHLH149_MYC2A); keep that key too.
        table["_".join(n.replace(" ", "") for n in names).upper()] = rec
    return table


def galli_lookup(tf_name, table):
    key = tf_name.upper()
    if key in table:
        return table[key], "SuppTable1"
    first = key.split("_")[0]
    if first in table:
        return table[first], "SuppTable1"
    for pat, fam in PREFIX_FAMILY:
        if re.match(pat, key):
            return {"v5": "", "v3": "", "family": fam, "subfamily": ""}, "name_prefix"
    return {"v5": "", "v3": "", "family": "", "subfamily": ""}, "none"


# ------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dapseq", required=True, help="dap_seq/ folder")
    ap.add_argument("--out", required=True, help="output db/ folder")
    a = ap.parse_args()

    motifs, ann = [], []

    # Huo
    huo_files = sorted(glob.glob(os.path.join(a.dapseq, "Huo", "motifs_meme", "*.meme")))
    for f in huo_files:
        base = os.path.basename(f)[:-5]
        tf, fam = base.split("__", 1)
        got = list(read_meme(f))
        if len(got) != 1:
            sys.exit(f"{f}: expected 1 motif, found {len(got)}")
        _, _, rows, ns, ev = got[0]
        mid = f"HUO__{tf}__{fam}"
        motifs.append((mid, tf, rows, ns, ev))
        ann.append({"Motif_ID": mid, "Source": "Huo2025", "TF": tf, "Genome": "B73v4",
                    "Family": fam, "Subfamily": "", "Family_norm": norm_family(fam),
                    "v5_gene": "", "v3_gene": "", "Width": len(rows), "Annotation_from": "filename",
                    "Original_ID": base})

    # Galli
    gfile = os.path.join(a.dapseq, "galli_nat_plants", "motifs", "gem02_rep_memechip00_onefile",
                         "gem02_rep_memechip00_m1.txt")
    pdf = glob.glob(os.path.join(a.dapseq, "galli_nat_plants", "*Supplementary_Tables_1-2*.pdf"))[0]
    table = parse_supp_table1(pdf)
    print(f"Supp Table 1: {len({id(v) for v in table.values()})} TF rows parsed")
    for oid, alt, rows, ns, ev in read_meme(gfile):
        m = re.match(r"^(?P<tf>.+?)_(?P<g>B73|Mo17)(_|$)", oid)
        if not m:
            sys.exit(f"Galli ID without genome tag: {oid}")
        tf, genome = m.group("tf"), m.group("g")
        rec, how = galli_lookup(tf, table)
        mid = f"GALLI__{oid}"
        motifs.append((mid, tf, rows, ns, ev))
        ann.append({"Motif_ID": mid, "Source": "Galli2025", "TF": tf,
                    "Genome": "B73v5" if genome == "B73" else "Mo17",
                    "Family": rec["family"], "Subfamily": rec["subfamily"],
                    "Family_norm": norm_family(rec["family"]),
                    "v5_gene": rec["v5"], "v3_gene": rec["v3"], "Width": len(rows),
                    "Annotation_from": how, "Original_ID": oid})

    ids = [m[0] for m in motifs]
    if len(ids) != len(set(ids)):
        sys.exit("duplicate motif IDs")

    os.makedirs(a.out, exist_ok=True)
    write_meme(motifs, os.path.join(a.out, "dapseq_all.meme"))
    with open(os.path.join(a.out, "dapseq_motif_annotation.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ann[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ann)

    n_huo = sum(1 for r in ann if r["Source"] == "Huo2025")
    print(f"Huo motifs: {n_huo}; Galli motifs: {len(ann) - n_huo}; total {len(ann)}")
    from collections import Counter
    print("Galli annotation source:", dict(Counter(r["Annotation_from"] for r in ann if r["Source"] == "Galli2025")))
    missing = [r["Motif_ID"] for r in ann if not r["Family"]]
    print(f"Motifs without family: {len(missing)} {missing[:10]}")


if __name__ == "__main__":
    main()
