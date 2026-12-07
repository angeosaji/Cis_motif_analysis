#!/usr/bin/env python
"""DAP-seq peak support of the C4_SPECIFIC motif sites.

  1. Sites: maize MEME sites of every C4_SPECIFIC motif, plus a FIMO scan (p < 1e-4) of the motif
     on all maize promoters of its orthogroup (FIMO hits overlapping a MEME site are dropped).
     Sites are placed on B73 v4 (Huo 2025 peaks) and v5 (Galli 2025 peaks) through the promoter
     alignments (peak_common.py).
  2. A site counts as near a peak if its centre lies within +/-HALF bp of a peak summit
     (Galli GEM3 summit; Huo peaks have no summit, so the peak centre is used).
  3. Method check: every DAP-seq motif with a B73 peak set is scanned with FIMO (p < 1e-4) over
     all mapped maize promoters; the share of its sites near its own TF's summits is ranked
     against every other TF in the same database (checks/peak_method_*).
  4. Per motif: empirical p-value against NNULL random positions in the same promoters, with
     Benjamini-Hochberg q-values per set and database; label per motif (Peak_Label).
  5. Pooled tests per set x novelty label and for the final candidates: all sites of a group
     against the same random-position null.

Inputs: <set>/<set>_novelty.csv (classify_novelty.py), db/ (build_dapseq_db.py),
final_candidates_test.csv (select_final_candidates.py), all under dapseq_comparison/.
Outputs: peaks/, checks/peak_method_*.{md,tsv}, <set>/<set>_novelty_peaks.csv.
Usage: PROJECT_DIR=<project dir> python peak_support.py
"""
import os, re, subprocess, sys
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

sys.path.insert(0, os.path.dirname(__file__))
import peak_common as pc

BASE, OUT, CHK, G = pc.BASE, pc.OUT, pc.CHK, pc.G
PK = pc.PK                       # also holds the promoter alignments and peak extracts (peak_common.py)
os.makedirs(PK, exist_ok=True)
HALF = 50                        # summit window half-width (bp)
FIMO_P = "1e-4"
NNULL = 1000
RNG = np.random.default_rng(1)
DB = {"v4": "Huo", "v5": "Galli"}
rc, log = pc.rc, pc.log


def fimo(motif_file, fasta, motifs=None):
    cmd = [pc.tool("fimo", pc.MEME_BIN), "--text", "--thresh", FIMO_P, "--max-strand"]
    for m in motifs or []:
        cmd += ["--motif", m]
    r = subprocess.run(cmd + [motif_file, fasta], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    rows = [l.split("\t") for l in r.stdout.splitlines()[1:] if l and not l.startswith("#")]
    return pd.DataFrame([(f[0], f[2], int(f[3]), int(f[4]), f[5], float(f[7]), f[9].upper()) for f in rows if len(f) >= 10],
                        columns=["motif", "Promoter", "Start1", "Stop1", "Strand", "p", "Site"])


def place(df, mp, qm, v):
    """add genome coords for version v (None if not placeable)"""
    c, s, e = [], [], []
    for r in df.itertuples():
        if r.Promoter not in qm:
            c.append(None); s.append(-1); e.append(-1); continue
        m = qm[r.Promoter][r.Start1 - 1:r.Start1 - 1 + r.Width]
        m = m[m >= 0]
        if len(m) < 0.9 * r.Width:
            c.append(None); s.append(-1); e.append(-1); continue
        c.append(mp[r.Promoter]["chrom"]); s.append(int(m.min())); e.append(int(m.max()) + 1)
    df[f"{v}_chrom"], df[f"{v}_start0"], df[f"{v}_end"] = c, s, e
    return df


class Peaks:
    """summit windows per TF near the mapped promoters, plus per-promoter union masks"""
    def __init__(self, v, mp):
        pk = pd.read_csv(f"{PK}/peaks_in_promoters_{v}.tsv", sep="\t", header=None,
                         names=["chrom", "start", "end", "TF", "summit"])
        pk["ws"], pk["we"] = pk.summit - HALF, pk.summit + HALF + 1
        self.byc = {c: g.reset_index(drop=True) for c, g in pk.groupby("chrom")}
        self.tfs = sorted(set(pk.TF))
        self.masks = {}
        for q, b in mp.items():
            L = b["te"] - b["ts"]
            mask = np.zeros(L, dtype=bool)
            g = self.byc.get(b["chrom"])
            if g is not None:
                gg = g[(g.we > b["ts"]) & (g.ws < b["te"])]
                for s0, e0 in zip(gg.ws, gg.we):
                    mask[max(0, s0 - b["ts"]):max(0, min(L, e0 - b["ts"]))] = True
            self.masks[q] = (b["ts"], mask)

    def hits(self, chrom, s0, e0):
        """TFs whose summit window contains the site centre"""
        g = self.byc.get(chrom)
        if g is None:
            return [], np.nan
        mid = (s0 + e0) // 2
        h = g[(g.ws <= mid) & (g.we > mid)]
        d = float(np.min(np.abs(h.summit - mid))) if len(h) else np.nan
        return list(h.TF), d


def null_counts(rows, v, P):
    """per-draw count of sites (of these rows) whose random centre is in any summit window"""
    cnt = np.zeros(NNULL)
    for r in rows.itertuples():
        ts, mask = P.masks[r.Promoter]
        w = getattr(r, f"{v}_end") - getattr(r, f"{v}_start0")
        L = len(mask)
        if L <= w:
            continue
        st = RNG.integers(0, L - w + 1, NNULL)
        cnt += mask[st + w // 2]
    return cnt


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.sum():
        pv = p[ok]; o = np.argsort(pv); r = pv[o] * ok.sum() / (np.arange(ok.sum()) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; tmp = np.empty_like(r); tmp[o] = np.minimum(r, 1); q[ok] = tmp
    return q


def main():
    prom, og_members, _ = pc.collect_promoters()
    maps = {v: pc.map_promoters(v) for v in ["v4", "v5"]}
    qms = {v: {q: pc.qmap(b) for q, b in maps[v].items()} for v in maps}
    for v in maps:   # writes peaks/peaks_in_promoters_<v>.tsv if not present
        pc.load_peaks(v, pd.DataFrame([(b["chrom"], b["ts"], b["te"], q) for q, b in maps[v].items()]))
    P = {v: Peaks(v, maps[v]) for v in maps}
    log(f"summit windows: Huo {len(P['v4'].tfs)} TFs, Galli {len(P['v5'].tfs)} TFs near promoters")
    for v in P:
        cov = np.median([m.mean() for _, m in P[v].masks.values()])
        log(f"{DB[v]}: median promoter fraction inside any summit window = {cov:.3f}")

    # ------------------------------------------------ method check: DAP-seq motifs in their own TF's peaks
    mapped_fa = f"{PK}/mapped_promoters.fa"
    keep = set(maps["v4"]) | set(maps["v5"])
    with open(mapped_fa, "w") as f:
        for n in sorted(keep):
            f.write(f">{n}\n{prom[n]}\n")
    ann = pd.read_csv(f"{OUT}/db/dapseq_motif_annotation.tsv", sep="\t")
    own = {}
    for a in ann.itertuples():
        if a.Source == "Huo2025" and a.TF in P["v4"].tfs:
            own[a.Motif_ID] = ("v4", a.TF)
        elif a.Source == "Galli2025" and a.Genome == "B73v5":
            k = re.sub(r"_m\d+$", "", a.Original_ID)
            if k in P["v5"].tfs:
                own[a.Motif_ID] = ("v5", k)
    dap = fimo(f"{OUT}/db/dapseq_all.meme", mapped_fa)
    dap["Width"] = dap.Stop1 - dap.Start1 + 1
    log(f"method check: {len(own)} DAP-seq motifs with an own B73 peak set near promoters; {len(dap)} FIMO sites")
    rows = []
    for mid, (v, key) in own.items():
        g = dap[dap.motif == mid].copy()
        if len(g) == 0:
            continue
        g = place(g, maps[v], qms[v], v)
        g = g[g[f"{v}_chrom"].notna()]
        if len(g) < 5:
            continue
        tfl = [P[v].hits(r[0], r[1], r[2])[0] for r in zip(g[f"{v}_chrom"], g[f"{v}_start0"], g[f"{v}_end"])]
        fr = defaultdict(float)
        for t in tfl:
            for x in set(t):
                fr[x] += 1 / len(g)
        o = fr.get(key, 0.0)
        others = np.array([fr.get(t, 0.0) for t in P[v].tfs if t != key])
        pct = (np.sum(others < o) + 0.5 * np.sum(others == o)) / len(others)
        rows.append(dict(DAPseq_motif=mid, Database=DB[v], Peak_set=key, N_sites=len(g), Own_TF_frac=round(o, 4),
                         Other_TFs_mean_frac=round(others.mean(), 4), Own_TF_percentile=round(pct, 4)))
    m6 = pd.DataFrame(rows)
    m6.to_csv(f"{CHK}/peak_method_own_tf_enrichment.tsv", sep="\t", index=False)
    p6 = wilcoxon(m6.Own_TF_percentile - 0.5, alternative="greater").pvalue
    pass6 = len(m6) >= 20 and p6 < 0.05 and m6.Own_TF_percentile.median() > 0.5
    txt = ["# Method check: DAP-seq motifs in their own TF's peaks\n",
           f"Every DAP-seq motif with a B73 peak set was scanned with FIMO (p < {FIMO_P}) over the {len(keep)} maize "
           f"promoters that map to the genome. A site is 'in a peak' if its centre lies within ±{HALF} bp of the summit "
           "(Huo: peak centre). For each motif, the share of its sites near its own TF's summits is ranked against "
           "the same share for every other TF in that database (0.5 = no preference).\n",
           f"- Motifs tested (≥5 placed sites): {len(m6)} ({', '.join(f'{k} {n}' for k, n in m6.Database.value_counts().items())})",
           f"- Median own-TF percentile: {m6.Own_TF_percentile.median():.3f}; motifs with percentile > 0.9: "
           f"{(m6.Own_TF_percentile > 0.9).sum()}",
           f"- Mean share of sites near own-TF summits: {m6.Own_TF_frac.mean():.3f} vs other TFs {m6.Other_TFs_mean_frac.mean():.3f}"]
    for d, g in m6.groupby("Database"):
        txt.append(f"  - {d}: median percentile {g.Own_TF_percentile.median():.3f}, own {g.Own_TF_frac.mean():.3f} vs other {g.Other_TFs_mean_frac.mean():.3f}")
    txt += [f"- One-sided Wilcoxon (percentile > 0.5): p = {p6:.3g}",
            f"\n**Result: {'PASS' if pass6 else 'FAIL'}**", "\nDetail: `peak_method_own_tf_enrichment.tsv`."]
    open(f"{CHK}/peak_method_check.md", "w").write("\n".join(txt) + "\n")
    log("\n".join(txt))

    # ------------------------------------------------ motif sites (MEME + FIMO)
    allrows = []
    for s, run in pc.RUNS.items():
        nov = pd.read_csv(f"{OUT}/{s}/{s}_novelty.csv")
        for og, grp in nov.groupby("Orthogroup"):
            members = sorted(og_members.get((s, og), set()))
            ms = pc.meme_sites(f"{BASE}/{run}/{og}/{og}_xst_out/meme_out/meme.txt", set(grp.Motif_ID))
            width = dict(zip(grp.Motif_UID, grp.Width.astype(int)))
            for r in grp.itertuples():
                for name, strand, start, toks in ms.get(r.Motif_ID, []):
                    if pc.MAIZE.match(name):
                        allrows.append(dict(Set=s, Motif_UID=r.Motif_UID, Promoter=name, Strand=strand, Start1=start,
                                            Width=int(r.Width), Site=pc.fix_site(toks, int(r.Width)), Site_Source="MEME", FIMO_p=np.nan))
            if not members:
                continue
            fa = f"{PK}/fimo_og/{s}__{og}.fa"
            os.makedirs(os.path.dirname(fa), exist_ok=True)
            with open(fa, "w") as f:
                for n in members:
                    f.write(f">{n}\n{prom[n]}\n")
            h = fimo(f"{BASE}/clade_subtraction/{s}/per_og_meme/{og}_C4vC3_MEME.meme", fa, list(grp.Motif_UID))
            for r in h.itertuples():
                allrows.append(dict(Set=s, Motif_UID=r.motif, Promoter=r.Promoter, Strand=r.Strand, Start1=r.Start1,
                                    Width=width[r.motif], Site=r.Site, Site_Source="FIMO", FIMO_p=r.p))
    sites = pd.DataFrame(allrows)
    # drop FIMO hits that overlap a MEME site of the same motif in the same promoter
    keep_idx = []
    for (s, u, pr), g in sites.groupby(["Set", "Motif_UID", "Promoter"]):
        meme = g[g.Site_Source == "MEME"]
        for i, r in g.iterrows():
            if r.Site_Source == "FIMO" and any(abs(r.Start1 - m) < r.Width / 2 for m in meme.Start1):
                continue
            keep_idx.append(i)
    sites = sites.loc[sorted(keep_idx)].reset_index(drop=True)
    ok = [isinstance(r.Site, str) and (prom[r.Promoter][r.Start1 - 1:r.Start1 - 1 + r.Width] if r.Strand == "+"
          else rc(prom[r.Promoter][r.Start1 - 1:r.Start1 - 1 + r.Width])) == r.Site for r in sites.itertuples()]
    log(f"motif sites: {len(sites)} ({(sites.Site_Source == 'MEME').sum()} MEME, {(sites.Site_Source == 'FIMO').sum()} FIMO); "
        f"slice check {sum(ok)}/{len(ok)}")
    if sum(ok) != len(ok):
        open(f"{PK}/STATUS", "w").write("STOPPED: site slice check failed\n"); sys.exit(1)

    for v in ["v4", "v5"]:
        sites = place(sites, maps[v], qms[v], v)
        d = DB[v]
        tf_col, in_col, dist_col = [], [], []
        for r in zip(sites[f"{v}_chrom"], sites[f"{v}_start0"], sites[f"{v}_end"]):
            if r[0] is None or isinstance(r[0], float):
                tf_col.append(""); in_col.append(np.nan); dist_col.append(np.nan); continue
            t, dd = P[v].hits(*r)
            tf_col.append(";".join(sorted(set(t)))); in_col.append(len(t) > 0); dist_col.append(dd)
        sites[f"{d}_near_summit"], sites[f"{d}_TFs"], sites[f"{d}_dist_summit"] = in_col, tf_col, dist_col
    sites.to_csv(f"{PK}/all_sites.tsv", sep="\t", index=False)

    # ------------------------------------------------ per motif
    nulls = {}
    summ = []
    for (s, u), g in sites.groupby(["Set", "Motif_UID"]):
        row = dict(Set=s, Motif_UID=u, Peak_N_sites=len(g), Peak_N_MEME=int((g.Site_Source == "MEME").sum()),
                   Peak_N_FIMO=int((g.Site_Source == "FIMO").sum()))
        for v in ["v4", "v5"]:
            d = DB[v]
            gm = g[g[f"{v}_chrom"].notna()]
            row[f"Peak_{d}_sites_mapped"] = len(gm)
            if len(gm) == 0:
                row.update({f"Peak_{d}_near_summit": 0, f"Peak_{d}_frac": np.nan, f"Peak_{d}_null_frac": np.nan,
                            f"Peak_{d}_p": np.nan, f"Peak_{d}_TFs": ""})
                continue
            obs = int(gm[f"{d}_near_summit"].astype(bool).sum())
            nc = null_counts(gm, v, P[v])
            nulls[(s, u, v)] = (obs, len(gm), nc)
            tfl = sorted(set(t for x in gm[f"{d}_TFs"] if x for t in x.split(";")))
            row.update({f"Peak_{d}_near_summit": obs, f"Peak_{d}_frac": round(obs / len(gm), 3),
                        f"Peak_{d}_null_frac": round(nc.mean() / len(gm), 3),
                        f"Peak_{d}_p": (1 + (nc >= obs).sum()) / (NNULL + 1), f"Peak_{d}_TFs": ";".join(tfl)})
        summ.append(row)
    sm = pd.DataFrame(summ)
    for s in pc.RUNS:
        for d in DB.values():
            idx = sm.Set == s
            sm.loc[idx, f"Peak_{d}_q"] = bh(sm.loc[idx, f"Peak_{d}_p"])

    def label(r):
        if r.Peak_Huo_sites_mapped + r.Peak_Galli_sites_mapped == 0:
            return "NOT_MAPPABLE"
        if r.Peak_Huo_near_summit + r.Peak_Galli_near_summit == 0:
            return "NO_PEAK"
        qs = [q for q in [r.Peak_Huo_q, r.Peak_Galli_q] if pd.notna(q)]
        ps = [p for p in [r.Peak_Huo_p, r.Peak_Galli_p] if pd.notna(p)]
        if qs and min(qs) < 0.1:
            return "PEAK_ENRICHED"
        if ps and min(ps) < 0.05:
            return "PEAK_ENRICHED_NOMINAL"
        return "PEAK_OVERLAP"
    sm["Peak_Label"] = sm.apply(label, axis=1)
    sm.to_csv(f"{PK}/motif_peak_support.tsv", sep="\t", index=False)

    # ------------------------------------------------ pooled group tests
    fc = pd.read_csv(f"{OUT}/final_candidates_test.csv")
    final_ids = set(x.strip() for m in fc["Motif(s)"] for x in m.split("/"))
    # a distinct candidate matrix can be listed as several records (" / "), e.g. from orthogroups
    # built from the same sequences: count each distinct motif once, using the first listed record
    final_distinct = set(m.split("/")[0].strip() for m in fc["Motif(s)"])
    groups = []
    for s in pc.RUNS:
        nov = pd.read_csv(f"{OUT}/{s}/{s}_novelty.csv")
        lab = dict(zip(nov.Motif_UID, nov.Novelty_Label))
        defs = [("all C4_SPECIFIC", set(nov.Motif_UID))] + [(l, {u for u, x in lab.items() if x == l}) for l in
                                                            ["KNOWN_DAPSEQ", "KNOWN_JASPAR", "WEAK_MATCH", "NOVEL"]]
        if s == "test":
            defs.append(("Final candidates", final_ids))
            defs.append(("Final candidates, distinct (one record per motif)", final_distinct))
        for name, ids in defs:
            for v in ["v4", "v5"]:
                ks = [k for k in nulls if k[0] == s and k[1] in ids and k[2] == v]
                if not ks:
                    continue
                obs = sum(nulls[k][0] for k in ks); n = sum(nulls[k][1] for k in ks)
                nc = np.sum([nulls[k][2] for k in ks], axis=0)
                groups.append(dict(Set=s, Group=name, Database=DB[v], Motifs=len(ks), Sites=n, Near_summit=obs,
                                   Observed_frac=round(obs / n, 3), Null_frac=round(nc.mean() / n, 3),
                                   Enrichment=round(obs / max(nc.mean(), 1e-9), 2),
                                   p_enriched=(1 + (nc >= obs).sum()) / (NNULL + 1),
                                   p_depleted=(1 + (nc <= obs).sum()) / (NNULL + 1)))
    gp = pd.DataFrame(groups)
    gp.to_csv(f"{PK}/group_tests.tsv", sep="\t", index=False)
    log(gp.to_string(index=False))

    for s in pc.RUNS:
        nov = pd.read_csv(f"{OUT}/{s}/{s}_novelty.csv")
        out = nov.merge(sm[sm.Set == s].drop(columns="Set"), on="Motif_UID", how="left")
        out["Peak_Label"] = out.Peak_Label.fillna("NO_MAIZE_SITE")
        out.to_csv(f"{OUT}/{s}/{s}_novelty_peaks.csv", index=False)
        log(f"{s}: " + ", ".join(f"{k} {n}" for k, n in out.Peak_Label.value_counts().items()))
        sites[sites.Set == s].to_csv(f"{PK}/{s}_sites.tsv", sep="\t", index=False)
    open(f"{PK}/STATUS", "w").write(("DONE" if pass6 else "DONE_METHOD_CHECK_FAILED") + "\n")
    log("peak_support.py finished")


if __name__ == "__main__":
    main()
