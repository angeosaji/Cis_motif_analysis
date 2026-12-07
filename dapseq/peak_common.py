#!/usr/bin/env python
"""Shared settings and helpers for the DAP-seq peak-support scripts
(peak_support.py, check_peak_robustness.py).

  collect_promoters  maize promoters (GRM/AC1/AC2 headers) from the C4-vs-C3 run folders
  map_promoters      minimap2 (asm5) of the promoters to B73 v4 / v5; keeps primary hits with
                     >=95% query coverage and >=98% identity
  qmap               promoter position -> genome position, from the CIGAR string
  meme_sites         MEME sites of selected motifs from meme_out/meme.txt
  load_peaks         DAP-seq peaks overlapping the mapped promoters, with summit (or peak centre)

Paths: PROJECT_DIR (default: current directory) must contain the run folders
<set>_c4_c3, clade_subtraction/, dapseq_comparison/ and dap_seq/ (see README.md).
Tools: minimap2, bedtools and fimo are taken from PATH, or from TOOLS_BIN / MEME_BIN if set.
"""
import glob, os, re, subprocess
from collections import defaultdict
import numpy as np, pandas as pd

BASE = os.path.abspath(os.environ.get("PROJECT_DIR", os.getcwd()))
OUT = f"{BASE}/dapseq_comparison"
PK = f"{OUT}/peaks"
CHK = f"{OUT}/checks"
G = f"{BASE}/dap_seq/genomes"
TOOLS_BIN = os.environ.get("TOOLS_BIN", "")
MEME_BIN = os.environ.get("MEME_BIN", "")
RUNS = {"test": "test_c4_c3",
        "control": "control_c4_c3",
        "poscontrol": "poscontrol_c4_c3"}
MAIZE = re.compile(r"^(GRM|AC1|AC2)")
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
rc = lambda s: s.translate(COMP)[::-1]
os.makedirs(PK, exist_ok=True); os.makedirs(CHK, exist_ok=True)


def tool(name, bindir=TOOLS_BIN):
    return os.path.join(bindir, name) if bindir else name


def log(*a):
    print(*a, flush=True)


def read_fasta(path):
    recs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs[name] = "".join(buf)
            name, buf = line[1:].split()[0] if line[1:].split() else "", []
        else:
            buf.append(line.strip())
    if name is not None:
        recs[name] = "".join(buf)
    return recs


# ---------------------------------------------------------------- promoters
def collect_promoters():
    prom = {}          # name -> seq
    og_members = defaultdict(set)   # (set, OG) -> maize names
    conflicts = 0
    for s, run in RUNS.items():
        for fa in glob.glob(f"{BASE}/{run}/*_OG/*_OG.fasta"):
            og = os.path.basename(fa)[:-6]
            for n, seq in read_fasta(fa).items():
                if not MAIZE.match(n) or not seq:
                    continue
                seq = seq.upper()
                if n in prom and prom[n] != seq:
                    conflicts += 1
                    continue
                prom[n] = seq
                og_members[(s, og)].add(n)
    log(f"maize promoters: {len(prom)} unique names, {conflicts} name conflicts (kept first)")
    with open(f"{PK}/maize_promoters.fa", "w") as f:
        for n, seq in prom.items():
            f.write(f">{n}\n{seq}\n")
    return prom, og_members, conflicts


def map_promoters(v):
    paf = f"{PK}/promoters_{v}.paf"
    if not os.path.exists(paf):
        subprocess.run(f"{tool('minimap2')} -t 16 -c -x asm5 --secondary=no {G}/B73_{v}.mmi "
                       f"{PK}/maize_promoters.fa > {paf}.tmp && mv {paf}.tmp {paf}",
                       shell=True, check=True)
    best = {}
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        tags = dict((t[:2], t[5:]) for t in f[12:])
        if tags.get("tp") != "P":
            continue
        q, qlen, qs, qe, strand, t, ts, te, nmatch, alen = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        cov, ident = (qe - qs) / qlen, nmatch / alen
        if q not in best or nmatch > best[q]["nmatch"]:
            best[q] = dict(q=q, qlen=qlen, qs=qs, qe=qe, strand=strand, chrom=t, ts=ts, te=te,
                           nmatch=nmatch, cov=cov, ident=ident, cigar=tags["cg"])
    rows = []
    for q, b in best.items():
        b["ok"] = b["cov"] >= 0.95 and b["ident"] >= 0.98
        rows.append(b)
    df = pd.DataFrame(rows)
    df.drop(columns=["cigar"]).to_csv(f"{PK}/promoter_map_{v}.tsv", sep="\t", index=False)
    return {r["q"]: r for r in rows if r["ok"]}


def qmap(b):
    """array: query position -> target position (-1 if not aligned)"""
    m = np.full(b["qlen"], -1, dtype=np.int64)
    t = b["ts"]
    if b["strand"] == "+":
        q, step = b["qs"], 1
    else:
        q, step = b["qe"] - 1, -1
    for n, op in re.findall(r"(\d+)([MIDNX=])", b["cigar"]):
        n = int(n)
        if op in "M=X":
            for i in range(n):
                m[q] = t + i
                q += step
            t += n
        elif op == "I":
            q += step * n
        elif op in "DN":
            t += n
    return m


# ---------------------------------------------------------------- motif sites
def meme_sites(meme_txt, wanted):
    """{motif_id: [(seq, strand, start1, site)]} for MEME-N in wanted"""
    out = defaultdict(list)
    lines = open(meme_txt).read().split("\n")
    i = 0
    while i < len(lines):
        m = re.match(r"\s*Motif \S+ (MEME-\d+) sites sorted by position p-value", lines[i])
        if m and m.group(1) in wanted:
            mid = m.group(1)
            i += 4
            while i < len(lines) and not lines[i].startswith("---"):
                f = lines[i].split()
                if len(f) >= 5:
                    # name strand start p-value [left] site [right]
                    out[mid].append((f[0], f[1], int(f[2]), f[4:]))
                i += 1
        i += 1
    return out


def fix_site(toks, width):
    if len(toks) == 3:
        return toks[1]
    cands = [t for t in toks if len(t) == width]
    return cands[0] if len(cands) == 1 else None


# ---------------------------------------------------------------- peaks
def load_peaks(v, spans):
    """peaks overlapping mapped promoter spans: DataFrame chrom,start,end,TF,summit"""
    bed = f"{PK}/promoter_spans_{v}.bed"
    spans.to_csv(bed, sep="\t", header=False, index=False)
    out = f"{PK}/peaks_in_promoters_{v}.tsv"
    if v == "v4":
        files, pat = sorted(glob.glob(f"{BASE}/dap_seq/Huo/peaks_filter_before/*_filter_before.bed")), "_filter_before.bed"
    else:
        files, pat = sorted(glob.glob(f"{BASE}/dap_seq/galli_nat_plants/peaks/B73v5_GEM3_narrowPeak_Unified/*_GEM_events.narrowPeak")), "_GEM_events.narrowPeak"
    if not os.path.exists(out):
        cmd = (f"awk -v OFS='\\t' 'FNR==1{{n=FILENAME; sub(/.*\\//,\"\",n); sub(/{pat}$/,\"\",n)}}"
               f"{{s=(NF>=10 && $10>=0)? $2+$10 : int(($2+$3)/2); print $1,$2,$3,n,s}}' {' '.join(files)} "
               f"| {tool('bedtools')} intersect -u -a stdin -b {bed} > {out}.tmp && mv {out}.tmp {out}")
        subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    pk = pd.read_csv(out, sep="\t", header=None, names=["chrom", "start", "end", "TF", "summit"])
    return pk, [os.path.basename(f)[:-len(pat)] for f in files]
