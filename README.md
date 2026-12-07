# C4 promoter cis-motif analysis

Scripts to find cis-regulatory motifs in the promoters (2 kb upstream) of maize-anchored orthogroups
from ten grass species that are enriched in C4 grasses compared with C3 grasses, and to separate
them from motifs that only reflect the PACMAD vs BEP clade split.

The analysis has six parts:

1. **Motif discovery (C4 vs C3)**: XSTREME on each orthogroup, then TomTom against JASPAR, FIMO
   in the control group, and per-motif tables.
2. **Clade check (PACMAD vs BEP)**: the same pipeline with PACMAD as the primary set and BEP as the control set.
3. **Clade subtraction**: each C4-vs-C3 MEME motif is labelled `CLADE_SHARED` (it matches a
   PACMAD-vs-BEP MEME motif of the same orthogroup), `C4_SPECIFIC` or `NOT_TESTED`.
4. **Novelty check**: the `C4_SPECIFIC` motifs are compared with published maize DAP-seq motifs
   and JASPAR plant motifs (`KNOWN_DAPSEQ`, `KNOWN_JASPAR`, `WEAK_MATCH`, `NOVEL`), then the final
   test-set candidates are selected.
5. **Test-only check**: every test motif is compared with all control motifs.
6. **DAP-seq peak support**: motif sites are placed on the B73 genome and tested for enrichment
   near published DAP-seq peak summits.

## Requirements

- MEME Suite 5.5.9 (`xstreme`, `tomtom`, `fimo`) and `xmlstarlet`. The pipeline scripts activate a
  conda environment named `meme_analysis` that holds these tools plus Python 3 with pandas.
- Python 3 with pandas, numpy and scipy for the `dapseq/` and `test_only/` scripts.
- `pdftotext` (poppler) for `build_dapseq_db.py`.
- `bedtools` and `minimap2` for the peak support. Tools are taken from `PATH`, or from `TOOLS_BIN`
  (bedtools, minimap2) and `MEME_BIN` (fimo) if set.

## Species and groups

Sequences are assigned to groups by the prefix of their FASTA header.

| Prefix | Species | Photosynthesis | Clade |
|---|---|---|---|
| GRM, AC1, AC2 | *Zea mays* | C4 | PACMAD |
| ELE | *Eleusine coracana* | C4 | PACMAD |
| Sev | *Setaria viridis* | C4 | PACMAD |
| Uro | *Urochloa fusca* | C4 | PACMAD |
| Pah | *Panicum hallii* | C4 | PACMAD |
| Pav | *Panicum virgatum* | C4 | PACMAD |
| Cha | *Chasmanthium laxum* | C3 | PACMAD |
| OEL | *Dichanthelium oligosanthes* | C3 | PACMAD |
| Bra | *Brachypodium distachyon* | C3 | BEP |
| LOC | *Oryza sativa* | C3 | BEP |

```
C4     = GRM|AC1|AC2|ELE|Sev|Uro|Pah|Pav        C3  = Bra|Cha|LOC|OEL
PACMAD = GRM|AC1|AC2|ELE|Sev|Uro|Pah|Pav|Cha|OEL BEP = Bra|LOC
```

An orthogroup is run only if both groups have at least 2 sequences.

## Required inputs

- **Orthogroup promoter FASTAs**: one file per orthogroup, named `GRMZM<id>_OG.fasta`, with the
  2 kb upstream sequences of all species. There is one folder per gene set: `test`, `control`, and a
  positive control (`poscontrol`). `input_prep/control_ortho.sh` selects the orthogroup rows for a
  gene list from an orthogroup table.
- **JASPAR 2026 CORE plants**: `JASPAR2026_CORE_plants.meme` and its metadata table
  `jaspar_plants_metadata.csv` (tab-separated; columns include `matrix_id`, `name`, `class`,
  `family`, `species`, `type`).
- **Published maize DAP-seq data**, under `dap_seq/`:
  - Huo et al. 2025, *Mol Plant*, doi:10.1016/j.molp.2025.08.009; Zenodo 10.5281/zenodo.16027369.
    Files: `dap_seq/Huo/motifs_meme/<TF>__<family>.meme` and
    `dap_seq/Huo/peaks_filter_before/<TF>_filter_before.bed` (B73 v4, chromosomes `chr1`…`chr10`).
  - Galli et al. 2025, *Nat Plants*, doi:10.1038/s41477-025-02007-8; Zenodo 10.5281/zenodo.14991915.
    Files: `dap_seq/galli_nat_plants/motifs/gem02_rep_memechip00_onefile/gem02_rep_memechip00_m1.txt`,
    `dap_seq/galli_nat_plants/peaks/B73v5_GEM3_narrowPeak_Unified/<TF>_GEM_events.narrowPeak`, and the
    supplementary tables PDF `dap_seq/galli_nat_plants/*Supplementary_Tables_1-2*.pdf`.
- **B73 genomes** for the peak support, as minimap2 indexes in `dap_seq/genomes/`:
  - `B73_v4.mmi` from Ensembl Plants release 49 (`Zea_mays.B73_RefGen_v4.dna.toplevel.fa.gz`),
    with chromosome names `1`…`10` renamed `chr1`…`chr10` to match the Huo peaks;
  - `B73_v5.mmi` from MaizeGDB `Zm-B73-REFERENCE-NAM-5.0.fa.gz`;
  - both indexed with `minimap2 -x asm5 -d B73_<v>.mmi B73_<v>.fa`, using the first header token
    as the sequence name.

## Folder layout

All commands below are run from one project directory (`PROJECT_DIR`), with these scripts in
`scripts/` (this repository):

```
PROJECT_DIR/
  scripts/                    this repository
  inputs/{test,control,poscontrol}/*_OG.fasta
  JASPAR2026_CORE_plants.meme, jaspar_plants_metadata.csv
  dap_seq/                    published DAP-seq data and genomes (see above)
  {test,control,poscontrol}_c4_c3/        run folders (created by setup_run.sh)
  {test,control,poscontrol}_pacmad_bep/
  og_sequence_overlap.csv
  clade_subtraction/          clade labels per set
  dapseq_comparison/          novelty labels, final candidates, peak support
  test_only_check/            test-only motif table
```

## Scripts

| Folder | Script | Purpose |
|---|---|---|
| `input_prep/` | `control_ortho.sh` | Orthogroups that contain the genes of a gene list |
| | `og_sequence_overlap.py` | Test/control orthogroup pairs that share input sequences |
| `pipeline/` | `setup_run.sh` | Creates a run folder (FASTAs, step scripts, `run_config.sh`) |
| | `run_pipeline.sh` | Runs steps 1–9 in a run folder and writes `README_run.txt` |
| `pipeline/c4_c3/`, `pipeline/pacmad_bep/` | step scripts | One version per comparison (see below) |
| `clade_subtraction/` | `clade_subtract.py`, `run_subtraction.sh` | Clade labels per C4-vs-C3 MEME motif |
| `dapseq/` | `build_dapseq_db.py` | Merges Huo and Galli motifs into `db/dapseq_all.meme` + annotation |
| | `build_queries.py` | `C4_SPECIFIC` motifs per set as per-orthogroup query files |
| | `run_tomtom.sh` | Parallel TomTom, one process per query motif, `-thresh 0.5` |
| | `classify_novelty.py` | Novelty label, low-complexity flag, match to control motifs |
| | `subset_novel.py` | `NOVEL` motifs per set as query/target files |
| | `select_final_candidates.py` | Final test candidates (`final_candidates_test.csv/.meme`) |
| | `peak_common.py` | Shared helpers: promoter mapping to B73, MEME sites, peak extracts |
| | `peak_support.py` | Motif sites near DAP-seq peak summits, per motif and pooled per group |
| | `check_peak_robustness.py` | Group results with more null draws and a position-matched null |
| | `check_jaspar_reproduction.py` | The JASPAR TomTom reproduces the pipeline's JASPAR hits |
| | `run_db_consistency.sh`, `check_db_consistency.py` | Huo vs Galli and JASPAR consistency of the merged DAP-seq database |
| `test_only/` | `run_test_only.sh`, `build_test_only_motifs.py` | Test motifs similar to any control motif |

### Pipeline steps (per run folder)

| # | Script | What it does | Main output |
|---|---|---|---|
| 1 | `run_one_og.sh` | Splits each orthogroup FASTA by prefix; `xstreme --p <primary> --n <control> --evt 0.05 --minw 5 --maxw 30 --meme-mod anr` | `<OG>/<OG>_xst_out/` |
| 2 | `tomtom.sh` | TomTom of `combined.meme` vs JASPAR (`-thresh 0.01 -dist ed -min-overlap 6 -evalue`) | `<OG>/tomtom_out/` |
| 3 | `fixtomtomres.sh` | Merges the TomTom results and maps query IDs to MEME-N | `combined_tomtom.tsv` |
| 4 | `scan_motifs.sh` | FIMO (`--thresh 1e-6`) of the `xstreme.txt` motifs on the control-group promoters | `fimo_results/`, `combined_motif_table.tsv` |
| 5 | `finalmeme.py` | Collects the MEME motifs of table 4, renamed `<OG>_MEME-N` | `final_selected.meme` |
| 6 | `allmotifs.py` | One row per MEME motif with species presence; one row per site | `allmotifs.csv`, `motif_occurrence.csv` |
| 7 | `xstremeextraction_multiple_occurences.sh` | MEME site positions | `meme_positions.tsv` |
| 8 | `c3location.sh` / `bep_location.sh` | FIMO site positions in the control-group promoters | `fimo_c3_positions.tsv` / `fimo_bep_positions.tsv` |
| 9 | `cleaner_multiple.sh` | Restricts 7 and 8 to the motifs in `allmotifs.csv` | `meme_filtered.tsv`, `fimo_filtered.tsv` |

XSTREME runs MEME on the primary sequences only; the control set is used by STREME and SEA. All
later steps use the MEME motifs.

## Running the analysis

```bash
cd PROJECT_DIR
export PROJECT_DIR=$PWD
SC=scripts
B=dapseq_comparison
JASPAR=$PWD/JASPAR2026_CORE_plants.meme
META=$PWD/jaspar_plants_metadata.csv
```

**1. Motif discovery and clade check** (six runs):

```bash
for s in test control poscontrol; do
  bash $SC/pipeline/setup_run.sh c4_c3      inputs/$s ${s}_c4_c3      $JASPAR
  bash $SC/pipeline/setup_run.sh pacmad_bep inputs/$s ${s}_pacmad_bep $JASPAR
done
for r in {test,control,poscontrol}_{c4_c3,pacmad_bep}; do
  JOBS=20 ./$r/run_pipeline.sh        # status in $r/PIPELINE_STATUS, summary in $r/README_run.txt
done
```

**2. Clade subtraction:**

```bash
bash $SC/clade_subtraction/run_subtraction.sh .      # -> clade_subtraction/SUBTRACTION_SUMMARY.txt
```

**3. Novelty check:**

```bash
python $SC/dapseq/build_dapseq_db.py --dapseq dap_seq --out $B/db
for s in test control poscontrol; do
  python $SC/dapseq/build_queries.py --set $s --subtraction clade_subtraction/$s --out $B/query/${s}_C4_specific.meme
  mkdir -p $B/$s/tomtom
  bash $SC/dapseq/run_tomtom.sh $B/query/${s}_C4_specific_per_og $B/db/dapseq_all.meme $B/$s/tomtom/${s}_vs_dapseq.tsv
  bash $SC/dapseq/run_tomtom.sh $B/query/${s}_C4_specific_per_og $JASPAR $B/$s/tomtom/${s}_vs_jaspar.tsv
done
# test motifs vs control C4_SPECIFIC motifs (Also_in_control)
bash $SC/dapseq/run_tomtom.sh $B/query/test_C4_specific_per_og $B/query/control_C4_specific.meme \
     $B/test/tomtom/test_vs_control_C4specific.tsv
python $SC/dapseq/classify_novelty.py --set test --base $B --subtraction clade_subtraction/test \
       --jaspar-meta $META --in-control $B/test/tomtom/test_vs_control_C4specific.tsv
for s in control poscontrol; do
  python $SC/dapseq/classify_novelty.py --set $s --base $B --subtraction clade_subtraction/$s --jaspar-meta $META
done
```

Checks:

```bash
for s in test control poscontrol; do
  python $SC/dapseq/check_jaspar_reproduction.py --set $s --base $B --run ${s}_c4_c3 --subtraction clade_subtraction/$s
done
bash $SC/dapseq/run_db_consistency.sh $B $JASPAR $META     # -> $B/checks/db_consistency.md
```

**4. Final candidates:**

```bash
python $SC/input_prep/og_sequence_overlap.py inputs/test inputs/control og_sequence_overlap.csv
for s in test control; do python $SC/dapseq/subset_novel.py --set $s --base $B; done
mkdir -p $B/novel_overlap
bash $SC/dapseq/run_tomtom.sh $B/query/test_NOVEL_per_og $B/query/control_NOVEL.meme $B/novel_overlap/test_NOVEL_vs_control_NOVEL.tsv
bash $SC/dapseq/run_tomtom.sh $B/query/control_NOVEL_per_og $B/query/test_NOVEL.meme $B/novel_overlap/control_NOVEL_vs_test_NOVEL.tsv
python $SC/dapseq/select_final_candidates.py      # -> $B/final_candidates_test.csv / .meme
```

**5. Test-only check:**

```bash
bash $SC/test_only/run_test_only.sh .             # -> test_only_check/test_only_motifs.csv
```

**6. DAP-seq peak support:**

```bash
python $SC/dapseq/peak_support.py                 # -> $B/peaks/, $B/<set>/<set>_novelty_peaks.csv
python $SC/dapseq/check_peak_robustness.py        # -> $B/checks/peak_robustness.md
```

`peak_support.py` writes the promoter alignments and peak extracts to `$B/peaks/` and reuses them
if they are present. Its method check (DAP-seq motifs near their own TF's summits) is in
`$B/checks/peak_method_check.md`.

## Main outputs

| File | Content |
|---|---|
| `<run>/allmotifs.csv` | MEME motifs per orthogroup with species presence |
| `clade_subtraction/<set>/<set>_allmotifs_clade_flagged.csv` | C4-vs-C3 motifs with `Clade_Status` |
| `clade_subtraction/<set>/<set>_C4_specific_motifs.csv` | `C4_SPECIFIC` motifs |
| `dapseq_comparison/<set>/<set>_novelty.csv` | Novelty labels and best DAP-seq / JASPAR matches |
| `dapseq_comparison/final_candidates_test.csv` | Final candidate motifs (one row per distinct matrix) |
| `test_only_check/test_only_motifs.csv` | Test motifs with `Similar_motif_in_control` |
| `dapseq_comparison/<set>/<set>_novelty_peaks.csv` | Novelty table plus peak support per motif |
| `dapseq_comparison/peaks/group_tests.tsv` | Pooled peak enrichment per set and group |
