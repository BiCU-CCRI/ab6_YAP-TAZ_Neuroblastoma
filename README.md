# YAP/TAZ-AP-1 Regulation in Mesenchymal Neuroblastoma

Analysis code, processed intermediates, and manuscript figure exports (`neuroblastoma/results/*/for_paper/`) for multi-omics profiling (RNA-seq, ATAC-seq, CUT&RUN, TOBIAS footprinting, and LILY super-enhancers) of YAP/TAZ and AP-1 transcriptional regulation across mesenchymal (MES) and adrenergic (ADRN) neuroblastoma states.

### Data Availability (NCBI GEO)

Raw and track-level sequencing data associated with this study are deposited in NCBI Gene Expression Omnibus (GEO):

| Assay | GEO Accession | Link |
|---|---|---|
| **ATAC-seq** | `GSE275985` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275985 |
| **CUT&RUN** | `GSE275987` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275987 |
| **RNA-seq** | `GSE275995` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275995 |

*(Note: Some supplemental/raw files in these GEO records may still be pending final upload or public release.)*

---

## 1. Repository Structure

```text
.
├── LICENSE
├── README.md
├── .env.example                     # Optional env overrides (copy to .env if needed)
├── run_rstudio_ccri_4.5.1.sh        # Slurm + Apptainer launcher for RStudio Server (R 4.5.1)
├── workspace.Rproj
└── neuroblastoma/
    ├── neuroblastoma.Rproj          # Canonical project root for nb_root() / nb_path()
    ├── R_packages_4.5.1.txt         # Pinned R 4.5.1 package/version manifest
    ├── 01_RNA_seq_*.Rmd             # RNA-seq differential expression, GSEA, ssGSEA
    ├── 02_CnR_analysis.Rmd          # CUT&RUN DiffBind, motif/peak & signature enrichment
    ├── 02_HOMER_diff_peaks_annotation.sh
    ├── 03_ATAC_seq_*.Rmd            # ATAC-seq DAR, chromVAR motif & K975/OE analyses
    ├── 04_TOBIAS_footprints_MES_vs_ADR.sh
    ├── 05_IGV_tracks_MES_vs_ADR.sh
    ├── 05_Lily_CNR_SuperEnh_detection.sh
    ├── 05_SEs_annotation.sh
    ├── 05_lily_CNR_SuperEnh_detection_last_R_part.R
    ├── 06_ATAC-seq_K975_SEs.Rmd     # MES super-enhancer accessibility upon K975 treatment
    ├── 08_SupFig21a_DTC_cohort_ssGSEA.R
    ├── LILY/                        # LILY super-enhancer calling scripts
    ├── data/                        # Processed count/peak tables & metadata
    ├── resources/                   # Shared R helpers, gene sets, JASPAR2022.sqlite, blacklists
    ├── scripts/                     # Consensus peak builder from CUT&RUN BAMs
    └── results/
        ├── RNA-seq/for_paper/       # Manuscript RNA-seq & DTC panels (28 files)
        ├── CnR/for_paper/           # Manuscript CUT&RUN & LILY SE panels (12 files)
        └── ATAC-seq/for_paper/      # Manuscript ATAC-seq, TOBIAS & IGV panels (57 files)
```

---

## 2. Software & CCRI HPC Environment

All R and R Markdown analyses target **R 4.5.1** using the CCRI Apptainer image:

- Default container image: `/research/lab_ccri_bicu/public/images/apptainer_images/Rstudio-4.5.1-claude-celltypist_260721.sif` (override via `R_APPTAINER_IMG`).
- Full pinned package/version list (257 unique packages across `R/4.5/` and `neuroblastoma/R/4.5/`): [`neuroblastoma/R_packages_4.5.1.txt`](neuroblastoma/R_packages_4.5.1.txt).

### Interactive RStudio Server (Slurm + Apptainer)

Submit from the repository root:

```bash
sbatch run_rstudio_ccri_4.5.1.sh
```

You can override the container image or external raw data folder before submitting:

```bash
R_APPTAINER_IMG=/path/to/Rstudio-4.5.1.sif RAW_DATA_DIR=/path/to/raw_data sbatch run_rstudio_ccri_4.5.1.sh
```

### Non-Interactive R / R Markdown Execution on HPC

```bash
REPO_ROOT="$(pwd -P)"
SIF_IMG="${R_APPTAINER_IMG:-/research/lab_ccri_bicu/public/images/apptainer_images/Rstudio-4.5.1-claude-celltypist_260721.sif}"

module load apptainer/1.1.9
apptainer exec --cleanenv \
  --bind /nobackup:/nobackup,/research:/research \
  --env R_LIBS_USER="${REPO_ROOT}/R/4.5:${REPO_ROOT}/neuroblastoma/R/4.5" \
  --pwd "${REPO_ROOT}/neuroblastoma" \
  "${SIF_IMG}" Rscript -e 'rmarkdown::render("01_RNA_seq_analysis_MES_vs_ADR.Rmd", envir = new.env())'
```

All active scripts resolve paths relative to `neuroblastoma/neuroblastoma.Rproj` via `nb_root()` / `nb_path(...)`, so they run cleanly from either the repository root or `neuroblastoma/` without relying on user-specific `~` symlinks.

- **Parallelism / memory (`BIOCPARALLEL_WORKERS`):** `BiocParallel` defaults to `1` worker (`SerialParam()`) so `chromVAR` runs safely within `--mem=32G`; set `BIOCPARALLEL_WORKERS=8` (or higher) when running with more RAM/CPUs.
- **Stochastic & numerical reproducibility note:** `fgsea` estimates normalized enrichment scores (`NES`) and extreme tail `padj` values via randomized multilevel splitting Monte Carlo sampling (partitioned across `BiocParallel` workers when multiple CPU cores are allocated). Re-running GSEA scripts across different CPU core counts or cluster nodes can therefore produce minor Monte Carlo variation in `NES`/`padj` plot subtitles (as well as `~1e-6` `apeglm` L-BFGS shrinkage jitter or `ggrepel` label-nudge differences) without altering the underlying gene signatures, enrichment curves, or differential calls.

---

## 3. Recommended Execution Order

Downstream scripts consume intermediates written by upstream analyses. Run in the following order:

1. **Core MES vs ADRN RNA-seq signature** (writes `resources/mes_adrn_GS_frm_RNA_seq.tsv` and `MES_vs_ADR_comprehensive_results.xlsx`):
   - `neuroblastoma/01_RNA_seq_analysis_MES_vs_ADR.Rmd`
2. **K975 YAP/TAZ inhibition RNA-seq** (writes `cell_type_{24h,48h}_vs_control.xlsx` and `resources/mes_adrn_GS_frm_k975_*.tsv`):
   - `neuroblastoma/01_RNA-seq_YAP_TAZ_inhibition.Rmd`
3. **Remaining RNA-seq & DTC cohort analyses** (parallelizable after Step 2):
   - `neuroblastoma/01_RNA_seq_OverExpression_analysis.Rmd`
   - `neuroblastoma/01_RNA_seq_WWTR1_OE_analysis.Rmd`
   - `neuroblastoma/01_RNA_seq_shRNA_analysis_merged.Rmd` (and `01_RNA_seq_shRNA_analysis.Rmd`)
   - `neuroblastoma/08_SupFig21a_DTC_cohort_ssGSEA.R` *(requires excluded `decon_eda_louis.RData`; see §4)*
4. **CUT&RUN & LILY super-enhancers** (after Steps 1 & 2):
   - `neuroblastoma/02_CnR_analysis.Rmd` *(writes `results/CnR/DBobj_list_cons.RDS`)*
   - `neuroblastoma/05_lily_CNR_SuperEnh_detection_last_R_part.R` *(runs directly from committed `DBobj_list_cons.RDS` and `results/CnR/CnR_LILY/`)*
5. **ATAC-seq analyses** (after Step 1):
   - `neuroblastoma/03_ATAC_seq_analysis.Rmd` *(writes `fig04c_motifs_top31_per_direction.csv` and split `DAR_results_M_VS_A` outputs)*
   - `neuroblastoma/03_ATAC-seq_k975_inhibition_SH_with_batch_variable.Rmd` *(writes SK-N-SH `DAR_results_time_{24h,48h}_vs_control.xlsx`)*
   - `neuroblastoma/03_ATAC-seq_k975_inhibition.Rmd` *(after SK-N-SH K975 ATAC-seq)*
   - `neuroblastoma/06_ATAC-seq_K975_SEs.Rmd` *(after SK-N-SH K975 ATAC-seq; uses committed `MES_SE_*/scores_per_transcript*.tab`)*
   - `neuroblastoma/03_ATAC_seq_OverExpression_analysis.Rmd` *(after `03_ATAC_seq_analysis.Rmd`)*

---

## 4. Excluded Large, Raw & GEO-Bound Datasets

To satisfy GitHub file-size limits (<100 MB) and keep raw/GEO-bound sequencing files out of version control, the following files are excluded via `.gitignore`:

| Excluded Item | Size | Reason / How to Obtain or Rebuild |
|---|---:|---|
| `neuroblastoma/data/CnR/consensus_peaks/dba_*.RData` (5 files) | ~983 MB | DiffBind objects built from raw CUT&RUN BAMs. Rebuild from raw BAMs/peaks with `neuroblastoma/scripts/build_CnR_consensus.R`. The downstream `neuroblastoma/results/CnR/DBobj_list_cons.RDS` (6.5 MB) is committed so `05_lily_CNR_SuperEnh_detection_last_R_part.R` runs without `dba_*.RData`. |
| `neuroblastoma/data/other/decon_eda_louis.RData` | 104 MB | Clinical DTC cohort expression and relapse metadata (exceeds GitHub 100 MB limit). Required to run `08_SupFig21a_DTC_cohort_ssGSEA.R` (place in `neuroblastoma/data/other/decon_eda_louis.RData`; the script fails fast with a clear message if missing). |
| `neuroblastoma/homer/` & `neuroblastoma/resources/genome_chromosomes_GRCh38.102/` | ~5.3 GB / >200 MB | Local HOMER installation and GRCh38 chromosome FASTAs. Required only to re-run `02_HOMER_diff_peaks_annotation.sh` or `05_SEs_annotation.sh` (configure via `HOMER_DIR`). If `homer/` was configured with `configureHomer.pl` under `/home/<user>/neuroblastoma/homer`, either bind-mount `neuroblastoma/` via `run_rstudio_ccri_4.5.1.sh` or re-run `configureHomer.pl` / bind-mount `"${REPO_ROOT}/neuroblastoma/homer"` when running `apptainer exec --no-home`. |
| `raw_data/` & track intermediates (`*.bam`, `*.bai`, `*.bw`, `*.bigWig`, `TOBIAS/ATACorrect_*/`, `bigwig_mean/`) | >70 GB | Raw sequencing/alignment/coverage tracks deposited in GEO (`GSE275985` ATAC-seq, `GSE275987` CUT&RUN, `GSE275995` RNA-seq). Required only to re-run `04_TOBIAS_footprints_MES_vs_ADR.sh` (TOBIAS footprinting -> `TOBIAS/BINDetect/` & `fig04d_*`), `05_IGV_tracks_MES_vs_ADR.sh` (IGV tracks -> `fig05a_SupFig08d_IGV_*`), `05_Lily_CNR_SuperEnh_detection.sh` (HMCan/LILY BAM super-enhancer calling), or to recompute `MES_SE_*/scores_per_transcript*.tab` from ATAC-seq bigWigs via `neuroblastoma/resources/multiBigWigSummary.sh` (override via `RAW_DATA_DIR`, `GENOME_FASTA`, `TOBIAS_BIN`, `DEEPTOOLS_BIN`). |
| `neuroblastoma/data/ATACseq/consensus_peaks.mLb.clN.annotatePeaks.txt` | 101 MB | Uncompressed peak annotation table. Committed in compressed form as `consensus_peaks.mLb.clN.annotatePeaks.txt.gz` (~24 MB), which all ATAC-seq scripts read directly. |
| `DAR_results_M_VS_A.xlsx` full `results_all` sheet | ~110 MB | Split to fit GitHub limits: `DAR_results_M_VS_A.xlsx` retains `results_signif` and `de_details`, while the full 269k-peak `results_all` table is saved as `DAR_results_M_VS_A_results_all.tsv.gz`. |

### Note on `08_SupFig21a_DTC_cohort_ssGSEA.R` Output Columns (4-col vs 6-col CSV)

- **On a clean GitHub clone** (without the optional legacy `neuroblastoma/results_before_Nov2026/` archive), `neuroblastoma/results/RNA-seq/for_paper/SupFig21a_ssGSEA_ADR_MES_DTC_cohort_scores.csv` contains **4 score columns**: `ADR_groen`, `ADR_this_study`, `MES_groen`, `MES_this_study`.
- **When `results_before_Nov2026/` is present locally**, the script also appends 2 historical comparison columns (`ADR_this_study_submitted`, `MES_this_study_submitted`, yielding **6 columns** total).
- The generated heatmap (`SupFig21a_ssGSEA_ADR_MES_DTC_cohort_heatmap.pdf`) is identical in both modes.

---

## 5. License

Analysis code in this repository is released under the [MIT License](LICENSE). Third-party scripts under `neuroblastoma/LILY/` (Boeva et al., *Nature Genetics*, 2017) remain subject to their original authors' terms.
