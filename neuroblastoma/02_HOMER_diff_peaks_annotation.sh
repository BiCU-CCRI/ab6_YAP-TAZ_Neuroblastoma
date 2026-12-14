#!/bin/bash
set -euo pipefail

# Set HOMER and output directories relative to this script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
HOMER_DIR="${HOMER_DIR:-${SCRIPT_DIR}/homer}"
OUT_DIR="${SCRIPT_DIR}/results/ATAC-seq/ATAC-seq_MES_vs_ADR"

# HOMER's scripts call helper tools (bed2pos.pl, assignGenomeAnnotation, ...)
# by bare name, so homer/bin must be on PATH
export PATH="${HOMER_DIR}/bin:${PATH}"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${OUT_DIR}/bed_diff_ADR.bed" \
  hg38 \
  -log \
  -annStats "${OUT_DIR}/ATAC_genome_states_dataframe_ADR.csv" \
  > "${OUT_DIR}/homer_annotatePeaks_diff_ADR.txt"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${OUT_DIR}/bed_diff_MES.bed" \
  hg38 \
  -log \
  -annStats "${OUT_DIR}/ATAC_genome_states_dataframe_MES.csv" \
  > "${OUT_DIR}/homer_annotatePeaks_diff_MES.txt"
