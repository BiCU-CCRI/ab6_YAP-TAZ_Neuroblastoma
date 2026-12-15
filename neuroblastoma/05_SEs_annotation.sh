#!/bin/bash
set -euo pipefail

# Resolve script directory and HOMER / BED locations
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
HOMER_DIR="${HOMER_DIR:-${SCRIPT_DIR}/homer}"
BEDS_DIR="${BEDS_DIR:-${SCRIPT_DIR}/temp_results/BEDs}"

# HOMER's scripts call helper tools (bed2pos.pl, assignGenomeAnnotation, ...)
# by bare name, so homer/bin must be on PATH
export PATH="${HOMER_DIR}/bin:${PATH}"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${BEDS_DIR}/CLB_SKN_A_chr.bed" hg38 > "${BEDS_DIR}/CLB_SKN_A_homer_annot.csv"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${BEDS_DIR}/CLB_SKN_M_chr.bed" hg38 > "${BEDS_DIR}/CLB_SKN_M_homer_annot.csv"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${BEDS_DIR}/CLB_SKN_AM_chr.bed" hg38 > "${BEDS_DIR}/CLB_SKN_AM_homer_annot.csv"

# annotate the _u - super unique SEs
perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${BEDS_DIR}/CLB_SKN_A_u_chr.bed" hg38 > "${BEDS_DIR}/CLB_SKN_A_u_homer_annot.csv"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${BEDS_DIR}/CLB_SKN_M_u_chr.bed" hg38 > "${BEDS_DIR}/CLB_SKN_M_u_homer_annot.csv"

perl "${HOMER_DIR}/bin/annotatePeaks.pl" \
  "${BEDS_DIR}/CLB_SKN_AM_u_chr.bed" hg38 > "${BEDS_DIR}/CLB_SKN_AM_u_homer_annot.csv"