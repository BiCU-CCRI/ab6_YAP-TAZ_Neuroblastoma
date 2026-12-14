#!/bin/bash
# IGV material for Fig 5a / Suppl Fig 8d (Soeren inspects the loci himself): no bigWig copies, only
#  - results/ATAC-seq/for_paper/fig05a_SupFig08d_IGV_tracks.tsv  (sample, cell line, phenotype, batch, bigWig, narrowPeak)
#  - results/ATAC-seq/for_paper/fig05a_SupFig08d_IGV_session.xml  (MES then ADR, loci of the submitted panels, DAR/consensus BEDs)
#  - per cell line x phenotype mean bigWigs (deeptools bigwigAverage) in results/ATAC-seq/ATAC-seq_MES_vs_ADR/bigwig_mean/
# nf-core bigWigs are scaled to 1 million mapped reads (bigwig/scale/*.scale_factor.txt = 1e6 / mapped reads).
# Run inside the container (deeptools env): agent_tools/submit.sh igv 8 16G bash 05_IGV_tracks_MES_vs_ADR.sh
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd -P)"
W="${NB_ROOT:-${SCRIPT_DIR}}"
RAW_DATA_DIR="${RAW_DATA_DIR:-/nobackup/lab_ccri_bicu/internal/abykov/projects/ab6_soeren_neuroblastoma/adaptation_for_cemm/raw_data}"
NF="${NF:-${RAW_DATA_DIR}/ATAC-seq/outdir/bwa/merged_library}"
DEEPTOOLS_BIN="${DEEPTOOLS_BIN:-${REPO_ROOT}/envs/deeptools/bin}"
RES="${W}/results/ATAC-seq/ATAC-seq_MES_vs_ADR"
PAPER="${W}/results/ATAC-seq/for_paper"
MEAN="${RES}/bigwig_mean"
mkdir -p $PAPER $MEAN

# sample  cell_line  phenotype  batch  (MES first, NB6 excluded as in the DAR analysis)
SAMPLES="SH_M_ATAC_S131295 SK-N-SH MES bsf_1366
SK_N_SH_MES_rep1 SK-N-SH MES bsf_1860
SK_N_SH_MES_rep2 SK-N-SH MES bsf_1860
CLBM_M_ATAC_S131293 CLB-Ma MES bsf_1366
CLB_Ma_MES_rep1_ATAC_1885 CLB-Ma MES bsf_1885
CLB_Ma_MES_rep2_ATAC_1885 CLB-Ma MES bsf_1885
NB8_M_ATAC_S131289 STA-NB-8 MES bsf_1366
STA_NB_8_MES_rep1_ATAC_1885 STA-NB-8 MES bsf_1885
STA_NB_8_MES_rep2_ATAC_1885 STA-NB-8 MES bsf_1885
NB10_M_ATAC_S131291 STA-NB-10 MES bsf_1366
STA_NB_10_MES_rep2_ATAC_1885 STA-NB-10 MES bsf_1885
STA_NB_10_MES_rep2_2_ATAC_1885 STA-NB-10 MES bsf_1885
SH_A_ATAC_S131296 SK-N-SH ADR bsf_1366
SK_N_SH_ADR_rep1 SK-N-SH ADR bsf_1860
SK_N_SH_ADR_rep2 SK-N-SH ADR bsf_1860
CLBM_A_ATAC_S131294 CLB-Ma ADR bsf_1366
CLB_Ma_ADR_rep1_ATAC_1885 CLB-Ma ADR bsf_1885
CLB_Ma_ADR_rep2_ATAC_1885 CLB-Ma ADR bsf_1885
NB8_A_ATAC_S131290 STA-NB-8 ADR bsf_1366
STA_NB_8_ADR_rep1_ATAC_1885 STA-NB-8 ADR bsf_1885
STA_NB_8_ADR_rep2_ATAC_1885 STA-NB-8 ADR bsf_1885
NB10_A_ATAC_S131292 STA-NB-10 ADR bsf_1366
STA_NB_10_ADR_rep2_ATAC_1885 STA-NB-10 ADR bsf_1885
STA_NB_10_ADR_rep2_2_ATAC_1885 STA-NB-10 ADR bsf_1885"

TSV=$PAPER/fig05a_SupFig08d_IGV_tracks.tsv
printf "sample\tcell_line\tphenotype\tbatch\tbigwig_RPM\tnarrowPeak\tscale_factor\tmean_bigwig_cellline_phenotype\n" > $TSV
while read s cl ph b; do
  bw=$NF/bigwig/${s}_REP1.mLb.clN.bigWig; np=$NF/macs2/narrow_peak/${s}_REP1.mLb.clN_peaks.narrowPeak
  [ -s $bw ] && [ -s $np ] || { echo "missing file for $s" >&2; exit 1; }
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $s $cl $ph $b $bw $np "$(cat $NF/bigwig/scale/${s}_REP1.mLb.clN.scale_factor.txt)" $MEAN/${cl}_${ph}_mean.bigWig >> $TSV
done <<< "$SAMPLES"

# Mean bigWig per cell line x phenotype (3 replicates each); 50 bp bins keep all 8 files < 5 GB (10 bp bins: 6.6 GB)
for g in $(tail -n +2 $TSV | cut -f2,3 | sort -u | tr '\t' '_'); do
  [ -s $MEAN/${g}_mean.bigWig ] && continue
  bws=$(awk -F'\t' -v g=$g 'NR>1 && $2"_"$3==g {print $5}' $TSV)
  "${DEEPTOOLS_BIN}/bigwigAverage" -b $bws -o "$MEAN/${g}_mean.bigWig" --binSize 50 -p "${SLURM_CPUS_PER_TASK:-4}"
done

# IGV session: loci of the submitted panels (PDF page 11), MES tracks then ADR tracks, peaks + DAR BEDs
XML=$PAPER/fig05a_SupFig08d_IGV_session.xml
{
  echo '<?xml version="1.0" encoding="UTF-8" standalone="no"?>'
  echo '<Session genome="hg38" locus="chr11:102108447-102235424" version="8">'
  echo '  <Regions>'
  while read locus gene; do
    c=${locus%%:*}; r=${locus#*:}
    echo "    <Region chromosome=\"$c\" start=\"${r%-*}\" end=\"${r#*-}\" description=\"$gene\"/>"
  done <<'EOF'
chr11:102108447-102235424 YAP1
chr3:149515235-149666025 WWTR1
chr1:58778791-58786047 JUN
chr11:65890049-65904388 FOSL1
chr2:28389185-28417644 FOSL2
chr10:17227061-17240413 VIM
chr2:188965050-189185615 COL3A1_COL5A2
chr4:41742062-41750725 PHOX2B
chr9:133634363-133661329 DBH
EOF
  echo '  </Regions>'
  echo '  <Resources>'
  for f in $MEAN/*_MES_mean.bigWig $MEAN/*_ADR_mean.bigWig; do echo "    <Resource path=\"$f\"/>"; done
  tail -n +2 $TSV | cut -f5,6 | tr '\t' '\n' | while read f; do echo "    <Resource path=\"$f\"/>"; done
  for f in $RES/DAR_MES_open.bed $RES/DAR_ADR_open.bed $RES/consensus_peaks_MES_vs_ADR_filtered.bed; do echo "    <Resource path=\"$f\"/>"; done
  echo '  </Resources>'
  echo '</Session>'
} > $XML
du -sh $MEAN
