#!/bin/bash
# Fig 4d: aggregated TF footprints (TEAD1 MA0090.4, FOS::JUN MA0099.3), MES vs ADR, with TOBIAS (default parameters;
# the exact parameters of the submitted run are unknown).
# BAMs of all MES / ADR samples of the DAR analysis (NB6 excluded) are merged per phenotype, then
# ATACorrect -> FootprintScores -> BINDetect -> PlotAggregate (+-60 bp) on the corrected Tn5 signal.
# Needs results/ATAC-seq/ATAC-seq_MES_vs_ADR/consensus_peaks_MES_vs_ADR_filtered.bed (written by 03_ATAC_seq_analysis.Rmd).
# Run: sbatch --partition=shortq --qos=shortq --cpus-per-task=16 --mem=64G --time=11:00:00 \
#        --output=agent_tools/logs/tobias_%j.log 04_TOBIAS_footprints_MES_vs_ADR.sh
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
W="${NB_ROOT:-${SCRIPT_DIR}}"
RAW_DATA_DIR="${RAW_DATA_DIR:-/nobackup/lab_ccri_bicu/internal/abykov/projects/ab6_soeren_neuroblastoma/adaptation_for_cemm/raw_data}"
BAM_DIR="${BAM_DIR:-${RAW_DATA_DIR}/ATAC-seq/outdir/bwa/merged_library}"
GENOME="${GENOME_FASTA:-${GENOME:-/research/lab_ccri_bicu/public/references/Homo_sapiens/GRCh38/Ensembl/v102/Homo_sapiens_Genome.GRCh38.102.fa}}"
OUT="${W}/results/ATAC-seq/ATAC-seq_MES_vs_ADR/TOBIAS"
PAPER="${W}/results/ATAC-seq/for_paper"
PEAKS="${W}/results/ATAC-seq/ATAC-seq_MES_vs_ADR/consensus_peaks_MES_vs_ADR_filtered.bed"
MOTIFS="${OUT}/motifs_TEAD1_MA0090.4_FOSJUN_MA0099.3.jaspar"   # downloaded from the JASPAR 2024 REST API
CORES="${SLURM_CPUS_PER_TASK:-16}"
TOBIAS_BIN="${TOBIAS_BIN:-${W}/envs_agent/tobias/bin}"
export PATH="${TOBIAS_BIN}:${PATH}"
mkdir -p $OUT $PAPER
cd $OUT

# Blacklist with Ensembl chromosome names (no "chr"), peaks restricted to 3 columns
sed 's/^chr//' $W/resources/hg38-blacklist.v2.bed | cut -f1-3 > blacklist_noChr.bed
cut -f1-3 $PEAKS > peaks.bed

MES=(CLBM_M_ATAC_S131293 NB10_M_ATAC_S131291 NB8_M_ATAC_S131289 SH_M_ATAC_S131295
     SK_N_SH_MES_rep1 SK_N_SH_MES_rep2 CLB_Ma_MES_rep1_ATAC_1885 CLB_Ma_MES_rep2_ATAC_1885
     STA_NB_8_MES_rep1_ATAC_1885 STA_NB_8_MES_rep2_ATAC_1885 STA_NB_10_MES_rep2_ATAC_1885 STA_NB_10_MES_rep2_2_ATAC_1885)
ADR=(CLBM_A_ATAC_S131294 NB10_A_ATAC_S131292 NB8_A_ATAC_S131290 SH_A_ATAC_S131296
     SK_N_SH_ADR_rep1 SK_N_SH_ADR_rep2 CLB_Ma_ADR_rep1_ATAC_1885 CLB_Ma_ADR_rep2_ATAC_1885
     STA_NB_8_ADR_rep1_ATAC_1885 STA_NB_8_ADR_rep2_ATAC_1885 STA_NB_10_ADR_rep2_ATAC_1885 STA_NB_10_ADR_rep2_2_ATAC_1885)

for cond in MES ADR; do
  declare -n samples=$cond
  if [ ! -s ${cond}_merged.bam.bai ]; then
    samtools merge -f -@ $CORES -o ${cond}_merged.bam $(printf "$BAM_DIR/%s_REP1.mLb.clN.sorted.bam " "${samples[@]}")
    samtools index -@ $CORES ${cond}_merged.bam
  fi
  if [ ! -s ATACorrect_${cond}/${cond}_merged_corrected.bw ]; then
    TOBIAS ATACorrect --bam ${cond}_merged.bam --genome $GENOME --peaks peaks.bed --blacklist blacklist_noChr.bed \
      --outdir ATACorrect_${cond} --cores $CORES
  fi
  if [ ! -s ${cond}_footprints.bw ]; then
    TOBIAS FootprintScores --signal ATACorrect_${cond}/${cond}_merged_corrected.bw --regions peaks.bed \
      --output ${cond}_footprints.bw --cores $CORES
  fi
done

TOBIAS BINDetect --motifs $MOTIFS --signals MES_footprints.bw ADR_footprints.bw --genome $GENOME --peaks peaks.bed \
  --cond-names MES ADR --outdir BINDetect --cores $CORES

for tf in TEAD1_MA0090.4 FOSJUN_MA0099.3; do
  bed=$(ls BINDetect/*${tf#*_}*/beds/*_all.bed | head -1)   # TFBS of the motif within consensus peaks
  TOBIAS PlotAggregate --TFBS $bed --signals ATACorrect_MES/MES_merged_corrected.bw ATACorrect_ADR/ADR_merged_corrected.bw \
    --signal-labels MES ADR --flank 60 --share-y both --plot-boundaries \
    --title "${tf/_/ } (TOBIAS, newly run)" \
    --output $PAPER/fig04d_TOBIAS_footprint_${tf}_MES_vs_ADR.pdf \
    --output-txt $PAPER/fig04d_TOBIAS_footprint_${tf}_MES_vs_ADR_source.txt
done
du -sh $OUT/*_merged.bam $OUT/ATACorrect_* $OUT/*_footprints.bw
