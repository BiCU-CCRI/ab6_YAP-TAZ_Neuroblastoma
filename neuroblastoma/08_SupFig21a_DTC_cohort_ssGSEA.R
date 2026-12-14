# Suppl Fig 21a: ssGSEA of ADR/MES signatures (van Groningen 2017 + this study) in the bulk RNA-seq cohort of
# neuroblastoma bone-marrow DTC / MNC / BMn samples. Re-done with the frozen Nov 2026 MES/ADR signature.
# Adapted from 08_Supplementary_visualisations.Rmd (neuroblastoma_backup202607, "clinical-gsva" chunks).
# Cohort data are read (read-only) from the backup folder; nothing is copied.
# Run: agent_tools/run_in_container.sh Rscript 08_SupFig21a_DTC_cohort_ssGSEA.R

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(dplyr)
  library(GSVA)
  library(pheatmap)
})

nb_root <- function() {
  cand <- here::here()
  if (file.exists(file.path(cand, "neuroblastoma.Rproj"))) return(cand)
  sub <- file.path(cand, "neuroblastoma")
  if (file.exists(file.path(sub, "neuroblastoma.Rproj"))) return(sub)
  stop("Cannot locate neuroblastoma/ project root from ", cand)
}
nb_path <- function(...) file.path(nb_root(), ...)

cohort_dir <- nb_path("data", "other")
paper_dir <- nb_path("results", "RNA-seq", "for_paper")
dir.create(paper_dir, showWarnings = FALSE, recursive = TRUE)

cohort_rdata <- file.path(cohort_dir, "decon_eda_louis.RData")
if (!file.exists(cohort_rdata)) {
  stop("Missing clinical DTC cohort dataset: ", cohort_rdata,
       "\nThis ~104 MB dataset is excluded from git (see README.md for provenance/setup).")
}
load(cohort_rdata)  # vst_counts_removedBatchEffect (Ensembl IDs x samples)
vst <- as.matrix(as.data.frame(vst_counts_removedBatchEffect) %>%
                   dplyr::select(starts_with("DTC") | starts_with("MNC") | starts_with("BMn")))
sample_group <- stringr::str_extract(colnames(vst), "^(DTC|MNC|BMn)")
print(table(sample_group))
stopifnot(table(sample_group)[c("DTC", "MNC", "BMn")] == c(48, 40, 22))

# Signatures this study: significant DEGs of the frozen MES vs ADR table with an Entrez ID (scored by Ensembl ID)
sig_terms <- function(xlsx) {
  x <- openxlsx2::read_xlsx(xlsx, sheet = 2)
  # PI: only genes with an Entrez ID (= resources/mes_adrn_GS_frm_RNA_seq.tsv gene universe)
  ez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = x$ensembl_id, keytype = "ENSEMBL", column = "ENTREZID", multiVals = "first")
  x <- x[!is.na(ez), ]
  list(ADR = x$ensembl_id[x$log2FoldChange < 0], MES = x$ensembl_id[x$log2FoldChange > 0])
}
ours_new <- sig_terms(nb_path("results", "RNA-seq", "RNA-seq_MES_vs_ADR", "tables", "MES_vs_ADR_comprehensive_results.xlsx"))
old_xlsx <- nb_path("results_before_Nov2026", "RNA-seq", "RNA-seq_MES_vs_ADR", "tables", "MES_vs_ADR_comprehensive_results.xlsx")
has_old <- file.exists(old_xlsx)
if (has_old) {
  ours_old <- sig_terms(old_xlsx)
}
print(lengths(ours_new))

groen_raw <- readr::read_tsv(nb_path("resources", "mes_adr_ncc_noradr_Groeningen_genesets.tsv"), show_col_types = FALSE)
to_ensembl <- function(sym) {
  AnnotationDbi::select(org.Hs.eg.db, keys = sym[!is.na(sym)], columns = "ENSEMBL", keytype = "SYMBOL") %>%
    dplyr::filter(!is.na(ENSEMBL)) %>% dplyr::pull(ENSEMBL) %>% unique()
}
sigs <- list(ADR_groen = to_ensembl(groen_raw$Adrenergic), ADR_this_study = ours_new$ADR,
             MES_groen = to_ensembl(groen_raw$Mesenchymal), MES_this_study = ours_new$MES)

run_ssgsea <- function(s) gsva(ssgseaParam(vst, s, minSize = 1, maxSize = Inf, normalize = TRUE), verbose = FALSE)
scores <- run_ssgsea(sigs)
if (has_old) {
  sigs_old <- list(ADR_this_study_submitted = ours_old$ADR, MES_this_study_submitted = ours_old$MES)
  print(rbind(size = lengths(c(sigs, sigs_old)),
              in_cohort = sapply(c(sigs, sigs_old), function(s) sum(s %in% rownames(vst)))))
  scores_old <- run_ssgsea(sigs_old)
  all_scores <- rbind(scores, scores_old)
  write.csv(t(all_scores), file.path(paper_dir, "SupFig21a_ssGSEA_ADR_MES_DTC_cohort_scores.csv"))
  # New vs submitted signature: per-sample agreement and group means
  cat("Pearson r new vs submitted 'this study' signature scores:\n")
  print(c(ADR = cor(scores["ADR_this_study", ], scores_old["ADR_this_study_submitted", ]),
          MES = cor(scores["MES_this_study", ], scores_old["MES_this_study_submitted", ])))
} else {
  print(rbind(size = lengths(sigs),
              in_cohort = sapply(sigs, function(s) sum(s %in% rownames(vst)))))
  all_scores <- scores
  write.csv(t(all_scores), file.path(paper_dir, "SupFig21a_ssGSEA_ADR_MES_DTC_cohort_scores.csv"))
  message("Optional pre-Nov-2026 reference (", old_xlsx, ") not present; wrote 4 core signature columns.")
}
cat("Pearson r this study vs van Groningen (new signature):\n")
print(c(ADR = cor(scores["ADR_this_study", ], scores["ADR_groen", ]),
        MES = cor(scores["MES_this_study", ], scores["MES_groen", ])))
print(round(sapply(split(seq_along(sample_group), sample_group),
                   function(i) rowMeans(all_scores[, i])), 3))

# Column annotation as in the submitted panel
dtc_enrich <- read.csv2(file.path(cohort_dir, "DTC_enrichment_efficiency.csv"))
pct <- dtc_enrich$percent_DTC_AE[match(colnames(vst), dtc_enrich$OMICS_ID)]
relapse <- stringr::str_extract(colnames(vst), "(REL)|(DX)")
relapse[sample_group != "DTC" | is.na(relapse)] <- "NA"
annot <- data.frame(
  `DTC enrichment (%)` = ifelse(is.na(pct), "NA", as.character(cut(pct, c(0, 20, 40, 60, 80, 100), include.lowest = TRUE))),
  sample = sample_group, `relapse status` = relapse,
  row.names = colnames(vst), check.names = FALSE)
enrich_levels <- c("[0,20]", "(20,40]", "(40,60]", "(60,80]", "(80,100]")
ann_colors <- list(
  sample = c(BMn = "#F27FE6", DTC = "#F4877B", MNC = "#8DB8F2"),
  `DTC enrichment (%)` = c(setNames(colorRampPalette(c("#E5F5E0", "#1B7837"))(5), enrich_levels), `NA` = "grey70"),
  `relapse status` = c(`NA` = "grey70", DX = "#F57F17", REL = "#03A9F4"))

row_labels <- c(ADR_groen = "ADR (van Groningen 2017)", ADR_this_study = "ADR (this study)",
                MES_groen = "MES (van Groningen 2017)", MES_this_study = "MES (this study)")
hm <- pheatmap(scores, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
               color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
               annotation_col = annot, annotation_colors = ann_colors,
               labels_row = row_labels[rownames(scores)], show_colnames = FALSE,
               cellheight = 25, silent = TRUE)
ggplot2::ggsave(file.path(paper_dir, "SupFig21a_ssGSEA_ADR_MES_DTC_cohort_heatmap.pdf"),
                plot = hm$gtable, width = 30, height = 15, units = "cm")
message("Done")
