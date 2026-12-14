#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Diagnostic: why do the CLBMa (CM) ATAC-seq samples split so strongly by batch?
#
# The CM samples come in 3 groups, each containing a control / 24h / 48h point:
#   * legacy : *_ATAC_S165xxx_REP1   (old single-replicate experiment)
#   * rep1   : *_rep1_REP1           (new experiment, replicate 1)
#   * rep2   : *_rep2_REP1           (new experiment, replicate 2)
#
# This script quantifies the batch effect and probes the usual technical causes
# (depth, signal-to-noise / FRiP proxy, peak-set usage, global signal shape) so
# we can tell an unfixable "different biology / bad library" from a correctable
# technical shift.
#
# Outputs -> results/ATAC-seq/ATAC-seq_drug_treatment/CLBM_batch_diagnostics/
# ---------------------------------------------------------------------------

nb_root <- function() {
  cand <- here::here()
  if (file.exists(file.path(cand, "neuroblastoma.Rproj"))) return(cand)
  sub <- file.path(cand, "neuroblastoma")
  if (file.exists(file.path(sub, "neuroblastoma.Rproj"))) return(sub)
  stop("Cannot locate neuroblastoma/ project root from ", cand)
}
nb_path <- function(...) file.path(nb_root(), ...)

suppressMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(ggplot2)
  library(matrixStats)
})

out_dir <- nb_path("results", "ATAC-seq", "ATAC-seq_drug_treatment", "CLBM_batch_diagnostics")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

se <- readRDS(nb_path("data", "ATACseq", "consensus_peaks.mLb.clN.rds"))

# ---- 1. Subset to CM / CLBMa samples and annotate batch + time -------------
cm_mask <- grepl("^CM", colData(se)$sample)
cm <- se[, cm_mask]
smp <- colData(cm)$sample

batch <- ifelse(grepl("_ATAC_S\\d+", smp), "legacy",
                  ifelse(grepl("rep1_REP1$", smp), "new_rep1",
                  ifelse(grepl("rep2_REP1$", smp), "new_rep2", "other")))
time  <- ifelse(grepl("24h", smp), "24h",
         ifelse(grepl("48h", smp), "48h", "control"))

colData(cm)$batch <- factor(batch, levels = c("legacy", "new_rep1", "new_rep2"))
colData(cm)$time  <- factor(time,  levels = c("control", "24h", "48h"))
colData(cm)$label <- paste(colData(cm)$batch, colData(cm)$time, sep = ":")

cat("=== CM sample sheet ===\n")
print(data.frame(sample = smp, batch = batch, time = time,
                 libsize = colSums(assay(cm))), row.names = FALSE)

# ---- 2. Depth & signal-to-noise proxies ------------------------------------
# ATAC batch effects are most often driven by (a) sequencing depth and
# (b) signal-to-noise: a noisy library spreads reads over the whole genome so a
# smaller *fraction* lands in the strong consensus peaks. We don't have BAMs
# here, but the count matrix lets us build good proxies.
cnts <- assay(cm)
libsize <- colSums(cnts)

# Signal concentration (Gini): high = reads concentrated in few strong peaks
# (good, sharp library); low = reads spread evenly (noisy / high background).
gini <- function(x) {
  x <- sort(as.numeric(x)); n <- length(x)   # numeric to avoid integer overflow
  sum((2 * seq_len(n) - n - 1) * x) / (n * sum(x))
}
gini_vals <- apply(cnts, 2, gini)

# Fraction of each library captured by the top 1% strongest consensus peaks.
top1pct <- ceiling(nrow(cnts) * 0.01)
frac_top1 <- apply(cnts, 2, function(x) sum(sort(x, decreasing = TRUE)[1:top1pct]) / sum(x))

# Fraction of consensus peaks with zero counts in a sample (drop-out).
frac_zero <- colMeans(cnts == 0)

qc <- data.frame(
  sample    = smp,
  batch     = batch,
  time      = time,
  libsize   = libsize,
  gini      = round(gini_vals, 4),
  frac_top1 = round(frac_top1, 4),
  frac_zero = round(frac_zero, 4)
)
qc <- qc[order(qc$batch, qc$time), ]
cat("\n=== Depth / signal-to-noise proxies ===\n")
print(qc, row.names = FALSE)
write.csv(qc, file.path(out_dir, "CLBM_per_sample_qc.csv"), row.names = FALSE)

cat("\n--- Mean QC per batch ---\n")
print(aggregate(cbind(libsize, gini, frac_top1, frac_zero) ~ batch, data = qc,
                FUN = function(v) round(mean(v), 4), na.action = na.pass))

# ---- 3. VST + PCA, and variance explained by batch vs time -----------------
dds <- DESeqDataSet(cm, design = ~ batch + time)
dds <- dds[rowSums(counts(dds)) > 5, ]
vsd <- vst(dds, blind = TRUE)

pca_var <- function(v, intgroup) {
  rv <- rowVars(assay(v))
  sel <- order(rv, decreasing = TRUE)[1:min(1000, length(rv))]
  pca <- prcomp(t(assay(v)[sel, ]))
  pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                   as.data.frame(colData(v))[, intgroup, drop = FALSE])
  list(df = df, pct = pct)
}
p <- pca_var(vsd, c("batch", "time", "label"))

gg <- ggplot(p$df, aes(PC1, PC2, color = batch, shape = time)) +
  geom_point(size = 4) +
  labs(title = "CLBMa ATAC-seq PCA (VST, blind) — coloured by batch",
       x = sprintf("PC1: %s%%", p$pct[1]), y = sprintf("PC2: %s%%", p$pct[2])) +
  theme_bw(base_size = 13)
ggsave(file.path(out_dir, "CLBM_PCA_by_batch.pdf"), gg, width = 8, height = 6)
ggsave(file.path(out_dir, "CLBM_PCA_by_batch.png"), gg, width = 8, height = 6, dpi = 150)

# How much of the top-PC variance tracks batch vs time? Fit each PC ~ batch and
# ~ time and report R^2. This is the crux: if batch R^2 >> time R^2 on PC1/PC2,
# the treatment signal is buried under the batch structure.
rv <- rowVars(assay(vsd))
sel <- order(rv, decreasing = TRUE)[1:min(2000, length(rv))]
pca_full <- prcomp(t(assay(vsd)[sel, ]))
pcs <- pca_full$x[, 1:min(5, ncol(pca_full$x))]
var_expl <- do.call(rbind, lapply(colnames(pcs), function(pc) {
  y <- pcs[, pc]
  r2b <- summary(lm(y ~ colData(vsd)$batch))$r.squared
  r2t <- summary(lm(y ~ colData(vsd)$time))$r.squared
  data.frame(PC = pc,
             pct_variance = round(100 * pca_full$sdev[which(colnames(pcs) == pc)]^2 /
                                    sum(pca_full$sdev^2), 1),
             R2_batch = round(r2b, 3), R2_time = round(r2t, 3))
}))
cat("\n=== Variance in each PC explained by batch vs time (R^2) ===\n")
print(var_expl, row.names = FALSE)
write.csv(var_expl, file.path(out_dir, "CLBM_PC_variance_batch_vs_time.csv"), row.names = FALSE)

# ---- 4. Sample-sample correlation heatmap ----------------------------------
cor_mat <- cor(assay(vsd), method = "spearman")
ann <- as.data.frame(colData(vsd)[, c("batch", "time")])
pheatmap::pheatmap(
  cor_mat,
  annotation_col = ann, annotation_row = ann,
  main = "CLBMa ATAC-seq: Spearman correlation of VST signal",
  filename = file.path(out_dir, "CLBM_sample_correlation.pdf"),
  width = 8, height = 7
)

# Mean within-batch vs across-batch correlation: a compact number for the report.
ut <- upper.tri(cor_mat)
same_batch <- outer(batch, batch, `==`)[ut]
cat(sprintf("\nMean correlation within batch : %.3f\nMean correlation across batches: %.3f\n",
            mean(cor_mat[ut][same_batch]), mean(cor_mat[ut][!same_batch])))

# ---- 5. Does removeBatchEffect rescue the treatment structure? -------------
# If limma can recover a clean control/24h/48h ordering after removing 'batch',
# the effect is (statistically) correctable and the model in the Rmd is doing
# the right thing. If it can't, the batches carry genuinely different signal.
vsd_bc <- vsd
assay(vsd_bc) <- limma::removeBatchEffect(
  assay(vsd), batch = colData(vsd)$batch,
  design = model.matrix(~ time, data = as.data.frame(colData(vsd)))
)
p2 <- pca_var(vsd_bc, c("batch", "time"))
gg2 <- ggplot(p2$df, aes(PC1, PC2, color = time, shape = batch)) +
  geom_point(size = 4) +
  labs(title = "CLBMa PCA after limma::removeBatchEffect — coloured by time",
       x = sprintf("PC1: %s%%", p2$pct[1]), y = sprintf("PC2: %s%%", p2$pct[2])) +
  theme_bw(base_size = 13)
ggsave(file.path(out_dir, "CLBM_PCA_batchcorrected_by_time.pdf"), gg2, width = 8, height = 6)
ggsave(file.path(out_dir, "CLBM_PCA_batchcorrected_by_time.png"), gg2, width = 8, height = 6, dpi = 150)

cat("\nDone. Outputs written to:\n", out_dir, "\n")
