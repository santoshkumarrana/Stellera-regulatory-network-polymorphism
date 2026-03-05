# ==========================================================
# Step 12: Differential expression analysis (DESeq2)
#
# Manuscript-consistent implementation (Stellera chamaejasme)
#
# Inputs:
#   - data_processed/panm.gene.counts.matrix   (raw integer counts; genes x samples)
#   - metadata/sample_metadata.csv            (SampleID, Morph, PopulationID)
#
# Design (blocking by population; testing morph):
#   ~ PopulationID + Morph
#
# Filtering:
#   - keep genes with total counts >= 10 across all samples
#
# Contrasts:
#   - all pairwise morph comparisons
#   - optional: export significant DEG lists per contrast
#
# Outputs:
#   - data_processed/DESeq2_results_all_contrasts.csv
#   - data_processed/DESeq2_results/DESeq2_<B>_vs_<A>.csv
#   - data_processed/DESeq2_normalized_counts.csv
#   - data_processed/DESeq2_QC/ (PCA, sample distance heatmap, dispersion, MA plots)
#   - data_processed/DESeq2_DEG_summary.csv
#   - data_processed/DESeq2_sessionInfo.txt
# ==========================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(pheatmap)
})

set.seed(123)

# ------------------------------
# User settings
# ------------------------------
counts_file <- "data_processed/panm.gene.counts.matrix"   # manuscript workflow
meta_file   <- "metadata/sample_metadata.csv"

outdir_main <- "data_processed"
outdir_res  <- file.path(outdir_main, "DESeq2_results")
outdir_qc   <- file.path(outdir_main, "DESeq2_QC")

dir.create(outdir_main, showWarnings = FALSE, recursive = TRUE)
dir.create(outdir_res,  showWarnings = FALSE, recursive = TRUE)
dir.create(outdir_qc,   showWarnings = FALSE, recursive = TRUE)

morph_levels <- c("pp","rw","rwh","yw","yy")   # manuscript morph codes (edit if your metadata uses PP/RW/etc.)
alpha_fdr <- 0.05
lfc_thresh_for_counts <- 1  # for summary up/down counts (matches your volcano convention)
min_total_counts <- 10

# ------------------------------
# 1) Read counts + metadata
# ------------------------------
counts <- read.delim(counts_file, row.names = 1, check.names = FALSE)
meta   <- read.csv(meta_file, stringsAsFactors = FALSE)

req <- c("SampleID", "Morph", "PopulationID")
miss <- setdiff(req, colnames(meta))
if (length(miss) > 0) stop("Metadata missing required columns: ", paste(miss, collapse = ", "))

meta <- meta %>% distinct(SampleID, .keep_all = TRUE)

# Ensure sample match and order
if (!all(colnames(counts) %in% meta$SampleID)) {
  missing <- setdiff(colnames(counts), meta$SampleID)
  stop("Samples present in counts but missing in metadata:\n", paste(missing, collapse = "\n"))
}
meta <- meta[match(colnames(counts), meta$SampleID), ]
stopifnot(all(colnames(counts) == meta$SampleID))

# ------------------------------
# 2) Factor setup (manuscript-consistent)
# ------------------------------
meta$Morph <- tolower(meta$Morph)
meta$Morph <- factor(meta$Morph, levels = morph_levels)
if (any(is.na(meta$Morph))) {
  bad <- unique(meta$Morph[is.na(meta$Morph)])
  stop("Some Morph entries are not in morph_levels. Check metadata. Unmatched values detected.")
}

meta$PopulationID <- factor(meta$PopulationID)

cat("Samples per morph:\n")
print(table(meta$Morph))

# ------------------------------
# 3) Construct DESeq2 dataset
# ------------------------------
# Ensure integer counts (DESeq2 requirement)
if (!isTRUE(all(counts == round(counts)))) {
  message("Non-integer values detected in counts; rounding to nearest integer (manuscript workflow safeguard).")
  counts <- round(counts)
}
storage.mode(counts) <- "integer"

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = meta,
  design    = ~ PopulationID + Morph
)

# Prefilter low-count genes (as in your manuscript workflow)
keep <- rowSums(counts(dds)) >= min_total_counts
dds <- dds[keep, ]
cat("Genes retained after total-count filter (>= ", min_total_counts, "): ", nrow(dds), "\n", sep="")

# Run DESeq2
dds <- DESeq(dds)

# ------------------------------
# 4) QC outputs (manuscript-style)
# ------------------------------
# 4A) Dispersion plot
pdf(file.path(outdir_qc, "DESeq2_dispersion.pdf"), width = 8, height = 6)
plotDispEsts(dds)
dev.off()

# 4B) Variance-stabilized PCA (as in your manuscript scripts)
vsd <- vst(dds, blind = FALSE)

pca_df <- plotPCA(vsd, intgroup = "Morph", returnData = TRUE)
write.csv(pca_df, file.path(outdir_qc, "PCA_coordinates.csv"), row.names = FALSE, quote = FALSE)

pdf(file.path(outdir_qc, "PCA_plot.pdf"), width = 7, height = 6)
print(plotPCA(vsd, intgroup = "Morph"))
dev.off()

# 4C) Sample-to-sample distance heatmap
sampleDists <- dist(t(assay(vsd)))
sampleDistMat <- as.matrix(sampleDists)
rownames(sampleDistMat) <- colnames(vsd)
colnames(sampleDistMat) <- colnames(vsd)

pdf(file.path(outdir_qc, "SampleDistance_heatmap.pdf"), width = 9, height = 8)
pheatmap(sampleDistMat, main = "Sample-to-sample distances (VST)")
dev.off()

# ------------------------------
# 5) Normalized counts output
# ------------------------------
norm_counts <- counts(dds, normalized = TRUE)
write.csv(norm_counts,
          file = file.path(outdir_main, "DESeq2_normalized_counts.csv"),
          quote = FALSE)

# ------------------------------
# 6) Pairwise contrasts (all morph pairs)
# Manuscript-consistent: raw DESeq2 results (no shrink required unless stated)
# If you want shrinkage later for volcano aesthetics, do it downstream.
# ------------------------------
pairs <- combn(levels(meta$Morph), 2, simplify = FALSE)

all_res <- list()

for (pair in pairs) {
  A <- pair[1]
  B <- pair[2]
  contrast_label <- paste0(B, "_vs_", A)

  cat("Contrast: ", contrast_label, "\n", sep="")

  res <- results(dds, contrast = c("Morph", B, A), alpha = alpha_fdr)

  res_df <- as.data.frame(res) %>%
    rownames_to_column("GeneID") %>%
    mutate(
      contrast = contrast_label,
      Morph_B = B,
      Morph_A = A
    ) %>%
    select(contrast, Morph_B, Morph_A,
           GeneID, baseMean,
           log2FoldChange, lfcSE,
           stat, pvalue, padj)

  # Save each contrast
  write.csv(res_df,
            file.path(outdir_res, paste0("DESeq2_", contrast_label, ".csv")),
            row.names = FALSE, quote = FALSE)

  # MA plot per contrast (reviewer-friendly)
  pdf(file.path(outdir_qc, paste0("MA_", contrast_label, ".pdf")), width = 7, height = 6)
  plotMA(res, main = paste("MA plot:", contrast_label), ylim = c(-8, 8))
  dev.off()

  all_res[[contrast_label]] <- res_df
}

# Combined results
all_res_df <- bind_rows(all_res)
write.csv(all_res_df,
          file.path(outdir_main, "DESeq2_results_all_contrasts.csv"),
          row.names = FALSE, quote = FALSE)

# ------------------------------
# 7) DEG summary (counts per contrast)
# Uses padj<0.05 and optionally |LFC|>=1 for up/down tallies
# ------------------------------
deg_summary <- all_res_df %>%
  mutate(
    sig = !is.na(padj) & padj < alpha_fdr,
    up  = sig & log2FoldChange >=  lfc_thresh_for_counts,
    down= sig & log2FoldChange <= -lfc_thresh_for_counts
  ) %>%
  group_by(contrast) %>%
  summarise(
    n_tested = sum(!is.na(pvalue)),
    n_sig_FDR = sum(sig),
    n_up_LFC1 = sum(up),
    n_down_LFC1 = sum(down),
    .groups = "drop"
  ) %>%
  arrange(desc(n_sig_FDR))

write.csv(deg_summary,
          file.path(outdir_main, "DESeq2_DEG_summary.csv"),
          row.names = FALSE, quote = FALSE)

# ------------------------------
# 8) Session info for reproducibility
# ------------------------------
writeLines(capture.output(sessionInfo()),
           file.path(outdir_main, "DESeq2_sessionInfo.txt"))

cat("\n✅ Step 07 completed: DESeq2 differential expression (Population-blocked; Morph tested)\n")