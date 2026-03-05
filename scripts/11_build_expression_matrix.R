# ==========================================================
# Step 11: Build gene-level expression matrices
#
# Inputs
#  - Salmon quantification directories (quant.sf)
#  - Trinity gene-transcript mapping file
#
# Outputs (manuscript workflow compatible)
#  - panm.gene.counts.matrix        → DESeq2 input
#  - panm.gene.TPM.matrix           → expression reporting
#  - panm.gene.TMM.EXPR.matrix      → WGCNA input (log2 CPM TMM)
#  - normalization_factors.csv
#  - genes_retained_filtering.txt
#  - sessionInfo.txt
#
# Software
#  R 4.3
#  tximport
#  edgeR
#  tidyverse
# ==========================================================

suppressPackageStartupMessages({
  library(tximport)
  library(edgeR)
  library(tidyverse)
})

set.seed(123)

# ------------------------------
# User settings
# ------------------------------

salmon_dir   <- "results/salmon_quant"
mapping_file <- "reference/Trinity_gene_trans_map.txt"

outdir <- "data_processed"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cat("Step 06: Building gene-level expression matrices\n")

# ------------------------------
# 1. Identify Salmon samples
# ------------------------------

samples <- list.dirs(salmon_dir, recursive = FALSE, full.names = TRUE)
samples <- samples[file.exists(file.path(samples, "quant.sf"))]

sample_names <- basename(samples)

files <- file.path(samples, "quant.sf")
names(files) <- sample_names

cat("Number of samples detected:", length(files), "\n")

if (length(files) == 0) {
  stop("No quant.sf files detected in Salmon directory.")
}

# ------------------------------
# 2. Trinity gene-transcript map
# ------------------------------
# Format:
# gene_id <tab> transcript_id

tx2gene <- read.delim(mapping_file, header = FALSE)
colnames(tx2gene) <- c("gene", "transcript")

tx2gene <- tx2gene %>%
  distinct(transcript, .keep_all = TRUE)

cat("Number of transcript mappings:", nrow(tx2gene), "\n")

# ------------------------------
# 3. Import Salmon quantification
# ------------------------------

txi <- tximport(
  files,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)

gene_counts <- txi$counts
gene_tpm    <- txi$abundance

cat("Number of genes imported:", nrow(gene_counts), "\n")

# ------------------------------
# 4. Save raw gene counts
# (DESeq2 input)
# ------------------------------

counts_file <- file.path(outdir, "panm.gene.counts.matrix")

write.table(
  gene_counts,
  file = counts_file,
  sep = "\t",
  quote = FALSE
)

cat("Raw counts saved:", counts_file, "\n")

# ------------------------------
# 5. Save TPM matrix
# ------------------------------

tpm_file <- file.path(outdir, "panm.gene.TPM.matrix")

write.table(
  gene_tpm,
  file = tpm_file,
  sep = "\t",
  quote = FALSE
)

# ------------------------------
# 6. TMM normalization (edgeR)
# Used for WGCNA network analysis
# ------------------------------

dge <- DGEList(counts = gene_counts)

cat("Genes before filtering:", nrow(dge), "\n")

# Standard RNA-seq filtering
keep <- filterByExpr(dge)

dge <- dge[keep, , keep.lib.sizes = FALSE]

cat("Genes retained after filtering:", nrow(dge), "\n")

# Save retained genes for transparency

write.table(
  rownames(dge),
  file = file.path(outdir, "genes_retained_filtering.txt"),
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

# TMM normalization
dge <- calcNormFactors(dge, method = "TMM")

# Log2 CPM matrix (WGCNA input)

tmm_matrix <- cpm(dge, log = TRUE, prior.count = 1)

tmm_file <- file.path(outdir, "panm.gene.TMM.EXPR.matrix")

write.table(
  tmm_matrix,
  file = tmm_file,
  sep = "\t",
  quote = FALSE
)

cat("TMM normalized matrix saved:", tmm_file, "\n")

# ------------------------------
# 7. Save normalization info
# ------------------------------

norm_info <- data.frame(
  Sample = colnames(dge),
  LibrarySize = dge$samples$lib.size,
  NormFactor = dge$samples$norm.factors
)

write.csv(
  norm_info,
  file = file.path(outdir, "normalization_factors.csv"),
  row.names = FALSE
)

# ------------------------------
# 8. Save session information
# ------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(outdir, "sessionInfo.txt")
)

cat("\nExpression matrices successfully generated.\n")