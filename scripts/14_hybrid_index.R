# ==========================================================
# Step 14: Gene-level Hybrid Index (RWh along PP–RW axis)
#
# Expression input:
#   panm.gene.TMM.EXPR.matrix (log2 TMM normalized)
#
# Hybrid index definition:
#   HI_g = (μ_RWh,g − μ_PP,g) / (μ_RW,g − μ_PP,g)
#
# Filtering:
#   - Remove genes with mean expression ≤ 1
#   - Remove genes where μ_RW == μ_PP
#
# Categories:
#   HI < 0              -> Transgressive_below_PP
#   0–0.25              -> PP_like
#   0.25–0.75           -> Intermediate
#   0.75–1              -> RW_like
#   HI > 1              -> Transgressive_above_RW
#
# Outputs:
#   hybrid_index_gene_level.csv
#   hybrid_index_category_summary.csv
#   hybrid_index_histograms.pdf
#   hybrid_index_gene_counts.txt
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

# ------------------------------
# User settings
# ------------------------------
expr_file <- "data_processed/panm.gene.TMM.EXPR.matrix"
meta_file <- "metadata/sample_metadata.csv"
outdir <- "data_processed"

dir.create(outdir, showWarnings = FALSE)

min_mean_expr <- 1

# ------------------------------
# Hybrid index categorization
# ------------------------------
categorize_HI <- function(HI){
  case_when(
    HI < 0 ~ "Transgressive_below_PP",
    HI > 1 ~ "Transgressive_above_RW",
    HI >= 0 & HI <= 0.25 ~ "PP_like",
    HI > 0.25 & HI < 0.75 ~ "Intermediate",
    HI >= 0.75 & HI <= 1 ~ "RW_like",
    TRUE ~ NA_character_
  )
}

# ------------------------------
# 1. Load expression matrix
# ------------------------------
expr <- read.csv(expr_file, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)

cat("Loaded expression matrix\n")
cat("Genes:", nrow(expr), "\n")
cat("Samples:", ncol(expr), "\n")

# ------------------------------
# 2. Align metadata
# ------------------------------
meta <- meta[match(colnames(expr), meta$SampleID), ]

stopifnot(all(meta$SampleID == colnames(expr)))

meta$Morph <- factor(meta$Morph,
                     levels = c("PP","RW","RWh","YW","YY"))

cat("Morph counts:\n")
print(table(meta$Morph))

# ------------------------------
# 3. Filter low-expression genes
# ------------------------------
gene_means <- rowMeans(expr)

expr_f <- expr[gene_means > min_mean_expr, ]

cat("Genes after mean filter:", nrow(expr_f), "\n")

# ------------------------------
# Helper: calculate morph mean
# ------------------------------
get_mu <- function(mat, morph){
  idx <- which(meta$Morph == morph)
  rowMeans(mat[, idx, drop = FALSE])
}

# ------------------------------
# 4. Calculate morph means
# ------------------------------
mu_PP  <- get_mu(expr_f, "PP")
mu_RW  <- get_mu(expr_f, "RW")
mu_RWh <- get_mu(expr_f, "RWh")

# ------------------------------
# 5. Hybrid index calculation
# ------------------------------
denom <- mu_RW - mu_PP

valid <- denom != 0 & !is.na(denom)

HI <- rep(NA_real_, length(denom))
HI[valid] <- (mu_RWh[valid] - mu_PP[valid]) / denom[valid]

genes_valid <- sum(valid)

cat("Genes usable for HI:", genes_valid, "\n")

# ------------------------------
# 6. Categorize hybrid index
# ------------------------------
HI_cat <- categorize_HI(HI)

# ------------------------------
# 7. Save gene-level results
# ------------------------------
out_df <- tibble(
  GeneID = rownames(expr_f),
  mean_expression = gene_means[rownames(expr_f)],
  mu_PP = mu_PP,
  mu_RW = mu_RW,
  mu_RWh = mu_RWh,
  HybridIndex = HI,
  HI_category = HI_cat
)

write.csv(out_df,
          file.path(outdir, "hybrid_index_gene_level.csv"),
          row.names = FALSE)

# ------------------------------
# 8. Category summary
# ------------------------------
summary_df <- out_df %>%
  filter(!is.na(HI_category)) %>%
  count(HI_category) %>%
  mutate(percent = 100*n/sum(n)) %>%
  arrange(desc(n))

write.csv(summary_df,
          file.path(outdir, "hybrid_index_category_summary.csv"),
          row.names = FALSE)

# ------------------------------
# 9. Histogram plot
# ------------------------------
pdf(file.path(outdir, "hybrid_index_histograms.pdf"),
    width = 7, height = 5)

hist(HI,
     breaks = 100,
     col = "grey70",
     main = "Gene-level Hybrid Index",
     xlab = "Hybrid Index (RWh along PP–RW axis)")

abline(v = c(0,1), lty = 2)
abline(v = c(0.25,0.75), lty = 3)

dev.off()

# ------------------------------
# 10. Transparency output
# ------------------------------
writeLines(c(
  paste("Total_genes =", nrow(expr)),
  paste("After_mean_filter =", nrow(expr_f)),
  paste("Used_for_HI =", genes_valid)
),
file.path(outdir, "hybrid_index_gene_counts.txt"))

cat("\nHybrid index analysis completed.\n")