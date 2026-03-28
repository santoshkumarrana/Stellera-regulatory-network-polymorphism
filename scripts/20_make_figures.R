# ==========================================================
# Step 14: Figure generation (core)
#Purpose: Build key figure-source tables and core plots (PCA, dbRDA ordination, variance inflation, inheritance counts).
# Inputs:
#   - data_processed/gene_TMM_log2_matrix.csv
#   - metadata/sample_metadata.csv
#   - data_processed/dbRDA_results_terms.csv etc.
#   - data_processed/hybrid_variance_inflation_modules.csv
#   - data_processed/module_inheritance_classification.csv
# Outputs (figures_source/, figures/)
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(vegan)
})

expr_file <- "data_processed/gene_TMM_log2_matrix.csv"
meta_file <- "metadata/sample_metadata.csv"
infl_file <- "data_processed/hybrid_variance_inflation_modules.csv"
inh_file  <- "data_processed/module_inheritance_classification.csv"

figdir <- "figures"
srcdir <- "figures_source"
dir.create(figdir, showWarnings = FALSE)
dir.create(srcdir, showWarnings = FALSE)

expr <- read.csv(expr_file, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)

# Align
meta <- meta %>% distinct(SampleID, .keep_all = TRUE)
meta <- meta[match(colnames(expr), meta$SampleID), ]

# ------------------------------
# Fig 3A-like PCA on expression
# ------------------------------
X <- t(as.matrix(expr))
pca <- prcomp(X, center = TRUE, scale. = FALSE)

pca_df <- data.frame(
  SampleID = rownames(pca$x),
  PC1 = pca$x[,1],
  PC2 = pca$x[,2]
) %>% left_join(meta %>% select(SampleID, Morph, PopulationID), by="SampleID")

write.csv(pca_df, file.path(srcdir, "Fig3_PCA_coordinates.csv"),
          row.names = FALSE, quote = FALSE)

gg_pca <- ggplot(pca_df, aes(PC1, PC2, shape = Morph, color = Morph)) +
  geom_point(size = 2.5, alpha = 0.9) +
  theme_classic() +
  labs(x = "PC1", y = "PC2")

ggsave(file.path(figdir, "Fig_PCA_expression.pdf"), gg_pca, width = 6.5, height = 5)

# ------------------------------
# Fig 4E: hybrid variance inflation per module
# ------------------------------
infl <- read.csv(infl_file, stringsAsFactors = FALSE)

write.csv(infl, file.path(srcdir, "Fig4E_hybrid_variance_inflation.csv"),
          row.names = FALSE, quote = FALSE)

gg_infl <- ggplot(infl, aes(x = reorder(Module, HybridVarianceInflation),
                            y = HybridVarianceInflation)) +
  geom_col() +
  coord_flip() +
  theme_classic() +
  labs(x = "Module", y = "Hybrid variance inflation (Var_RWh / mean Var_parents)")

ggsave(file.path(figdir, "Fig_hybrid_variance_inflation.pdf"),
       gg_infl, width = 7.5, height = 8)

# ------------------------------
# Fig 4F: inheritance categories (counts)
# ------------------------------
inh <- read.csv(inh_file, stringsAsFactors = FALSE)

inh_sum <- inh %>%
  count(Inheritance) %>%
  mutate(percent = 100*n/sum(n))

write.csv(inh_sum, file.path(srcdir, "Fig4F_inheritance_counts.csv"),
          row.names = FALSE, quote = FALSE)

gg_inh <- ggplot(inh_sum, aes(x = reorder(Inheritance, n), y = n)) +
  geom_col() +
  coord_flip() +
  theme_classic() +
  labs(x = "Inheritance class", y = "Number of modules")

ggsave(file.path(figdir, "Fig_module_inheritance_counts.pdf"),
       gg_inh, width = 7, height = 4.8)

cat("Step 14 completed.\n")