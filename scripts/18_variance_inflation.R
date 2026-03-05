# ==========================================================
# Step 18: Transcriptional canalization & hybrid variance inflation
#
# Purpose:
#   Evaluate regulatory stability by comparing within-population
#   variability of module eigengenes across morphs.
#
# Analyses:
#   1. Within-population SD of module eigengenes
#   2. Morph differences in canalization (Kruskal–Wallis)
#   3. Hybrid vs non-hybrid comparison (Wilcoxon)
#   4. Hybrid variance inflation index
#
# Inputs:
#   data_processed/WGCNA_module_eigengenes.csv
#   metadata/sample_metadata.csv
#
# Required metadata columns:
#   SampleID, Morph, PopulationID
#
# Outputs:
#   module_SD_by_population.csv
#   canalization_tests.csv
#   hybrid_variance_inflation_modules.csv
#   canalization_boxplot.pdf
#   variance_sample_counts.txt
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

set.seed(123)

me_file   <- "data_processed/WGCNA_module_eigengenes.csv"
meta_file <- "metadata/sample_metadata.csv"
outdir <- "data_processed"

dir.create(outdir, showWarnings = FALSE)

# ------------------------------------------------
# 1. Load data
# ------------------------------------------------
ME <- read.csv(me_file, stringsAsFactors = FALSE, check.names = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)

req <- c("SampleID","Morph","PopulationID")
miss <- setdiff(req, colnames(meta))
if(length(miss)>0) stop("Metadata missing: ", paste(miss, collapse=", "))

meta <- meta %>% distinct(SampleID, .keep_all = TRUE)

meta <- meta[match(ME$SampleID, meta$SampleID), ]

stopifnot(all(meta$SampleID == ME$SampleID))

meta$Morph <- factor(meta$Morph,
                     levels=c("PP","RW","RWh","YW","YY"))

# ------------------------------------------------
# 2. Merge expression + metadata
# ------------------------------------------------
df <- ME %>%
  left_join(meta %>% select(SampleID, Morph, PopulationID), by="SampleID")

ME_cols <- grep("^ME", colnames(df), value = TRUE)

cat("Modules detected:", length(ME_cols), "\n")

# ------------------------------------------------
# 3. Within-population SD per module
# ------------------------------------------------
within_sd <- df %>%
  group_by(PopulationID, Morph) %>%
  summarise(
    n_rep = n(),
    across(all_of(ME_cols),
           ~ ifelse(n() >= 2, sd(.x, na.rm=TRUE), NA_real_)),
    .groups="drop"
  )

write.csv(
  within_sd,
  file.path(outdir,"module_SD_by_population.csv"),
  row.names=FALSE
)

# ------------------------------------------------
# 4. Remove single-replicate populations
# ------------------------------------------------
within_long <- within_sd %>%
  filter(n_rep >= 2) %>%
  pivot_longer(
    cols = starts_with("ME"),
    names_to = "Module",
    values_to = "SD"
  )

# ------------------------------------------------
# 5. Canalization tests (Kruskal–Wallis)
# ------------------------------------------------
canal_tests <- within_long %>%
  group_by(Module) %>%
  summarise(
    p_kw = tryCatch(kruskal.test(SD ~ Morph)$p.value,
                    error=function(e) NA_real_),
    .groups="drop"
  ) %>%
  mutate(p_adj = p.adjust(p_kw, method="BH")) %>%
  arrange(p_adj)

write.csv(
  canal_tests,
  file.path(outdir,"canalization_tests.csv"),
  row.names=FALSE
)

# ------------------------------------------------
# 6. Hybrid variance inflation
# ------------------------------------------------
var_by_morph <- within_long %>%
  group_by(Morph, Module) %>%
  summarise(meanSD = mean(SD, na.rm=TRUE), .groups="drop")

inflation_tbl <- var_by_morph %>%
  pivot_wider(names_from=Morph, values_from=meanSD) %>%
  mutate(
    parental_meanSD = rowMeans(select(., PP, RW, YW, YY), na.rm=TRUE),
    inflation_RWh = RWh / parental_meanSD
  )

write.csv(
  inflation_tbl,
  file.path(outdir,"hybrid_variance_inflation_modules.csv"),
  row.names=FALSE
)

# ------------------------------------------------
# 7. Visualization
# ------------------------------------------------
pdf(file.path(outdir,"canalization_boxplot.pdf"), width=7, height=5)

ggplot(within_long, aes(x=Morph, y=SD)) +
  geom_boxplot(outlier.alpha=0.4) +
  theme_classic() +
  labs(
    x="Morph",
    y="Within-population SD of module eigengenes",
    title="Transcriptional canalization across morphs"
  )

dev.off()

# ------------------------------------------------
# 8. Transparency output
# ------------------------------------------------
writeLines(
  capture.output(print(table(meta$Morph))),
  file.path(outdir,"variance_sample_counts.txt")
)

cat("Step 11 completed successfully.\n")