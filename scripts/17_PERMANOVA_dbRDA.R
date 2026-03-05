# ==========================================================
# Step 17: Partition morph-associated divergence vs geography
#
# Analyses:
#   1. PERMANOVA (adonis2) on expression distance matrix
#   2. dbRDA controlling spatial structure (PCNM)
#   3. Variance partitioning (Morph vs Geography)
#
# Inputs:
#   data_processed/WGCNA_module_eigengenes.csv
#   metadata/sample_metadata.csv
#
# Metadata required:
#   SampleID, PopulationID, Morph, Latitude, Longitude
#
# Outputs:
#   module_eigengenes_population_mean.csv
#   PERMANOVA_results.csv
#   dbRDA_results_overall.csv
#   dbRDA_results_terms.csv
#   variance_partitioning_results.csv
#   Fig_dbRDA_ord.pdf
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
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

req <- c("SampleID","PopulationID","Morph","Latitude","Longitude")
miss <- setdiff(req, colnames(meta))
if(length(miss)>0) stop("Metadata missing: ", paste(miss, collapse=", "))

meta <- meta %>% distinct(SampleID, .keep_all = TRUE)

meta <- meta[match(ME$SampleID, meta$SampleID), ]

stopifnot(all(meta$SampleID == ME$SampleID))

meta$Morph <- factor(meta$Morph,
                     levels=c("PP","RW","RWh","YW","YY"))

# ------------------------------------------------
# 2. Expression matrix
# ------------------------------------------------
ME_mat <- ME %>% select(-SampleID)
rownames(ME_mat) <- ME$SampleID

# ------------------------------------------------
# 3. Population-mean expression matrix
# ------------------------------------------------
expr_pop <- ME_mat %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>%
  left_join(meta, by="SampleID") %>%
  group_by(PopulationID) %>%
  summarise(across(starts_with("ME"), mean, na.rm=TRUE),
            .groups="drop") %>%
  column_to_rownames("PopulationID")

write.csv(expr_pop,
          file.path(outdir,"module_eigengenes_population_mean.csv"))

cat("Populations:", nrow(expr_pop), "\n")

# ------------------------------------------------
# 4. Population-level metadata
# ------------------------------------------------
morph_pop <- meta %>%
  distinct(PopulationID, Morph) %>%
  column_to_rownames("PopulationID")

geo_pop <- meta %>%
  distinct(PopulationID, Latitude, Longitude) %>%
  column_to_rownames("PopulationID")

# Align populations
common_pops <- Reduce(intersect,
                      list(rownames(expr_pop),
                           rownames(morph_pop),
                           rownames(geo_pop)))

expr_pop  <- expr_pop[common_pops, , drop=FALSE]
morph_pop <- morph_pop[common_pops, , drop=FALSE]
geo_pop   <- geo_pop[common_pops, , drop=FALSE]

# ------------------------------------------------
# 5. Expression distance matrix
# ------------------------------------------------
dist_expr <- dist(expr_pop, method="euclidean")

# ------------------------------------------------
# 6. PERMANOVA (Morph effect)
# ------------------------------------------------
perma <- adonis2(dist_expr ~ Morph,
                 data=morph_pop,
                 permutations=999)

perma_df <- as.data.frame(perma) %>%
  rownames_to_column("term")

write.csv(perma_df,
          file.path(outdir,"PERMANOVA_results.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 7. Geographic distance matrix
# ------------------------------------------------
coords <- cbind(Latitude=geo_pop$Latitude,
                Longitude=geo_pop$Longitude)

rownames(coords) <- rownames(geo_pop)

dist_geo <- dist(coords)

# ------------------------------------------------
# 8. PCNM spatial eigenvectors
# ------------------------------------------------
pcnm_geo <- pcnm(dist_geo)

geo_vecs <- as.data.frame(pcnm_geo$vectors)

geo_vecs <- geo_vecs[, pcnm_geo$values > 0, drop=FALSE]

colnames(geo_vecs) <- paste0("PCNM", seq_len(ncol(geo_vecs)))

cat("Spatial eigenvectors retained:", ncol(geo_vecs), "\n")

# ------------------------------------------------
# 9. dbRDA controlling geography
# ------------------------------------------------
db_model <- capscale(expr_pop ~ Morph + Condition(as.matrix(geo_vecs)),
                     data=morph_pop)

anova_overall <- anova.cca(db_model, permutations=999)
anova_terms   <- anova.cca(db_model, by="margin", permutations=999)

write.csv(as.data.frame(anova_overall) %>%
            rownames_to_column("term"),
          file.path(outdir,"dbRDA_results_overall.csv"),
          row.names=FALSE)

write.csv(as.data.frame(anova_terms) %>%
            rownames_to_column("term"),
          file.path(outdir,"dbRDA_results_terms.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 10. Variance partitioning
# ------------------------------------------------
vp <- varpart(expr_pop, ~ Morph, geo_vecs, data=morph_pop)

vp_df <- data.frame(
  Fraction=c("Morph_unique",
             "Geography_unique",
             "Shared",
             "Unexplained"),
  AdjR2=c(
    vp$part$indfract$Adj.R.square[1],
    vp$part$indfract$Adj.R.square[2],
    vp$part$indfract$Adj.R.square[3],
    vp$part$indfract$Adj.R.square[4]
  )
)

write.csv(vp_df,
          file.path(outdir,"variance_partitioning_results.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 11. dbRDA ordination plot
# ------------------------------------------------
pdf(file.path(outdir,"Fig_dbRDA_ord.pdf"), width=7, height=6)

plot(db_model, display="sites", type="n",
     main="dbRDA: Morph divergence controlling geography")

points(db_model,
       display="sites",
       pch=19,
       col=as.numeric(morph_pop$Morph))

legend("topright",
       legend=levels(morph_pop$Morph),
       pch=19,
       col=seq_along(levels(morph_pop$Morph)))

dev.off()

cat("Step 10 completed successfully.\n")