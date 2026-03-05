# ==========================================================
# Step 13: WGCNA co-expression network
#
# Inputs:
#   - data_processed/panm.gene.TMM.EXPR.matrix
#   - metadata/sample_metadata.csv
#
# Outputs (data_processed/):
#   - WGCNA_soft_thresholding.csv
#   - WGCNA_chosen_power.txt
#   - WGCNA_parameters.txt
#   - WGCNA_module_assignments.csv
#   - WGCNA_module_eigengenes.csv
#   - WGCNA_module_trait_correlations.csv
#   - WGCNA_kME_gene_connectivity.csv
#   - WGCNA_module_sizes.csv
#   - WGCNA_dendrogram_moduleColors.pdf
#   - WGCNA_ME_clustering.pdf
#   - WGCNA_soft_threshold_plots.pdf
#   - WGCNA_sessionInfo.txt
#
# Network settings:
#   - unsigned network
#   - Pearson correlation
# ==========================================================

suppressPackageStartupMessages({
  library(WGCNA)
  library(tidyverse)
})

allowWGCNAThreads()
set.seed(12345)

# ------------------------------------------------
# User settings
# ------------------------------------------------

expr_file <- "data_processed/panm.gene.TMM.EXPR.matrix"
meta_file <- "metadata/sample_metadata.csv"

outdir <- "data_processed"
dir.create(outdir, showWarnings = FALSE)

networkType <- "unsigned"
corType <- "pearson"
TOMType <- "unsigned"

minModuleSize <- 75
mergeCutHeight <- 0.25

powers <- 1:20

# ------------------------------------------------
# 1 Load expression matrix
# ------------------------------------------------

expr <- read.delim(expr_file, row.names = 1, check.names = FALSE)

meta <- read.csv(meta_file, stringsAsFactors = FALSE)

required_cols <- c("SampleID","Morph","PopulationID")
missing_cols <- setdiff(required_cols, colnames(meta))

if(length(missing_cols)>0){
  stop("Metadata missing columns: ", paste(missing_cols, collapse=", "))
}

# Ensure samples match
if(!all(colnames(expr) %in% meta$SampleID)){
  missing <- setdiff(colnames(expr), meta$SampleID)
  stop("Expression samples missing in metadata:\n", paste(missing, collapse="\n"))
}

meta <- meta[match(colnames(expr), meta$SampleID), ]

# WGCNA requires samples as rows
datExpr <- t(as.matrix(expr))

cat("Samples:", nrow(datExpr), "\n")
cat("Genes:", ncol(datExpr), "\n")

# ------------------------------------------------
# 2 QC filtering
# ------------------------------------------------

gsg <- goodSamplesGenes(datExpr, verbose=3)

if(!gsg$allOK){

  if(sum(!gsg$goodSamples)>0)
    datExpr <- datExpr[gsg$goodSamples, ]

  if(sum(!gsg$goodGenes)>0)
    datExpr <- datExpr[, gsg$goodGenes]

}

meta <- meta[match(rownames(datExpr), meta$SampleID), ]

# ------------------------------------------------
# 3 Soft threshold selection
# ------------------------------------------------

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = networkType,
  corType = corType,
  verbose = 5
)

soft_df <- data.frame(
  power = sft$fitIndices[,1],
  SFT_R2 = sft$fitIndices[,2],
  slope = sft$fitIndices[,3],
  mean_k = sft$fitIndices[,5]
)

write.csv(
  soft_df,
  file.path(outdir,"WGCNA_soft_thresholding.csv"),
  row.names = FALSE
)

# Plot scale-free topology
pdf(file.path(outdir,"WGCNA_soft_threshold_plots.pdf"), width=10,height=5)

par(mfrow=c(1,2))

plot(soft_df$power, soft_df$SFT_R2,
     xlab="Soft threshold",
     ylab="Scale-free topology R2",
     main="Scale-free fit",
     type="b")

abline(h=0.80,lty=2,col="red")

plot(soft_df$power, soft_df$mean_k,
     xlab="Soft threshold",
     ylab="Mean connectivity",
     main="Connectivity",
     type="b")

dev.off()

chosen_power <- soft_df %>%
  filter(SFT_R2 >= 0.8) %>%
  arrange(power) %>%
  slice(1) %>%
  pull(power)

if(length(chosen_power)==0){
  chosen_power <- soft_df %>% arrange(desc(SFT_R2)) %>% slice(1) %>% pull(power)
}

writeLines(as.character(chosen_power),
           file.path(outdir,"WGCNA_chosen_power.txt"))

# ------------------------------------------------
# 4 Network construction
# ------------------------------------------------

net <- blockwiseModules(

  datExpr,

  power = chosen_power,

  networkType = networkType,

  TOMType = TOMType,

  corType = corType,

  minModuleSize = minModuleSize,

  mergeCutHeight = mergeCutHeight,

  numericLabels = FALSE,

  pamRespectsDendro = FALSE,

  verbose = 3

)

moduleColors <- net$colors
MEs <- net$MEs

# ------------------------------------------------
# 5 Module sizes
# ------------------------------------------------

module_sizes <- table(moduleColors) %>%
  as.data.frame() %>%
  rename(Module=moduleColors, N_genes=Freq)

write.csv(module_sizes,
          file.path(outdir,"WGCNA_module_sizes.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 6 Module assignments
# ------------------------------------------------

module_assign <- data.frame(
  GeneID = colnames(datExpr),
  Module = moduleColors
)

write.csv(module_assign,
          file.path(outdir,"WGCNA_module_assignments.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 7 Module eigengenes
# ------------------------------------------------

ME_df <- as.data.frame(MEs) %>%
  rownames_to_column("SampleID")

write.csv(ME_df,
          file.path(outdir,"WGCNA_module_eigengenes.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 8 Module trait correlations
# ------------------------------------------------

meta$Morph <- factor(meta$Morph,
                     levels=c("PP","RW","RWh","YW","YY"))

trait_mat <- model.matrix(~0 + Morph, data=meta)

colnames(trait_mat) <- gsub("Morph","",colnames(trait_mat))

rownames(trait_mat) <- meta$SampleID

trait_mat <- trait_mat[match(ME_df$SampleID, rownames(trait_mat)),]

cor_mat <- cor(MEs, trait_mat, use="pairwise.complete.obs")

p_mat <- corPvalueStudent(cor_mat, nrow(datExpr))

trait_cor <- expand.grid(

  Module = rownames(cor_mat),

  Trait = colnames(cor_mat)

) %>%

mutate(

  cor = as.vector(cor_mat),

  pvalue = as.vector(p_mat),

  padj = p.adjust(pvalue,"BH")

)

write.csv(trait_cor,
          file.path(outdir,"WGCNA_module_trait_correlations.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 9 Intramodular connectivity (kME)
# ------------------------------------------------

kME <- signedKME(datExpr, MEs, outputColumnName="kME")

kME_df <- as.data.frame(kME) %>%
  rownames_to_column("GeneID") %>%
  left_join(module_assign, by="GeneID")

write.csv(kME_df,
          file.path(outdir,"WGCNA_kME_gene_connectivity.csv"),
          row.names=FALSE)

# ------------------------------------------------
# 10 Diagnostic plots
# ------------------------------------------------

pdf(file.path(outdir,"WGCNA_dendrogram_moduleColors.pdf"))

plotDendroAndColors(

  net$dendrograms[[1]],

  moduleColors[net$blockGenes[[1]]],

  "Module colors",

  dendroLabels = FALSE

)

dev.off()

pdf(file.path(outdir,"WGCNA_ME_clustering.pdf"))

plot(

  hclust(as.dist(1-cor(MEs)),method="average"),

  main="Eigengene clustering"

)

abline(h=mergeCutHeight,col="red",lty=2)

dev.off()

# ------------------------------------------------
# 11 Session info
# ------------------------------------------------

writeLines(capture.output(sessionInfo()),
           file.path(outdir,"WGCNA_sessionInfo.txt"))

cat("\nWGCNA completed successfully\n")