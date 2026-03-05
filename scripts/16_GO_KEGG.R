# ==========================================================
# Step 16: GO and KEGG enrichment analysis
# GO enrichment: topGO
# KEGG enrichment: clusterProfiler using KO terms
#
# Inputs:
#   GO mapping: reference/all_GO_mappings_trimmed.tsv
#       columns: GeneID    GO_terms (comma-separated)
#
#   KO mapping: reference/final_transcript_to_ko.tsv
#       columns: GeneID    KO
#
#   DEG lists OR WGCNA module gene lists
#
# Outputs:
#   data_processed/enrichment/
#       GO_BP_<label>.csv
#       KEGG_<label>.csv
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(topGO)
  library(clusterProfiler)
})

MODE <- "DEG"  # DEG or MODULE

deg_file <- "data_processed/DESeq2_results_all_contrasts.csv"
module_file <- "data_processed/WGCNA_module_assignments.csv"

go_map_file <- "reference/all_GO_mappings_trimmed.tsv"
ko_map_file <- "reference/final_transcript_to_ko.tsv"

outdir <- "data_processed/enrichment"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------
# Load GO mapping
# ----------------------------------------------------------

go_raw <- read.delim(go_map_file, header = FALSE)
colnames(go_raw) <- c("GeneID","GO")

geneID2GO <- setNames(strsplit(go_raw$GO, ","), go_raw$GeneID)

gene_universe <- names(geneID2GO)

# ----------------------------------------------------------
# Load KO mapping
# ----------------------------------------------------------

ko_map <- read.delim(ko_map_file, header = FALSE)
colnames(ko_map) <- c("GeneID","KO")

# ----------------------------------------------------------
# GO enrichment function (topGO)
# ----------------------------------------------------------

run_GO <- function(sig_genes, label){

  gene_list <- factor(as.integer(gene_universe %in% sig_genes))
  names(gene_list) <- gene_universe

  GOdata <- new("topGOdata",
                ontology = "BP",
                allGenes = gene_list,
                annot = annFUN.gene2GO,
                gene2GO = geneID2GO,
                nodeSize = 10)

  result <- runTest(GOdata,
                    algorithm = "classic",
                    statistic = "fisher")

  go_res <- GenTable(GOdata,
                     classicFisher = result,
                     topNodes = 50)

  write.csv(go_res,
            file = file.path(outdir,
                             paste0("GO_BP_", label, ".csv")),
            row.names = FALSE)

  return(go_res)
}

# ----------------------------------------------------------
# KEGG enrichment function (clusterProfiler using KO)
# ----------------------------------------------------------

run_KEGG <- function(sig_genes, label){

  deg_kos <- ko_map %>%
    filter(GeneID %in% sig_genes) %>%
    pull(KO) %>%
    unique()

  if(length(deg_kos) < 5) return(NULL)

  ekegg <- enrichKEGG(
    gene = deg_kos,
    organism = "ko",
    keyType = "kegg",
    pvalueCutoff = 0.05
  )

  if(is.null(ekegg)) return(NULL)

  res <- as.data.frame(ekegg)

  write.csv(res,
            file = file.path(outdir,
                             paste0("KEGG_", label, ".csv")),
            row.names = FALSE)

  return(res)
}

# ----------------------------------------------------------
# DEG mode
# ----------------------------------------------------------

if(MODE == "DEG"){

  deg <- read.csv(deg_file)

  deg_sig <- deg %>%
    filter(padj < 0.05)

  for(ct in unique(deg_sig$contrast)){

    genes <- deg_sig %>%
      filter(contrast == ct) %>%
      pull(GeneID)

    run_GO(genes,
           label = paste0("DEG_", ct))

    run_KEGG(genes,
             label = paste0("DEG_", ct))
  }
}

# ----------------------------------------------------------
# WGCNA module mode
# ----------------------------------------------------------

if(MODE == "MODULE"){

  modules <- read.csv(module_file)

  for(m in unique(modules$Module)){

    genes <- modules %>%
      filter(Module == m) %>%
      pull(GeneID)

    run_GO(genes,
           label = paste0("MODULE_", m))

    run_KEGG(genes,
             label = paste0("MODULE_", m))
  }
}

cat("Step 13 GO/KEGG enrichment completed\n")