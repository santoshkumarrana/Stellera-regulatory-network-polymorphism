# Analysis workflow

This document summarizes the analytical workflow used in
**Rana et al. (2026) – Canalized regulatory networks stabilize floral polymorphism and enable localized transgression**.

The pipeline integrates transcriptome assembly, expression quantification, phylogenomic inference, and eco-evolutionary analyses to evaluate regulatory canalization and hybrid transgression in *Stellera chamaejasme*.

## 1. RNA-seq processing and pan-transcriptome assembly ##

**Input:** Raw paired-end RNA-seq reads (flower, leaf, stem, root)

Steps:

1. Adapter and quality trimming

   * Tool: **Trimmomatic v0.39**
   * Sliding window: 4 bp, minimum Phred = 20
   * Reads < 50 bp removed

2. Tissue-level read merging per individual

3. Pooled de novo assembly

   * Tool: **Trinity v2.13.2**
   * Strand-specific mode

4. Redundancy reduction

   * Tool: **CD-HIT-EST v4.8.1**
   * 95% sequence identity

5. Assembly evaluation

   * Completeness: **BUSCO v5.4.7 (embryophyta_odb10)**
   * Contiguity: ExN50 statistics

**Output:** Non-redundant pan-transcriptome reference

## 2. Expression quantification ##

1. Index construction

   * Tool: **Salmon v1.8.0**

2. Transcript quantification (quasi-mapping)

3. Gene-level summarization

   * Trinity gene–transcript mapping

4. Normalization

   * **DESeq2** (median-of-ratios) for differential expression
   * **edgeR (TMM)** for network and eco-evolutionary analyses
   * Log2 transformation

**Outputs**

* Gene count matrix
* TPM matrix
* TMM-normalized log2 expression matrix

## 3. Orthology inference and phylogenomic analysis ##

1. Coding region prediction

   * Tool: **TransDecoder**

2. Orthogroup inference

   * Tool: **OrthoFinder v2.5**

3. Species tree reconstruction

   * Based on single-copy orthologs across morphs

## 4. Hybrid index analysis (gene level) ##

Purpose: Test whether the transgressive morph (RWh) shows additive or transgressive expression relative to parental morphs (PP and RW).

Steps:

* Calculate morph-specific mean expression
* Compute hybrid index:

HI = (μ_RWh − μ_PP) / (μ_RW − μ_PP)

* Exclude genes with equal parental expression
* Repeat analysis after gene-wise z-scaling
* Classify genes:

  * PP-like
  * Intermediate
  * RW-like
  * Transgressive (below PP / above RW)

## 5. Differential expression analysis 

Tool: **DESeq2 v1.42**

Model:

* Morph as fixed factor
* Population included where appropriate

Steps:

* Negative binomial GLM
* Wald test
* Benjamini–Hochberg FDR correction

**Output:** Morph-associated DEGs

## 6. Co-expression network analysis ##

Tool: **WGCNA v1.72-5**

Steps:

1. Input: TMM-normalized log2 expression (flower tissue)
2. Pearson correlation network
3. Soft-threshold selection for scale-free topology
4. Module detection (dynamic tree cut)
5. Module eigengene calculation

**Output**

* Module assignments
* Module eigengene matrix

## 7. Functional enrichment 

Tool: **clusterProfiler v4.0**

Analyses:

* Gene Ontology (GO)
* KEGG pathways

Applied to:

* DEGs
* Morph-associated modules

FDR correction applied.

## 8. Partitioning morph vs geographic effects ##

### Population-level aggregation

Module eigengenes averaged per population.

### Analyses

* **PERMANOVA** (adonis2, vegan)
* **dbRDA** (capscale)
* Spatial eigenvectors (PCNM)
* Variance partitioning (adjusted R²)

Purpose:
Determine whether transcriptomic divergence is structured by morph identity beyond spatial structure.

## 9. Quantifying transcriptional canalization ##

Metric:
Within-population variance of module eigengenes

Steps:

* Calculate SD across biological replicates
* Compare among morphs (Kruskal–Wallis, Wilcoxon)
* FDR correction

### Hybrid variance inflation

For each module:

V_inflation = Var_RWh / mean(Var_PP, Var_RW)

Values > 1 indicate reduced canalization in hybrids.

## 10. Module-level inheritance classification ##

Based on population-mean module eigengenes.

Categories:

* Additive
* Dominant (PP-like or RW-like)
* Transgressive

Tolerance defined using module-specific parental variance.

Association between inheritance class and variance inflation tested using Wilcoxon tests.

## 11. Visualization and statistical analyses ##

Performed in **R v4.3** using:

* tidyverse
* ggplot2
* vegan
* WGCNA
* clusterProfiler
* pavo (spectral analysis)

Outputs include:

* PCA
* DEG summaries
* Hybrid index distributions
* Network visualizations
* Variance and inheritance plots

## Workflow summary ##

Raw reads
→ Quality control
→ Pan-transcriptome assembly
→ Expression quantification
→ Orthology & phylogeny
→ Hybrid index analysis
→ Differential expression
→ Co-expression networks
→ Functional enrichment
→ Morph vs geography partitioning
→ Canalization & hybrid destabilization
→ Figures and statistical outputs
