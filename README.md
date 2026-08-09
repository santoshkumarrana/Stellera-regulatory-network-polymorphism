# Canalized gene regulatory networks stabilize floral polymorphism and enable modular transgressive expression 
This repository contains scripts, processed data, and reproducible workflows used to investigate the regulatory basis of floral polymorphism in Stellera chamaejasme. The study integrates transcriptome assembly, gene expression quantification, differential expression analysis, co-expression network modeling, and functional annotation to evaluate whether morph-specific phenotypes reflect stable regulatory states or transient variation.
The workflow is designed to enable full reproducibility from raw RNA-seq data (available via public repositories) through downstream evolutionary and functional analyses: Rana et al. (2026)

**Overview**

Floral polymorphisms frequently persist across heterogeneous environments despite ongoing gene flow, yet the regulatory mechanisms maintaining discrete phenotypes remain unclear. One hypothesis is that alternative morphs correspond to canalized gene regulatory architectures that buffer expression around morph-specific optima. Here, we investigate this idea in the alpine perennial *Stellera chamaejasme* L., which exhibits multiple stable flower-color morphs across broad elevational and geographic gradients. Using a pan-transcriptomic framework integrating genome-wide gene expression profiles, co-expression network analysis, and ortholog-based phylogenomics, we show that transcriptomic variation is structured primarily by morph identity rather than geography, consistent with recurrent morph-associated regulatory programs. Parental morphs exhibit reduced within-morph variance in gene co-expression modules, indicating strong regulatory constraint at the network level. In contrast, a naturally occurring mosaic morph found in zones of sympatry displays extensive non-additive and predominantly transgressive expression, with most genes falling outside the parental range. This transgressive expression is modular rather than genome-wide, with most regulatory networks remaining stable while a subset shows elevated variance and disrupted inheritance patterns. Functional analyses further reveal that floral pigmentation is embedded within broader metabolic and stress-response pathways, linking color polymorphism to coordinated physiological states. Together, these results indicate that floral polymorphism in S. chamaejasme is associated with stable, canalized regulatory architectures, while localized disruption of these networks can generate transgressive expression and phenotypic novelty.
Keywords: Canalization, Polymorphism, Stabilizing selection, *Stellera chamaejasme*, Transgressive, Transcriptome

**Raw data**
Raw RNA-seq reads:
NCBI SRA BioProject: PRJNAXXXXXX

Transcriptome assemblies:
NCBI TSA accessions: XXXX–XXXX

**Repository structure**
1. scripts/ – Analysis pipeline (quality control → expression → networks → eco-evolutionary analyses)
2. metadata/ – Sample and population information, including reflectance data
3. data_processed/ – Processed datasets used in analyses 
4. source_data/ – Source Data file submitted to journal
5. environment/ – Software versions and R session information
6. docs/ – Workflow description
.
├── raw_data/ # Data access information (Data_access.txt)
├── results/ # Processed outputs (morphDEG, KEGG, DESEQ2, WGCNA, BUSCO, expression matrices) #(big size data uploaded in Zenodo)
├── scripts/ # Analysis pipeline scripts (ordered sequentially)
├── metadata/ # Sample, morph, and population metadata
├── environment/ # Software versions and dependencies
├── docs/ # Workflow documentation
 └── workflow_overview.md
├── README.md
├── LICENSE
├── CITATION.cff

**Reproducibility**
Analyses were performed using the following software:
Command-line tools: Trimmomatic v0.39, Trinity v2.13.2, CD-HIT-EST v4.8.1, Salmon v1.8.0, TransDecoder v5.5.0, OrthoFinder v2.5, BUSCO v5.4.7  
Statistical computing environment: R v4.3.1  
Key R packages: DESeq2 v1.42, edgeR v3.44, limma v3.58, WGCNA v1.72-5, vegan v2.6-4, clusterProfiler v4.0, tidyverse v2.0, pavo v2.7.0  

**License**
MIT License.

**Contact**
Santosh Kumar Rana, Youngstown State University
