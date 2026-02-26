# Canalized-regulatory-networks-stabilize-floral-polymorphism-and-enable-localized-transgression
This repository contains scripts and processed data used in: Rana et al. (2026)

**Overview**

Floral color polymorphisms often persist across heterogeneous environments, yet the regulatory mechanisms underlying their stability and evolutionary potential remain poorly understood. One hypothesis proposes that stabilizing or phenotype-associated selection maintains adaptive morphs by canalizing underlying gene regulatory architecture, but empirical tests at the transcriptome scale remain limited. Here, we investigate whether flower-color morphs of the alpine plant Stellera chamaejasme L. represent transient phenotypic variation or stable gene regulatory states. Across populations spanning broad elevational and geographic gradients, genome-wide transcriptomes revealed that expression variation is structured primarily by morph identity rather than geography, indicating reproducible morph-associated transcriptional programs. Gene co-expression network analysis showed that parental morphs exhibit low within-morph variance at the module level, consistent with regulatory canalization. A naturally occurring transgressive morph found in zones of sympatry displayed extensive non-additive expression but was phylogenetically nested within one parental lineage and shared a largely conserved gene repository. Elevated expression variance was confined to a limited subset of modules, while most regulatory networks retained parental-like stability. Modules showing transgressive inheritance were disproportionately associated with increased variance, indicating localized disruption of network buffering rather than genome-wide instability. Functional analyses further showed that floral coloration is embedded within broader metabolic and stress-related regulatory programs. Together, these results demonstrate that floral polymorphism in S. chamaejasme reflects stable, integrated regulatory states maintained across landscapes, while hybridization or regulatory reorganization can release phenotypic novelty through selective destabilization of specific network components. This study highlights how regulatory canalization and localized flexibility jointly shape the persistence and evolutionary potential of polymorphic traits.

**Raw data**
Raw RNA-seq reads:
NCBI SRA BioProject: PRJNAXXXXXX

Transcriptome assemblies:
NCBI TSA accessions: XXXX–XXXX

**Repository structure**

1. scripts/ – Analysis pipeline (quality control → expression → networks → eco-evolutionary analyses)

2. metadata/ – Sample and population information

3. data_processed/ – Processed datasets used in analyses

4. figures_source/ – Data underlying figure panels

5. source_data/ – Source Data file submitted to journal

6. environment/ – Software versions and R session information

7. docs/ – Workflow description

**Reproducibility**
Analyses were performed using the following software:

Command-line tools: Trimmomatic v0.39, Trinity v2.13.2, CD-HIT-EST v4.8.1, Salmon v1.8.0, TransDecoder v5.5.0, OrthoFinder v2.5, BUSCO v5.4.7  

Statistical computing environment: R v4.3.1  

Key R packages: DESeq2 v1.42, edgeR v3.44, limma v3.58, WGCNA v1.72-5, vegan v2.6-4, clusterProfiler v4.0, tidyverse v2.0, pavo v2.7.0  

**License**
MIT License.

**Contact**
Santosh Kumar Rana Magar
Youngstown State University
