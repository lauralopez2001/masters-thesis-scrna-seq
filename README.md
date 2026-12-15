Master's thesis in Data Science — Sapienza University of Rome.

## Project Overview

This project investigates immune checkpoint inhibitor-induced colitis through single-cell RNA sequencing (scRNA-seq), multi-dataset integration, differential gene expression and functional enrichment analysis in R.

The analysis is based on four publicly available single-cell transcriptomic datasets obtained from independent studies.


## Repository Structure and Analytical Workflow

- **`01_first_integration`** — Individual processing of the four datasets, including data cleaning, quality control, preprocessing and dataset-specific integration.

- **`02_Code_all_together.R`** — Integration of the four previously processed datasets into a unified single-cell transcriptomic dataset.

- **`03_Annotation.R`** — Cell-type identification and annotation of the integrated dataset.

- **`04_Analysis/`** — Downstream statistical and functional analyses, including:
  - T-cell subpopulation analysis
  - Pseudobulk differential gene expression analysis
  - Overlap analysis of differentially expressed genes
  - Identification of CPI colitis-specific transcriptional signatures
  - Gene Ontology (GO) functional enrichment analysis
  - Visualisation of analytical results
