Comprehensive ALL Subtype Classification from Microarray Data Integration
This repository contains the complete bioinformatics pipeline for processing and integrating multiple microarray datasets to create a unified resource for Acute Lymphoblastic Leukemia (ALL) subtype classification.

## Publication
Title: A Global Reference Dataset for Balanced Gene Expression Analysis in Acute Lymphoblastic Leukemia Subtypes
DOI:https://doi.org/10.5281/zenodo.17009801
Publication Date: August 30, 2025




## Dataset 
Title :A Global Reference Balanced Gene Expression Dataset for Acute Lymphoblastic Leukemia Subtypes
The processed dataset is available on Zenodo:
DOI: https://doi.org/10.5281/zenodo.17008431

## Overview
This resource integrates multiple GEO datasets to classify major ALL subtypes including:

ALL_TEL_AML1

ALL_Hyperdiploid

B_ALL

T_ALL

ALL_E2A_PBX1

ALL_other

ALL_Ph_positive

ALL_MLL_rearranged

ALL_Hypodiploid

Normal samples

Included GEO Datasets
GSE135294

GSE51866

GSE19475

Plus previously processed datasets

## Installation

# Install required R packages
install.packages(c("affy", "GEOquery", "dplyr", "purrr", "stringr", "readr", "data.table"))

# Bioconductor packages
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("affy", "GEOquery"))

# Increase buffer size for large files
Sys.setenv("VROOM_CONNECTION_SIZE" = 262144 * 20)
Usage

# Set working directory
setwd("C:/Alex The Great/Project/medai-env/datasets/Microarray Innovations in LEukemia/ALL-lusemi had lanfositi/All")

# Run the processing pipeline
source("ALL_Processing_Pipeline.R")
Project Structure

## Methodology
Data Processing Pipeline
Data Acquisition: Download and process raw CEL files from GEO datasets

Subtype Classification: Advanced pattern matching to identify genetic abnormalities

Expression Processing: Normalize microarray data using RMA

Data Integration: Merge across datasets using common probes

Balancing: Create balanced representation of all subtypes

## Key Features
Multi-dataset integration from GEO

Advanced subtype detection algorithms

Comprehensive quality control

Balanced dataset creation for machine learning

Support for both B-ALL and T-ALL subtypes

## Results
The pipeline successfully processes multiple GEO datasets, identifying and classifying ALL subtypes with high accuracy. The final output includes:

Balanced dataset: Representative samples across all subtypes

Complete dataset: All available ALL samples with subtype annotations

Comprehensive metadata: Sample origins, genetic abnormalities, and processing information



## Citation

If you use this dataset or resource in your research, please cite:

> **Rahi, A.** (2025). *A Global Reference Balanced Gene Expression Dataset for Acute Lymphoblastic Leukemia (ALL) Subtypes*. Zenodo. https://doi.org/10.5281/zenodo.17009801 ([zenodo.org](https://zenodo.org/records/17009801?utm_source=chatgpt.com))

If you use the code implementation or GitHub repo, please also cite:

> **Rahi, A.** (2025). *A Global Reference Balanced Gene Expression Dataset for Acute Lymphoblastic Leukemia (ALL) Subtypes* [Computer software / dataset code]. GitHub repository, *AlirezaRahi/A-Global-Reference-Balanced-Gene-Expression-Dataset-for-Acute-Lymphoblastic-Leukemia-Subtypes*. Retrieved from https://github.com/AlirezaRahi/A-Global-Reference-Balanced-Gene-Expression-Dataset-for-Acute-Lymphoblastic-Leukemia-Subtypes



## Author
Alireza Rahi

Email: alireza.rahi@outlook.com

LinkedIn: https://www.linkedin.com/in/alireza-rahi-6938b4154/

GitHub: https://github.com/AlirezaRahi

## License
All Rights Reserved.

Copyright (c) 2025 Alireza Rahi

Unauthorized access, use, modification, or distribution of this software is strictly prohibited without explicit written permission from the copyright holder.

For academic use or collaboration inquiries, please contact the author directly.
