# HK2 Parse Evercode scRNA-seq & Matched Bulk RNA-seq Pipeline
# HK2 Parse Evercode scRNA-seq & Matched Bulk RNA-seq Pipeline

# Reproducible Unix (`01_salmon_bulk_quantification.sh`) and R (`02_hk2_scrna_bulk_analysis.R`) scripts for matched single-cell and bulk transcriptomic profiling of baseline human proximal tubular HK-2 cells.

## Usage
# 1. Run `bash 01_salmon_bulk_quantification.sh` inside the directory containing the paired-end `.fq.gz` bulk RNA-seq files.
# 2. Run `Rscript 02_hk2_scrna_bulk_analysis.R` from the project root directory containing the processed Seurat `.rds` object and `salmon_out/` folder to reproduce all statistical metrics and Figures 1–4.
