# scRNA_DUOX1
# Single-cell RNA-seq Analysis Pipeline for COPD Datasets

This repository provides the R pipeline used for preprocessing, quality control, doublet removal, and integration of four publicly available COPD-related single-cell RNA-seq datasets.

## 📊 Datasets
The following datasets were downloaded from GEO:
- [GSE168191](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168191)
- [GSE178360](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178360)
- [GSE196341](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196341)
- [GSE196638](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196638)

Each dataset was saved as a Seurat object (`.rds`) prior to running the analysis.

## ⚙️ Requirements
- R >= 4.3
- Seurat v5
- Additional R packages:  
  `Matrix`, `Matrix.utils`, `future`, `future.apply`, `patchwork`,  
  `DoubletFinder`, `harmony`, `ggplot2`

You can install all dependencies with:

```r
install.packages(c("Seurat", "Matrix", "Matrix.utils", "future", "future.apply",
                   "patchwork", "ggplot2"))
# For DoubletFinder:
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
# For harmony:
remotes::install_github("immunogenomics/harmony")
