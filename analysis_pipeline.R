# ===============================
# Single-cell RNA-seq analysis pipeline
# Example script for GEO datasets integration and QC
# ===============================

# Load required packages
library(Seurat)
library(Matrix)
library(Matrix.utils)
library(future)
library(future.apply)
library(patchwork)
library(DoubletFinder)
library(harmony)
library(ggplot2)

# ===============================
# Import data
# Original files can be downloaded from GEO and saved as Seurat objects
# ===============================

file_paths <- c("GSE168191_noQC_data.rds",
                "GSE178360_noQC_data.rds",
                "GSE196341_noQC_data.rds",
                "GSE196638_noQC_data.rds")

# Assign dataset labels
datasets <- tools::file_path_sans_ext(basename(file_paths))
datasets <- sub("^(GSE\\d+).*", "\\1", basename(file_paths))

# Load Seurat objects
objs <- lapply(file_paths, readRDS)

# Unify default assay and add dataset metadata
for (i in seq_along(objs)) {
  DefaultAssay(objs[[i]]) <- "RNA"
  objs[[i]]$dataset <- datasets[i]
}

# Merge datasets and add cell ID prefixes to avoid duplication
combined <- merge(
  x = objs[[1]],
  y = objs[-1],
  add.cell.ids = datasets
)

# ===============================
# Quality control: calculate mitochondrial, ribosomal, etc.
# ===============================
combined <- PercentageFeatureSet(combined, "^MT-", col.name = "percent_mito")
combined <- PercentageFeatureSet(combined, "^RP[SL]", col.name = "percent_ribo")
combined <- PercentageFeatureSet(combined, "^HB[^(P|E|S)]", col.name = "percent_hb")
combined <- PercentageFeatureSet(combined, "PECAM1|PF4", col.name = "percent_plat")

combined$orig.ident <- combined$sample_id

qc_feats <- c("nFeature_RNA", "nCount_RNA", "percent_mito", 
              "percent_ribo", "percent_hb", "percent_plat")

p <- VlnPlot(
  combined,
  group.by = "orig.ident",
  split.by = "disease",
  features = qc_feats,
  pt.size = 0.1,
  ncol = 3
)

ggsave("before_QC_violin.png", plot = p, width = 12, height = 8, dpi = 300)

# ===============================
# Cell cycle scoring
# ===============================
combined <- NormalizeData(combined)
combined <- CellCycleScoring(
  object = combined,
  g2m.features = cc.genes$g2m.genes,
  s.features = cc.genes$s.genes
)

VlnPlot(combined, features = c("S.Score", "G2M.Score"), group.by = "orig.ident", ncol = 3, pt.size = .1)
FeatureScatter(combined, "S.Score", "G2M.Score", group.by = "Phase")

# ===============================
# Filter cells by QC thresholds
# ===============================
alldata <- subset(
  combined,
  subset = nFeature_RNA >= 200 &
    nFeature_RNA <= 7000 &
    nCount_RNA   >= 500 &
    nCount_RNA   <= 60000 &
    percent_mito <= 20
)

p <- VlnPlot(
  alldata,
  group.by = "orig.ident",
  split.by = "disease",
  features = qc_feats,
  pt.size = 0.1,
  ncol = 3
)

ggsave("after_QC_violin.png", plot = p, width = 30, height = 20)

# ===============================
# Doublet detection with DoubletFinder
# ===============================

# Split into individual Seurat objects
seurat_list <- SplitObject(alldata, split.by = "orig.ident")

# Preprocess each object
seurat_list <- lapply(seurat_list, function(object) {
  object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
  object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000)
  object <- ScaleData(object)
  object <- RunPCA(object, npcs = 30, features = VariableFeatures(object))
  object <- FindNeighbors(object, reduction = "pca", dims = 1:15)
  object <- FindClusters(object, resolution = 0.3)
  object <- RunUMAP(object, dims = 1:15)
  return(object)
})

# Define doublet detection function
run_doubletfinder <- function(seurat_obj) {
  sweep.res <- paramSweep(seurat_obj, PCs = 1:15, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  pK <- as.numeric(as.character(bcmvn$pK[bcmvn$BCmetric == max(bcmvn$BCmetric)]))
  
  homotypic.prop <- modelHomotypic(seurat_obj$RNA_snn_res.0.3)
  nExp_poi <- round(0.008 * ncol(seurat_obj))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  
  seurat_obj <- doubletFinder(seurat_obj, PCs = 1:15, pN = 0.25, pK = pK,
                              nExp = nExp_poi, sct = FALSE)
  seurat_obj <- doubletFinder(seurat_obj, PCs = 1:15, pN = 0.25, pK = pK,
                              nExp = nExp_poi.adj, sct = FALSE)
  
  df_cols <- grep("DF.classifications", names(seurat_obj@meta.data), value = TRUE)
  seurat_obj$Doublet <- ifelse(
    seurat_obj@meta.data[[df_cols[1]]] == "Doublet" &
      seurat_obj@meta.data[[df_cols[2]]] == "Singlet", "Doublet_low",
    ifelse(seurat_obj@meta.data[[df_cols[2]]] == "Doublet", "Doublet_high", "Singlet")
  )
  return(seurat_obj)
}

# Apply to each object
results <- lapply(seurat_list, run_doubletfinder)

# Keep only singlets
cellfull_singlet_list <- lapply(results, function(obj) {
  subset(obj, subset = Doublet == "Singlet")
})

# Merge again
alldata <- merge(cellfull_singlet_list[[1]], y = cellfull_singlet_list[-1])

# ===============================
# Normalization and HVGs
# ===============================
alldata <- NormalizeData(alldata, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE) 
alldata <- FindVariableFeatures(alldata, verbose = FALSE)
hvgs_all <- VariableFeatures(alldata)

alldata <- ScaleData(alldata, features = hvgs_all, vars.to.regress = c("nFeature_RNA","S.Score","G2M.Score"), verbose = FALSE)
alldata <- RunPCA(alldata, features = hvgs_all, verbose = FALSE, npcs = 50)
alldata <- FindNeighbors(alldata, reduction = "pca", dims = 1:30)
alldata <- FindClusters(alldata, resolution = 0.5, cluster.name = "unintegrated_clusters")
alldata <- RunUMAP(alldata, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")

DimPlot(alldata, reduction = "umap.unintegrated", group.by = "sample_id")
DimPlot(alldata, reduction = "umap.unintegrated", label = TRUE)

# ===============================
# Batch correction with Harmony
# ===============================
options(future.globals.maxSize = 48 * 1024^3)  # Allow larger objects (~48GB)

alldata <- IntegrateLayers(
  object = alldata, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)

ElbowPlot(alldata, ndims = 50, reduction = "pca")

var_explained <- cumsum(alldata[["pca"]]@stdev^2) / sum(alldata[["pca"]]@stdev^2)
plot(var_explained[1:50], type = "b", xlab = "PC", ylab = "Cumulative Variance Explained")
abline(h = 0.9, col = "red", lty = 2)

alldata <- FindNeighbors(alldata, reduction = "harmony", dims = 1:30)
alldata <- FindClusters(alldata, resolution = 1, cluster.name = "harmony_clusters")
alldata <- RunUMAP(alldata, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

DimPlot(alldata, reduction = "umap.harmony", label = TRUE)

# ===============================
# Marker gene plots
# ===============================
p <- FeaturePlot(
  alldata,
  features = c("EPCAM", "PECAM1", "PTPRC", "PDGFRA", "PDGFRB", "ACTA2", "DCN"),
  reduction = "umap.harmony"
)
ggsave("alldata_FeaturePlot_markers_umap.png", p, width = 12, height = 12, dpi = 300)

p <- DotPlot(
  alldata,
  features = c("PECAM1","PDGFRA","PDGFRB","ACTA2","DCN","EPCAM","PTPRC")
) + 
  scale_color_gradient(low = "#e9a3c9", high = "#4d9221") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("maincelltype_DotPlot.svg", plot = p, width = 8, height = 6, dpi = 300)
