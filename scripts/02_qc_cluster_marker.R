# 02_qc_cluster_marker.R
# Purpose:
#   Perform quality control, normalization, clustering, UMAP visualization,
#   marker gene analysis and immune marker visualization.
#
# Input:
#   results/objects/01_raw_seurat_object.rds
#
# Output:
#   results/objects/02_processed_seurat_object.rds
#   results/tables/cluster_markers.csv
#   figures/figure1/QC_violin_before_filtering.pdf
#   figures/figure1/UMAP_clusters.pdf
#   figures/figure1/marker_dotplot.pdf
#   figures/figure1/featureplot_marker_genes.pdf

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# 1. Load raw Seurat object
seu <- readRDS("results/objects/01_raw_seurat_object.rds")

# 2. QC visualization before filtering
pdf(
  file = "figures/figure1/QC_violin_before_filtering.pdf",
  width = 10,
  height = 5
)

print(
  VlnPlot(
    seu,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3
  )
)

dev.off()

# 3. Filter low-quality cells
# These thresholds should be adjusted according to tissue type and data quality.
seu <- subset(
  seu,
  subset =
    nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    percent.mt < 15
)

# 4. Normalize data
seu <- NormalizeData(seu)

# 5. Identify highly variable genes
seu <- FindVariableFeatures(
  seu,
  selection.method = "vst",
  nfeatures = 3000
)

# 6. Scale data
seu <- ScaleData(seu)

# 7. PCA
seu <- RunPCA(
  seu,
  npcs = 50
)

# 8. Neighbor graph and clustering
seu <- FindNeighbors(
  seu,
  dims = 1:30
)

seu <- FindClusters(
  seu,
  resolution = 0.5
)

# 9. UMAP
seu <- RunUMAP(
  seu,
  dims = 1:30
)

# 10. Plot UMAP clusters
pdf(
  file = "figures/figure1/UMAP_clusters.pdf",
  width = 6,
  height = 5
)

print(
  DimPlot(
    seu,
    reduction = "umap",
    label = TRUE
  )
)

dev.off()

# 11. Find marker genes for each cluster
markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  markers,
  file = "results/tables/cluster_markers.csv",
  row.names = FALSE
)

# 12. Define common immune marker genes
marker_genes <- c(
  "CD3D", "CD3E", "TRAC",       # T cells
  "MS4A1", "CD79A",            # B cells
  "NKG7", "GNLY",              # NK cells
  "LYZ", "LST1",               # Myeloid cells
  "S100A8", "S100A9",          # Neutrophils / inflammatory myeloid cells
  "FCGR3A", "MS4A7",           # Monocytes / macrophages
  "MKI67", "TOP2A"             # Proliferating cells
)

# 13. DotPlot for marker genes
pdf(
  file = "figures/figure1/marker_dotplot.pdf",
  width = 12,
  height = 6
)

print(
  DotPlot(
    seu,
    features = marker_genes
  ) + RotatedAxis()
)

dev.off()

# 14. FeaturePlot for selected genes
pdf(
  file = "figures/figure1/featureplot_marker_genes.pdf",
  width = 10,
  height = 8
)

print(
  FeaturePlot(
    seu,
    features = c("CD3D", "MS4A1", "LYZ", "NKG7"),
    ncol = 2
  )
)

dev.off()

# 15. Save processed Seurat object
saveRDS(
  seu,
  file = "results/objects/02_processed_seurat_object.rds"
)
