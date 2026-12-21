# scRNAseq-system-immunology-demo-2026101409

## Project overview

This repository contains R scripts for a basic scRNA-seq analysis workflow using Seurat.

The project is designed for medical omics and systems immunology research, especially for immune cell heterogeneity analysis, quality control, clustering and marker gene visualization.

## Research field

Medical omics and systems immunology.

## Analysis workflow

This demo contains two R scripts:

1. `01_create_seurat_object.R`  
   Load 10X Genomics scRNA-seq data and create a Seurat object.

2. `02_qc_cluster_marker.R`  
   Perform quality control, normalization, dimensional reduction, clustering, UMAP visualization, marker gene analysis and immune marker visualization.

## Directory structure

scRNAseq-system-immunology-demo-2026101409/
│
├── README.md
├── .gitignore
│
├── scripts/
│   ├── 01_create_seurat_object.R
│   └── 02_qc_cluster_marker.R
│
├── data/
│   ├── raw/
│   └── metadata/
│
├── results/
│   ├── objects/
│   └── tables/
│
├── figures/
│   └── figure1/
│
└── docs/
    └── analysis_notes.md

## Input data

The expected input data are 10X Genomics formatted files stored locally in:

data/raw/filtered_feature_bc_matrix/

This folder usually contains:

barcodes.tsv.gz
features.tsv.gz
matrix.mtx.gz

## Running order

Rscript scripts/01_create_seurat_object.R
Rscript scripts/02_qc_cluster_marker.R

## Output files

Main output files include:

results/objects/01_raw_seurat_object.rds
results/objects/02_processed_seurat_object.rds
results/tables/cluster_markers.csv
figures/figure1/QC_violin_before_filtering.pdf
figures/figure1/UMAP_clusters.pdf
figures/figure1/marker_dotplot.pdf
figures/figure1/featureplot_marker_genes.pdf

## Notes

Large sequencing data and large Seurat objects are not uploaded to GitHub.

This repository is used to store code, documentation and small result files only.
```[span_0](start_span)[span_0](end_span)

---

### 文件 2：根目录新建 `.gitignore`
同样在根目录新建文件，名字**开头带英文小数点**：`.gitignore`。粘入以下内容并保存：

```text
# R history and workspace
.Rhistory
.RData
.Rproj.user/

# System files
.DS_Store
Thumbs.db

# Large sequencing files
*.fastq
*.fq
*.bam
*.sam
*.cram

# Large single-cell files
*.h5
*.h5ad
*.h5seurat
*.loom
*.rds
*.mtx
*.gz
*.tar
*.zip

# Cell Ranger outputs
outs/
filtered_feature_bc_matrix/
raw_feature_bc_matrix/

# Large data folders
data/raw/
data/processed/
results/objects/

# Temporary files
results/tmp/
figures/tmp/
```[span_1](start_span)[span_1](end_span)

---

### 文件 3：`scripts` 文件夹里新建 `01_create_seurat_object.R`
右键左侧 `scripts` 文件夹 → **新建文件** → 命名为 `01_create_seurat_object.R`，粘入：

```r
# 01_create_seurat_object.R
# Purpose:
#   Load 10X Genomics scRNA-seq data and create a Seurat object.
#
# Input:
#   data/raw/filtered_feature_bc_matrix/
#
# Output:
#   results/objects/01_raw_seurat_object.rds

library(Seurat)
library(dplyr)

# 1. Set input path
data_dir <- "data/raw/filtered_feature_bc_matrix"

# 2. Read 10X matrix
counts <- Read10X(data.dir = data_dir)

# 3. Create Seurat object
seu <- CreateSeuratObject(
  counts = counts,
  project = "scRNAseq_system_immunology_demo",
  min.cells = 3,
  min.features = 200
)

# 4. Calculate mitochondrial gene percentage
# Human data usually use pattern = "^MT-"
# Mouse data usually use pattern = "^mt-"
seu[["percent.mt"]] <- PercentageFeatureSet(
  seu,
  pattern = "^MT-"
)

# 5. Save raw Seurat object
saveRDS(
  seu,
  file = "results/objects/01_raw_seurat_object.rds"
)
```[span_2](start_span)[span_2](end_span)

---

### 文件 4：`scripts` 文件夹里新建 `02_qc_cluster_marker.R`
同样右键 `scripts` 文件夹 → **新建文件** → 命名为 `02_qc_cluster_marker.R`，粘入：

```r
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
```[span_3](start_span)[span_3](end_span)

---

### 文件 5：`docs` 文件夹里新建 `analysis_notes.md`
右键左侧 `docs` 文件夹 → **新建文件** → 命名为 `analysis_notes.md`，粘入（项目名称已填写为 `2026101409`）：

```markdown
# Analysis notes

## Project

scRNAseq-system-immunology-demo-2026101409

## Research field

Medical omics and systems immunology

## Data type

Single-cell RNA-seq

## Main software

- R
- Seurat
- dplyr
- ggplot2
- patchwork

## Input data

The input data should be stored locally in:

data/raw/filtered_feature_bc_matrix/

## QC parameters

min.cells = 3
min.features = 200
nFeature_RNA > 200
nFeature_RNA < 6000
percent.mt < 15

## Dimensional reduction and clustering parameters

Variable genes = 3000
PCA dimensions = 1:30
Resolution = 0.5
UMAP dimensions = 1:30

## Marker gene analysis

only.pos = TRUE
min.pct = 0.25
logfc.threshold = 0.25

## Notes

These parameters should be adjusted according to species, tissue source, sequencing depth and biological question.

For human data, mitochondrial genes usually start with MT-.

For mouse data, mitochondrial genes usually start with mt-.
```[span_4](start_span)[span_4](end_span)

---

*验证是否成功：* 在 VS Code 底部终端里输入 `tree /f` 回车，看到下面这些文件都在对应位置（而且所有编辑标签页上都没有未保存的小白点），就彻底搞定这一步啦：
* 根目录：`.gitignore`、`README.md`
* `docs/`：`analysis_notes.md`
* `scripts/`：`01_create_seurat_object.R`、`02_qc_cluster_marker.R`[span_5](start_span)[span_5](end_span)

http://googleusercontent.com/lmdx_content/fobpiDcNggqaRgaHceQTLboiGUpPSLZYEeGgYRGQIiUXjdYYKIjfQSLInlyoHZPhkOHYftvFAIuvLemOhkeceZLPSCeJstOQPxXCYFxrAXhyyQKDTswXLbikGKhslFThhGohAoefENiOgLkdbrCdbPRcCSLBVISuTleshtFWIhioyyedspWUMiDMwTbFEjfOEYSuhGEFIUEkOOIepRXTRYDilPaXbVYzHhReWGjVublfswMBqNXWOEWoQsiUIhSkN1454097