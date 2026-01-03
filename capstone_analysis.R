# ==========================================
# Capstone Project: Glioblastoma TME Analysis
# Description: Single-cell analysis of Tumor Microenvironment
#              and T-Cell Exhaustion Trajectory.
# ==========================================

# --- 1. SETUP & LIBRARIES ---
library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(SeuratWrappers)
library(monocle3)

# --- 2. LOAD DATA ---
# Point to the specific 10x output folder
# Note: Ensure you have extracted the .tar.gz file first!
data_dir <- "~/Capstone_Project/data/filtered_feature_bc_matrix/"
gbm.data <- Read10X(data.dir = data_dir)

# Create Seurat Object
gbm <- CreateSeuratObject(counts = gbm.data, project = "Glioblastoma_TME", min.cells = 3, min.features = 200)

# --- 3. QUALITY CONTROL (QC) ---
# Calculate Mitochondrial %
gbm[["percent.mt"]] <- PercentageFeatureSet(gbm, pattern = "^MT-")

# Filter: Keep cells with >200 genes and <20% mitochondrial reads (Cancer specific cutoff)
gbm <- subset(gbm, subset = nFeature_RNA > 200 & percent.mt < 20)

# --- 4. CLUSTERING & VISUALIZATION ---
# Standard Seurat Pipeline
gbm <- NormalizeData(gbm)
gbm <- FindVariableFeatures(gbm, selection.method = "vst", nfeatures = 2000)
gbm <- ScaleData(gbm)
gbm <- RunPCA(gbm, features = VariableFeatures(object = gbm))
gbm <- FindNeighbors(gbm, dims = 1:15)
gbm <- FindClusters(gbm, resolution = 0.5)
gbm <- RunUMAP(gbm, dims = 1:15)

# --- 5. ANNOTATION ---
# Assigning cell types based on markers (CD45, CD3D, CD14, GFAP)
# Note: These cluster IDs match the specific run performed in the analysis
new.cluster.ids <- c("Tumor", "Macrophage", "Tumor", "Tumor",
                     "Oligodendrocyte", "Macrophage", "Oligodendrocyte",
                     "Tumor", "Tumor", "Macrophage", "Tumor",
                     "Tumor", "T-Cells", "Tumor")
names(new.cluster.ids) <- levels(gbm)
gbm <- RenameIdents(gbm, new.cluster.ids)

# Plot Annotated UMAP
DimPlot(gbm, reduction = "umap", label = TRUE, pt.size = 0.5) +
  ggtitle("Glioblastoma Landscape: Tumor vs Immune")

# --- 6. T-CELL SUB-ANALYSIS ---
# Subset only the T-Cells
t_cells <- subset(gbm, idents = "T-Cells")

# Re-process the subset
t_cells <- NormalizeData(t_cells)
t_cells <- FindVariableFeatures(t_cells, selection.method = "vst", nfeatures = 2000)
t_cells <- ScaleData(t_cells)
t_cells <- RunPCA(t_cells)
t_cells <- FindNeighbors(t_cells, dims = 1:10)
t_cells <- FindClusters(t_cells, resolution = 0.5)
t_cells <- RunUMAP(t_cells, dims = 1:10)

# Plot T-Cell Subtypes
DimPlot(t_cells, reduction = "umap", label = TRUE) + ggtitle("T-Cell Subtypes")

# Check Exhaustion Markers
FeaturePlot(t_cells, features = c("CD8A", "CCR7", "PDCD1", "CTLA4"), ncol = 2)

# --- 7. TRAJECTORY ANALYSIS (MONOCLE3) ---
# Convert Seurat object to Monocle3
cds <- as.cell_data_set(t_cells)

# Fix Partitions (Technical requirement)
fData(cds)$gene_short_name <- rownames(fData(cds))
reacreate.partition <- c(rep(1, length(cds@colData@rownames)))
names(reacreate.partition) <- cds@colData@rownames
reacreate.partition <- as.factor(reacreate.partition)
cds@clusters$UMAP$partitions <- reacreate.partition
cds@clusters$UMAP$clusters <- t_cells@active.ident

# Learn the Trajectory
cds <- learn_graph(cds, use_partition = FALSE)

# Define Start Point (Naive Cluster 0)
root_cell <- which(colData(cds)[, "ident"] == "0")[1]
root_cell_id <- rownames(colData(cds))[root_cell]

# Order Cells by Pseudotime
cds <- order_cells(cds, root_cells = root_cell_id)

# Final Plot: Naive -> Exhausted Trajectory
plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups = FALSE,
           label_leaves = FALSE,
           label_branch_points = FALSE,
           graph_label_size = 1.5) +
  ggtitle("T-Cell Differentiation: From Naive to Exhausted")
