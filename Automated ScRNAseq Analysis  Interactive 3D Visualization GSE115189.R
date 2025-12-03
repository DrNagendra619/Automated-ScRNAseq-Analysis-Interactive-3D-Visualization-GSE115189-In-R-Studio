# ==============================================================================
# FINAL END-TO-END R SCRIPT: Single-Cell Analysis
# ==============================================================================
# 
# PROJECT TITLE: Single cell profiling of peripheral blood mononuclear cells from healthy human donor
# SOURCE ACCESSION: GSE115189 (NCBI GEO)
# CITATION: Freytag S, Tian L, Lönnstedt I, Ng M et al. F1000Res 2018;7:1297. PMID: 30228881
# 
# ==============================================================================

# 1. ENVIRONMENT SETUP
# ------------------------------------------------------------------------------
# Define the project directory where all files will be saved
work_dir <- "D:/DOWNLOADS"

# Create and set the working directory
if (!dir.exists(work_dir)) {
  dir.create(work_dir, recursive = TRUE)
}
setwd(work_dir)
print(paste("Analysis running in:", getwd()))

# Load required libraries (Installs hdf5r for the .h5 file if missing)
if (!requireNamespace("hdf5r", quietly = TRUE)) install.packages("hdf5r")
library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(plotly)
library(htmlwidgets)
library(hdf5r)

# 2. DATA LOAD & IMPORT (GSE115189 AUTOMATED FETCH & H5 FIX)
# ------------------------------------------------------------------------------
print("--- 2. Automated Data Fetch: GSE115189 ---")
GEO_URL <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE115189&format=file"
local_tar_file <- file.path(work_dir, "GSE115189_RAW.tar")
data_extract_path <- file.path(work_dir, "GSE115189_RAW") 
h5_file_path <- file.path(data_extract_path, "GSM3169075_filtered_gene_bc_matrices_h5.h5")

# Check and Download Logic
if (!file.exists(h5_file_path)) {
  print("Data not found. Starting automatic download from NCBI GEO...")
  tryCatch({
    download.file(GEO_URL, destfile = local_tar_file, mode = "wb")
    untar(local_tar_file, exdir = data_extract_path)
    if(file.exists(local_tar_file)) file.remove(local_tar_file)
  }, error = function(e) {
    stop(paste("Failed to download or extract GEO data:", e$message))
  })
}

# Use Read10X_h5 for the HDF5 file (The crucial fix)
pbmc.data <- Read10X_h5(filename = h5_file_path)

# Create Seurat Object
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "GSE115189", min.cells = 3, min.features = 200)

# 3. QUALITY CONTROL (QC) & FILTERING
# ------------------------------------------------------------------------------
print("--- 3. Quality Control ---")
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

# Save Static QC Plot (PNG)
vln_plot_qc <- VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("01_QC_Violin.png", vln_plot_qc, width = 10, height = 6)

# Filter low quality cells
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

# 4. ANALYSIS & CLUSTERING
# ------------------------------------------------------------------------------
print("--- 4. Analysis Pipeline ---")
pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
pbmc <- ScaleData(pbmc)
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))

# Cluster Cells and Run 2D UMAP
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:10)

# Save Static UMAP (PNG)
umap_static <- DimPlot(pbmc, reduction = "umap", label = TRUE) + ggtitle("GSE115189 Clusters (Unlabeled)")
ggsave("03_UMAP_Clusters_Static.png", umap_static, width = 8, height = 6)

# 5. INTERACTIVE VISUALIZATION (HTML)
# ------------------------------------------------------------------------------
print("--- 5. Generating Interactive Plots (HTML) ---")
features_for_dotplot <- c("CD14", "LYZ", "MS4A1", "CD3E", "CD8A", "GNLY", "PPBP")

# A. Interactive 2D Clusters (HTML)
interactive_umap <- ggplotly(umap_static)
saveWidget(interactive_umap, file = file.path(work_dir, "04_Interactive_UMAP.html"))

# B. Interactive Gene Expression (HTML)
gene_plot <- FeaturePlot(pbmc, features = "MS4A1") + ggtitle("MS4A1 Expression (B-Cells)")
interactive_gene <- ggplotly(gene_plot)
saveWidget(interactive_gene, file = file.path(work_dir, "05_Interactive_Gene_MS4A1.html"))

# C. Interactive Dot Plot (HTML)
dot_plot_static <- DotPlot(pbmc, features = features_for_dotplot) + RotatedAxis()
interactive_dotplot <- ggplotly(dot_plot_static)
saveWidget(interactive_dotplot, file = file.path(work_dir, "05b_Interactive_DotPlot.html"))

# D. Interactive Violin Plot (HTML)
vln_plot_static <- VlnPlot(pbmc, features = features_for_dotplot[1:3], ncol = 3)
interactive_vlnplot <- ggplotly(vln_plot_static)
saveWidget(interactive_vlnplot, file = file.path(work_dir, "05c_Interactive_VlnPlot.html"))

# E. Interactive 3D Cube (HTML)
pbmc <- RunUMAP(pbmc, dims = 1:10, n.components = 3L, reduction.name = "umap3d")
umap_3d_data <- FetchData(pbmc, vars = c("umap3d_1", "umap3d_2", "umap3d_3", "seurat_clusters"))
plot_3d <- plot_ly(data = umap_3d_data, x = ~umap3d_1, y = ~umap3d_2, z = ~umap3d_3, 
                   color = ~seurat_clusters, colors = "Set1", type = "scatter3d", mode = "markers")
saveWidget(plot_3d, file = file.path(work_dir, "06_Interactive_3D_UMAP.html"))

# 6. MARKER DETECTION AND ANNOTATION (Polishing Script)
# ------------------------------------------------------------------------------
print("--- 6. Final Annotation ---")
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(pbmc.markers, file = file.path(work_dir, "07_Cluster_Markers.csv"))

# Apply Annotation (Biological Interpretation)
new.cluster.ids <- c("Naive CD4 T", "Memory CD4 T", "CD14+ Mono", "B", "CD8 T", "FCGR3A+ Mono", "NK", "DC", "Platelet")
names(new.cluster.ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new.cluster.ids)

# Save Final Annotated Plot (PNG)
final_plot <- DimPlot(pbmc, reduction = "umap", label = TRUE, pt.size = 0.5) + ggtitle("GSE115189 Annotated")
ggsave("09_Final_Annotated_UMAP.png", final_plot, width = 10, height = 7)

# 7. FINAL SAVE
# ------------------------------------------------------------------------------
print("--- 7. Saving Final Project State ---")
saveRDS(pbmc, file = file.path(work_dir, "GSE115189_annotated_final.rds"))

print("==================================================================")
print("SUCCESS! Analysis complete.")
print("==================================================================")
