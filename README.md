# Automated-ScRNAseq-Analysis-Interactive-3D-Visualization-GSE115189-In-R-Studio
Automated ScRNAseq Analysis Interactive 3D Visualization GSE115189 In R Studio
# Automated ScRNA-seq Analysis & Interactive 3D Visualization (GSE115189)

## 🧬 Project Overview
This repository contains a fully automated **End-to-End Single-Cell RNA Sequencing (scRNA-seq) Analysis Pipeline** written in R. 

The pipeline is designed to analyze **Human Peripheral Blood Mononuclear Cells (PBMCs)**. It features an automated data fetch system that downloads raw data directly from the **NCBI Gene Expression Omnibus (GEO)**, handles complex HDF5 file formats, performs unsupervised clustering, and generates publication-ready static figures alongside highly interactive 2D and 3D HTML visualizations.

**Target Dataset:** [GSE115189](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115189) (Single cell profiling of PBMCs from healthy human donor).

## 🚀 Key Features
* **Automated Data Acquisition:** Automatically downloads, extracts, and cleans up raw data from NCBI GEO.
* **HDF5 Support:** Specifically engineered to handle 10x Genomics data in `.h5` format using `hdf5r`.
* **Robust Quality Control:** Automated filtering of low-quality cells based on mitochondrial percentage and feature counts.
* **Interactive Visualization:** Generates zoomable, interactive HTML widgets (using `plotly`) for clustering, gene expression, and a **rotatable 3D UMAP cube**.
* **Biological Annotation:** Automatically maps cluster IDs to known biological cell types (e.g., T-Cells, B-Cells, Monocytes).

## 📊 Dataset Information
* **Accession:** GSE115189
* **Organism:** *Homo sapiens*
* **Tissue:** Peripheral Blood Mononuclear Cells (PBMCs)
* **Platform:** Illumina HiSeq 2500 / 10x Genomics Chromium
* **Citation:** Freytag S, Tian L, Lönnstedt I, Ng M et al. *F1000Res* 2018;7:1297. PMID: 30228881

## 🛠️ Prerequisites & Dependencies
To run this pipeline, you need **R** and **RStudio** installed. The script automatically checks for and installs the critical `hdf5r` package if missing.

**Required R Libraries:**
* `Seurat` (Core analysis)
* `dplyr` (Data manipulation)
* `patchwork` (Plot arrangement)
* `ggplot2` (Static visualization)
* `plotly` (Interactive visualization)
* `htmlwidgets` (Saving HTML output)
* `hdf5r` (Reading .h5 files)

## 📥 Installation & Usage

1.  **Clone the Repository:**
    ```bash
    git clone [https://github.com/your-username/your-repo-name.git](https://github.com/your-username/your-repo-name.git)
    ```
2.  **Open the Script:**
    Open the `.R` file in RStudio.
3.  **Set Directory (Optional):**
    The script defaults to `D:/DOWNLOADS`. You can change the `work_dir` variable at the top of the script to your preferred path.
4.  **Run:**
    Execute the entire script. It will automatically download the data (if not present) and run the full pipeline.

## 📂 Output Files
The pipeline saves all results directly to the working directory.

| File Type | Filename | Description |
| :--- | :--- | :--- |
| **Images (PNG)** | `01_QC_Violin.png` | Quality control metrics (nFeature, nCount, %MT). |
| | `03_UMAP_Clusters_Static.png` | Unlabeled UMAP clustering (2D). |
| | `08_Heatmap_Top10.png` | Heatmap of top 10 marker genes per cluster. |
| | `09_Final_Annotated_UMAP.png` | **Final publication figure** with biological labels. |
| **Interactive (HTML)** | `04_Interactive_UMAP.html` | Zoomable 2D UMAP of clusters. |
| | `05_Interactive_Gene_MS4A1.html` | Interactive feature plot for B-Cell marker. |
| | `05b_Interactive_DotPlot.html` | Dot plot showing expression of key markers. |
| | `05c_Interactive_VlnPlot.html` | Interactive violin plots for specific genes. |
| | `06_Interactive_3D_UMAP.html` | **Interactive 3D UMAP Cube** (Rotatable). |
| **Data** | `07_Cluster_Markers.csv` | Full table of differentially expressed genes. |
| | `GSE115189_annotated_final.rds` | The complete processed Seurat object. |

## 🔬 Biological Interpretation
The analysis identifies 9 distinct cell populations based on canonical marker expression. The script automatically applies these annotations:

| Cluster Label | Cell Type | Key Markers |
| :--- | :--- | :--- |
| **Naive CD4 T** | Naive T Cells | *IL7R, CCR7* |
| **Memory CD4 T** | Memory T Cells | *IL7R, S100A4* |
| **CD14+ Mono** | Monocytes | *CD14, LYZ* |
| **B** | B Cells | *MS4A1 (CD20)* |
| **CD8 T** | Cytotoxic T Cells | *CD8A* |
| **FCGR3A+ Mono** | Non-classical Monocytes | *FCGR3A, MS4A7* |
| **NK** | Natural Killer Cells | *GNLY, NKG7* |
| **DC** | Dendritic Cells | *FCER1A, CST3* |
| **Platelet** | Platelets | *PPBP* |

## 📜 License
This project is open-source. Please cite the original data authors (Freytag et al.) when using the dataset.
