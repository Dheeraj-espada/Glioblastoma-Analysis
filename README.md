# 🧬 Glioblastoma Tumor Microenvironment: A Single-Cell Analysis

## 📌 Project Overview
As part of my Bioinformatics Capstone, I explored the complex immune landscape of **Glioblastoma Multiforme (GBM)**. GBM is an aggressive brain cancer known for its immunosuppressive environment, which often renders immunotherapies ineffective.

**My Goal:** To use single-cell RNA-seq (scRNA-seq) to uncover *why* the immune system fails to clear the tumor. Specifically, I focused on modeling the differentiation of T-cells to identify signatures of **T-cell exhaustion**.

## 🔬 Data Source
* **Dataset:** Human Glioblastoma Multiforme: 3’v3 Whole Transcriptome Analysis.
* **Source:** [10x Genomics Public Datasets](https://www.10xgenomics.com/datasets/human-glioblastoma-multiforme-3-v-3-whole-transcriptome-analysis-3-standard-1-1-0).
* **Sample:** Cryopreserved human tumor tissue, dissociated into single cells.

---

## ⚙️ My Analysis Pipeline
I implemented a complete end-to-end workflow using **R**, **Seurat v5**, and **Monocle3**.

### 1. Quality Control & Preprocessing
Data quality is critical in cancer samples due to high levels of necrosis (cell death).
* **Filtering:** I removed low-quality cells (<200 genes detected) to eliminate empty droplets.
* **Mitochondrial Cutoff:** I set a strict threshold of **<20% mitochondrial reads**. While standard PBMC analysis uses 5%, tumor biopsies are biologically stressed; a 20% cutoff allowed me to retain viable tumor cells while removing dead ones.
* **Normalization:** Applied LogNormalization and identified the top 2,000 highly variable features for analysis.

![QC Plot](qc_plot.png)
*Fig 1: Distribution of mitochondrial reads. The red line indicates my 20% quality cutoff.*

### 2. Dimensionality Reduction & Clustering
* I scaled the data (linear transformation) and ran **PCA** to reduce dimensionality.
* Using the top 15 Principal Components (PCs), I performed graph-based clustering (Louvain algorithm, resolution 0.5) and visualized the result using **UMAP**.

### 3. Cell Type Annotation
I identified 14 distinct clusters. Instead of relying on automated tools, I manually verified cell identities using canonical marker genes:
* **Tumor/Glial Cells:** *GFAP, EGFR*
* **Macrophages/Microglia:** *CD14, C1QA*
* **T-Cells:** *CD3D, PTPRC (CD45)*
* **Oligodendrocytes:** *MOBP*

![Annotated UMAP](umap_annotated.jpg)
*Fig 2: The annotated tumor landscape. The majority of the sample consists of Tumor cells (Pink), with a significant Macrophage infiltration (Green) and a smaller T-Cell population (Purple).*

![Heatmap](heatmap.png)
*Fig 3: Heatmap validation. Each column is a cluster; yellow indicates high expression of cluster-specific marker genes.*

---

## 🕵️‍♂️ Deep Dive: T-Cell Exhaustion
The most interesting finding came from subsetting the T-cell population. I re-clustered these cells to look for functional differences.

### Subtype Identification
I found two distinct T-cell states:
1.  **Cluster 0 (Naive/Memory):** High expression of *CCR7* (homing marker).
2.  **Cluster 1 (Exhausted):** High expression of *PDCD1* (PD-1) and *CTLA4* (Checkpoints).

![T-Cell Subtypes](t_cell_subtypes.png)
*Fig 4: Sub-clustering reveals that a large portion of the infiltrating T-cells are expressing exhaustion markers (Cluster 1).*

### Trajectory Inference (Monocle3)
To prove these weren't just unrelated groups, I performed **Pseudotime Analysis**. I set the *CCR7+* Naive cells as the "root" (start point). Monocle3 constructed a single continuous lineage ending at the *PDCD1+* cluster.

**Conclusion:** The infiltrating T-cells are not statically "stuck"; they are actively differentiating into a dysfunctional, exhausted state driven by the tumor environment.

![Trajectory](trajectory.png)
*Fig 5: The exhaustion timeline. Cells evolve from the Naive state (Dark Purple) towards the Exhausted state (Yellow).*

---

## 🛠️ Tech Stack
* **Language:** R
* **Core Libraries:** `Seurat`, `Monocle3`, `SeuratWrappers`
* **Visualization:** `ggplot2`, `patchwork`
* **Version Control:** Git & GitHub

## 🚀 Future Directions
If I had more time or data, I would:
1.  **Ligand-Receptor Analysis:** Use CellChat or NicheNet to identify *which* tumor signals are triggering the T-cell exhaustion (e.g., PD-L1 expression on tumor cells).
2.  **Integration:** Compare this GBM dataset with healthy brain tissue to find tumor-specific macrophages.
3.  **Variant Calling:** Explore if specific tumor mutations correlate with higher immune infiltration.

---

## 📂 How to Run This Code
1.  **Clone the repo:**
    ```bash
    git clone [https://github.com/YOUR_USERNAME/Glioblastoma-Analysis.git](https://github.com/YOUR_USERNAME/Glioblastoma-Analysis.git)
    ```
2.  **Download Data:** Get the "Filtered Feature Matrix" from the link in the Data Source section.
3.  **Run the Script:**
    ```r
    source("capstone_analysis.R")
    ```
