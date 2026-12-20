# Spatial Transcriptomics Analysis — Human Lung (10x Genomics Xenium)

## 1. Context

This project presents a complete analysis pipeline for subcellular-resolution spatial transcriptomics data generated with **10x Genomics Xenium** on human lung tissue. The goal is to characterize the cellular architecture of the tissue, identify major cell populations through biologically validated automated annotation, and further explore the heterogeneity of the stromal compartment (**fibroblasts / myofibroblasts**).

---

## 2. Data

* **Technology:** 10x Genomics Xenium (*in situ* imaging at single-cell resolution)
* **Tissue:** Human lung (1 sample)
* **Panel:** Targeted human lung panel (`Xenium_hLung_v1`, **289 expression genes**)
* **Raw dimensions:** **278,659 cells × 289 genes** (initial median of 58 transcripts and 30 detected genes per cell; 0.00% median decoding false-positive rate)
* **Post-QC dimensions:** **244,937 cells × 289 genes** (~87.9% of cells retained)

---

## 3. Methods

The pipeline follows the methodological recommendations of **Salas et al. (2025)** for Xenium data, complemented by platform-specific quality control and supervised cell-type annotation.

### Workflow Steps

1. **Data Loading (`load.py`):** Import raw Xenium outputs via `spatialdata_io.xenium()` and export the expression matrix and spatial coordinates as an `AnnData` object (`xenium_adata.h5ad`).
2. **Xenium-Specific Quality Control (QC):**
   * Filtering of debris and segmentation artifacts (`cell_area > 10 µm²`).
   * Diagnostics of Xenium negative controls (*control probes*, *control codewords*, *genomic controls*) and computation of the decoding false-positive rate.
   * Computation of spatial QC metrics: transcript density (`total_counts / cell_area`) and nucleus-to-cell area ratio (`nucleus_area / cell_area`).
   * Adaptive **MAD** (*Median Absolute Deviation*) filtering on a log scale:
     * `total_counts` ∈ [20; 1,926] (6 MAD)
     * `n_genes_by_counts` ∈ [10; 216.3] (5 MAD)
     * `cell_area` ∈ [14.3; 679.1] µm² (5 MAD)
     * `pct_false_positive_decoding` < 5%
3. **Preprocessing & Clustering (Salas et al., 2025):**
   * Per-cell normalization (`target_sum = 100`), followed by `log1p` transformation and z-score scaling (`scale`).
   * Dimensionality reduction via PCA (50 principal components) and k-nearest-neighbor graph construction (`n_neighbors = 16`).
   * Multi-resolution **Louvain** clustering (`0.1` to `0.5`) and **UMAP** embedding (`min_dist = 0.1`). Resolution **`0.3`** (22 clusters) was selected for downstream annotation.
   * Differential expression analysis (DEGs) using the Wilcoxon rank-sum test and dendrogram computation.
4. **Cell-Type Annotation (CellTypist + Marker Validation):**
   * Automated prediction using **CellTypist** (`Human_Lung_Atlas.pkl` model) on raw counts normalized to `1e4` + `log1p` (`layers["log1p_1e4"]`), with majority voting (`majority_voting=True`) over `louvain_0.3` clusters.
   * **Panel / model overlap:** 255 / 289 genes (88.2%).
   * **Validation & manual curation (`cell_type_curated`):** Systematic review of predictions using confidence scores, top-3 raw predictions per cluster, and a dotplot of canonical markers from the 10x panel metadata (`Xenium_hLung_v1_metadata.csv`).
5. **Targeted Sub-Clustering:**
   * Subsetting of the **Fibroblasts / Myofibroblasts** compartment (**28,225 cells**) and re-execution of the Salas et al. (2025) workflow (normalization, PCA, Louvain clustering `0.1` to `0.5`, UMAP, DEGs) to resolve stromal subpopulations.

---

## 4. Results Overview

> *Note: UMAP figures initially exported as `.pdf` in the notebooks can also be saved as `.png` in `figures/` for direct rendering on GitHub.*

### Quality Control & Spatial Metrics
![Xenium QC Metrics](figures/qc_metrics_xenium.png)
*Distribution of total counts, detected genes, cell areas, size/depth bias (transcript density), and spatial mapping of total transcript counts.*

### Global Clustering (UMAP, Resolution 0.3)
![Global Clustering UMAP](figures/xenium_res0.3.png)
*UMAP projection of the 244,937 post-QC cells, colored by the 22 Louvain clusters (resolution 0.3).*

### CellTypist Annotation Validation with Canonical Markers
![CellTypist Dotplot](figures/dotplot_celltypist_res0_3.png)
*Expression of canonical human lung panel markers (unscaled `log1p_1e4` layer) across CellTypist-predicted cell populations.*

### Fibroblast / Myofibroblast Sub-Clustering
![Fibroblasts UMAP](figures/xenium_fib_res_0_3_res0.5.png)
*UMAP projection of the Fibroblasts / Myofibroblasts subset (28,225 cells), highlighting internal heterogeneity within the stromal compartment.*

### Spatial Distribution of Fibroblast Subtypes
![Fibroblast Subtypes Spatial Distribution](figures/spatial_fibroblast_subtypes_res0.5.png)
*Spatial mapping of fibroblast subtypes (Louvain resolution 0.5) across the tissue section, highlighting their anatomical localization and spatial proximity to one another.*

### Neighborhood Enrichment with Epithelial / Tumor Cells
![Neighborhood Enrichment Z-scores](figures/spatial_nhood_enrichment_tumor_fibroblasts.png)
*Barplot of neighborhood enrichment Z-scores between fibroblast subtypes and epithelial/tumor cells, quantifying which stromal subpopulations are spatially enriched or depleted in the immediate tumor microenvironment.*

### Spatial Co-Occurrence with Epithelial / Tumor Cells
![Spatial Co-Occurrence](figures/spatial_co_occurrence_tumor_fibroblasts.png)
*Spatial co-occurrence probability of fibroblast subtypes relative to epithelial/tumor cells across increasing radial distances, capturing short- and long-range spatial organization.*

---

## 5. Limitations

* **Targeted gene panel (289 genes):** Although tailored to human lung tissue, the limited panel size restricts the resolution of rare cell subtypes or subtle transcriptional states (e.g., within fibroblasts or immune subpopulations) and precludes unbiased whole-transcriptome discovery.
* **Automated annotation:** CellTypist relies on an scRNA-seq reference atlas (`Human_Lung_Atlas.pkl`) whose expression distributions differ from targeted *in situ* data (88.2% gene overlap). Manual curation remains essential to resolve ambiguities (e.g., mixed clusters or under-resolved subtypes).
* **Single sample ($n = 1$):** The analysis is based on a single tissue section, which does not allow assessment of inter-individual variability or generalization of observed cell-type proportions.

---

## 6. Future Directions

* **Cross-platform comparison with Visium HD from the same tissue:** Integrate these Xenium results (subcellular resolution, 289-gene targeted panel) with **10x Genomics Visium HD** data from the same tissue (high-resolution spatial whole transcriptome) to:
  * validate cell-type annotations and fibroblast subtypes on an unbiased gene panel;
  * compare detection sensitivity and spatial expression profiles across both technologies;
  * transfer or impute the expression of genes absent from the Xenium panel.
* **Advanced spatial analyses:** Investigate tissue niches, neighborhood enrichment, and ligand–receptor interactions using `squidpy` on the curated cell populations.

---

## 7. Repository Structure & Environments

```text
├── data/
│   ├── raw/                  # Raw Xenium data
│   └── processed/            # Intermediate and final AnnData (.h5ad) objects
├── envs/
│   ├── conda_xenium.yml              # QC & CellTypist environment
│   └── conda_xenium_Salas2025.yml    # Salas et al. (2025) environment (xb, scanpy)
├── figures/                  # Generated figures (.png / .pdf)
├── notebooks/                # Analysis notebooks (QC, clustering, annotation, sub-clustering)
├── tables/                   # Panel metadata (Xenium_hLung_v1_metadata.csv)
└── load.py                   # Initial data loading script via spatialdata_io