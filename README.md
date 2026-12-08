# Single-Cell Analysis of Non-Parenchymal Cells of the Human Liver
[![R](https://img.shields.io/badge/R-%3E%3D4.3.0-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Seurat](https://img.shields.io/badge/Seurat-v5-2E8B57)](https://satijalab.org/seurat/)
![Status](https://img.shields.io/badge/Stage-Phase%201%20Complete%20%28QC%20%26%20Global%20Clustering%29-orange)

A reproducible **R / Seurat (v5)** single-cell RNA sequencing (scRNA-seq) pipeline analyzing non-parenchymal and parenchymal cellular remodeling across healthy and cirrhotic human livers, with a downstream focus on **Liver Sinusoidal Endothelial Cell (LSEC)** and **Hepatic Stellate Cell (HSC) / Mesenchymal** crosstalk in the fibrotic vascular niche.

> **Current Repository Scope (Phase 1):** Covers raw 10X data ingestion, quality control (QC), cell filtering, `SCTransform` normalization, Harmony batch integration, multi-resolution global clustering, initial lineage marker screening, cell cycle scoring, global atlas visualizations (Figure 1), and compartment-level object subsetting.  
> **Upcoming Releases (Phase 2+):** High-resolution Endothelial and HSC subclustering, multi-atlas literature signature validation, contaminant/doublet pruning, MSigDB Hallmark & PROGENy pathway activity scoring, and CellChat ligand–receptor modeling will be pushed in subsequent commits.

---

## Table of Contents
1. [Biological Context & Dataset](#1-biological-context--dataset)
2. [Pipeline Architecture](#2-pipeline-architecture)
3. [Repository Structure](#3-repository-structure)
4. [Software & Package Requirements](#4-software--package-requirements)
5. [Detailed Methodology (Phase 1)](#5-detailed-methodology-phase-1)
   - [Step 1: 10X File Standardization & Object Merging](#step-1-10x-file-standardization--object-merging)
   - [Step 2: Quality Control Metrics & Filtering](#step-2-quality-control-metrics--filtering)
   - [Step 3: Normalization & Memory-Efficient Variance Stabilization](#step-3-normalization--memory-efficient-variance-stabilization)
   - [Step 4: Dimensionality Reduction, Harmony Integration & Clustering](#step-4-dimensionality-reduction-harmony-integration--clustering)
   - [Step 5: Lineage Marker Screening & Automated Metadata Integration](#step-5-lineage-marker-screening--automated-metadata-integration)
   - [Step 6: Cell Cycle Scoring, Global Figures & Compartment Subsetting](#step-6-cell-cycle-scoring-global-figures--compartment-subsetting)
6. [Generated Outputs & Visual Gallery](#6-generated-outputs--visual-gallery)
7. [How to Run](#7-how-to-run)
8. [Roadmap (Planned Updates)](#8-roadmap-planned-updates)
9. [References](#9-references)

---

## 1. Biological Context & Dataset

Liver cirrhosis is driven by chronic hepatocellular injury and multicellular remodeling within the fibrotic niche—specifically involving capillarized sinusoidal endothelial cells, activated collagen-producing hepatic stellate cells (myofibroblasts), cholangiocytes, and infiltrating immune populations.

This pipeline analyzes a **10-sample human liver scRNA-seq cohort** derived from the Ramachandran et al. (*Nature*, 2019; GEO: `GSE136103`) human liver cirrhosis atlas:

| Condition | Sample IDs | Count | Prefix Convention |
| :--- | :--- | :---: | :--- |
| **Healthy Liver** | `HP1A`, `HP1B`, `HP2`, `HP3A`, `HP3B`, `HP4` | 6 | `^HP` |
| **Cirrhotic Liver** | `CP1A`, `CP1B`, `CP2`, `CP3` | 4 | `^CP` |

---

## 2. Pipeline Architecture

    [10x Genomics Raw Matrices (6 Healthy HP + 4 Cirrhotic CP)]
                                |
                                v
        +-----------------------------------------------+
        | 1. File Standardization & Seurat Merging      |
        |    - Auto-rename barcodes/features/matrix     |
        |    - min.cells = 3 per sample                 |
        +-----------------------------------------------+
                                |
                                v
        +-----------------------------------------------+
        | 2. Quality Control & Filtering                |
        |    - Compute pMT, pHB, pRP                    |
        |    - Filter doublets & low-quality cells      |
        |    - Export SuppFig1A & SuppFig1B             |
        +-----------------------------------------------+
                                |
                                v
        +-----------------------------------------------+
        | 3. SCTransform & Harmony Integration          |
        |    - Regress nCount_RNA & pMT (glmGamPoi)     |
        |    - RunPCA (50 PCs) + RunHarmony (orig.ident)|
        |    - UMAP & SNN Graph (Harmony dims 1:15)     |
        +-----------------------------------------------+
                                |
                                v
        +-----------------------------------------------+
        | 4. Multi-Resolution Clustering & Annotation   |
        |    - Resolutions: 0.2, 0.3, 0.4, 0.5, 1, 2    |
        |    - Canonical liver lineage marker panel     |
        |    - Automated HP/CP condition mapping        |
        |    - Cell cycle scoring & Figure 1 exports    |
        +-----------------------------------------------+
                                |
                                v
        +-----------------------------------------------+
        | 5. Compartment Subsetting (Checkpoint)        |
        |    - Isolate Endothelial, Mesenchyme/HSC,     |
        |      Cholangiocytes, and Hepatocytes          |
        +-----------------------------------------------+
                                |
                                v
        [Phase 2 - Upcoming: Subclustering -> Multi-Atlas Validation -> PROGENy -> CellChat]

---

## 3. Repository Structure

> **Note:** Raw 10X count matrices (`clean_data/`) and large serialized `.RDS` checkpoints (`seurat_objects/`) are excluded from GitHub due to file size limits. Create these directories locally before running the pipeline.

    ├── README.md
    ├── .Rhistory                                              # Phase 1 R console workflow log
    ├── 01_preprocessing_clustering.R                          # Clean Phase 1 R script
    ├── clean_data/                                            # [Local only] 10 sample folders (CP*/HP*)
    │   ├── CP1A/
    │   ├── ...
    │   └── HP4/
    ├── seurat_objects/                                        # [Local only] Saved .RDS checkpoints
    │   ├── all_unfiltered.RDS
    │   ├── all_SCTransform.RDS
    │   ├── integrated_clustered_checkpoint.RDS
    │   └── *_subset.RDS
    └── results/                                               # Exported QC, clustering, and Figure 1 plots
        ├── Fig1B_Condition.png
        ├── Fig1C_Patient.png
        ├── Fig1D_UMAP_CellTypes.png
        ├── Fig1D_Barplot.pdf
        ├── qc/
        │   ├── SuppFig1A_Unfiltered.png
        │   ├── SuppFig1A_Filtered.png
        │   ├── SuppFig1B.pdf
        │   ├── QC_UMAP_nFeature_RNA.png
        │   ├── QC_UMAP_nCount_RNA.png
        │   ├── QC_UMAP_pMT.png
        │   ├── QC_UMAP_pHB.png
        │   └── QC_UMAP_pRP.png
        └── clustering/
            ├── PCA_ElbowPlot.png
            ├── Cluster_UMAP_res0.4.png
            ├── Cluster_UMAP_res0.5.png
            └── Cluster_UMAP_res1.0.png

---

## 4. Software & Package Requirements

Tested on **R (≥ 4.3)** with **Seurat v5**. Required CRAN and Bioconductor packages:

* **Core Single-Cell & Integration:** `Seurat`, `sctransform`, `harmony`, `glmGamPoi` (Bioconductor)
* **Pathway & Downstream Analysis (pre-loaded for Phase 2):** `progeny` (Bioconductor)
* **Data Wrangling:** `dplyr`, `tidyr`, `tibble`, `magrittr`, `reshape2`, `stringr`, `readr`, `readxl`
* **Visualization:** `ggplot2`, `cowplot`, `viridis`
* **Graph & Spatial Dependencies:** `igraph`, `spatstat.geom`, `reticulate`

Install Bioconductor dependencies prior to running:

    if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(c("glmGamPoi", "progeny"))

---

## 5. Detailed Methodology (Phase 1)

### Step 1: 10X File Standardization & Object Merging
* Iterates across all 10 sample folders in `clean_data/` and standardizes CellRanger filenames to `barcodes.tsv.gz`, `features.tsv.gz`, and `matrix.mtx.gz` for compatibility with `Seurat::Read10X()`.
* Creates individual Seurat objects (`min.cells = 3`), merges all 10 patients into a single master object (`project = "LiverFibrosis"`), prefixes sample IDs onto cell barcodes (`add.cell.ids = samples`), and runs garbage collection (`gc()`) to preserve RAM.

### Step 2: Quality Control Metrics & Filtering
Three cell-level technical covariates are computed via `PercentageFeatureSet()`:
* **`pMT`**: Mitochondrial transcript percentage (`^MT-`) — indicator of stressed or lysed cells.
* **`pHB`**: Hemoglobin transcript percentage (`^HBA|^HBB`) — indicator of erythroid contamination.
* **`pRP`**: Ribosomal transcript percentage (`^RPS|^RPL`).

Cells are retained strictly within the following QC bounds:

| Metric | Lower Bound | Upper Bound | Purpose |
| :--- | :---: | :---: | :--- |
| `nFeature_RNA` (Genes/cell) | `> 500` | `< 10,000` | Remove empty droplets and potential multiplets |
| `nCount_RNA` (UMIs/cell) | `> 1,000` | `< 100,000` | Filter low-depth libraries and extreme outliers |
| `pMT` (% Mitochondrial) | `0%` | `< 30%` | Exclude damaged/apoptotic cells |
| `pHB` (% Hemoglobin) | `0%` | `< 5%` | Exclude red blood cell contamination |

Pre-filtering and post-filtering distributions are evaluated using a 12-panel diagnostic grid (`qc_std_plot`) exported at 300 DPI (`SuppFig1A_Unfiltered.png`, `SuppFig1A_Filtered.png`) alongside per-sample log-scaled violin plots (`SuppFig1B.pdf`).

### Step 3: Normalization & Memory-Efficient Variance Stabilization
* Runs `SCTransform()` using `glmGamPoi` acceleration with `conserve.memory = TRUE`, regressing out library depth (`nCount_RNA`) and mitochondrial load (`pMT`).
* Saves an intermediate checkpoint (`all_SCTransform.RDS`).

### Step 4: Dimensionality Reduction, Harmony Integration & Clustering
* **PCA:** Computes the top 50 principal components (`RunPCA()`) and inspects variance decay with `ElbowPlot()` (`PCA_ElbowPlot.png`).
* **Batch Correction:** Runs `RunHarmony(seu_obj, group.by.vars = "orig.ident")` to align shared cell populations across all 10 patient samples while preserving biological condition differences.
* **Graph & Embedding:** Builds the shared nearest-neighbor (SNN) graph (`FindNeighbors`) and UMAP projection (`RunUMAP`) using the top 15 Harmony embeddings (`reduction = "harmony", dims = 1:15`).
* **Resolution Sweep:** Evaluates clustering granularity across `resolution = c(0.2, 0.3, 0.4, 0.5, 1, 2)` and projects technical QC covariates onto the UMAP to confirm clusters are biologically driven rather than technical artifacts.
* Saves the integrated checkpoint (`integrated_clustered_checkpoint.RDS`).

### Step 5: Lineage Marker Screening & Automated Metadata Integration
Major hepatic compartments are evaluated across `SCT_snn_res.0.2` via `FeaturePlot()` and `DotPlot()` using a canonical liver marker panel:

| Compartment | Marker Genes Evaluated |
| :--- | :--- |
| **Hepatocytes** | `ALB`, `APOA1` |
| **Endothelium / LSECs** | `PECAM1`, `CDH5`, `CLEC4G` |
| **Cholangiocytes / Epithelial** | `KRT19`, `EPCAM` |
| **Mesenchyme / HSCs** | `COL1A1`, `ACTA2` |
| **Mononuclear Phagocytes / Macrophages** | `CD68` |
| **T / NK Lymphocytes** | `CD3D` |
| **B Cells** | `MS4A1` |

Patient clinical metadata (`condition`: `Healthy` vs. `Cirrhotic`) is derived programmatically from folder prefixes (`^HP` vs. `^CP`) and merged into cell metadata using `dplyr::left_join()`.

### Step 6: Cell Cycle Scoring, Global Figures & Compartment Subsetting
* **Cell Cycle Scoring:** Computes S-phase and G2M-phase scores via `CellCycleScoring(s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)` and calculates `CC.Diff = S.Score - G2M.Score`.
* **Global Atlas Plots (Figure 1):** Exports UMAP embeddings grouped by `condition`, `sample_id`, and `main_cell_type`, alongside a normalized stacked bar chart comparing cellular proportions across all 10 patient samples.
* **Compartment Subsetting:** Isolates individual lineage Seurat objects (`Endothelial`, `Mesenchyme_HSC`, `Cholangiocytes`, `Hepatocytes`) as `.RDS` checkpoints for Phase 2 subclustering.

---

## 6. Generated Outputs & Visual Gallery

| File | Description |
| :--- | :--- |
| `results/qc/SuppFig1A_Unfiltered.png` | 12-panel pre-filtering QC scatter and violin diagnostics |
| `results/qc/SuppFig1A_Filtered.png` | 12-panel post-filtering QC verification |
| `results/qc/SuppFig1B.pdf` | Per-sample log-scaled violin plots (`nFeature_RNA`, `nCount_RNA`, `pMT`) |
| `results/qc/QC_UMAP_*.png` | UMAP overlays of `nFeature_RNA`, `nCount_RNA`, `pMT`, `pHB`, and `pRP` |
| `results/clustering/PCA_ElbowPlot.png` | Principal component standard deviation curve (PC 1–50) |
| `results/clustering/Cluster_UMAP_res*.png` | Global clustering comparison across resolutions `0.4`, `0.5`, and `1.0` |
| `results/Fig1B_Condition.png` | Global Harmony-integrated UMAP colored by condition (`Healthy` vs. `Cirrhotic`) |
| `results/Fig1C_Patient.png` | Global UMAP colored by patient sample ID (`HP1A`–`CP3`) |
| `results/Fig1D_UMAP_CellTypes.png` | Global UMAP annotated by major cell compartments (`SCT_snn_res.0.2`) |
| `results/Fig1D_Barplot.pdf` | Per-patient relative cell-type abundance stacked bar chart |

### Quality Control & Filtering Diagnostics
| Pre-Filtering QC Grid (`SuppFig1A`) | Post-Filtering QC Grid (`SuppFig1A`) |
| :---: | :---: |
| <img width="4200" height="4200" alt="SuppFig1A_Unfiltered" src="https://github.com/user-attachments/assets/a05083df-0e59-441b-ac18-601d44d4a0ce" />
 | <img width="4200" height="4200" alt="SuppFig1A_Filtered" src="https://github.com/user-attachments/assets/5f664b75-8a64-498a-b10f-301514fa4d04" />
 |

*Per-sample pre-filtering violin plots (`nFeature_RNA`, `nCount_RNA`, `pMT`) are available in [SuppFig1B.pdf](
[SuppFig1B.pdf](https://github.com/user-attachments/files/36042542/SuppFig1B.pdf)
)*

### Technical QC Covariates Across UMAP
| `nFeature_RNA` | `nCount_RNA` | `pMT` | `pHB` | `pRP` |
| :---: | :---: | :---: | :---: | :---: |
| ![nFeature]<img width="861" height="512" alt="umap n feature rna" src="https://github.com/user-attachments/assets/acf832e6-aa8b-4932-ba19-1571140563f1" />
 | ![nCount]<img width="861" height="512" alt="n count rna umap" src="https://github.com/user-attachments/assets/db0a4882-5877-416e-bb8f-3b51c4c7c306" />
 | ![pMT]<img width="861" height="512" alt="pmt umap" src="https://github.com/user-attachments/assets/7c6a403d-5b91-4951-a435-67328536e3d5" />
 | ![pHB]<img width="861" height="512" alt="phb umap" src="https://github.com/user-attachments/assets/ab81cf66-1600-4f59-9c7c-e2a847943d85" />
 | ![pRP]<img width="861" height="512" alt="prp umap" src="https://github.com/user-attachments/assets/f0adadef-7a96-495c-9b6e-de9e425efe9c" />
 |

### Dimensionality Reduction & Clustering Granularity
| PCA ElbowPlot (PC 1–50) | Resolution 0.4 | Resolution 0.5 | Resolution 1.0 |
| :---: | :---: | :---: | :---: |
| ![ElbowPlot]<img width="861" height="512" alt="standard deviation" src="https://github.com/user-attachments/assets/369d7704-d099-4abd-8aa0-a297cf78ec6f" />
| ![Res 0.4]<img width="861" height="512" alt="resolution 0 4 umap" src="https://github.com/user-attachments/assets/497b85ea-5a07-4a2b-807f-2591d99b070d" />
 | ![Res 0.5]<img width="861" height="512" alt="resolution 0 5 umap" src="https://github.com/user-attachments/assets/ca14c9e2-2302-41c0-b779-c06acb3925cf" />
 | ![Res 1.0]<img width="861" height="512" alt="resolution 1  umap" src="https://github.com/user-attachments/assets/6c1ebb24-b919-4271-9bfe-c0926de4a709" />
 |

### Global Harmony-Integrated Atlas (Figure 1)
| Disease Condition (`Fig1B`) | Patient Integration (`Fig1C`) | Major Cell Compartments (`Fig1D`) |
| :---: | :---: | :---: |
| ![Condition UMAP]<img width="1771" height="1771" alt="Fig1B_Condition" src="https://github.com/user-attachments/assets/6fbcaa22-2f3b-4a75-a1cb-80cd8e847ad0" />
) | ![Patient UMAP]<img width="1771" height="1771" alt="Fig1C_Patient" src="https://github.com/user-attachments/assets/c67e72c3-4cfd-4eb5-8f75-f3a45ee355fb" />
 | ![Cell Types UMAP]<img width="1771" height="1771" alt="Fig1D_UMAP_CellTypes" src="https://github.com/user-attachments/assets/ac71ed58-6c98-4631-839e-c332bff65c68" />
 |

*Per-patient relative cell-type proportions are available in [Fig1D_Barplot.pdf][Fig1D_Barplot.pdf][Fig1D_Barplot.pdf](https://github.com/user-attachments/files/36043190/Fig1D_Barplot.pdf)
)
.*

---

## 7. How to Run

1. **Clone the repository** using `git clone https://github.com/Mamun0710/Single-cell-analysis-of-Non-parenchymal-cell-of-liver.git` and move into the project directory.
2. **Download the raw 10X matrices** from NCBI GEO (`GSE136103`) and place each patient's folder (`CP1A`, `CP1B`, `CP2`, `CP3`, `HP1A`, `HP1B`, `HP2`, `HP3A`, `HP3B`, `HP4`) inside `clean_data/`.
3. **Update directory paths** (`data_dir`, `results_dir`, `backup_dir`) to point to your local project folders.
4. **Run the Phase 1 workflow** sequentially in RStudio or via terminal (`Rscript 01_preprocessing_clustering.R`).

---

## 8. Roadmap (Planned Updates)

- [x] Raw 10X ingestion, QC diagnostics, and cell filtering
- [x] `SCTransform` normalization and Harmony cross-patient integration
- [x] Multi-resolution global clustering, cell cycle scoring, and Figure 1 generation
- [x] Initial compartment subsetting
- [ ] **Global Immune Lineage Refinement:** Separate `CD3D+` T/NK, `CD68+` macrophage, and `MS4A1+` B-cell clusters explicitly prior to final compartment export
- [ ] **Compartment Subclustering:** Independent PCA, UMAP, and clustering of Endothelial (LSECs vs. portal/arterial/scar-associated endothelial cells) and Mesenchymal/HSC (quiescent HSCs vs. activated myofibroblasts) subsets
- [ ] **Condition Enrichment Analysis:** Cirrhotic vs. Healthy proportion testing per subcluster
- [ ] **Multi-Atlas Reference Validation:** Manual curation of DEG signatures from primary liver scRNA-seq atlases, `AddModuleScore()` scoring, correlation heatmaps, and doublet/contaminant pruning
- [ ] **Functional & Pathway Inference:** MSigDB Hallmark module scoring and PROGENy signaling footprint analysis (TGF-β, VEGF, WNT, NF-κB, Hypoxia)
- [ ] **Cell–Cell Communication:** CellChat ligand–receptor modeling across the LSEC–HSC fibrotic vascular niche

---

## 9. References

1. **Dataset & Fibrotic Niche Biology:** Ramachandran, P., Dobie, R., Wilson-Kanamori, J. R., *et al.* Resolving the fibrotic niche of human liver cirrhosis at single-cell level. *Nature* **575**, 512–518 (2019). DOI: `10.1038/s41586-019-1631-3` | PMID: `31597160` | GEO: `GSE136103`.
2. **Seurat & SCTransform:** Hao, Y., Stuart, T., Kowalski, M. H., *et al.* Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* **42**, 293–304 (2024).
3. **Harmony Integration:** Korsunsky, I., Millard, N., Fan, J., *et al.* Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* **16**, 1289–1296 (2019).
