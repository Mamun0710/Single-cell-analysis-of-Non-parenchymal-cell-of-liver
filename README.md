# Single-Cell Analysis of Non-Parenchymal Cells of the Human Liver

[![R](https://img.shields.io/badge/R-%3E%3D4.3.0-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Seurat](https://img.shields.io/badge/Seurat-v5-2E8B57)](https://satijalab.org/seurat/)
[![Status](https://img.shields.io/badge/Stage-Phase%201%20Complete%20(QC%20%26%20Global%20Clustering)-orange)]()

A reproducible **R / Seurat** single-cell RNA sequencing (scRNA-seq) pipeline analyzing non-parenchymal and parenchymal cellular remodeling across healthy and cirrhotic human livers, with a downstream focus on **Liver Sinusoidal Endothelial Cell (LSEC)** and **Hepatic Stellate Cell (HSC) / Mesenchymal** crosstalk in the fibrotic vascular niche.

> **Current Repository Scope (Phase 1):** Covers raw 10X data ingestion, quality control (QC), cell filtering, `SCTransform` normalization, Harmony batch integration, multi-resolution global clustering, initial lineage marker screening, cell cycle scoring, global atlas visualizations (Figure 1), and compartment-level object subsetting.  
> **Upcoming Releases (Phase 2+):** High-resolution Endothelial and HSC subclustering, multi-atlas literature signature validation, contaminant/doublet pruning, MSigDB Hallmark & PROGENy pathway activity scoring, and CellChat ligand–receptor modeling will be pushed in subsequent updates.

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
6. [Generated Outputs](#6-generated-outputs)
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

```text
[10x Genomics Raw Matrices (6 Healthy HP + 4 Cirrhotic CP)]
                            │
                            ▼
    ┌───────────────────────────────────────────────┐
    │ 1. File Standardization & Seurat Merging      │
    │    - Auto-rename barcodes/features/matrix     │
    │    - min.cells = 3 per sample                 │
    └───────────────────────────────────────────────┘
                            │
                            ▼
    ┌───────────────────────────────────────────────┐
    │ 2. Quality Control & Filtering                │
    │    - Compute pMT, pHB, pRP                    │
    │    - Filter doublets & low-quality cells      │
    │    - Export SuppFig1A & SuppFig1B             │
    └───────────────────────────────────────────────┘
                            │
                            ▼
    ┌───────────────────────────────────────────────┐
    │ 3. SCTransform & Harmony Integration          │
    │    - Regress nCount_RNA & pMT (glmGamPoi)     │
    │    - RunPCA (50 PCs) + RunHarmony (orig.ident)│
    │    - UMAP & SNN Graph (Harmony dims 1:15)     │
    └───────────────────────────────────────────────┘
                            │
                            ▼
    ┌───────────────────────────────────────────────┐
    │ 4. Multi-Resolution Clustering & Annotation   │
    │    - Resolutions: 0.2, 0.3, 0.4, 0.5, 1, 2    │
    │    - Canonical liver lineage marker panel     │
    │    - Automated HP/CP condition mapping        │
    │    - Cell cycle scoring & Figure 1 exports    │
    └───────────────────────────────────────────────┘
                            │
                            ▼
    ┌───────────────────────────────────────────────┐
    │ 5. Compartment Subsetting (Checkpoint)        │
    │    - Isolate Endothelial, Mesenchyme/HSC,     │
    │      Cholangiocytes, and Hepatocytes          │
    └───────────────────────────────────────────────┘
                            │
                            ▼
    [Phase 2 - Upcoming: Subclustering ──► Multi-Atlas Validation ──► PROGENy ──► CellChat]
