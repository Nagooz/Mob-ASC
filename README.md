# Mob-ASC

## Overview

This repository contains the bioinformatics workflows and custom scripts used to investigate the mobilization of adipose-derived stromal cells (ASCs) in response to skeletal muscle injury. This study aims to identify the ASC subpopulations that migrate to injured muscle, characterize their activation mechanisms and transcriptional dynamics, and investigate their fate and potential contribution to muscle regeneration.

To address these questions, we combined single-cell RNA sequencing with targeted KikGR transcript detection, differential gene expression, functional enrichment, trajectory inference, RNA velocity, gene regulatory network reconstruction, and machine learning. These approaches were used to characterize mobilizable ASCs (Mob-ASCs) and identify their transcriptional signature within fibro-adipogenic progenitors (FAPs). Publicly available single-cell datasets were further explored to investigate their potential differentiation trajectories during muscle regeneration.

## Repository structure

- **`01_QC_DEG/`** : Quality control, preprocessing, integration, and visualization of ASC and FAP scRNA-seq data from both sequencing experiments, including differential gene expression analysis (DEG), UMAP visualization and Gene Ontology (GO) enrichment analysis.

- **`02_KikGR_cell_identification/`** : Identification of KikGR-positive cells, integration of KikGR status into Seurat objects and characterization of their distribution across cell subpopulations.

- **`03_trajectory/`** : Cell trajectory inference to investigate ASC transcriptional dynamics in response to muscle injury and explore the dynamic relationships between ASC and FAP subpopulations.

- **`04_GRN/`** : Gene regulatory network reconstruction using pySCENIC to investigate the regulatory mechanisms underlying ASC activation after muscle injury.

- **`05_ASC_signature/`** : Identification of a KikGR-informed transcriptional signature of migratory ASCs using logistic regression, prediction of ASC-like cells within the FAP compartment and projection onto independent reference trajectories to explore their potential fate during muscle regeneration.