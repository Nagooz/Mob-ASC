library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(ggrepel)
library(clustree)

#BiocManager::install("glmGamPoi")
library(glmGamPoi)
library(GenomeInfoDbData)

options(future.globals.maxSize = 40000 * 1024^2) #change the max size of global objects passed to an item

###
####---------------------------Setup Seurat Objects-----------------------------
###

ASC <- readRDS("R:/Margaux_Labrosse/THESE/GitHub/ASC_QC/240109_ASC_QC_noK_nodoublet_6clust.rds")
FAP <- readRDS("Q:/Margaux_Labrosse/THESE/GitHub/FAP_QC/240109_FAP_QC_nodoublets.rds")

#Merging the datasets
ASC_FAP <- merge(ASC, FAP)
ASC_FAP
table(ASC_FAP$orig.ident)

####____________________________________________________________________________
####-------------------------------Integration----------------------------------
####____________________________________________________________________________

ASC_FAP <- SplitObject(ASC_FAP, split.by = "condition")
ASC_FAP

#
for (i in 1:length(ASC_FAP)) {
  ASC_FAP[[i]] <- SCTransform(ASC_FAP[[i]], verbose = FALSE, vars.to.regress = "mitoRatio", vst.flavor = "v2")
}
features <- SelectIntegrationFeatures(object.list = ASC_FAP, nfeatures = 3000)
list <- PrepSCTIntegration(object.list = ASC_FAP, anchor.features = features, 
                           verbose = FALSE)
anchors <- FindIntegrationAnchors(object.list = list, normalization.method = "SCT", 
                                  anchor.features = features, verbose = FALSE)
ASC_FAP_integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT", 
                                            verbose = FALSE)




ASC_FAP_integrated <- RunPCA(ASC_FAP_integrated)
ASC_FAP_integrated <- RunUMAP(ASC_FAP_integrated, dims = 1:40,n.neighbors = 5L, min.dist = 0.3)

ASC_FAP_integrated <- FindNeighbors(ASC_FAP_integrated, reduction = "pca", dims = 1:40)
DefaultAssay(ASC_FAP_integrated) <-"integrated"
ASC_FAP_integrated<- FindClusters(ASC_FAP_integrated, resolution = 0.5)

plots <- DimPlot(ASC_FAP_integrated, reduction = "umap",group.by = c("orig.ident", "seurat_clusters"), label = TRUE, pt.size =1, order = T)
plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 3, byrow = TRUE, 
                                                                     override.aes = list(size = 3)))


####____________________________________________________________________________
####-----------------------Add info : cluster_condition-------------------------
####____________________________________________________________________________

ASC_FAP_integrated$cluster.cond <- paste(ASC_FAP_integrated$clusters_name, ASC_FAP_integrated$condition,
                                                 sep = "_")
table(ASC_FAP_integrated$cluster.cond)

####____________________________________________________________________________
####----------------------------Save ASC-FAP RDS--------------------------------
####____________________________________________________________________________

saveRDS(ASC_FAP_integrated, "Q:/Margaux_Labrosse/THESE/GitHub/ASC_FAP/240122_ASC_FAP_nodoublets_inte_CCA_Cd.rds")

################################################################################
####----------------------------Session info------------------------------------
################################################################################

devtools::session_info()

sessionInfo() %>% capture.output(file="R:/Margaux_Labrosse/THESE/GitHub/session_info_ASC_FAP.txt")

# ─ Session info ────────────────────────────────────────────────────────────────────────────────────────────
# setting  value
# version  R version 4.2.0 (2022-04-22 ucrt)
# os       Windows 10 x64 (build 19043)
# system   x86_64, mingw32
# ui       RStudio
# language (EN)
# collate  French_France.utf8
# ctype    French_France.utf8
# tz       Europe/Paris
# date     2024-01-22
# rstudio  2023.09.1+494 Desert Sunflower (desktop)
# pandoc   3.1.1 @ C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/ (via rmarkdown)
# 
# ─ Packages ────────────────────────────────────────────────────────────────────────────────────────────────
# ! package              * version   date (UTC) lib source
# abind                  1.4-5     2016-07-21 [1] CRAN (R 4.2.0)
# annotate               1.76.0    2022-11-03 [1] Bioconductor
# AnnotationDbi          1.60.2    2023-03-10 [1] Bioconductor
# ape                    5.7-1     2023-03-13 [1] CRAN (R 4.2.3)
# aplot                  0.2.2     2023-10-06 [1] CRAN (R 4.2.3)
# assertthat             0.2.1     2019-03-21 [1] CRAN (R 4.2.0)
# babelwhale             1.2.0     2023-07-14 [1] CRAN (R 4.2.3)
# backports              1.4.1     2021-12-13 [1] CRAN (R 4.2.0)
# bayestestR             0.13.1    2023-04-07 [1] CRAN (R 4.2.3)
# beachmat               2.14.2    2023-04-07 [1] Bioconductor
# beeswarm               0.4.0     2021-06-01 [1] CRAN (R 4.2.0)
# Biobase                2.56.0    2022-04-26 [1] Bioconductor
# BiocGenerics           0.44.0    2022-11-01 [1] Bioconductor
# BiocManager            1.30.22   2023-08-08 [1] CRAN (R 4.2.3)
# BiocNeighbors          1.16.0    2022-11-01 [1] Bioconductor
# BiocParallel           1.32.6    2023-03-17 [1] Bioconductor
# BiocSingular           1.14.0    2022-11-01 [1] Bioconductor
# Biostrings             2.66.0    2022-11-01 [1] Bioconductor
# bit                    4.0.5     2022-11-15 [1] CRAN (R 4.2.3)
# bit64                  4.0.5     2020-08-30 [1] CRAN (R 4.2.0)
# bitops                 1.0-7     2021-04-24 [1] CRAN (R 4.2.0)
# blob                   1.2.4     2023-03-17 [1] CRAN (R 4.2.3)
# bluster                1.8.0     2022-11-01 [1] Bioconductor
# broom                  1.0.5     2023-06-09 [1] CRAN (R 4.2.3)
# cachem                 1.0.6     2021-08-19 [1] CRAN (R 4.2.0)
# callr                  3.7.3     2022-11-02 [1] CRAN (R 4.2.3)
# car                    3.1-2     2023-03-30 [1] CRAN (R 4.2.3)
# carData                3.0-5     2022-01-06 [1] CRAN (R 4.2.1)
# carrier                0.1.1     2023-04-28 [1] CRAN (R 4.2.3)
# circlize               0.4.15    2022-05-10 [1] CRAN (R 4.2.0)
# cli                    3.6.1     2023-03-23 [1] CRAN (R 4.2.3)
# cluster                2.1.4     2022-08-22 [1] CRAN (R 4.2.3)
# clustree             * 0.5.0     2022-06-25 [1] CRAN (R 4.2.3)
# codetools              0.2-19    2023-02-01 [1] CRAN (R 4.2.2)
# colorspace             2.0-3     2022-02-21 [1] CRAN (R 4.2.0)
# correlation            0.8.4     2023-04-06 [1] CRAN (R 4.2.3)
# cowplot                1.1.1     2020-12-30 [1] CRAN (R 4.2.0)
# crayon                 1.5.2     2022-09-29 [1] CRAN (R 4.2.1)
# data.table             1.14.2    2021-09-27 [1] CRAN (R 4.2.0)
# datawizard             0.9.0     2023-09-15 [1] CRAN (R 4.2.3)
# DBI                    1.1.3     2022-06-18 [1] CRAN (R 4.2.1)
# decoupleR              2.7.1     2023-11-14 [1] Github (saezlab/decoupleR@c30d980)
# DelayedArray           0.22.0    2022-04-26 [1] Bioconductor
# DelayedMatrixStats     1.20.0    2022-11-01 [1] Bioconductor
# deldir                 1.0-6     2021-10-23 [1] CRAN (R 4.2.0)
# desc                   1.4.2     2022-09-08 [1] CRAN (R 4.2.1)
# devtools               2.4.5     2022-10-11 [1] CRAN (R 4.2.3)
# digest                 0.6.29    2021-12-01 [1] CRAN (R 4.2.0)
# dplyr                * 1.1.4     2023-11-17 [1] CRAN (R 4.2.3)
# dqrng                  0.3.0     2021-05-01 [1] CRAN (R 4.2.0)
# dynparam               1.0.2     2021-01-04 [1] CRAN (R 4.2.0)
# dynutils               1.0.11    2022-10-11 [1] CRAN (R 4.2.3)
# dynwrap                1.2.4     2023-07-19 [1] CRAN (R 4.2.3)
# edgeR                  3.40.2    2023-01-19 [1] Bioconductor
# ellipsis               0.3.2     2021-04-29 [1] CRAN (R 4.2.0)
# evaluate               0.23      2023-11-01 [1] CRAN (R 4.2.3)
# fansi                  1.0.3     2022-03-24 [1] CRAN (R 4.2.0)
# farver                 2.1.1     2022-07-06 [1] CRAN (R 4.2.1)
# fastmap                1.1.0     2021-01-25 [1] CRAN (R 4.2.0)
# fitdistrplus           1.1-11    2023-04-25 [1] CRAN (R 4.2.3)
# forcats              * 1.0.0     2023-01-29 [1] CRAN (R 4.2.3)
# fs                     1.5.2     2021-12-08 [1] CRAN (R 4.2.0)
# future                 1.33.0    2023-07-01 [1] CRAN (R 4.2.3)
# future.apply           1.11.0    2023-05-21 [1] CRAN (R 4.2.3)
# generics               0.1.3     2022-07-05 [1] CRAN (R 4.2.1)
# GenomeInfoDb           1.34.9    2023-02-02 [1] Bioconductor
# GenomeInfoDbData     * 1.2.8     2022-06-02 [1] Bioconductor
# GenomicRanges          1.48.0    2022-04-26 [1] Bioconductor
# ggbeeswarm             0.7.2     2023-04-29 [1] CRAN (R 4.2.3)
# ggforce                0.4.1     2022-10-04 [1] CRAN (R 4.2.3)
# ggfun                  0.1.3     2023-09-15 [1] CRAN (R 4.2.3)
# ggplot2              * 3.4.4     2023-10-12 [1] CRAN (R 4.2.3)
# ggplotify              0.1.2     2023-08-09 [1] CRAN (R 4.2.3)
# ggpubr               * 0.6.0     2023-02-10 [1] CRAN (R 4.2.3)
# ggraph               * 2.1.0     2022-10-09 [1] CRAN (R 4.2.3)
# ggrastr                1.0.2     2023-06-01 [1] CRAN (R 4.2.3)
# ggrepel              * 0.9.1     2021-01-15 [1] CRAN (R 4.2.0)
# ggridges               0.5.4     2022-09-26 [1] CRAN (R 4.2.2)
# ggsignif             * 0.6.4     2022-10-13 [1] CRAN (R 4.2.3)
# ggstatsplot            0.12.1    2023-09-20 [1] CRAN (R 4.2.3)
# ggtree                 3.6.2     2022-11-13 [1] Bioconductor
# glmGamPoi            * 1.8.0     2022-04-26 [1] Bioconductor
# GlobalOptions          0.1.2     2020-06-10 [1] CRAN (R 4.2.0)
# globals                0.16.2    2022-11-21 [1] CRAN (R 4.2.2)
# glue                   1.6.2     2022-02-24 [1] CRAN (R 4.2.0)
# goftest                1.2-3     2021-10-07 [1] CRAN (R 4.2.0)
# graph                  1.76.0    2022-11-01 [1] Bioconductor
# graphlayouts           0.8.4     2022-11-24 [1] CRAN (R 4.2.3)
# gridExtra              2.3       2017-09-09 [1] CRAN (R 4.2.0)
# gridGraphics           0.5-1     2020-12-13 [1] CRAN (R 4.2.0)
# GSEABase               1.60.0    2022-11-01 [1] Bioconductor
# GSVA                   1.46.0    2022-11-01 [1] Bioconductor
# gtable                 0.3.4     2023-08-21 [1] CRAN (R 4.2.3)
# HDF5Array              1.26.0    2022-11-01 [1] Bioconductor
# hms                    1.1.3     2023-03-21 [1] CRAN (R 4.2.3)
# htmltools              0.5.5     2023-03-23 [1] CRAN (R 4.2.3)
# htmlwidgets            1.6.2     2023-03-17 [1] CRAN (R 4.2.3)
# httpuv                 1.6.5     2022-01-05 [1] CRAN (R 4.2.0)
# httr                   1.4.7     2023-08-15 [1] CRAN (R 4.2.3)
# ica                    1.0-3     2022-07-08 [1] CRAN (R 4.2.1)
# igraph                 1.3.1     2022-04-20 [1] CRAN (R 4.2.0)
# insight                0.19.7    2023-11-26 [1] CRAN (R 4.2.3)
# intrinsicDimension     1.2.0     2019-06-07 [1] CRAN (R 4.2.3)
# IRanges                2.30.1    2022-08-25 [1] Bioconductor
# irlba                  2.3.5     2021-12-06 [1] CRAN (R 4.2.0)
# jsonlite               1.8.2     2022-10-02 [1] CRAN (R 4.2.1)
# KEGGREST               1.38.0    2022-11-01 [1] Bioconductor
# KernSmooth             2.23-21   2023-05-03 [1] CRAN (R 4.2.3)
# knitr                  1.45      2023-10-30 [1] CRAN (R 4.2.3)
# labeling               0.4.3     2023-08-29 [1] CRAN (R 4.2.3)
# later                  1.3.0     2021-08-18 [1] CRAN (R 4.2.0)
# lattice                0.21-8    2023-04-05 [1] CRAN (R 4.2.3)
# lazyeval               0.2.2     2019-03-15 [1] CRAN (R 4.2.0)
# leiden                 0.4.3     2022-09-10 [1] CRAN (R 4.2.2)
# lifecycle              1.0.4     2023-11-07 [1] CRAN (R 4.2.3)
# limma                  3.52.1    2022-05-15 [1] Bioconductor
# listenv                0.9.0     2022-12-16 [1] CRAN (R 4.2.3)
# lmtest                 0.9-40    2022-03-21 [1] CRAN (R 4.2.0)
# locfit                 1.5-9.7   2023-01-02 [1] CRAN (R 4.2.3)
# lubridate            * 1.9.2     2023-02-10 [1] CRAN (R 4.2.3)
# magrittr               2.0.3     2022-03-30 [1] CRAN (R 4.2.0)
# MASS                   7.3-60    2023-05-04 [1] CRAN (R 4.2.3)
# Matrix                 1.5-1     2022-09-13 [1] CRAN (R 4.2.1)
# MatrixGenerics         1.10.0    2022-11-01 [1] Bioconductor
# matrixStats            0.62.0    2022-04-19 [1] CRAN (R 4.2.0)
# memoise                2.0.1     2021-11-26 [1] CRAN (R 4.2.0)
# metapod                1.6.0     2022-11-01 [1] Bioconductor
# mime                   0.12      2021-09-28 [1] CRAN (R 4.2.0)
# miniUI                 0.1.1.1   2018-05-18 [1] CRAN (R 4.2.0)
# munsell                0.5.0     2018-06-12 [1] CRAN (R 4.2.0)
# nlme                   3.1-162   2023-01-31 [1] CRAN (R 4.2.3)
# paletteer              1.5.0     2022-10-19 [1] CRAN (R 4.2.3)
# parallelly             1.36.0    2023-05-26 [1] CRAN (R 4.2.3)
# parameters             0.21.3    2023-11-02 [1] CRAN (R 4.2.3)
# patchwork            * 1.1.2     2022-08-19 [1] CRAN (R 4.2.3)
# pbapply                1.7-2     2023-06-27 [1] CRAN (R 4.2.3)
# pheatmap               1.0.12    2019-01-04 [1] CRAN (R 4.2.0)
# pillar                 1.9.0     2023-03-22 [1] CRAN (R 4.2.3)
# pkgbuild               1.4.2     2023-06-26 [1] CRAN (R 4.2.3)
# pkgconfig              2.0.3     2019-09-22 [1] CRAN (R 4.2.0)
# pkgload                1.3.3     2023-09-22 [1] CRAN (R 4.2.3)
# plotly                 4.10.3    2023-10-21 [1] CRAN (R 4.2.3)
# plyr                   1.8.7     2022-03-24 [1] CRAN (R 4.2.0)
# png                    0.1-7     2013-12-03 [1] CRAN (R 4.2.0)
# Polychrome             1.5.1     2022-05-03 [1] CRAN (R 4.2.3)
# polyclip               1.10-0    2019-03-14 [1] CRAN (R 4.2.0)
# prettyunits            1.2.0     2023-09-24 [1] CRAN (R 4.2.3)
# processx               3.7.0     2022-07-07 [1] CRAN (R 4.2.1)
# profvis                0.3.7     2020-11-02 [1] CRAN (R 4.2.1)
# progressr              0.14.0    2023-08-10 [1] CRAN (R 4.2.3)
# promises               1.2.0.1   2021-02-11 [1] CRAN (R 4.2.0)
# proxyC                 0.3.3     2022-10-06 [1] CRAN (R 4.2.3)
# ps                     1.7.0     2022-04-23 [1] CRAN (R 4.2.0)
# purrr                * 1.0.2     2023-08-10 [1] CRAN (R 4.2.3)
# R6                     2.5.1     2021-08-19 [1] CRAN (R 4.2.0)
# RANN                   2.6.1     2019-01-08 [1] CRAN (R 4.2.0)
# RColorBrewer           1.1-3     2022-04-03 [1] CRAN (R 4.2.0)
# Rcpp                   1.0.10    2023-01-22 [1] CRAN (R 4.2.3)
# RcppAnnoy              0.0.19    2021-07-30 [1] CRAN (R 4.2.0)
# D RcppParallel           5.1.7     2023-02-27 [1] CRAN (R 4.2.3)
# RCurl                  1.98-1.12 2023-03-27 [1] CRAN (R 4.2.3)
# readr                * 2.1.4     2023-02-10 [1] CRAN (R 4.2.3)
# rematch2               2.1.2     2020-05-01 [1] CRAN (R 4.2.0)
# remotes                2.4.2.1   2023-07-18 [1] CRAN (R 4.2.3)
# reshape2               1.4.4     2020-04-09 [1] CRAN (R 4.2.0)
# reticulate             1.26      2022-08-31 [1] CRAN (R 4.2.1)
# rhdf5                  2.42.1    2023-04-07 [1] Bioconductor
# D rhdf5filters           1.10.1    2023-03-24 [1] Bioconductor
# Rhdf5lib               1.20.0    2022-11-01 [1] Bioconductor
# rlang                  1.1.1     2023-04-28 [1] CRAN (R 4.2.3)
# rmarkdown              2.25      2023-09-18 [1] CRAN (R 4.2.3)
# ROCR                   1.0-11    2020-05-02 [1] CRAN (R 4.2.0)
# rprojroot              2.0.4     2023-11-05 [1] CRAN (R 4.2.3)
# RSQLite                2.3.1     2023-04-03 [1] CRAN (R 4.2.3)
# rstatix                0.7.2     2023-02-01 [1] CRAN (R 4.2.3)
# rstudioapi             0.15.0    2023-07-07 [1] CRAN (R 4.2.3)
# rsvd                   1.0.5     2021-04-16 [1] CRAN (R 4.2.0)
# Rtsne                  0.16      2022-04-17 [1] CRAN (R 4.2.0)
# S4Vectors              0.34.0    2022-04-26 [1] Bioconductor
# ScaledMatrix           1.6.0     2022-11-01 [1] Bioconductor
# scales                 1.2.1     2022-08-20 [1] CRAN (R 4.2.1)
# scattermore            0.8       2022-02-14 [1] CRAN (R 4.2.0)
# scatterplot3d          0.3-44    2023-05-05 [1] CRAN (R 4.2.3)
# sceasy                 0.0.7     2023-11-28 [1] Github (cellgeni/sceasy@0cfc0e3)
# scran                  1.26.2    2023-01-19 [1] Bioconductor
# sctransform            0.3.5     2022-09-21 [1] CRAN (R 4.2.2)
# scuttle                1.8.4     2023-01-19 [1] Bioconductor
# sessioninfo            1.2.2     2021-12-06 [1] CRAN (R 4.2.0)
# Seurat               * 4.3.0.1   2023-06-22 [1] CRAN (R 4.2.3)
# SeuratObject         * 4.1.3     2022-11-07 [1] CRAN (R 4.2.2)
# shape                  1.4.6     2021-05-19 [1] CRAN (R 4.2.0)
# shiny                  1.7.4     2022-12-15 [1] CRAN (R 4.2.3)
# SingleCellExperiment   1.20.1    2023-03-17 [1] Bioconductor
# SingleR                2.0.0     2022-11-01 [1] Bioconductor
# sp                     1.5-0     2022-06-05 [1] CRAN (R 4.2.0)
# sparseMatrixStats      1.10.0    2022-11-01 [1] Bioconductor
# spatstat.data          3.0-3     2023-10-24 [1] CRAN (R 4.2.3)
# spatstat.explore       3.1-0     2023-03-14 [1] CRAN (R 4.2.3)
# spatstat.geom          3.1-0     2023-03-12 [1] CRAN (R 4.2.3)
# spatstat.random        3.1-4     2023-03-13 [1] CRAN (R 4.2.3)
# spatstat.sparse        3.0-1     2023-03-12 [1] CRAN (R 4.2.3)
# spatstat.utils         3.0-2     2023-03-11 [1] CRAN (R 4.2.3)
# statmod                1.5.0     2023-01-06 [1] CRAN (R 4.2.3)
# statsExpressions       1.5.2     2023-09-12 [1] CRAN (R 4.2.3)
# stringi                1.7.6     2021-11-29 [1] CRAN (R 4.2.0)
# stringr              * 1.5.0     2022-12-02 [1] CRAN (R 4.2.3)
# SummarizedExperiment   1.28.0    2022-11-01 [1] Bioconductor
# survival               3.5-5     2023-03-12 [1] CRAN (R 4.2.3)
# tensor                 1.5       2012-05-05 [1] CRAN (R 4.2.0)
# tibble               * 3.2.1     2023-03-20 [1] CRAN (R 4.2.3)
# tidygraph              1.2.3     2023-02-01 [1] CRAN (R 4.2.3)
# tidyr                * 1.3.0     2023-01-24 [1] CRAN (R 4.2.3)
# tidyselect             1.2.0     2022-10-10 [1] CRAN (R 4.2.2)
# tidytree               0.4.5     2023-08-10 [1] CRAN (R 4.2.3)
# tidyverse            * 2.0.0     2023-02-22 [1] CRAN (R 4.2.3)
# timechange             0.2.0     2023-01-11 [1] CRAN (R 4.2.3)
# treeio                 1.22.0    2022-11-01 [1] Bioconductor
# tweenr                 2.0.2     2022-09-06 [1] CRAN (R 4.2.3)
# tzdb                   0.3.0     2022-03-28 [1] CRAN (R 4.2.0)
# urlchecker             1.0.1     2021-11-30 [1] CRAN (R 4.2.1)
# usethis                2.2.2     2023-07-06 [1] CRAN (R 4.2.3)
# utf8                   1.2.2     2021-07-24 [1] CRAN (R 4.2.0)
# uwot                   0.1.14    2022-08-22 [1] CRAN (R 4.2.2)
# vctrs                  0.6.4     2023-10-12 [1] CRAN (R 4.2.3)
# vipor                  0.4.5     2017-03-22 [1] CRAN (R 4.2.0)
# viridis                0.6.4     2023-07-22 [1] CRAN (R 4.2.3)
# viridisLite            0.4.2     2023-05-02 [1] CRAN (R 4.2.3)
# withr                  2.5.2     2023-10-30 [1] CRAN (R 4.2.3)
# xfun                   0.39      2023-04-20 [1] CRAN (R 4.2.3)
# XML                    3.99-0.14 2023-03-19 [1] CRAN (R 4.2.3)
# xtable                 1.8-4     2019-04-21 [1] CRAN (R 4.2.0)
# XVector                0.36.0    2022-04-26 [1] Bioconductor
# yaImpute               1.0-33    2022-11-03 [1] CRAN (R 4.2.3)
# yaml                   2.3.7     2023-01-23 [1] CRAN (R 4.2.3)
# yulab.utils            0.1.0     2023-09-20 [1] CRAN (R 4.2.3)
# zeallot                0.1.0     2018-01-28 [1] CRAN (R 4.2.3)
# zlibbioc               1.42.0    2022-04-26 [1] Bioconductor
# zoo                    1.8-10    2022-04-15 [1] CRAN (R 4.2.0)
# 
# [1] C:/Users/margaux.labrosse/AppData/Local/R/win-library/4.2
# [2] C:/Program Files/R/R-4.2.0/library
