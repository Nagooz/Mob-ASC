################################################################################
###############################   Library   ####################################
################################################################################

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

################################################################################
##############################   Team ASC   ####################################
################################################################################

###
####---------------------------Setup Seurat Objects-----------------------------
###
Eq_ASC_D0 <- Read10X(data.dir = "Q:/Margaux_Labrosse/THESE/alignement_cellranger/allignement_KIKGR2_no-intron/ASC_D0_KikGR2_wreseq")
Eq_ASC_D1 <- Read10X(data.dir = "Q:/Margaux_Labrosse/THESE/alignement_cellranger/allignement_KIKGR2_no-intron/ASC_D1_KikGR2_wreseq")

# Initialize the Seurat object
ASC_D0 <- CreateSeuratObject(counts = Eq_ASC_D0, project = "ASC_D0", min.cells = 5, min.features = 200)
ASC_D0$celltype <- "ASC"
ASC_D0$DPI <- "D0"
ASC_D0$condition <- "NI"
ASC_D1 <- CreateSeuratObject(counts = Eq_ASC_D1, project = "ASC_D1", min.cells = 5, min.features = 200)
ASC_D1$celltype <- "ASC"
ASC_D1$DPI <- "D1"
ASC_D1$condition <- "Inj"


# Compute percent mito ratioASC_D0$mitoRatio <- PercentageFeatureSet(object = ASC_D0, pattern = "^mt-")
ASC_D0$mitoRatio <- PercentageFeatureSet(object = ASC_D0, pattern = "^mt-")
ASC_D0$mitoRatio <- ASC_D0@meta.data$mitoRatio / 100
ASC_D1$mitoRatio <- PercentageFeatureSet(object = ASC_D1, pattern = "^mt-")
ASC_D1$mitoRatio <- ASC_D1@meta.data$mitoRatio / 100

#Merging the datasets for QC
ASC_QC <- merge(ASC_D0, y = c(ASC_D1), add.cell.ids = c("ASC_D0", "ASC_D1"), project = "ASC_D0_D1")
ASC_QC


####____________________________________________________________________________
####------------------------------------QC--------------------------------------
####____________________________________________________________________________

ASC_QC$log10GenesPerUMI <- log10(ASC_QC$nFeature_RNA) / log10(ASC_QC$nCount_RNA)

metadata <- ASC_QC@meta.data

# Visualize QC metrics as a violin plot
VlnPlot(ASC_QC, features = c("nFeature_RNA", "nCount_RNA", "mitoRatio"), ncol = 3, pt.size = 0)

###UMI COUNTS (TRANSCRIPTS) PER CELL
metadata %>% 
  ggplot(aes(color=orig.ident, x=nCount_RNA, fill= orig.ident)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = c(4000)) ##4500 ??? pas plus ? 5500

metadata %>%
  ggplot(aes(color=orig.ident, x=nCount_RNA, fill= orig.ident))+
  stat_ecdf(aes(x= nCount_RNA, color=orig.ident))+
  labs(title = "Number of transcript", subtitle = "Cumulative Distribution Function")+
  ylab("Probability")+theme_light() + geom_vline(xintercept = c(4000))


###GENES DETECTED PER CELL
# Visualize the distribution of genes detected per cell via histogram
metadata %>% 
  ggplot(aes(color=orig.ident, x=nFeature_RNA, fill= orig.ident)) + 
  geom_density(alpha = 0.2) + 
  theme_classic() +
  scale_x_log10() + 
  geom_vline(xintercept = c(1800))

metadata %>%
  ggplot(aes(color=orig.ident, x=nFeature_RNA, fill= orig.ident))+
  stat_ecdf(aes(x= nFeature_RNA, color=orig.ident))+
  labs(title = "Number of genes", subtitle = "Cumulative Distribution Function")+
  ylab("Probability")+theme_light() + geom_vline(xintercept = c(1800))
plot_mass

###MITOCHONDRIAL COUNTS RATIO
# Visualize the distribution of mitochondrial gene expression detected per cell
metadata %>% 
  ggplot(aes(color=orig.ident, x=mitoRatio, fill=orig.ident)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  geom_vline(xintercept = c(0.07))

#--------------------------------Doublet finder---------------------------------

library(scDblFinder)
library(BiocSingular)
set.seed(100)

sce <- SingleCellExperiment(assays = list(counts = ASC_QC@assays$RNA@counts ))
sce
sce <- scDblFinder(sce)

ASC_QC$multiplet_class <- colData(sce)$scDblFinder.class

################################################################################
####---------------------------Raw data studying--------------------------------
################################################################################

####____________________________________________________________________________
####-----------------------------Integration------------------------------------
####____________________________________________________________________________

ASC_QC <- SplitObject(ASC_QC, split.by = "orig.ident") 
ASC_QC

for (i in 1:length(ASC_QC)) {
  ASC_QC[[i]] <- SCTransform(ASC_QC[[i]], verbose = FALSE, vst.flavor = "v2")
}
features <- SelectIntegrationFeatures(object.list = ASC_QC, nfeatures = 3000)
list <- PrepSCTIntegration(object.list = ASC_QC, anchor.features = features, 
                           verbose = FALSE)

anchors <- FindIntegrationAnchors(object.list = list, normalization.method = "SCT", 
                                  anchor.features = features, verbose = FALSE)
ASC_QC_int <- IntegrateData(anchorset = anchors, normalization.method = "SCT", 
                            verbose = FALSE)

####____________________________________________________________________________
####------------------------------Clustering------------------------------------
####____________________________________________________________________________

ASC_QC_int <- RunPCA(ASC_QC_int)
ASC_QC_int <- RunUMAP(ASC_QC_int, dims = 1:40,n.neighbors = 5L, min.dist = 0.3)

ASC_QC_int <- FindNeighbors(ASC_QC_int, reduction = "pca", dims = 1:40)
DefaultAssay(ASC_QC_int) <-"integrated"
ASC_QC_int<- FindClusters(ASC_QC_int, resolution = 0.4)

plots <- DimPlot(ASC_QC_int, reduction = "umap",group.by = c("orig.ident", "seurat_clusters"), label = TRUE, pt.size =1, order = T)
plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 3, byrow = TRUE, 
                                                                     override.aes = list(size = 3)))

plots <- DimPlot(ASC_QC_int, reduction = "umap",group.by = c("multiplet_class"), label = TRUE, pt.size =1, order = "doublet")
plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 3, byrow = TRUE, 
                                                                     override.aes = list(size = 3)))

FeaturePlot(ASC_QC_int, slot="data", c("nCount_RNA"), pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T, split.by = "orig.ident")
FeaturePlot(ASC_QC_int, slot="data", c("nFeature_RNA"), pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T, split.by = "orig.ident")
FeaturePlot(ASC_QC_int, slot="data", c("mitoRatio"), pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T, split.by = "orig.ident")
FeaturePlot(ASC_QC_int, slot="data", c("log10GenesPerUMI"), pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)


################################################################################
####----------------------------Data processing---------------------------------
################################################################################

####____________________________________________________________________________
####--------------------------------Sorting-------------------------------------
####____________________________________________________________________________

ASC_D0<- subset(ASC_D0, subset = nFeature_RNA >1800 & nCount_RNA > 4000 &  mitoRatio < 0.07)

ASC_D1 <- subset(ASC_D1, subset = nFeature_RNA >1800 & nCount_RNA > 4000 &  mitoRatio < 0.07)

#Merging the datasets for QC
ASC_QC <- merge(ASC_D0, y = c(ASC_D1), add.cell.ids = c("ASC_D0", "ASC_D1"), project = "ASC_D0_D1")
ASC_QC
ASC_QC$log10GenesPerUMI <- log10(ASC_QC$nFeature_RNA) / log10(ASC_QC$nCount_RNA)

#--------------------------------Doublet finder---------------------------------
library(scDblFinder)
library(BiocSingular)
sce <- SingleCellExperiment(assays = list(counts = ASC_QC@assays$RNA@counts ))
sce
sce <- scDblFinder(sce)

ASC_QC$multiplet_class <- colData(sce)$scDblFinder.class

ASC_QC <- subset(ASC_QC, multiplet_class == "singlet")

####____________________________________________________________________________
####------------------------------Integration-----------------------------------
####____________________________________________________________________________

ASC_QC <- SplitObject(ASC_QC, split.by = "orig.ident") 
ASC_QC

for (i in 1:length(ASC_QC)) {
  ASC_QC[[i]] <- SCTransform(ASC_QC[[i]], verbose = FALSE, vst.flavor = "v2")
}
features <- SelectIntegrationFeatures(object.list = ASC_QC, nfeatures = 3000)
list <- PrepSCTIntegration(object.list = ASC_QC, anchor.features = features, 
                           verbose = FALSE)

anchors <- FindIntegrationAnchors(object.list = list, normalization.method = "SCT", 
                                  anchor.features = features, verbose = FALSE)
ASC_QC_int <- IntegrateData(anchorset = anchors, normalization.method = "SCT", 
                            verbose = FALSE)

####____________________________________________________________________________
####------------------------------Clustering------------------------------------
####____________________________________________________________________________

ASC_QC_int <- RunPCA(ASC_QC_int)
ASC_QC_int <- RunUMAP(ASC_QC_int, dims = 1:40,n.neighbors = 5L, min.dist = 0.3)

ASC_QC_int <- FindNeighbors(ASC_QC_int, reduction = "pca", dims = 1:40)
DefaultAssay(ASC_QC_int) <-"integrated"
ASC_QC_int<- FindClusters(ASC_QC_int, resolution = 0.2)

plots <- DimPlot(ASC_QC_int, reduction = "umap",group.by = c("orig.ident", "seurat_clusters"), label = TRUE, pt.size =1, order = "ASC_D0")
plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 3, byrow = TRUE, 
                                                                     override.aes = list(size = 3)))

DefaultAssay(ASC_QC_int)<- "SCT"
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Pdgfra"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)

#endothelial
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Cdh5"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)
#endothelial
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Pecam1"),
            pt.size = 1, cols = c("lightblue", "red"), label = T) 
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Tgfb3"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE)

#Markers
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Limch1"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE)
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Cd74"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Fgf10"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE)
FeaturePlot(ASC_QC_int, split.by = "orig.ident", slot="data", c("Lrrc15"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)

####____________________________________________________________________________
####-------------------------------Rename---------------------------------------
####____________________________________________________________________________

new.cluster.ids <- c("Limch1+", "Fgf10+", "Lrrc15+", "Vit+","Cd74+", "Lgr5+",
                     "ASC_Mki67+")
new.cluster.ids <- c("Limch1+", "Fgf10+", "Cthrc1+", "Vit+", "Lgr5+",
                     "ASC_Mki67+")
names(new.cluster.ids) <- levels(ASC_QC_int)
ASC_QC_int <- RenameIdents(ASC_QC_int, new.cluster.ids)
DimPlot(ASC_QC_int, reduction = "umap", label = TRUE,label.size = 5, pt.size = 0.7)

ASC_QC_int$clusters_name<- ASC_QC_int@active.ident

####____________________________________________________________________________
####-------------------------------KikGR Mark-----------------------------------
####____________________________________________________________________________

KikGR.pos <-WhichCells(ASC_QC_int, expression = KikGR > 0.1)
ASC_QC_int$KikGR_cells <- ifelse(colnames(ASC_QC_int) %in% KikGR.pos, "KikGR+", "KikGR-")

DefaultAssay(ASC_QC_int)<- "SCT"
FeaturePlot(ASC_QC_int, slot="data", c("KikGR"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE)

plots <- DimPlot(ASC_QC_int, reduction = "umap", group.by = c("KikGR_cells"),
                 label = TRUE, pt.size = 1, order = T)
plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 3, byrow = TRUE, 
                                                                     override.aes = list(size = 3)))

#--------See percent of KikGR cells in each clusters OR day
ggplot(ASC_QC_int@meta.data, aes(x=clusters_name, fill=KikGR_cells)) + geom_bar(position = "fill")
ggplot(ASC_QC_int@meta.data, aes(x=orig.ident, fill=KikGR_cells)) + geom_bar(position = "fill")

#--------See % of KikGR in clusters at D0 and D1

ggplot(ASC_QC_int@meta.data, aes(x=clusters_name, fill=KikGR_cells)) + geom_bar(position = "fill") + facet_wrap(~orig.ident)

#--------See Number of KikGR cells in each clusters OR day
library(Seurat) 
library(dplyr)
library(ggplot2)

meta.data <- ASC_QC_int[[]]

class <- group_by(meta.data, KikGR_cells, clusters_name, orig.ident) %>% summarise(count = n())

ggplot(class, aes(clusters_name, count, fill = KikGR_cells)) +
  geom_bar(stat = 'identity')+ facet_wrap(~orig.ident)

###########ATTENTION : si enlève KikGR après intégration, etc... cause problème pour prepsctfindmarker et indiçage de chaines
#--------Remove KikGR gene
counts <- GetAssayData(ASC_QC_int, assay = "RNA")
counts <- counts[-(which(rownames(counts) %in% c('KikGR'))),]
ASC_QC_int_noK <- subset(ASC_QC_int, features = rownames(counts))


#Check if really removed KikGR
DefaultAssay(ASC_QC_int_noK) <- "RNA"
FetchData(ASC_QC_int_noK , "KikGR")

FeaturePlot(ASC_QC_int_noK, slot="data", c("KikGR"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE)

####____________________________________________________________________________
####-----------------------------FindAllMarkers---------------------------------
####____________________________________________________________________________
ASC_QC_int <- PrepSCTFindMarkers(ASC_QC_int, assay = "SCT")
Idents(ASC_QC_int) <- "clusters_name"
all_markers_ASC_D0_D1 <- FindAllMarkers(ASC_QC_int, slot= "data", min.pct = 0.1, 
                                        logfc.threshold = 0.58)

#Rearrange the columns to be more intuitive
all_markers_ASC_D0_D1 <- all_markers_ASC_D0_D1[ , c(6, 7, 2:4, 1, 5)]
# Order the rows by log2FC
all_markers_ASC_D0_D1 <- all_markers_ASC_D0_D1 %>%
  dplyr::arrange(cluster, desc(avg_log2FC))
#write csv2 because the separator is a ";"
write.csv2(all_markers_ASC_D0_D1, 
           file = "R:/Margaux_Labrosse/THESE/GitHub/ASC_QC/allmarkers_ASCD0D1_nodoublet_seuratclust.csv", 
           quote = FALSE, 
           row.names = FALSE)

DefaultAssay(ASC_QC_int_noK)<- "SCT"
FeaturePlot(ASC_QC_int_noK, split.by = "orig.ident", slot="data", c("Cthrc1"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)

FeaturePlot(ASC_QC_int_noK, split.by = "orig.ident", slot="data", c("Smim41"),
            pt.size = 1, cols = c("lightblue", "red"), label = TRUE, order = T)



####____________________________________________________________________________
####------------------------------Save ASC RDS----------------------------------
####____________________________________________________________________________

# saveRDS(ASC_QC_int_noK, "R:/Margaux_Labrosse/THESE/GitHub/ASC_QC/240109_ASC_QC_noK.rds")


################################################################################
####----------------------------Session info------------------------------------
################################################################################

devtools::session_info()

sessionInfo() %>% capture.output(file="R:/Margaux_Labrosse/THESE/GitHub/session_info.txt")

## 2024-01-09
# ─ Session info ────────────────────────────────────────────────────────────────────────────────────────────────────────────
# setting  value
# version  R version 4.2.0 (2022-04-22 ucrt)
# os       Windows 10 x64 (build 19043)
# system   x86_64, mingw32
# ui       RStudio
# language (EN)
# collate  French_France.utf8
# ctype    French_France.utf8
# tz       Europe/Paris
# date     2024-01-09
# rstudio  2023.09.1+494 Desert Sunflower (desktop)
# pandoc   3.1.1 @ C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/ (via rmarkdown)
# 
# ─ Packages ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
# ! package                * version   date (UTC) lib source
# abind                    1.4-5     2016-07-21 [1] CRAN (R 4.2.0)
# annotate                 1.76.0    2022-11-03 [1] Bioconductor
# AnnotationDbi            1.60.2    2023-03-10 [1] Bioconductor
# AnnotationFilter         1.22.0    2022-11-01 [1] Bioconductor
# AnnotationHub            3.6.0     2022-11-01 [1] Bioconductor
# ape                      5.7-1     2023-03-13 [1] CRAN (R 4.2.3)
# aplot                    0.2.2     2023-10-06 [1] CRAN (R 4.2.3)
# assertthat               0.2.1     2019-03-21 [1] CRAN (R 4.2.0)
# babelwhale               1.2.0     2023-07-14 [1] CRAN (R 4.2.3)
# beachmat                 2.14.2    2023-04-07 [1] Bioconductor
# beeswarm                 0.4.0     2021-06-01 [1] CRAN (R 4.2.0)
# Biobase                * 2.56.0    2022-04-26 [1] Bioconductor
# BiocFileCache            2.6.1     2023-02-19 [1] Bioconductor
# BiocGenerics           * 0.44.0    2022-11-01 [1] Bioconductor
# BiocIO                   1.8.0     2022-11-01 [1] Bioconductor
# BiocManager              1.30.22   2023-08-08 [1] CRAN (R 4.2.3)
# BiocNeighbors            1.16.0    2022-11-01 [1] Bioconductor
# BiocParallel             1.32.6    2023-03-17 [1] Bioconductor
# BiocSingular             1.14.0    2022-11-01 [1] Bioconductor
# BiocVersion              3.16.0    2022-04-28 [1] Bioconductor
# biomaRt                  2.54.1    2023-03-20 [1] Bioconductor
# Biostrings               2.66.0    2022-11-01 [1] Bioconductor
# bit                      4.0.5     2022-11-15 [1] CRAN (R 4.2.3)
# bit64                    4.0.5     2020-08-30 [1] CRAN (R 4.2.0)
# bitops                   1.0-7     2021-04-24 [1] CRAN (R 4.2.0)
# blob                     1.2.4     2023-03-17 [1] CRAN (R 4.2.3)
# bluster                  1.8.0     2022-11-01 [1] Bioconductor
# cachem                   1.0.6     2021-08-19 [1] CRAN (R 4.2.0)
# callr                    3.7.3     2022-11-02 [1] CRAN (R 4.2.3)
# carrier                  0.1.1     2023-04-28 [1] CRAN (R 4.2.3)
# circlize                 0.4.15    2022-05-10 [1] CRAN (R 4.2.0)
# cli                      3.6.1     2023-03-23 [1] CRAN (R 4.2.3)
# cluster                  2.1.4     2022-08-22 [1] CRAN (R 4.2.3)
# clustree               * 0.5.0     2022-06-25 [1] CRAN (R 4.2.3)
# codetools                0.2-19    2023-02-01 [1] CRAN (R 4.2.2)
# colorspace               2.0-3     2022-02-21 [1] CRAN (R 4.2.0)
# combinat                 0.0-8     2012-10-29 [1] CRAN (R 4.2.0)
# cowplot                  1.1.1     2020-12-30 [1] CRAN (R 4.2.0)
# crayon                   1.5.2     2022-09-29 [1] CRAN (R 4.2.1)
# curl                     5.0.0     2023-01-12 [1] CRAN (R 4.2.3)
# data.table               1.14.2    2021-09-27 [1] CRAN (R 4.2.0)
# DBI                      1.1.3     2022-06-18 [1] CRAN (R 4.2.1)
# dbplyr                   2.4.0     2023-10-26 [1] CRAN (R 4.2.3)
# DDRTree                  0.1.5     2017-04-30 [1] CRAN (R 4.2.0)
# decoupleR                2.7.1     2023-11-14 [1] Github (saezlab/decoupleR@c30d980)
# DelayedArray             0.22.0    2022-04-26 [1] Bioconductor
# DelayedMatrixStats       1.20.0    2022-11-01 [1] Bioconductor
# deldir                   1.0-6     2021-10-23 [1] CRAN (R 4.2.0)
# desc                     1.4.2     2022-09-08 [1] CRAN (R 4.2.1)
# devtools                 2.4.5     2022-10-11 [1] CRAN (R 4.2.3)
# digest                   0.6.29    2021-12-01 [1] CRAN (R 4.2.0)
# docopt                   0.7.1     2020-06-24 [1] CRAN (R 4.2.0)
# dplyr                  * 1.1.4     2023-11-17 [1] CRAN (R 4.2.3)
# dynparam                 1.0.2     2021-01-04 [1] CRAN (R 4.2.0)
# dynutils                 1.0.11    2022-10-11 [1] CRAN (R 4.2.3)
# dynwrap                  1.2.4     2023-07-19 [1] CRAN (R 4.2.3)
# ellipsis                 0.3.2     2021-04-29 [1] CRAN (R 4.2.0)
# ensembldb                2.22.0    2022-11-01 [1] Bioconductor
# evaluate                 0.23      2023-11-01 [1] CRAN (R 4.2.3)
# ExperimentHub            2.6.0     2022-11-01 [1] Bioconductor
# fansi                    1.0.3     2022-03-24 [1] CRAN (R 4.2.0)
# farver                   2.1.1     2022-07-06 [1] CRAN (R 4.2.1)
# fastICA                  1.2-3     2021-09-25 [1] CRAN (R 4.2.0)
# fastmap                  1.1.0     2021-01-25 [1] CRAN (R 4.2.0)
# filelock                 1.0.2     2018-10-05 [1] CRAN (R 4.2.0)
# fitdistrplus             1.1-11    2023-04-25 [1] CRAN (R 4.2.3)
# fs                       1.5.2     2021-12-08 [1] CRAN (R 4.2.0)
# future                   1.33.0    2023-07-01 [1] CRAN (R 4.2.3)
# future.apply             1.11.0    2023-05-21 [1] CRAN (R 4.2.3)
# generics                 0.1.3     2022-07-05 [1] CRAN (R 4.2.1)
# GenomeInfoDb           * 1.34.9    2023-02-02 [1] Bioconductor
# GenomeInfoDbData       * 1.2.8     2022-06-02 [1] Bioconductor
# GenomicAlignments        1.34.1    2023-03-09 [1] Bioconductor
# GenomicFeatures          1.50.4    2023-01-25 [1] Bioconductor
# GenomicRanges          * 1.48.0    2022-04-26 [1] Bioconductor
# ggbeeswarm               0.7.2     2023-04-29 [1] CRAN (R 4.2.3)
# ggforce                  0.4.1     2022-10-04 [1] CRAN (R 4.2.3)
# ggfun                    0.1.3     2023-09-15 [1] CRAN (R 4.2.3)
# ggplot2                * 3.4.4     2023-10-12 [1] CRAN (R 4.2.3)
# ggplotify                0.1.2     2023-08-09 [1] CRAN (R 4.2.3)
# ggraph                 * 2.1.0     2022-10-09 [1] CRAN (R 4.2.3)
# ggrastr                  1.0.2     2023-06-01 [1] CRAN (R 4.2.3)
# ggrepel                * 0.9.1     2021-01-15 [1] CRAN (R 4.2.0)
# ggridges                 0.5.4     2022-09-26 [1] CRAN (R 4.2.2)
# ggtree                   3.6.2     2022-11-13 [1] Bioconductor
# glmGamPoi              * 1.8.0     2022-04-26 [1] Bioconductor
# GlobalOptions            0.1.2     2020-06-10 [1] CRAN (R 4.2.0)
# globals                  0.16.2    2022-11-21 [1] CRAN (R 4.2.2)
# glue                     1.6.2     2022-02-24 [1] CRAN (R 4.2.0)
# goftest                  1.2-3     2021-10-07 [1] CRAN (R 4.2.0)
# graph                    1.76.0    2022-11-01 [1] Bioconductor
# graphlayouts             0.8.4     2022-11-24 [1] CRAN (R 4.2.3)
# gridExtra                2.3       2017-09-09 [1] CRAN (R 4.2.0)
# gridGraphics             0.5-1     2020-12-13 [1] CRAN (R 4.2.0)
# GSEABase                 1.60.0    2022-11-01 [1] Bioconductor
# GSVA                     1.46.0    2022-11-01 [1] Bioconductor
# gtable                   0.3.4     2023-08-21 [1] CRAN (R 4.2.3)
# HDF5Array                1.26.0    2022-11-01 [1] Bioconductor
# hms                      1.1.3     2023-03-21 [1] CRAN (R 4.2.3)
# HSMMSingleCell           1.18.0    2022-11-03 [1] Bioconductor
# htmltools                0.5.5     2023-03-23 [1] CRAN (R 4.2.3)
# htmlwidgets              1.6.2     2023-03-17 [1] CRAN (R 4.2.3)
# httpuv                   1.6.5     2022-01-05 [1] CRAN (R 4.2.0)
# httr                     1.4.7     2023-08-15 [1] CRAN (R 4.2.3)
# ica                      1.0-3     2022-07-08 [1] CRAN (R 4.2.1)
# igraph                   1.3.1     2022-04-20 [1] CRAN (R 4.2.0)
# interactiveDisplayBase   1.36.0    2022-11-01 [1] Bioconductor
# intrinsicDimension       1.2.0     2019-06-07 [1] CRAN (R 4.2.3)
# IRanges                * 2.30.1    2022-08-25 [1] Bioconductor
# irlba                    2.3.5     2021-12-06 [1] CRAN (R 4.2.0)
# jsonlite                 1.8.2     2022-10-02 [1] CRAN (R 4.2.1)
# KEGGREST                 1.38.0    2022-11-01 [1] Bioconductor
# KernSmooth               2.23-21   2023-05-03 [1] CRAN (R 4.2.3)
# knitr                    1.45      2023-10-30 [1] CRAN (R 4.2.3)
# labeling                 0.4.3     2023-08-29 [1] CRAN (R 4.2.3)
# later                    1.3.0     2021-08-18 [1] CRAN (R 4.2.0)
# lattice                  0.21-8    2023-04-05 [1] CRAN (R 4.2.3)
# lazyeval                 0.2.2     2019-03-15 [1] CRAN (R 4.2.0)
# leiden                   0.4.3     2022-09-10 [1] CRAN (R 4.2.2)
# leidenbase               0.1.11    2022-03-28 [1] CRAN (R 4.2.0)
# lifecycle                1.0.4     2023-11-07 [1] CRAN (R 4.2.3)
# limma                    3.52.1    2022-05-15 [1] Bioconductor
# listenv                  0.9.0     2022-12-16 [1] CRAN (R 4.2.3)
# lmtest                   0.9-40    2022-03-21 [1] CRAN (R 4.2.0)
# magrittr                 2.0.3     2022-03-30 [1] CRAN (R 4.2.0)
# MASS                     7.3-60    2023-05-04 [1] CRAN (R 4.2.3)
# Matrix                   1.5-1     2022-09-13 [1] CRAN (R 4.2.1)
# MatrixGenerics         * 1.10.0    2022-11-01 [1] Bioconductor
# matrixStats            * 0.62.0    2022-04-19 [1] CRAN (R 4.2.0)
# memoise                  2.0.1     2021-11-26 [1] CRAN (R 4.2.0)
# mime                     0.12      2021-09-28 [1] CRAN (R 4.2.0)
# miniUI                   0.1.1.1   2018-05-18 [1] CRAN (R 4.2.0)
# monocle                  2.24.1    2022-06-09 [1] Bioconductor
# munsell                  0.5.0     2018-06-12 [1] CRAN (R 4.2.0)
# nlme                     3.1-162   2023-01-31 [1] CRAN (R 4.2.3)
# parallelly               1.36.0    2023-05-26 [1] CRAN (R 4.2.3)
# patchwork              * 1.1.2     2022-08-19 [1] CRAN (R 4.2.3)
# pbapply                  1.7-2     2023-06-27 [1] CRAN (R 4.2.3)
# pheatmap                 1.0.12    2019-01-04 [1] CRAN (R 4.2.0)
# pillar                   1.9.0     2023-03-22 [1] CRAN (R 4.2.3)
# pkgbuild                 1.4.2     2023-06-26 [1] CRAN (R 4.2.3)
# pkgconfig                2.0.3     2019-09-22 [1] CRAN (R 4.2.0)
# pkgload                  1.3.3     2023-09-22 [1] CRAN (R 4.2.3)
# plotly                   4.10.3    2023-10-21 [1] CRAN (R 4.2.3)
# plyr                     1.8.7     2022-03-24 [1] CRAN (R 4.2.0)
# png                      0.1-7     2013-12-03 [1] CRAN (R 4.2.0)
# Polychrome               1.5.1     2022-05-03 [1] CRAN (R 4.2.3)
# polyclip                 1.10-0    2019-03-14 [1] CRAN (R 4.2.0)
# prettyunits              1.2.0     2023-09-24 [1] CRAN (R 4.2.3)
# processx                 3.7.0     2022-07-07 [1] CRAN (R 4.2.1)
# profvis                  0.3.7     2020-11-02 [1] CRAN (R 4.2.1)
# progress                 1.2.2     2019-05-16 [1] CRAN (R 4.2.0)
# progressr                0.14.0    2023-08-10 [1] CRAN (R 4.2.3)
# promises                 1.2.0.1   2021-02-11 [1] CRAN (R 4.2.0)
# ProtGenerics             1.30.0    2022-11-01 [1] Bioconductor
# proxyC                   0.3.3     2022-10-06 [1] CRAN (R 4.2.3)
# ps                       1.7.0     2022-04-23 [1] CRAN (R 4.2.0)
# purrr                    1.0.2     2023-08-10 [1] CRAN (R 4.2.3)
# qlcMatrix                0.9.7     2018-04-20 [1] CRAN (R 4.2.0)
# R.methodsS3              1.8.2     2022-06-13 [1] CRAN (R 4.2.0)
# R.oo                     1.25.0    2022-06-12 [1] CRAN (R 4.2.0)
# R.utils                  2.12.2    2022-11-11 [1] CRAN (R 4.2.3)
# R6                       2.5.1     2021-08-19 [1] CRAN (R 4.2.0)
# RANN                     2.6.1     2019-01-08 [1] CRAN (R 4.2.0)
# rappdirs                 0.3.3     2021-01-31 [1] CRAN (R 4.2.0)
# RColorBrewer             1.1-3     2022-04-03 [1] CRAN (R 4.2.0)
# Rcpp                     1.0.10    2023-01-22 [1] CRAN (R 4.2.3)
# RcppAnnoy                0.0.19    2021-07-30 [1] CRAN (R 4.2.0)
# D RcppParallel             5.1.7     2023-02-27 [1] CRAN (R 4.2.3)
# RCurl                    1.98-1.12 2023-03-27 [1] CRAN (R 4.2.3)
# readr                    2.1.4     2023-02-10 [1] CRAN (R 4.2.3)
# remotes                  2.4.2.1   2023-07-18 [1] CRAN (R 4.2.3)
# reshape2                 1.4.4     2020-04-09 [1] CRAN (R 4.2.0)
# restfulr                 0.0.15    2022-06-16 [1] CRAN (R 4.2.1)
# reticulate               1.26      2022-08-31 [1] CRAN (R 4.2.1)
# rhdf5                    2.42.1    2023-04-07 [1] Bioconductor
# D rhdf5filters             1.10.1    2023-03-24 [1] Bioconductor
# Rhdf5lib                 1.20.0    2022-11-01 [1] Bioconductor
# rjson                    0.2.21    2022-01-09 [1] CRAN (R 4.2.0)
# rlang                    1.1.1     2023-04-28 [1] CRAN (R 4.2.3)
# rmarkdown                2.25      2023-09-18 [1] CRAN (R 4.2.3)
# ROCR                     1.0-11    2020-05-02 [1] CRAN (R 4.2.0)
# rprojroot                2.0.4     2023-11-05 [1] CRAN (R 4.2.3)
# Rsamtools                2.14.0    2022-11-01 [1] Bioconductor
# RSQLite                  2.3.1     2023-04-03 [1] CRAN (R 4.2.3)
# rstudioapi               0.15.0    2023-07-07 [1] CRAN (R 4.2.3)
# rsvd                     1.0.5     2021-04-16 [1] CRAN (R 4.2.0)
# rtracklayer              1.58.0    2022-11-01 [1] Bioconductor
# Rtsne                    0.16      2022-04-17 [1] CRAN (R 4.2.0)
# S4Vectors              * 0.34.0    2022-04-26 [1] Bioconductor
# ScaledMatrix             1.6.0     2022-11-01 [1] Bioconductor
# scales                   1.2.1     2022-08-20 [1] CRAN (R 4.2.1)
# scattermore              0.8       2022-02-14 [1] CRAN (R 4.2.0)
# scatterplot3d            0.3-44    2023-05-05 [1] CRAN (R 4.2.3)
# sceasy                   0.0.7     2023-11-28 [1] Github (cellgeni/sceasy@0cfc0e3)
# scRNAseq               * 2.12.0    2022-11-03 [1] Bioconductor
# sctransform              0.3.5     2022-09-21 [1] CRAN (R 4.2.2)
# sessioninfo              1.2.2     2021-12-06 [1] CRAN (R 4.2.0)
# Seurat                 * 4.3.0.1   2023-06-22 [1] CRAN (R 4.2.3)
# SeuratObject           * 4.1.3     2022-11-07 [1] CRAN (R 4.2.2)
# shape                    1.4.6     2021-05-19 [1] CRAN (R 4.2.0)
# shiny                    1.7.4     2022-12-15 [1] CRAN (R 4.2.3)
# SingleCellExperiment   * 1.20.1    2023-03-17 [1] Bioconductor
# slam                     0.1-50    2022-01-08 [1] CRAN (R 4.2.0)
# sp                       1.5-0     2022-06-05 [1] CRAN (R 4.2.0)
# sparseMatrixStats        1.10.0    2022-11-01 [1] Bioconductor
# sparsesvd                0.2       2019-07-15 [1] CRAN (R 4.2.0)
# spatstat.data            3.0-3     2023-10-24 [1] CRAN (R 4.2.3)
# spatstat.explore         3.1-0     2023-03-14 [1] CRAN (R 4.2.3)
# spatstat.geom            3.1-0     2023-03-12 [1] CRAN (R 4.2.3)
# spatstat.random          3.1-4     2023-03-13 [1] CRAN (R 4.2.3)
# spatstat.sparse          3.0-1     2023-03-12 [1] CRAN (R 4.2.3)
# spatstat.utils           3.0-2     2023-03-11 [1] CRAN (R 4.2.3)
# stringi                  1.7.6     2021-11-29 [1] CRAN (R 4.2.0)
# stringr                  1.5.0     2022-12-02 [1] CRAN (R 4.2.3)
# SummarizedExperiment   * 1.28.0    2022-11-01 [1] Bioconductor
# survival                 3.5-5     2023-03-12 [1] CRAN (R 4.2.3)
# tensor                   1.5       2012-05-05 [1] CRAN (R 4.2.0)
# tibble                   3.2.1     2023-03-20 [1] CRAN (R 4.2.3)
# tidygraph                1.2.3     2023-02-01 [1] CRAN (R 4.2.3)
# tidyr                    1.3.0     2023-01-24 [1] CRAN (R 4.2.3)
# tidyselect               1.2.0     2022-10-10 [1] CRAN (R 4.2.2)
# tidytree                 0.4.5     2023-08-10 [1] CRAN (R 4.2.3)
# treeio                   1.22.0    2022-11-01 [1] Bioconductor
# tweenr                   2.0.2     2022-09-06 [1] CRAN (R 4.2.3)
# tzdb                     0.3.0     2022-03-28 [1] CRAN (R 4.2.0)
# urlchecker               1.0.1     2021-11-30 [1] CRAN (R 4.2.1)
# usethis                  2.2.2     2023-07-06 [1] CRAN (R 4.2.3)
# utf8                     1.2.2     2021-07-24 [1] CRAN (R 4.2.0)
# uwot                     0.1.14    2022-08-22 [1] CRAN (R 4.2.2)
# vctrs                    0.6.4     2023-10-12 [1] CRAN (R 4.2.3)
# VGAM                     1.1-6     2022-02-14 [1] CRAN (R 4.2.0)
# vipor                    0.4.5     2017-03-22 [1] CRAN (R 4.2.0)
# viridis                  0.6.4     2023-07-22 [1] CRAN (R 4.2.3)
# viridisLite              0.4.2     2023-05-02 [1] CRAN (R 4.2.3)
# withr                    2.5.2     2023-10-30 [1] CRAN (R 4.2.3)
# xfun                     0.39      2023-04-20 [1] CRAN (R 4.2.3)
# XML                      3.99-0.14 2023-03-19 [1] CRAN (R 4.2.3)
# xml2                     1.3.4     2023-04-27 [1] CRAN (R 4.2.3)
# xtable                   1.8-4     2019-04-21 [1] CRAN (R 4.2.0)
# XVector                  0.36.0    2022-04-26 [1] Bioconductor
# yaImpute                 1.0-33    2022-11-03 [1] CRAN (R 4.2.3)
# yaml                     2.3.7     2023-01-23 [1] CRAN (R 4.2.3)
# yulab.utils              0.1.0     2023-09-20 [1] CRAN (R 4.2.3)
# zlibbioc                 1.42.0    2022-04-26 [1] Bioconductor
# zoo                      1.8-10    2022-04-15 [1] CRAN (R 4.2.0)
# 
# [1] C:/Users/margaux.labrosse/AppData/Local/R/win-library/4.2
# [2] C:/Program Files/R/R-4.2.0/library
