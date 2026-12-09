seurat_obj <- readRDS(...)

`%not in%` <- function (x, table) is.na(match(x, table, nomatch=NA_integer_))
new2 <- seurat_obj@assays$RNA@counts[seurat_obj@assays$RNA@counts@Dimnames[[1]] %not in% seurat_obj@assays$SCT@counts@Dimnames[[1]],]
counts <- GetAssayData(seurat_obj, assay = "RNA")
counts <- counts[-(which(rownames(counts) %in% new2@Dimnames[[1]])),]
dynverse_obj <- subset(seurat_obj, features = rownames(counts))

#save RDS
saveRDS(dynverse_obj, "/.rds")