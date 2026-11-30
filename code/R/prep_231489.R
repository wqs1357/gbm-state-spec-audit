# GSE231489 预处理缓存：LogNormalize + CellCycleScoring + detected 基因
# 输出 cache_231489/ 供 4 格可移植性检验复用，避免每格重读 59MB gz
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat)
})
RAW   <- "D:/github/scan 1/原始数据"
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_231489"
dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout())

cts_path <- file.path(RAW, "GSE231489_countsMatrix.tsv.gz")
hdr <- fread(cts_path, sep = "\t", header = FALSE, nrows = 1, data.table = FALSE)
cells <- as.character(unlist(hdr[1, ]))
log("cells in header: ", length(cells)); rm(hdr); invisible(gc())

cts <- fread(cts_path, sep = "\t", header = FALSE, skip = 1, data.table = FALSE)
genes <- as.character(cts[[1]])
m <- as.matrix(cts[, -1, drop = FALSE]); storage.mode(m) <- "double"
rownames(m) <- genes; colnames(m) <- cells
rm(cts, genes); invisible(gc())
log("raw matrix: ", nrow(m), " x ", ncol(m), " | MB: ", round(object.size(m) / 2^20, 1))

obj <- CreateSeuratObject(counts = m, project = "GSE231489", min.cells = 0, min.features = 0)
rm(m); invisible(gc())
log("seurat object built")

cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
detected <- which(Matrix::rowSums(cnt) > 0)
log("genes detected in >=1 cell: ", length(detected), " / ", nrow(cnt))

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, verbose = FALSE)
log("normalized + cell cycle scored")

d <- GetAssayData(obj, assay = "RNA", layer = "data")
log("data layer: ", nrow(d), " x ", ncol(d), " | class ", class(d)[1],
    " | nnz ", length(d@x), " | MB ", round(object.size(d) / 2^20, 1))

out <- list(
  data = d, genes = rownames(d), cells = colnames(d),
  detected = detected,
  S = obj$S.Score, G2M = obj$G2M.Score,
  nCount = obj$nCount_RNA, nFeature = obj$nFeature_RNA
)
saveRDS(out, file.path(CACHE, "prep_231489.rds"))
log("DONE saved ", file.path(CACHE, "prep_231489.rds"))
