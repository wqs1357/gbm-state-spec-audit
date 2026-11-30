## 148842 CellCycleScoring（Seurat 精确版，与 231489 缓存同算法）
suppressPackageStartupMessages({library(Matrix); library(Seurat)})
d <- "cache_148842"
dimtxt <- scan(file.path(d, "dims.txt"), what = integer(), quiet = TRUE)
ng <- dimtxt[1]; nc <- dimtxt[2]; nnz <- dimtxt[3]
cat("dims", ng, nc, nnz, "\n")
ii <- readBin(file.path(d, "i.bin"), "integer", n = nnz, size = 4)
jj <- readBin(file.path(d, "j.bin"), "integer", n = nnz, size = 4)
xx <- readBin(file.path(d, "x.bin"), "numeric", n = nnz, size = 4)
cat("i range", range(ii), " j range", range(jj), " x range", range(xx), "\n")
genes <- readLines(file.path(d, "genes.txt"))
cells <- readLines(file.path(d, "cells.txt"))
genes <- genes[seq_len(ng)]; cells <- cells[seq_len(nc)]
m <- sparseMatrix(i = ii + 1L, j = jj + 1L, x = xx, dims = c(ng, nc), giveCsparse = TRUE)
rownames(m) <- genes; colnames(m) <- cells
rm(ii, jj, xx); gc()
cat("matrix", dim(m), "nnz", length(m@x), "\n")
obj <- CreateSeuratObject(counts = m, project = "G148842", min.cells = 0, min.features = 0)
rm(m); gc()
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
obj <- CellCycleScoring(obj,
  s.features = cc.genes.updated.2019$s.genes,
  g2m.features = cc.genes.updated.2019$g2m.genes, set.ident = FALSE)
df <- data.frame(cell = colnames(obj), S = obj$S.Score, G2M = obj$G2M.Score, phase = obj$Phase)
write.csv(df, "repro/tbl_Z50_148842_ccscore.csv", row.names = FALSE)
cat("written", nrow(df), "cells; S range", range(df$S), "G2M range", range(df$G2M), "\n")
cat("phase table:\n"); print(table(df$phase))
