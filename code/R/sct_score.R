suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(sctransform); library(glmGamPoi); library(singscore)
})
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))
cts <- sparseMatrix(i = ii, j = jj, x = xx, dims = c(nr, nc), dimnames = list(genes, cells_nm))
rm(ii, jj, xx); invisible(gc())

obj <- CreateSeuratObject(counts = cts, project = "GSE148842", min.cells = 0, min.features = 0)
rm(cts); invisible(gc())
obj <- SCTransform(obj, vst.flavor = "v2", method = "glmGamPoi",
                   variable.features.n = 3000, verbose = FALSE)
log("SCTransform done")

sct <- GetAssayData(obj, assay = "SCT", layer = "scale.data")
bgSize <- nrow(sct)
cat("scale.data dim:", dim(sct), " bgSize =", bgSize, "\n")

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
sets <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  intersect(g, rownames(sct))
})
cat("\n--- hits in vf ---\n")
for (nm in names(sets)) cat(sprintf("%-5s m=%2d  low=%.1f  up=%.1f\n", nm, length(sets[[nm]]),
  (length(sets[[nm]]) + 1) / 2, (2 * bgSize - length(sets[[nm]]) + 1) / 2))

m <- as.matrix(sct); rm(sct); invisible(gc())

# 手工 singscore（与 simpleScore(centerScore=TRUE) 等价，已在 GSE231489 验证）
bounds <- lapply(sets, function(g) list(m = length(g), low = (length(g) + 1) / 2,
                                        up = (2 * bgSize - length(g) + 1) / 2))
res <- matrix(NA_real_, nrow = ncol(m), ncol = length(sets),
              dimnames = list(colnames(m), names(sets)))
step <- 8000L
blk <- split(seq_len(ncol(m)), ceiling(seq_len(ncol(m)) / step))
for (k in seq_along(blk)) {
  cb <- blk[[k]]
  rk <- matrixStats::colRanks(m[, cb, drop = FALSE], ties.method = "min", preserveShape = TRUE)
  rownames(rk) <- rownames(m)
  for (nm in names(sets)) {
    bd <- bounds[[nm]]
    sc_ <- colMeans(rk[sets[[nm]], , drop = FALSE])
    res[cb, nm] <- (sc_ - bd$low) / (bd$up - bd$low) - 0.5
  }
  rm(rk); invisible(gc())
  log("score block ", k, "/", length(blk))
}
cat("score dim:", dim(res), " NA:", sum(is.na(res)), "\n")

like <- as.data.frame(res); names(like) <- paste0(names(sets), ".like")
like$cell <- rownames(like)
like <- like[, c("cell", paste0(names(sets), ".like"))]
write.csv(like, file.path(OUT, "repro_like_148842_sct.csv"), row.names = FALSE)

am <- colnames(res)[max.col(as.matrix(res), ties.method = "first")]
am4 <- c(AC = "AC", MES1 = "MES", MES2 = "MES", NPC1 = "NPC", NPC2 = "NPC", OPC = "OPC")[am]
cat("\n--- SCT state distribution ---\n"); print(table(am4))
print(round(prop.table(table(am4)) * 100, 2))
samp <- sub("_.*$", "", rownames(res))
ass <- data.frame(cell = rownames(res), our_state = as.character(am4), our_state6 = am,
                  sample = samp, stringsAsFactors = FALSE)
write.csv(ass, file.path(OUT, "assign_148842_sct.csv"), row.names = FALSE)
log("DONE sct")
