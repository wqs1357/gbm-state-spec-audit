# GSE231489 SCT 同口径对照格：vst.flavor=v2, vf=3000, 不回归细胞周期（与 GSE148842 的 SCT 格完全同构）
# 背景基因空间 = vf(3000)，命中集与 148842 可比
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat)
  library(sctransform); library(glmGamPoi); library(matrixStats)
})
RAW <- "D:/github/scan 1/原始数据"
OUT <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
VF  <- 3000L
tag <- sprintf("global_vf%d_none", VF)

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout())

cts_path <- file.path(RAW, "GSE231489_countsMatrix.tsv.gz")
hdr <- fread(cts_path, sep = "\t", header = FALSE, nrows = 1, data.table = FALSE)
cells <- as.character(unlist(hdr[1, ])); rm(hdr); invisible(gc())
cts <- fread(cts_path, sep = "\t", header = FALSE, skip = 1, data.table = FALSE)
genes <- as.character(cts[[1]])
m <- as.matrix(cts[, -1, drop = FALSE]); storage.mode(m) <- "double"
rownames(m) <- genes; colnames(m) <- cells
rm(cts, genes); invisible(gc())
log("matrix ", nrow(m), " x ", ncol(m))

obj <- CreateSeuratObject(counts = m, project = "GSE231489", min.cells = 0, min.features = 0)
rm(m); invisible(gc())
obj <- SCTransform(obj, vst.flavor = "v2", method = "glmGamPoi",
                   variable.features.n = VF, verbose = FALSE)
sct <- GetAssayData(obj, assay = "SCT", layer = "scale.data")
bgSize <- nrow(sct)
log("SCTransform done | scale.data ", nrow(sct), " x ", ncol(sct))
rm(obj); invisible(gc())

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
sets <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]; intersect(g, rownames(sct))
})
cat("\n--- hits in vf ---\n")
for (nm in names(sets)) cat(sprintf("%-5s m=%2d\n", nm, length(sets[[nm]])))

mm <- as.matrix(sct); rm(sct); invisible(gc())
bounds <- lapply(sets, function(g) list(m = length(g), low = (length(g) + 1) / 2,
                                        up = (2 * bgSize - length(g) + 1) / 2))
res <- matrix(NA_real_, nrow = ncol(mm), ncol = length(sets),
              dimnames = list(colnames(mm), names(sets)))
step <- 8000L
blk <- split(seq_len(ncol(mm)), ceiling(seq_len(ncol(mm)) / step))
for (k in seq_along(blk)) {
  cb <- blk[[k]]
  rk <- matrixStats::colRanks(mm[, cb, drop = FALSE], ties.method = "min", preserveShape = TRUE)
  rownames(rk) <- rownames(mm)
  for (nm in names(sets)) {
    bd <- bounds[[nm]]
    res[cb, nm] <- (colMeans(rk[sets[[nm]], , drop = FALSE]) - bd$low) / (bd$up - bd$low) - 0.5
  }
  rm(rk); invisible(gc()); log("score block ", k, "/", length(blk))
}
cat("NA:", sum(is.na(res)), "\n")

like <- as.data.frame(res); names(like) <- paste0(names(sets), ".like")
like$cell <- rownames(like); like <- like[, c("cell", paste0(names(sets), ".like"))]
write.csv(like, file.path(OUT, paste0("repro_like_231489_sct_vf", VF, ".csv")), row.names = FALSE)

am <- colnames(res)[max.col(as.matrix(res), ties.method = "first")]
am4 <- c(AC = "AC", MES1 = "MES", MES2 = "MES", NPC1 = "NPC", NPC2 = "NPC", OPC = "OPC")[am]
cat("\n--- SCT vf", VF, "distribution ---\n"); print(table(am4)); print(round(prop.table(table(am4)) * 100, 2))
ass <- data.frame(cell = rownames(res), our_state = as.character(am4), our_state6 = am,
                  stringsAsFactors = FALSE)
write.csv(ass, file.path(OUT, paste0("assign_231489_sct_vf", VF, ".csv")), row.names = FALSE)
log("DONE ", tag)
