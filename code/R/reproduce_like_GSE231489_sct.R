args <- commandArgs(trailingOnly = TRUE)
n_sub <- if (length(args) >= 1) as.integer(args[1]) else 0

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat); library(singscore)
})

RAW <- "D:/github/scan 1/原始数据"
OUT <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))

tag <- paste0(if (n_sub > 0) paste0("sub", n_sub) else "full", "_sct")

cts_path <- file.path(RAW, "GSE231489_countsMatrix.tsv.gz")
hdr <- fread(cts_path, sep = "\t", header = FALSE, nrows = 1, data.table = FALSE)
cells <- as.character(unlist(hdr[1, ])); rm(hdr); invisible(gc())
log("header cells:", length(cells))

if (n_sub > 0 && n_sub < length(cells)) {
  set.seed(20261127); sel <- sort(sample(seq_along(cells), n_sub))
} else sel <- seq_along(cells)

sel_cols <- c(1L, sel + 1L)
cts <- fread(cts_path, sep = "\t", header = FALSE, skip = 1, data.table = FALSE, select = sel_cols)
genes <- as.character(cts[[1]])
m <- as.matrix(cts[, -1, drop = FALSE]); storage.mode(m) <- "double"
rownames(m) <- genes; colnames(m) <- cells[sel]
rm(cts); invisible(gc())
log("matrix:", paste(dim(m), collapse = " x "), "| MB:", round(object.size(m) / 2^20, 1))

obj <- CreateSeuratObject(counts = m, project = "GSE231489", min.cells = 0, min.features = 0)
rm(m); invisible(gc())
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, verbose = FALSE)
log("normalized + cell cycle scored")

obj <- SCTransform(obj, vars.to.regress = c("G2M.Score", "S.Score"),
                   return.only.var.genes = FALSE, method = "glmGamPoi", verbose = FALSE)
log("SCTransform done | SCT dims:", paste(dim(obj[["SCT"]]), collapse = " x "))

sdmat <- as.matrix(GetAssayData(obj, assay = "SCT", layer = "scale.data"))
log("SCT scale.data:", paste(dim(sdmat), collapse = " x "), "| MB:",
    round(object.size(sdmat) / 2^20, 1))
saveRDS(sdmat, file.path(OUT, paste0("sct_scale_", tag, ".rds")))
log("sct scale.data cached to rds")

# ---------- rank + singscore ----------
sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
p <- nrow(sdmat)
bounds <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  g <- intersect(g, rownames(sdmat))
  m <- length(g)
  list(genes = g, m = m, low = (m + 1) / 2, up = (2 * p - m + 1) / 2)
})
cat("\n--- gene set hits (SCT background:", p, ") ---\n")
for (nm in names(bounds)) cat(sprintf("%-5s m=%2d\n", nm, bounds[[nm]]$m))

rk <- singscore::rankGenes(sdmat)
log("rankGenes done")
sc <- sapply(names(bounds), function(nm) {
  bd <- bounds[[nm]]
  s <- singscore::simpleScore(rankData = rk, upSet = bd$genes, centerScore = TRUE)$TotalScore
  names(s) <- colnames(rk)
  s
})
like <- as.data.frame(sc)
names(like) <- paste0(names(bounds), ".like")
like$cell <- rownames(like)
like <- like[, c("cell", paste0(names(bounds), ".like"))]
write.csv(like, file.path(OUT, paste0("repro_like_GSE231489_", tag, ".csv")), row.names = FALSE)

# ---------- compare against official ----------
meta <- read.delim(gzfile(file.path(RAW, "GSE231489_cellMetadata.tsv.gz")),
                   check.names = FALSE, stringsAsFactors = FALSE)
cat("meta rownames head:", head(rownames(meta), 2), "| cols:",
    paste(colnames(meta), collapse = ","), "\n")
stopifnot(!anyDuplicated(rownames(meta)))
m2 <- meta[like$cell, , drop = FALSE]
stopifnot(nrow(m2) == nrow(like), !all(is.na(m2$Neftel_State)))

cat("\n=== per-set Spearman vs official .like ===\n")
for (nm in names(bounds)) {
  off <- m2[[paste0(nm, ".like")]]
  cat(sprintf("%-5s %.4f\n", nm, cor(like[[paste0(nm, ".like")]], off, method = "spearman")))
}
cat("\n=== composite ===\n")
cat(sprintf("MES.like %.4f | NPC.like %.4f\n",
  cor((like$MES1.like + like$MES2.like)/2, m2$MES.like, method = "spearman"),
  cor((like$NPC1.like + like$NPC2.like)/2, m2$NPC.like, method = "spearman")))

am <- names(bounds)[max.col(as.matrix(like[, paste0(names(bounds), ".like")]), ties.method = "first")]
am4 <- am; am4[am %in% c("MES1","MES2")] <- "MES"; am4[am %in% c("NPC1","NPC2")] <- "NPC"
off <- as.character(m2$Neftel_State)
lv <- c("AC","MES","NPC","OPC")
tab <- table(factor(am4, levels = lv), factor(off, levels = lv))
cat("\n=== assignment vs Neftel_State ===\n"); print(tab)
po <- sum(diag(tab)) / sum(tab); pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
cat(sprintf("accuracy=%.4f kappa=%.4f n=%d\n", mean(am4 == off), (po - pe)/(1 - pe), length(off)))
cat("ours:\n"); print(table(am4)); cat("official:\n"); print(table(off))

write.csv(data.frame(cell = like$cell, our_state = am4, our_state6 = am,
                     off_state = off), file.path(OUT, paste0("assign_GSE231489_", tag, ".csv")),
          row.names = FALSE)
log("DONE")
