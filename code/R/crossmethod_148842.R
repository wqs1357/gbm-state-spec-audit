suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(AUCell); library(GSVA); library(GSEABase)
})
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"

args <- commandArgs(trailingOnly = TRUE)
TAG  <- if (length(args) >= 1) args[1] else "probe"
NSUB <- if (length(args) >= 2) args[2] else "2000"
METH <- if (length(args) >= 3) args[3] else "all"   # all | aucell | ssgsea | gsva
NPROC <- if (length(args) >= 4) as.integer(args[4]) else 1L
BPP <- if (NPROC > 1L) {
  suppressPackageStartupMessages(library(BiocParallel))
  SnowParam(NPROC, type = "SOCK", progressbar = FALSE, RNGseed = 20261127)
} else NULL

t0 <- Sys.time()
log <- function(...) {
  cat(sprintf("[%6.2f min] %s\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))
  flush(stdout())
}
log("TAG=", TAG, " NSUB=", NSUB)

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))
cts <- sparseMatrix(i = ii, j = jj, x = xx, dims = c(nr, nc),
                    dimnames = list(genes, cells_nm))
rm(ii, jj, xx); invisible(gc())
log("matrix ", nr, "x", nc)

obj <- CreateSeuratObject(counts = cts, min.cells = 0, min.features = 0)
rm(cts); invisible(gc())
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, verbose = FALSE)
d <- GetAssayData(obj, assay = "RNA", layer = "data")
log("normalized + cell cycle")

bkey <- file.path(OUT, "beta_148842_global_regress.rds")
FIT <- readRDS(bkey)
beta <- FIT$beta; mu_r <- FIT$mu_r; sd_r <- FIT$sd_r
log("beta loaded")

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
sets <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  intersect(g, rownames(d))
})
for (nm in names(sets)) cat(sprintf("  %-5s m=%d\n", nm, length(sets[[nm]])))

if (grepl(":", NSUB, fixed = TRUE)) {
  rng  <- as.integer(strsplit(NSUB, ":", fixed = TRUE)[[1]])
  sidx <- seq_len(ncol(d))[rng[1]:rng[2]]
} else if (as.integer(NSUB) < ncol(d)) {
  set.seed(20261127)
  sidx <- sort(sample(seq_len(ncol(d)), as.integer(NSUB)))
} else {
  sidx <- seq_len(ncol(d))
}
X <- cbind(1, obj$G2M.Score, obj$S.Score)
log("cells used ", length(sidx), " / ", ncol(d))

auc_res  <- matrix(NA_real_, length(sets), length(sidx),
                   dimnames = list(names(sets), colnames(d)[sidx]))
ssg_res  <- auc_res; gsva_res <- auc_res

step <- 2000L
blk <- split(seq_along(sidx), ceiling(seq_along(sidx) / step))
for (k in seq_along(blk)) {
  pos <- blk[[k]]
  cb <- sidx[pos]
  dc <- as.matrix(d[, cb, drop = FALSE]); Xb <- X[cb, , drop = FALSE]
  rs <- t(dc)
  rs <- rs - Xb %*% beta[, , 1]
  z <- t(rs)
  z <- sweep(z, 1, mu_r[, 1], "-")
  z <- sweep(z, 1, sd_r[, 1], "/")
  z[z > 10] <- 10; z[z < -10] <- -10
  rownames(z) <- rownames(d)
  rm(dc, Xb, rs); invisible(gc())

  ta <- Sys.time()
  if (METH %in% c("all", "aucell")) {
    rk <- AUCell_buildRankings(z, plotStats = FALSE, verbose = FALSE)
    ac <- AUCell_calcAUC(sets, rk, aucMaxRank = round(nrow(z) * 0.05), verbose = FALSE)
    auc_res[, pos] <- ac@assays@data$AUC
    rm(rk, ac); invisible(gc())
  }
  dt_auc <- as.numeric(difftime(Sys.time(), ta, units = "secs"))

  ta <- Sys.time()
  if (METH %in% c("all", "ssgsea")) {
    r1 <- gsva(ssgseaParam(z, sets, normalize = TRUE), verbose = FALSE)
    ssg_res[, pos] <- r1[rownames(auc_res), , drop = FALSE]
    rm(r1); invisible(gc())
  }
  dt_ssg <- as.numeric(difftime(Sys.time(), ta, units = "secs"))

  ta <- Sys.time()
  if (METH %in% c("all", "gsva")) {
    r2 <- if (is.null(BPP)) gsva(gsvaParam(z, sets, kcdf = "Gaussian"), verbose = FALSE)
          else gsva(gsvaParam(z, sets, kcdf = "Gaussian"), BPPARAM = BPP, verbose = FALSE)
    gsva_res[, pos] <- r2[rownames(auc_res), , drop = FALSE]
    rm(r2); invisible(gc())
  }
  dt_gs <- as.numeric(difftime(Sys.time(), ta, units = "secs"))

  log("block ", k, "/", length(blk), " | AUCell ", round(dt_auc, 1),
      "s | ssgsea ", round(dt_ssg, 1), "s | gsva ", round(dt_gs, 1), "s | METH=", METH)
  rm(z); invisible(gc())
}

suf <- if (TAG == "full") "" else if (grepl(":", NSUB, fixed = TRUE)) paste0("_", TAG) else paste0("_sub", length(sidx))
wr <- function(m, nm) {
  df <- as.data.frame(t(m)); df <- cbind(cell = rownames(df), df)
  write.csv(df, file.path(OUT, sprintf("repro_%s_148842_global%s.csv", nm, suf)), row.names = FALSE)
}
if (METH %in% c("all", "aucell")) wr(auc_res, "aucell")
if (METH %in% c("all", "ssgsea")) wr(ssg_res, "ssgsea")
if (METH %in% c("all", "gsva"))   wr(gsva_res, "gsva")

four <- c(MES1 = "MES", MES2 = "MES", NPC1 = "NPC", NPC2 = "NPC", AC = "AC", OPC = "OPC")
for (nm in c("aucell", "ssgsea", "gsva")) {
  m <- switch(nm, aucell = auc_res, ssgsea = ssg_res, gsva = gsva_res)
  am <- rownames(m)[max.col(t(m), ties.method = "first")]
  cat("\n--- ", nm, " state distribution ---\n")
  print(round(prop.table(table(four[am])) * 100, 2))
}
log("DONE ", TAG)
