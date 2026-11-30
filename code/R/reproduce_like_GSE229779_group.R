suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(singscore); library(matrixStats)
})

CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_229779_full"
RAW   <- "D:/github/scan 1/原始数据"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MODE <- commandArgs(trailingOnly = TRUE)
if (length(MODE) == 0) MODE <- "group"   # group | global
MODE <- MODE[1]
cat("MODE =", MODE, "\n")

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
log("dims:", nr, "x", nc, "| nnz:", nz)

ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
genes <- readLines(file.path(CACHE, "genes.txt"))
cells <- readLines(file.path(CACHE, "cells.txt"))
cts <- sparseMatrix(i = ii, j = jj, x = xx, dims = c(nr, nc),
                    dimnames = list(genes, cells))
rm(ii, jj, xx); invisible(gc())

meta <- read.delim(file.path(RAW, "GSE229779_cellMetadata.tsv.gz"),
                   check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(meta$cellID))
rownames(meta) <- meta$cellID
meta <- meta[colnames(cts), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(cts)))
cat("patientID table:\n"); print(table(meta$patientID, meta$Neftel_State))

tumor <- which(!is.na(meta$Neftel_State) & meta$Neftel_State != "Non-Neoplastic")
cat("tumor cells:", length(tumor), "\n")

obj <- CreateSeuratObject(counts = cts, project = "GSE229779", min.cells = 0, min.features = 0)
rm(cts); invisible(gc())
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, verbose = FALSE)
log("normalized + cell cycle")

d <- GetAssayData(obj, assay = "RNA", layer = "data")
n <- ncol(d); p <- nrow(d)
X <- cbind(1, obj$G2M.Score, obj$S.Score)

pid <- factor(meta$patientID)
pl <- levels(pid)
idxl <- lapply(pl, function(g) which(pid == g))
nq <- length(pl)
if (MODE == "tumor") {
  pl <- "TUMOR"; idxl <- list(tumor); nq <- 1L
} else if (MODE == "global") {
  pl <- "ALL"; idxl <- list(seq_len(n)); nq <- 1L
} else {
  pl <- levels(pid); idxl <- lapply(pl, function(g) which(pid == g)); nq <- length(pl)
}

beta <- array(0, dim = c(3, p, nq))
mu_r <- matrix(0, nrow = p, ncol = nq)
sd_r <- matrix(0, nrow = p, ncol = nq)

step <- 2000L
gblocks <- split(seq_len(p), ceiling(seq_len(p) / step))
for (k in seq_along(gblocks)) {
  g <- gblocks[[k]]
  yt <- t(as.matrix(d[g, , drop = FALSE]))
  for (q in seq_len(nq)) {
    idx <- idxl[[q]]
    ys <- yt[idx, , drop = FALSE]
    Xq <- X[idx, , drop = FALSE]
    xbar <- colMeans(Xq); XtX <- crossprod(Xq); inv <- solve(XtX)
    Xty <- crossprod(Xq, ys)
    b <- inv %*% Xty
    m <- as.numeric(colSums(ys)) / length(idx) - as.numeric(xbar %*% b)
    ss <- as.numeric(colSums(ys^2)) - 2 * as.numeric(colSums(b * Xty)) +
          as.numeric(colSums(b * (XtX %*% b)))
    v <- (ss - length(idx) * m^2) / (length(idx) - 1)
    v[v <= 0] <- 1e-8
    beta[, g, q] <- b; mu_r[g, q] <- m; sd_r[g, q] <- sqrt(v)
  }
  rm(yt); if (k %% 6 == 0) { invisible(gc()); log("pass1 block", k, "/", length(gblocks)) }
}
log("pass1 done (", MODE, ")")

d <- GetAssayData(obj, assay = "RNA", layer = "data")
log("pass2 input ready")

# --- landmark z cache, needed downstream for cell-drug connectivity ---
e_lm <- new.env()
load("D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/code/scFOCAL_pkg/LINCS.ResponseSigs.rda", envir = e_lm)
lm_all <- setdiff(colnames(e_lm$LINCS.ResponseSigs), "Genes")
lm_genes <- intersect(lm_all, rownames(d))
cat(sprintf("landmark genes present: %d / %d\n", length(lm_genes), length(lm_all)))
z_lm <- matrix(NA_real_, nrow = length(lm_genes), ncol = ncol(d),
               dimnames = list(lm_genes, colnames(d)))

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
bounds <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  g <- intersect(g, rownames(d))
  m <- length(g)
  list(genes = g, m = m, low = (m + 1) / 2, up = (2 * p - m + 1) / 2)
})
cat("\n--- gene set hits ---\n")
for (nm in names(bounds)) cat(sprintf("%-5s m=%2d\n", nm, bounds[[nm]]$m))

qidx <- if (MODE %in% c("global", "tumor")) rep(1L, n) else as.integer(pid)

res <- matrix(NA_real_, nrow = n, ncol = 6, dimnames = list(colnames(d), names(bounds)))
cstep <- 3000L
cblocks <- split(tumor, ceiling(seq_along(tumor) / cstep))
for (k in seq_along(cblocks)) {
  cb <- cblocks[[k]]
  dc <- as.matrix(d[, cb, drop = FALSE])
  Xb <- X[cb, , drop = FALSE]
  rs <- t(dc)                                  # cells x genes
  for (q in unique(qidx[cb])) {
    sel <- which(qidx[cb] == q)
    rs[sel, ] <- rs[sel, , drop = FALSE] - Xb[sel, , drop = FALSE] %*% beta[, , q]
  }
  z <- t(rs)                                   # genes x cells
  for (q in unique(qidx[cb])) {
    sel <- which(qidx[cb] == q)
    z[, sel] <- sweep(z[, sel, drop = FALSE], 1, mu_r[, q], "-")
    z[, sel] <- sweep(z[, sel, drop = FALSE], 1, sd_r[, q], "/")
  }
  z[z > 10] <- 10; z[z < -10] <- -10
  rk <- matrixStats::colRanks(z, ties.method = "min", preserveShape = TRUE)
  rownames(rk) <- rownames(z)
  for (nm in names(bounds)) {
    bd <- bounds[[nm]]
    sc <- colMeans(rk[bd$genes, , drop = FALSE])
    res[cb, nm] <- (sc - bd$low) / (bd$up - bd$low) - 0.5
  }
  z_lm[, cb] <- z[lm_genes, , drop = FALSE]
  rm(dc, Xb, rs, z, rk); invisible(gc())
  log("pass2 block", k, "/", length(cblocks))
}

res <- res[tumor, , drop = FALSE]
saveRDS(z_lm, file.path(OUT, paste0("z_lm_229779_", MODE, ".rds")))
log("landmark z cached: ", paste(dim(z_lm), collapse = " x ")); rm(z_lm); invisible(gc())
like <- as.data.frame(res)
names(like) <- paste0(names(bounds), ".like")
like$cell <- rownames(like)
like <- like[, c("cell", paste0(names(bounds), ".like"))]
write.csv(like, file.path(OUT, paste0("repro_like_GSE229779_", MODE, ".csv")), row.names = FALSE)

cat("\n=== score summaries ===\n")
print(round(sapply(like[, -1], function(v) c(mean = mean(v), sd = sd(v),
                                             min = min(v), max = max(v))), 4))

am <- names(bounds)[max.col(as.matrix(like[, paste0(names(bounds), ".like")]), ties.method = "first")]
am4 <- am
am4[am %in% c("MES1", "MES2")] <- "MES"
am4[am %in% c("NPC1", "NPC2")] <- "NPC"
off <- meta[like$cell, "Neftel_State"]
lv <- c("AC", "MES", "NPC", "OPC")
tab <- table(factor(am4, levels = lv), factor(off, levels = lv))
cat("\n=== assignment vs Neftel_State ===\n"); print(tab)
po <- sum(diag(tab)) / sum(tab); pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
cat(sprintf("accuracy=%.4f kappa=%.4f n=%d\n", mean(am4 == off), (po - pe)/(1 - pe), length(off)))
cat("ours:\n"); print(table(am4))
cat("official:\n"); print(table(off))

cat("\n=== per patient accuracy ===\n")
pt <- meta[like$cell, "patientID"]
print(round(tapply(as.integer(am4 == off), pt, mean), 4))

write.csv(data.frame(cell = like$cell, our_state = am4, our_state6 = am,
                     off_state = as.character(off), patient = as.character(pt)),
          file.path(OUT, paste0("assign_GSE229779_", MODE, ".csv")), row.names = FALSE)
log("DONE")
