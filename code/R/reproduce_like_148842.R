suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(singscore); library(matrixStats)
})
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
PKG   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/code/scFOCAL_pkg"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MODE <- commandArgs(trailingOnly = TRUE)
if (length(MODE) == 0) MODE <- "global"
MODE <- MODE[1]
cat("MODE =", MODE, "\n")
t0 <- Sys.time()
log <- function(...) {
  cat(sprintf("[%6.2f min] %s\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))
  flush(stdout())
}

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
log("dims:", nr, "x", nc, "| nnz:", nz)
ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))
cts <- sparseMatrix(i = ii, j = jj, x = xx, dims = c(nr, nc),
                    dimnames = list(genes, cells_nm))
rm(ii, jj, xx); invisible(gc())

obj <- CreateSeuratObject(counts = cts, project = "GSE148842", min.cells = 0, min.features = 0)
rm(cts); invisible(gc())
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes,
                        verbose = FALSE)
log("normalized + cell cycle")

d <- GetAssayData(obj, assay = "RNA", layer = "data")
n <- ncol(d); p <- nrow(d)
X <- cbind(1, obj$G2M.Score, obj$S.Score)
samp <- sub("_.*$", "", colnames(d))
pid <- factor(samp)

if (MODE == "sample") {
  pl <- levels(pid); idxl <- lapply(pl, function(g) which(pid == g)); nq <- length(pl)
} else {
  pl <- "ALL"; idxl <- list(seq_len(n)); nq <- 1L
}
log("groups:", nq)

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
  rm(yt); if (k %% 10 == 0) { invisible(gc()); log("pass1 block", k, "/", length(gblocks)) }
}
log("pass1 done")

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
bounds <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  g <- intersect(g, rownames(d))
  list(genes = g, m = length(g), low = (length(g) + 1) / 2, up = (2 * p - length(g) + 1) / 2)
})
cat("\n--- gene set hits ---\n"); for (nm in names(bounds)) cat(sprintf("%-5s m=%2d\n", nm, bounds[[nm]]$m))

e_lm <- new.env(); load(file.path(PKG, "LINCS.ResponseSigs.rda"), envir = e_lm)
lm_genes <- intersect(setdiff(colnames(e_lm$LINCS.ResponseSigs), "Genes"), rownames(d))
cat("landmark present:", length(lm_genes), "/960\n")
z_lm <- matrix(NA_real_, nrow = length(lm_genes), ncol = n,
               dimnames = list(lm_genes, colnames(d)))

qidx <- if (MODE == "sample") as.integer(pid) else rep(1L, n)
res <- matrix(NA_real_, nrow = n, ncol = 6, dimnames = list(colnames(d), names(bounds)))
cstep <- 3000L
cblocks <- split(seq_len(n), ceiling(seq_len(n) / cstep))
for (k in seq_along(cblocks)) {
  cb <- cblocks[[k]]
  dc <- as.matrix(d[, cb, drop = FALSE])
  Xb <- X[cb, , drop = FALSE]
  rs <- t(dc)
  for (q in unique(qidx[cb])) {
    sel <- which(qidx[cb] == q)
    rs[sel, ] <- rs[sel, , drop = FALSE] - Xb[sel, , drop = FALSE] %*% beta[, , q]
  }
  z <- t(rs)
  for (q in unique(qidx[cb])) {
    sel <- which(qidx[cb] == q)
    z[, sel] <- sweep(z[, sel, drop = FALSE], 1, mu_r[, q], "-")
    z[, sel] <- sweep(z[, sel, drop = FALSE], 1, sd_r[, q], "/")
  }
  z[z > 10] <- 10; z[z < -10] <- -10
  z_lm[, cb] <- z[lm_genes, , drop = FALSE]
  rk <- matrixStats::colRanks(z, ties.method = "min", preserveShape = TRUE)
  rownames(rk) <- rownames(z)
  for (nm in names(bounds)) {
    bd <- bounds[[nm]]
    sc <- colMeans(rk[bd$genes, , drop = FALSE])
    res[cb, nm] <- (sc - bd$low) / (bd$up - bd$low) - 0.5
  }
  rm(dc, Xb, rs, z, rk); invisible(gc())
  log("pass2 block", k, "/", length(cblocks))
}

saveRDS(z_lm, file.path(OUT, paste0("z_lm_148842_", MODE, ".rds")))
log("landmark z cached: ", paste(dim(z_lm), collapse = " x")); rm(z_lm); invisible(gc())

like <- as.data.frame(res); names(like) <- paste0(names(bounds), ".like")
like$cell <- rownames(like)
like <- like[, c("cell", paste0(names(bounds), ".like"))]
write.csv(like, file.path(OUT, paste0("repro_like_GSE148842_", MODE, ".csv")), row.names = FALSE)

m <- as.matrix(res)
am <- colnames(m)[max.col(m, ties.method = "first")]
am4 <- c(AC = "AC", MES1 = "MES", MES2 = "MES", NPC1 = "NPC", NPC2 = "NPC", OPC = "OPC")[am]
cat("\n--- state distribution (", MODE, ") ---\n"); print(table(am4))
cat("shares:\n"); print(round(prop.table(table(am4)) * 100, 2))
ass <- data.frame(cell = rownames(m), our_state = as.character(am4),
                  our_state6 = am, sample = samp, stringsAsFactors = FALSE)
write.csv(ass, file.path(OUT, paste0("assign_GSE148842_", MODE, ".csv")), row.names = FALSE)
cat("\n--- per sample state share ---\n")
print(round(prop.table(table(samp, am4), 1) * 100, 1))
log("DONE")
