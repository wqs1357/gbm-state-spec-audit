suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(singscore); library(matrixStats)
})

CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_229779_full"
RAW   <- "D:/github/scan 1/原始数据"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))

# ---------- 1. load sparse ----------
dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
log("dims:", nr, "x", nc, "| nnz:", nz)

ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
log("binary read done")

genes <- readLines(file.path(CACHE, "genes.txt"))
cells <- readLines(file.path(CACHE, "cells.txt"))
stopifnot(length(genes) == nr, length(cells) == nc)

cts <- sparseMatrix(i = ii, j = jj, x = xx, dims = c(nr, nc),
                    dimnames = list(genes, cells))
rm(ii, jj, xx); invisible(gc())
log("sparse matrix:", paste(dim(cts), collapse = " x "), "| MB:",
    round(object.size(cts) / 2^20, 1))

# ---------- 2. metadata ----------
meta <- read.delim(file.path(RAW, "GSE229779_cellMetadata.tsv.gz"),
                   check.names = FALSE, stringsAsFactors = FALSE)
log("meta:", paste(dim(meta), collapse = " x "))
cat("meta columns:", paste(colnames(meta), collapse = " | "), "\n")
cat("Neftel_State table:\n"); print(table(meta$Neftel_State))

# cell names live in the cellID column; rownames are just 1,2,3...
stopifnot(!anyDuplicated(meta$cellID))
rownames(meta) <- meta$cellID
miss <- setdiff(colnames(cts), meta$cellID)
cat("cells missing from meta:", length(miss), "\n")
stopifnot(length(miss) == 0)
meta <- meta[colnames(cts), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(cts)))
cat("meta aligned to matrix columns\n")

# ---------- 3. pipeline ----------
obj <- CreateSeuratObject(counts = cts, project = "GSE229779", min.cells = 0, min.features = 0)
rm(cts); invisible(gc())
log("object:", paste(dim(obj), collapse = " x "))

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, verbose = FALSE)
log("normalized + cell cycle")

# ---------- 4. pass 1: per-gene regression stats over ALL cells ----------
d <- GetAssayData(obj, assay = "RNA", layer = "data")
n <- ncol(d); p <- nrow(d)
X <- cbind(1, obj$G2M.Score, obj$S.Score)
xbar <- colMeans(X)
XtX <- crossprod(X)
XtX_inv <- solve(XtX)

beta <- matrix(0, nrow = 3, ncol = p, dimnames = list(NULL, rownames(d)))
mu_r <- numeric(p); sd_r <- numeric(p)

step <- 2000L
gblocks <- split(seq_len(p), ceiling(seq_len(p) / step))
for (k in seq_along(gblocks)) {
  g <- gblocks[[k]]
  yt <- t(as.matrix(d[g, , drop = FALSE]))          # cells x genes
  sy  <- colSums(yt)
  sy2 <- colSums(yt^2)
  Xty <- crossprod(X, yt)                           # 3 x genes
  b <- XtX_inv %*% Xty                              # 3 x genes
  m <- as.numeric(sy) / n - as.numeric(xbar %*% b)  # residual mean
  ss <- as.numeric(sy2) - 2 * as.numeric(colSums(b * Xty)) +
        as.numeric(colSums(b * (XtX %*% b)))
  v <- (ss - n * m^2) / (n - 1)
  v[v <= 0] <- 1e-8
  beta[, g] <- b; mu_r[g] <- m; sd_r[g] <- sqrt(v)
  rm(yt); if (k %% 4 == 0) { invisible(gc()); log("pass1 block", k, "/", length(gblocks)) }
}
rm(d); invisible(gc())
log("pass1 done | sd range:", round(min(sd_r), 4), "-", round(max(sd_r), 4))

# ---------- 5. pass 2: per-cell-block scaling + ranking + scoring ----------
d <- GetAssayData(obj, assay = "RNA", layer = "data")
tumor <- which(!is.na(meta$Neftel_State) & meta$Neftel_State != "Non-Neoplastic")
log("tumor cells:", length(tumor))

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
bounds <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  g <- intersect(g, rownames(d))
  m <- length(g)
  list(genes = g, m = m,
       low = (m + 1) / 2, up = (2 * p - m + 1) / 2)
})
cat("\n--- gene set hits (background genes:", p, ") ---\n")
for (nm in names(bounds)) cat(sprintf("%-5s m=%2d\n", nm, bounds[[nm]]$m))

cstep <- 3000L
cblocks <- split(tumor, ceiling(seq_along(tumor) / cstep))
res <- matrix(NA_real_, nrow = ncol(d), ncol = 6,
              dimnames = list(colnames(d), names(bounds)))

for (k in seq_along(cblocks)) {
  cb <- cblocks[[k]]
  dc <- as.matrix(d[, cb, drop = FALSE])            # genes x cells_block
  Xb <- X[cb, , drop = FALSE] %*% beta              # cells_block x genes
  rs <- t(dc) - Xb                                  # cells_block x genes
  z  <- t(rs)                                       # genes x cells_block
  z  <- sweep(z, 1, mu_r, "-")
  z  <- sweep(z, 1, sd_r, "/")
  z[z > 10] <- 10; z[z < -10] <- -10
  rk <- matrixStats::colRanks(z, ties.method = "min", preserveShape = TRUE)
  rownames(rk) <- rownames(z)
  for (nm in names(bounds)) {
    bd <- bounds[[nm]]
    gs <- rk[bd$genes, , drop = FALSE]
    sc <- colMeans(gs)
    sc <- (sc - bd$low) / (bd$up - bd$low)
    res[cb, nm] <- sc - 0.5
  }
  rm(dc, Xb, rs, z, rk); invisible(gc())
  log("pass2 block", k, "/", length(cblocks))
}

res <- res[tumor, , drop = FALSE]
like <- as.data.frame(res)
names(like) <- paste0(names(bounds), ".like")
like$cell <- rownames(like)
like <- like[, c("cell", paste0(names(bounds), ".like"))]
write.csv(like, file.path(OUT, "repro_like_GSE229779.csv"), row.names = FALSE)

cat("\n=== score summaries ===\n")
print(round(sapply(like[, -1], function(v) c(mean = mean(v), sd = sd(v),
                                             min = min(v), max = max(v))), 4))

# ---------- 6. assignment vs official ----------
am <- names(bounds)[max.col(as.matrix(like[, paste0(names(bounds), ".like")]), ties.method = "first")]
am4 <- am
am4[am %in% c("MES1", "MES2")] <- "MES"
am4[am %in% c("NPC1", "NPC2")] <- "NPC"
off <- meta[like$cell, "Neftel_State"]

cat("\n=== assignment vs Neftel_State ===\n")
lv <- c("AC", "MES", "NPC", "OPC")
tab <- table(factor(am4, levels = lv), factor(off, levels = lv))
print(tab)
po <- sum(diag(tab)) / sum(tab)
pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
cat(sprintf("accuracy=%.4f kappa=%.4f n=%d\n", mean(am4 == off), (po - pe)/(1 - pe), length(off)))
cat("ours:\n"); print(table(am4))
cat("official:\n"); print(table(off))

acc6 <- NA_real_   # official metadata has no Neftel_State2 column
cat("six-way accuracy: not available (no Neftel_State2 in official metadata)\n")

write.csv(data.frame(cell = like$cell, our_state = am4, our_state6 = am,
                     off_state = as.character(off)),
          file.path(OUT, "assign_GSE229779.csv"), row.names = FALSE)
log("DONE")
