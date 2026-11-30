suppressPackageStartupMessages({ library(Matrix); library(GSVA); library(GSEABase) })
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"

args <- commandArgs(trailingOnly = TRUE)
PART  <- if (length(args) >= 1) as.integer(args[1]) else 1L
NPART <- if (length(args) >= 2) as.integer(args[2]) else 4L

t0 <- Sys.time()
log <- function(...) { cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout()) }
log("PART ", PART, "/", NPART)

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))

# index range this part owns (1-based, inclusive)
lo <- floor((PART - 1) * nc / NPART) + 1L
hi <- floor(PART * nc / NPART)
log("cell range ", lo, "-", hi, " (n=", hi - lo + 1L, ")")

ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
keep <- jj >= lo & jj <= hi
sub <- sparseMatrix(i = ii[keep], j = jj[keep] - lo + 1L, x = xx[keep],
                    dims = c(nr, hi - lo + 1L),
                    dimnames = list(genes, cells_nm[lo:hi]))
rm(ii, jj, xx, keep); invisible(gc())
log("submatrix ", nr, "x", ncol(sub), " nnz=", length(sub@x))

# LogNormalize (per-cell, identical to Seurat LogNormalize)
cs <- Matrix::colSums(sub)
sub@x <- log1p(sub@x / rep(cs, diff(sub@p)) * 1e4)
d <- sub; rm(sub, cs); invisible(gc())
log("normalized")

cc <- readRDS(file.path(OUT, "cc_148842_full.rds"))
if (!all(cells_nm[lo:hi] %in% cc$cell)) stop("cc mismatch")
cc <- cc[match(cells_nm[lo:hi], cc$cell), ]
X <- cbind(1, cc$G2M, cc$S)

FIT <- readRDS(file.path(OUT, "beta_148842_global_regress.rds"))
beta <- FIT$beta; mu_r <- FIT$mu_r; sd_r <- FIT$sd_r

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
sets <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  intersect(g, rownames(d))
})
cat(sprintf("sets m: %s\n", paste(names(sets), lengths(sets), sep="=", collapse=" ")))

res <- matrix(NA_real_, length(sets), ncol(d), dimnames = list(names(sets), colnames(d)))
step <- 600L
blk <- split(seq_len(ncol(d)), ceiling(seq_len(ncol(d)) / step))
for (k in seq_along(blk)) {
  cb <- blk[[k]]
  dc <- as.matrix(d[, cb, drop = FALSE])
  rs <- t(dc) - X[cb, , drop = FALSE] %*% beta[, , 1]
  z <- t(rs)
  z <- sweep(z, 1, mu_r[, 1], "-")
  z <- sweep(z, 1, sd_r[, 1], "/")
  z[z > 10] <- 10; z[z < -10] <- -10
  rownames(z) <- rownames(d)
  rm(dc, rs); invisible(gc())
  ta <- Sys.time()
  r2 <- gsva(gsvaParam(z, sets, kcdf = "Gaussian"), verbose = FALSE)
  res[, cb] <- r2[rownames(res), , drop = FALSE]
  dt <- as.numeric(difftime(Sys.time(), ta, units = "secs"))
  log("block ", k, "/", length(blk), " gsva ", round(dt, 1), "s")
  rm(z, r2); invisible(gc())
}

df <- as.data.frame(t(res)); df <- cbind(cell = rownames(df), df)
write.csv(df, file.path(OUT, sprintf("repro_gsva_full_part%d.csv", PART)), row.names = FALSE)
four <- c(MES1="MES", MES2="MES", NPC1="NPC", NPC2="NPC", AC="AC", OPC="OPC")
am <- rownames(res)[max.col(t(res), ties.method = "first")]
cat("\npart ", PART, " distribution:\n")
print(round(prop.table(table(four[am])) * 100, 2))
log("DONE part ", PART)
