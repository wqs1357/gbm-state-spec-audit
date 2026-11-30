suppressPackageStartupMessages({ library(Matrix); library(GSVA); library(GSEABase) })
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"

args <- commandArgs(trailingOnly = TRUE)
SIDE <- if (length(args) >= 1) as.integer(args[1]) else 1L
NHALF <- if (length(args) >= 2) as.integer(args[2]) else 10000L

t0 <- Sys.time()
log <- function(...) { cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout()) }
log("SIDE ", SIDE, " n=", NHALF)

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))

set.seed(20261128)
perm <- sample(seq_len(nc))
sidx <- sort(if (SIDE == 1) perm[1:NHALF] else perm[(NHALF + 1):(2 * NHALF)])
log("selected ", length(sidx), " cells, range ", min(sidx), "-", max(sidx))

ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
keep <- jj %in% sidx
sub <- sparseMatrix(i = ii[keep], j = match(jj[keep], sidx), x = xx[keep],
                    dims = c(nr, length(sidx)),
                    dimnames = list(genes, cells_nm[sidx]))
rm(ii, jj, xx, keep); invisible(gc())
log("submatrix nnz=", length(sub@x))

cs <- Matrix::colSums(sub)
sub@x <- log1p(sub@x / rep(cs, diff(sub@p)) * 1e4)
d <- sub; rm(sub, cs); invisible(gc())

cc <- readRDS(file.path(OUT, "cc_148842_full.rds"))
cc <- cc[match(colnames(d), cc$cell), ]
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
  log("block ", k, "/", length(blk), " gsva ", round(as.numeric(difftime(Sys.time(), ta, units = "secs")), 1), "s")
  rm(z, r2); invisible(gc())
}

df <- as.data.frame(t(res)); df <- cbind(cell = rownames(df), df)
write.csv(df, file.path(OUT, sprintf("repro_gsva_half%d.csv", SIDE)), row.names = FALSE)
four <- c(MES1="MES", MES2="MES", NPC1="NPC", NPC2="NPC", AC="AC", OPC="OPC")
am <- rownames(res)[max.col(t(res), ties.method = "first")]
cat("\nhalf ", SIDE, " distribution:\n")
print(round(prop.table(table(four[am])) * 100, 2))
log("DONE half ", SIDE)
