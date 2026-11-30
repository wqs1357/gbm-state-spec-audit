suppressPackageStartupMessages({ library(Matrix); library(GSVA); library(GSEABase) })
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"

args <- commandArgs(trailingOnly = TRUE)
PART  <- if (length(args) >= 1) as.integer(args[1]) else 1L
NPART <- if (length(args) >= 2) as.integer(args[2]) else 4L
KC    <- if (length(args) >= 3) args[3] else "none"

t0 <- Sys.time()
log <- function(...) { cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout()) }
log("PART ", PART, "/", NPART, " kcdf=", KC)

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))
lo <- floor((PART - 1) * nc / NPART) + 1L
hi <- floor(PART * nc / NPART)
log("cells ", lo, "-", hi, " n=", hi - lo + 1L)

ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
keep <- jj >= lo & jj <= hi
sub <- sparseMatrix(i = ii[keep], j = jj[keep] - lo + 1L, x = xx[keep],
                    dims = c(nr, hi - lo + 1L), dimnames = list(genes, cells_nm[lo:hi]))
rm(ii, jj, xx, keep); invisible(gc())

cs <- Matrix::colSums(sub)
sub@x <- log1p(sub@x / rep(cs, diff(sub@p)) * 1e4)
d <- sub; rm(sub, cs); invisible(gc())

cc <- readRDS(file.path(OUT, "cc_148842_full.rds"))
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
  # drop constant rows: sd == 0 breaks kernel density
  z <- z[apply(z, 1, function(v) sd(v) > 0), , drop = FALSE]
  rm(dc, rs); invisible(gc())
  ta <- Sys.time()
  r2 <- gsva(gsvaParam(z, sets, kcdf = KC), verbose = FALSE)
  res[rownames(r2), cb] <- r2
  log("block ", k, "/", length(blk), " ", round(as.numeric(difftime(Sys.time(), ta, units = "secs")), 1),
      "s  finite=", all(is.finite(r2)))
  rm(z, r2); invisible(gc())
}

cat("NA in result:", sum(is.na(res)), "\n")
df <- as.data.frame(t(res)); df <- cbind(cell = rownames(df), df)
write.csv(df, file.path(OUT, sprintf("repro_gsva_%s_part%d.csv", KC, PART)), row.names = FALSE)
four <- c(MES1="MES", MES2="MES", NPC1="NPC", NPC2="NPC", AC="AC", OPC="OPC")
am <- rownames(res)[max.col(t(res), ties.method = "first")]
cat("\n", KC, " part ", PART, " distribution:\n", sep = "")
print(round(prop.table(table(four[am])) * 100, 2))
log("DONE")
