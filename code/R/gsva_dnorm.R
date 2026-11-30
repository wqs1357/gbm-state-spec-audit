suppressPackageStartupMessages({ library(Matrix); library(GSVA); library(GSEABase) })
CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_148842"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"

args <- commandArgs(trailingOnly = TRUE)
NSUB <- if (length(args) >= 1) as.integer(args[1]) else 8000L
KC   <- if (length(args) >= 2) args[2] else "Gaussian"

t0 <- Sys.time()
log <- function(...) { cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout()) }
log("input=logCPM  kcdf=", KC, "  NSUB=", NSUB)

dims <- scan(file.path(CACHE, "dims.txt"), what = integer(), quiet = TRUE)
nr <- dims[1]; nc <- dims[2]; nz <- dims[3]
genes <- readLines(file.path(CACHE, "genes.txt"))
cells_nm <- readLines(file.path(CACHE, "cells.txt"))
set.seed(20261127)
sidx <- sort(sample(seq_len(nc), NSUB))

ii <- readBin(file.path(CACHE, "i.bin"), integer(), n = nz) + 1L
jj <- readBin(file.path(CACHE, "j.bin"), integer(), n = nz) + 1L
xx <- readBin(file.path(CACHE, "x.bin"), numeric(), n = nz, size = 4)
keep <- jj %in% sidx
sub <- sparseMatrix(i = ii[keep], j = match(jj[keep], sidx), x = xx[keep],
                    dims = c(nr, length(sidx)), dimnames = list(genes, cells_nm[sidx]))
rm(ii, jj, xx, keep); invisible(gc())

# log-normalized expression (Seurat-equivalent), NO regression
cs <- Matrix::colSums(sub)
sub@x <- log1p(sub@x / rep(cs, diff(sub@p)) * 1e4)
d <- sub; rm(sub, cs); invisible(gc())
d <- d[apply(d, 1, function(v) sd(v) > 0), , drop = FALSE]
log("expr ", nrow(d), "x", ncol(d))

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
  ta <- Sys.time()
  r2 <- gsva(gsvaParam(as.matrix(d[, cb, drop = FALSE]), sets, kcdf = KC), verbose = FALSE)
  res[rownames(r2), cb] <- r2
  log("block ", k, "/", length(blk), " ", round(as.numeric(difftime(Sys.time(), ta, units = "secs")), 1),
      "s finite=", all(is.finite(r2)))
  invisible(gc())
}

cat("NA in result:", sum(is.na(res)), "\n")
df <- as.data.frame(t(res)); df <- cbind(cell = rownames(df), df)
write.csv(df, file.path(OUT, sprintf("repro_gsva_dnorm_sub%d.csv", NSUB)), row.names = FALSE)
four <- c(MES1="MES", MES2="MES", NPC1="NPC", NPC2="NPC", AC="AC", OPC="OPC")
am <- rownames(res)[max.col(t(res), ties.method = "first")]
cat("\nlogCPM input distribution:\n"); print(round(prop.table(table(four[am])) * 100, 2))
log("DONE")
