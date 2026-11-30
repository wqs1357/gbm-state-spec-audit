# GSE231489 实现自由度 4 格：global × {all,detected} × {regress,none}
# 与 GSE148842 的四个 global 格同口径（同解析公式、同 singscore 手工式）
# 用法: Rscript grid_231489.R <BG:all|detected> <CC:regress|none>
suppressPackageStartupMessages({
  library(Matrix); library(matrixStats); library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
BG <- if (length(args) >= 1) args[1] else "all"
CC <- if (length(args) >= 2) args[2] else "regress"
stopifnot(BG %in% c("all", "detected"), CC %in% c("regress", "none"))

CACHE <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/cache_231489"
OUT   <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
RAW   <- "D:/github/scan 1/原始数据"
tag   <- sprintf("global_%s_%s", BG, CC)

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout())
log("BG=", BG, " CC=", CC, " tag=", tag)

prep <- readRDS(file.path(CACHE, "prep_231489.rds"))
d <- prep$data; S <- prep$S; G2M <- prep$G2M
n <- ncol(d); p_all <- nrow(d)
keep_g <- if (BG == "detected") prep$detected else seq_len(p_all)
bg_size <- length(keep_g)
log("p_all=", p_all, " | keep=", bg_size, " | n=", n)

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
bounds <- lapply(sig, function(col) {
  g <- unique(as.character(col)); g <- g[!is.na(g) & g != ""]
  g <- intersect(g, rownames(d)[keep_g])
  list(genes = g, m = length(g), low = (length(g) + 1) / 2,
       up = (2 * bg_size - length(g) + 1) / 2)
})
cat("\n--- gene set hits (bg =", BG, ") ---\n")
for (nm in names(bounds)) cat(sprintf("%-5s m=%2d  low=%.1f  up=%.1f\n",
  nm, bounds[[nm]]$m, bounds[[nm]]$low, bounds[[nm]]$up))

X <- if (CC == "regress") cbind(1, G2M, S) else cbind(rep(1, n))

# ---- pass 1: 每基因的 beta / 残差均值 / 残差 SD（全局单组）----
beta <- matrix(0, nrow = ncol(X), ncol = p_all)
mu_r <- numeric(p_all); sd_r <- numeric(p_all)
XtX_inv <- solve(crossprod(X)); xbar <- colMeans(X)
step <- 2000L
gb <- split(seq_len(p_all), ceiling(seq_len(p_all) / step))
for (k in seq_along(gb)) {
  g <- gb[[k]]
  yt <- as.matrix(t(d[g, , drop = FALSE]))          # cells x genes
  Xty <- crossprod(X, yt); b <- XtX_inv %*% Xty
  ss <- as.numeric(colSums(yt^2)) - 2 * as.numeric(colSums(b * Xty)) +
        as.numeric(colSums(b * (crossprod(X) %*% b)))
  mm <- as.numeric(colSums(yt)) / n - as.numeric(xbar %*% b)
  v <- (ss - n * mm^2) / (n - 1); v[v <= 0] <- 1e-8
  beta[, g] <- b; mu_r[g] <- mm; sd_r[g] <- sqrt(v)
  rm(yt); if (k %% 5 == 0) { invisible(gc()); log("pass1 block ", k, "/", length(gb)) }
}
log("pass1 done")

# ---- pass 2: 打分（按细胞块）----
res <- matrix(NA_real_, nrow = n, ncol = length(bounds),
              dimnames = list(colnames(d), names(bounds)))
cstep <- 3000L
cb_ <- split(seq_len(n), ceiling(seq_len(n) / cstep))
for (k in seq_along(cb_)) {
  cb <- cb_[[k]]
  dc <- as.matrix(d[, cb, drop = FALSE]); Xb <- X[cb, , drop = FALSE]
  rs <- Xb %*% beta
  z <- as.matrix(dc) - t(rs)                          # genes x cells
  z <- sweep(z, 1, mu_r, "-"); z <- sweep(z, 1, sd_r, "/")
  z[z > 10] <- 10; z[z < -10] <- -10
  rk <- matrixStats::colRanks(z[keep_g, , drop = FALSE],
                              ties.method = "min", preserveShape = TRUE)
  rownames(rk) <- rownames(d)[keep_g]
  for (nm in names(bounds)) {
    bd <- bounds[[nm]]
    sc <- colMeans(rk[bd$genes, , drop = FALSE])
    res[cb, nm] <- (sc - bd$low) / (bd$up - bd$low) - 0.5
  }
  rm(dc, Xb, rs, z, rk); invisible(gc())
  log("pass2 block ", k, "/", length(cb_))
}

like <- as.data.frame(res); names(like) <- paste0(names(bounds), ".like")
like$cell <- rownames(like); like <- like[, c("cell", paste0(names(bounds), ".like"))]
write.csv(like, file.path(OUT, paste0("repro_like_231489_", tag, ".csv")), row.names = FALSE)

m <- as.matrix(res); am <- colnames(m)[max.col(m, ties.method = "first")]
am4 <- c(AC = "AC", MES1 = "MES", MES2 = "MES", NPC1 = "NPC", NPC2 = "NPC", OPC = "OPC")[am]
cat("\n--- state distribution (", tag, ") ---\n"); print(table(am4))
print(round(prop.table(table(am4)) * 100, 2))

meta <- read.delim(file.path(RAW, "GSE231489_cellMetadata.tsv.gz"),
                   check.names = FALSE, stringsAsFactors = FALSE, row.names = 1)
common <- intersect(rownames(m), rownames(meta)); log("matched cells: ", length(common))
ours <- am4[common]; off <- meta[common, "Neftel_State"]
tab <- table(factor(ours, levels = c("AC","MES","NPC","OPC")),
             factor(off, levels = c("AC","MES","NPC","OPC")))
po <- sum(diag(tab)) / sum(tab); pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
kap <- (po - pe) / (1 - pe)
cat(sprintf("\naccuracy=%.4f  kappa=%.4f  n=%d\n", po, kap, length(common))); print(tab)
cat("official:\n"); print(table(off))

write.csv(data.frame(cell = rownames(m), our_state = as.character(am4),
                     our_state6 = am, stringsAsFactors = FALSE),
          file.path(OUT, paste0("assign_231489_", tag, ".csv")), row.names = FALSE)
write.csv(data.frame(tag = tag, accuracy = po, kappa = kap,
                     AC = sum(am4 == "AC") / length(am4) * 100,
                     MES = sum(am4 == "MES") / length(am4) * 100,
                     NPC = sum(am4 == "NPC") / length(am4) * 100,
                     OPC = sum(am4 == "OPC") / length(am4) * 100,
                     p_bg = bg_size, stringsAsFactors = FALSE),
          file.path(OUT, paste0("tbl_Z33_231489_cell_", tag, ".csv")), row.names = FALSE)
log("DONE ", tag)
