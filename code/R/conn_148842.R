suppressPackageStartupMessages({ library(matrixStats) })
OUT <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
PKG <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/code/scFOCAL_pkg"
CLO <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/closure"
t0 <- Sys.time()
log <- function(...) { cat(sprintf("[%5.2f] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...))); flush(stdout()) }

e <- new.env(); load(file.path(PKG, "LINCS.ResponseSigs.rda"), envir = e)
drug <- as.matrix(e$LINCS.ResponseSigs[, setdiff(colnames(e$LINCS.ResponseSigs), "Genes")])
off <- as.matrix(read.csv(file.path(CLO, "tbl_U8_52化合物connectivity.csv"),
                          check.names = FALSE, row.names = 1))
comp <- colnames(off)
norm <- function(x) gsub("-", ".", tolower(x), fixed = TRUE)
idx <- match(norm(comp), norm(rownames(drug)))
stopifnot(sum(!is.na(idx)) == length(comp))
drug <- drug[idx, , drop = FALSE]; rownames(drug) <- comp
log("drug matrix ", paste(dim(drug), collapse = " x "))

MODES <- c(global = "F 全局scale", sample = "G 分样本scale")
aggAll <- list()
for (m in names(MODES)) {
  z <- readRDS(file.path(OUT, paste0("z_lm_148842_", m, ".rds")))
  asg <- read.csv(file.path(OUT, paste0("assign_GSE148842_", m, ".csv")), stringsAsFactors = FALSE)
  cells <- asg$cell
  g <- intersect(colnames(drug), rownames(z))
  cat(m, "landmark overlap:", length(g), "/", ncol(drug), "\n")
  x <- z[g, cells, drop = FALSE]; d <- drug[, g, drop = FALSE]
  rm(z); invisible(gc())
  rc <- matrixStats::colRanks(x, ties.method = "average", preserveShape = TRUE)
  rd <- matrixStats::colRanks(t(d), ties.method = "average", preserveShape = TRUE)
  C <- crossprod(scale(rc), scale(rd)) / (nrow(rc) - 1)
  rownames(C) <- cells; colnames(C) <- comp
  log(m, " per-cell connectivity ", paste(dim(C), collapse = " x "))
  rm(x, rc, rd); invisible(gc())

  lv <- c("AC", "MES", "NPC", "OPC")
  lab <- asg$our_state[match(cells, asg$cell)]
  agg <- t(sapply(lv, function(s) {
    sel <- which(lab == s)
    if (length(sel) < 10) return(rep(NA_real_, ncol(C)))
    colMeans(C[sel, , drop = FALSE])
  }))
  rownames(agg) <- lv
  write.csv(agg, file.path(OUT, paste0("conn_148842_", m, ".csv")))
  cat("\n== ", m, " state-level connectivity ==\n"); print(round(agg, 4))
  aggAll[[m]] <- agg
  rm(C); invisible(gc())
}

metric <- function(X, Y) {
  vx <- as.vector(X); vy <- as.vector(Y)
  ra <- rank(-vx); rb <- rank(-vy)
  c(rho = cor(vx, vy, method = "spearman"),
    kendall = cor(vx, vy, method = "kendall"),
    top10 = length(intersect(which(ra <= 10), which(rb <= 10))),
    mean_shift = mean(abs(vx - vy)),
    max_shift = max(abs(vx - vy)),
    sign_flip = mean(sign(vx) != sign(vy)))
}

cat("\n=== global vs sample (GSE148842) ===\n")
a <- metric(aggAll$global, aggAll$sample)
print(round(a, 5))
cat("\nper-state kendall:\n")
cat(paste(sprintf("%s=%.3f", rownames(aggAll$global),
  sapply(rownames(aggAll$global), function(s)
    cor(aggAll$global[s, ], aggAll$sample[s, ], method = "kendall"))), collapse = "  "), "\n")

cat("\n=== cross-dataset reference: vs scFOCAL Fig2h (GSE229779) ===\n")
for (m in names(MODES)) {
  v <- as.vector(aggAll[[m]])
  cat(sprintf("%-7s rho=%+.4f  rho(negated)=%+.4f  absMed=%.5f  mean=%+.5f\n", m,
    cor(v, as.vector(off), method = "spearman"),
    cor(-v, as.vector(off), method = "spearman"),
    median(abs(aggAll[[m]]), na.rm = TRUE), mean(aggAll[[m]], na.rm = TRUE)))
}
cat("(official absMed =", round(median(abs(off)), 5),
    "| neg share =", round(mean(off < 0), 4), ")\n")
cat("NOTE: GSE148842 is a different cohort; these correlations are directional only.\n")

res <- data.frame(pair = "global vs sample", t(round(a, 5)), check.names = FALSE)
write.csv(res, file.path(OUT, "tbl_X5_148842_connectivity_pairs.csv"), row.names = FALSE)
saveRDS(aggAll, file.path(OUT, "conn_148842_agg.rds"))
log("DONE")
