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

TAGS <- c(
  "global_all_regress"    = "F 全局scale",
  "sample_all_regress"    = "G 分样本scale",
  "global_detected_regress" = "H 仅检出基因背景",
  "global_all_none"       = "I 无细胞周期回归"
)
LV <- c("AC", "MES", "NPC", "OPC")
aggAll <- list(); out <- list()
for (tag in names(TAGS)) {
  zf <- file.path(OUT, paste0("z_lm_148842_", tag, ".rds"))
  af <- file.path(OUT, paste0("assign_148842_", tag, ".csv"))
  if (tag == "sample_all_regress") {
    zf <- file.path(OUT, "z_lm_148842_sample.rds")
    af <- file.path(OUT, "assign_GSE148842_sample.csv")
    if (!file.exists(zf)) zf <- file.path(OUT, "z_lm_148842_sample_all_regress.rds")
  }
  if (!file.exists(zf) || !file.exists(af)) { cat("SKIP", tag, "(missing)\n"); next }
  z <- readRDS(zf)
  asg <- read.csv(af, stringsAsFactors = FALSE)
  cells <- asg$cell
  g <- intersect(colnames(drug), rownames(z))
  cat(sprintf("%-26s landmark %d/960\n", tag, length(g)))
  x <- z[g, cells, drop = FALSE]; d <- drug[, g, drop = FALSE]
  rm(z); invisible(gc())
  rc <- matrixStats::colRanks(x, ties.method = "average", preserveShape = TRUE)
  rd <- matrixStats::colRanks(t(d), ties.method = "average", preserveShape = TRUE)
  C <- crossprod(scale(rc), scale(rd)) / (nrow(rc) - 1)
  rownames(C) <- cells; colnames(C) <- comp
  lab <- asg$our_state
  agg <- t(sapply(LV, function(s) {
    sel <- which(lab == s)
    if (length(sel) < 10) return(rep(NA_real_, ncol(C)))
    colMeans(C[sel, , drop = FALSE])
  }))
  rownames(agg) <- LV
  write.csv(agg, file.path(OUT, paste0("conn_148842_", tag, ".csv")))
  aggAll[[tag]] <- agg
  out[[tag]] <- data.frame(
    tag = tag, name = TAGS[tag],
    abs_median = round(median(abs(agg), na.rm = TRUE), 5),
    mean = round(mean(agg, na.rm = TRUE), 5),
    neg_share = round(mean(agg < 0, na.rm = TRUE), 4))
  rm(x, rc, rd, C); invisible(gc())
}

sumt <- do.call(rbind, out)
cat("\n=== per-implementation state-level connectivity summary ===\n")
print(sumt, row.names = FALSE)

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
base <- "global_all_regress"
pairs_res <- list()
if (!is.null(aggAll[[base]])) {
  for (tag in setdiff(names(aggAll), base)) {
    m <- metric(aggAll[[tag]], aggAll[[base]])
    pairs_res[[tag]] <- data.frame(
      impl = TAGS[tag], baseline = TAGS[base], t(round(m, 5)), check.names = FALSE)
    cat(sprintf("\n%s vs baseline: ", tag)); print(round(m, 4))
  }
}
if (length(pairs_res)) {
  pr <- do.call(rbind, pairs_res)
  write.csv(pr, file.path(OUT, "tbl_Y2_148842_conn_extension.csv"), row.names = FALSE)
  cat("\n=== connectivity vs baseline ===\n")
  print(pr, row.names = FALSE)
}
write.csv(sumt, file.path(OUT, "tbl_Y2b_148842_conn_summary.csv"), row.names = FALSE)
saveRDS(aggAll, file.path(OUT, "conn_148842_v2_agg.rds"))
log("DONE")
