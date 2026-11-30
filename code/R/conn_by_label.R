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
normn <- function(x) gsub("-", ".", tolower(x), fixed = TRUE)
idx <- match(normn(comp), normn(rownames(drug)))
drug <- drug[idx, , drop = FALSE]; rownames(drug) <- comp

z <- readRDS(file.path(OUT, "z_lm_148842_global_all_regress.rds"))
g <- intersect(colnames(drug), rownames(z))
cat("landmark", length(g), "\n")
x <- z[g, , drop = FALSE]; d <- drug[, g, drop = FALSE]
rc <- matrixStats::colRanks(x, ties.method = "average", preserveShape = TRUE)
rd <- matrixStats::colRanks(t(d), ties.method = "average", preserveShape = TRUE)
C <- crossprod(scale(rc), scale(rd)) / (nrow(rc) - 1)
rownames(C) <- colnames(z); colnames(C) <- comp
saveRDS(C, file.path(OUT, "connC_148842_global_all_regress.rds"))
log("per-cell C ", paste(dim(C), collapse="x"))
rm(z, x, rc, rd); invisible(gc())

SIX <- c("MES2","MES1","AC","OPC","NPC1","NPC2")
FOURMAP <- c(MES1="MES", MES2="MES", NPC1="NPC", NPC2="NPC", AC="AC", OPC="OPC")
LV <- c("AC", "MES", "NPC", "OPC")

getlab <- function(fn, sfx = "") {
  df <- read.csv(file.path(OUT, fn), check.names = FALSE)
  cn <- df[[1]]
  m <- sapply(SIX, function(s) {
    k <- intersect(c(paste0(s, sfx), s), names(df))
    if (length(k) == 0) stop("missing ", s)
    df[[k[1]]]
  })
  am <- SIX[max.col(m, ties.method = "first")]
  setNames(FOURMAP[am], cn)
}

SRC <- list(
  "singscore" = list(fn = "repro_like_148842_global_all_regress.csv", sfx = ".like"),
  "GSVA"      = list(fn = "repro_gsva_148842_global.csv", sfx = ""),
  "AUCell"    = list(fn = "repro_aucell_148842_global.csv", sfx = ""),
  "ssGSEA"    = list(fn = "repro_ssgsea_148842_global.csv", sfx = "")
)

aggAll <- list(); sumrows <- list()
for (nm in names(SRC)) {
  lab <- tryCatch(getlab(SRC[[nm]]$fn, SRC[[nm]]$sfx), error = function(e) NULL)
  if (is.null(lab)) { cat("SKIP", nm, "\n"); next }
  cells <- intersect(rownames(C), names(lab))
  lab <- lab[cells]
  agg <- t(sapply(LV, function(s) {
    sel <- lab == s
    if (sum(sel) < 10) return(rep(NA_real_, ncol(C)))
    colMeans(C[cells[sel], , drop = FALSE])
  }))
  rownames(agg) <- LV
  aggAll[[nm]] <- agg
  write.csv(agg, file.path(OUT, paste0("conn_148842_LABEL_", nm, ".csv")))
  sumrows[[nm]] <- data.frame(method = nm, n = length(cells),
    abs_median = round(median(abs(agg), na.rm=TRUE), 5),
    neg_share = round(mean(agg < 0, na.rm=TRUE), 4))
  log(nm, " aggregated n=", length(cells))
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

cat("\n=== state-level connectivity summary ===\n")
print(do.call(rbind, sumrows), row.names = FALSE)

base <- "singscore"
res <- list()
for (nm in setdiff(names(aggAll), base)) {
  m <- metric(aggAll[[nm]], aggAll[[base]])
  res[[nm]] <- data.frame(method = nm, baseline = base, t(round(m, 5)), check.names = FALSE)
  cat(sprintf("\n%s vs %s: ", nm, base)); print(round(m, 4))
}
if (length(res)) {
  pr <- do.call(rbind, res)
  print(pr, row.names = FALSE)
  write.csv(pr, file.path(OUT, "tbl_Z12_148842_conn_by_method.csv"), row.names = FALSE)
}
saveRDS(aggAll, file.path(OUT, "conn_148842_by_label_agg.rds"))
log("DONE")
