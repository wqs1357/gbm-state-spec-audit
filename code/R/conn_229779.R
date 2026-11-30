suppressPackageStartupMessages({ library(matrixStats) })
OUT <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
PKG <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/code/scFOCAL_pkg"
CLO <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/closure"
t0 <- Sys.time()
log <- function(...) cat(sprintf("[%5.2f] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))

e <- new.env(); load(file.path(PKG, "LINCS.ResponseSigs.rda"), envir = e)
drug <- as.matrix(e$LINCS.ResponseSigs[, setdiff(colnames(e$LINCS.ResponseSigs), "Genes")])
off <- as.matrix(read.csv(file.path(CLO, "tbl_U8_52化合物connectivity.csv"), check.names = FALSE, row.names = 1))
comp <- colnames(off)
norm <- function(x) gsub("-", ".", tolower(x), fixed = TRUE)
idx <- match(norm(comp), norm(rownames(drug)))
stopifnot(sum(!is.na(idx)) == length(comp))
drug <- drug[idx, , drop = FALSE]; rownames(drug) <- comp
log("drug matrix ", paste(dim(drug), collapse = " x "))

MODES <- c(global = "C 全局scale", group = "D 分患者scale", tumor = "E 仅肿瘤scale")
allC <- list(); aggAll <- list()
for (m in names(MODES)) {
  z <- readRDS(file.path(OUT, paste0("z_lm_229779_", m, ".rds")))
  asg <- read.csv(file.path(OUT, paste0("assign_GSE229779_", m, ".csv")), stringsAsFactors = FALSE)
  cells <- asg$cell
  g <- intersect(colnames(drug), rownames(z))
  cat(m, "landmark overlap:", length(g), "/", ncol(drug), "\n")
  x <- z[g, cells, drop = FALSE]
  d <- drug[, g, drop = FALSE]
  rm(z); invisible(gc())
  rc <- matrixStats::colRanks(x, ties.method = "average", preserveShape = TRUE)
  rd <- matrixStats::colRanks(t(d), ties.method = "average", preserveShape = TRUE)
  C <- crossprod(scale(rc), scale(rd)) / (nrow(rc) - 1)
  rownames(C) <- cells; colnames(C) <- comp
  log(m, " per-cell connectivity ", paste(dim(C), collapse = " x "))
  rm(x, rc, rd); invisible(gc())

  lv <- c("AC", "MES", "NPC", "OPC")
  agg <- function(lab) {
    out <- sapply(lv, function(s) {
      sel <- which(lab == s)
      if (length(sel) < 10) return(rep(NA_real_, ncol(C)))
      colMeans(C[sel, , drop = FALSE])
    })
    t(out)
  }
  own <- agg(asg$our_state[match(cells, asg$cell)])
  offl <- agg(asg$off_state[match(cells, asg$cell)])
  rownames(own) <- lv; rownames(offl) <- lv
  write.csv(own,  file.path(OUT, paste0("conn_", m, "_ownLabels.csv")))
  write.csv(offl, file.path(OUT, paste0("conn_", m, "_offLabels.csv")))
  allC[[m]] <- C
  aggAll[[m]] <- list(own = own, off = offl)
}

# ---- pairwise implementation comparison (within GSE229779) ----
metric <- function(X, Y) {
  vx <- as.vector(X); vy <- as.vector(Y)
  ra <- rank(-vx); rb <- rank(-vy)
  c(rho = cor(vx, vy, method = "spearman"),
    kendall = cor(vx, vy, method = "kendall"),
    top10 = length(intersect(which(ra <= 10), which(rb <= 10))),
    mean_shift = mean(abs(vx - vy)),
    sign_flip = mean(sign(vx) != sign(vy)))
}
cat("\n=== pairwise connectivity (off labels, GSE229779) ===\n")
pairs <- list(c("global", "group"), c("global", "tumor"), c("group", "tumor"))
rows <- lapply(pairs, function(p) {
  m <- metric(aggAll[[p[1]]]$off, aggAll[[p[2]]]$off)
  data.frame(pair = paste(p, collapse = " vs "), t(round(m, 5)), check.names = FALSE)
})
res <- do.call(rbind, rows)
print(res, row.names = FALSE)
write.csv(res, file.path(OUT, "tbl_X4_229779_connectivity_pairs.csv"), row.names = FALSE)

cat("\n=== per-state kendall, global vs group / global vs tumor ===\n")
for (p in pairs) {
  cat(p[1], "vs", p[2], ": ")
  cat(paste(sprintf("%s=%.3f", rownames(off),
    sapply(rownames(off), function(s)
      cor(aggAll[[p[1]]]$off[s, ], aggAll[[p[2]]]$off[s, ], method = "kendall"))),
    collapse = "  "), "\n")
}

cat("\n=== vs official (orientation check) ===\n")
for (m in names(MODES)) {
  v <- as.vector(aggAll[[m]]$off)
  cat(sprintf("%-7s rho=%+.4f  rho(negated)=%+.4f\n", m,
              cor(v, as.vector(off), method = "spearman"),
              cor(-v, as.vector(off), method = "spearman")))
}
cat("\nranges: official absMed =", round(median(abs(off)), 5), "\n")
for (m in names(MODES))
  cat(sprintf("  %-7s absMed=%.5f mean=%.5f\n", m,
              median(abs(aggAll[[m]]$off)), mean(aggAll[[m]]$off)))
log("DONE")
