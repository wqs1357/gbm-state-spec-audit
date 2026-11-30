suppressPackageStartupMessages({ library(matrixStats) })
OUT <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
CLO <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/closure"
off <- as.matrix(read.csv(file.path(CLO, "tbl_U8_52化合物connectivity.csv"), check.names = FALSE, row.names = 1))
modes <- c(global = "C 全局scale", group = "D 分患者scale", tumor = "E 仅肿瘤scale")

g <- as.matrix(read.csv(file.path(OUT, "conn_global_offLabels.csv"), check.names = FALSE, row.names = 1))
cm <- intersect(colnames(g), colnames(off)); off <- off[, cm]

cat("--- per-compound spearman, sign-negated (global) ---\n")
r <- sapply(cm, function(c) cor(-g[, c], off[, c], method = "spearman"))
cat(sprintf("median=%+.4f mean=%+.4f  neg share=%.2f\n", median(r), mean(r), mean(r < 0)))
cat("weakest 3:", paste(names(sort(r))[1:3], collapse = ", "), "\n")
cat("strongest 3:", paste(names(sort(r, decreasing = TRUE))[1:3], collapse = ", "), "\n")

cat("\n--- state-level rho, negated ---\n")
for (s in rownames(off))
  cat(sprintf("  %-4s %+.4f\n", s, cor(-g[s, ], off[s, ], method = "spearman")))

# ---------- consolidated five-implementation table ----------
agg <- list()
for (m in names(modes)) {
  a <- as.matrix(read.csv(file.path(OUT, paste0("conn_", m, "_offLabels.csv")), check.names = FALSE, row.names = 1))
  agg[[m]] <- a[, cm]
}
A <- as.matrix(read.csv(file.path(OUT, "conn_A_offLabels.csv"), check.names = FALSE, row.names = 1))
B <- as.matrix(read.csv(file.path(OUT, "conn_B_offLabels.csv"), check.names = FALSE, row.names = 1))
cmA <- intersect(colnames(A), cm); A <- A[, cmA]; B <- B[, cmA]

mk <- function(X, Y) {
  vx <- as.vector(X); vy <- as.vector(Y)
  ra <- rank(-vx); rb <- rank(-vy)
  c(rho = cor(vx, vy, method = "spearman"), kendall = cor(vx, vy, method = "kendall"),
    top10 = length(intersect(which(ra <= 10), which(rb <= 10))),
    mean_shift = mean(abs(vx - vy)), sign_flip = mean(sign(vx) != sign(vy)))
}
N <- 51
rows <- list()
rows[[1]] <- c(dataset = "GSE231489", pair = "A 标准 vs B SCTransform", mk(A, B))
for (p in list(c("global","group"), c("global","tumor"), c("group","tumor")))
  rows[[length(rows) + 1]] <- c(dataset = "GSE229779",
    pair = paste(modes[p[1]], "vs", modes[p[2]]), mk(agg[[p[1]]], agg[[p[2]]]))
# alignment to official
for (m in names(modes))
  rows[[length(rows) + 1]] <- c(dataset = "GSE229779 vs official",
    pair = paste(modes[m], "(negated)"), rho = cor(-as.vector(agg[[m]]), as.vector(off), method = "spearman"))
for (nm in c("A","B")) {
  X <- if (nm == "A") A else B
  rows[[length(rows) + 1]] <- c(dataset = "GSE231489 vs official",
    pair = paste(nm, "(negated)"), rho = cor(-as.vector(X[, cmA]), as.vector(off[, cmA]), method = "spearman"))
}

tab <- do.call(rbind, lapply(rows, function(z) {
  nm <- names(z)
  data.frame(dataset = z["dataset"], pair = z["pair"],
    rho = if ("rho" %in% nm) round(as.numeric(z["rho"]), 4) else NA,
    kendall = if ("kendall" %in% nm) round(as.numeric(z["kendall"]), 4) else NA,
    top10 = if ("top10" %in% nm) paste0(z["top10"], "/", N) else NA,
    mean_shift = if ("mean_shift" %in% nm) round(as.numeric(z["mean_shift"]), 5) else NA,
    shift_over_absmed = if ("mean_shift" %in% nm) round(as.numeric(z["mean_shift"]) / median(abs(off)), 3) else NA,
    sign_flip = if ("sign_flip" %in% nm) round(as.numeric(z["sign_flip"]), 3) else NA)
}))
print(tab, row.names = FALSE)
write.csv(tab, file.path(OUT, "tbl_W6_五实现connectivity全景.csv"), row.names = FALSE, fileEncoding = "UTF-8")
