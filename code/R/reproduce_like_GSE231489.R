args <- commandArgs(trailingOnly = TRUE)
n_sub   <- if (length(args) >= 1) as.integer(args[1]) else 3000
mode    <- if (length(args) >= 2) as.character(args[2]) else "fast"
use_seurat <- identical(mode, "seurat")
use_alias  <- if (length(args) >= 3) as.character(args[3]) == "alias" else FALSE
tag <- if (n_sub > 0) paste0("sub", n_sub) else "full"
tag <- paste0(tag, if (use_seurat) "_seurat" else "_fast", if (use_alias) "_alias" else "")

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat); library(singscore)
})

RAW <- "D:/github/scan 1/原始数据"
OUT <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%6.2f min] %s\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), paste0(...)))

# ---------- 1. header ----------
cts_path <- file.path(RAW, "GSE231489_countsMatrix.tsv.gz")
hdr <- fread(cts_path, sep = "\t", header = FALSE, nrows = 1, data.table = FALSE)
cells <- as.character(unlist(hdr[1, ]))
log("header cells:", length(cells)); rm(hdr); invisible(gc())

# ---------- 2. subset ----------
if (n_sub > 0 && n_sub < length(cells)) {
  set.seed(20261127); sel <- sort(sample(seq_along(cells), n_sub))
} else sel <- seq_along(cells)
log("selected:", length(sel), "| tag:", tag)

# ---------- 3. read ----------
sel_cols <- c(1L, sel + 1L)
cts <- fread(cts_path, sep = "\t", header = FALSE, skip = 1, data.table = FALSE, select = sel_cols)
genes <- as.character(cts[[1]])
m <- as.matrix(cts[, -1, drop = FALSE]); storage.mode(m) <- "double"
rownames(m) <- genes; colnames(m) <- cells[sel]
rm(cts); invisible(gc())
log("matrix:", paste(dim(m), collapse = " x "), "| MB:", round(object.size(m) / 2^20, 1))

# ---------- 4. normalize + cell cycle ----------
obj <- CreateSeuratObject(counts = m, project = "GSE231489", min.cells = 0, min.features = 0)
rm(m); invisible(gc())
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, verbose = FALSE)
log("normalized + cell cycle scored")

# ---------- 5. scaled data ----------
if (use_seurat) {
  obj <- ScaleData(obj, features = rownames(obj),
                   vars.to.regress = c("G2M.Score", "S.Score"), verbose = FALSE)
  sdmat <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "scale.data"))
  log("ScaleData (Seurat) done")
} else {
  # matrix-based equivalent of ScaleData(vars.to.regress, do.center, do.scale, scale.max=10)
  n <- ncol(obj)
  X <- cbind(1, obj$G2M.Score, obj$S.Score)
  XtX_inv <- solve(crossprod(X))
  Yt <- t(as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")))   # cells x genes
  log("data transposed:", paste(dim(Yt), collapse = " x "))
  rm(obj); invisible(gc())

  sdmat <- matrix(0, nrow = length(genes), ncol = n, dimnames = list(genes, rownames(Yt)))
  step <- 2000L
  blocks <- split(seq_len(length(genes)), ceiling(seq_len(length(genes)) / step))
  for (b in blocks) {
    Yb <- Yt[, b, drop = FALSE]
    beta <- XtX_inv %*% crossprod(X, Yb)
    res <- Yb - X %*% beta
    mu <- colMeans(res)
    sg <- sqrt(colSums((res - rep(mu, each = n))^2) / (n - 1))
    sg[sg == 0] <- 1
    z <- sweep(res, 2, mu, "-")
    z <- sweep(z, 2, sg, "/")
    z[z > 10] <- 10; z[z < -10] <- -10
    sdmat[b, ] <- t(z)
  }
  rm(Yt); invisible(gc())
  log("scaled data (matrix) done")
}

# ---------- 6. singscore ----------
saveRDS(sdmat, file.path(OUT, paste0("sdmat_", tag, ".rds")))
log("sdmat cached to rds")
rd <- singscore::rankGenes(sdmat)
log("rankGenes done | MB:", round(object.size(rd) / 2^20, 1)); rm(sdmat); invisible(gc())

sig <- read.csv(file.path(OUT, "neftel_six.csv"), stringsAsFactors = FALSE, check.names = FALSE)
if (use_alias) {
  # HGNC symbol update present in the counts matrix: ERO1L -> ERO1A
  sig$MES2[sig$MES2 == "ERO1L"] <- "ERO1A"
  cat("alias mapping applied (ERO1L -> ERO1A)\n")
}
scores <- list()
for (nm in colnames(sig)) {
  g <- unique(as.character(sig[[nm]])); g <- g[!is.na(g) & g != ""]
  s <- singscore::simpleScore(rankData = rd, upSet = g)
  scores[[nm]] <- s$TotalScore
  log(sprintf("%-5s hit=%2d/%2d | mean=%+.4f sd=%.4f min=%+.3f max=%+.3f",
              nm, sum(g %in% rownames(rd)), length(g),
              mean(s$TotalScore), sd(s$TotalScore), min(s$TotalScore), max(s$TotalScore)))
}
df <- data.frame(cell = colnames(rd), do.call(cbind, scores), stringsAsFactors = FALSE)
names(df)[-1] <- paste0(colnames(sig), ".like")
write.csv(df, file.path(OUT, paste0("repro_like_", tag, ".csv")), row.names = FALSE)

# ---------- 7. compare ----------
meta <- read.delim(file.path(RAW, "GSE231489_cellMetadata.tsv.gz"),
                   check.names = FALSE, stringsAsFactors = FALSE)
if (all(grepl("^[0-9]+$", rownames(meta))) || is.null(rownames(meta))) {
  rownames(meta) <- meta[[1]]
}
log("official meta:", paste(dim(meta), collapse = " x "))
cat("meta rownames head:", head(rownames(meta), 2), "\n")

common <- intersect(df$cell, rownames(meta))
log("matched cells:", length(common))
ours <- df[match(common, df$cell), ]; off <- meta[common, ]

cat("\n=== per-set association (ours vs official) ===\n")
for (nm in colnames(sig)) {
  col <- paste0(nm, ".like")
  rho <- cor(ours[[col]], off[[col]], method = "spearman")
  pr  <- cor(ours[[col]], off[[col]], method = "pearson")
  cat(sprintf("%-5s spearman=%.4f pearson=%.4f | ours=%+.4f/%.4f off=%+.4f/%.4f\n",
              nm, rho, pr, mean(ours[[col]]), sd(ours[[col]]),
              mean(off[[col]]), sd(off[[col]])))
}

for (nm in c("MES", "NPC")) {
  o2 <- (ours[[paste0(nm, "1.like")]] + ours[[paste0(nm, "2.like")]]) / 2
  cat(sprintf("%s.like(composed) spearman=%.4f pearson=%.4f\n", nm,
              cor(o2, off[[paste0(nm, ".like")]], method = "spearman"),
              cor(o2, off[[paste0(nm, ".like")]], method = "pearson")))
}

# ---------- 8. assignment ----------
sixcols <- paste0(colnames(sig), ".like")
idx_max <- max.col(as.matrix(ours[, sixcols]), ties.method = "first")
am <- sub("\\.like$", "", sixcols[idx_max])
am4 <- am
am4[am %in% c("MES1", "MES2")] <- "MES"
am4[am %in% c("NPC1", "NPC2")] <- "NPC"

acc <- mean(am4 == off$Neftel_State)
tab <- table(factor(am4, levels = c("AC", "MES", "NPC", "OPC")),
             factor(off$Neftel_State, levels = c("AC", "MES", "NPC", "OPC")))
po <- sum(diag(tab)) / sum(tab)
pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
kappa <- (po - pe) / (1 - pe)

cat("\n=== state assignment (six-set argmax, then merge) ===\n")
cat(sprintf("accuracy=%.4f  kappa=%.4f  n=%d\n", acc, kappa, length(common)))
print(tab)
cat("\nours:\n"); print(table(am4))
cat("official:\n"); print(table(off$Neftel_State))
cat("\nsix-way (pre-merge) our distribution:\n"); print(table(am))
cat("official State2:\n"); print(table(off$Neftel_State2))
acc6 <- mean(am == off$Neftel_State2)
cat("six-way accuracy:", round(acc6, 4), "\n")

write.csv(data.frame(cell = common, our_state = am4, our_state6 = am,
                     off_state = off$Neftel_State, off_state2 = off$Neftel_State2),
          file.path(OUT, paste0("assign_", tag, ".csv")), row.names = FALSE)

log("DONE")
