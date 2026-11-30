cat("=== installed packages ===\n")
ip <- rownames(installed.packages())
for (p in c("singscore", "AUCell", "GSVA", "edgeR", "limma", "Rfast",
            "BiocParallel", "scuttle", "SingleCellExperiment", "sctransform",
            "glmGamPoi", "Seurat", "Matrix", "matrixStats")) {
  cat(sprintf("%-22s %s\n", p, if (p %in% ip) "YES" else "NO"))
}
cat("\n=== R version ===\n"); cat(R.version.string, "\n")
cat("\n=== Bioc version ===\n")
if ("BiocManager" %in% ip) cat(as.character(BiocManager::version()), "\n")
