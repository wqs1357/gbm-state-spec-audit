# REML：交叉随机效应（重采样 k 为随机截距，8 格共享 -> 配对结构）
# 输入 tbl_Z41_tv_rep_matrix.csv（8 格 x K 的 TV 矩阵）
suppressPackageStartupMessages({ library(lme4) })
R <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/repro"
d <- read.csv(file.path(R, "tbl_Z41_tv_rep_matrix.csv"), check.names = FALSE)
tags <- setdiff(names(d), "rep_id")
long <- data.frame(rep_id = rep(d$rep_id, times = length(tags)),
                   spec = rep(tags, each = nrow(d)),
                   TV = as.numeric(unlist(d[tags])),
                   stringsAsFactors = FALSE)
long$scale <- ifelse(grepl("^sample", long$spec), 1, -1)
long$bg    <- ifelse(grepl("_detected_", long$spec), 1, -1)
long$cc    <- ifelse(grepl("_none$", long$spec), 1, -1)
long$rep_id <- factor(long$rep_id)
cat("obs:", nrow(long), "| reps:", nlevels(long$rep_id), "| specs:", length(tags), "\n")

# ---- 1. 饱和模型（8 参数 / 组内 8 观测）：应报 singular ----
sat <- tryCatch({
  m0 <- lmer(TV ~ scale * bg * cc + (1 | rep_id), data = long, REML = TRUE)
  v <- as.data.frame(VarCorr(m0))
  s2r <- if (nrow(v) && any(v$grp == "rep_id")) v$vcov[v$grp == "rep_id"][1] else 0
  list(status = "fitted", singular = isSingular(m0), s2_rep = s2r,
       s2_res = as.numeric(attr(VarCorr(m0), "sc")^2),
       msg = "fitted but intra-group df = 0 (8 obs vs 8 params); variance components not interpretable")
}, error = function(e) list(status = "error", msg = conditionMessage(e)))
cat("\n=== saturated model (8 params, 8 obs/group) ===\n"); str(sat)

# ---- 2. 主效应模型（3 参数 / 组内 8 观测）：可识别 ----
m <- lmer(TV ~ scale + bg + cc + (1 | rep_id), data = long, REML = TRUE)
print(summary(m))
sing <- isSingular(m)
vc <- as.data.frame(VarCorr(m))
s2a <- vc$vcov[vc$grp == "rep_id"]
s2e <- vc$vcov[vc$grp == "Residual"]
s2f <- var(predict(m, re.form = NA))
r2m <- s2f / (s2f + s2a + s2e)
r2c <- (s2f + s2a) / (s2f + s2a + s2e)
icc <- s2a / (s2a + s2e)
cat(sprintf("\ns2_fixed=%.4f s2_rep=%.4f s2_resid=%.4f | ICC=%.4f R2m=%.4f R2c=%.4f | singular=%s\n",
            s2f, s2a, s2e, icc, r2m, r2c, sing))

# ---- 3. 逐轴 ΔR² ----
dr <- c()
for (ax in c("scale", "bg", "cc")) {
  f <- as.formula(paste("TV ~", paste(setdiff(c("scale", "bg", "cc"), ax), collapse = " + "), "+ (1|rep_id)"))
  m2 <- lmer(f, data = long, REML = TRUE)
  v2 <- as.data.frame(VarCorr(m2))
  a2 <- v2$vcov[v2$grp == "rep_id"]; e2 <- v2$vcov[v2$grp == "Residual"]
  f2 <- var(predict(m2, re.form = NA))
  dr[ax] <- r2m - f2 / (f2 + a2 + e2)
}

fe <- fixef(m); se <- sqrt(diag(vcov(m)))
fixed <- data.frame(term = names(fe), coef_half = as.numeric(fe), effect_pp = 2 * as.numeric(fe),
                    se_half = as.numeric(se), t = as.numeric(fe / se),
                    ci_lo_pp = 2 * (as.numeric(fe) - 1.96 * as.numeric(se)),
                    ci_hi_pp = 2 * (as.numeric(fe) + 1.96 * as.numeric(se)))
fixed$beats_2pp <- fixed$ci_hi_pp < -2 | fixed$ci_lo_pp > 2
# p 值：REML 下用 t + Satterthwaite 近似（lmerTest 若可用）
if (requireNamespace("lmerTest", quietly = TRUE)) {
  suppressPackageStartupMessages(library(lmerTest))
  mt <- lmerTest::as_lmerModLmerTest(m)
  s <- summary(mt)$coefficients
  fixed$p_Satterthwaite <- s[rownames(fixed), "Pr(>|t|)"]
}
print(fixed)

var <- data.frame(n_obs = nrow(long), n_rep = nlevels(long$rep_id), n_per_group = length(tags),
                  s2_fixed = s2f, s2_rep = s2a, s2_resid = s2e,
                  sd_rep = sqrt(s2a), sd_resid = sqrt(s2e), ICC_rep = icc,
                  R2_marginal = r2m, R2_conditional = r2c,
                  deltaR2_scale = as.numeric(dr["scale"]), deltaR2_bg = as.numeric(dr["bg"]),
                  deltaR2_cc = as.numeric(dr["cc"]), singular_main = sing,
                  sat_status = sat$status,
                  sat_singular = if (!is.null(sat$singular)) sat$singular else NA)

# ---- 4. 自检：与 cluster bootstrap CI 比较 ----
b <- read.csv(file.path(R, "tbl_Z36_2cubed_effects_ci.csv"))
key <- c(Intercept = "intercept", scale = "scale_bg", bg = "bg_genes", cc = "cc_none")
cmp <- list()
for (i in seq_len(nrow(fixed))) {
  t <- fixed$term[i]
  k <- if (t %in% names(key)) key[[t]] else NA
  row <- data.frame(term = t, reml_effect_pp = fixed$effect_pp[i],
                    reml_ci_lo = fixed$ci_lo_pp[i], reml_ci_hi = fixed$ci_hi_pp[i],
                    boot_effect_pp = NA_real_, boot_ci_lo = NA_real_, boot_ci_hi = NA_real_,
                    width_diff_pp = NA_real_)
  if (!is.na(k) && k %in% b$term) {
    bb <- b[b$term == k, ][1, ]
    row$boot_effect_pp <- bb$effect_pp; row$boot_ci_lo <- bb$effect_lo; row$boot_ci_hi <- bb$effect_hi
    row$width_diff_pp <- abs((row$reml_ci_hi - row$reml_ci_lo) - (row$boot_ci_hi - row$boot_ci_lo))
  }
  cmp[[i]] <- row
}
cmp <- do.call(rbind, cmp)
print(cmp)

write.csv(fixed, file.path(R, "tbl_Z42_reml_fixed.csv"), row.names = FALSE)
write.csv(var, file.path(R, "tbl_Z43_variance_components.csv"), row.names = FALSE)
write.csv(cmp, file.path(R, "tbl_Z44_reml_vs_boot.csv"), row.names = FALSE)
sat_df <- data.frame(model = c("TV ~ scale*bg*cc + (1|rep_id)", "TV ~ scale+bg+cc + (1|rep_id)"),
                     n_per_group = length(tags),
                     status = c(sat$status, "fitted"),
                     singular = c(if (!is.null(sat$singular)) sat$singular else NA, sing),
                     s2_rep = c(if (!is.null(sat$s2_rep)) sat$s2_rep else NA, s2a),
                     s2_resid = c(if (!is.null(sat$s2_res)) sat$s2_res else NA, s2e),
                     note = c(if (!is.null(sat$msg)) sat$msg else "", "REML, lme4"))
write.csv(sat_df, file.path(R, "tbl_Z45_saturated_check.csv"), row.names = FALSE)
cat("\nDONE\n")
