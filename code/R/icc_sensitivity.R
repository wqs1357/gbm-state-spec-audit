suppressPackageStartupMessages({ library(lme4) })
R <- "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/r3_hardening"
files <- c("tv_spec_seed0.csv","tv_spec_seed1.csv","tv_spec_seed2.csv",
           "tv_donor10_a.csv","tv_donor10_b.csv","tv_donor10_c.csv")
res <- data.frame()
for (f in files) {
  d <- read.csv(file.path(R, f), check.names = FALSE)
  tags <- setdiff(names(d), "rep_id")
  long <- data.frame(rep_id = factor(rep(d$rep_id, times = length(tags))),
                     spec = rep(tags, each = nrow(d)),
                     TV = as.numeric(unlist(d[tags])), stringsAsFactors = FALSE)
  long$scale <- ifelse(grepl("^sample", long$spec), 1, -1)
  long$bg    <- ifelse(grepl("_detected_", long$spec), 1, -1)
  long$cc    <- ifelse(grepl("_none$", long$spec), 1, -1)
  m <- lmer(TV ~ scale + bg + cc + (1 | rep_id), data = long, REML = TRUE)
  vc <- as.data.frame(VarCorr(m))
  s2a <- vc$vcov[vc$grp == "rep_id"][1]; s2e <- vc$vcov[vc$grp == "Residual"][1]
  fe <- fixef(m)
  res <- rbind(res, data.frame(file=f, s2_rep=round(s2a,4), s2_resid=round(s2e,4),
                               ICC=round(s2a/(s2a+s2e),4), singular=isSingular(m),
                               fe_scale=round(fe[2],3), fe_bg=round(fe[3],3), fe_cc=round(fe[4],3)))
}
print(res); write.csv(res, file.path(R,"icc_sensitivity_R.csv"), row.names=FALSE)
