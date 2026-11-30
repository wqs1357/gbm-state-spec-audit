"""
REML 与方差分量：把"样本抽样扰动"作为交叉随机效应估计

为什么不能直接对 8 格全交互做 REML：
  8 格 × K 重采样，每组（一次重采样）只有 8 个观测，而全交互固定效应正好 8 个参数 ->
  组内饱和，残差为 0，随机效应协方差奇异（实测报 "Random effects covariance is singular"）。
  也就是说：σ²_e 需要"组内重复"，8 格饱和设计给不出。
正解（两段式，各自负责一件事）：
  (1) 固定效应与 η²：16 观测（8 格 × 2 复本）的 OLS + 类型 III SS（tbl_Z25/Z26，
      残差 df=8 来自 half-split，只反映纯误差）。
  (2) 抽样方差分量：主效应模型 TV ~ scale + bg + cc（3 参数，组内 df=5），
      随机截距 = 重采样 k（8 格共享 -> 配对结构），REML 估 σ²_rep 与 σ²_e。
      交互项不进此模型，改用配对差值（tbl_Z35）逐轴检验。

输出：
  tbl_Z41_tv_rep_matrix.csv        8 格 × K 的 TV 矩阵
  tbl_Z42_reml_fixed.csv           主效应 REML 固定效应 + CI
  tbl_Z43_variance_components.csv  σ²_rep / σ²_e / ICC / Nakagawa R²
  tbl_Z44_reml_vs_boot.csv         REML CI 对 cluster bootstrap CI 的一致性自检
  tbl_Z45_saturated_check.csv      饱和模型不可识别的实测记录
"""
import os, numpy as np, pandas as pd
import statsmodels.formula.api as smf

R = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
LV = ["AC", "MES", "NPC", "OPC"]
SPECS = {}
for sc in ("global", "sample"):
    for bg in ("all", "detected"):
        for cc in ("regress", "none"):
            SPECS[f"{sc}_{bg}_{cc}"] = (sc, bg, cc)
tags8 = list(SPECS)

cells = pd.read_csv(os.path.join(R, "assign_148842_global_all_regress.csv"))[["cell", "sample"]]
spec_list = sorted(cells["sample"].unique())
assert len(spec_list) == 43

cnt = {}
for tag in tags8:
    d = cells.rename(columns={"sample": "specimen"}).merge(
        pd.read_csv(os.path.join(R, f"assign_148842_{tag}.csv"))[["cell", "our_state"]],
        on="cell", how="left")
    assert d["our_state"].notna().all(), tag
    m = pd.crosstab(d["specimen"], d["our_state"]).reindex(spec_list).reindex(columns=LV).fillna(0)
    cnt[tag] = m.to_numpy(float)

rng = np.random.default_rng(20261301)          # 与 bootstrap 用不同种子，避免同一随机数的两条路
K = 400
w = rng.multinomial(43, np.ones(43) / 43, size=K).astype(float)

P = {}
for tag, c in cnt.items():
    num = w @ c
    P[tag] = num / num.sum(1, keepdims=True)
tv = np.column_stack([0.5 * np.abs(P[t] - P["global_all_regress"]).sum(1) * 100 for t in tags8])

df = pd.DataFrame(tv, columns=tags8)
df.insert(0, "rep_id", np.arange(K))
df.to_csv(os.path.join(R, "tbl_Z41_tv_rep_matrix.csv"), index=False)

long = df.melt(id_vars="rep_id", var_name="spec", value_name="TV")
parts = long["spec"].str.split("_")
long["scale"] = parts.str[0].map({"global": -1, "sample": 1})
long["bg"] = parts.str[1].map({"all": -1, "detected": 1})
long["cc"] = parts.str[2].map({"regress": -1, "none": 1})
assert long[["scale", "bg", "cc"]].notna().all().all()

# (1) 饱和模型：故意试一次，记录"不可识别"
sat_rows = []
try:
    smf.mixedlm("TV ~ scale*bg*cc", long, groups=long["rep_id"]).fit(reml=True, method="lbfgs")
    sat_rows.append(dict(model="scale*bg*cc (8 参数)", n_per_group=8, status="fitted",
                         note="意外：应奇异但收敛了"))
except Exception as e:
    sat_rows.append(dict(model="scale*bg*cc (8 参数)", n_per_group=8, status="not_identifiable",
                         note=f"{type(e).__name__}: {str(e)[:80]}"))

# (2) 主效应模型：可识别
fit = smf.mixedlm("TV ~ scale + bg + cc", long, groups=long["rep_id"]).fit(reml=True, method="lbfgs")
fit_ml = smf.mixedlm("TV ~ scale + bg + cc", long, groups=long["rep_id"]).fit(reml=False, method="lbfgs")
sat_rows.append(dict(model="scale + bg + cc (3 参数)", n_per_group=8, status="fitted",
                     note=f"converged={fit.converged}"))

fe = fit.fe_params
pnames = [p for p in fe.index if p != "Intercept"]
fixed = pd.DataFrame({
    "term": ["Intercept"] + pnames,
    "coef_half": [fe[p] for p in ["Intercept"] + pnames],
    "effect_pp": [2 * fe[p] for p in ["Intercept"] + pnames],
    "se_half": [fit.bse[p] for p in ["Intercept"] + pnames],
    "z": [fit.tvalues[p] for p in ["Intercept"] + pnames],
    "p": [fit.pvalues[p] for p in ["Intercept"] + pnames],
    "ci_lo_pp": [2 * (fe[p] - 1.96 * fit.bse[p]) for p in ["Intercept"] + pnames],
    "ci_hi_pp": [2 * (fe[p] + 1.96 * fit.bse[p]) for p in ["Intercept"] + pnames],
})
fixed["beats_2pp"] = (fixed["ci_hi_pp"] < -2) | (fixed["ci_lo_pp"] > 2)

s2_rep = float(fit.cov_re.iloc[0, 0])
s2_e = float(fit.scale)
s2_f = float(np.var(fit.model.exog @ fe.values, ddof=1))
icc = s2_rep / (s2_rep + s2_e)
r2_m = s2_f / (s2_f + s2_rep + s2_e)
r2_c = (s2_f + s2_rep) / (s2_f + s2_rep + s2_e)

# 逐轴 ΔR²：删一个轴重拟合，看 marginal R² 掉多少
def r2_of(formula):
    f = smf.mixedlm(formula, long, groups=long["rep_id"]).fit(reml=True, method="lbfgs")
    fe_ = f.fe_params
    s2f = float(np.var(f.model.exog @ fe_.values, ddof=1))
    s2a = float(f.cov_re.iloc[0, 0]); s2r = float(f.scale)
    return s2f / (s2f + s2a + s2r), s2a, s2r

r2_full = r2_m
drops = {}
for ax in ("scale", "bg", "cc"):
    f2 = "TV ~ " + " + ".join([a for a in ("scale", "bg", "cc") if a != ax])
    r2_red, _, _ = r2_of(f2)
    drops[f"drop_{ax}"] = round(r2_full - r2_red, 4)

var_tbl = pd.DataFrame([dict(
    n_obs=len(long), n_rep=K, n_per_group=8,
    s2_fixed=round(s2_f, 4), s2_rep=round(s2_rep, 4), s2_resid=round(s2_e, 4),
    sd_rep=round(np.sqrt(s2_rep), 4), sd_resid=round(np.sqrt(s2_e), 4),
    ICC_rep=round(icc, 4), R2_marginal=round(r2_m, 4), R2_conditional=round(r2_c, 4),
    deltaR2_scale=drops["drop_scale"], deltaR2_bg=drops["drop_bg"], deltaR2_cc=drops["drop_cc"],
    ML_s2rep=round(float(fit_ml.cov_re.iloc[0, 0]), 4), REML_s2rep=round(s2_rep, 4),
    converged=bool(fit.converged))])

# 自检：REML CI vs cluster bootstrap basic CI
b36 = pd.read_csv(os.path.join(R, "tbl_Z36_2cubed_effects_ci.csv")).set_index("term")
key_map = {"scale": "scale_bg", "bg": "bg_genes", "cc": "cc_none", "Intercept": "intercept"}
cmp_tbl = []
for t in fixed["term"]:
    row = dict(term=t, reml_effect_pp=round(float(fixed.loc[fixed.term == t, "effect_pp"].iloc[0]), 3),
               reml_ci_lo=round(float(fixed.loc[fixed.term == t, "ci_lo_pp"].iloc[0]), 3),
               reml_ci_hi=round(float(fixed.loc[fixed.term == t, "ci_hi_pp"].iloc[0]), 3))
    k = key_map.get(t)
    if k and k in b36.index:
        row.update(boot_effect_pp=round(float(b36.loc[k, "effect_pp"]), 3),
                   boot_ci_lo=round(float(b36.loc[k, "effect_lo"]), 3),
                   boot_ci_hi=round(float(b36.loc[k, "effect_hi"]), 3))
        row["width_diff_pp"] = round(abs((row["reml_ci_hi"] - row["reml_ci_lo"]) -
                                          (row["boot_ci_hi"] - row["boot_ci_lo"])), 3)
    cmp_tbl.append(row)
cmp_tbl = pd.DataFrame(cmp_tbl)

fixed.round(4).to_csv(os.path.join(R, "tbl_Z42_reml_fixed.csv"), index=False)
var_tbl.to_csv(os.path.join(R, "tbl_Z43_variance_components.csv"), index=False)
cmp_tbl.to_csv(os.path.join(R, "tbl_Z44_reml_vs_boot.csv"), index=False)
pd.DataFrame(sat_rows).to_csv(os.path.join(R, "tbl_Z45_saturated_check.csv"), index=False)

pd.set_option("display.width", 220)
print("=== 识别性检查 ===")
print(pd.DataFrame(sat_rows).to_string(index=False))
print("\n=== REML 主效应（effect_pp = 2 x coef_half，与 tbl_Z26 同口径）===")
print(fixed.round(3).to_string(index=False))
print("\n=== 方差分量与 Nakagawa R² ===")
print(var_tbl.to_string(index=False))
print("\n=== 自检：REML CI 对 cluster bootstrap basic CI ===")
print(cmp_tbl.to_string(index=False))
