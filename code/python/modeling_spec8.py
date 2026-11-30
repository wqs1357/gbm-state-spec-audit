# -*- coding: utf-8 -*-
"""2^3 全因子建模（TV 响应，16 观测含 half-split 复本）+ 方法层 TV 口径统一"""
import os
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

REPRO = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
FOUR = ["AC", "MES", "NPC", "OPC"]

# ---------- 1. 读 half-split 复本（16 观测） ----------
rep = pd.read_csv(os.path.join(REPRO, "tbl_Z24_spec8_halfsplit.csv"))
parts = rep["tag"].str.rsplit("_", n=2, expand=True)
rep["scale_bg"] = parts[0]
rep["bg"] = parts[1]
rep["cc"] = parts[2]
rep["x_scale"] = np.where(rep["scale_bg"] == "sample", 1, -1)
rep["x_bg"] = np.where(rep["bg"] == "detected", 1, -1)
rep["x_cc"] = np.where(rep["cc"] == "none", 1, -1)
rep["y"] = rep["TV_pp"]
print("观测数:", len(rep), " 每格:", rep.groupby("tag").size().unique())

# ---------- 2. OLS 全交互 ----------
mod = smf.ols("y ~ x_scale * x_bg * x_cc", data=rep).fit()
print("\n=== 系数（数值编码 ±1，系数 = 对比之半，主效应 = 2×系数）===")
coef = pd.DataFrame({
    "term": mod.params.index,
    "coef_half": mod.params.values,
    "effect_pp": mod.params.values * 2,
    "se": mod.bse.values,
    "t": mod.tvalues.values,
    "p": mod.pvalues.values,
})
coef["effect_pp"] = np.where(coef["term"] == "Intercept", np.nan, coef["effect_pp"])
print(coef.round(4).to_string(index=False))
print(f"\nR² = {mod.rsquared:.4f}  adj R² = {mod.rsquared_adj:.4f}  resid SD = {np.sqrt(mod.mse_resid):.4f} pp")

# ---------- 3. 类型 III ANOVA + η² ----------
aov = anova_lm(mod, typ=3)
ss_total = aov["sum_sq"].sum()
aov["eta2"] = aov["sum_sq"] / ss_total
aov["eta2_partial"] = aov["sum_sq"] / (aov["sum_sq"] + aov.loc["Residual", "sum_sq"])
aov = aov.reset_index().rename(columns={"index": "term"})
print("\n=== 类型 III ANOVA ===")
print(aov.round(4).to_string(index=False))

aov.to_csv(os.path.join(REPRO, "tbl_Z25_anova_spec8.csv"), index=False, encoding="utf-8-sig")
coef.to_csv(os.path.join(REPRO, "tbl_Z26_effects_spec8.csv"), index=False, encoding="utf-8-sig")

# ---------- 4. 纯误差 vs 效应 ----------
within = rep.groupby("tag")["y"].agg(lambda g: abs(g.iloc[0] - g.iloc[1]))
pure_sd = within.values.std(ddof=1) / np.sqrt(2)
print(f"\n纯误差 SD = {pure_sd:.4f} pp；最大格 TV = {rep['y'].mean().groupby(rep['tag']).max() if False else rep.groupby('tag')['y'].mean().max():.3f} pp")

# ---------- 5. 多轴响应：κ 与宏 F1（8 点，仅报拟合，不做推断） ----------
full = pd.read_csv(os.path.join(REPRO, "tbl_Z23_spec8_full.csv"))
full["scale_bg"] = full["scale_bg"]
full["x_scale"] = np.where(full["scale_bg"] == "sample", 1, -1)
full["x_bg"] = np.where(full["bg"] == "detected", 1, -1)
full["x_cc"] = np.where(full["cc"] == "none", 1, -1)
rows = []
for ycol in ["kappa", "macroF1"]:
    m = smf.ols(f"{ycol} ~ x_scale * x_bg * x_cc", data=full).fit()
    for t, b in m.params.items():
        rows.append(dict(response=ycol, term=t, coef=b, effect=b * 2 if t != "Intercept" else np.nan,
                         R2=round(m.rsquared, 4)))
mult = pd.DataFrame(rows)
print("\n=== 副响应（8 点，仅点估计，无推断）===")
print(mult.round(4).to_string(index=False))
mult.to_csv(os.path.join(REPRO, "tbl_Z27_multiresponse.csv"), index=False, encoding="utf-8-sig")

# ---------- 6. 方法层 TV 统一口径 ----------
ref = np.array([14.01, 74.02, 7.16, 4.81])
methods = {
    "singscore": [14.01, 74.02, 7.16, 4.81],
    "AUCell": [16.01, 73.80, 6.09, 4.09],
    "ssGSEA": [11.72, 84.63, 2.58, 1.08],
    "GSVA_gauss": [13.96, 35.82, 40.96, 9.26],
}
lt = []
for k, v in methods.items():
    p = np.array(v)
    lt.append(dict(method=k, AC=v[0], MES=v[1], NPC=v[2], OPC=v[3],
                   TV_pp=round(0.5 * np.abs(p - ref).sum(), 2),
                   max_shift_pp=round(np.abs(p - ref).max(), 2)))
lt = pd.DataFrame(lt)
print("\n=== 方法层 TV（同一参照，4 类占比）===")
print(lt.to_string(index=False))

impl_max = full["TV_pp"].max()
impl_med = full["TV_pp"].median()
method_max = lt["TV_pp"].max()
print(f"\n实现层：max={impl_max:.2f} pp  median={impl_med:.2f} pp")
print(f"方法层：max={method_max:.2f} pp")
print(f"口径A 极值/极值 = {method_max/impl_max:.2f} 倍")
print(f"口径B 中位/极值 = {method_max/impl_med:.2f} 倍")

ratio = pd.DataFrame([
    dict(definition="max_vs_max", numerator_pp=method_max, denominator_pp=impl_max,
         ratio=round(method_max / impl_max, 2)),
    dict(definition="max_vs_median", numerator_pp=method_max, denominator_pp=impl_med,
         ratio=round(method_max / impl_med, 2)),
])
lt.to_csv(os.path.join(REPRO, "tbl_Z28_layer_tv.csv"), index=False, encoding="utf-8-sig")
ratio.to_csv(os.path.join(REPRO, "tbl_Z29_ratio.csv"), index=False, encoding="utf-8-sig")
print("\nsaved tbl_Z25..Z29")
