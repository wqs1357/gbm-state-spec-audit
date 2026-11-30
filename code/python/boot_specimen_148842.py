"""
GSE148842 实现自由度的层级正确不确定性：样本（specimen）层 cluster bootstrap + 配对差值
取代原先的逐细胞 bootstrap（后者忽略 43 样本 / 10 供体的聚类结构，与 Squair 2021 / Junttila 2022 冲突）。

口径：
  - TV(g, F) = 0.5 * sum_i |p_g,i - p_F,i|  (pp)，参照格 = global_all_regress
  - 重采样单位 = 样本（specimen，43 个），有放回抽 43 个；同一重采样下所有格用同一权重 -> 配对
  - 点估计锚定全量值（tbl_Z23_spec8_full.csv），CI 用 basic bootstrap 反演
    CI = [2*theta_hat - q97.5, 2*theta_hat - q2.5]（TV 是绝对值泛函，重采样分布有偏，必须反演）
  - 效应 = 2^3 全因子 OLS（±1 编码）在每次重采样下重算 -> beta 的经验分布
  - 稳健性 = leave-one-donor-out（10 供体，样本名前缀 PW0xx 推断）与 leave-one-specimen-out（43）
输出：
  tbl_Z34_boot_tv_specimen.csv
  tbl_Z35_boot_effects_specimen.csv
  tbl_Z36_loo_effects.csv （已并入 Z37，保留历史名不改）
  tbl_Z37_lopo_effects.csv
"""
import os, numpy as np, pandas as pd

R = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
LV = ["AC", "MES", "NPC", "OPC"]

SPECS = {}
for sc in ("global", "sample"):
    for bg in ("all", "detected"):
        for cc in ("regress", "none"):
            SPECS[f"{sc}_{bg}_{cc}"] = (sc, bg, cc)
tags8 = list(SPECS)

def load(tag):
    return pd.read_csv(os.path.join(R, f"assign_148842_{tag}.csv"))

cells = load("global_all_regress")[["cell", "sample"]].rename(columns={"sample": "specimen"})
cells["donor"] = cells["specimen"].str.extract(r"^(PW\d{3})", expand=False)
spec_list = sorted(cells["specimen"].unique())
donor_list = sorted(cells["donor"].dropna().unique())
assert len(spec_list) == 43, len(spec_list)

# 全量点值（TV_pp）—— 作为点估计锚
z = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv")).set_index("tag")
tv_pt = z.loc[tags8, "TV_pp"].to_numpy(float)
prop_pt = z.loc[tags8, LV].to_numpy(float) / 100.0

# 各格 (specimen × 4) 计数
cnt = {}
for tag in tags8:
    d = cells[["cell", "specimen"]].merge(load(tag)[["cell", "our_state"]], on="cell", how="left")
    assert d["our_state"].notna().all(), tag
    m = pd.crosstab(d["specimen"], d["our_state"]).reindex(spec_list).reindex(columns=LV).fillna(0)
    cnt[tag] = m.to_numpy(float)
    # 自检：计数矩阵推出的占比必须与点值一致
    p_chk = cnt[tag].sum(0) / cnt[tag].sum()
    assert np.abs(p_chk - prop_pt[tags8.index(tag)]).max() < 2e-3, tag

def props(w):
    out = {}
    for tag, c in cnt.items():
        num = w @ c
        out[tag] = num / num.sum(1, keepdims=True)
    return out

def tv(p, pf):
    return 0.5 * np.abs(p - pf).sum(1) * 100

rng = np.random.default_rng(20261128)
B, K = 2000, len(spec_list)
w = rng.multinomial(K, np.ones(K) / K, size=B).astype(float)
P = props(w)
tv_all = np.column_stack([tv(P[t], P["global_all_regress"]) for t in tags8])

def stat_basic(v, theta):
    lo_r, hi_r = np.percentile(v, [2.5, 97.5])
    return dict(point=float(theta), mean=float(v.mean()), sd=float(v.std(ddof=1)),
                bias=float(v.mean() - theta),
                lo=float(2 * theta - hi_r), hi=float(2 * theta - lo_r),
                raw_lo=float(lo_r), raw_hi=float(hi_r),
                p_gt2=float((v > 2).mean() * 100))

rows = []
for j, t in enumerate(tags8):
    sc, bg, cc = SPECS[t]
    rows.append(dict(spec=t, scale=sc, bg=bg, cc=cc, **stat_basic(tv_all[:, j], tv_pt[j])))
tv_tbl = pd.DataFrame(rows)

pairs = []
for bg in ("all", "detected"):
    for cc in ("regress", "none"):
        pairs.append((f"scale|{bg}|{cc}", f"sample_{bg}_{cc}", f"global_{bg}_{cc}"))
for sc in ("global", "sample"):
    for cc in ("regress", "none"):
        pairs.append((f"bg|{sc}|{cc}", f"{sc}_detected_{cc}", f"{sc}_all_{cc}"))
for sc in ("global", "sample"):
    for bg in ("all", "detected"):
        pairs.append((f"cc|{sc}|{bg}", f"{sc}_{bg}_none", f"{sc}_{bg}_regress"))

prow = []
for nm, a, b in pairs:
    ia, ib = tags8.index(a), tags8.index(b)
    dlt = tv_all[:, ia] - tv_all[:, ib]
    theta = tv_pt[ia] - tv_pt[ib]
    prow.append(dict(comparison=nm, plus=a, minus=b, **stat_basic(dlt, theta),
                     frac_gt0=float((dlt > 0).mean() * 100),
                     beats_threshold=bool(2 * theta - np.percentile(dlt, 97.5) > 2) if theta > 0
                     else bool(2 * theta - np.percentile(dlt, 2.5) < -2)))
diff_tbl = pd.DataFrame(prow)

X = []
for t in tags8:
    sc, bg, cc = SPECS[t]
    a = 1 if sc == "sample" else -1
    b = 1 if bg == "detected" else -1
    c = 1 if cc == "none" else -1
    X.append([1, a, b, c, a * b, a * c, b * c, a * b * c])
X = np.array(X, float)
Finv = np.linalg.pinv(X)
names = ["intercept", "scale_bg", "bg_genes", "cc_none", "scale*bg", "scale*cc", "bg*cc", "scale*bg*cc"]
beta_b = (Finv @ tv_all.T).T
beta_pt = Finv @ tv_pt

erow = []
for i, nm in enumerate(names):
    d = stat_basic(beta_b[:, i], beta_pt[i])
    d["term"] = nm
    erow.append(d)
eff_tbl = pd.DataFrame(erow)
# ±1 编码下的系数是"半差"；效应量 effect_pp = 2 * coef（与 tbl_Z26 的 effect_pp 同口径）
eff_tbl["effect_pp"] = 2 * eff_tbl["point"]
eff_tbl["effect_lo"] = 2 * eff_tbl["lo"]
eff_tbl["effect_hi"] = 2 * eff_tbl["hi"]
eff_tbl["beats_2pp"] = (eff_tbl["effect_hi"] < -2) | (eff_tbl["effect_lo"] > 2)
eff_tbl = eff_tbl[["term", "point", "effect_pp", "sd", "bias", "lo", "effect_lo", "effect_hi", "beats_2pp"]]

def loo_effects(group_col, groups):
    out = []
    for g in groups:
        keep = cells[group_col].to_numpy() != g
        wsel = np.zeros((1, K))
        wsel[0, np.isin(spec_list, cells.loc[keep, "specimen"].unique())] = 1.0
        Pg = props(wsel)
        tvg = np.array([tv(Pg[t], Pg["global_all_regress"])[0] for t in tags8])
        out.append((g, tvg, Finv @ tvg))
    return out

lrow = []
for lvl, groups in (("donor", donor_list), ("specimen", spec_list)):
    res = loo_effects("donor" if lvl == "donor" else "specimen", groups)
    for i, nm in enumerate(names):
        vals = np.array([r[2][i] for r in res])
        lrow.append(dict(level=lvl, n_dropped=len(res), term=nm, full=float(beta_pt[i]),
                         mean_loo=float(vals.mean()),
                         loo_min=float(vals.min()), loo_max=float(vals.max()),
                         max_abs_dev=float(np.abs(vals - beta_pt[i]).max()),
                         sign_stable=bool(np.all(np.sign(vals) == np.sign(beta_pt[i])))))
loo_tbl = pd.DataFrame(lrow)

tv_tbl.round(4).to_csv(os.path.join(R, "tbl_Z34_boot_tv_specimen.csv"), index=False)
diff_tbl.round(4).to_csv(os.path.join(R, "tbl_Z35_boot_effects_specimen.csv"), index=False)
eff_tbl.round(4).to_csv(os.path.join(R, "tbl_Z36_2cubed_effects_ci.csv"), index=False)
loo_tbl.round(4).to_csv(os.path.join(R, "tbl_Z37_lopo_effects.csv"), index=False)

pd.set_option("display.width", 210)
print("=== TV (pp): full-data point + specimen-cluster bootstrap CI (basic), B=%d ===" % B)
print(tv_tbl[["spec", "point", "mean", "sd", "bias", "lo", "hi", "p_gt2"]].to_string(index=False))
print("\n=== paired differences (pp) ===")
print(diff_tbl[["comparison", "point", "sd", "lo", "hi", "frac_gt0", "beats_threshold"]].to_string(index=False))
print("\n=== 2^3 effects (pp), point anchored on full data ===")
print(eff_tbl.to_string(index=False))
print("\n=== LOO sign stability ===")
print(loo_tbl[["level", "n_dropped", "term", "full", "loo_min", "loo_max", "max_abs_dev", "sign_stable"]].to_string(index=False))

# 与复本纯噪声比较
sd_pure = 0.0458
print("\n=== sampling SD / replicate noise ratio (pp) ===")
for _, r in tv_tbl.iterrows():
    if r["sd"] > 0:
        print(f"{r['spec']:26s} sampling_sd={r['sd']:.3f}  ratio={r['sd']/sd_pure:6.1f}x")
print("\ndonors:", donor_list, "| n_specimen:", K, "| n_cells:", len(cells))
