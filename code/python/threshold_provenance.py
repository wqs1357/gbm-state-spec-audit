"""
2 pp / 0.05 kappa 阈值的来源标定（数据驱动，不是约定）
三个锚：
  A 抽样噪声锚：2 pp 相对样本层 bootstrap SD 分布的位置
  B 传导锚：2 pp 经经验斜率换算成 connectivity rho 损失，再比官方 |C| 中位
  C 置换锚：2 pp 相当于把 43 个样本里的几个换成另一批（单样本置换 SD 推导）
附带：kappa 阈值与 TV 阈值的严格度是否等价（8 格 TV-acc 关系反推）
输出 tbl_Z46_threshold_provenance.csv
"""
import os
import numpy as np
import pandas as pd

R = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
OUT = os.path.join(R, "tbl_Z46_threshold_provenance.csv")

THR_TV = 2.0      # pp
THR_KAPPA = 0.05
REPL_NOISE = 0.046  # half-split 复本纯噪声 SD (pp)
CC_MED = 0.0111    # 官方 connectivity |C| 中位
N_SPEC = 43        # GSE148842 样本数

rows = []

# ---------- A 抽样噪声锚 ----------
z34 = pd.read_csv(os.path.join(R, "tbl_Z34_boot_tv_specimen.csv"))
z34 = z34[z34["spec"] != "global_all_regress"].copy()
sd = z34["sd"].to_numpy(dtype=float)
print("=== A. 抽样噪声锚 ===")
print("各格 bootstrap SD:", dict(zip(z34["spec"], np.round(sd, 3))))
sd_med, sd_mean, sd_min, sd_max = np.median(sd), sd.mean(), sd.min(), sd.max()
for k, v in [("SD 中位", sd_med), ("SD 均值", sd_mean), ("SD 最小", sd_min), ("SD 最大", sd_max)]:
    rows.append(["A_sampling_noise", k, round(float(v), 4), "pp", ""])
rows.append(["A_sampling_noise", "2 pp / SD 中位", round(float(THR_TV / sd_med), 3), "倍", ""])
rows.append(["A_sampling_noise", "2 pp / SD 均值", round(float(THR_TV / sd_mean), 3), "倍", ""])
rows.append(["A_sampling_noise", "2 pp / 复本噪声", round(float(THR_TV / REPL_NOISE), 1), "倍", ""])
# 2 pp 在 7 个格的 bootstrap 分布里的分位位置
rows.append(["A_sampling_noise", "2 pp 相对 7 格 SD 的分位", round(float((sd < THR_TV).mean() * 100), 1), "% below", ""])
print("2 pp = %.2f x SD_med (%.3f); = %.1f x replication noise" % (THR_TV / sd_med, sd_med, THR_TV / REPL_NOISE))

# ---------- B 传导锚 ----------
fam = [("AUCell", 2.01, 0.97587), ("ssGSEA", 10.60, 0.97111), ("GSVA", 38.25, 0.92665)]
x = np.array([0.0] + [f[1] for f in fam])
y = np.array([0.0] + [1 - f[2] for f in fam])
slope0 = float((x @ y) / (x @ x))                      # 过原点
slope_c, intercept_c = np.polyfit(x, y, 1)             # 自由截距
print("\n=== B. 传导锚 ===")
print("过原点斜率 %.6f /pp (每 10 pp %.4f)" % (slope0, slope0 * 10))
print("自由截距斜率 %.6f /pp, 截距 %.5f" % (slope_c, intercept_c))
loss_2pp = slope0 * THR_TV
rows.append(["B_transmission", "斜率(过原点)", round(slope0, 6), "rho/pp", ""])
rows.append(["B_transmission", "斜率(10 pp)", round(slope0 * 10, 5), "rho/10pp", ""])
rows.append(["B_transmission", "斜率(自由截距)", round(float(slope_c), 6), "rho/pp", ""])
rows.append(["B_transmission", "2 pp 折合 rho 损失", round(float(loss_2pp), 6), "rho", ""])
rows.append(["B_transmission", "占官方|C|中位比例", round(float(loss_2pp / CC_MED * 100), 2), "%", ""])
# 反向：把"占 |C| 30%/50%"反解成 pp
for frac in (0.3, 0.5):
    rows.append(["B_transmission", f"吃掉 |C| {int(frac*100)}% 所需 pp",
                 round(float(frac * CC_MED / slope0), 2), "pp", ""])
print("2 pp -> rho loss %.5f = %.1f%% of |C| median" % (loss_2pp, loss_2pp / CC_MED * 100))

# ---------- C 置换锚 ----------
a = pd.read_csv(os.path.join(R, "assign_148842_global_all_regress.csv"))
p = (a.groupby(["sample", "our_state"]).size().unstack(fill_value=0))
p = p.div(p.sum(1), axis=0) * 100
m = p.shape[0]
print("\n=== C. 置换锚 ===")
print("样本数 m =", m, "| 每样本判为各类的占比（%）前 3 行：")
print(p.head(3).round(2))
sd_p = p.std(ddof=1)
print("跨样本占比 SD（pp）:", sd_p.round(2).to_dict())
# 单样本替换：Δp = (p_j' - p_j)/m, 独立同分布 => SD(Δp) = sqrt(2)*SD_p/m
sd_one = {c: float(np.sqrt(2) * sd_p[c] / m) for c in p.columns}
print("换掉 1 个样本的典型位移 SD（pp）:", {k: round(v, 3) for k, v in sd_one.items()})
for c in p.columns:
    rows.append(["C_permutation", f"跨样本占比SD[{c}]", round(float(sd_p[c]), 2), "pp", ""])
    rows.append(["C_permutation", f"换1样本位移SD[{c}]", round(sd_one[c], 3), "pp", ""])
# 达到 2 pp 需要独立替换几个样本：sqrt(n)*sd_one = 2
n_need = {c: float((THR_TV / sd_one[c]) ** 2) for c in p.columns}
print("达到 2 pp 需替换的样本数:", {k: round(v, 1) for k, v in n_need.items()})
for c in p.columns:
    rows.append(["C_permutation", f"达 2pp 需换样本数[{c}]", round(n_need[c], 1), "个", f"占 {n_need[c]/m*100:.0f}%"])
# 与 bootstrap 对照：bootstrap SD 应约 = SD_p/sqrt(m)
print("\n理论 bootstrap SD (SD_p/sqrt(m)):", {c: round(float(sd_p[c]) / np.sqrt(m), 3) for c in p.columns})

# ---------- D kappa 阈值的严格度 ----------
z23 = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv"))
z23n = z23[z23["tag"] != "global_all_regress"].copy()
print("\n=== D. kappa 阈值 vs TV 阈值 ===")
print(z23n[["tag", "TV_pp", "kappa"]].round(4).to_string(index=False))
tv = z23n["TV_pp"].to_numpy(dtype=float)
kp = z23n["kappa"].to_numpy(dtype=float)
drop = 1 - kp
print("kappa 降幅: min %.4f (%s), max %.4f (%s), 全部 > 0.05 ? %s"
      % (drop.min(), z23n.iloc[int(drop.argmin())]["tag"],
         drop.max(), z23n.iloc[int(drop.argmax())]["tag"], bool(drop.min() > THR_KAPPA)))
# TV 单变量能否预测 kappa（含参照点）
tv_all = z23["TV_pp"].to_numpy(dtype=float)
kp_all = z23["kappa"].to_numpy(dtype=float)
b1, b0 = np.polyfit(tv_all, kp_all, 1)
pred = b0 + b1 * tv_all
ss_res = float(((kp_all - pred) ** 2).sum())
ss_tot = float(((kp_all - kp_all.mean()) ** 2).sum())
r2 = 1 - ss_res / ss_tot
print("含参照拟合: kappa = %.4f %+.4f * TV, R2 = %.3f" % (b0, b1, r2))
print("最大残差 %.4f (%s)" % (float(np.abs(kp_all - pred).max()),
                             z23.iloc[int(np.abs(kp_all - pred).argmax())]["tag"]))
rows.append(["D_severity", "8 格 kappa 降幅最小", round(float(drop.min()), 4), "kappa",
             str(z23n.iloc[int(drop.argmin())]["tag"])])
rows.append(["D_severity", "8 格 kappa 降幅最大", round(float(drop.max()), 4), "kappa",
             str(z23n.iloc[int(drop.argmax())]["tag"])])
rows.append(["D_severity", "全部格越过 0.05?", "TRUE" if drop.min() > THR_KAPPA else "FALSE", "", ""])
rows.append(["D_severity", "TV 单变量预测 kappa 的 R2", round(float(r2), 3), "", "低 R2 = 两响应不可互推"])
rows.append(["D_severity", "TV 单变量残差最大", round(float(np.abs(kp_all - pred).max()), 4), "kappa",
             str(z23.iloc[int(np.abs(kp_all - pred).argmax())]["tag"])])

out = pd.DataFrame(rows, columns=["anchor", "item", "value", "unit", "note"])
out.to_csv(OUT, index=False, encoding="utf-8-sig")
print("\nsaved:", OUT, "| rows =", len(out))
