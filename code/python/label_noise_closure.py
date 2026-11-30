# -*- coding: utf-8 -*-
"""闭环分析 v3（最终版）
设计：以官方标签为真值，按可控污染率注入标签噪声，测得噪声水平（kappa），
      再量化「标签噪声 → 状态签名偏移 → 状态间相关 → 连接性 ρ 与排序」的传导。
不用自算标签作真值，避免把实现误差当成数据事实。
"""
import io, sys, os, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr, kendalltau
from sklearn.metrics import cohen_kappa_score
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

ANA = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis"
CACHE = os.path.join(ANA, "cache_229779")
RES = r"D:\github\scan 1\文章和数据"
OUTD = os.path.join(ANA, "closure")
os.makedirs(OUTD, exist_ok=True)

SEED = 20261127
STATES = ["AC", "MES", "NPC", "OPC"]   # 字母序，供 searchsorted 使用
COLS = ["MES2", "MES1", "AC", "OPC", "NPC1", "NPC2"]

def hr(t):
    print("\n" + "=" * 72); print(t); print("=" * 72)

def sp(a, b):
    return float(spearmanr(a, b).statistic)

# ---------- 数据 ----------
X = np.load(os.path.join(CACHE, "X.npy"))
genes = np.load(os.path.join(CACHE, "genes.npy"), allow_pickle=True)
met = pd.read_csv(os.path.join(CACHE, "meta.csv"))
lab = met["state"].to_numpy()
keep = X.sum(axis=1) > 0
g = genes[keep]; Xk = X[keep, :]
Xlog = np.load(os.path.join(CACHE, "Xlog.npy"))
assert Xlog.shape == Xk.shape and np.isfinite(Xlog).all()
print("Xlog:", Xlog.shape, "| 细胞:", len(met))
print("状态计数:", pd.Series(lab).value_counts().to_dict())
assert set(lab) == set(STATES), "标签集合异常"

# ---------- 1. 真标签签名 ----------
hr("1. 真标签下的状态签名")
S_true = {s: Xlog[:, lab == s].mean(axis=1) for s in STATES}
for s in STATES:
    print("  %-4s n=%d 均值=%.4f SD=%.3f" % (s, (lab == s).sum(), S_true[s].mean(), S_true[s].std()))

M_true = np.ones((4, 4))
print("\n状态签名两两 Spearman ρ:")
for i, a in enumerate(STATES):
    for j, b in enumerate(STATES):
        if i < j:
            r = sp(S_true[a], S_true[b]); M_true[i, j] = M_true[j, i] = r
            print("  %-4s vs %-4s : %+.4f" % (a, b, r))
off_mean = float((M_true.sum() - 4) / 12)
print("非对角 12 对均值 = %.4f" % off_mean)

# ---------- 2. split-half R0 ----------
hr("2. split-half 可靠性 R0")
def split_half(labels, nrep=5, seed_off=0):
    out = {}
    for s in STATES:
        idx = np.where(labels == s)[0]
        if len(idx) < 20:
            out[s] = np.nan; continue
        rs = []
        rr = np.random.default_rng(SEED + 900 + seed_off)
        for _ in range(nrep):
            perm = rr.permutation(idx); h = len(perm) // 2
            rs.append(sp(Xlog[:, perm[:h]].mean(axis=1), Xlog[:, perm[h:]].mean(axis=1)))
        r = float(np.nanmean(rs))
        out[s] = 2 * r / (1 + r)
    return out

R0 = split_half(lab)
for s in STATES:
    print("  %-4s R0(SB)=%.4f" % (s, R0[s]))

# ---------- 3. 参数化噪声注入 ----------
hr("3. 污染率注入与实测 kappa 标定")
def inject(labels, p, rng_local):
    new = labels.copy()
    n = len(labels)
    m = rng_local.random(n) < p
    idx = np.where(m)[0]
    if len(idx) > 0:
        cur = np.searchsorted(np.array(STATES), labels[idx])
        delta = rng_local.integers(1, 4, size=len(idx))
        new[idx] = np.array(STATES)[(cur + delta) % 4]
    return new

for p in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
    ks = [cohen_kappa_score(lab, inject(lab, p, np.random.default_rng(SEED + 200 + k))) for k in range(5)]
    print("  p=%.1f -> kappa 均值=%.4f (范围 %.4f-%.4f)" % (p, np.mean(ks), min(ks), max(ks)))

# ---------- 4. 主循环 ----------
hr("4. 各污染水平下的签名偏移、可靠性与连接性变动")
PS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
NREP = 20
rows = []
for p in PS:
    for rep in range(NREP):
        rr = np.random.default_rng(SEED + int(p * 1000) + rep)
        lab_n = inject(lab, p, rr)
        S_n = {s: (Xlog[:, lab_n == s].mean(axis=1) if (lab_n == s).sum() > 0 else None)
               for s in STATES}
        kappa_n = float(cohen_kappa_score(lab, lab_n))
        R1 = split_half(lab_n, nrep=3, seed_off=rep)
        for s in STATES:
            if S_n[s] is None:
                continue
            rows.append({"p": p, "rep": rep, "kappa": kappa_n, "state": s,
                         "rho_sig": sp(S_n[s], S_true[s]),
                         "R1": R1[s], "R0": R0[s],
                         "share": float((lab_n == s).mean())})
        for i, a in enumerate(STATES):
            for j, b in enumerate(STATES):
                if i < j and S_n[a] is not None and S_n[b] is not None:
                    rows.append({"p": p, "rep": rep, "kappa": kappa_n,
                                 "state": f"{a}|{b}", "rho_sig": sp(S_n[a], S_true[b]),
                                 "R1": np.nan, "R0": np.nan, "share": np.nan})
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUTD, "tbl_U4_污染水平全记录.csv"), index=False)

main = df[df["state"].isin(STATES)].copy()
agg = main.groupby("p").agg(kappa=("kappa", "mean"), rho_sig=("rho_sig", "mean"),
                            rho_sig_sd=("rho_sig", "std"), R1=("R1", "mean"))
print("\n签名层面（每状态平均）:")
print(agg.round(4).to_string())

print("\n逐状态 ρ(签名_noisy, 签名_true):")
pivot = main.pivot_table(index="p", columns="state", values="rho_sig", aggfunc="mean")
print(pivot.round(4).to_string())

print("\nR0 → R1 随污染率:")
r1tab = main.pivot_table(index="p", columns="state", values="R1", aggfunc="mean")
print(r1tab.round(4).to_string())

# 状态对层面的偏移（用伪 TCS 视角）
pair = df[df["state"].str.contains(r"\|", regex=True)].copy()
print("\n状态对 ρ 随污染率（以真标签下的值为基准）:")
ptab = pair.pivot_table(index="p", columns="state", values="rho_sig", aggfunc="mean")
ptab.to_csv(os.path.join(OUTD, "tbl_U6_状态对ρ随污染.csv"))
print(ptab.round(4).to_string())
dtab = ptab.subtract(pd.Series({c: M_true[STATES.index(c.split("|")[0]), STATES.index(c.split("|")[1])]
                                for c in ptab.columns}))
print("\n相对真标签的偏移量 Δ:\n%s" % dtab.round(4).to_string())

sign_flip = {}
for p, row in dtab.iterrows():
    base = pd.Series({c: M_true[STATES.index(c.split("|")[0]), STATES.index(c.split("|")[1])]
                      for c in dtab.columns})
    sign_flip[p] = int((np.sign(base) != np.sign(base + row)).sum())
print("\n各污染率下状态对符号翻转数:", sign_flip)

# ---------- 5. 官方 connectivity ----------
hr("5. 官方 connectivity 量级与状态特异性")
MOESM11 = os.path.join(RES, "41467_2025_67783_MOESM11_ESM.xlsx")
xl = pd.ExcelFile(MOESM11)
sheet = [s for s in xl.sheet_names if s.startswith("Figure 2h")][0]
raw4 = pd.read_excel(MOESM11, sheet_name=sheet, nrows=5)
print("前 5 行首列:", list(raw4.iloc[:, 0]))
assert list(raw4.iloc[:4, 0]) == STATES, "前 4 行应为 AC/MES/NPC/OPC"
drug = raw4.iloc[:4].set_index(raw4.columns[0])
drug = drug.apply(pd.to_numeric, errors="coerce")
print("sheet=%s shape=%s" % (sheet, drug.shape))
print("化合物列数: %d" % drug.shape[1])
assert drug.shape[0] == 4 and drug.shape[1] >= 40, "connectivity 表结构异常"
assert np.isfinite(drug.to_numpy(dtype=float)).all(), "存在非数值单元格"
vals = drug.to_numpy(dtype=float)
print("值域 [%.4f, %.4f] 均值=%.4f SD=%.4f" %
      (np.nanmin(vals), np.nanmax(vals), np.nanmean(vals), np.nanstd(vals)))
absmed = float(np.nanmedian(np.abs(vals)))
q25, q75 = np.nanpercentile(np.abs(vals), [25, 75])
print("|值| 中位=%.4f IQR=[%.4f, %.4f] 负值比例=%.4f" % (absmed, q25, q75, (vals < 0).mean()))
print("绝对值 < 0.01 的比例=%.4f  < 0.02 的比例=%.4f" %
      ((np.abs(vals) < 0.01).mean(), (np.abs(vals) < 0.02).mean()))

SM = np.ones((4, 4))
print("\n4 状态 connectivity 向量间 Spearman ρ（52 化合物）:")
for i in range(4):
    for j in range(4):
        if i < j:
            r = sp(drug.iloc[i], drug.iloc[j]); SM[i, j] = SM[j, i] = r
            print("  %-4s vs %-4s : %+.4f" % (drug.index[i], drug.index[j], r))
sm_off = float((SM.sum() - 4) / 12)
print("非对角均值 = %.4f" % sm_off)
drug.to_csv(os.path.join(OUTD, "tbl_U8_52化合物connectivity.csv"))
pd.DataFrame(SM, index=drug.index, columns=drug.index).to_csv(
    os.path.join(OUTD, "tbl_U9_状态间相关.csv"))

# ---------- 6. δ 与排序维持率 ----------
hr("6. 由标签噪声导致的 ρ 变动幅度 δ，叠加到官方 connectivity")
delta_by_p = {}
for p in PS:
    sub = pair[pair["p"] == p].copy()
    base = sub["state"].map(
        lambda c: M_true[STATES.index(c.split("|")[0]), STATES.index(c.split("|")[1])])
    delta_by_p[p] = float((sub["rho_sig"] - base).std())

print("各污染率下 δ 的 SD:（伪 TCS 框架，ρ 相对真值的离散度）")
for p in PS:
    print("  p=%.1f  δ_SD=%.4f" % (p, delta_by_p[p]))

rows_stab = []
r2 = np.random.default_rng(SEED + 999)
for p in PS:
    sd = delta_by_p[p]
    for rep in range(100):
        pert = vals + r2.normal(0, sd, size=vals.shape)
        for i, s in enumerate(drug.index):
            a, b = vals[i], pert[i]
            ta = set(np.argsort(-a)[:10]); tb = set(np.argsort(-b)[:10])
            rows_stab.append({"p": p, "rep": rep, "state": s,
                              "sd": sd,
                              "tau": float(kendalltau(a, b).statistic),
                              "top10": len(ta & tb) / 10.0,
                              "flip": float((np.sign(a) != np.sign(b)).mean())})
df_stab = pd.DataFrame(rows_stab)
print("\n排序维持率随 δ:")
print(df_stab.groupby("p")[["sd", "tau", "top10", "flip"]].mean().round(4).to_string())
df_stab.to_csv(os.path.join(OUTD, "tbl_U10_排序维持率.csv"), index=False)

# ---------- 7. 汇总 ----------
hr("7. 汇总")
summary = {
    "n_cells": int(len(met)), "n_genes": int(keep.sum()),
    "state_pair_rho_true_mean": off_mean,
    "R0_SB": {s: float(R0[s]) for s in STATES},
    "R1_by_p": {str(p): float(r1tab.loc[p].mean()) for p in PS},
    "rho_sig_by_p": {str(p): float(pivot.loc[p].mean()) for p in PS},
    "diag_full_by_p": {str(p): float(agg.loc[p, "rho_sig"]) for p in PS},
    "sign_flip_by_p": {str(p): int(sign_flip[p]) for p in PS},
    "delta_sd_by_p": {str(p): float(delta_by_p[p]) for p in PS},
    "official_abs_median": absmed, "official_neg_share": float((vals < 0).mean()),
    "official_state_corr_mean": sm_off,
    "stab": df_stab.groupby("p")[["tau", "top10", "flip"]].mean().round(4).to_dict(),
}
with open(os.path.join(OUTD, "summary.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, ensure_ascii=False, indent=2)
print(json.dumps(summary, ensure_ascii=False, indent=2)[:2500])
print("\nDONE")
