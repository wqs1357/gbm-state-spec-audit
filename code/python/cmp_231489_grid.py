"""
GSE231489 4 格可移植性检验（事先声明判据，再计算）
判据：
  (1) 主判据  符号一致性：同一对比（bg / cc / bg×cc）在两数据集上效应符号是否相同
  (2) 描述性  量级比 = |effect_231489| / |effect_148842|，仅作描述，不作通过验标准
  (3) 结论分级 3/3 同号 = 效应结构可移植；2/3 = 部分可移植；<=1/3 = 不可移植
输出：
  tbl_Z38_231489_grid.csv          4 格占比/TV/acc/kappa/rho
  tbl_Z39_transfer_effects.csv     两队列 2^2 对比与符号一致性
  tbl_Z40_transfer_sct.csv         SCT 在 231489 的重排幅度（同口径 vf=3000 与全基因两版）
"""
import os, numpy as np, pandas as pd
from sklearn.metrics import cohen_kappa_score, f1_score

R = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
RAW = r"D:\github\scan 1\原始数据"
LV = ["AC", "MES", "NPC", "OPC"]
SIX = ["MES1", "MES2", "AC", "NPC1", "NPC2", "OPC"]
GRID = ["global_all_regress", "global_detected_regress", "global_all_none", "global_detected_none"]
CATS = pd.CategoricalDtype(LV)

def tvpp(p, q):
    return 0.5 * np.abs(np.asarray(p, float) - np.asarray(q, float)).sum() * 100

meta = pd.read_csv(os.path.join(RAW, "GSE231489_cellMetadata.tsv.gz"), sep="\t", index_col=0)

def load_assign(path):
    a = pd.read_csv(path).set_index("cell")
    common = meta.index.intersection(a.index)
    assert len(common) == len(meta), (path, len(common), len(meta))
    return a.loc[common], meta.loc[common]

p_ref, acc_ref, _, _ = (lambda a, m: (a["our_state"].value_counts(normalize=True).reindex(LV).fillna(0).to_numpy(),
                                       (a["our_state"] == m["Neftel_State"]).mean(), 0, 0))(
    *load_assign(os.path.join(R, "assign_231489_global_all_regress.csv")))

rows = []
for tag in GRID:
    a, m = load_assign(os.path.join(R, f"assign_231489_{tag}.csv"))
    p = a["our_state"].value_counts(normalize=True).reindex(LV).fillna(0).to_numpy()
    like = pd.read_csv(os.path.join(R, f"repro_like_231489_{tag}.csv")).set_index("cell").loc[m.index]
    rho = {s: like[f"{s}.like"].corr(m[f"{s}.like"], method="spearman") for s in SIX}
    rows.append(dict(spec=tag, **{f"p_{c}": round(p[i] * 100, 2) for i, c in enumerate(LV)},
                     TV_pp=round(tvpp(p, p_ref), 2),
                     max_shift_pp=round(np.abs(p - p_ref).max() * 100, 2),
                     acc=round((a["our_state"] == m["Neftel_State"]).mean(), 4),
                     kappa=round(cohen_kappa_score(a["our_state"].astype(CATS),
                                                   m["Neftel_State"].astype(CATS)), 4),
                     macroF1=round(f1_score(m["Neftel_State"], a["our_state"], average="macro", labels=LV), 4),
                     rho_min=round(min(rho.values()), 4),
                     rho_MES=round(min(rho["MES1"], rho["MES2"]), 4),
                     rho_NPC=round(min(rho["NPC1"], rho["NPC2"]), 4)))
g_tbl = pd.DataFrame(rows)

# 2^2 饱和设计（4 观测 4 参数）：bg(-1 all / +1 detected) × cc(-1 regress / +1 none)
X2 = np.array([[1, -1, -1, 1],    # all_regress
               [1,  1, -1, -1],   # detected_regress
               [1, -1,  1, -1],   # all_none
               [1,  1,  1, 1]], float)   # detected_none
def effects2(tv):
    b = np.linalg.pinv(X2) @ np.asarray(tv, float)
    return dict(intercept=b[0], bg=2 * b[1], cc=2 * b[2], bg_cc=2 * b[3])

e231 = effects2(g_tbl["TV_pp"].to_numpy())
z = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv")).set_index("tag")
e148 = effects2([float(z.loc[t, "TV_pp"]) for t in GRID])
e26 = pd.read_csv(os.path.join(R, "tbl_Z26_effects_spec8.csv")).set_index("term")["effect_pp"]

cmp_rows = []
def add(name, v148, v231, note=""):
    ok = (abs(v148) > 1e-9) and (v231 == v231) and (abs(v231) > 1e-9)
    cmp_rows.append(dict(contrast=name, effect_148842_pp=round(v148, 2),
                         effect_231489_pp=(round(v231, 2) if v231 == v231 else np.nan),
                         ratio=(round(abs(v231) / abs(v148), 3) if ok else np.nan),
                         sign_agree=(bool(np.sign(v148) == np.sign(v231)) if ok else None),
                         note=note))

add("bg（detected − all）", e26["x_bg"], e231["bg"], "148842 取 16 观测全因子，231489 取 4 格")
add("cc（none − regress）", e26["x_cc"], e231["cc"], "")
add("bg × cc 交互", e26["x_bg:x_cc"], e231["bg_cc"], "")
add("scale（sample − global）", e26["x_scale"], np.nan, "231489 未设分样本格，不可比")
cmp_tbl = pd.DataFrame(cmp_rows)
n_comp = int(cmp_tbl["sign_agree"].notna().sum())
n_agree = int(cmp_tbl["sign_agree"].fillna(False).sum())

sct_rows = []
for f, nm in (("assign_GSE231489_full_sct.csv", "SCT 全基因（旧口径，含 CC 回归）"),
              ("assign_231489_sct_vf3000.csv", "SCT vf=3000（与 148842 同构）")):
    pth = os.path.join(R, f)
    if not os.path.exists(pth):
        continue
    a, m = load_assign(pth)
    p = a["our_state"].value_counts(normalize=True).reindex(LV).fillna(0).to_numpy()
    sct_rows.append(dict(spec=nm, **{f"p_{c}": round(p[i] * 100, 2) for i, c in enumerate(LV)},
                         TV_pp=round(tvpp(p, p_ref), 2),
                         max_shift_pp=round(np.abs(p - p_ref).max() * 100, 2),
                         acc=round((a["our_state"] == m["Neftel_State"]).mean(), 4),
                         kappa=round(cohen_kappa_score(a["our_state"].astype(CATS),
                                                       m["Neftel_State"].astype(CATS)), 4)))
sct_tbl = pd.DataFrame(sct_rows)

g_tbl.to_csv(os.path.join(R, "tbl_Z38_231489_grid.csv"), index=False)
cmp_tbl.to_csv(os.path.join(R, "tbl_Z39_transfer_effects.csv"), index=False)
sct_tbl.to_csv(os.path.join(R, "tbl_Z40_transfer_sct.csv"), index=False)

pd.set_option("display.width", 220)
print("=== GSE231489 4 格（参照 global_all_regress）===")
print(g_tbl.to_string(index=False))
print("official:", (meta["Neftel_State"].value_counts(normalize=True).reindex(LV) * 100).round(2).to_dict())
print("\n=== 两队列 2^2 对比（pp）===")
print(cmp_tbl.to_string(index=False))
print(f"符号一致 {n_agree}/{n_comp} -> "
      + ("效应结构可移植" if n_agree == n_comp else ("部分可移植" if n_agree >= n_comp - 1 else "不可移植")))
print("\n=== SCT 在 231489 的重排 ===")
print(sct_tbl.to_string(index=False) if len(sct_tbl) else "(SCT vf3000 尚未产出)")
print("\n148842 SCT 参照：TV 55.43 pp、kappa 0.2129、MES 20.80 / NPC 57.84 / AC 11.80 / OPC 9.56")
