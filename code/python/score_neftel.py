import sys, io, os
import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
D = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\gse148842_10"
OUTD = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis"
XL = os.path.join(OUTD, "NIHMS1532254-supplement-9.xlsx")

FILES = ["PW051702_vehicle", "PW051704_panobinostat", "PW051708_vehicle",
         "PW052703_etoposide", "PW052705_vehicle", "PW052706_etoposide",
         "PW052709_etoposide", "PW053707_panobinostat", "PW053710_panobinostat",
         "PW053711_vehicle"]

MARK_immune = ["PTPRC", "CD3E", "CD3D", "CD2", "CD14", "LYZ", "CCL5", "MS4A1"]
MARK_vasc = ["PECAM1", "VWF", "CLDN5", "CDH5"]
MARK_oligo = ["MOG", "MBP", "MOBP", "OPALIN"]
MARK_fibro = ["COL1A1", "DCN", "COL6A1"]

# ---------- 1. 解析 Table S2 ----------
raw = pd.read_excel(XL, sheet_name="Table S2", header=None)
COL_NAMES = ["MES2", "MES1", "AC", "OPC", "NPC1", "NPC2", "G1/S", "G2/M"]
mods = {}
for k, nm in enumerate(COL_NAMES):
    v = raw.iloc[5:, k].dropna().astype(str).str.strip()
    v = [x for x in v if x and x.lower() != "nan"]
    mods[nm] = list(dict.fromkeys(v))
print("模块基因数:", {k: len(v) for k, v in mods.items()}, flush=True)

STATES = ["AC", "MES", "NPC", "OPC"]
state_sets = {
    "AC": mods["AC"],
    "MES": list(dict.fromkeys(mods["MES1"] + mods["MES2"])),
    "NPC": list(dict.fromkeys(mods["NPC1"] + mods["NPC2"])),
    "OPC": mods["OPC"],
}
for s in STATES:
    print(f"  {s}: {len(state_sets[s])} genes  e.g. {state_sets[s][:6]}", flush=True)

# ---------- 2. 逐片打分 ----------
rows = []
score_rows = []
match_report = {}
cell_labels_all = []

for name in FILES:
    p = os.path.join(D, name + ".cts.txt.gz")
    df = pd.read_csv(p, sep="\t", compression="gzip")
    gene_col = [c for c in df.columns if str(c).strip().lower() == "gene"][0]
    gid_cols = [c for c in df.columns if str(c).strip().lower() == "gid"]
    df = df.drop(columns=gid_cols).set_index(gene_col)
    mat = df.groupby(level=0).sum()
    genes = list(mat.index)
    cells = list(mat.columns)
    n_gene = len(genes)
    X = mat.to_numpy(dtype=np.float32).T          # cells x genes
    del df, mat

    gidx = {s: [i for i, g in enumerate(genes) if g in set(state_sets[s])] for s in STATES}
    for s in STATES:
        match_report.setdefault(s, []).append((name, len(gidx[s]), len(state_sets[s])))

    n = X.shape[0]
    sc = {s: np.zeros(n, dtype=np.float64) for s in STATES}
    BATCH = 300
    for i0 in range(0, n, BATCH):
        Xb = X[i0:i0 + BATCH].astype(np.float64)
        rk = rankdata(-Xb, axis=1, method="average")   # 1 = 最高表达
        pct = (rk - 1) / (n_gene - 1)
        for s in STATES:
            if gidx[s]:
                sc[s][i0:i0 + BATCH] = pct[:, gidx[s]].mean(axis=1)
        del Xb, rk, pct
    del X

    M = np.column_stack([sc[s] for s in STATES])
    lab = np.array(STATES)[M.argmax(axis=1)]

    # 非肿瘤标志物覆盖（仅统计，不做排除）
    rows.append(dict(slice=name, n_cells=n,
                     **{f"n_{s}": int((lab == s).sum()) for s in STATES},
                     **{f"w_{s}": float((lab == s).mean()) for s in STATES},
                     **{f"mu_{s}": float(sc[s].mean()) for s in STATES}))
    for s in STATES:
        score_rows.append(dict(slice=name, state=s, mean_score=float(sc[s].mean()),
                               sd_score=float(sc[s].std(ddof=1)), n_cells=n))
    print("scored:", name, flush=True)

res = pd.DataFrame(rows)
res["group"] = [n.split("_")[1] for n in res["slice"]]

print("\n" + "=" * 100)
print("【1】四状态基因集匹配率（每片一致）")
for s in STATES:
    vals = match_report[s]
    print(f"  {s}: " + ", ".join(f"{n}={k}/{tot}" for n, k, tot in vals[:3]) + " ...")

print("\n" + "=" * 100)
print("【2】各切片四状态占比（singscore + argmax）")
disp = res[["slice", "group", "n_cells"] + [f"w_{s}" for s in STATES]]
print(disp.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

print("\n" + "=" * 100)
print("【3】按处理组合并（切片等权）")
for s in STATES:
    g = res.groupby("group")[f"w_{s}"].agg(["mean", "min", "max", "count"])
    print(f"\n--- w_{s} ---")
    print(g.to_string(float_format=lambda x: f"{x:.4f}"))

print("\n" + "=" * 100)
print("【4】按细胞加权（合计）与切片等权的差异")
for s in STATES:
    w_cell = (res[f"n_{s}"].sum() / res["n_cells"].sum())
    w_slice = res[f"w_{s}"].mean()
    print(f"  {s}: 细胞加权={w_cell:.4f}  切片等权={w_slice:.4f}  差={w_cell - w_slice:+.4f}")

res.to_csv(os.path.join(OUTD, "tbl_J1_切片状态占比.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(score_rows).to_csv(os.path.join(OUTD, "tbl_J2_状态打分.csv"), index=False, encoding="utf-8-sig")
print("\n已保存 tbl_J1_切片状态占比.csv / tbl_J2_状态打分.csv", flush=True)
