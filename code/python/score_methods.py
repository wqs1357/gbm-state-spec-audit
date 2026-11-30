import sys, io, os
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
D = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\gse148842_10"
OUTD = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis"
XL = os.path.join(OUTD, "NIHMS1532254-supplement-9.xlsx")
FILES = ["PW051702_vehicle", "PW051704_panobinostat", "PW051708_vehicle",
         "PW052703_etoposide", "PW052705_vehicle", "PW052706_etoposide",
         "PW052709_etoposide", "PW053707_panobinostat", "PW053710_panobinostat",
         "PW053711_vehicle"]
STATES = ["AC", "MES", "NPC", "OPC"]

raw = pd.read_excel(XL, sheet_name="Table S2", header=None)
COL = ["MES2", "MES1", "AC", "OPC", "NPC1", "NPC2", "G1/S", "G2/M"]
mods = {}
for k, nm in enumerate(COL):
    v = raw.iloc[5:, k].dropna().astype(str).str.strip()
    mods[nm] = list(dict.fromkeys([x for x in v if x and x.lower() != "nan"]))
state_sets = {"AC": mods["AC"],
              "MES": list(dict.fromkeys(mods["MES1"] + mods["MES2"])),
              "NPC": list(dict.fromkeys(mods["NPC1"] + mods["NPC2"])),
              "OPC": mods["OPC"]}

rows = []
pbrows = []
for name in FILES:
    p = os.path.join(D, name + ".cts.txt.gz")
    df = pd.read_csv(p, sep="\t", compression="gzip")
    gc = [c for c in df.columns if str(c).strip().lower() == "gene"][0]
    df = df.drop(columns=[c for c in df.columns if str(c).strip().lower() == "gid"]).set_index(gc)
    mat = df.groupby(level=0).sum()
    genes = list(mat.index)
    n_gene = len(genes)
    gsets = {s: np.array([i for i, g in enumerate(genes) if g in set(state_sets[s])], dtype=int)
             for s in STATES}

    X = mat.to_numpy(dtype=np.float32)          # genes x cells
    lib = X.sum(axis=0)
    Xn = X / np.maximum(lib, 1) * 1e4           # CP10K
    logn = np.log1p(Xn)
    del X, Xn

    n = logn.shape[1]
    sc_full = {s: np.zeros(n) for s in STATES}   # A: 全集合 rank
    sc_det = {s: np.full(n, np.nan) for s in STATES}  # B: 仅检出基因
    sc_log = {s: np.zeros(n) for s in STATES}    # C: log 归一化模块均值
    BATCH = 300
    for i0 in range(0, n, BATCH):
        Lb = logn[:, i0:i0 + BATCH].astype(np.float64)   # genes x batch
        rk = rankdata(Lb, axis=0, method="average")
        pct = (rk - 1) / (n_gene - 1)
        for s in STATES:
            gi = gsets[s]
            sc_full[s][i0:i0 + BATCH] = pct[gi, :].mean(axis=0)
            sc_log[s][i0:i0 + BATCH] = Lb[gi, :].mean(axis=0)
            d = Lb[gi, :] > 0
            for j in range(d.shape[1]):
                sel = d[:, j]
                if sel.any():
                    sc_det[s][i0 + j] = pct[gi, :][sel, j].mean()
        del Lb, rk, pct

    for tag, sc in (("A_full", sc_full), ("B_det", sc_det), ("C_log", sc_log)):
        M = np.column_stack([sc[s] for s in STATES])
        M = np.nan_to_num(M, nan=-1e9)
        lab = np.array(STATES)[M.argmax(axis=1)]
        r = {"slice": name, "group": name.split("_")[1], "method": tag}
        for s in STATES:
            r[f"w_{s}"] = float((lab == s).mean())
        rows.append(r)

    tot = mat.sum(axis=1).to_numpy(dtype=np.float64)
    cpm = np.log1p(tot / tot.sum() * 1e4)
    pr = {"slice": name, "group": name.split("_")[1]}
    for s in STATES:
        pr[f"D_pb_{s}"] = float(cpm[gsets[s]].mean())
        pr[f"A_pb_{s}"] = float(((rankdata(cpm, method="average") - 1) / (n_gene - 1))[gsets[s]].mean())
    pbrows.append(pr)
    del df, mat, logn
    print("done:", name, flush=True)

res = pd.DataFrame(rows)
pbd = pd.DataFrame(pbrows)

print("\n" + "=" * 106)
print("【1】三种细胞级算法的四状态占比")
for tag in ("A_full", "B_det", "C_log"):
    sub = res[res.method == tag]
    print(f"\n--- 方法 {tag} ---")
    print(sub[["slice", "group"] + [f"w_{s}" for s in STATES]].to_string(index=False,
          float_format=lambda x: f"{x:.4f}"))
    print("  组均值：")
    for s in STATES:
        g = sub.groupby("group")[f"w_{s}"].mean()
        print(f"    {s:<4} " + "  ".join(f"{k}={v:.4f}" for k, v in g.items()))

print("\n" + "=" * 106)
print("【2】pseudo-bulk：rank 法 vs logCPM 法（模块均值）")
print(pbd[["slice", "group"] + [f"A_pb_{s}" for s in STATES] + [f"D_pb_{s}" for s in STATES]]
      .to_string(index=False, float_format=lambda x: f"{x:.4f}"))
print("\n组均值 logCPM 版：")
for s in STATES:
    g = pbd.groupby("group")[f"D_pb_{s}"].mean()
    print(f"  {s:<4} " + "  ".join(f"{k}={v:.4f}" for k, v in g.items()))

print("\n" + "=" * 106)
print("【3】方法间一致性（同一切片 MES 占比的交叉比较）")
w = res.pivot_table(index="slice", columns="method", values="w_MES")
print(w.to_string(float_format=lambda x: f"{x:.4f}"))
print("\nSpearman 相关：")
print(w.corr(method="spearman").to_string(float_format=lambda x: f"{x:.3f})".rjust(6)))

print("\n" + "=" * 106)
print("【4】处理效应（logCPM 版，这是最可解释的量）")
print(f"{'state':<6}{'vehicle':>10}{'etoposide':>12}{'diff_eto':>12}{'panobinostat':>14}{'diff_pano':>12}")
veh = pbd[pbd.group == "vehicle"]
for s in STATES:
    mv = veh[f"D_pb_{s}"].mean()
    me = pbd[pbd.group == "etoposide"][f"D_pb_{s}"].mean()
    mp = pbd[pbd.group == "panobinostat"][f"D_pb_{s}"].mean()
    print(f"{s:<6}{mv:>10.4f}{me:>12.4f}{me-mv:>+12.4f}{mp:>14.4f}{mp-mv:>+12.4f}")

res.to_csv(os.path.join(OUTD, "tbl_M1_三种算法占比.csv"), index=False, encoding="utf-8-sig")
pbd.to_csv(os.path.join(OUTD, "tbl_M2_pseudobulk两法.csv"), index=False, encoding="utf-8-sig")
print("\n已保存 tbl_M1_三种算法占比.csv / tbl_M2_pseudobulk两法.csv")
