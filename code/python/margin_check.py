# -*- coding: utf-8 -*-
"""R3 机制检验：argmax 交界带宽度是否决定状态翻转率"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPRO = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
SIX = ["MES2", "MES1", "AC", "OPC", "NPC1", "NPC2"]
FOURMAP = {"MES1": "MES", "MES2": "MES", "NPC1": "NPC", "NPC2": "NPC", "AC": "AC", "OPC": "OPC"}


def load(fn, sfx=""):
    df = pd.read_csv(os.path.join(REPRO, fn))
    cell = df["cell"].astype(str).values
    v = {}
    for s in SIX:
        k = next((c for c in (s + sfx, s) if c in df.columns), None)
        if k is None:
            raise KeyError(f"{fn}: {s}")
        v[s] = df[k].values
    return pd.DataFrame(v, index=cell)


def lab(d):
    am = np.array(SIX)[np.argmax(d[SIX].values, axis=1)]
    return pd.Series(am).map(FOURMAP).values


def margins(d):
    s = d[SIX].values
    srt = np.sort(s, axis=1)
    return srt[:, -1] - srt[:, -2]


base = load("repro_like_148842_global_all_regress.csv", ".like")
gsva = load("repro_gsva_148842_global.csv")
auc = load("repro_aucell_148842_global.csv")
ssg = load("repro_ssgsea_148842_global.csv")
common = base.index
for d in (gsva, auc, ssg):
    common = common.intersection(d.index)
print("common cells:", len(common))

lb = lab(base.loc[common])
mb = margins(base.loc[common])


def report(name, d, q=10):
    ld = lab(d.loc[common])
    flip = (lb != ld).astype(int)
    m = mb  # 用参照方法的 margin 定义交界带
    df = pd.DataFrame({"margin": m, "flip": flip})
    df["bin"] = pd.qcut(df["margin"], q, labels=False, duplicates="drop")
    g = df.groupby("bin").agg(margin_lo=("margin", "min"), margin_hi=("margin", "max"),
                              n=("flip", "size"), flip_rate=("flip", "mean"))
    print(f"\n=== {name} vs singscore: 用 singscore 的 margin 分层 ===")
    print(g.round(4).to_string())
    r = spearmanr(m, flip).statistic
    print(f"Spearman(margin, flip) = {r:.4f}   overall flip rate = {flip.mean():.4f}")
    # 落盘
    g.assign(method=name, spearman_margin_flip=round(float(r), 4)).to_csv(
        os.path.join(REPRO, f"tbl_Z16_margin_{name}.csv"), encoding="utf-8-sig")
    # margin 分位数
    print("singscore margin quantiles:", np.round(np.quantile(m, [0.1, 0.25, 0.5, 0.75, 0.9]), 3))
    return dict(method=name, flip_rate=round(float(flip.mean()), 4),
                spearman=round(float(r), 4),
                flip_at_low_margin=round(float(g["flip_rate"].iloc[0]), 4),
                flip_at_high_margin=round(float(g["flip_rate"].iloc[-1]), 4))


rows = [report("AUCell", auc), report("ssGSEA", ssg), report("GSVA", gsva)]
out = pd.DataFrame(rows)
print("\n=== 汇总：低 margin 十分位 vs 高 margin 十分位的翻转率 ===")
print(out.to_string(index=False))
out.to_csv(os.path.join(REPRO, "tbl_Z17_margin_summary.csv"), index=False, encoding="utf-8-sig")

# 判别带宽的跨方法对比：各方法自身 margin 的分布宽度
print("\n=== 各方法自身 margin 分布（标准化：除以 top1-最低分）===")
for name, d in [("singscore", base), ("AUCell", auc), ("ssGSEA", ssg), ("GSVA", gsva)]:
    s = d.loc[common, SIX].values
    srt = np.sort(s, axis=1)
    m2 = srt[:, -1] - srt[:, -2]
    rng = srt[:, -1] - srt[:, 0]
    rel = m2 / np.where(rng == 0, np.nan, rng)
    print(f"{name:10s} margin_med={np.nanmedian(m2):.4f}  rel_margin_med={np.nanmedian(rel):.4f}  "
          f"rel<0.1 share={np.nanmean(rel < 0.1):.3f}")
