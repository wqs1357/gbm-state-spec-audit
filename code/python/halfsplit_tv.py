# -*- coding: utf-8 -*-
"""8 格 LogNorm 规格：全量占比、TV 距离、half-split 复本（供给交互项误差）"""
import os
import numpy as np
import pandas as pd
from sklearn.metrics import cohen_kappa_score, f1_score

REPRO = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
SIX = ["MES2", "MES1", "AC", "OPC", "NPC1", "NPC2"]
FOUR = ["AC", "MES", "NPC", "OPC"]
MAP = {"MES1": "MES", "MES2": "MES", "NPC1": "NPC", "NPC2": "NPC", "AC": "AC", "OPC": "OPC"}
TAGS = [("global", "all", "regress"), ("global", "all", "none"),
        ("global", "detected", "regress"), ("global", "detected", "none"),
        ("sample", "all", "regress"), ("sample", "all", "none"),
        ("sample", "detected", "regress"), ("sample", "detected", "none")]
REF_TAG = ("global", "all", "regress")


def tagstr(t):
    return "_".join(t)


def load(t):
    p = os.path.join(REPRO, f"repro_like_148842_{tagstr(t)}.csv")
    if not os.path.exists(p):
        return None
    df = pd.read_csv(p).set_index("cell")
    return df[[s + ".like" for s in SIX]].rename(columns=lambda c: c.replace(".like", ""))


def label(d):
    return pd.Series(np.array(SIX)[np.argmax(d[SIX].values, axis=1)]).map(MAP).values


def shares(lab):
    return pd.Series(lab).value_counts(normalize=True).reindex(FOUR).fillna(0).values


def tv(p, q):
    return 0.5 * np.abs(p - q).sum()


dt = {t: load(t) for t in TAGS}
ref = dt[REF_TAG]
cells = ref.index
p_ref = shares(label(ref))
print("ref shares:", dict(zip(FOUR, np.round(p_ref * 100, 2)),), "n =", len(cells))

rng = np.random.default_rng(20261128)
samp = pd.Series(cells).str.replace(r"_.*$", "", regex=True).values
half = np.zeros(len(cells), dtype=int)
for s in np.unique(samp):
    idx = np.where(samp == s)[0]
    perm = rng.permutation(len(idx))
    half[idx[perm[: len(idx) // 2]]] = 1
    half[idx[perm[len(idx) // 2:]]] = 2
print("half sizes:", np.bincount(half)[1:], "sample coverage per half:",
      len(np.unique(samp[half == 1])), len(np.unique(samp[half == 2])))

rows, rep_rows = [], []
for t in TAGS:
    d = dt[t]
    if d is None:
        print(f"  skip {tagstr(t)} (missing)")
        continue
    d = d.loc[cells]
    lab = label(d)
    p = shares(lab)
    f1 = f1_score(label(ref), lab, labels=FOUR, average="macro")
    kp = cohen_kappa_score(label(ref), lab)
    tv_full = tv(p, p_ref)
    rows.append(dict(tag=tagstr(t), scale_bg=t[0], bg=t[1], cc=t[2],
                     AC=round(p[0] * 100, 2), MES=round(p[1] * 100, 2),
                     NPC=round(p[2] * 100, 2), OPC=round(p[3] * 100, 2),
                     TV=round(tv_full, 4), TV_pp=round(tv_full * 100, 2),
                     macroF1=round(f1, 4), kappa=round(kp, 4),
                     max_shift_pp=round(float(np.abs(p - p_ref).max() * 100), 2)))
    for h in (1, 2):
        sub = d[half == h]
        ph = shares(label(sub))
        rep_rows.append(dict(tag=tagstr(t), rep=h, n=len(sub),
                             AC=round(ph[0] * 100, 2), MES=round(ph[1] * 100, 2),
                             NPC=round(ph[2] * 100, 2), OPC=round(ph[3] * 100, 2),
                             TV=round(tv(ph, p_ref), 4), TV_pp=round(tv(ph, p_ref) * 100, 2)))

full = pd.DataFrame(rows)
rep = pd.DataFrame(rep_rows)
print("\n=== 8 格全量 ===")
print(full.to_string(index=False))
print("\n=== half-split 复本 ===")
print(rep.groupby("tag")[["TV_pp", "MES", "NPC"]].agg(["mean", "std"]).round(3).to_string())
# 复本内差（纯误差估计）
within = rep.groupby("tag").apply(lambda g: abs(g["TV_pp"].iloc[0] - g["TV_pp"].iloc[1]), include_groups=False)
print("\n每格两半 TV 绝对差 (pp):")
print(within.round(3).to_string())
print(f"\n纯误差 SD 估计 = {within.values.std(ddof=1)/np.sqrt(2):.4f} pp")

full.to_csv(os.path.join(REPRO, "tbl_Z23_spec8_full.csv"), index=False, encoding="utf-8-sig")
rep.to_csv(os.path.join(REPRO, "tbl_Z24_spec8_halfsplit.csv"), index=False, encoding="utf-8-sig")
print("\nsaved tbl_Z23 / tbl_Z24")
