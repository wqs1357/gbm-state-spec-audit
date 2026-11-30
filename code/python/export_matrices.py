# -*- coding: utf-8 -*-
"""导出 bootstrap TV 矩阵（标本级 3 次、供体区组 1 次）供 R/lme4 拟合 ICC。"""
import io, os, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np, pandas as pd

REP = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\r3_hardening"
SPECS = ['global_all_regress', 'global_all_none', 'global_detected_regress', 'global_detected_none',
         'sample_all_regress', 'sample_all_none', 'sample_detected_regress', 'sample_detected_none']

M, SAMP = [], None
for s in SPECS:
    d = pd.read_csv(os.path.join(REP, f"assign_148842_{s}.csv"))
    t = pd.crosstab(d['sample'], d['our_state']).reindex(columns=['AC', 'MES', 'NPC', 'OPC'], fill_value=0)
    if SAMP is None:
        SAMP = list(t.index); DONOR = [x.split('-')[0] for x in SAMP]
    M.append(t.values)
M = np.stack(M)
donors = sorted(set(DONOR))
di = {d: np.array([k for k, x in enumerate(DONOR) if x == d]) for d in donors}

def tv(cnt):
    p = cnt / cnt.sum(1, keepdims=True)
    return 0.5 * np.abs(p - p[0]).sum(1) * 100

def dump(mat, name):
    df = pd.DataFrame(mat, columns=SPECS); df.insert(0, 'rep_id', np.arange(len(df)))
    df.to_csv(os.path.join(OUT, name), index=False)
    print(name, mat.shape, "均值", np.round(mat.mean(0), 2))

for seed in range(3):
    rng = np.random.default_rng(1000 + seed)
    ii = rng.integers(0, len(SAMP), size=(400, len(SAMP)))
    dump(np.array([tv(M[:, ii[b], :].sum(1)) for b in range(400)]), f"tv_spec_seed{seed}.csv")

rng = np.random.default_rng(777)
rows = []
for b in range(400):
    dd = rng.choice(donors, len(donors), replace=True)
    sel = np.concatenate([di[d] for d in dd])
    rows.append(tv(M[:, sel, :].sum(1)))
dump(np.array(rows), "tv_donor_block.csv")

rng = np.random.default_rng(2026)
rows = []
for b in range(400):
    dd = rng.choice(donors, len(donors), replace=True)
    sel = np.concatenate([di[d] for d in dd])
    rows.append(tv(M[:, sel, :].sum(1)))
dump(np.array(rows), "tv_donor_block2.csv")
print("done")
