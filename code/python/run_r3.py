# -*- coding: utf-8 -*-
"""R3 统计加固：BCa / percentile 对照、供体区组 bootstrap 的 ICC 敏感性、
GSE229779 pooled 区间形态解释、以及 GSE148842 每标本细胞数实测。
"""
import io, os, sys, json
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.mixed_linear_model import MixedLM

REP = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\r3_hardening"
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261130)
R = {}

SPECS = ['global_all_regress', 'global_all_none', 'global_detected_regress',
         'global_detected_none', 'sample_all_regress', 'sample_all_none',
         'sample_detected_regress', 'sample_detected_none']
AX = {'global': 0, 'sample': 1}
BG = {'all': 0, 'detected': 1}
CC = {'regress': 0, 'none': 1}

# ---------- 每标本 × 状态计数 ----------
counts = {}
sam_names = None
for s in SPECS:
    d = pd.read_csv(os.path.join(REP, f"assign_148842_{s}.csv"))
    t = pd.crosstab(d['sample'], d['our_state'])
    t = t.reindex(columns=['AC', 'MES', 'NPC', 'OPC'], fill_value=0)
    counts[s] = t
    if sam_names is None:
        sam_names = list(t.index)
print("标本数:", {k: v.shape for k, v in counts.items()})

sizes = counts[SPECS[0]].sum(1)
R['specimen_sizes'] = dict(n=int(len(sizes)), total=int(sizes.sum()), mean=float(sizes.mean()),
                           min=int(sizes.min()), max=int(sizes.max()),
                           equal=bool(sizes.nunique() == 1))
print("每标本细胞数: n=%d 总=%d 均值=%.1f 范围=%d–%d 等长=%s" %
      (len(sizes), sizes.sum(), sizes.mean(), sizes.min(), sizes.max(), sizes.nunique() == 1))

SAMP = list(counts[SPECS[0]].index)
DONOR = [x.split('-')[0] for x in SAMP]
donors = sorted(set(DONOR))
print("供体:", len(donors), donors)
R['donors'] = donors
R['donor_specimens'] = {d: int(sum(1 for x in DONOR if x == d)) for d in donors}

def tv_from_counts(cnt):
    """cnt: (n_spec, 4) 计数 -> 8 个 spec 的 TV (pp)"""
    p = cnt / cnt.sum(1, keepdims=True)
    ref = p[0]
    return 0.5 * np.abs(p - ref).sum(1) * 100

# 基准：全数据点估计
M = np.stack([counts[s].values for s in SPECS])   # 8 x 43 x 4
point = tv_from_counts(M.sum(1))
print("点估计 TV:", dict(zip(SPECS, np.round(point, 2))))
R['point'] = dict(zip(SPECS, point.tolist()))

# ---------- 配对自助：2000 次标本级 ----------
B = 2000
idx = rng.integers(0, len(SAMP), size=(B, len(SAMP)))
boot = np.empty((B, len(SPECS)))
for b in range(B):
    boot[b] = tv_from_counts(M[:, idx[b], :].sum(1))
sd = boot.std(0, ddof=1)
print("bootstrap SD:", dict(zip(SPECS, np.round(sd, 3))))

# 复现基本法区间（核对与稿件一致）
basic = np.column_stack([2 * point - np.percentile(boot, 97.5, axis=0),
                         2 * point - np.percentile(boot, 2.5, axis=0)])
perc = np.column_stack([np.percentile(boot, 2.5, axis=0), np.percentile(boot, 97.5, axis=0)])
print("basic 区间(核对):", {s: (round(basic[i, 0], 2), round(basic[i, 1], 2)) for i, s in enumerate(SPECS)})

# ---------- BCa（对 7 个非参照格）----------
def bca(x, theta, boot_col):
    n = len(x)
    jk = np.array([tv_from_counts(x[np.arange(n) != i].sum(0, keepdims=True))[0]
                   for i in range(n)])
    # 用与目标 spec 对应的 TV：jackknife 需按该 spec 与参照比，故重算
    return jk

# 逐 spec 做 jackknife（去掉一个标本后的 TV）
bca_rows = []
for j, s in enumerate(SPECS):
    jk = []
    for i in range(len(SAMP)):
        keep = np.setdiff1d(np.arange(len(SAMP)), [i])
        cnt = M[:, keep, :].sum(1)         # 8 x 4
        jk.append(tv_from_counts(cnt)[j])
    jk = np.array(jk)
    z0 = stats.norm.ppf((np.sum(boot[:, j] < point[j]) + 0.5) / (B + 1))
    num = np.sum((jk.mean() - jk) ** 3)
    den = 6 * (np.sum((jk.mean() - jk) ** 2) ** 1.5)
    a = num / den if den != 0 else 0.0
    zl, zu = stats.norm.ppf(0.025), stats.norm.ppf(0.975)
    al = stats.norm.cdf(z0 + (z0 + zl) / (1 - a * (z0 + zl)))
    au = stats.norm.cdf(z0 + (z0 + zu) / (1 - a * (z0 + zu)))
    lo, hi = np.percentile(boot[:, j], [100 * al, 100 * au])
    bca_rows.append(dict(spec=s, point=point[j], bca_lo=lo, bca_hi=hi,
                         basic_lo=basic[j, 0], basic_hi=basic[j, 1],
                         perc_lo=perc[j, 0], perc_hi=perc[j, 1],
                         z0=z0, accel=a, sd=sd[j]))
    print(f"  {s:24s} BCa [{lo:6.2f},{hi:6.2f}]  basic [{basic[j,0]:6.2f},{basic[j,1]:6.2f}]  "
          f"perc [{perc[j,0]:6.2f},{perc[j,1]:6.2f}]  z0={z0:+.3f} a={a:+.4f}")
R['bca'] = bca_rows

# ---------- 供体区组 bootstrap ----------
D = 400
donor_idx = {}
for d in donors:
    donor_idx[d] = np.array([k for k, x in enumerate(DONOR) if x == d])
boot_d = np.empty((D, len(SPECS)))
picked = []
for b in range(D):
    dd = rng.choice(donors, len(donors), replace=True)
    sel = np.concatenate([donor_idx[d] for d in dd])
    picked.append(len(sel))
    boot_d[b] = tv_from_counts(M[:, sel, :].sum(1))
print("供体区组重抽样：每次标本数 %.0f–%.0f" % (min(picked), max(picked)))
R['donor_block_specimens'] = dict(min=int(min(picked)), max=int(max(picked)))

def icc_of(mat):
    """TV ~ scale+bg+cc + (1|rep) 的 ICC（REML）"""
    rows = []
    for b in range(mat.shape[0]):
        for j, s in enumerate(SPECS):
            p = s.split('_')
            rows.append((mat[b, j], AX[p[0]], BG[p[1]], CC[p[2]], b))
    df = pd.DataFrame(rows, columns=['tv', 'scale', 'bg', 'cc', 'rep'])
    X = df[['scale', 'bg', 'cc']].astype(float)
    X.insert(0, 'const', 1.0)
    fit = MixedLM(df['tv'].values, X.values, groups=df['rep'].values).fit(reml=True)
    vc = float(np.asarray(fit.cov_re).ravel()[0])
    vres = float(fit.scale)
    return vc, vres, vc / (vc + vres), fit

# 用标本级矩阵（Z41 同构）做基准，核对 ICC≈0.105
vc1, vr1, icc1, _ = icc_of(boot[:D])
vc2, vr2, icc2, _ = icc_of(boot_d)
print(f"标本级重抽样 ICC={icc1:.4f} (σ²rep={vc1:.4f}, σ²resid={vr1:.4f})")
print(f"供体区组重抽样 ICC={icc2:.4f} (σ²rep={vc2:.4f}, σ²resid={vr2:.4f})")
R['icc_specimen'] = dict(sigma_rep=vc1, sigma_resid=vr1, icc=icc1)
R['icc_donor_block'] = dict(sigma_rep=vc2, sigma_resid=vr2, icc=icc2)

# 供体区组下各轴固定效应与 ΔR²（补充材料用）
for tag, mat in [('specimen', boot[:D]), ('donor_block', boot_d)]:
    _, _, _, fit = icc_of(mat)
    R[f'fixed_{tag}'] = dict(zip(['scale', 'bg', 'cc'], fit.fe_params[1:].round(4).tolist()))
    print(f"  {tag} 固定效应:", R[f'fixed_{tag}'])

# ---------- GSE229779 pooled 区间形态 ----------
g = pd.read_csv(os.path.join(REP, "assign_GSE229779_global.csv"))
s2 = pd.read_csv(os.path.join(REP, "assign_GSE229779_group.csv"))
kcol = 'patientID' if 'patientID' in g.columns else [c for c in g.columns if 'pat' in c.lower()][0]
t1 = pd.crosstab(g[kcol], g['our_state']).reindex(columns=['AC', 'MES', 'NPC', 'OPC'], fill_value=0)
t2 = pd.crosstab(s2[kcol], s2['our_state']).reindex(columns=['AC', 'MES', 'NPC', 'OPC'], fill_value=0)
pat = list(t1.index)
P = np.stack([t1.values, t2.values])   # 2 x 6 x 4
ptv = tv_from_counts(P.sum(1))
print("229779 点估计 pooled TV:", np.round(ptv, 2))

Bb = 5000
bi = rng.integers(0, len(pat), size=(Bb, len(pat)))
bt = np.array([tv_from_counts(P[:, bi[b], :].sum(1))[1] for b in range(Bb)])
R['pooled229779'] = dict(point=float(ptv[1]),
                         basic=(float(2 * ptv[1] - np.percentile(bt, 97.5)),
                                float(2 * ptv[1] - np.percentile(bt, 2.5))),
                         percent=(float(np.percentile(bt, 2.5)), float(np.percentile(bt, 97.5))),
                         median=float(np.median(bt)), p_gt_point=float((bt > ptv[1]).mean()))
print("pooled: basic", R['pooled229779']['basic'], "percentile", R['pooled229779']['percent'])
print("  自举中位 %.2f，点估计 %.2f，P(>点估计)=%.3f" %
      (R['pooled229779']['median'], ptv[1], R['pooled229779']['p_gt_point']))

with io.open(os.path.join(OUT, 'r3_stats.json'), 'w', encoding='utf-8') as f:
    json.dump(R, f, ensure_ascii=False, indent=1, default=float)
print("saved")
