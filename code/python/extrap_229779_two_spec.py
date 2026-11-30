# -*- coding: utf-8 -*-
"""
GSE229779 two-specification extrapolation (scale axis only).

Spec A = global  : library-wide scaling, background held at the reference recipe
Spec B = group   : per-patient scaling (same bg / cc), i.e. the `scale` axis flipped

Outputs
  repro/tbl_Z47_229779_two_spec.csv        composition / agreement / per-state deltas
  repro/tbl_Z48_229779_patient_tv.csv      per-patient TV + patient-cluster bootstrap
  repro/tbl_Z49_229779_signature_rank.csv  six-signature rank stability between specs

Caveat encoded in the output, not in the numbers: 21.76% of cells in this atlas are
non-tumour, so the composition denominators are not comparable to an in-vitro line.
Only the direction and the relative size of the offset are interpretable.
"""
import os
import numpy as np
import pandas as pd
from sklearn.metrics import cohen_kappa_score, f1_score
from scipy.stats import spearmanr

D = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
STATES = ["AC", "MES", "NPC", "OPC"]
SIG6 = ["AC", "MES1", "MES2", "NPC1", "NPC2", "OPC"]
RNG = np.random.default_rng(20261128)
B = 2000

ga = pd.read_csv(os.path.join(D, "assign_GSE229779_global.csv"))
gb = pd.read_csv(os.path.join(D, "assign_GSE229779_group.csv"))
gb = gb.set_index("cell").loc[ga["cell"]].reset_index()
assert (gb["cell"].values == ga["cell"].values).all()

n = len(ga)
pa = ga["our_state"].value_counts(normalize=True).reindex(STATES).fillna(0.0) * 100
pb = gb["our_state"].value_counts(normalize=True).reindex(STATES).fillna(0.0) * 100
tv = 0.5 * np.abs(pa - pb).sum()
kap = cohen_kappa_score(ga["our_state"], gb["our_state"])
acc = float((ga["our_state"] == gb["our_state"]).mean())
f1m = f1_score(ga["our_state"], gb["our_state"], average="macro")

# six-signature level (sub-state resolution)
s6a = ga["our_state6"].value_counts(normalize=True).reindex(SIG6).fillna(0.0) * 100
s6b = gb["our_state6"].value_counts(normalize=True).reindex(SIG6).fillna(0.0) * 100
tv6 = 0.5 * np.abs(s6a - s6b).sum()
kap6 = cohen_kappa_score(ga["our_state6"], gb["our_state6"])

rows = []
for st in STATES:
    rows.append(dict(resolution="four-state", unit=st, spec_global_pp=pa[st],
                     spec_group_pp=pb[st], delta_pp=pb[st] - pa[st]))
for st in SIG6:
    rows.append(dict(resolution="six-signature", unit=st, spec_global_pp=s6a[st],
                     spec_group_pp=s6b[st], delta_pp=s6b[st] - s6a[st]))
rows.append(dict(resolution="four-state", unit="TV(pp)", spec_global_pp=np.nan,
                 spec_group_pp=np.nan, delta_pp=tv))
rows.append(dict(resolution="six-signature", unit="TV(pp)", spec_global_pp=np.nan,
                 spec_group_pp=np.nan, delta_pp=tv6))
t47 = pd.DataFrame(rows)
t47.to_csv(os.path.join(D, "tbl_Z47_229779_two_spec.csv"), index=False,
           encoding="utf-8-sig")

# ---- per-patient TV + patient-cluster bootstrap (paired weights across specs)
pat = ga["patient"].values
pts = sorted(set(pat))
per = []
for p in pts:
    m = pat == p
    qa = ga.loc[m, "our_state"].value_counts(normalize=True).reindex(STATES).fillna(0.0) * 100
    qb = gb.loc[m, "our_state"].value_counts(normalize=True).reindex(STATES).fillna(0.0) * 100
    per.append(dict(patient=p, n_cells=int(m.sum()), tv_pp=0.5 * np.abs(qa - qb).sum(),
                    kappa=cohen_kappa_score(ga.loc[m, "our_state"], gb.loc[m, "our_state"]),
                    delta_MES_pp=qb["MES"] - qa["MES"], delta_NPC_pp=qb["NPC"] - qa["NPC"]))
t48 = pd.DataFrame(per)

# bootstrap over patients
cells = np.arange(n)
by_pat = {p: cells[pat == p] for p in pts}
boot = []
for _ in range(B):
    pick = RNG.choice(pts, size=len(pts), replace=True)
    idx = np.concatenate([by_pat[p] for p in pick])
    qa = ga["our_state"].values[idx]
    qb = gb["our_state"].values[idx]
    a = pd.Series(qa).value_counts(normalize=True).reindex(STATES).fillna(0.0) * 100
    b = pd.Series(qb).value_counts(normalize=True).reindex(STATES).fillna(0.0) * 100
    boot.append(0.5 * np.abs(a - b).sum())
boot = np.array(boot)
lo = 2 * tv - np.quantile(boot, 0.975)     # basic inversion
hi = 2 * tv - np.quantile(boot, 0.025)
t48.loc[len(t48)] = dict(patient="ALL (patient-cluster bootstrap)", n_cells=n, tv_pp=tv,
                         kappa=kap, delta_MES_pp=pb["MES"] - pa["MES"],
                         delta_NPC_pp=pb["NPC"] - pa["NPC"])
t48.loc[len(t48) - 1, "tv_lo_pp"] = lo
t48.loc[len(t48) - 1, "tv_hi_pp"] = hi
t48.loc[len(t48) - 1, "tv_sd_pp"] = float(boot.std(ddof=1))
t48.to_csv(os.path.join(D, "tbl_Z48_229779_patient_tv.csv"), index=False,
           encoding="utf-8-sig")

# ---- six-signature rank stability (scores, cell level)
sa = pd.read_csv(os.path.join(D, "repro_like_GSE229779_global.csv")).set_index("cell")
sb = pd.read_csv(os.path.join(D, "repro_like_GSE229779_group.csv")).set_index("cell")
sb = sb.loc[sa.index]
t49 = pd.DataFrame([dict(signature=c, spearman=spearmanr(sa[c], sb[c]).statistic,
                         pearson=np.corrcoef(sa[c], sb[c])[0, 1],
                         mean_shift=np.mean(sb[c] - sa[c])) for c in sa.columns])
t49.to_csv(os.path.join(D, "tbl_Z49_229779_signature_rank.csv"), index=False,
           encoding="utf-8-sig")

print(f"cells={n}  patients={len(pts)}")
print(f"four-state TV = {tv:.2f} pp   (patient bootstrap 95% CI {lo:.2f}-{hi:.2f}, SD {boot.std(ddof=1):.2f})")
print(f"six-signature TV = {tv6:.2f} pp")
print(f"kappa(four) = {kap:.4f}  acc = {acc:.4f}  macroF1 = {f1m:.4f}   kappa(six) = {kap6:.4f}")
print("\ncomposition (global -> per-patient):")
for st in STATES:
    print(f"  {st:4s} {pa[st]:6.2f} -> {pb[st]:6.2f}   ({pb[st]-pa[st]:+6.2f} pp)")
print("\nper-patient TV:")
print(t48[["patient", "n_cells", "tv_pp", "kappa"]].round(3).to_string(index=False))
print("\nsignature rank (Spearman, cell level):")
print(t49.round(3).to_string(index=False))
