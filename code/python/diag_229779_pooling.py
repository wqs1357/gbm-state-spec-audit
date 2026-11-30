# -*- coding: utf-8 -*-
"""Diagnostics for the GSE229779 two-specification extrapolation:
(a) pooled vs per-patient offset (composition aggregation cancels patient-specific moves);
(b) six-signature composition table, to explain why six-state TV equals four-state TV;
(c) direction agreement across patients, per state.
"""
import os
import numpy as np
import pandas as pd

D = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
STATES = ["AC", "MES", "NPC", "OPC"]
SIG6 = ["AC", "MES1", "MES2", "NPC1", "NPC2", "OPC"]

ga = pd.read_csv(os.path.join(D, "assign_GSE229779_global.csv"))
gb = pd.read_csv(os.path.join(D, "assign_GSE229779_group.csv"))
gb = gb.set_index("cell").loc[ga["cell"]].reset_index()

print("six-signature composition (global -> per-patient), %")
for c in SIG6:
    a = (ga["our_state6"] == c).mean() * 100
    b = (gb["our_state6"] == c).mean() * 100
    print(f"  {c:6s} {a:6.2f} -> {b:6.2f}   ({b-a:+6.2f})")
tv6 = 0.5 * np.abs(
    pd.Series(ga["our_state6"]).value_counts(normalize=True).reindex(SIG6).fillna(0) * 100
    - pd.Series(gb["our_state6"]).value_counts(normalize=True).reindex(SIG6).fillna(0) * 100
).sum()
print(f"  TV(six) = {tv6:.3f} pp")

print("\nper-patient offsets and direction, per state (pp):")
per = []
for p in sorted(ga["patient"].unique()):
    m = (ga["patient"] == p).values
    a = pd.Series(ga.loc[m, "our_state"]).value_counts(normalize=True).reindex(STATES).fillna(0) * 100
    b = pd.Series(gb.loc[m, "our_state"]).value_counts(normalize=True).reindex(STATES).fillna(0) * 100
    row = dict(patient=p, n=int(m.sum()), tv=0.5 * np.abs(a - b).sum())
    for st in STATES:
        row[f"d{st}"] = b[st] - a[st]
    per.append(row)
t = pd.DataFrame(per)
print(t.round(2).to_string(index=False))

print("\npooled TV = %.3f pp;  mean per-patient TV = %.3f pp;  median = %.3f pp"
      % (0.5 * np.abs(
          pd.Series(ga["our_state"]).value_counts(normalize=True).reindex(STATES).fillna(0) * 100
          - pd.Series(gb["our_state"]).value_counts(normalize=True).reindex(STATES).fillna(0) * 100
      ).sum(), t["tv"].mean(), t["tv"].median()))

print("\nsign agreement across the six patients (does every patient move the same way?):")
for st in STATES:
    pos = int((t[f"d{st}"] > 0).sum())
    print(f"  {st:4s} positive in {pos}/6 patients;  range {t[f'd{st}'].min():+.2f} to {t[f'd{st}'].max():+.2f} pp")

print("\nfour-state ordering under each specification:")
for nm, k in [("global", 0), ("per-patient", 1)]:
    df = ga if k == 0 else gb
    v = pd.Series(df["our_state"]).value_counts(normalize=True).reindex(STATES) * 100
    print(f"  {nm:11s}: " + " > ".join(f"{s}({v[s]:.1f})" for s in v.sort_values(ascending=False).index))
