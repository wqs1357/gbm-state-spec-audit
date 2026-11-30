# -*- coding: utf-8 -*-
"""cc 回归的 argmax 转移矩阵（主口径：assign_* 的 our_state）。"""
import pandas as pd, numpy as np

ORD = ["AC", "MES", "NPC", "OPC"]
out = []
for coh in ("148842", "231489"):
    n = pd.read_csv(f"repro/assign_{coh}_global_all_none.csv")
    r = pd.read_csv(f"repro/assign_{coh}_global_all_regress.csv")
    assert (n["cell"].values == r["cell"].values).all()
    s_n, s_r = n["our_state"].values, r["our_state"].values
    print(f"\n=== {coh} n={len(s_n)} ===")
    for lab, s in (("none", s_n), ("regress", s_r)):
        vc = pd.Series(s).value_counts(normalize=True).reindex(ORD).fillna(0) * 100
        print(f"{lab:8s} " + "  ".join(f"{k} {v:6.2f}%" for k, v in vc.items()))
    flip = (s_n != s_r)
    print(f"flip rate {100*flip.mean():.2f}% (n={flip.sum()})")
    tab = pd.crosstab(pd.Series(s_n, name="none"), pd.Series(s_r, name="regress"))
    t = tab.reindex(index=ORD, columns=ORD, fill_value=0)
    print(t)
    net = (t.sum(axis=1) - t.sum(axis=0)) / len(s_n) * 100  # none − regress, pp
    print("net pp (none − regress): " + "  ".join(f"{k} {v:+.2f}" for k, v in net.items()))
    for k, v in net.items():
        out.append(dict(cohort=coh, state=k, net_pp=round(v, 3), flip_pct=round(100*flip.mean(), 2)))
pd.DataFrame(out).to_csv("repro/tbl_Z53_cc_transition.csv", index=False, encoding="utf-8-sig")
