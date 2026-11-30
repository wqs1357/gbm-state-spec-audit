# -*- coding: utf-8 -*-
"""cc 反号机制：两队列 MES.like 与细胞周期强度相关；以及 regress−none 的分数位移方向。"""
import pandas as pd, numpy as np
from scipy.stats import spearmanr

def load(prefix, cohort):
    li = lambda s: pd.read_csv(f"repro/repro_like_{cohort}_global_all_{s}.csv")
    none, reg = li("none"), li("regress")
    cc = pd.read_csv(f"repro/tbl_Z5{0 if cohort=='148842' else 1}_{cohort}_ccscore.csv")
    assert len(none) == len(reg) == len(cc)
    assert (none["cell"].values == reg["cell"].values).all()
    assert (none["cell"].values == cc["cell"].values).all()
    mes_n = (none["MES1.like"] + none["MES2.like"]) / 2
    mes_r = (reg["MES1.like"] + reg["MES2.like"]) / 2
    ccS = cc["S"].values + cc["G2M"].values
    return dict(cohort=cohort, n=len(cc), mes_n=mes_n.values, mes_r=mes_r.values,
                S=cc["S"].values, G2M=cc["G2M"].values, CC=ccS,
                npc_n=((none["NPC1.like"]+none["NPC2.like"])/2).values,
                npc_r=((reg["NPC1.like"]+reg["NPC2.like"])/2).values)

rows = []
for coh, p in (("148842", "148842"), ("231489", "231489")):
    d = load(p, coh)
    for lab, x in (("S", d["S"]), ("G2M", d["G2M"]), ("S+G2M", d["CC"])):
        r_mes, _ = spearmanr(d["mes_n"], x)
        r_npc, _ = spearmanr(d["npc_n"], x)
        rows.append(dict(cohort=coh, n=d["n"], cc_axis=lab,
                         rho_MESlike=round(r_mes, 4), rho_NPClike=round(r_npc, 4)))
    # regress − none 的分数位移
    d_mes = d["mes_r"] - d["mes_n"]
    d_npc = d["npc_r"] - d["npc_n"]
    r1, _ = spearmanr(d_mes, d["CC"])
    r2, _ = spearmanr(d_npc, d["CC"])
    rows.append(dict(cohort=coh, n=d["n"], cc_axis="dMES(regress-none) vs CC",
                     rho_MESlike=round(r1, 4), rho_NPClike=round(r2, 4)))
    print(f"{coh}: mean dMES {d_mes.mean():.5f} (median {np.median(d_mes):.5f}); "
          f"mean dNPC {d_npc.mean():.5f}; rho(dMES,CC) {r1:.4f}")

res = pd.DataFrame(rows)
res.to_csv("repro/tbl_Z52_cc_mechanism.csv", index=False, encoding="utf-8-sig")
print(res.to_string(index=False))
