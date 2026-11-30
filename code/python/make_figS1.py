# -*- coding: utf-8 -*-
"""补充图 S1：SCT variable-feature 覆盖度 vs 该状态占比偏移（描述性，n=6，不作推断）。"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ref = dict(AC=14.01, MES=74.02, NPC=7.16, OPC=4.81)
sct = dict(AC=11.80, MES=20.80, NPC=57.84, OPC=9.56)
cov = pd.read_csv("repro/tbl_Z22_sct_vf_hits_n3000.csv")
state_of = {"MES2": "MES", "MES1": "MES", "AC": "AC", "OPC": "OPC", "NPC1": "NPC", "NPC2": "NPC"}
rows = []
for _, r in cov.iterrows():
    st = state_of[r["signature"]]
    rows.append(dict(signature=r["signature"], state=st, vf_rate_pct=round(100 * r["vf_rate"], 2),
                     delta_pp=round(sct[st] - ref[st], 2), hit_vf=int(r["hit_vf"]), n_total=int(r["n_total"])))
d = pd.DataFrame(rows).sort_values("vf_rate_pct")
d.to_csv("repro/tbl_Z54_sct_coverage_vs_shift.csv", index=False, encoding="utf-8-sig")
print(d.to_string(index=False))

from scipy.stats import spearmanr
r6, _ = spearmanr(d["vf_rate_pct"], d["delta_pp"])
eff = d.groupby("state").agg(vf=("vf_rate_pct", "mean"), d=("delta_pp", "first")).reset_index()
r4, _ = spearmanr(eff["vf"], eff["d"])
print(f"\nSpearman n=6: rho={r6:.3f}   effective n=4: rho={r4:.3f}")

PT = 1 / 72
W = 90 / 25.4
plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans"})
fig = plt.figure(figsize=(W, 62 / 25.4))
ax = fig.add_axes([0.175, 0.20, 0.80, 0.74])
col = {"MES2": "#1f77b4", "MES1": "#7fb2d4", "AC": "#2ca02c", "OPC": "#9467bd",
       "NPC1": "#d62728", "NPC2": "#f08080"}
mk = {"MES": "o", "AC": "s", "OPC": "^", "NPC": "D"}
for _, r in d.iterrows():
    ax.scatter(r["vf_rate_pct"], r["delta_pp"], s=18, marker=mk[r["state"]],
               facecolor=col[r["signature"]], edgecolor="#222222", linewidth=0.35, zorder=3)
    dx = -5.0 if r["signature"] in ("NPC2", "MES2") else 1.6
    ax.annotate(r["signature"], (r["vf_rate_pct"], r["delta_pp"]), xytext=(dx, 0),
                textcoords="offset points", fontsize=6, va="center", ha="left" if dx > 0 else "right")
ax.axhline(0, color="#444444", lw=0.5, ls=":", zorder=1)
ax.set_xlabel("Signature genes retained in SCT variable features (%)", fontsize=6.5)
ax.set_ylabel("Δ composition vs LogNorm\n(SCT − reference, pp)", fontsize=6.5)
ax.set_xlim(50.5, 92); ax.set_ylim(-62, 62)
ax.tick_params(labelsize=6, length=2, width=0.5)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.text(0.30, 0.10, "descriptive only — 6 points from 4 states\n(effective n = 4; no hypothesis test)",
        transform=ax.transAxes, fontsize=5.8, va="bottom", color="#333333")
fig.savefig("figures_v2/figS1_sct_coverage_90mm.png", dpi=450)
fig.savefig("figures_v2/figS1_sct_coverage_90mm.eps", format="eps")
print("w_pt", W * 72)
