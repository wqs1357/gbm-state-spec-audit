# -*- coding: utf-8 -*-
"""
Fig 5（合并版，180 mm 原生）：抽样不确定度 + 阈值分层，合成一张。
原 Fig 5（a 点估计+CI、b SD vs noise）与 Fig 6（a 十项森林、b S 层三柱）合并为四 panel，
主图由 7 张降为 6 张。字号 6.0–8.8 pt，输出即物理尺寸，无缩放。
"""
import os
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

R = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\figures_v2"
W_IN = 180.0 / 25.4
H_IN = 6.75

z34 = pd.read_csv(os.path.join(R, "tbl_Z34_boot_tv_specimen.csv"))
z34 = z34[z34["spec"] != "global_all_regress"].reset_index(drop=True)
z43 = pd.read_csv(os.path.join(R, "tbl_Z43_variance_components.csv")).iloc[0]
z23 = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv")).set_index("tag")
z30 = pd.read_csv(os.path.join(R, "tbl_Z30_sct_metrics.csv")).set_index("spec")
z36 = pd.read_csv(os.path.join(R, "tbl_Z36_2cubed_effects_ci.csv"))
z40 = pd.read_csv(os.path.join(R, "tbl_Z40_transfer_sct.csv"))

REP = 0.046
GRID_MAX = float(z23["TV_pp"].max())
SCT148 = float(z30.iloc[0]["TV_pp"])
SCT231 = float(z40.loc[z40["spec"].str.contains("vf=3000"), "TV_pp"].iloc[0])


def fmt(v):
    return "0.00" if abs(v) < 0.005 else f"{v:.2f}"


fig = plt.figure(figsize=(W_IN, H_IN))

# ---------------- (a) 点估计 + basic CI --------------------------------
ax = fig.add_axes([0.245, 0.632, 0.740, 0.242])
y = np.arange(len(z34))[::-1]
ax.axvline(2, ls="--", c="#B22222", lw=1.0, zorder=1)
ax.hlines(y, z34["lo"], z34["hi"], color="#7F7F7F", lw=1.5, zorder=2)
ax.scatter(z34["point"], y, s=32, c="#4C78A8", edgecolor="k", lw=0.4, zorder=4)
for i in range(len(z34)):
    xt = max(z34["hi"].iloc[i] + 0.35, 2.35)
    ax.text(xt, y[i], "%s [%s, %s]" % (fmt(z34["point"].iloc[i]), fmt(z34["lo"].iloc[i]), fmt(z34["hi"].iloc[i])),
            va="center", fontsize=6.6)
labs = [sp.split("_")[0] + "\n" + sp.split("_")[1] + "\u00b7" + sp.split("_")[2] for sp in z34["spec"]]
ax.set_yticks(y); ax.set_yticklabels(labs, fontsize=6.2, linespacing=1.10)
ax.set_xlim(-2.2, 16.6); ax.set_ylim(-0.70, 7.05)
ax.set_xlabel("TV, point estimate with basic 95% CI (pp)", fontsize=7.0, labelpad=1)
ax.set_title("(a) Cluster bootstrap (specimen level, B = 2,000): 2 pp exceeds every interval",
             fontsize=7.6, loc="left", pad=3)
ax.text(2.12, 6.92, "2 pp", fontsize=6.2, c="#B22222", va="top")
ax.tick_params(axis="x", labelsize=6.4)
ax.spines[["top", "right"]].set_visible(False)

# ---------------- (b) SD vs replicate noise floor ----------------------
ax = fig.add_axes([0.245, 0.393, 0.740, 0.162])
sds = z34["sd"].to_numpy(float)
ax.barh(y, sds, height=0.60, color="#4C78A8", alpha=0.85)
ax.axvline(REP, ls=":", c="#333", lw=1.2, zorder=3)
for i in range(len(z34)):
    ax.text(sds[i] + 0.045, y[i], "%.2f (%.1f\u00d7)" % (sds[i], sds[i] / REP), va="center", fontsize=6.2)
ax.set_yticks(y); ax.set_yticklabels(["%.2f" % p for p in z34["point"]], fontsize=6.2)
ax.set_xlim(-0.07, 2.62); ax.set_ylim(-0.60, 6.70)
ax.set_xlabel("bootstrap SD (pp)", fontsize=7.0, labelpad=1)
ax.set_ylabel("point estimate (pp)", fontsize=6.2, labelpad=1)
ax.set_title("(b) Sampling SD against the per-run replication-noise floor (0.046 pp)",
             fontsize=7.6, loc="left", pad=3)
ax.text(0.975, 0.88, "ICC = %.3f\nR\u00b2m = %.3f   R\u00b2c = %.3f"
        % (z43["ICC_rep"], z43["R2_marginal"], z43["R2_conditional"]),
        transform=ax.transAxes, fontsize=6.0, ha="right", va="top",
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#CCC"))
ax.tick_params(axis="x", labelsize=6.4)
ax.spines[["top", "right"]].set_visible(False)

# ---------------- (c) 十项森林：轴层 + 单元层 ---------------------------
e36 = z36[z36["term"] != "intercept"].copy()
e36["margin"] = np.where(e36["effect_pp"] > 0, e36["effect_lo"] - 2, -2 - e36["effect_hi"])
e36["abs_eff"] = e36["effect_pp"].abs()


def tier(r):
    if r["margin"] > 0:
        return "A"
    if r["abs_eff"] >= 2 and not (r["effect_lo"] < 0 < r["effect_hi"]):
        return "B"
    return "C"


e36["tier"] = [tier(r) for _, r in e36.iterrows()]
NICE = {"scale_bg": "scale (per-sample)", "bg_genes": "bg (detected background)", "cc_none": "cc (no regression)",
        "scale*bg": "scale \u00d7 bg", "scale*cc": "scale \u00d7 cc", "bg*cc": "bg \u00d7 cc",
        "scale*bg*cc": "third order"}
SHORT = {"sample_detected_regress": "s\u00b7d\u00b7regress", "sample_detected_none": "s\u00b7d\u00b7none",
         "global_detected_regress": "g\u00b7d\u00b7regress"}

z34b = z34[z34["lo"] > 2].copy()
items = []
for _, r in e36.iterrows():
    items.append([NICE.get(r["term"], r["term"]) + " (axis)", r["effect_pp"], r["effect_lo"], r["effect_hi"], r["tier"]])
for _, r in z34b.iterrows():
    items.append([SHORT.get(r["spec"], r["spec"]) + " (cell)", r["point"], r["lo"], r["hi"], "B"])
items.sort(key=lambda t: t[1])

ax = fig.add_axes([0.245, 0.052, 0.470, 0.240])
ypos = np.arange(len(items))
tcol = {"A": "#2E7D32", "B": "#D9880A", "C": "#8C8C8C"}
n_axis = sum(1 for t in items if t[0].endswith("(axis)"))
for i, (lab, p, lo, hi, tr) in enumerate(items):
    ax.hlines(ypos[i], lo, hi, color=tcol[tr], lw=1.4, alpha=0.85, zorder=2)
    ax.scatter([p], [ypos[i]], s=32, c=tcol[tr], edgecolor="k", lw=0.35, zorder=3)
    ax.annotate("%+.2f" % p, (hi, ypos[i]), xytext=(3, 0), textcoords="offset points",
                va="center", ha="left", fontsize=6.0, c=tcol[tr],
                bbox=dict(boxstyle="square,pad=0.06", fc="white", ec="none"))
ax.axvline(0, c="k", lw=0.8)
ax.axvline(2, ls="--", c="#B22222", lw=0.9)
ax.axvline(-2, ls="--", c="#B22222", lw=0.9)
ax.axhline(n_axis - 0.5, c="grey", lw=0.7, alpha=0.6)
ax.text(12.9, n_axis + 0.30, "\u2191 cell (B)", fontsize=6.0, c="#D9880A", ha="right", va="bottom")
ax.text(12.9, n_axis - 0.85, "\u2193 axis (A / C)", fontsize=6.0, c="#444", ha="right", va="top")
ax.set_yticks(ypos); ax.set_yticklabels([t[0] for t in items], fontsize=6.0)
ax.set_xlim(-2.6, 13.0); ax.set_ylim(-0.75, len(items) - 0.22)
ax.set_xlabel("Effect with basic 95% CI (pp); dashed = \u00b12 pp", fontsize=6.8, labelpad=1)
ax.set_title("(c) Tiering by interval: only bg clears \u00b12 pp", fontsize=7.6, loc="left", pad=3)
ax.tick_params(axis="x", labelsize=6.2)
ax.tick_params(axis="y", length=0)
ax.spines[["top", "right", "left"]].set_visible(False)

# ---------------- (d) S 层三柱 -----------------------------------------
ax = fig.add_axes([0.760, 0.052, 0.215, 0.240])
vals = [GRID_MAX, SCT231, SCT148]
labs = ["worst\ncell", "231489", "148842"]
cols = ["#4C78A8", "#F58518", "#E45756"]
xx = np.arange(3)
ax.bar(xx, vals, color=cols, width=0.58)
for i, v in enumerate(vals):
    ax.text(i, v + 1.6, "%.2f" % v, ha="center", va="bottom", fontsize=6.0)
ax.axhline(GRID_MAX, ls="--", c="#4C78A8", lw=0.9)
ax.set_xticks(xx); ax.set_xticklabels(labs, fontsize=6.0, linespacing=1.08)
ax.set_xlim(-0.6, 3.2); ax.set_ylim(0, 63)
ax.set_ylabel("TV (pp)", fontsize=6.2, labelpad=1)
ax.set_title("(d) S layer", fontsize=7.6, loc="left", pad=3)
ax.tick_params(axis="x", length=0, labelsize=6.0)
ax.tick_params(axis="y", labelsize=6.0)
ax.spines[["top", "right"]].set_visible(False)

fig.suptitle("Fig 5  How much of each offset is sampling noise, and what that licenses",
             fontsize=8.8, x=0.015, ha="left", y=0.986)
fig.text(0.015, 0.950,
         "Specimen-level resampling: 43 specimens with replacement, one shared set of weights across the eight\n"
         "specifications, point estimates pinned to the full data. 2 pp is 2.74\u00d7 the median SD; ICC = 0.105. "
         "Cell labels: s = sample, g = global, d = detected.",
         fontsize=6.2, c="#555", linespacing=1.36, va="top")

for ext, kw in (("png", dict(dpi=400)), ("eps", dict(format="eps"))):
    p = os.path.join(OUT, "fig5_merged_180mm." + ext)
    if os.path.exists(p):
        os.remove(p)
    fig.savefig(p, facecolor="white", **kw)
plt.close(fig)

for ext in ("png", "eps"):
    p = os.path.join(OUT, "fig5_merged_180mm." + ext)
    print(ext, os.path.getsize(p) // 1024, "KB")
for line in open(os.path.join(OUT, "fig5_merged_180mm.eps"), encoding="latin-1").read().split("\n")[:14]:
    if "BoundingBox" in line:
        print(line)
print("GRID_MAX", GRID_MAX, "SCT148", SCT148, "SCT231", SCT231, "items", len(items), "n_axis", n_axis)
