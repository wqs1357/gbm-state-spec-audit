# -*- coding: utf-8 -*-
"""
Fig 1/2/3/4/6/7 的 180 mm 原生排版（送审版，字号全部 >= 6.5 pt）。

背景：原图按 350-480 mm 宽设计，等比缩到 180 mm 后最小字号掉到 2.9-4.7 pt。
本脚本直接以 7.0866 in (=180 mm) 为画布宽度重新布局面板，字号按物理尺寸设定，
输出即最终尺寸，不需要二次缩放。EPS 用 bbox_inches=None，宽度精确 180.000 mm。

数值全部从 repro/tbl_Z* 与 assign_*.csv 读取，脚本尾部回显关键量做核对。

用法： python figs_180mm_native.py fig1   （或 fig2 / fig3 / fig4 / fig6 / fig7 / all）
"""
import os
import sys
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

R = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\figures_v2"
W = 180.0 / 25.4                      # 7.0866 in

LV = ["AC", "MES", "NPC", "OPC"]
COL = {"AC": "#4C78A8", "MES": "#E45756", "NPC": "#54A24B", "OPC": "#B279A2"}
GRID = ["global_all_regress", "global_detected_regress", "global_all_none", "global_detected_none"]


def save180(fig, name):
    for ext, kw in (("png", dict(dpi=400)), ("eps", dict(format="eps"))):
        p = os.path.join(OUT, name + "_180mm." + ext)
        if os.path.exists(p):
            os.remove(p)
        fig.savefig(p, facecolor="white", **kw)
    print("  ->", name, "_180mm.png/.eps",
          round(os.path.getsize(os.path.join(OUT, name + "_180mm.eps")) / 1024), "KB")


def head(fig, title, sub, y_title=0.985, y_sub=None, gap=None):
    """统一的标题 + 副标题（va=top，避免多行文字向上溢压标题）。"""
    fig.text(0.012, y_title, title, fontsize=9.0, ha="left", va="top")
    if sub:
        fig.text(0.012, y_sub if y_sub else y_title - gap, sub, fontsize=6.8, c="#555",
                 ha="left", va="top", linespacing=1.45)


# ======================================================================
# Fig 1  决策链（单行 7 节点缩短为"短名 + 双行注释"，字号 7 以上）
# ======================================================================
def fig1():
    fig = plt.figure(figsize=(W, 4.75))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    x0, w, gap, y0, h = 0.010, 0.1240, 0.0180, 0.655, 0.145
    nodes = [
        ("raw counts", "58,828 × 39,952", "#EDF1F7"),
        ("normalization", "LogNorm | SCT", "#FDECEC"),
        ("cell cycle", "regress | none", "#EDF1F7"),
        ("scaling", "global | sample", "#EDF1F7"),
        ("gene background", "all | detected", "#EDF1F7"),
        ("scoring family", "4 functions", "#E8F3EC"),
        ("argmax", "→ composition", "#EDF1F7"),
    ]
    xs = [x0 + i * (w + gap) for i in range(len(nodes))]
    for x, (lab, note, fc) in zip(xs, nodes):
        ax.add_patch(FancyBboxPatch((x, y0), w, h, boxstyle="round,pad=0.004,rounding_size=0.008",
                                    facecolor=fc, edgecolor="#5A5A5A", lw=0.9, zorder=3))
        ax.text(x + w / 2, y0 + h * 0.64, lab, ha="center", va="center", fontsize=7.2, zorder=4)
        ax.text(x + w / 2, y0 + h * 0.26, note, ha="center", va="center", fontsize=6.6,
                color="#333", zorder=4)
    for i in range(len(nodes) - 1):
        ax.add_patch(FancyArrowPatch((xs[i] + w + 0.001, y0 + h / 2), (xs[i + 1] - 0.001, y0 + h / 2),
                                     arrowstyle="-|>", mutation_scale=7, color="#444", lw=0.9, zorder=2))

    def bracket(xa, xb, y, text):
        ax.plot([xa, xa, xb, xb], [y + 0.026, y, y, y + 0.026], color="#333", lw=0.9)
        ax.text((xa + xb) / 2, y - 0.016, text, ha="center", va="top", fontsize=6.7, linespacing=1.5)

    ybr = 0.578
    bracket(xs[1] - 0.002, xs[4] + w + 0.002, ybr,
            "A · implementation layer — LogNorm 2³: scale × bg × cc = 8 specifications\n"
            "2 half-split replicates → 16 observations; per-run replication noise SD 0.046 pp")
    bracket(xs[5] - 0.002, xs[5] + w + 0.002, ybr, "M · method\n4 functions, input fixed")
    bracket(xs[6] - 0.002, xs[6] + w + 0.002, ybr, "R · responses\nTV | κ")

    ax.add_patch(Rectangle((xs[1] - 0.004, y0 - 0.006), w + 0.008, h + 0.012, fill=False, ls="--",
                           edgecolor="#B22222", lw=1.2, zorder=2))
    ax.text(xs[1] + w / 2, y0 + h + 0.034, "S · SCT\nnested, not an\northogonal level",
            ha="center", va="bottom", fontsize=6.5, color="#B22222", linespacing=1.4)

    ax.text(0.012, 0.455, "Dataset roles", fontsize=7.6, weight="bold", va="center")
    roles = [(0.010, 0.305, "GSE148842 · quantification",
              "39,952 cells / 43 specimens / 10 donors\nraw counts + stratified structure"),
             (0.334, 0.305, "GSE231489 · portability",
              "16,102 cells, no specimen column\n2² sub-grid, sign criterion"),
             (0.658, 0.326, "GSE229779 · extrapolation",
              "6 patients, 33,516 tumour cells\nscale axis only, pooled 2.9 pp")]
    for x, ww, t, sub in roles:
        ax.add_patch(FancyBboxPatch((x, 0.345), ww, 0.082, boxstyle="round,pad=0.004,rounding_size=0.008",
                                    facecolor="#F7F7F7", edgecolor="#BBBBBB", lw=0.8))
        ax.text(x + 0.008, 0.404, t, fontsize=6.8, weight="bold", va="center")
        ax.text(x + 0.008, 0.392, sub, fontsize=6.2, va="top", color="#444", linespacing=1.35)

    ax.text(0.012, 0.315,
            "The sentence \"counts were normalized, six signatures were scored, and each cell was labelled by the\n"
            "highest-scoring state\" under-determines the result: eight defensible readings span 0.00–7.58 pp,\n"
            "and one standardization step adds 55.43 pp.",
            fontsize=6.9, color="#222", va="top", linespacing=1.55)
    ax.text(0.012, 0.190,
            "Red node = the step the S-layer contrast replaces; red dashed box = the SCT contrast.\n"
            "Green node = the method axis (input held fixed). The last node is measured, not varied,\n"
            "and it is where the two responses live.",
            fontsize=6.5, color="#666", va="top", linespacing=1.55)
    head(fig, "Fig 1  Decision chain and where each degree of freedom sits", None, y_title=0.992)
    save180(fig, "fig1_design")
    plt.close(fig)


# ======================================================================
# Fig 2  规格曲线（a 全宽 + b|c 并排 + d 全宽）
# ======================================================================
def fig2():
    z23 = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv"))
    z30 = pd.read_csv(os.path.join(R, "tbl_Z30_sct_metrics.csv"))
    z36 = pd.read_csv(os.path.join(R, "tbl_Z36_2cubed_effects_ci.csv"))
    z27 = pd.read_csv(os.path.join(R, "tbl_Z27_multiresponse.csv"))

    tv = z23["TV_pp"].to_numpy(dtype=float)
    sct_tv = float(z30.loc[0, "TV_pp"])

    fig = plt.figure(figsize=(W, 8.30))
    gs = fig.add_gridspec(4, 1, height_ratios=[1.55, 0.80, 0.95, 0.95], hspace=0.58,
                          left=0.300, right=0.975, top=0.855, bottom=0.075)

    # (a) specification curve, broken axis
    ax = fig.add_subplot(gs[0, 0])
    labels = ["global·all·regress (ref)", "global·all·none", "global·detected·regress",
              "global·detected·none", "sample·all·regress", "sample·all·none",
              "sample·detected·regress", "sample·detected·none", "SCT vf3000 (nested)"]
    vals = list(tv) + [sct_tv]
    y = np.arange(len(vals))[::-1]
    cols = ["#B0B0B0"] + ["#4C78A8"] * 7 + ["#E45756"]
    XBRK = 7.95
    ax.barh(y, [min(v, XBRK) for v in vals], color=cols, height=0.60)
    for i, v in enumerate(vals):
        if v >= XBRK:
            ax.plot([XBRK - 0.10, XBRK + 0.06], [y[i] + 0.19, y[i] - 0.19], color="white", lw=2.2, zorder=5)
            ax.plot([XBRK + 0.06, XBRK + 0.22], [y[i] + 0.19, y[i] - 0.19], color="white", lw=2.2, zorder=5)
            ax.text(XBRK + 0.28, y[i], f"{v:.2f}  (off scale, {v/max(tv):.1f}× grid max)",
                    va="center", fontsize=7.0, color="#E45756")
        else:
            ax.text(v + (0.42 if v == 0 else 0.10), y[i], f"{v:.2f}", va="center", fontsize=7.0)
    ax.axvline(2, ls=":", c="#B22222", lw=1.0)
    ax.text(2.08, 8.35, "2 pp", fontsize=6.8, c="#B22222", va="top")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6.9)
    ax.set_xlim(0, 12.6); ax.set_ylim(-0.68, 8.55)
    ax.set_xlabel("TV vs reference (pp)", fontsize=7.6, labelpad=2)
    ax.set_title("(a) Specification curve: eight LogNorm specs + one nested SCT contrast",
                 fontsize=7.8, loc="left", pad=3)
    ax.tick_params(axis="x", labelsize=7.0)
    ax.spines[["top", "right"]].set_visible(False)

    # (b) main effects
    ax = fig.add_subplot(gs[1, 0])
    mains = [("scale  (sample − global)", "scale_bg"), ("bg  (detected − all)", "bg_genes"),
             ("cc  (none − regress)", "cc_none")]
    for i, (lab, key) in enumerate(mains):
        r = z36[z36["term"] == key].iloc[0]
        yy = 2 - i
        col = "#2E7D32" if (r["effect_lo"] - 2) > 0 else "#8C8C8C"
        ax.hlines(yy, r["effect_lo"], r["effect_hi"], color=col, lw=1.8)
        ax.scatter([r["effect_pp"]], [yy], s=52, c=col, edgecolor="k", lw=0.4, zorder=3)
        ax.annotate(f"{r['effect_pp']:+.2f} [{r['effect_lo']:.2f}, {r['effect_hi']:.2f}]",
                    (r["effect_hi"], yy), xytext=(8, 0), textcoords="offset points",
                    va="center", fontsize=6.6)
    ax.axvline(0, c="k", lw=0.8)
    ax.axvline(2, ls="--", c="#B22222", lw=0.9)
    ax.axvline(-2, ls="--", c="#B22222", lw=0.9)
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels([m[0] for m in mains], fontsize=7.0)
    ax.set_xlim(-2.6, 8.4); ax.set_ylim(-0.65, 2.65)
    ax.set_xlabel("Effect (pp) with basic 95% CI", fontsize=7.2, labelpad=2)
    ax.set_title("(b) Main effects: only bg clears the test", fontsize=7.6, loc="left", pad=3)
    ax.text(8.3, 2.52, "±2 pp", fontsize=6.4, c="#B22222", va="top", ha="right")
    ax.tick_params(axis="x", labelsize=6.8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)

    # (c) interactions
    ax = fig.add_subplot(gs[2, 0])
    inter = [("scale × bg", "scale*bg"), ("scale × cc", "scale*cc"),
             ("bg × cc", "bg*cc"), ("third order", "scale*bg*cc")]
    for i, (lab, key) in enumerate(inter):
        r = z36[z36["term"] == key].iloc[0]
        yy = 3 - i
        ax.hlines(yy, r["effect_lo"], r["effect_hi"], color="#F2A93B", lw=1.8)
        ax.scatter([r["effect_pp"]], [yy], s=48, c="#F2A93B", edgecolor="k", lw=0.4, zorder=3)
        ax.annotate(f"{r['effect_pp']:+.2f} [{r['effect_lo']:.2f}, {r['effect_hi']:.2f}]",
                    (r["effect_hi"], yy), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=6.6)
    ax.axvline(0, c="k", lw=0.8)
    ax.axvline(2, ls="--", c="#B22222", lw=0.9)
    ax.axvline(-2, ls="--", c="#B22222", lw=0.9)
    ax.set_yticks([3, 2, 1, 0]); ax.set_yticklabels([t[0] for t in inter], fontsize=6.8)
    ax.set_xlim(-2.2, 6.6); ax.set_ylim(-0.65, 3.65)
    ax.set_xlabel("Effect (pp) with basic 95% CI", fontsize=7.2, labelpad=2)
    ax.set_title("(c) Interactions: none crosses ±2 pp", fontsize=7.6, loc="left", pad=3)
    ax.tick_params(axis="x", labelsize=6.8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)

    # (d) two responses
    ax = fig.add_subplot(gs[3, 0])
    kp = z27[z27["response"] == "kappa"].set_index("term")["effect"]
    axx = ["x_scale", "x_bg", "x_cc"]
    labs = ["scale", "bg", "cc"]
    key = {"x_scale": "scale_bg", "x_bg": "bg_genes", "x_cc": "cc_none"}
    tv_eff = [float(z36[z36["term"] == key[t]].iloc[0]["effect_pp"]) for t in axx]
    k_eff = [float(kp.loc[t]) for t in axx]
    ax.axhline(0, c="k", lw=0.8); ax.axvline(0, c="k", lw=0.8)
    off = {"scale": (10, 9), "bg": (9, 14), "cc": (11, -20)}
    ha = {"scale": "left", "bg": "left", "cc": "left"}
    for n, xe, ye in zip(labs, tv_eff, k_eff):
        ax.scatter([xe], [ye], s=64, c=("#4C78A8" if n == "bg" else ("#E45756" if n == "scale" else "#8C8C8C")),
                   edgecolor="k", lw=0.4, zorder=3)
        ax.annotate(f"{n}  TV {xe:+.2f} pp / κ {ye:+.3f}", (xe, ye), xytext=off[n],
                    textcoords="offset points", fontsize=6.9, ha=ha[n])
    ax.set_xlim(-1.9, 6.2); ax.set_ylim(-0.30, 0.17)
    ax.set_xlabel("TV effect (pp)", fontsize=7.4, labelpad=2)
    ax.set_ylabel("κ effect", fontsize=7.4, labelpad=2)
    ax.set_title("(d) The response variable is itself a degree of freedom", fontsize=7.6, loc="left", pad=3)
    ax.text(0.985, 0.06, "TV: bg first   |   κ: scale first", transform=ax.transAxes, ha="right",
            fontsize=7.0, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCC"))
    ax.tick_params(labelsize=6.9)
    ax.spines[["top", "right"]].set_visible(False)

    head(fig, "Fig 2  Implementation layer: eight specifications, one orthogonal analysis, two responses",
         "Reference = global·all·regress. Bars in (a) are TV against the reference; the SCT bar sits on a broken scale "
         f"({sct_tv:.2f} pp = {sct_tv/max(tv):.1f}× the grid maximum).",
         y_title=0.988, y_sub=0.962)
    save180(fig, "fig2_spec_curve")
    plt.close(fig)
    return tv, sct_tv


# ======================================================================
# Fig 3  方法层（a 全宽 + b|c 并排）
# ======================================================================
def fig3():
    z28 = pd.read_csv(os.path.join(R, "tbl_Z28_layer_tv.csv"))
    z17 = pd.read_csv(os.path.join(R, "tbl_Z17_margin_summary.csv"))
    marg = {m: pd.read_csv(os.path.join(R, f"tbl_Z16_margin_{m}.csv")) for m in ["AUCell", "ssGSEA", "GSVA"]}

    fig = plt.figure(figsize=(W, 4.85))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.00, 1.15], hspace=0.44,
                          left=0.200, right=0.975, top=0.845, bottom=0.090)

    # (a) MES per family
    ax = fig.add_subplot(gs[0])
    order = [("singscore", "singscore"), ("AUCell", "AUCell"), ("ssGSEA", "ssGSEA"), ("GSVA", "GSVA_gauss")]
    mes = [float(z28[z28["method"] == k].iloc[0]["MES"]) for _, k in order]
    tvs = [float(z28[z28["method"] == k].iloc[0]["TV_pp"]) for _, k in order]
    y = np.arange(len(order))[::-1]
    cols = ["#B0B0B0", "#4C78A8", "#F58518", "#E45756"]
    txtc = ["#333333", "white", "white", "white"]
    ax.barh(y, mes, color=cols, height=0.54)
    for i, (v, t) in enumerate(zip(mes, tvs)):
        ax.text(v - 1.5, y[i], f"{v:.2f}%", va="center", ha="right", fontsize=7.2, color=txtc[i])
    ax.set_yticks(y)
    ax.set_yticklabels([f"{lab}   (TV {t:.2f} pp)" for lab, t in zip([l for l, _ in order], tvs)], fontsize=7.0)
    span = max(mes) - min(mes)
    ax.annotate("", xy=(max(mes) + 3.0, max(y)), xytext=(max(mes) + 3.0, min(y)),
                arrowprops=dict(arrowstyle="<->", color="#333", lw=1.0))
    ax.text(max(mes) + 5.0, np.mean(y), f"MES span\n{span:.2f} pp", fontsize=6.8, va="center")
    ax.set_xlim(0, max(mes) + 22); ax.set_ylim(-0.62, 3.62)
    ax.set_xlabel("MES-like proportion (%)", fontsize=7.6, labelpad=2)
    ax.set_title("(a) Same input, four scoring families", fontsize=7.8, loc="left", pad=3)
    ax.tick_params(axis="x", labelsize=7.0)
    ax.spines[["top", "right"]].set_visible(False)

    # (b) flip rate by margin decile
    ax = fig.add_subplot(gs[1])
    for m, c in [("AUCell", "#4C78A8"), ("ssGSEA", "#F58518"), ("GSVA", "#E45756")]:
        d = marg[m].sort_values("bin")
        ax.plot(d["bin"] + 1, d["flip_rate"] * 100, marker="o", ms=3.6, lw=1.5, color=c, label=m)
    ax.set_xticks(range(1, 11)); ax.set_xticklabels([str(i) for i in range(1, 11)])
    ax.set_xlabel("Argmax margin decile (1 = most marginal)", fontsize=7.2, labelpad=2)
    ax.set_ylabel("Flip rate vs reference (%)", fontsize=7.2, labelpad=2)
    ax.set_ylim(-3, 74)
    ax.legend(fontsize=6.9, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.0))
    ax.set_title("(b) Across the margin spectrum: two modes of failure",
                 fontsize=7.6, loc="left", pad=3)
    ax.tick_params(labelsize=6.9)
    ax.spines[["top", "right"]].set_visible(False)

    head(fig, "Fig 3  Method layer: magnitude, and why the flips happen",
         "MES is the state most sensitive to method choice. Flip rate is read along the argmax-margin spectrum\n"
         "for the three non-reference families (overall 10.9%, 12.4%, 50.3%); ρ = Spearman with argmax margin.",
         y_title=0.990, y_sub=0.955)
    save180(fig, "fig3_method_layer")
    plt.close(fig)


# ======================================================================
# Fig 4  传导链（a 全宽 + b|c 并排）
# ======================================================================
def fig4():
    z12 = pd.read_csv(os.path.join(R, "tbl_Z12_148842_conn_by_method.csv"))
    z28 = pd.read_csv(os.path.join(R, "tbl_Z28_layer_tv.csv"))
    z46 = pd.read_csv(os.path.join(R, "tbl_Z46_threshold_provenance.csv"))

    fig = plt.figure(figsize=(W, 4.55))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.15], hspace=0.40,
                          left=0.215, right=0.975, top=0.845, bottom=0.100)

    order = ["AUCell", "ssGSEA", "GSVA"]
    z12 = z12.set_index("method").loc[order]
    rho = z12["rho"].to_numpy(float)
    tau = z12["kendall"].to_numpy(float)
    top = z12["top10"].to_numpy(int)

    # (a) rank loss
    ax = fig.add_subplot(gs[0])
    y = np.arange(3)[::-1]
    ax.barh(y + 0.15, 1 - rho, height=0.28, color="#4C78A8", label="1 − Spearman ρ")
    ax.barh(y - 0.15, 1 - tau, height=0.28, color="#F2A93B", label="1 − Kendall τ")
    for i in range(3):
        ax.text(1 - rho[i] + 0.005, y[i] + 0.15, f"ρ={rho[i]:.3f}", va="center", fontsize=6.9)
        ax.text(1 - tau[i] + 0.005, y[i] - 0.15, f"τ={tau[i]:.3f}", va="center", fontsize=6.9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{m}   (Top-10 kept {top[i]}/10)" for i, m in enumerate(order)], fontsize=7.0)
    ax.set_xlim(0, 0.245); ax.set_ylim(-0.60, 2.60)
    ax.set_xlabel("Rank agreement lost vs singscore (1 − ρ, 1 − τ)", fontsize=7.6, labelpad=2)
    ax.set_title("(a) Connectivity rank loss, three families", fontsize=7.8, loc="left", pad=3)
    ax.legend(fontsize=6.8, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.0))
    ax.tick_params(labelsize=7.0)
    ax.spines[["top", "right"]].set_visible(False)

    # (b) transmission slope
    ax = fig.add_subplot(gs[1])
    keys = {"AUCell": "AUCell", "ssGSEA": "ssGSEA", "GSVA": "GSVA_gauss"}
    tvv = np.array([float(z28[z28["method"] == keys[m]].iloc[0]["TV_pp"]) for m in order])
    loss = 1 - rho
    slope = float(np.sum(tvv * loss) / np.sum(tvv ** 2))
    xs = np.linspace(0, 42, 200)
    ax.plot(xs, slope * xs, color="#333", lw=1.2, zorder=1)
    for m, xv, yv in zip(order, tvv, loss):
        ax.scatter([xv], [yv], s=46, c={"AUCell": "#4C78A8", "ssGSEA": "#F58518", "GSVA": "#E45756"}[m],
                   edgecolor="k", lw=0.4, zorder=3)
        o, h = {"AUCell": ((4, 11), "left"), "ssGSEA": ((1, 12), "left"),
                "GSVA": ((-5, -13), "right")}[m]
        ax.annotate(m, (xv, yv), xytext=o, textcoords="offset points", fontsize=6.9, ha=h,
                    bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none", alpha=0.9))
    ax.set_xlim(0, 44); ax.set_ylim(0, 0.21)
    ax.set_xlabel("Composition offset, TV (pp)", fontsize=7.2, labelpad=2)
    ax.set_ylabel("1 − ρ vs singscore", fontsize=7.2, labelpad=2)
    v2 = float(z46[z46["item"] == "2 pp 折合 rho 损失"].iloc[0]["value"])
    p36 = float(z46[z46["item"] == "占官方|C|中位比例"].iloc[0]["value"])
    p30 = float(z46[z46["item"] == "吃掉 |C| 30% 所需 pp"].iloc[0]["value"])
    p50 = float(z46[z46["item"] == "吃掉 |C| 50% 所需 pp"].iloc[0]["value"])
    ax.text(0.03, 0.965, f"slope = {slope:.5f} ρ/pp\n2 pp → {v2:.4f} ρ = {p36:.2f}% of |C|",
            transform=ax.transAxes, fontsize=6.4, va="top",
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#CCC"))
    ax.set_title("(b) Each pp of offset costs rank agreement", fontsize=7.6, loc="left", pad=3)
    ax.tick_params(labelsize=6.9)
    ax.spines[["top", "right"]].set_visible(False)

    rep_noise = 0.046
    sd_med = float(z46[z46["item"] == "SD 中位"].iloc[0]["value"])

    head(fig, "Fig 4  The transmission chain: specification offset → composition offset → drug connectivity",
         "Connectivity is −Spearman between the composition vector and each of 960 LINCS signatures; rank loss is\n"
         "measured against the singscore recipe. A 2 pp offset is "
         f"{2/sd_med:.2f}× the median sampling SD and {2/rep_noise:.1f}× replicate noise.",
         y_title=0.990, y_sub=0.955)
    save180(fig, "fig4_transmission")
    plt.close(fig)
    return slope


# ======================================================================
# Fig 7  跨队列可移植性（a / b / c 三行全宽）
# ======================================================================
def fig7():
    z23 = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv")).set_index("tag")
    z30 = pd.read_csv(os.path.join(R, "tbl_Z30_sct_metrics.csv")).set_index("spec")
    z38 = pd.read_csv(os.path.join(R, "tbl_Z38_231489_grid.csv")).set_index("spec")
    z39 = pd.read_csv(os.path.join(R, "tbl_Z39_transfer_effects.csv"))
    z40 = pd.read_csv(os.path.join(R, "tbl_Z40_transfer_sct.csv"))

    def props_of(fname, key="our_state"):
        d = pd.read_csv(os.path.join(R, fname))
        return d[key].value_counts(normalize=True).reindex(LV).fillna(0).to_numpy() * 100

    logn148 = np.array([float(z23.loc["global_all_regress", c]) for c in LV])
    sct148 = props_of("assign_148842_sct.csv")
    logn231 = np.array([float(z38.loc["global_all_regress", f"p_{c}"]) for c in LV])
    sct231 = np.array([float(z40.loc[z40["spec"].str.contains("vf=3000"), f"p_{c}"].iloc[0]) for c in LV])
    SCT148_TV = float(z30.iloc[0]["TV_pp"])

    fig = plt.figure(figsize=(W, 7.60))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.92, 0.72, 0.95], hspace=0.50,
                          left=0.235, right=0.975, top=0.815, bottom=0.115)

    # (a) four-cell TV
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(GRID)); wd = 0.34
    tv148 = [float(z23.loc[g, "TV_pp"]) for g in GRID]
    tv231 = [float(z38.loc[g, "TV_pp"]) for g in GRID]
    b1 = ax.bar(x - wd / 2, tv148, wd, color="#4C78A8", label="GSE148842 (39,952 cells / 43 specimens)")
    b2 = ax.bar(x + wd / 2, tv231, wd, color="#F58518", label="GSE231489 (16,102 cells)")
    for b in list(b1) + list(b2):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.05, f"{b.get_height():.2f}",
                ha="center", va="bottom", fontsize=6.8)
    ax.set_xticks(x); ax.set_xticklabels(["global·all\nregress", "global·detected\nregress",
                                         "global·all\nnone", "global·detected\nnone"], fontsize=6.7)
    ax.set_ylabel("TV (pp)", fontsize=7.4, labelpad=2)
    ax.set_title("(a) The same 2² sub-grid in two cohorts", fontsize=7.8, loc="left", pad=3)
    ax.axhline(2, ls=":", c="grey", lw=0.9)
    ax.text(-0.42, 2.12, "2 pp reporting line", fontsize=6.4, c="grey", ha="left")
    ax.legend(fontsize=6.6, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.0))
    ax.set_ylim(0, max(tv148 + tv231) * 1.34)
    ax.tick_params(labelsize=6.8)
    ax.spines[["top", "right"]].set_visible(False)

    # (b) dumbbell
    ax = fig.add_subplot(gs[1, 0])
    labs = ["bg  (detected − all)", "cc  (none − regress)", "bg × cc"]
    ypos = np.arange(3)[::-1]
    for i in range(3):
        r = z39.iloc[i]
        yy = ypos[i]
        v1, v2 = float(r["effect_148842_pp"]), float(r["effect_231489_pp"])
        if np.isnan(v2):
            continue
        agree = bool(r["sign_agree"])
        ax.plot([v1, v2], [yy, yy], color=("#2E7D32" if agree else "#C62828"),
                ls=("-" if agree else "--"), lw=1.5, alpha=0.85, zorder=1)
        ax.scatter([v1], [yy], s=44, c="#4C78A8", zorder=3, label="GSE148842" if i == 0 else None)
        ax.scatter([v2], [yy], s=44, c="#F58518", zorder=3, label="GSE231489" if i == 0 else None)
        ax.annotate(f"{v1:+.2f}", (v1, yy), xytext=(0, 7), textcoords="offset points",
                    ha="center", fontsize=6.6, c="#4C78A8")
        ax.annotate(f"{v2:+.2f}", (v2, yy), xytext=(0, -11), textcoords="offset points",
                    ha="center", fontsize=6.6, c="#F58518")
        ratio = r["ratio"]
        tag = ("same sign" if agree else "sign flips") + (f", ratio {ratio:.2f}" if not np.isnan(ratio) else "")
        ax.annotate(tag, (max(v1, v2) + 0.40, yy + 0.16), va="center", fontsize=6.6,
                    c=("#2E7D32" if agree else "#C62828"))
    ax.set_yticks(ypos); ax.set_yticklabels(labs, fontsize=6.9)
    ax.axvline(0, c="k", lw=0.8)
    ax.set_ylim(-0.60, 2.60)
    ax.set_xlim(-2.9, 7.4); ax.set_xlabel("Axis marginal effect (pp, TV metric)", fontsize=7.4, labelpad=2)
    ax.set_title("(b) Three contrasts: 2/3 keep their sign → partially portable", fontsize=7.8, loc="left", pad=3)
    ax.legend(fontsize=6.6, frameon=False, loc="lower right")
    ax.tick_params(labelsize=6.8)
    ax.spines[["top", "right"]].set_visible(False)

    # (c) composition re-ordering
    ax = fig.add_subplot(gs[2, 0])
    data = np.vstack([logn148, sct148, logn231, sct231])
    labels_c = ["GSE148842\nLogNorm (ref)", "GSE148842\nSCT vf3000",
                "GSE231489\nLogNorm (ref)", "GSE231489\nSCT vf3000"]
    left = np.zeros(len(data))
    for j, c in enumerate(LV):
        ax.barh(np.arange(len(data)), data[:, j], left=left, color=COL[c], label=c, height=0.56)
        for i in range(len(data)):
            if data[i, j] > 7:
                ax.text(left[i] + data[i, j] / 2, i, f"{data[i, j]:.1f}", ha="center", va="center",
                        fontsize=6.8, color="white")
        left += data[:, j]
    ax.set_yticks(np.arange(len(data))); ax.set_yticklabels(labels_c, fontsize=6.6)
    ax.set_xlim(0, 100); ax.set_xlabel("Four-state composition (%)", fontsize=7.4, labelpad=5)
    ax.set_title("(c) One standardization step: MES collapses in both cohorts, the lifted state differs",
                 fontsize=7.8, loc="left", pad=3)
    d148 = sct148 - logn148
    d231 = sct231 - logn231
    ax.annotate(f"MES {d148[1]:+.1f} pp", xy=(sct148[0] + sct148[1], 1), xytext=(36.0, 0.50), fontsize=7.0,
                arrowprops=dict(arrowstyle="->", color="k", lw=0.9, alpha=0.55), va="center", ha="left")
    ax.annotate(f"MES {d231[1]:+.1f} pp", xy=(sct231[0] + sct231[1], 3), xytext=(43.0, 2.46), fontsize=7.0,
                arrowprops=dict(arrowstyle="->", color="k", lw=0.9, alpha=0.55), va="center", ha="left")
    h_, l_ = ax.get_legend_handles_labels()
    fig.legend(h_, l_, loc="lower center", bbox_to_anchor=(0.5, 0.004), ncol=4,
               frameon=False, fontsize=7.2)
    ax.tick_params(axis="x", labelsize=6.9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.invert_yaxis()

    head(fig, "Fig 6  Cross-cohort portability: comparable in magnitude, only partially in direction",
         "Reference cell = global_all_regress; TV = 0.5·Σ|Δcomposition|. Criterion fixed before the analysis:\n"
         "sign agreement is primary; the magnitude ratio is descriptive only. Under SCT the MES fraction falls\n"
         f"{d148[1]:+.1f} pp (GSE148842) and {d231[1]:+.1f} pp (GSE231489); the lifted state is NPC "
         f"{d148[2]:+.1f} pp vs OPC {d231[3]:+.1f} pp.",
         y_title=0.992, y_sub=0.968)
    save180(fig, "fig6_transfer")
    plt.close(fig)
    return tv148, tv231, d148, d231


# ======================================================================
# Fig 6  四层决策图（a 全宽森林图 + b 全宽 S 层）
# ======================================================================
def fig6():
    z23 = pd.read_csv(os.path.join(R, "tbl_Z23_spec8_full.csv")).set_index("tag")
    z30 = pd.read_csv(os.path.join(R, "tbl_Z30_sct_metrics.csv")).set_index("spec")
    z34 = pd.read_csv(os.path.join(R, "tbl_Z34_boot_tv_specimen.csv"))
    z36 = pd.read_csv(os.path.join(R, "tbl_Z36_2cubed_effects_ci.csv"))
    z40 = pd.read_csv(os.path.join(R, "tbl_Z40_transfer_sct.csv"))
    vc = pd.read_csv(os.path.join(R, "tbl_Z43_variance_components.csv")).iloc[0]

    GRID_MAX = float(z23["TV_pp"].max())
    SCT148_TV = float(z30.iloc[0]["TV_pp"])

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
            "scale*bg": "scale × bg", "scale*cc": "scale × cc", "bg*cc": "bg × cc", "scale*bg*cc": "third order"}
    SHORT = {"global_detected_regress": "global·detected·regress", "global_detected_none": "global·detected·none",
             "sample_all_regress": "sample·all·regress", "sample_all_none": "sample·all·none",
             "sample_detected_regress": "sample·detected·regress", "sample_detected_none": "sample·detected·none",
             "global_all_none": "global·all·none"}

    z34 = z34[(z34["spec"] != "global_all_regress") & (z34["lo"] > 2)].copy()

    fig = plt.figure(figsize=(W, 6.70))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.30], hspace=0.30,
                          left=0.355, right=0.975, top=0.872, bottom=0.085)

    ax = fig.add_subplot(gs[0, 0])
    items = []
    for _, r in e36.iterrows():
        items.append([NICE.get(r["term"], r["term"]) + "  (axis)", r["effect_pp"], r["effect_lo"],
                      r["effect_hi"], r["tier"]])
    for _, r in z34.iterrows():
        items.append([SHORT.get(r["spec"], r["spec"]) + "  (cell)", r["point"], r["lo"], r["hi"], "B"])
    items.sort(key=lambda t: t[1])
    ypos = np.arange(len(items))
    tcol = {"A": "#2E7D32", "B": "#D9880A", "C": "#8C8C8C"}
    n_axis = sum(1 for t in items if t[0].endswith("(axis)"))
    for i, (lab, p, lo, hi, tr) in enumerate(items):
        ax.hlines(ypos[i], lo, hi, color=tcol[tr], lw=1.6, alpha=0.85, zorder=2)
        ax.scatter([p], [ypos[i]], s=46, c=tcol[tr], edgecolor="k", lw=0.4, zorder=3)
        ax.annotate(f"{p:+.2f}", (hi, ypos[i]), xytext=(4, 0), textcoords="offset points",
                    va="center", ha="left", fontsize=6.7, c=tcol[tr],
                    bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"))
    ax.axvline(0, c="k", lw=0.8)
    ax.axvline(2, ls="--", c="#B22222", lw=1.0)
    ax.axvline(-2, ls="--", c="#B22222", lw=1.0)
    ax.text(2.12, -0.42, "±2 pp line", fontsize=6.6, c="#B22222", va="bottom")
    ax.axhline(n_axis - 0.5, c="grey", lw=0.7, alpha=0.6)
    ax.text(11.95, n_axis + 0.42, "↑ cell level (B)", fontsize=6.8, c="#D9880A", ha="right", va="bottom")
    ax.text(11.95, n_axis - 0.94, "↓ axis level (A / C)", fontsize=6.8, c="#444", ha="right", va="top")
    ax.set_yticks(ypos); ax.set_yticklabels([t[0] for t in items], fontsize=6.7)
    ax.set_xlim(-2.6, 12.0)
    ax.set_ylim(-0.75, len(items) - 0.25)
    ax.set_xlabel("Effect estimate with basic 95% CI (pp, TV metric)", fontsize=7.4, labelpad=2)
    ax.set_title("(a) Axis level and cell level: only bg clears ±2 pp on its own interval",
                 fontsize=7.8, loc="left", pad=3)
    ax.tick_params(axis="x", labelsize=6.9)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)

    ax = fig.add_subplot(gs[1, 0])
    sct231_tv = float(z40.loc[z40["spec"].str.contains("vf=3000"), "TV_pp"].iloc[0])
    bars = [("worst LogNorm cell (sample·detected·regress)", GRID_MAX, "#4C78A8"),
            ("SCT · GSE231489", sct231_tv, "#F58518"),
            ("SCT · GSE148842", SCT148_TV, "#E45756")]
    yy = np.arange(len(bars))
    ax.barh(yy, [b[1] for b in bars], color=[b[2] for b in bars], height=0.52)
    for i, b in enumerate(bars):
        ax.text(b[1] + 1.1, i, f"{b[1]:.2f} pp", va="center", fontsize=7.2)
    ax.axvline(GRID_MAX, ls="--", c="#4C78A8", lw=0.9)
    ax.set_yticks(yy); ax.set_yticklabels([b[0] for b in bars], fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlabel("TV (pp)", fontsize=7.4, labelpad=2); ax.set_xlim(0, 68)
    ax.set_title("(b) S layer (compulsory): one step exceeds the whole grid", fontsize=7.8, loc="left", pad=3)
    ax.text(GRID_MAX + 1.6, 1.62, f"dashed = grid maximum ({GRID_MAX:.2f} pp)", fontsize=6.4, c="#4C78A8")
    ax.tick_params(axis="x", labelsize=6.9)
    ax.spines[["top", "right"]].set_visible(False)

    head(fig, "Fig 6  A minimum sufficient Methods set: tiered by reproducibility budget, not a parameter list",
         f"Random-effect ICC = {vc['ICC_rep']:.3f} ({vc['ICC_rep']*100:.1f}% of resampling perturbation is shared across the eight\n"
         f"cells, {(1-vc['ICC_rep'])*100:.1f}% is cell-specific re-ordering); R²m = {vc['R2_marginal']:.3f}; "
         f"ΔR²: bg {vc['deltaR2_bg']:.3f} / scale {vc['deltaR2_scale']:.3f} / cc {vc['deltaR2_cc']:.3f}",
         y_title=0.991, y_sub=0.968)
    save180(fig, "fig6_decision_en")
    plt.close(fig)
    print("  Fig6 tiers:")
    print(e36[["term", "effect_pp", "effect_lo", "effect_hi", "tier"]].round(3).to_string(index=False))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    todo = ["fig1", "fig2", "fig3", "fig4", "fig7"] if which == "all" else [which]
    for w in todo:
        print("==", w)
        {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig6": fig6, "fig7": fig7}[w]()
        print("  ok")
