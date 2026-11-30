# -*- coding: utf-8 -*-
"""补充图 S2（原 Fig 3c 模式平面）与 S3（原 Fig 4c 三锚点），90 mm 单栏。"""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = os.path.join("repro")
MM = 25.4


def save90(fig, name):
    fig.savefig(os.path.join("figures_v2", name + "_90mm.png"), dpi=450)
    fig.savefig(os.path.join("figures_v2", name + "_90mm.eps"), format="eps")
    print("  ->", name, "90mm")


plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans"})


def figS2():
    z17 = pd.read_csv(os.path.join(R, "tbl_Z17_margin_summary.csv"))
    fig = plt.figure(figsize=(90 / MM, 70 / MM))
    ax = fig.add_axes([0.135, 0.155, 0.845, 0.760])
    ax.plot([0, 40], [0, 40], ls=":", c="grey", lw=1.0)
    offc = {"AUCell": (8, -12), "ssGSEA": (8, 8), "GSVA": (-9, -8)}
    hac = {"AUCell": "left", "ssGSEA": "left", "GSVA": "right"}
    for _, r in z17.iterrows():
        m = r["method"]
        c = {"AUCell": "#4C78A8", "ssGSEA": "#F58518", "GSVA": "#E45756"}[m]
        xv, yv = r["flip_at_high_margin"] * 100, r["flip_at_low_margin"] * 100
        ax.scatter(xv, yv, s=36 + 150 * r["flip_rate"], c=c, alpha=0.75, edgecolor="k", lw=0.4, zorder=3)
        ax.annotate(f"{m} (ρ={r['spearman']:+.2f})", (xv, yv), xytext=offc[m], ha=hac[m],
                    textcoords="offset points", fontsize=6.3)
    ax.set_xlabel("Flip rate, most-stable decile (%)", fontsize=6.5)
    ax.set_ylabel("Flip rate, most-marginal decile (%)", fontsize=6.5)
    ax.set_xlim(-3, 44); ax.set_ylim(-4, 72)
    ax.text(1.0, 66, "above the diagonal: flips confined\nto the boundary (mode I)", fontsize=6.0, color="#555",
            va="top")
    ax.text(43, 4, "near the diagonal, high\noverall flip (mode II)", fontsize=6.0, color="#B22222",
            ha="right", va="bottom")
    ax.tick_params(labelsize=6.0, length=2, width=0.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Marker area ∝ overall flip rate",
                 fontsize=6.3, loc="left", pad=3)
    save90(fig, "figS2_modes")
    plt.close(fig)


def figS3():
    z46 = pd.read_csv(os.path.join(R, "tbl_Z46_threshold_provenance.csv"))
    rep_noise = 0.046
    sd_med = float(z46[z46["item"] == "SD 中位"].iloc[0]["value"])
    p30 = float(z46[z46["item"] == "吃掉 |C| 30% 所需 pp"].iloc[0]["value"])
    p50 = float(z46[z46["item"] == "吃掉 |C| 50% 所需 pp"].iloc[0]["value"])
    anchors = [(rep_noise, "replicate noise (run)", "#8C8C8C"),
               (sd_med, "sampling SD, median", "#4C78A8"),
               (p30, "eats 30% of |C|", "#F2A93B"),
               (2.0, "the 2 pp line", "#B22222"),
               (p50, "eats 50% of |C|", "#E45756")]
    fig = plt.figure(figsize=(90 / MM, 62 / MM))
    ax = fig.add_axes([0.320, 0.175, 0.665, 0.720])
    yc = np.arange(len(anchors))[::-1]
    dx = [0.18, 0.17, 0.19, 0.20, 0.22]
    ax.axvline(2.0, ls="--", c="#B22222", lw=1.0, zorder=1)
    for i, (xv, lab, c) in enumerate(anchors):
        ax.hlines(yc[i], 0, xv, color=c, lw=1.8, zorder=2)
        ax.scatter([xv], [yc[i]], s=42, c=c, edgecolor="k", lw=0.35, zorder=3)
        ax.text(xv + dx[i], yc[i], f"{xv:.2f}", va="center", fontsize=6.3, color=c,
                bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none", alpha=0.92))
    ax.set_yticks(yc); ax.set_yticklabels([a[1] for a in anchors], fontsize=6.2)
    ax.set_xlim(-0.14, 3.9); ax.set_ylim(-0.58, 4.60)
    ax.set_xlabel("Equivalent composition displacement (pp)", fontsize=6.5)
    ax.tick_params(labelsize=6.0, length=2, width=0.5)
    ax.spines[["top", "right"]].set_visible(False)
    save90(fig, "figS3_yardsticks")
    plt.close(fig)


if __name__ == "__main__":
    figS2(); figS3()
