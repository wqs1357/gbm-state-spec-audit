# -*- coding: utf-8 -*-
"""
BIB graphical abstract (final).
Spec: 5:2 aspect, 127 x 50 mm, landscape, Arial 12-16 pt, no caption.
Outputs: editable PDF + EPS + TIF (600 dpi, LZW-free) + PNG (600 dpi source).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image

MM = 25.4
W, H = 127 / MM, 50 / MM
plt.rcParams.update({"font.family": "Arial", "font.size": 12})

NAVY = "#10243A"
BLUE = "#1B4F72"
ORANGE = "#C05621"
RED = "#9B2D20"
GREEN = "#3B5323"
GREY = "#43566B"
INK = "#22303C"
BORDER = "#BCC9D6"

fig = plt.figure(figsize=(W, H), dpi=600)
fig.patch.set_facecolor("white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 127)
ax.set_ylim(0, 50)
ax.axis("off")

# ---- title ----
ax.text(63.5, 46.3, "One sentence, eight defensible specifications",
        ha="center", va="center", fontsize=14.5, fontweight="bold", color=NAVY)
ax.text(63.5, 41.7, "single-cell state classification  \u2192  drug connectivity",
        ha="center", va="center", fontsize=11.5, color=GREY)

# ---- left: bar chart (manual mm geometry) ----
X0, SC = 44.0, 0.6          # bar area x = 44..80 mm maps to 0..60 pp
bars = [
    ("1 SCT step",          55.43, RED),
    ("4 scoring methods",   38.25, ORANGE),
    ("8 LogNorm runs",      7.58, BLUE),
]
yC = [31, 24, 17]
BH = 4.0
ax.text(X0, 36.8, "Composition shift", ha="left", va="center",
        fontsize=12.5, fontweight="bold", color=NAVY)

for (label, v, c), yc in zip(bars, yC):
    L = v * SC
    ax.add_patch(Rectangle((X0, yc - BH / 2), L, BH, facecolor=c, edgecolor="none"))
    ax.text(X0 - 1.2, yc, label, ha="right", va="center", fontsize=12, color=INK)
    if v > 20:
        ax.text(X0 + L - 1.0, yc, f"{v:.2f} pp", ha="right", va="center",
                fontsize=12, fontweight="bold", color="white")
    else:
        ax.text(X0 + L + 1.0, yc, f"{v:.2f} pp", ha="left", va="center",
                fontsize=12, fontweight="bold", color=INK)

# baseline + scale
ax.plot([X0, X0 + 60 * SC], [13.2, 13.2], color=BORDER, lw=1.0)
ax.text(X0, 11.2, "0", ha="center", va="center", fontsize=10.5, color=GREY)
ax.text(X0 + 60 * SC, 11.2, "60 pp", ha="center", va="center", fontsize=10.5, color=GREY)

# ---- right: consequence ----
RX = 84.0
ax.text(RX, 32.5, "2 pp  \u2248  36%", ha="left", va="center",
        fontsize=16, fontweight="bold", color=NAVY)
ax.text(RX, 27.5, "of the drug signal", ha="left", va="center",
        fontsize=12, color=GREY)
ax.text(RX, 22.5, "one step  >  8 runs", ha="left", va="center",
        fontsize=12, color=RED)

# ---- footer ----
ax.add_patch(Rectangle((3.5, 2.2), 120.0, 5.8, facecolor=NAVY, edgecolor="none"))
ax.text(63.5, 5.1, "Report spec \u00b7 offset \u00b7 range  \u2014  tiers A / B / C / S",
        ha="center", va="center", fontsize=12.5, color="white")

OUT = "D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/figures_v2/ga_127x50_v3"
fig.savefig(f"{OUT}.png", dpi=600)
print("png ok")
fig.savefig(f"{OUT}.eps", format="eps")
print("eps ok")
fig.savefig(f"{OUT}.pdf", format="pdf")
print("pdf ok")
im = Image.open(f"{OUT}.png").convert("RGB")
im.save(f"{OUT}.tif", dpi=(600, 600), compression="raw")
print("tif ok", im.size, round(im.size[0] / 600 * MM, 2), "x", round(im.size[1] / 600 * MM, 2), "mm")
im.resize((1200, int(1200 * im.size[1] / im.size[0])), Image.LANCZOS).save("D:/王青松/经济学硕士/统计学/线性模型/课题论文/analysis/figures_v2/_ga_v3_prev.png")
print("done")
