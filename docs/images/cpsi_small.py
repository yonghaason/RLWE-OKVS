import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

import libfont; libfont.use(7.0)
COL = {"hash": ("#e6e6e6", "#555555"), "opprf": ("#d6e4f5", "#2b6cb0"), "eq": ("#d9efd9", "#2f855a"),
       "perm": ("#fde3c8", "#c05621")}
STD = {"hash": "hashing", "opprf": "OPPRF", "eq": "eq. test", "perm": "perm."}
NEW = "#c53030"
W, Hh, GAP, X0, PITCH = 1.0, 0.36, 0.12, 1.75, 0.52

# (label, steps, name in the work, name is new)
ROWS = [
    ("circuit-PSI", ["hash", "opprf", "eq"], "circuit-PSI", 0),
    ("[CSSW24]", ["hash", "opprf", "eq", "perm"], "circuit-PSI + perm.", 0),
    ("[JSZG24]", ["hash", "opprf", "eq", "perm"], "bECRG", 1),
    ("[TBZ+25]", ["hash", "opprf", "perm", "eq"], "pnMCRG", 1),
    ("[HWY+26] Low", ["hash", "opprf", "eq", "perm"], "ssPMT-low", 1),
    ("[WCS+26]", ["hash", "opprf", "eq", "perm"], "pSEQT, pbssPMT", 1),
]
n = len(ROWS)
XN = X0 + 4 * (W + GAP) + 0.1
fig, ax = plt.subplots(figsize=(3.35, 1.55))
ax.set_xlim(0, XN + 2.0); ax.set_ylim(-0.1, n * PITCH + 0.3); ax.axis("off")
ytop = n * PITCH + 0.1
ax.text(X0 + 2 * (W + GAP) - GAP / 2, ytop, "steps", ha="center", va="center", fontsize=6.2, fontweight="bold")
ax.text(XN, ytop, "presented as", ha="left", va="center", fontsize=6.2, fontweight="bold")
for r, (paper, comps, name, new) in enumerate(ROWS):
    y = (n - 1 - r) * PITCH
    ax.text(X0 - 0.15, y + Hh / 2, paper, ha="right", va="center", fontsize=6.4, fontweight="bold")
    for i, key in enumerate(comps):
        x = X0 + i * (W + GAP); fc, ec = COL[key]
        ax.add_patch(FancyBboxPatch((x, y), W, Hh, boxstyle="round,pad=0,rounding_size=0.05", fc=fc, ec=ec, lw=0.7))
        ax.text(x + W / 2, y + Hh / 2, STD[key], ha="center", va="center", fontsize=5.8)
    ax.text(XN, y + Hh / 2, name, ha="left", va="center", fontsize=6.2, color=NEW if new else "#000000",
            fontweight="bold" if new else "normal")
ax.plot([0.0, XN + 2.0], [(n - 1) * PITCH - (PITCH - Hh) / 2] * 2, color="#999999", lw=0.5)
fig.savefig(sys.argv[1], bbox_inches="tight", pad_inches=0.02, dpi=300)
