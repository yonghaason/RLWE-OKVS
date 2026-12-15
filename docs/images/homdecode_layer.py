# Figure for Section 5.3: one windowed layer (H x m) and the encoding p in blocks of H entries.
# The layer has one diagonal in each H x H block that its rows involve, so the product with p
# is a sum of slot-wise products. The two rows of slots of BGV are not shown here.
# Usage: python3 homdecode_layer.py [preview.png]   (writes homdecode_layer.pdf next to this file)
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import libfont; libfont.use(8.0)
BLUE = "#2b6cb0"
GREY, LGREY, WIN = "#cfcfcf", "#f3f3f3", "#fff6d6"
EDGE, NOTE = "#2a2a2a", "#555555"
LW = 0.6

# Drawn at the column width (241 pt) and included unscaled: the font sizes are the printed sizes.
X0, X1, Y0, Y1 = 0.0, 8.75, 0.0, 3.5
WIDTH = 241 / 72
fig = plt.figure(figsize=(WIDTH, WIDTH * (Y1 - Y0) / (X1 - X0)))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect("equal"); ax.axis("off")

def t(x, y, s, fs=9, **kw):
    ax.text(x, y, s, ha=kw.pop("ha", "center"), va=kw.pop("va", "center"), fontsize=fs, **kw)

S = 0.9                               # an H x H block
x1, y1 = 1.2, 1.75
cells = ["0", "1", "2", "3", "4", None, "b-1"]
USED = (1, 2, 3)                      # the blocks that the rows of the layer involve
PH = 0.26
yp = y1 - 0.5

ax.add_patch(Rectangle((x1 + USED[0] * S, y1), len(USED) * S, S, fc=WIN, ec="none"))
for j, n in enumerate(cells):
    x = x1 + j * S
    if n is None:
        t(x + S / 2, y1 + S / 2, r"$\cdots$"); t(x + S / 2, yp + PH / 2, r"$\cdots$")
        continue
    ax.add_patch(Rectangle((x, y1), S, S, fc="none", ec=EDGE, lw=LW))
    if j in USED:
        m = 0.14 * S
        ax.plot([x + m, x + S - m], [y1 + S - m, y1 + m], color=BLUE, lw=1.0, solid_capstyle="round")
        t(x + S / 2, y1 + S + 0.2, r"$\boldsymbol{d}_{%s}$" % n, 8, color=BLUE)
    ax.add_patch(Rectangle((x, yp), S, PH, fc=GREY if j in USED else LGREY, ec=EDGE, lw=LW))
    t(x + S / 2, yp - 0.24, r"$\boldsymbol{p}_{%s}$" % n, 8)
W = len(cells) * S
ax.add_patch(Rectangle((x1, y1), W, S, fc="none", ec=EDGE, lw=LW))
ax.add_patch(Rectangle((x1, yp), W, PH, fc="none", ec=EDGE, lw=LW))
# bracket over the involved blocks
bx0, bx1, yb = x1 + USED[0] * S, x1 + (USED[-1] + 1) * S, y1 + S + 0.46
ax.plot([bx0, bx0, bx1, bx1], [yb - 0.07, yb, yb, yb - 0.07], color=NOTE, lw=0.5)
t((bx0 + bx1) / 2, yb + 0.19, r"at most $w+\zeta-1$ blocks", 7, color=NOTE)
# labels
t(x1 - 0.12, y1 + S / 2, r"$\boldsymbol{M}_\ell$", 9, ha="right")
t(x1 - 0.12, yp + PH / 2, r"$\boldsymbol{p}$", 9, ha="right")
t(x1 + W + 0.1, y1 + S / 2, "$H$ rows", 7, ha="left", color=NOTE)
t(x1 + S / 2, y1 + S + 0.2, "$H$ columns", 7, color=NOTE)
# the product
t(x1 + W / 2, 0.27,
  r"$\boldsymbol{M}_\ell\,\boldsymbol{p}\;=\;\boldsymbol{d}_1\odot\boldsymbol{p}_1+\boldsymbol{d}_2\odot\boldsymbol{p}_2+\boldsymbol{d}_3\odot\boldsymbol{p}_3$", 9)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "homdecode_layer.pdf")
fig.savefig(out)
if len(sys.argv) > 1:
    fig.savefig(sys.argv[1], dpi=300)
