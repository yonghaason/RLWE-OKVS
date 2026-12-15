# Figure for Section 5.3: the matrix M_s of one windowed output ciphertext and the encoding p.
# M_s stacks two layers (H rows each) and consists of B blocks of size N x N, each of two
# columns of H x H blocks. Only the H x H blocks inside the window are nonzero. The colours
# are those of the appendix figure homdecode_rows.pdf.
# Usage: python3 homdecode_matrix.py [preview.png]   (writes homdecode_matrix.pdf next to this file)
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import libfont; libfont.use(8.0)
BLUE, RED = "#2b6cb0", "#c53030"
GREY, LGREY, WIN = "#cfcfcf", "#f3f3f3", "#fff6d6"
EDGE, NOTE, THIN = "#2a2a2a", "#555555", "#b5b5b5"
LW = 0.6

# Drawn at the column width (241 pt) and included unscaled: the font sizes are the printed sizes.
X0, X1, Y0, Y1 = 0.0, 8.75, 0.0, 3.3
WIDTH = 241 / 72
fig = plt.figure(figsize=(WIDTH, WIDTH * (Y1 - Y0) / (X1 - X0)))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect("equal"); ax.axis("off")

def t(x, y, s, fs=9, **kw):
    ax.text(x, y, s, ha=kw.pop("ha", "center"), va=kw.pop("va", "center"), fontsize=fs, **kw)

S = 1.0                       # an N x N block; an H x H block has side S/2
h = S / 2
x1, y1 = 1.55, 1.42
cells = ["0", "1", "2", "3", None, "B-1"]
WINDOW = range(3, 8)          # the H-columns inside the window (block 1 right half to block 3)
PH = 0.26
yp = y1 - 0.55

def diag(x, y, color):
    m = 0.16 * h
    ax.plot([x + m, x + h - m], [y + h - m, y + m], color=color, lw=0.9, solid_capstyle="round")

# window background
wx0, wx1 = x1 + WINDOW[0] * h, x1 + (WINDOW[-1] + 1) * h
ax.add_patch(Rectangle((wx0, y1), wx1 - wx0, S, fc=WIN, ec="none"))
for j, n in enumerate(cells):
    x = x1 + j * S
    if n is None:
        t(x + h, y1 + 0.75 * S, r"$\cdots$"); t(x + h, y1 + 0.25 * S, r"$\cdots$")
        t(x + h, yp + PH / 2, r"$\cdots$")
        continue
    ax.plot([x + h, x + h], [y1, y1 + S], color=THIN, lw=0.4)
    ax.add_patch(Rectangle((x, y1), S, S, fc="none", ec=EDGE, lw=LW))
    t(x + h, y1 + S + 0.2, r"$A_{%s}$" % n, 8)
    for c in (0, 1):                       # the two columns of H x H blocks
        used = (2 * j + c) in WINDOW
        if used:
            diag(x + c * h, y1 + h, BLUE if c == 0 else RED)      # upper layer
            diag(x + c * h, y1, RED if c == 0 else BLUE)          # lower layer
        ax.add_patch(Rectangle((x + c * h, yp), h, PH, fc=GREY if used else LGREY, ec="none"))
    ax.add_patch(Rectangle((x, yp), S, PH, fc="none", ec=EDGE, lw=LW))
    t(x + h, yp - 0.24, r"$C_{%s}$" % n, 8)
W = len(cells) * S
ax.plot([x1, x1 + W], [y1 + h, y1 + h], color=EDGE, lw=LW)
ax.add_patch(Rectangle((x1, y1), W, S, fc="none", ec=EDGE, lw=LW))
ax.add_patch(Rectangle((x1, yp), W, PH, fc="none", ec=EDGE, lw=LW))
# window bracket
yb = y1 + S + 0.45
ax.plot([wx0, wx0, wx1, wx1], [yb - 0.07, yb, yb, yb - 0.07], color=NOTE, lw=0.5)
t((wx0 + wx1) / 2, yb + 0.17, "window", 7, color=NOTE)
# labels
for k in (0, 1):
    yy = y1 + S * (0.75 - 0.5 * k)
    t(x1 - 0.1, yy, "layer", 7, ha="right", color=NOTE)
    t(x1 + W + 0.1, yy, "$H$ rows", 7, ha="left", color=NOTE)
t(0.32, y1 + h, r"$\boldsymbol{M}_s$", 9)
t(0.32, yp + PH / 2, r"$\boldsymbol{p}$", 9)
# legend
yl = 0.2
ax.plot([x1, x1 + 0.3], [yl, yl], color=BLUE, lw=0.9)
t(x1 + 0.38, yl, "same row of slots", 7, ha="left", color=NOTE)
ax.plot([x1 + 3.05, x1 + 3.35], [yl, yl], color=RED, lw=0.9)
t(x1 + 3.43, yl, "other row of slots", 7, ha="left", color=NOTE)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "homdecode_matrix.pdf")
fig.savefig(out)
if len(sys.argv) > 1:
    fig.savefig(sys.argv[1], dpi=300)
