# Appendix figure: the computation of one windowed output ciphertext.
# Top: the matrix M_s (two stacked layers, B blocks of size N x N) and the encoding p; only
# the H x H blocks inside the window are nonzero. Then the product restricted to the blocks
# of the window, and the homomorphic computation for the diagonals with r = 0.
# Usage: python3 homdecode_rows.py [preview.png]   (writes homdecode_rows.pdf next to this file)
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Arc

import libfont; libfont.use(8.0)
BLUE, RED = "#2b6cb0", "#c53030"
LBLUE, LRED, GREY, LGREY, WIN = "#dbe8f6", "#f8dcd9", "#cfcfcf", "#f3f3f3", "#fff6d6"
EDGE, NOTE, THIN = "#2a2a2a", "#555555", "#b5b5b5"
LW = 0.6

# Drawn at the column width (241 pt) and included unscaled: the font sizes are the printed sizes.
X0, X1, Y0, Y1 = 0.0, 8.75, 0.0, 9.15
WIDTH = 241 / 72
fig = plt.figure(figsize=(WIDTH, WIDTH * (Y1 - Y0) / (X1 - X0)))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect("equal"); ax.axis("off")

def t(x, y, s, fs=9, **kw):
    ax.text(x, y, s, ha=kw.pop("ha", "center"), va=kw.pop("va", "center"), fontsize=fs, **kw)

CELLS = ["0", "1", "2", "3", None, "B-1"]
WINDOW = range(2, 8)                  # the columns of H x H blocks inside the window (blocks 1 to 3)
ALIVE = [1, 2, 3]                     # the N x N blocks that meet the window
used = lambda j, c: (2 * j + c) in WINDOW

def block(x, y, s, j, bg=False, outline=True):
    """Block A_j: one diagonal in each H x H block inside the window.
    Blue: input and output in the same row of slots. Red: in different rows."""
    h = s / 2
    for c in (0, 1):
        if not used(j, c):
            continue
        if bg:
            ax.add_patch(Rectangle((x + c * h, y), h, s, fc=WIN, ec="none"))
        m = 0.16 * h
        for top in (True, False):
            col = BLUE if (c == 0) == top else RED
            yy = y + h if top else y
            ax.plot([x + c * h + m, x + (c + 1) * h - m], [yy + h - m, yy + m],
                    color=col, lw=0.9, solid_capstyle="round")
    ax.plot([x + h, x + h], [y, y + s], color=THIN, lw=0.4)
    ax.plot([x, x + s], [y + h, y + h], color=THIN if outline else EDGE, lw=0.4 if outline else LW)
    if outline:
        ax.add_patch(Rectangle((x, y), s, s, fc="none", ec=EDGE, lw=LW))

def bar(xc, y, hgt, fills, ec, w=0.2):
    """A vector of N slots as a column with its two rows of H slots; fills = (upper, lower)."""
    for k, fc in enumerate(fills):
        ax.add_patch(Rectangle((xc - w / 2, y + (1 - k) * hgt / 2), w, hgt / 2, fc=fc, ec="none"))
    ax.add_patch(Rectangle((xc - w / 2, y), w, hgt, fc="none", ec=ec, lw=LW))
    ax.plot([xc - w / 2, xc + w / 2], [y + hgt / 2, y + hgt / 2], color=ec, lw=0.4)

def paren(x, y, hgt, left):
    ax.add_patch(Arc((x + (0.22 if left else -0.22), y + hgt / 2), 0.55, hgt + 0.5,
                     theta1=115 if left else -65, theta2=245 if left else 65, color=EDGE, lw=0.7))

# top: the matrix with its window, and the encoding
S = 1.0
x1, y1 = 1.55, 7.25
PH = 0.26
yp = y1 - 0.55
for j, n in enumerate(CELLS):
    x = x1 + j * S
    if n is None:
        t(x + S / 2, y1 + 0.75 * S, r"$\cdots$"); t(x + S / 2, y1 + 0.25 * S, r"$\cdots$")
        t(x + S / 2, yp + PH / 2, r"$\cdots$")
        continue
    block(x, y1, S, j, bg=True)
    t(x + S / 2, y1 + S + 0.2, r"$A_{%s}$" % n, 8)
    for c in (0, 1):
        ax.add_patch(Rectangle((x + c * S / 2, yp), S / 2, PH, fc=GREY if used(j, c) else LGREY, ec="none"))
    ax.add_patch(Rectangle((x, yp), S, PH, fc="none", ec=EDGE, lw=LW))
    t(x + S / 2, yp - 0.24, r"$\boldsymbol{p}_{%s}$" % n, 8)
W = len(CELLS) * S
ax.plot([x1, x1 + W], [y1 + S / 2, y1 + S / 2], color=EDGE, lw=LW)
ax.add_patch(Rectangle((x1, y1), W, S, fc="none", ec=EDGE, lw=LW))
ax.add_patch(Rectangle((x1, yp), W, PH, fc="none", ec=EDGE, lw=LW))
wx0, wx1, yb = x1 + WINDOW[0] * S / 2, x1 + (WINDOW[-1] + 1) * S / 2, y1 + S + 0.45
ax.plot([wx0, wx0, wx1, wx1], [yb - 0.07, yb, yb, yb - 0.07], color=NOTE, lw=0.5)
t((wx0 + wx1) / 2, yb + 0.17, "window", 7, color=NOTE)
for k in (0, 1):
    t(x1 - 0.1, y1 + S * (0.75 - 0.5 * k), "layer", 7, ha="right", color=NOTE)
t(0.32, y1 + S / 2, r"$\widetilde{\boldsymbol{M}}_s$", 9)
t(0.32, yp + PH / 2, r"$\boldsymbol{p}$", 9)

# the product, restricted to the blocks of the window
COL = [2.75, 4.95, 7.15]              # one column per block of the window
PLUS = [3.85, 6.05]
BS = 1.1
y2 = 4.6
t(1.7, y2 + BS / 2, r"$\widetilde{\boldsymbol{M}}_s\,\boldsymbol{p}\;=$", 9, ha="right")
for c, j in zip(COL, ALIVE):
    block(c - 0.85, y2, BS, j)
    bar(c + 0.55, y2, BS, [GREY if used(j, k) else LGREY for k in (0, 1)], EDGE)
    t(c - 0.3, y2 - 0.27, r"$A_{%d}$" % j, 8)
    t(c + 0.6, y2 - 0.27, r"$\boldsymbol{p}_{%d}$" % j, 8)
for x in PLUS:
    t(x, y2 + BS / 2, "$+$")

# the homomorphic computation for r = 0
def products(y, fc, ec, c01):
    for c, j in zip(COL, ALIVE):
        bar(c - 0.5, y, BS, [fc if used(j, k) else "white" for k in (0, 1)], ec)
        t(c, y + BS / 2, r"$\odot$", 8)
        bar(c + 0.5, y, BS, ["white", "white"], EDGE)
        t(c - 0.62, y - 0.27, r"$\boldsymbol{d}_{%d,0,%d}$" % (j, c01), 7, color=ec)
        t(c + 0.56, y - 0.27, r"$C_{%d}$" % j, 8)
    for x in PLUS:
        t(x, y + BS / 2, "$+$")
    paren(1.85, y, BS, True); paren(8.2, y, BS, False)

y3, y4 = 2.5, 0.45
t(1.65, y3 + BS / 2, r"$C^*_s\;=$", 9, ha="right")
products(y3, LBLUE, BLUE, 0)
t(1.65, y4 + BS / 2, r"$+\;\;\sigma$", 9, ha="right")
t(0.85, y4 + BS / 2 - 0.48, "row swap", 7, color=NOTE)
products(y4, LRED, RED, 1)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "homdecode_rows.pdf")
fig.savefig(out)
if len(sys.argv) > 1:
    fig.savefig(sys.argv[1], dpi=300)
