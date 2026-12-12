"""Figure for Section 5.1: wrap-around of a spaced band.

usage: python3 rsb_wrap.py out.pdf
(a) two separate rows of the spaced matrix: a band without a wrap and a band
    with a wrap; a short arrow goes from the position of the starting entry to
    the entry after the wrap;
(b) a diagonalized matrix (independent of (a)) whose four starting entries run
    down the main diagonal of block 2; only the entries after the wrap leave the
    main diagonals, and dashed circles mark the positions of the starting entries
    on the main diagonal of block 0.
H = 4, m = 16, w = 3; blocks and positions count from 0. Colours as in
seq_matrices.py: the starting entry is red, the other entries are blue, and the
entries after the wrap are light blue.
"""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

out = sys.argv[1]
H, B, W = 4, 4, 3
M = H * B
rows_a = [(0, 2), (2, 1)]                                # (starting block, position), from the top
# All four starting entries are drawn in block 2. (A real RB row at position H-1 does not
# start there, since its band would end after column m; the figure ignores this detail.)
rows_b = [(2, 0), (2, 1), (2, 2), (2, 3)]
assert all(t * B + g <= M - W for g, t in rows_a)
START = '#e3262b'; BAND = '#4f93d6'; WRAP = '#b5d0ee'; EDGE = '#5d6b7a'; TXT = '#333333'; GRID = '#c5cdd5'; CELL = '#e9edf1'; DIAG = '#8f9aa6'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 6})

U = 7.0                                                  # one cell in points
XMAX, YMAX = 34.4, 13.0
fig = plt.figure(figsize=(XMAX * U / 72, YMAX * U / 72))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX); ax.set_aspect('equal'); ax.axis('off')
X0, PITCH = 4.0, 1.9
YB = 1.4                                                 # bottom of the matrix of (b)
YA = YB + H + 2.9                                        # bottom of the lowest row of (a)
XL = X0 + M + 1.0                                        # legend


def text(x, y, s, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center'); kw.setdefault('color', TXT)
    ax.text(x, y, s, **kw)


def entries(g, t):
    """(column, entry index, wrapped) for the band of the row (g, t)."""
    for j in range(W):
        blk, wrap = (g + j) % B, (g + j) // B
        yield blk * H + t + wrap, j, wrap > 0


def colour(j, wrapped):
    return START if j == 0 else (WRAP if wrapped else BAND)


def blocks(y):
    for g in range(B):
        text(X0 + g * H + H / 2, y, str(g), fontsize=5)
    text(X0 - 0.6, y, 'block', ha='right', fontsize=5)


# ---------------------------------------------------------------- (a) separate rows
for i, (g, t) in enumerate(rows_a):
    y = YA + (len(rows_a) - 1 - i) * PITCH
    for k in range(1, M):
        ax.plot([X0 + k, X0 + k], [y, y + 1], color=(GRID if k % H == 0 else CELL), lw=(0.6 if k % H == 0 else 0.4), zorder=1)
    ax.add_patch(Rectangle((X0, y), M, 1, fc='none', ec=EDGE, lw=0.6, zorder=4))
    wraps = False
    for col, j, wrapped in entries(g, t):
        x = X0 + col + 0.5
        if wrapped:
            wraps = True
            # the position of the starting entry, and a short arrow from it to the shifted entry
            ax.add_patch(Circle((x - 1, y + 0.5), 0.33, fc='white', ec=EDGE, lw=0.5, ls=(0, (1.2, 1.0)), zorder=3))
            ax.add_patch(FancyArrowPatch((x - 1, y + 0.9), (x, y + 0.9), connectionstyle='arc3,rad=-0.9',
                                         arrowstyle='-|>', mutation_scale=3.5, lw=0.6, color=EDGE, zorder=5))
        ax.add_patch(Circle((x, y + 0.5), 0.36, fc=colour(j, wrapped), ec='none', zorder=3))
    text(X0 - 0.6, y + 0.5, 'wrap' if wraps else 'no wrap', ha='right', fontsize=5.5)
blocks(YA - 0.7)
text(X0, YA + (len(rows_a) - 1) * PITCH + 1.75, '(a) Rows of the spaced matrix', ha='left', fontweight='bold')

# ---------------------------------------------------------------- (b) a diagonalized matrix
for k in range(1, M):
    if k % H:
        ax.plot([X0 + k, X0 + k], [YB, YB + H], color=CELL, lw=0.4, zorder=1)
for k in range(1, H):
    ax.plot([X0, X0 + M], [YB + k, YB + k], color=CELL, lw=0.4, zorder=1)
for g in range(B):
    ax.plot([X0 + g * H, X0 + g * H + H], [YB + H, YB], color=DIAG, lw=0.5, ls=(0, (2, 1.6)), zorder=2)
    if g:
        ax.plot([X0 + g * H, X0 + g * H], [YB, YB + H], color=GRID, lw=0.6, zorder=2)
ax.add_patch(Rectangle((X0, YB), M, H, fc='none', ec=EDGE, lw=0.6, zorder=4))
for g, t in rows_b:
    for col, j, wrapped in entries(g, t):
        if wrapped:
            # the position of the starting entry, which lies on the main diagonal of the block
            ax.add_patch(Circle((X0 + col - 0.5, YB + H - t - 0.5), 0.33, fc='white', ec=EDGE, lw=0.5, ls=(0, (1.2, 1.0)), zorder=3))
        ax.add_patch(Circle((X0 + col + 0.5, YB + H - t - 0.5), 0.36, fc=colour(j, wrapped), ec='none', zorder=3))
blocks(YB - 0.7)
text(X0, YB + H + 0.75, '(b) After diagonalization', ha='left', fontweight='bold')

# ---------------------------------------------------------------- legend
yl = YA + (len(rows_a) - 1) * PITCH + 0.5
for fc, lab in ((START, 'starting entry of a band'), (BAND, 'band entry'), (WRAP, 'entry after the wrap')):
    ax.add_patch(Circle((XL + 0.5, yl), 0.36, fc=fc, ec='none'))
    text(XL + 1.5, yl, lab, ha='left', fontsize=5.5)
    yl -= 1.3
ax.add_patch(Circle((XL + 0.5, yl), 0.33, fc='white', ec=EDGE, lw=0.5, ls=(0, (1.2, 1.0))))
text(XL + 1.5, yl, 'position of the starting entry', ha='left', fontsize=5.5)
fig.savefig(out)
