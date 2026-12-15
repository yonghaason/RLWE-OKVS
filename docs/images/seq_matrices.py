"""Figure for Section 5.2: sequencing as balls-into-bins, with the matrices drawn.

usage: python3 seq_matrices.py out.pdf
Toy instance: n = 12 rows, m = 24 columns, H = 4, b = m/H = 6 blocks, band width w = 3.
A row is (g, tau): starting block g and within-block slot tau of the spaced matrix.
"""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

out = sys.argv[1]
H, B, W = 4, 6, 3
M = H * B
rows = [(0, 0), (1, 0), (4, 0), (2, 1), (5, 1), (0, 2), (3, 2), (3, 2), (3, 2), (5, 2), (1, 3), (2, 3)]
# an RB row starts at an original column a <= m - w, where a = tau * b + g
assert all(t * B + g <= M - W for g, t in rows)

START = '#e3262b'; BAND = '#4f93d6'; WRAP = '#b5d0ee'; MOVED = '#e08a1e'; DOT = '#4a5866'; ACC = '#b5581a'; EDGE = '#5d6b7a'; TXT = '#333333'
GRID = '#c5cdd5'; BALL = '#c9d3dc'; ST1 = '#e9edf1'; ST2 = '#f6f8fa'; WIN = '#e4e4e0'; OVF = '#f6dcc4'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 6.5})


def band(g, t):
    """Entries of the band of row (g, t): (column, wrapped, is the starting entry)."""
    cells = []
    for j in range(W):
        blk, wrap = (g + j) % B, (g + j) // B
        assert t + wrap < H
        cells.append((blk * H + t + wrap, wrap > 0, j == 0))
    return cells


# ------------------------------------------------------------------ layout (unit = one matrix cell)
XMAX = 142.0
PITCH = 5.4                      # vertical pitch of a layer in panels (b)-(d)
NL = 6
BH = NL * PITCH + 1.0            # height of the bins of panels (b)-(d)
Y_B = 7.0                        # bottom of the bins of panels (b)-(d)
Y_T = Y_B + BH + 12.5            # bottom of the m x m matrices of panel (a)
YMAX = Y_T + M + 8.0
fig = plt.figure(figsize=(7.0, 7.0 * YMAX / XMAX))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX); ax.set_aspect('equal'); ax.axis('off')


def matrix(x0, y0, nrow, placed, window=None, bg=None, rowstep=0):
    """Draw an nrow x m matrix with its top-left corner at (x0, y0 + nrow).

    placed: list of (row index, (g, tau), moved) ; window: set of blocks to shade."""
    if bg:
        ax.add_patch(Rectangle((x0, y0), M, nrow, fc=bg, ec='none', zorder=1))
    if window:
        for g in window:
            ax.add_patch(Rectangle((x0 + g * H, y0), H, nrow, fc=WIN, ec='none', zorder=1.5))
    for k in range(1, B):
        ax.plot([x0 + k * H, x0 + k * H], [y0, y0 + nrow], color=GRID, lw=0.4, zorder=2)
    if rowstep:
        for k in range(rowstep, nrow, rowstep):
            ax.plot([x0, x0 + M], [y0 + k, y0 + k], color=GRID, lw=(0.3 if rowstep == 1 else 0.4), zorder=2)
    for r, (g, t), moved in placed:
        for col, wrapped, first in band(g, t):
            fc = START if first else (MOVED if moved else (WRAP if wrapped else BAND))
            ax.add_patch(Circle((x0 + col + 0.5, y0 + nrow - r - 0.5), 0.43, fc=fc, ec='none', zorder=3))
    ax.add_patch(Rectangle((x0, y0), M, nrow, fc='none', ec=EDGE, lw=0.6, zorder=4))


def text(x, y, s, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center'); kw.setdefault('color', TXT)
    ax.text(x, y, s, **kw)


# ------------------------------------------------------------------ input matrix and panel (a)
order = [6, 0, 10, 4, 7, 2, 11, 5, 8, 1, 9, 3]          # arbitrary order of the keys
X_IN = 9.0
Y_IN = Y_T + M - len(rows)
matrix(X_IN, Y_IN, len(rows), [(i, rows[k], False) for i, k in enumerate(order)], rowstep=1)
text(X_IN + M / 2, Y_T + M + 5.6, r'Rows of $\widehat{M}$', fontweight='bold')
text(X_IN + M / 2, Y_T + M + 3.2, r'$n=12$, $m=24$, $H=4$, $w=3$')
for g in range(B):
    text(X_IN + g * H + H / 2, Y_T + M + 0.9, str(g), fontsize=5)
text(X_IN - 0.6, Y_T + M + 0.9, 'block', ha='right', fontsize=5)

# (a) bins: one bin for each starting column, drawn under the columns of the input matrix
Y_AB = Y_T + 1.2
SA = 1.9
for lev in range(3):
    ax.add_patch(Rectangle((X_IN - 0.5, Y_AB + lev * SA), M + 1.0, SA, fc=(ST1 if lev % 2 == 0 else ST2), ec='none', zorder=1))
for c in range(M + 1):
    ax.plot([X_IN + c, X_IN + c], [Y_AB, Y_AB + 3 * SA + 0.6], color=('#8f9aa6' if c % H == 0 else GRID), lw=(0.5 if c % H == 0 else 0.3), zorder=2)
ax.plot([X_IN, X_IN + M], [Y_AB, Y_AB], color=EDGE, lw=0.6, zorder=2)
level = {}
naive = [[], [], []]
for g, t in rows:
    c = g * H + t
    k = level.get(c, 0); level[c] = k + 1
    naive[k].append((c, (g, t), False))
    ax.add_patch(Circle((X_IN + c + 0.5, Y_AB + k * SA + SA / 2), 0.42, fc=DOT, ec='none', zorder=4))
text(X_IN + M / 2, Y_AB - 2.0, r'(a) Naive: $m$ bins', fontweight='bold')
text(X_IN + M / 2, Y_AB - 4.4, 'one bin for each starting column')
# an arrow from the matrix to the bins
ax.add_patch(FancyArrowPatch((X_IN + M / 2, Y_IN - 0.6), (X_IN + M / 2, Y_AB + 3 * SA + 1.0), arrowstyle='-|>', mutation_scale=5, lw=0.6, color=EDGE))

# (a) the three m x m matrices
X_A = X_IN + M + 7.0
GAPA = 4.0
for k in range(3):
    x0 = X_A + k * (M + GAPA)
    matrix(x0, Y_T, M, naive[k], rowstep=H)
    text(x0 + M / 2, Y_T - 2.0, 'matrix %d' % (k + 1), fontsize=5.5)
text(X_A + (3 * M + 2 * GAPA) / 2, Y_T + M + 3.2, r'3 matrices of size $m\times m$:  the row with starting column $c$ is row $c$', fontweight='bold')

# legend
X_L = X_A + 3 * (M + GAPA) + 0.5
yl = Y_T + M - 2.0
for fc, lab in ((START, 'starting entry\nof a band'), (BAND, 'band entry'), (WRAP, 'entry after\na wrap')):
    ax.add_patch(Circle((X_L + 0.7, yl), 0.7, fc=fc, ec='none'))
    text(X_L + 2.2, yl, lab, ha='left', fontsize=5.5, linespacing=0.95)
    yl -= 4.6

# ------------------------------------------------------------------ panels (b)-(d)
BW, BG, R = 3.5, 0.5, 1.45
PW = H * (BW + BG) - BG          # width of the four bins
GM = 2.2                         # gap between the bins and the matrices
CW = PW + GM + M                 # width of a panel
GAPC = (XMAX - 3 * CW - 4.0) / 2
X_P = [3.0 + i * (CW + GAPC) for i in range(3)]


def panel(x0, layers, title, sub, ovf=None):
    """layers: list of (window blocks or None, {row index: (g, tau)}) from the bottom up."""
    xm = x0 + PW + GM
    for lev, (win, cells) in enumerate(layers):
        y = Y_B + 0.5 + lev * PITCH
        ax.add_patch(Rectangle((x0 - 0.6, y), CW + 1.2, PITCH, fc=(OVF if lev == ovf else (ST1 if lev % 2 == 0 else ST2)), ec='none', zorder=0.5))
        placed = []
        for r, (g, t) in cells.items():
            moved = (r != t)
            placed.append((r, (g, t), moved))
            xc = x0 + r * (BW + BG) + BW / 2
            ax.add_patch(Circle((xc, y + PITCH / 2), R, fc=BALL, ec=EDGE, lw=0.5, zorder=4))
            text(xc, y + PITCH / 2 - 0.05, str(g), fontsize=5.5, zorder=5)
        matrix(xm, y + (PITCH - H) / 2, H, placed, window=win, bg='white')
    for k in range(H):
        x = x0 + k * (BW + BG)
        ax.plot([x, x, x + BW, x + BW], [Y_B + BH, Y_B, Y_B, Y_B + BH], color=EDGE, lw=0.6, zorder=3)
        text(x + BW / 2, Y_B - 1.3, str(k), fontsize=5)
    for g in range(B):
        text(xm + g * H + H / 2, Y_B - 1.3, str(g), fontsize=5)
    text(x0 + PW / 2, Y_B - 3.3, 'bin = slot', fontsize=5)
    text(xm + M / 2, Y_B - 3.3, 'block', fontsize=5)
    text(x0 + CW / 2, Y_B + BH + 4.3, title, fontweight='bold')
    text(x0 + CW / 2, Y_B + BH + 1.6, sub)


def stack_layers():
    stacks = {t: sorted(g for g, tt in rows if tt == t) for t in range(H)}
    L = []
    for lev in range(max(len(v) for v in stacks.values())):
        L.append((None, {t: (stacks[t][lev], t) for t in range(H) if lev < len(stacks[t])}))
    return L


Lb = stack_layers()
Lc = [({0, 1}, {0: (0, 0), 2: (0, 2), 3: (1, 3)}),
      ({1, 2}, {0: (1, 0), 1: (2, 1), 3: (2, 3)}),
      ({2, 3}, {2: (3, 2)}),
      ({3, 4}, {2: (3, 2), 0: (4, 0)}),
      ({3, 4}, {2: (3, 2)}),
      ({4, 5}, {1: (5, 1), 2: (5, 2)})]
Ld = [({0, 1}, {0: (0, 0), 2: (0, 2), 3: (1, 3)}),
      ({2, 3}, {1: (2, 1), 2: (3, 2), 3: (2, 3)}),
      ({4, 5}, {0: (4, 0), 1: (5, 1), 2: (5, 2)}),
      (None, {0: (1, 0), 1: (3, 2), 2: (3, 2)})]          # overflow layer: one row moved from bin 2 to bin 1
for L in (Lb, Lc, Ld):
    assert sorted(v for _, c in L for v in c.values()) == sorted(rows)
    for win, c in L:
        assert win is None or all(g in win for g, _ in c.values())

panel(X_P[0], Lb, r'(b) Idea 1: $H$ bins', r'5 layers, each an $H\times m$ matrix')
panel(X_P[1], Lc, r'(c) Idea 2: windows', '6 layers, each restricted to a window of 2 blocks')
panel(X_P[2], Ld, r'(d) Idea 3: two tiers', '3 windowed layers and 1 overflow layer', ovf=3)
# (d): the overflow layer and the moved row are explained in the panel
xd = X_P[2]
yo = Y_B + 0.5 + 3 * PITCH + PITCH / 2            # centre of the overflow layer
yg = yo + PITCH                                    # one level above: where the row would have gone
xg = xd + 2 * (BW + BG) + BW / 2                   # its own bin (slot 2)
xt = xd + 1 * (BW + BG) + BW / 2                   # the bin it moves to (slot 1)
ax.add_patch(Circle((xg, yg), R * 0.93, fc='white', ec=EDGE, lw=0.6, ls=(0, (1.5, 1.2)), zorder=4))
text(xg, yg - 0.05, '3', fontsize=5.5, color='#8a949e', zorder=5)
ax.add_patch(FancyArrowPatch((xg - R, yg), (xt, yo + R + 0.1), connectionstyle='arc3,rad=0.3', arrowstyle='-|>', mutation_scale=5, lw=0.8, color=ACC, zorder=6))
xm = xd + PW + GM
text(xm, yg + 0.9, 'overflow layer: no window', ha='left', fontsize=5.5, color=ACC)
ax.add_patch(Circle((xm + 0.6, yg - 1.0), 0.43, fc=MOVED, ec='none'))
text(xm + 1.6, yg - 1.0, 'row moved to the next bin', ha='left', fontsize=5.5, color=ACC)
fig.savefig(out)
