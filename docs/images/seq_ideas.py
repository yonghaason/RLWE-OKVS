"""Figure for Section 5.2: the three ideas of the sequencing, with the matrices drawn.

usage: python3 seq_ideas.py out.pdf
Toy instance (its own, not the one of seq_overview.py): n = 12 rows, m = 24 columns, H = 4,
b = m/H = 6 blocks, band width w = 3.
A row is (g, tau): starting block g and within-block slot tau of the spaced matrix; its starting
position is c = g * H + tau, and the ball of the row carries the number c.
Layout: the RSB matrix on the left, then Idea 1, Idea 2 and Idea 3 side by side.
"""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

out = sys.argv[1]
H, B, W = 4, 6, 3
BANDS = True                     # draw the whole band of a row, or only its starting entry
M = H * B
rows = [(1, 0), (1, 0), (4, 0), (2, 1), (5, 1), (0, 2), (3, 2), (3, 2), (3, 2), (5, 2), (2, 3), (2, 3)]
# an RB row starts at an original column a <= m - w, where a = tau * b + g
assert all(t * B + g <= M - W for g, t in rows)

START = '#e3262b'; BAND = '#3f7fc4'; WRAP = '#b5d0ee'; MOVED = '#e08a1e'; ACC = '#b5581a'; EDGE = '#5d6b7a'; TXT = '#333333'
DIAG = '#d9b45a'; OCC = '#fbedc2'; GRID = '#c5cdd5'; BALL = '#c9d3dc'; ST1 = '#e9edf1'; ST2 = '#f6f8fa'; WIN = '#e4e4e0'; WINE = '#2f3b47'; OVF = '#f6dcc4'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 6.5})


def band(g, t):
    """Entries of the band of row (g, t): (column, wrapped, is the starting entry)."""
    cells = []
    for j in range(W):
        blk, wrap = (g + j) % B, (g + j) // B
        assert t + wrap < H
        cells.append((blk * H + t + wrap, wrap > 0, j == 0))
    return cells if BANDS else cells[:1]


# ------------------------------------------------------------------ layout (unit = one matrix cell)
PITCH = 5.4                      # vertical pitch of a layer
NL = 6
BH = NL * PITCH + 1.0            # height of the bins
Y_B = 7.0                        # bottom of the bins
Y_TOP = Y_B + BH
BW, BG, R = 3.5, 0.5, 1.45
PW = H * (BW + BG) - BG          # width of the four bins
GM = 2.2                         # gap between the bins and the matrices
CW = PW + GM + M                 # width of a panel
X_IN = 6.5                       # left edge of the input rows
GP = 5.0
X_P = [X_IN + M + 6.0 + k * (CW + GP) for k in range(3)]
XMAX = X_P[2] + CW + 2.0
YMAX = Y_TOP + 7.0
fig = plt.figure(figsize=(7.0, 7.0 * YMAX / XMAX))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX); ax.set_aspect('equal'); ax.axis('off')


def matrix(x0, y0, nrow, placed, window=None, bg=None, rowstep=0, shade=False):
    """Draw an nrow x m matrix with its bottom-left corner at (x0, y0).

    placed: list of (row index, (g, tau), moved) ; window: set of blocks to shade."""
    if bg:
        ax.add_patch(Rectangle((x0, y0), M, nrow, fc=bg, ec='none', zorder=1))
    if window:
        assert max(window) - min(window) + 1 == len(window)
        ax.add_patch(Rectangle((x0 + min(window) * H, y0 - 0.22), len(window) * H, nrow + 0.44, fc='none', ec=WINE, lw=1.3, zorder=5, joinstyle='miter'))
    if shade:                            # nonzero H x H blocks and their (cyclic) diagonals
        global NBLK
        NBLK += len({col // H for r, (g, t), _ in placed for col, _, _ in band(g, t)})
        diags = sorted({(col // H, (col % H - r) % H) for r, (g, t), _ in placed for col, _, _ in band(g, t)})
        for cb in sorted({cb for cb, _ in diags}):
            ax.add_patch(Rectangle((x0 + cb * H, y0), H, H, fc=OCC, ec='none', zorder=1.6))
        for cb, off in diags:
            xa = x0 + cb * H
            ax.plot([xa + off, xa + H], [y0 + H, y0 + off], color=DIAG, lw=0.5, zorder=2.5)
            if off:
                ax.plot([xa, xa + off], [y0 + off, y0], color=DIAG, lw=0.5, zorder=2.5)
    for k in range(1, B):
        ax.plot([x0 + k * H, x0 + k * H], [y0, y0 + nrow], color=GRID, lw=0.4, zorder=2)
    if rowstep:
        for k in range(rowstep, nrow, rowstep):
            ax.plot([x0, x0 + M], [y0 + k, y0 + k], color=GRID, lw=(0.3 if rowstep == 1 else 0.4), zorder=2)
    for r, (g, t), moved in placed:
        for col, wrapped, first in band(g, t):
            xy = (x0 + col + 0.5, y0 + nrow - r - 0.5)
            if first:
                ax.add_patch(Circle(xy, 0.43, fc=(MOVED if moved else START), ec='none', zorder=3))
            else:                        # the other band entries, also those after a wrap
                ax.add_patch(Circle(xy, 0.37, fc='white', ec=(MOVED if moved else BAND), lw=0.55, zorder=3))
    ax.add_patch(Rectangle((x0, y0), M, nrow, fc='none', ec=EDGE, lw=0.6, zorder=4))


def text(x, y, s, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center'); kw.setdefault('color', TXT)
    ax.text(x, y, s, **kw)


# ------------------------------------------------------------------ the input rows and the legend
order = sorted(range(len(rows)), key=lambda k: rows[k][0] * H + rows[k][1])          # rows in increasing order of their starting positions
Y_IN = Y_TOP - len(rows)
matrix(X_IN, Y_IN, len(rows), [(i, rows[k], False) for i, k in enumerate(order)], rowstep=1)
text(X_IN + M / 2, Y_TOP + 5.2, r'RSB matrix $\widehat{M}$', fontweight='bold')
text(X_IN + M / 2, Y_TOP + 3.0, r'$n=12$, $m=24$, $H=4$, $w=3$')
for g in range(B):
    text(X_IN + g * H + H / 2, Y_TOP + 0.9, str(g), fontsize=5)
text(X_IN - 0.6, Y_TOP + 0.9, 'block', ha='right', fontsize=5)
starts = sorted(g * H + t for g, t in rows)
text(X_IN + M / 2, Y_IN - 2.0, 'starting positions = balls', fontsize=6)
text(X_IN + M / 2, Y_IN - 4.3, '{' + ', '.join(map(str, starts[:6])) + ',', fontsize=5.5)
text(X_IN + M / 2, Y_IN - 6.4, ', '.join(map(str, starts[6:])) + '}', fontsize=5.5)
yl = Y_IN - 10.2
ax.add_patch(Circle((X_IN + 0.9, yl), 0.7, fc=START, ec='none'))
text(X_IN + 2.6, yl, 'starting entry of a band', ha='left', fontsize=5.5)
yl -= 2.9
ax.add_patch(Circle((X_IN + 0.9, yl), 0.6, fc='white', ec=BAND, lw=0.55))
text(X_IN + 2.6, yl, 'other band entry', ha='left', fontsize=5.5)
yl -= 2.9
ax.add_patch(Rectangle((X_IN + 0.1, yl - 0.8), 1.7, 1.6, fc='none', ec=WINE, lw=1.1))
text(X_IN + 2.6, yl, 'window of a layer', ha='left', fontsize=5.5)
yl -= 2.9
ax.add_patch(Rectangle((X_IN + 0.1, yl - 0.9), 1.8, 1.8, fc=OCC, ec='none'))
ax.plot([X_IN + 0.1, X_IN + 1.9], [yl + 0.9, yl - 0.9], color=DIAG, lw=0.5)
text(X_IN + 2.6, yl, r'nonzero $H\times H$ block', ha='left', fontsize=5.5)


# ------------------------------------------------------------------ the two panels
NBLK = 0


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
            text(xc, y + PITCH / 2 - 0.05, str(g * H + t), fontsize=4.8, zorder=5)
        matrix(xm, y + (PITCH - H) / 2, H, placed, window=win, bg='white', shade=True)
    for k in range(H):
        x = x0 + k * (BW + BG)
        ax.plot([x, x, x + BW, x + BW], [Y_B + BH, Y_B, Y_B, Y_B + BH], color=EDGE, lw=0.6, zorder=3)
        text(x + BW / 2, Y_B - 1.3, str(k), fontsize=5)
    for g in range(B):
        text(xm + g * H + H / 2, Y_B - 1.3, str(g), fontsize=5)
    text(x0 + PW / 2, Y_B - 3.4, r'$H$ bins', fontsize=5)
    text(xm + M / 2, Y_B - 3.4, 'block', fontsize=5)
    text(x0 + CW / 2, Y_TOP + 5.2, title, fontweight='bold')
    text(x0 + CW / 2, Y_TOP + 2.6, sub, fontsize=6)
    print(title, 'nonzero blocks so far:', NBLK)


Lc = [({0, 1}, {0: (1, 0), 2: (0, 2)}),
      ({1, 2}, {0: (1, 0), 1: (2, 1), 3: (2, 3)}),
      ({2, 3}, {2: (3, 2), 3: (2, 3)}),
      ({3, 4}, {2: (3, 2), 0: (4, 0)}),
      ({3, 4}, {2: (3, 2)}),
      ({4, 5}, {1: (5, 1), 2: (5, 2)})]
Ld = [({0, 1}, {0: (1, 0), 2: (0, 2)}),
      ({2, 3}, {1: (2, 1), 2: (3, 2), 3: (2, 3)}),
      ({4, 5}, {0: (4, 0), 1: (5, 1), 2: (5, 2)}),
      (None, {0: (1, 0), 1: (3, 2), 2: (3, 2), 3: (2, 3)})]          # overflow layer: one row moved from bin 2 to bin 1
for L in (Lc, Ld):
    assert sorted(v for _, c in L for v in c.values()) == sorted(rows)
    for win, c in L:
        assert win is None or all(g in win for g, _ in c.values())

stacks = {t: sorted(g for g, tt in rows if tt == t) for t in range(H)}
La = [(None, {t: (stacks[t][lev], t) for t in range(H) if lev < len(stacks[t])}) for lev in range(5)]
assert sorted(v for _, c in La for v in c.values()) == sorted(rows)
panel(X_P[0], La, r'(a) Idea 1: bins modulo $H$', r'ball $c$ goes to bin $c$ mod $H$: 5 layers')
panel(X_P[1], Lc, '(b) Idea 2: windows', '6 layers, windows of 2 blocks')
panel(X_P[2], Ld, '(c) Idea 3: two tiers', '3 windowed layers, 1 overflow layer', ovf=3)
for k in (1, 2):
    xs = X_P[k] - GP / 2 - 0.3
    ax.plot([xs, xs], [Y_B - 4.0, Y_TOP + 6.0], color=GRID, lw=0.6)
# (b): the overflow layer and the moved row
xd = X_P[2]
yo = Y_B + 0.5 + 3 * PITCH + PITCH / 2            # centre of the overflow layer
yg = yo + PITCH                                    # one level above: where the row would have gone
xg = xd + 2 * (BW + BG) + BW / 2                   # its own bin (slot 2)
xt = xd + 1 * (BW + BG) + BW / 2                   # the bin it moves to (slot 1)
ax.add_patch(Circle((xg, yg), R * 0.93, fc='white', ec=EDGE, lw=0.6, ls=(0, (1.5, 1.2)), zorder=4))
text(xg, yg - 0.05, '14', fontsize=4.8, color='#8a949e', zorder=5)
ax.add_patch(FancyArrowPatch((xg - R, yg), (xt, yo + R + 0.1), connectionstyle='arc3,rad=0.3', arrowstyle='-|>', mutation_scale=5, lw=0.8, color=ACC, zorder=6))
xm = xd + PW + GM
text(xm, yg, 'overflow layer: no window', ha='left', fontsize=5.5, color=ACC)
fig.savefig(out)
