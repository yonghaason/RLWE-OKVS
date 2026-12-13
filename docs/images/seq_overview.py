"""Figure for the technical overview: starting positions as balls, binned naively or modulo N.

usage: python3 seq_overview.py out.pdf
Toy instance (its own, not the one of seq_ideas.py): n = 16 rows, m = 24 columns, N = 4 slots,
m/N = 6 blocks, band width w = 3.  The overview treats the N slots of a ciphertext as one row,
so the quantity that Section 5 calls H is written N here.
A row is (g, tau): starting block g and position tau within the block; its starting position is
c = g * N + tau, and the ball of the row carries the number c.
The overview describes the simplified N-spacing, so a band that passes the last block continues
in the first block at the same position: every band entry lies on the main diagonal of an
N x N block.  (The actual construction of Section 5 moves such entries one position to the right;
seq_ideas.py draws that.)
Three starting positions (11, 14, 21) are shared, in three different blocks, and position 14 is
shared by three rows.
Layout: the RSB matrix on the left, then (a) and (b) side by side.
"""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

out = sys.argv[1]
H, B, W = 4, 6, 3
M = H * B
rows = [(0, 0), (1, 0), (3, 0), (5, 0), (0, 1), (2, 1), (4, 1), (5, 1), (5, 1),
        (0, 2), (3, 2), (3, 2), (3, 2), (0, 3), (2, 3), (2, 3)]
assert all(t * B + g <= M - W for g, t in rows)
starts = sorted(g * H + t for g, t in rows)

START = '#e3262b'; BAND = '#3f7fc4'; DOT = '#4a5866'; EDGE = '#5d6b7a'; TXT = '#333333'
DIAG = '#d9b45a'; GRID = '#c5cdd5'; BALL = '#c9d3dc'; ST1 = '#e9edf1'; ST2 = '#f6f8fa'; OCC = '#fbedc2'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 6.5})


def band(g, t):
    """Columns of the band of row (g, t); the first one is the starting entry."""
    return [((g + j) % B) * H + t for j in range(W)]


# ------------------------------------------------------------------ layout (unit = one matrix cell)
NL = 5
PITCH = 4.5
Y_B = 5.0                        # bottom of the N bins
Y_TOP = Y_B + NL * PITCH + 0.6
BW, BG, R = 3.5, 0.5, 1.45
PW = H * (BW + BG) - BG          # width of the N bins
GM = 4.0                         # gap between the N bins and the layers
S = 14.0 / M                     # scale of the m x m matrices of (a)
GA = 2.5                         # gap between the m x m matrices
WA = 3 * M * S + 2 * GA          # width of (a)
WB = PW + GM + M                 # width of (b)
X_IN = 6.5
X_A = X_IN + M + 6.0
X_BB = X_A + WA + 6.0
XMAX = X_BB + WB + 3.0
YMAX = Y_TOP + 6.8
fig = plt.figure(figsize=(7.0, 7.0 * YMAX / XMAX))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX); ax.set_aspect('equal'); ax.axis('off')


def matrix(x0, y0, nrow, placed, s=1.0, shade=False, rowstep=0):
    """Draw an nrow x m matrix with cell size s and bottom-left corner (x0, y0).

    placed: list of (row index, (g, tau)).  With shade, every N x N block that contains an entry
    is shaded and its main diagonal is drawn.  Returns (number of such blocks, number of groups of
    N rows that contain one)."""
    squares = sorted({(r // H, col // H) for r, (g, t) in placed for col in band(g, t)})
    if shade:
        for rb, cb in squares:
            xa, ya = x0 + cb * H * s, y0 + (nrow - (rb + 1) * H) * s
            ax.add_patch(Rectangle((xa, ya), H * s, H * s, fc=OCC, ec='none', zorder=1.5))
            ax.plot([xa, xa + H * s], [ya + H * s, ya], color=DIAG, lw=0.5, zorder=2.5)
    for k in range(1, B):
        ax.plot([x0 + k * H * s, x0 + k * H * s], [y0, y0 + nrow * s], color=GRID, lw=0.4, zorder=2)
    if rowstep:
        for k in range(rowstep, nrow, rowstep):
            ax.plot([x0, x0 + M * s], [y0 + k * s, y0 + k * s], color=GRID, lw=(0.3 if rowstep == 1 else 0.4), zorder=2)
    rad = 0.43 * max(s, 0.72)
    for r, (g, t) in placed:
        for j, col in enumerate(band(g, t)):
            xy = (x0 + (col + 0.5) * s, y0 + (nrow - r - 0.5) * s)
            if j == 0:
                ax.add_patch(Circle(xy, rad, fc=START, ec='none', zorder=3))
            else:
                ax.add_patch(Circle(xy, rad * 0.86, fc='white', ec=BAND, lw=0.55, zorder=3))
    ax.add_patch(Rectangle((x0, y0), M * s, nrow * s, fc='none', ec=EDGE, lw=0.6, zorder=4))
    return len(squares), len({rb for rb, _ in squares})


def text(x, y, s, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center'); kw.setdefault('color', TXT)
    ax.text(x, y, s, **kw)


# ------------------------------------------------------------------ the RSB matrix, its balls, the legend
order = sorted(range(len(rows)), key=lambda k: rows[k][0] * H + rows[k][1])          # rows in increasing order of their starting positions
assert sorted(order) == list(range(len(rows)))
SI = 0.75                        # scale of the input matrix
XI = X_IN + (M - M * SI) / 2
Y_IN = Y_TOP - len(rows) * SI
matrix(XI, Y_IN, len(rows), [(i, rows[k]) for i, k in enumerate(order)], s=SI, rowstep=1)
text(X_IN + M / 2, Y_TOP + 5.2, 'RSB matrix', fontweight='bold')
text(X_IN + M / 2, Y_TOP + 3.0, r'$n=%d$, $m=24$, $N=4$, $w=3$' % len(rows))
for g in range(B):
    text(XI + (g * H + H / 2) * SI, Y_TOP + 0.9, str(g), fontsize=5)
text(XI - 0.6, Y_TOP + 0.9, 'block', ha='right', fontsize=5)
text(X_IN + M / 2, Y_IN - 1.8, 'starting positions = balls', fontsize=6)
half = len(starts) // 2
text(X_IN + M / 2, Y_IN - 3.9, '{' + ', '.join(map(str, starts[:half])) + ',', fontsize=5.5)
text(X_IN + M / 2, Y_IN - 5.8, ', '.join(map(str, starts[half:])) + '}', fontsize=5.5)
yl = Y_IN - 8.6
ax.add_patch(Circle((X_IN + 0.9, yl), 0.6, fc=START, ec='none'))
text(X_IN + 2.6, yl, 'starting entry of a band', ha='left', fontsize=5.5)
yl -= 2.2
ax.add_patch(Circle((X_IN + 0.9, yl), 0.52, fc='white', ec=BAND, lw=0.55))
text(X_IN + 2.6, yl, 'other band entry', ha='left', fontsize=5.5)
yl -= 2.2
ax.add_patch(Rectangle((X_IN + 0.1, yl - 0.8), 1.6, 1.6, fc=OCC, ec='none'))
ax.plot([X_IN + 0.1, X_IN + 1.7], [yl + 0.8, yl - 0.8], color=DIAG, lw=0.5)
text(X_IN + 2.6, yl, r'nonzero $N\times N$ block', ha='left', fontsize=5.5)

# ------------------------------------------------------------------ (a) naive: ball c goes to bin c
level = {}
naive = [[], [], []]
for g, t in rows:
    c = g * H + t
    k = level.get(c, 0); level[c] = k + 1
    naive[k].append((c, (g, t)))
assert [len(v) for v in naive] == [12, 3, 1]

SA = 1.9
Y_M = 3.4                         # bottom of the m x m matrices
Y_S = Y_M + M * S + 3.9           # bottom of the strip of m bins
xs = X_A + (WA - M) / 2
for lev in range(3):
    ax.add_patch(Rectangle((xs - 0.5, Y_S + lev * SA), M + 1.0, SA, fc=(ST1 if lev % 2 == 0 else ST2), ec='none', zorder=1))
for c in range(M + 1):
    ax.plot([xs + c, xs + c], [Y_S, Y_S + 3 * SA + 0.5], color=('#8f9aa6' if c % H == 0 else GRID), lw=(0.5 if c % H == 0 else 0.3), zorder=2)
ax.plot([xs, xs + M], [Y_S, Y_S], color=EDGE, lw=0.6, zorder=2)
for k in range(3):
    for c, _ in naive[k]:
        ax.add_patch(Circle((xs + c + 0.5, Y_S + k * SA + SA / 2), 0.42, fc=DOT, ec='none', zorder=4))
text(xs + 0.5, Y_S - 1.3, '0', fontsize=5)
text(xs + M - 0.5, Y_S - 1.3, r'$m-1$', fontsize=5)
text(xs + M / 2, Y_S - 1.3, r'$m$ bins', fontsize=5.5)
names = ('first', 'second', 'third')
na = [0, 0]
for k in range(3):
    x0 = X_A + k * (M * S + GA)
    nb, nc = matrix(x0, Y_M, M, naive[k], s=S, shade=True, rowstep=H)
    na[0] += nb; na[1] += nc
    text(x0 + M * S / 2, Y_M - 1.5, '%s ball of each bin' % names[k], fontsize=5)
text(X_A + WA / 2, Y_TOP + 5.2, r'(a) Naive binning: $m\times m$ matrices', fontweight='bold')
text(X_A + WA / 2, Y_TOP + 2.8, r'ball $c$ goes to bin $c$: %d multiplications, %d ciphertexts' % tuple(na), fontsize=6)

# ------------------------------------------------------------------ (b) ball c goes to bin c mod N
stacks = {t: sorted(g for g, tt in rows if tt == t) for t in range(H)}
assert max(len(v) for v in stacks.values()) == NL
layers = [{t: (stacks[t][lev], t) for t in range(H) if lev < len(stacks[t])} for lev in range(NL)]
assert sorted(v for c in layers for v in c.values()) == sorted(rows)
xm = X_BB + PW + GM
nbb = [0, 0]
for lev, cells in enumerate(layers):
    y = Y_B + 0.3 + lev * PITCH
    ax.add_patch(Rectangle((X_BB - 0.6, y), WB + 1.2, PITCH, fc=(ST1 if lev % 2 == 0 else ST2), ec='none', zorder=0.5))
    for r, (g, t) in cells.items():
        xc = X_BB + r * (BW + BG) + BW / 2
        ax.add_patch(Circle((xc, y + PITCH / 2), R, fc=BALL, ec=EDGE, lw=0.5, zorder=4))
        text(xc, y + PITCH / 2 - 0.05, str(g * H + t), fontsize=5, zorder=5)
    ax.add_patch(Rectangle((xm, y + (PITCH - H) / 2), M, H, fc='white', ec='none', zorder=1))
    nb, nc = matrix(xm, y + (PITCH - H) / 2, H, list(cells.items()), shade=True)
    nbb[0] += nb; nbb[1] += nc
for k in range(H):
    x = X_BB + k * (BW + BG)
    ax.plot([x, x, x + BW, x + BW], [Y_TOP, Y_B, Y_B, Y_TOP], color=EDGE, lw=0.6, zorder=3)
    text(x + BW / 2, Y_B - 1.3, str(k), fontsize=5)
for g in range(B):
    text(xm + g * H + H / 2, Y_B - 1.3, str(g), fontsize=5)
text(X_BB + PW / 2, Y_B - 3.3, r'$N$ bins', fontsize=5.5)
text(xm + M / 2, Y_B - 3.3, 'block', fontsize=5)
text(X_BB + WB / 2, Y_TOP + 5.2, r'(b) Binning modulo $N$: $N\times m$ matrices', fontweight='bold')
text(X_BB + WB / 2, Y_TOP + 2.8, r'ball $c$ goes to bin $c$ mod $N$: %d multiplications, %d ciphertexts' % tuple(nbb), fontsize=6)
print('naive (blocks, ciphertexts):', na, ' modulo N:', nbb)

for x in (X_A - 3.0, X_BB - 3.3):
    ax.plot([x, x], [1.0, Y_TOP + 6.0], color=GRID, lw=0.6)
fig.savefig(out)
