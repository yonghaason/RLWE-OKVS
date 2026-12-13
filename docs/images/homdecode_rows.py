# Figure for Section 5.3: computation of one output ciphertext (two layers).
# It extends the block picture of images/rsb_block_packing.png with the flow of the computation.
# Usage: python3 homdecode_rows.py [preview.png]   (writes homdecode_rows.pdf next to this file)
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 7})
BLUE, ORANGE, GREY = "#9ec5e8", "#f6c08a", "#e8e8e8"
EDGE, NOTE = "#333333", "#555555"

fig, ax = plt.subplots(figsize=(3.35, 4.55))
ax.set_xlim(0, 8.0); ax.set_ylim(0.2, 12.05); ax.axis("off")

def vec(x, y, w, left, right, fc, fs=5.6, h=0.55):
    """A ciphertext or plaintext drawn as one vector with two halves."""
    for k, txt in enumerate((left, right)):
        ax.add_patch(Rectangle((x + k * w / 2, y), w / 2, h, fc=fc, ec=EDGE, lw=0.7))
        ax.text(x + (k + 0.5) * w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs)

def under(x, y, w, left, right):
    for k, txt in enumerate((left, right)):
        ax.text(x + (k + 0.5) * w / 2, y - 0.08, txt, ha="center", va="top", fontsize=5.4, color=NOTE)

def arrow(p, q, txt=None, side=1):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=7, lw=0.7, color=EDGE, shrinkA=0, shrinkB=0))
    if txt:
        ax.text((p[0] + q[0]) / 2 + 0.12 * side, (p[1] + q[1]) / 2, txt,
                ha="left" if side > 0 else "right", va="center", fontsize=6, color=NOTE)

W = 3.6; XL, XR = 0.15, 4.25; ML, MR = XL + W / 2, XR + W / 2

# goal: the product of the two layers with the encoding, block by block
LIGHT = "#f4f4f4"
c0, cw, ch = 2.2, 0.6, 0.6
py, my = 11.0, 9.55
labels = [r"$\cdots$", r"$\cdots$", r"$P_{2t}$", r"$P_{2t+1}$", r"$\cdots$", r"$\cdots$"]
for j, lab in enumerate(labels):
    x = c0 + j * cw
    pair = j in (2, 3)
    ax.add_patch(Rectangle((x, py), cw, 0.5, fc=GREY if pair else LIGHT, ec=EDGE, lw=0.7))
    ax.text(x + cw / 2, py + 0.25, lab, ha="center", va="center", fontsize=5 if pair else 6)
    for i in range(2):
        y = my + (1 - i) * ch
        fc = LIGHT if not pair else (BLUE if (j - 2) == i else ORANGE)
        ax.add_patch(Rectangle((x, y), cw, ch, fc=fc, ec=EDGE, lw=0.7))
        if pair or j in (1, 4):
            ax.plot([x + 0.1, x + cw - 0.1], [y + ch - 0.1, y + 0.1], color=EDGE if pair else "#aaaaaa", lw=0.8)
ax.plot([c0 + 2 * cw, c0 + 2 * cw, c0 + 4 * cw, c0 + 4 * cw], [py + 0.56, py + 0.64, py + 0.64, py + 0.56], color=EDGE, lw=0.7)
ax.text(c0 + 3 * cw, py + 0.68, r"in $C_t$", ha="center", va="bottom", fontsize=6)
ax.text(c0 - 0.1, py + 0.25, r"encoding $\mathbf{p}$", ha="right", va="center", fontsize=6.5)
ax.text(c0 - 0.1, my + 1.5 * ch, "layer 0", ha="right", va="center", fontsize=6)
ax.text(c0 - 0.1, my + 0.5 * ch, "layer 1", ha="right", va="center", fontsize=6)
ax.text(0.15, my + ch, r"$\widetilde{M}_\mu$", ha="left", va="center", fontsize=7.5)
ax.text(c0 + 6 * cw + 0.15, my + ch, "goal: an encryption\n" + r"of $\widetilde{M}_\mu\,\mathbf{p}$", ha="left", va="center", fontsize=6.5)
ax.plot([0.15, 7.85], [9.25, 9.25], color="#bbbbbb", lw=0.6)

# input ciphertext
ax.text(0.15, 8.52, r"input $C_t$", ha="left", va="center", fontsize=7)
vec(1.7, 8.25, 4.6, r"$P_{2t}$", r"$P_{2t+1}$", GREY, 6.5)
under(1.7, 8.25, 4.6, "upper row\n$N/2$ slots", "lower row\n$N/2$ slots")

# plaintexts: the diagonals of the blue blocks and of the orange blocks
ax.text(ML, 7.02, "blue diagonals", ha="center", va="bottom", fontsize=6, color=NOTE)
vec(XL, 6.4, W, r"$M_{0,2t}$", r"$M_{1,2t+1}$", BLUE, 6)
ax.text(MR, 7.02, "orange diagonals", ha="center", va="bottom", fontsize=6, color=NOTE)
vec(XR, 6.4, W, r"$M_{1,2t}$", r"$M_{0,2t+1}$", ORANGE, 6)

# products with C_t
arrow((ML, 6.35), (ML, 5.8), r"$\odot\,C_t$")
arrow((MR, 6.35), (MR, 5.8), r"$\odot\,C_t$")
vec(XL, 5.2, W, r"$M_{0,2t}P_{2t}$", r"$M_{1,2t+1}P_{2t+1}$", BLUE)
vec(XR, 5.2, W, r"$M_{1,2t}P_{2t}$", r"$M_{0,2t+1}P_{2t+1}$", ORANGE)

# sums over the input ciphertexts
arrow((ML, 5.15), (ML, 4.6), r"sum over $t$")
arrow((MR, 5.15), (MR, 4.6), r"sum over $t$")
vec(XL, 4.0, W, r"$\Sigma_t M_{0,2t}P_{2t}$", r"$\Sigma_t M_{1,2t+1}P_{2t+1}$", BLUE)
under(XL, 4.0, W, "for layer 0", "for layer 1")
vec(XR, 4.0, W, r"$\Sigma_t M_{1,2t}P_{2t}$", r"$\Sigma_t M_{0,2t+1}P_{2t+1}$", ORANGE)
under(XR, 4.0, W, "for layer 1", "for layer 0")
ax.text(XL, 4.62, "correct rows", ha="left", va="bottom", fontsize=6)
ax.text(XR, 4.62, "opposite rows", ha="left", va="bottom", fontsize=5.6)

# row swap of the orange sum
arrow((MR, 3.57), (MR, 2.95), r"row swap $\sigma$")
vec(XR, 2.35, W, r"$\Sigma_t M_{0,2t+1}P_{2t+1}$", r"$\Sigma_t M_{1,2t}P_{2t}$", ORANGE)
under(XR, 2.35, W, "for layer 0", "for layer 1")
ax.text(XR, 2.97, "correct rows", ha="left", va="bottom", fontsize=6)

# addition and output
OX = 2.2
arrow((ML, 3.57), (OX + 0.9, 0.98))
arrow((MR, 1.92), (OX + 2.7, 0.98))
ax.text(4.0, 1.55, "add", ha="center", va="center", fontsize=6, color=NOTE)
vec(OX, 0.4, W, r"layer 0 $\cdot\,\mathbf{p}$", r"layer 1 $\cdot\,\mathbf{p}$", GREY, 6.5)
ax.text(OX - 0.12, 0.67, r"output $C^*_\mu$", ha="right", va="center", fontsize=7)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "homdecode_rows.pdf")
fig.savefig(out, bbox_inches="tight", pad_inches=0.02)
if len(sys.argv) > 1: fig.savefig(sys.argv[1], dpi=300, bbox_inches="tight", pad_inches=0.05)
