import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

import libfont; libfont.use(8.0)
COL = {"hash": ("#e6e6e6", "#555555"), "opprf": ("#d6e4f5", "#2b6cb0"), "eq": ("#d9efd9", "#2f855a"),
       "eqr": ("#d9efd9", "#2f855a"), "perm": ("#fde3c8", "#c05621"), "ot": ("#e9dcf5", "#6b46c1"),
       "he": ("#fff3b8", "#b7791f"), "permd": ("#fff5ea", "#c98554")}
STD = {"hash": "cuckoo/simple\nhashing", "opprf": "OPPRF", "eq": "secret-shared\nequality test", "eqr": "equality test",
       "perm": "permutation", "permd": "permutation", "ot": "OT", "he": "OKVS decoding"}
NEW = "#c53030"
W, Hh, GAP, X0, PITCH = 1.84, 0.6, 0.3, 2.25, 1.6

# (label, output, [(component, small text, coined, span)], [(first, last, level, name, coined)])
ROWS = [
    ("circuit-PSI\n[PSTY19, RS21]", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("eq", "", 0, 1)], []),
    ("H", "Same core as circuit-PSI, presented as an extension of circuit-PSI"),
    ("[CSSW24]", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("eq", "", 0, 1),
                  ("perm", "network-based", 0, 1)],
     [(0, 2, 0, "circuit-PSI [RR22]", 0)]),
    ("[KLS26]", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("eq", "", 0, 1), ("permd", "", 0, 1)],
     [(0, 2, 0, "circuit-PSI (black box)", 0)]),
    ("H", "Same core as circuit-PSI, but presented under new names without a clear mention of the relation to circuit-PSI"),
    ("[JSZG24]", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("eq", "", 0, 1),
                  ("perm", "network-based", 0, 1)],
     [(2, 2, 0, "bECRG (+ OT)", 1)]),
    ("[TBZ+25]", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("perm", "pECRG (DDH-based)", 1, 1),
                  ("eq", "", 0, 1)],
     [(1, 2, 0, "pMCRG", 1), (3, 3, 0, "nECRG", 1), (1, 3, 1, "pnMCRG", 1)]),
    ("[HWY+26] Low", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("eq", "", 0, 1),
                      ("perm", "network-based", 0, 1)],
     [(0, 3, 0, "ssPMT-low", 1)]),
    ("[WCS+26]", [("hash", "", 0, 1), ("opprf", "", 0, 1), ("eq", "", 0, 1),
                  ("perm", "ssOPRF-based", 0, 1)],
     [(2, 3, 0, "pSEQT", 1), (1, 3, 1, "pbssPMT", 1)]),
    ("H", "Different core from circuit-PSI"),
    ("[ZCL+23]", [("he", "of ElGamal ciphertexts", 0, 2), ("eqr", "result revealed", 0, 1)],
     [(0, 1, 0, "mq-RPMT", 1)]),
    ("[LG23]", [("he", "of SKE ciphertexts", 0, 2), ("eqr", "decryption in 2PC", 0, 1)],
     [(0, 1, 0, "mq-ssPMT", 1)]),
    ("[HWY+26] Fast", [("he", "of PRF evaluations + ssOPRF", 0, 2), ("eq", "", 0, 1)],
     [(0, 1, 0, "ssPMT-fast", 1)]),
    ("Ours", [("he", "homomorphic, on RLWE ciphertexts", 0, 2), ("eq", "", 0, 1), ("permd", "", 0, 1)], []),
]
OUT = {"circuit-PSI": "(c)", "[KLS26]": "(c) \u2192 (b)", "[TBZ+25]": "(b)\u2021", "[HWY+26] Low": "(a)", "[WCS+26]": "(b)",
       "[LG23]": "(a)", "[HWY+26] Fast": "(a)", "[ZCL+23]": "\u2013\u2020", "Ours": "(c)", "[GMR+21]": "\u2013\u2020", "[CSSW24]": "\u2013\u2020", "[JSZG24]": "(b)\u2021"}
SCOPE = {"circuit-PSI": "(generic)", "[GMR+21]": "(PSOs)", "[CSSW24]": "(PSU only)", "[KLS26]": "(PSOs)", "[JSZG24]": "(PSU only)",
         "[TBZ+25]": "(PSU only)", "[HWY+26] Low": "(PSU only)", "[WCS+26]": "(PSOs)",
         "[HWY+26] Fast": "(PSU only)", "[ZCL+23]": "(PSU only)", "[LG23]": "(multi-party PSU)", "Ours": "(PSOs)"}
HP = 0.72
ys = []; y = 0.0
for row in reversed(ROWS):
    ys.append(y); y += HP if row[0] == "H" else PITCH
ys = ys[::-1]; TOTAL = y

fig, ax = plt.subplots(figsize=(6.6, 9.0))
ax.set_xlim(0, 12.4); ax.set_ylim(-1.2, TOTAL - 0.4)
ax.text(0.3, -0.95, "\u2020 revealed to the receiver in permuted order", va="center", fontsize=6)
ax.text(6.3, -0.95, "\u2021 as equality-conditional random strings", va="center", fontsize=6)
ax.text(11.75, TOTAL - 0.72, "output\norder", ha="center", va="center", fontsize=6.5, fontweight="bold", linespacing=1.05)
ax.plot([0.3, 0.9], [-0.5, -0.5], color="#333333", lw=1.0, ls=(0, (3, 2)))
ax.text(1.0, -0.5, "steps that the work attributes to an earlier work", va="center", fontsize=6)
ax.plot([6.6, 7.2], [-0.5, -0.5], color="#c62828", lw=1.0, ls=(0, (3, 2)))
ax.text(7.3, -0.5, "name introduced by the work", va="center", fontsize=6); ax.axis("off")

def xpos(col):
    return X0 + col * (W + GAP)

for r, row in enumerate(ROWS):
    y = ys[r]
    if row[0] == "H":
        ax.plot([0.1, 12.3], [y + 0.36, y + 0.36], color="#999999", lw=0.5)
        ax.text(0.1, y + 0.12, row[1], ha="left", va="center", fontsize=6.8, style="italic")
        continue
    paper, comps, groups = row
    _o = OUT.get(paper.split("\n")[0], "")
    if _o:
        ax.text(11.75, y + Hh / 2, _o, ha="center", va="center", fontsize=7.5)
    _sc = SCOPE.get(paper.split("\n")[0], "")
    _two = "\n" in paper
    ax.text(X0 - 0.3, y + Hh / 2 + (0.16 if _sc else 0) + (0.1 if (_sc and _two) else 0), paper, ha="right", va="center", fontsize=7, fontweight="bold", linespacing=1.15)
    if _sc:
        ax.text(X0 - 0.3, y + Hh / 2 - (0.3 if _two else 0.2), _sc, ha="right", va="center", fontsize=5.5, color="#444444")
    col = 0; starts = []
    for i, (key, name, coined, span) in enumerate(comps):
        x = xpos(col); w = span * W + (span - 1) * GAP; starts.append((x, w))
        fc, ec = COL[key]
        ax.add_patch(FancyBboxPatch((x, y), w, Hh, boxstyle="round,pad=0,rounding_size=0.06", fc=fc, ec=ec, lw=0.9, ls=(0, (3, 2)) if key == "permd" else "-"))
        if key == "permd":
            ax.text(x + w / 2, y + Hh + 0.17, "for PSU only", ha="center", va="center", fontsize=6.4,
                    color="#666666")
        if name:
            ax.text(x + w / 2, y + Hh * 0.68, STD[key], ha="center", va="center", fontsize=6.8)
            ax.text(x + w / 2, y + Hh * 0.27, name,
                    ha="center", va="center", fontsize=4.5 if key in ("perm","permd","ot") else 5.3,
                    color=NEW if coined else "#555555", fontweight="normal")
        else:
            ax.text(x + w / 2, y + Hh / 2, STD[key], ha="center", va="center",
                    fontsize=6.2 if key == "hash" else 6.8, linespacing=1.05,
                    color="#666666" if key == "permd" else "#000000")
        if i:
            ax.annotate("", (x - 0.03, y + Hh / 2), (x - GAP + 0.03, y + Hh / 2),
                        arrowprops=dict(arrowstyle="-|>", lw=0.6, color="#555555", mutation_scale=5))
        col += span
    for (a, b, lvl, name, coined) in groups:
        pad = 0.09 + 0.1 * lvl
        xa = starts[a][0] - pad
        xb = starts[b][0] + starts[b][1] + pad
        top = y + Hh + 0.09 + 0.36 * lvl
        c = NEW if coined else "#333333"
        ax.add_patch(Rectangle((xa, y - pad), xb - xa, top - (y - pad), fill=False, ec=c, lw=0.8, ls=(0, (3, 2))))
        tx = xa + 0.08 if lvl == 0 else xb - 0.08
        ax.text(tx, top + 0.035, name, ha="left" if lvl == 0 else "right", va="bottom", fontsize=6.6, color=c,
                fontweight="bold" if coined else "normal")

fig.savefig(sys.argv[1], bbox_inches="tight", pad_inches=0.03, dpi=300)
