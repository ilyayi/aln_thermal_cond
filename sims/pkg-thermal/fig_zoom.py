"""Figure: zoom from package to one die period (schematic, not to scale where noted)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch, ConnectionPatch, Circle
from docstyle import C

fig = plt.figure(figsize=(14, 10.4))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25], height_ratios=[1, 1.08], wspace=0.12, hspace=0.18)
axA, axB, axD, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
for ax in (axA, axB, axC, axD):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def rect(ax, x, y, w, h, fc, ec="none", lw=0.8, z=1, r=0, **kw):
    if r:
        p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, zorder=z, **kw)
    else:
        p = Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=z, **kw)
    ax.add_patch(p)
    return p


def arrow(ax, x0, y0, x1, y1, w=2.5, c=C["heat"], z=8, style="-|>", ms=14, rad=0.0, alpha=1.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=ms, lw=w, color=c,
                                 zorder=z, connectionstyle=f"arc3,rad={rad}", alpha=alpha))


def title(ax, n, t, sub=None):
    ax.text(0.0, 1.035, f"{n}", transform=ax.transAxes, fontsize=13, weight="bold", color="white", va="bottom",
            bbox=dict(boxstyle="circle,pad=0.25", fc=C["ink"], ec="none"))
    ax.text(0.055, 1.035, t, transform=ax.transAxes, fontsize=13.5, weight="bold", va="bottom")
    if sub:
        ax.text(0.055, 1.0, sub, transform=ax.transAxes, fontsize=10, color=C["quiet"], va="bottom")


# ---------------- A: package top view (mm) ----------------
ax = axA
title(ax, 1, "The package, seen from above", "GPU + six HBM4 memory stacks on a silicon interposer")
rect(ax, -33, -25, 66, 50, C["substrate"], r=1.5)
rect(ax, -26.5, -18.5, 53, 37, C["interposer"], ec="#7d8da0", r=0.8)
rect(ax, -13, -16.5, 26, 33, C["gpu"], ec="#3c47a3", lw=1.2, r=0.6)
ax.text(0, 1.5, "GPU", ha="center", va="center", color="white", fontsize=17, weight="bold")
ax.text(0, -2.6, "~1000 W", ha="center", va="center", color="#dfe3ff", fontsize=11)
for sx in (-1, 1):
    for yc in (-11.25, 0, 11.25):
        x0 = 13.6 if sx > 0 else -24.6
        rect(ax, x0, yc - 5.25, 11, 10.5, C["hbm"], ec="#6f86a3", lw=1, r=0.4)
        rect(ax, x0 + (0 if sx > 0 else 9.5), yc - 5.25, 1.5, 10.5, C["hot"], alpha=0.75, r=0.2)
        ax.text(x0 + 5.5 + (0.6 if sx > 0 else -0.6), yc + 2.4, "HBM4", ha="center", va="center", fontsize=9.5, color=C["ink"], weight="bold")
ax.plot([-31, 31], [0, 0], ls=(0, (5, 3)), color="white", lw=1.4, zorder=6)
ax.text(-31.5, 0.8, "A", color="white", fontsize=11, weight="bold", zorder=6)
ax.text(30.5, 0.8, "A'", color="white", fontsize=11, weight="bold", zorder=6)
ax.text(0, 21.4, "package substrate  ·  silicon interposer", ha="center", color="white", fontsize=10)
ax.annotate("PHY strip (hot edge)", xy=(14.4, -14.5), xytext=(22.5, -22.3), fontsize=9.5, color="white", weight="bold",
            ha="center", arrowprops=dict(arrowstyle="-", color="white", lw=1), zorder=7)
ax.set_xlim(-34, 34); ax.set_ylim(-26, 26); ax.set_aspect("equal")
# scale bar
ax.plot([-31, -21], [-23.4, -23.4], color="white", lw=2.5, zorder=7)
ax.text(-26, -22.6, "10 mm", color="white", ha="center", fontsize=9)

# ---------------- B: side section along A-A' (right half), display units ----------------
ax = axB
title(ax, 2, "Cross-section A–A'", "heat leaves upward into the cold plate (layers not to scale)")
X0, X1 = 0, 30
zl = dict(sub=(0, 1.6), int=(2.0, 2.6), die=(2.85, 6.0), tim=(6.0, 6.35), lid=(6.35, 7.4), tim2=(7.4, 7.65), cp=(7.65, 9.6))
rect(ax, X0, *[zl["sub"][0]], X1, zl["sub"][1] - zl["sub"][0], C["substrate"])
for x in np.arange(0.8, X1, 1.6):
    ax.add_patch(Circle((x, 1.8), 0.17, fc="#c0c4c9", ec="none"))
rect(ax, X0, zl["int"][0], 26.5, zl["int"][1] - zl["int"][0], C["interposer"], ec="#7d8da0")
for x in np.arange(0.4, 26, 0.55):
    ax.add_patch(Circle((x, 2.72), 0.08, fc="#c0c4c9", ec="none"))
rect(ax, X0, zl["die"][0], 13, zl["die"][1] - zl["die"][0], C["gpu"], ec="#3c47a3")
ax.text(6.5, 4.4, "GPU die", color="white", ha="center", va="center", fontsize=13, weight="bold")
rect(ax, 13.0, zl["die"][0], 0.6, zl["die"][1] - zl["die"][0], C["mold"])
# HBM stack: base + 16 thin dies
hx0, hx1 = 13.6, 24.6
zb0, zb1 = zl["die"][0], zl["die"][0] + 0.45
rect(ax, hx0, zb0, hx1 - hx0, zb1 - zb0, C["base"], ec="#5d7491", lw=0.6)
rect(ax, hx0, zb0 + 0.05, 1.5, 0.35, C["hot"], alpha=0.9)
dz = (zl["die"][1] - zb1) / 16
for i in range(16):
    rect(ax, hx0, zb1 + i * dz, hx1 - hx0, dz, C["hbm"], ec="#6f86a3", lw=0.5)
    ax.plot([hx0, hx1], [zb1 + i * dz] * 2, color=C["sio2"], lw=1.0, zorder=3)
rect(ax, hx1, zl["die"][0], 1.9, zl["die"][1] - zl["die"][0], C["mold"])
ax.text(19.1, 4.6, "HBM4\n16 DRAM dies", ha="center", va="center", fontsize=10.5, weight="bold", color=C["ink"], zorder=6)
rect(ax, X0, zl["tim"][0], 26.5, zl["tim"][1] - zl["tim"][0], C["tim"])
rect(ax, X0, zl["lid"][0], X1, zl["lid"][1] - zl["lid"][0], C["lid"], ec="#8e979f")
rect(ax, X0, zl["tim2"][0], X1, zl["tim2"][1] - zl["tim2"][0], C["tim"])
rect(ax, X0, zl["cp"][0], X1, zl["cp"][1] - zl["cp"][0], C["plate"], ec="#3e78ad")
for x in np.arange(1.0, 22.0, 2.6):
    rect(ax, x, 8.15, 1.6, 0.9, C["water"], r=0.25)
ax.text(28.6, 8.6, "liquid\ncold plate", ha="right", va="center", fontsize=9, color="white", weight="bold")
for nm, z, c in (("lid (copper)", 6.87, C["ink"]), ("TIM", 6.17, C["ink"]), ("interposer", 2.3, C["ink"]), ("substrate", 0.8, "white")):
    ax.text(29.7 if nm != "interposer" else 26.0, z, nm, ha="right", va="center", fontsize=9, color=c)
# heat arrows
for x in (2.5, 6.5, 10.5):
    arrow(ax, x, 5.2, x, 8.0, w=3.2, ms=16)
arrow(ax, 14.35, 3.3, 14.35, 6.3, w=2.2, ms=13, c=C["hot"])
arrow(ax, 11.5, 6.85, 21.0, 6.85, w=1.8, ms=12, rad=0.0, c=C["heat"], alpha=0.85)
ax.text(17.3, 7.03, "GPU heat spreads in the lid", fontsize=8.8, color=C["heat"], ha="center", va="bottom", weight="bold")
hlB = rect(ax, 13.45, 2.78, 11.3, 3.3, "none", ec=C["heat"], lw=2.2, z=9)
ax.set_xlim(-0.3, 30.3); ax.set_ylim(-0.2, 9.9)

# ---------------- C: inside one HBM stack ----------------
ax = axC
title(ax, 3, "Inside one HBM4 stack", "base (logic) die + 16 DRAM dies; heat from the PHY must climb all 16")
W = 11.0
zb = 1.6                       # base die height (display)
dz = 0.52
rect(ax, 0, 0, W, zb, C["base"], ec="#5d7491")
rect(ax, 0, 0.12, 1.6, 0.55, C["hot"], r=0.08)
ax.text(0.8, 0.39, "PHY", ha="center", va="center", fontsize=10, weight="bold", color="white")
ax.text(5.6, 0.85, "base die (logic)", ha="center", va="center", fontsize=10.5, color="white", weight="bold")
for i in range(16):
    z0 = zb + i * dz
    rect(ax, 0, z0, W, dz, C["hbm"], ec="none")
    rect(ax, 0, z0, W, 0.085, C["sio2"], ec="none", z=2)
tsvx = np.arange(6.6, 9.4, 0.35)
for x in tsvx:
    ax.plot([x, x], [zb, zb + 16 * dz], color=C["cu"], lw=1.3, zorder=3)
ax.text(8.0, zb + 16 * dz + 0.25, "TSV band", ha="center", fontsize=9.5, color=C["cu_dark"], weight="bold")
ax.text(4.3, zb + 8 * dz, "DRAM die ×16", ha="center", va="center", fontsize=11, weight="bold", color=C["ink"])
for k in range(5):
    arrow(ax, 0.5 + k * 0.35, 0.9, 0.5 + k * 0.35, zb + 16 * dz + 0.55, w=1.6, ms=11, c=C["heat"], alpha=0.85 - 0.1 * k)
ax.text(2.35, zb + 16 * dz + 0.55, "to the lid", fontsize=9.5, color=C["heat"], weight="bold", va="center")
# film callout
ax.annotate("between every pair of dies:\n3 insulating films\n(orange lines)", xy=(10.2, zb + 5 * dz + 0.04), xytext=(12.2, zb + 3.2 * dz),
            fontsize=10, ha="left", va="center", arrowprops=dict(arrowstyle="-", color=C["ink"], lw=1))
# bracket: one die period
yp0, yp1 = zb + 9 * dz - 0.03, zb + 10 * dz + 0.12
hlC = rect(ax, 2.6, yp0, 2.4, yp1 - yp0, "none", ec=C["heat"], lw=2.2, z=9)
ax.text(11.15, zb + 15.5 * dz, "16 × 25–30 µm\nof silicon", fontsize=9.5, color=C["quiet"], va="center")
ax.set_xlim(-0.3, 15.6); ax.set_ylim(-0.3, zb + 16 * dz + 1.0)

# ---------------- D: one die period ----------------
ax = axD
title(ax, 4, "One die period, magnified", "thin films (shown thick here) sit across the whole heat path")
Wd = 10.0
layers = [  # name, display height, colour, true thickness
    ("si_lo", 1.6, C["si"], None),
    ("bsp", 0.85, C["sio2"], "0.5 µm"),
    ("bond", 1.0, C["bond"], "1.5 µm"),
    ("beol", 1.8, None, "3 µm"),
    ("si", 4.2, C["si"], "25 µm"),
    ("bsp2", 0.55, C["sio2"], None),
    ("bond2", 0.5, C["bond"], None),
]
z = 0.0
pos = {}
for nm, h, col, _ in layers:
    pos[nm] = (z, z + h)
    if col:
        rect(ax, 0, z, Wd, h, col)
    z += h
ztop = z
# BEOL: dielectric with Cu lines and vias
b0, b1 = pos["beol"]
rect(ax, 0, b0, Wd, b1 - b0, C["sio2"])
lev = [(b0 + 1.45, 0.22, 0.8), (b0 + 1.0, 0.18, 0.55), (b0 + 0.62, 0.13, 0.4), (b0 + 0.3, 0.11, 0.32)]
for zz, hh, pitch in lev:
    for x in np.arange(0.15, Wd - 0.2, pitch):
        rect(ax, x, zz, pitch * 0.5, hh, C["cu"], z=3)
for x in (1.05, 3.05, 5.45, 8.25):
    rect(ax, x, b0 + 0.41, 0.08, 0.23, C["cu"], z=3); rect(ax, x, b0 + 0.75, 0.09, 0.27, C["cu"], z=3); rect(ax, x, b0 + 1.18, 0.1, 0.3, C["cu"], z=3)
for zz in (b0 + 0.28, b0 + 0.6, b0 + 0.98, b0 + 1.42):
    ax.plot([0, Wd], [zz, zz], color="#b9741c", lw=0.9, zorder=4)
# TSV with liner through si, bsp; pad in bond; column through beol
tx, tw, tl = 6.4, 0.55, 0.11
s0, s1 = pos["si"]
rect(ax, tx - tl, s0, tw + 2 * tl, pos["bsp2"][1] - s0, C["sio2"], z=4)
rect(ax, tx, s0, tw, pos["bsp2"][1] - s0, C["cu"], z=5)
rect(ax, tx - 0.35, pos["bond2"][0], tw + 0.7, pos["bond2"][1] - pos["bond2"][0], C["cu"], z=5)
rect(ax, tx - tl, pos["si_lo"][0], tw + 2 * tl, pos["bsp"][1] - pos["si_lo"][0], C["sio2"], z=4)
rect(ax, tx, pos["si_lo"][0], tw, pos["bsp"][1] - pos["si_lo"][0], C["cu"], z=5)
rect(ax, tx - 0.35, pos["bond"][0], tw + 0.7, pos["bond"][1] - pos["bond"][0], C["cu"], z=5)
rect(ax, tx - 0.05, b0, tw + 0.1, b1 - b0, C["cu"], z=5, alpha=0.85)
for x in np.arange(0.4, Wd - 0.3, 1.0):          # dummy bond pads
    if abs(x - tx) < 1.2:
        continue
    rect(ax, x, pos["bond"][0], 0.42, pos["bond"][1] - pos["bond"][0], C["cu"], z=4)
# device layer (bottom of si, faces down) - thin dark stripe
rect(ax, 0, s0, Wd, 0.12, "#8a96a6", z=3)
# break marks in si
for zz in (s0 + 2.0,):
    ax.plot([0, Wd], [zz, zz], color="white", lw=5, zorder=6)
    ax.plot([0, Wd], [zz - 0.08, zz - 0.08], color=C["si_edge"], lw=0.8, zorder=7, ls=(0, (6, 4)))
# labels on right
lab = [("si_lo", "silicon (die below)", None, C["ink"]), ("bsp", "backside film", "0.5 µm  SiO₂/SiN", C["film_bad"]),
       ("bond", "bond layer", "1.5 µm  SiCN + Cu pads", C["film_bad"]), ("beol", "wiring (BEOL)", "3 µm  Cu in SiO₂/SiCN", C["film_bad"]),
       ("si", "silicon", "25 µm  k = 130 W/m·K", C["ink"])]
for nm, t, sub, col in lab:
    a, b = pos[nm]
    zz = (a + b) / 2
    ax.text(-0.35, zz + (0.17 if sub else 0), t, fontsize=10.5, weight="bold", color=col, va="center", ha="right")
    if sub:
        ax.text(-0.35, zz - 0.25, sub, fontsize=9, color=C["quiet"], va="center", ha="right")
ax.text(tx + 0.28, s1 - 1.1, "TSV", fontsize=9.5, color="white", weight="bold", ha="center", rotation=90, zorder=8)
ax.annotate("liner\n0.2 µm", xy=(tx - tl, s0 + 3.3), xytext=(4.9, s0 + 3.3), fontsize=9.5, va="center", ha="center",
            arrowprops=dict(arrowstyle="-", lw=1, color=C["ink"]), zorder=8)
# heat arrows
for x in (1.2, 3.1, 8.6):
    arrow(ax, x, s0 + 0.3, x, s1 - 0.1, w=2.6, ms=14)
    arrow(ax, x, pos["si_lo"][0] + 0.15, x, pos["si_lo"][1] - 0.1, w=2.6, ms=14)
# bracket for the three films
ax.plot([-8.3, -8.5, -8.5, -8.3], [pos["bsp"][0] + 0.05, pos["bsp"][0] + 0.05, b1 - 0.05, b1 - 0.05], color=C["film_bad"], lw=2)
ax.text(-8.65, (pos["bsp"][0] + b1) / 2, "heat gets\nstuck in\nthese\n3 films", ha="right", va="center", fontsize=10.5, weight="bold", color=C["film_bad"])
ax.set_xlim(-11.2, Wd + 0.4); ax.set_ylim(-0.2, ztop + 0.2)

# ---------------- zoom connectors ----------------
def conn(axa, pa, axb, pb):
    con = ConnectionPatch(xyA=pa, coordsA=axa.transData, xyB=pb, coordsB=axb.transData, color=C["heat"], lw=1.3, ls="--", zorder=20)
    fig.add_artist(con)

for xa, xc in ((13.45, 0.0), (24.75, W)):
    fig.add_artist(ConnectionPatch(xyA=(xa, 2.78), coordsA=axB.transData, xyB=((xc + 0.3) / 15.9, 1.16), coordsB=axC.transAxes,
                                   color=C["heat"], lw=1.3, ls="--", zorder=20))
conn(axC, (2.6, yp0), axD, (Wd, 0)); conn(axC, (2.6, yp1), axD, (Wd, ztop))
fig.savefig("figs/v2/zoom.png")
print("ok")
