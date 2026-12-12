"""Die-period schematics: today (SiO2-type films) vs proposed (AlN films), and the measurement map.
    python fig_period.py   -> figs/v2/swap.png, figs/v2/measure.png
Per-period drops come from the 16-high heavy run (results/stack16), averaged over the 16 periods."""
import json

import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

from docstyle import C, plt

Wd = 10.0
LAYERS = [("si_lo", 1.6), ("bsp", 0.85), ("bond", 1.0), ("beol", 1.8), ("si", 3.6)]


def rect(ax, x, y, w, h, fc, ec="none", lw=0.8, z=1, **kw):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=z, **kw))


def arrow(ax, x0, y0, x1, y1, w=2.5, c=C["heat"], z=8, ms=14, alpha=1.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=ms, lw=w, color=c, zorder=z,
                                 alpha=alpha))


def draw_period(ax, film, cap, bondc):
    """One hybrid-bonded die period (not to scale). Returns layer positions and TSV x."""
    z, pos = 0.0, {}
    for nm, h in LAYERS:
        pos[nm] = (z, z + h)
        z += h
    rect(ax, 0, *pos["si_lo"][:1], Wd, LAYERS[0][1], C["si"])
    rect(ax, 0, pos["si"][0], Wd, pos["si"][1] - pos["si"][0], C["si"])
    rect(ax, 0, pos["bsp"][0], Wd, pos["bsp"][1] - pos["bsp"][0], film)
    rect(ax, 0, pos["bond"][0], Wd, pos["bond"][1] - pos["bond"][0], bondc)
    b0, b1 = pos["beol"]
    rect(ax, 0, b0, Wd, b1 - b0, film)
    for zz, hh, pitch in [(b0 + 1.45, 0.22, 0.8), (b0 + 1.0, 0.18, 0.55), (b0 + 0.62, 0.13, 0.4), (b0 + 0.3, 0.11, 0.32)]:
        for x in np.arange(0.15, Wd - 0.2, pitch):
            rect(ax, x, zz, min(pitch * 0.5, Wd - x), hh, C["cu"], z=3)
    for x in (1.05, 3.05, 5.45, 8.25):
        rect(ax, x, b0 + 0.41, 0.08, 0.23, C["cu"], z=3); rect(ax, x, b0 + 0.75, 0.09, 0.27, C["cu"], z=3)
        rect(ax, x, b0 + 1.18, 0.1, 0.3, C["cu"], z=3)
    for zz in (b0 + 0.28, b0 + 0.6, b0 + 0.98, b0 + 1.42):
        ax.plot([0, Wd], [zz, zz], color=cap, lw=1.1, zorder=4)
    tx, tw, tl = 6.4, 0.55, 0.11
    s0, s1 = pos["si"]
    for lo, hi in ((pos["si_lo"][0], pos["bsp"][1]), (s0, s1)):
        rect(ax, tx - tl, lo, tw + 2 * tl, hi - lo, film, z=4)
        rect(ax, tx, lo, tw, hi - lo, C["cu"], z=5)
    rect(ax, tx - 0.35, pos["bond"][0], tw + 0.7, pos["bond"][1] - pos["bond"][0], C["cu"], z=5)
    rect(ax, tx - 0.05, b0, tw + 0.1, b1 - b0, C["cu"], z=5, alpha=0.85)
    for x in np.arange(0.4, Wd - 0.3, 1.0):
        if abs(x - tx) < 1.2:
            continue
        rect(ax, x, pos["bond"][0], 0.42, pos["bond"][1] - pos["bond"][0], C["cu"], z=4)
    rect(ax, 0, s0, Wd, 0.12, "#8a96a6", z=3)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return pos, tx, tl


def period_drops(key):
    d = np.load(f"results/stack16/{key}.npz")
    lay = json.loads(str(d["lay"]))
    z, T = d["zc"], d["prof_hot"]
    out = {"bsp": 0.0, "bond": 0.0, "beol": 0.0, "si": 0.0}
    n = 0
    for nm, a, b in lay:
        for k in ("bsp", "bond", "beol"):
            if nm.startswith(k) and nm[len(k):].isdigit():
                out[k] += np.interp(a, z, T) - np.interp(b, z, T)
                n += k == "bsp"
        if nm.startswith("si") and nm[2:].isdigit():
            out["si"] += np.interp(a, z, T) - np.interp(b, z, T)
    return {k: v / n for k, v in out.items()}


# ---------------------------------------------------------------- swap: today vs AlN
def fig_swap():
    worlds = [("Today: SiO₂-type films", C["sio2"], "#b9741c", C["bond"], "hb_sio2", 1.73, C["film_bad"]),
              ("Proposed: AlN films", C["aln"], "#13695b", "#7cc7b8", "hb_all", 0.44, C["aln"])]
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.6), gridspec_kw=dict(wspace=0.05))
    for ax, (ttl, film, cap, bondc, key, R, tc) in zip(axs, worlds):
        pos, tx, tl = draw_period(ax, film, cap, bondc)
        dr = period_drops(key)
        s0, s1 = pos["si"]
        w = 3.0
        for x in (1.6, 4.0, 8.6):
            arrow(ax, x, pos["si_lo"][0] + 0.15, x, s1 - 0.2, w=w, ms=16, alpha=0.9)
        nm = {"bsp": "backside film", "bond": "bond layer", "beol": "wiring (BEOL)"}
        for k in ("bsp", "bond", "beol"):
            a, b = pos[k]
            ax.text(Wd + 0.3, (a + b) / 2, f"{nm[k]}  {dr[k] * 1000:.0f} mK", va="center", fontsize=10, color=tc,
                    weight="bold")
        ax.text(Wd + 0.3, (s0 + s1) / 2, f"silicon, 25 µm\n{dr['si'] * 1000:.0f} mK", va="center", fontsize=10,
                color=C["quiet"], linespacing=1.1)
        tot = dr["bsp"] + dr["bond"] + dr["beol"]
        ax.set_title(ttl, loc="left", color=tc, fontsize=14)
        ax.text(0, -0.55, f"3 films: {tot * 1000:.0f} mK per period   ·   period R'' = {R:.2f} K·mm²/W",
                fontsize=10.5, color=C["ink"], va="top")
        ax.set_xlim(-0.2, Wd + 4.6); ax.set_ylim(-1.3, pos["si"][1] + 0.1)
    fig.text(0.5, 0.005, "Same heat flow in both (hottest column of the 16-high stack, average per die period). "
             "With AlN the heat crosses the films with a 6x smaller temperature step.",
             ha="center", fontsize=9, color=C["quiet"])
    fig.savefig("figs/v2/swap.png")
    plt.close(fig)


# ---------------------------------------------------------------- measurement map
ITEMS = [
    (1, "AlN cross-plane k, 50–500 nm, made at up to 400 °C", "TDTR / FDTR thickness series; 3ω"),
    (2, "Cu (TaN barrier) / AlN interface", "TDTR on Cu/TaN/AlN/Si"),
    (3, "AlN/Si interface; AlN vs SiCN caps", "TDTR on cap stacks"),
    (4, "AlN in-plane k", "in-plane TDTR or membrane"),
    (5, "AlN–AlN bonded interface", "TDTR across a bonded pair; blade test"),
    (6, "Resistance of one whole period", "two-die stack: heater, sensors, cold block"),
    (7, "TSV liner wrap conductance (low priority)", "planar TDTR proxy"),
]


def fig_measure():
    fig = plt.figure(figsize=(13, 6.2))
    ax = fig.add_axes([0.02, 0.05, 0.5, 0.86])
    pos, tx, tl = draw_period(ax, C["aln"], "#13695b", "#7cc7b8")
    s0, s1 = pos["si"]
    b0, b1 = pos["beol"]

    def tag(n, x, y, tx_=None, ty=None):
        if tx_ is not None:
            ax.plot([x, tx_], [y, ty], color=C["ink"], lw=1.1, zorder=9)
            x, y = tx_, ty
        ax.add_patch(Circle((x, y), 0.3, fc=C["ink"], ec="white", lw=1.5, zorder=10))
        ax.text(x, y, str(n), color="white", ha="center", va="center", fontsize=11, weight="bold", zorder=11)

    tag(1, 2.3, b0 + 0.82, -0.9, b0 + 0.82)                          # film k: BEOL dielectric
    tag(1, 2.3, (pos["bsp"][0] + pos["bsp"][1]) / 2, -0.9, (pos["bsp"][0] + pos["bsp"][1]) / 2)
    tag(2, 3.1, b0 + 1.0, 3.6, s0 + 1.1)                            # Cu line / AlN
    tag(3, 1.4, b0 + 1.42, 1.4, s0 + 1.1)                           # cap interface
    ax.add_patch(FancyArrowPatch((4.6, b0 + 0.45), (5.9, b0 + 0.45), arrowstyle="<|-|>", mutation_scale=12, lw=1.6,
                                 color="white", zorder=9))
    tag(4, 5.25, b0 + 0.45, 5.25, s0 + 1.1)                         # in-plane
    zb = sum(pos["bond"]) / 2
    ax.plot([0, Wd], [zb] * 2, color="white", lw=1.6, ls=(0, (3, 2)), zorder=6)
    tag(5, 8.9, zb, Wd + 0.6, zb)           # bonded interface
    tag(7, tx - tl, s0 + 2.4, 8.2, s0 + 2.4)                        # liner
    # 6: bracket over the whole period
    x6 = Wd + 0.6
    ax.plot([x6 - 0.15, x6, x6, x6 - 0.15], [pos["bsp"][0], pos["bsp"][0], s1, s1], color=C["ink"], lw=1.6)
    tag(6, x6, s1 - 0.6, x6 + 0.0, (pos["bsp"][0] + s1) / 2 + 0.9)
    ax.set_xlim(-1.5, Wd + 1.2); ax.set_ylim(-0.1, s1 + 0.1)
    ax.set_title("What we measure, and where it sits in the die period", loc="left", fontsize=14)
    # list
    lx = fig.add_axes([0.55, 0.05, 0.43, 0.86]); lx.axis("off")
    for i, (n, what, how) in enumerate(ITEMS):
        y = 0.94 - i * 0.135
        lx.add_patch(Circle((0.03, y), 0.026, transform=lx.transAxes, fc=C["ink"], ec="none"))
        lx.text(0.03, y, str(n), transform=lx.transAxes, color="white", ha="center", va="center", fontsize=11,
                weight="bold")
        lx.text(0.09, y + 0.018, what, transform=lx.transAxes, fontsize=11.5, weight="bold", va="center",
                color=C["quiet"] if n == 7 else C["ink"])
        lx.text(0.09, y - 0.035, how, transform=lx.transAxes, fontsize=10, va="center", color=C["quiet"])
    fig.savefig("figs/v2/measure.png")
    plt.close(fig)


if __name__ == "__main__":
    fig_swap(); fig_measure()
    for k in ("hb_sio2", "hb_all"):
        print(k, {a: round(b * 1000, 1) for a, b in period_drops(k).items()})
