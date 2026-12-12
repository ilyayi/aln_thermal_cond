"""Figures from the 16-high heavy runs (stack16.py -> results/stack16/*.npz), proposal look (docstyle).
    python fig_stack16.py      -> figs/v2/stack_profile.png, stack_maps.png, stack_drops.png, stack_cases.png
"""
import json
import os

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

from docstyle import C, plt

R = "results/stack16"
os.makedirs("figs/v2", exist_ok=True)


def load(k):
    fn = f"{R}/{k}.npz"
    if not os.path.exists(fn):
        return None
    d = dict(np.load(fn, allow_pickle=False))
    d["lay"] = json.loads(str(d["lay"]))
    d["title"] = str(d["title"])
    return d


D = {k: load(k) for k in ("today", "hb_sio2", "hb_liner", "hb_bsp", "hb_beol", "hb_all", "hb_all_k5", "hb_all_k60")}
GROUP = {"bsp": "backside film", "bond": "bond layer", "beol": "wiring (BEOL)", "si": "silicon", "bsi": "base die",
         "bbeol": "base die"}
GCOL = {"silicon": C["si_edge"], "wiring (BEOL)": "#e9572f", "bond layer": "#f4a53a", "backside film": "#f7c873",
        "base die": C["base"], "TIM + cold plate": C["plate"]}
LBL = {"today": "Today: µbumps + underfill,\nSiO₂-type films", "hb_sio2": "Hybrid bond,\nSiO₂-type films",
       "hb_liner": "+ AlN TSV liner only", "hb_bsp": "+ AlN backside & bond films",
       "hb_beol": "+ AlN in the wiring (BEOL)", "hb_all": "Hybrid bond,\nAlN in all films",
       "hb_all_k5": "all AlN, film k = 5", "hb_all_k60": "all AlN, film k = 60"}
SHORT = {"today": "Today (µbumps + underfill)", "hb_sio2": "Hybrid bond, SiO₂ films", "hb_all": "Hybrid bond, AlN films"}
CCOL = {"today": C["mold"], "hb_sio2": C["sio2"], "hb_all": C["aln"]}
TMAP = LinearSegmentedColormap.from_list("heat", ["#1d3557", "#2a6f97", "#61a5c2", "#f1e3a0", "#f4a53a", "#e9572f", "#9d0208"])


def kind(nm):
    for pre in ("bbeol", "bsi", "bsp", "bond", "beol", "si"):
        if nm.startswith(pre):
            return pre
    return nm


def drops(d):
    """Vertical temperature drop across each layer along the hot column, grouped by layer type."""
    z, T = d["zc"], d["prof_hot"]
    Tz = lambda v: float(np.interp(v, z, T))
    out = {}
    for nm, a, b in d["lay"]:
        k = kind(nm)
        if k == "bsi":                     # count from the device layer (bottom 2 um) upward
            a = a + 1.0
        if k == "bbeol":
            continue
        g = GROUP[k]
        out[g] = out.get(g, 0.0) + Tz(a) - Tz(b)
    out["TIM + cold plate"] = Tz(d["lay"][-1][2])
    return out


def shade_films(ax, d, horiz=False, alpha=0.55):
    for nm, a, b in d["lay"]:
        k = kind(nm)
        if k in ("bsp", "bond", "beol"):
            col = {"bsp": "#f7c873", "bond": "#f4a53a", "beol": "#e9572f"}[k]
            (ax.axvspan if horiz else ax.axhspan)(a, b, color=col, alpha=alpha, lw=0, zorder=0)


# ---------------------------------------------------------------- 1. temperature profile up the stack
def fig_profile():
    keys = [k for k in ("today", "hb_sio2", "hb_all") if D[k] is not None]
    if not keys:
        return
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 6.2), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.28))
    ref = D["hb_sio2"] or D[keys[0]]
    shade_films(ax, ref, alpha=0.35)
    for k in keys:
        d = D[k]
        ax.plot(d["prof_hot"], d["zc"], color=CCOL[k], lw=2.6, label=SHORT[k])
        ax.plot(d["prof_hot"][0:1], [0], "o", color=CCOL[k])
    ax.set_ylim(0, max(D[k]["zc"].max() for k in keys) * 1.02)
    ax.set_xlim(0, 46)
    ax.set_xlabel("Temperature rise above the coolant, K")
    ax.set_ylabel("Height in the stack, µm  (base die at the bottom)")
    ax.set_title("Temperature along the hottest column, base die to lid", loc="left")
    ax.fill_between([], [], color="#f4a53a", alpha=0.5, label="the 3 films of each die period")
    ax.legend(loc="upper right", frameon=False, fontsize=9.5)
    # one die period, magnified: die 0 (first core die above the base die)
    lay = {nm: (a, b) for nm, a, b in ref["lay"]}
    z0, z1 = lay["bsi"][1] - 4.0, lay["si0"][0] + 6.0
    for k in [k for k in ("hb_sio2", "hb_all") if D[k] is not None]:
        d = D[k]
        L = {nm: (a, b) for nm, a, b in d["lay"]}
        m = (d["zc"] >= z0) & (d["zc"] <= z1)
        Tref = np.interp(z1, d["zc"], d["prof_hot"])
        dT = np.interp(L["bsp0"][0], d["zc"], d["prof_hot"]) - np.interp(L["beol0"][1], d["zc"], d["prof_hot"])
        bx.plot(d["prof_hot"][m] - Tref, d["zc"][m], color=CCOL[k], lw=2.8, label=f"{SHORT[k]}: {dT:.2f} K across the films")
    for nm in ("bsp0", "bond0", "beol0"):
        a, b = lay[nm]
        bx.axhspan(a, b, color={"bsp0": "#f7c873", "bond0": "#f4a53a", "beol0": "#e9572f"}[nm], alpha=0.45, lw=0)
        bx.text(0.98, (a + b) / 2, {"bsp0": "backside film", "bond0": "bond layer", "beol0": "wiring (BEOL)"}[nm],
                transform=bx.get_yaxis_transform(), ha="right", va="center", fontsize=9, color=C["ink"])
    bx.text(0.98, (lay["bsi"][1] - 3), "base die silicon", transform=bx.get_yaxis_transform(), ha="right", va="center",
            fontsize=9, color=C["quiet"])
    bx.text(0.98, (lay["si0"][0] + 3), "DRAM die 1 silicon", transform=bx.get_yaxis_transform(), ha="right",
            va="center", fontsize=9, color=C["quiet"])
    bx.set_ylim(z0, z1)
    bx.set_xlabel("Temperature rise relative to DRAM die 1, K")
    bx.set_title("Zoom: the first die period", loc="left")
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), frameon=False, fontsize=9.5)
    bx.set_ylabel("Height, µm")
    fig.savefig("figs/v2/stack_profile.png")
    plt.close(fig)


# ---------------------------------------------------------------- 2. x-z temperature maps
def fig_maps():
    keys = [k for k in ("hb_sio2", "hb_all") if D[k] is not None]
    if not keys:
        return
    vmax = max(D[k]["T1"].max() for k in keys)
    vmin = min(D[k]["T1"].min() for k in keys)
    fig, axs = plt.subplots(len(keys), 1, figsize=(11, 3.0 * len(keys) + 0.8), squeeze=False,
                            gridspec_kw=dict(hspace=0.35))
    for ax, k in zip(axs[:, 0], keys):
        d = D[k]
        pm = ax.pcolormesh(d["xe"] / 1000, d["ze"], d["T1"].T, cmap=TMAP, vmin=vmin, vmax=vmax, shading="flat",
                           rasterized=True)
        for nm, a, b in d["lay"]:
            if kind(nm) == "bsp":
                ax.axhline(a, color="white", lw=0.35, alpha=0.6)
        ax.set_ylabel("height, µm")
        hot = d["T1"].max()
        ax.set_title(f"{LBL[k].replace(chr(10), ' ')}   ·   hottest point {hot:.1f} K above coolant", loc="left",
                     color=CCOL[k])
        ax.set_xlim(0, d["xe"][-1] / 1000)
        p = json.loads(str(d["p"]))
        ax.plot([p["hs"][0] / 1000, p["hs"][1] / 1000], [6, 6], color=C["hot"], lw=5, solid_capstyle="butt")
        ax.text(0.75, 22, "PHY strip (heat source)", ha="center", fontsize=9.5, color="white", weight="bold")
        ax.plot([p["field_x0"] / 1000, p["field_x1"] / 1000], [6, 6], color=C["cu"], lw=5, solid_capstyle="butt")
        ax.text((p["field_x0"] + p["field_x1"]) / 2000, 22, "TSV band", ha="center", fontsize=9.5, color="white", weight="bold")
    axs[-1, 0].set_xlabel("distance from the die edge, mm")
    cb = fig.colorbar(pm, ax=axs[:, 0], fraction=0.025, pad=0.01)
    cb.set_label("temperature rise, K")
    fig.savefig("figs/v2/stack_maps.png")
    plt.close(fig)


# ---------------------------------------------------------------- 3. where the temperature drops
def fig_drops():
    keys = [k for k in ("today", "hb_sio2", "hb_liner", "hb_bsp", "hb_beol", "hb_all") if D[k] is not None]
    if not keys:
        return
    order = ["base die", "backside film", "bond layer", "wiring (BEOL)", "silicon", "TIM + cold plate"]
    fig, ax = plt.subplots(figsize=(11, 0.75 * len(keys) + 1.6))
    for i, k in enumerate(keys[::-1]):
        dd = drops(D[k])
        x = 0.0
        for g in order:
            v = dd.get(g, 0.0)
            ax.barh(i, v, left=x, color=GCOL[g], height=0.66, edgecolor="white", lw=1.2,
                    label=g if i == len(keys) - 1 else None)
            if v > 0.9:
                ax.text(x + v / 2, i, f"{v:.1f}", ha="center", va="center", fontsize=8.5,
                        color="white" if g in ("wiring (BEOL)", "base die", "TIM + cold plate", "silicon") else C["ink"])
            x += v
        ax.text(x + 0.3, i, f"{x:.1f} K", va="center", fontsize=10.5, weight="bold",
                color=C["aln"] if "all" in k else C["ink"])
    ax.set_yticks(range(len(keys)), [LBL[k].replace("\n", " ") for k in keys[::-1]])
    ax.set_xlabel("Temperature drop along the hottest column, K  (sum = peak rise of the base die)")
    ax.legend(ncol=6, loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False, fontsize=9, handlelength=1.1)
    ax.set_title("Where the temperature drops inside a 16-high stack", loc="left", pad=30)
    fig.savefig("figs/v2/stack_drops.png")
    plt.close(fig)


# ---------------------------------------------------------------- 4. hottest DRAM die, all cases
def fig_cases():
    keys = [k for k in ("today", "hb_sio2", "hb_liner", "hb_bsp", "hb_beol", "hb_all") if D[k] is not None]
    if not keys:
        return
    fig, ax = plt.subplots(figsize=(9, 0.62 * len(keys) + 1.2))
    base = D["hb_sio2"]["dram_max"] if D["hb_sio2"] is not None else None
    for i, k in enumerate(keys[::-1]):
        v = float(D[k]["dram_max"])
        col = C["aln"] if k in ("hb_all", "hb_bsp", "hb_beol") else C["sio2"] if k != "today" else C["mold"]
        if k == "hb_liner":
            col = "#9ca3af"
        ax.barh(i, v, color=col, height=0.62)
        txt = f"{v:.1f} K"
        if base is not None and k not in ("hb_sio2", "today"):
            txt += "   (no change)" if abs(v - base) < 0.05 else f"   ({v - base:+.1f})"
        ax.text(v + 0.2, i, txt, va="center", fontsize=10, weight="bold" if k == "hb_all" else None)
        if k == "hb_all" and D["hb_all_k5"] is not None and D["hb_all_k60"] is not None:
            lo, hi = float(D["hb_all_k60"]["dram_max"]), float(D["hb_all_k5"]["dram_max"])
            ax.plot([lo, hi], [i - 0.4] * 2, color=C["ink"], lw=1)
            for v_ in (lo, hi):
                ax.plot([v_, v_], [i - 0.47, i - 0.33], color=C["ink"], lw=1)
    ax.set_yticks(range(len(keys)), [LBL[k].replace("\n", " ") for k in keys[::-1]])
    ax.set_xlabel("Hottest DRAM die (die 1), K above coolant  (stack alone)")
    ax.set_title("16-high stack: what each AlN film buys", loc="left")
    fig.savefig("figs/v2/stack_cases.png")
    plt.close(fig)


if __name__ == "__main__":
    fig_profile(); fig_maps(); fig_drops(); fig_cases()
    for k, d in D.items():
        if d is not None:
            print(f"{k:11s} cells {int(d['cells'])/1e6:.2f}M  dram {float(d['dram_max']):.2f}  base {float(d['base_max']):.2f}  "
                  + "  ".join(f"{g}:{v:.2f}" for g, v in drops(d).items()))
