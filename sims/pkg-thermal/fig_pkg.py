"""Whole-package figures for the proposal (data: pkg3d.py -> results/pkg3d/*.npz).
    python fig_pkg.py   -> figs/v3/pkg_3d.png, pkg_layers.png, pkg_stackup.png, pkg_aln.png
GPU 1000 W + six 16-high HBM4 stacks (30 W each), Si interposer, Cu lid, liquid cold plate at 35 °C.
The model is a quarter of the package (symmetry planes x=0, y=0); figures mirror it to the full package."""
import json

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import FancyArrowPatch, Rectangle

import cowos
import pkg3d
import pkg_micro
from docstyle import C, plt
from fig_stack16 import TMAP
from video3d import Cam, face, fit, line3, text3
import importlib, docstyle
importlib.reload(docstyle)

MM = 1e-3
DROP = LinearSegmentedColormap.from_list("drop", ["#ffffff", "#fde7c4", "#f7b267", "#e9572f", "#9d0208", "#4a0004"])
plt.rcParams.update({"font.family": ["Noto Sans", "DejaVu Sans"], "axes.unicode_minus": True})


class Pkg:
    """One solved package, mirrored to the full footprint, with per-cell vertical drops by layer group."""
    GROUPS = {"cold plate": ("plate",), "TIM2": ("tim2",), "lid": ("lid",), "TIM1": ("tim1",),
              "GPU silicon": ("gpu_si", "gpu_beol"), "DRAM silicon": ("hbm_core",), "base die": ("hbm_base",),
              "DRAM films": ("hbm_bond", "hbm_cbeol")}

    def __init__(self, key, sc="hbm4"):
        d = np.load(f"results/pkg3d/{sc}_{key}.npz")
        self.key, self.sc, self.title = key, sc, str(d["title"])
        self.M = json.loads(str(d["meta"]))
        self.S = json.loads(str(d["summary"]))
        self.Tq, self.Tgq = d["T"].astype(float), d["Tg"].astype(float)
        self.T0q = d["T0"].astype(float)
        self.xeq, self.yeq, self.ze = d["xe"] / MM, d["ye"] / MM, d["ze"] / MM
        self.zc = 0.5 * (self.ze[1:] + self.ze[:-1])
        self.names = list(d["mat_names"])
        self.matq = d["mat"]
        m, *_ = cowos.build({**pkg_micro.SC[sc], **pkg3d.CASES[key][1]})
        self.kzq = m.k[..., 2]
        self.p = self.M["p"]
        self.dropq = self._drops()
        # full-package mirrors
        mx = lambda a: np.concatenate([a[::-1], a], axis=0)
        my = lambda a: np.concatenate([a[:, ::-1], a], axis=1)
        self.T = my(mx(self.Tq))
        self.mat = my(mx(self.matq))
        self.drop = {g: my(mx(v)) for g, v in self.dropq.items()}
        self.xe = np.concatenate([-self.xeq[::-1], self.xeq[1:]])
        self.ye = np.concatenate([-self.yeq[::-1], self.yeq[1:]])
        self.xc, self.yc = 0.5 * (self.xe[1:] + self.xe[:-1]), 0.5 * (self.ye[1:] + self.ye[:-1])

    def _drops(self):
        """Vertical temperature drop held by each layer group, per (x, y) column, from the vertical flux:
        dT_cell = q_z * dz / k_z, with q_z the mean of the fluxes through the cell's lower and upper faces."""
        T, kz, dz = self.Tq, self.kzq, np.diff(self.ze) * MM
        R = dz[None, None, :-1] / (2 * kz[..., :-1]) + dz[None, None, 1:] / (2 * kz[..., 1:])
        qf = (T[..., :-1] - T[..., 1:]) / R                             # W/m2 through internal faces (upward +)
        h = self.p["h_top"]
        qtop = (T[..., -1] - self.p["t_cool"]) / (dz[-1] / (2 * kz[..., -1]) + 1 / h)
        qb = np.concatenate([np.zeros(T.shape[:2] + (1,)), qf], axis=2)
        qt = np.concatenate([qf, qtop[..., None]], axis=2)
        dT = 0.5 * (qb + qt) * dz[None, None, :] / kz
        out = {}
        for g, mats in self.GROUPS.items():
            if g == "cold plate":
                out[g] = qtop / h
                continue
            sel = np.isin(self.matq, [self.names.index(n) for n in mats if n in self.names])
            out[g] = np.where(sel, dT, 0).sum(axis=2)
        return out

    def k_of(self, z_mm):
        return int(np.searchsorted(self.ze, z_mm) - 1)

    def column(self, x, y):
        """Drop by group along the vertical column at (x, y) mm (quarter coords), from the coolant up to the
        hottest point of that column inside a die."""
        i = int(np.searchsorted(self.xeq, x) - 1); j = int(np.searchsorted(self.yeq, y) - 1)
        return {g: float(v[i, j]) for g, v in self.dropq.items()}




def hot_points(P):
    """(x, y) of the GPU maximum and of the hottest DRAM cell (quarter coordinates, mm), and its k."""
    gi = np.unravel_index(np.argmax(np.where(P.matq == P.names.index("gpu_si"), P.Tq, -1e9)), P.Tq.shape)
    di = np.unravel_index(np.argmax(np.where(P.matq == P.names.index("hbm_core"), P.Tq, -1e9)), P.Tq.shape)
    xc, yc = 0.5 * (P.xeq[1:] + P.xeq[:-1]), 0.5 * (P.yeq[1:] + P.yeq[:-1])
    return (xc[gi[0]], yc[gi[1]], gi[2]), (xc[di[0]], yc[di[1]], di[2])


def stackup(P, which):
    """Budget from the coolant to the hottest GPU or DRAM cell: drop in each group below that cell's height."""
    (gx, gy, gk), (dx, dy, dk) = hot_points(P)
    x, y, k = (gx, gy, gk) if which == "gpu" else (dx, dy, dk)
    i = int(np.searchsorted(P.xeq, x) - 1); j = int(np.searchsorted(P.yeq, y) - 1)
    T, kz, dz = P.Tq[i, j], P.kzq[i, j], np.diff(P.ze) * MM
    mats = P.matq[i, j]
    R = dz[:-1] / (2 * kz[:-1]) + dz[1:] / (2 * kz[1:])
    qf = (T[:-1] - T[1:]) / R
    h = P.p["h_top"]
    qtop = (T[-1] - P.p["t_cool"]) / (dz[-1] / (2 * kz[-1]) + 1 / h)
    qb = np.r_[0, qf]; qt = np.r_[qf, qtop]
    dT = 0.5 * (qb + qt) * dz / kz
    dT[k] *= 0.5                                                       # up to the centre of the hot cell
    out = {"cold plate": qtop / h}
    for g, ms in Pkg.GROUPS.items():
        if g == "cold plate":
            continue
        sel = np.isin(mats, [P.names.index(n) for n in ms if n in P.names])
        sel[:k] = False
        out[g] = float(dT[sel].sum())
    tot = P.p["t_cool"] + sum(out.values())
    return out, tot, float(T[k]), (x, y)


def outlines(ax, P, color="k", lw=0.8, alpha=0.7, labels=False):
    gx, gy = P.M["gx"], P.M["gy"]
    hx0, hx1 = P.M["hx"]
    fp = P.p["hbm_fp"]
    ax.add_patch(Rectangle((-gx, -gy), 2 * gx, 2 * gy, fc="none", ec=color, lw=lw, alpha=alpha))
    for s in (-1, 1):
        for yc in (-P.p["hbm_pitch"], 0, P.p["hbm_pitch"]):
            x0 = hx0 if s > 0 else -hx1
            ax.add_patch(Rectangle((x0, yc - fp / 2), fp, fp, fc="none", ec=color, lw=lw, alpha=alpha))
            # PHY strip faces the GPU
            dm = (P.p["hbm_fp"] - P.p["hbm_die"]) / 2
            px = hx0 + dm if s > 0 else -(hx0 + dm + P.p["phy_w"])
            ax.add_patch(Rectangle((px, yc - P.p["hbm_die"] / 2), P.p["phy_w"], P.p["hbm_die"], fc="none",
                                   ec=color, lw=lw * 0.7, alpha=alpha * 0.8, ls=(0, (2, 1.5))))
    if labels:
        ax.text(0, 0, "GPU\n1000 W", ha="center", va="center", fontsize=9, color=color, alpha=0.9)


# ---------------------------------------------------------------- 1. 3D cutaway of the whole package
def fig_3d(P, out="figs/v3/pkg_3d.png"):
    zs = 9.0
    z_int0 = P.M["z"]["int"][0] / MM
    ztop = P.M["zgpu_top"] / MM
    ix = P.M["hx"][1] + P.p["int_margin"]
    iy = max(P.M["gy"], P.M["ycs"][-1] + P.p["hbm_fp"] / 2) + P.p["int_margin"]
    cam = Cam(-62, 30, zs)
    norm = Normalize(35, 108)
    fig = plt.figure(figsize=(15, 8.4))
    ax = fig.add_axes([0.0, 0.0, 0.84, 0.88])
    ax.axis("off")
    n = 900
    xs = np.linspace(-ix, ix, n)
    ys = np.linspace(0, iy, int(n * iy / (2 * ix)))
    zz = np.linspace(z_int0, ztop, 240)
    ii = np.clip(np.searchsorted(P.xe, xs) - 1, 0, len(P.xc) - 1)
    jj = np.clip(np.searchsorted(P.ye, ys) - 1, 0, len(P.yc) - 1)
    kk = np.clip(np.searchsorted(P.ze, zz) - 1, 0, len(P.zc) - 1)
    j0 = int(np.searchsorted(P.ye, 1e-6) - 1) + 0                      # first cell with y > 0
    ktop = P.k_of(ztop - 1e-4)
    top = P.T[np.ix_(ii, jj)][..., ktop].T                             # (ny, nx)
    frontimg = P.T[ii][:, j0, :][:, kk].T                              # (nz, nx)
    sideimg = P.T[ii[-1]][jj][:, kk].T                                 # (nz, ny)
    H = ztop - z_int0
    face(ax, cam, frontimg, (-ix, 0, z_int0), (2 * ix, 0, 0), (0, 0, H), norm=norm, shade=0.92, z=2)
    face(ax, cam, sideimg, (ix, 0, z_int0), (0, iy, 0), (0, 0, H), norm=norm, shade=0.78, z=2)
    face(ax, cam, top, (-ix, 0, ztop), (2 * ix, 0, 0), (0, iy, 0), norm=norm, shade=1.0, z=3)
    ed = dict(color="#334155", lw=0.9, zorder=6)
    line3(ax, cam, [(-ix, 0, z_int0), (ix, 0, z_int0), (ix, iy, z_int0)], **ed)
    line3(ax, cam, [(-ix, 0, ztop), (ix, 0, ztop), (ix, iy, ztop), (-ix, iy, ztop), (-ix, 0, ztop), (-ix, 0, z_int0)], **ed)
    line3(ax, cam, [(ix, 0, z_int0), (ix, 0, ztop)], **ed)
    line3(ax, cam, [(ix, iy, z_int0), (ix, iy, ztop)], **ed)
    # die outlines on the top face
    gx, gy = P.M["gx"], P.M["gy"]
    hx0, hx1 = P.M["hx"]
    fp = P.p["hbm_fp"]
    ol = dict(color="white", lw=1.1, alpha=0.85, zorder=7)
    line3(ax, cam, [(-gx, 0, ztop), (-gx, gy, ztop), (gx, gy, ztop), (gx, 0, ztop)], **ol)
    for s in (-1, 1):
        for yc in (0, P.p["hbm_pitch"]):
            x0, x1 = (hx0, hx1) if s > 0 else (-hx1, -hx0)
            ya, yb = max(0, yc - fp / 2), yc + fp / 2
            line3(ax, cam, [(x0, ya, ztop), (x0, yb, ztop), (x1, yb, ztop), (x1, ya, ztop)] + ([(x0, ya, ztop)] if ya > 0 else []), **ol)
    # layer guides on the front cut
    for nm, z0 in (("interposer", P.M["z"]["int"][0] / MM), ("µbumps", P.M["z"]["ub"][0] / MM)):
        pass
    # callouts
    (gxh, gyh, _), (dxh, dyh, _) = hot_points(P)
    S = P.S
    def callout(P3, txt, dxy, color=C["ink"], ha="left"):
        q = cam.p(P3)[0]
        ax.annotate(txt, q, xytext=(q[0] + dxy[0], q[1] + dxy[1]), fontsize=11, color=color, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", color=color, lw=1.1), zorder=12,
                    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="none", alpha=0.92))
        ax.plot(*q, "o", ms=6, mfc="white", mec=color, mew=1.6, zorder=13)
    callout((0, 6, ztop), f"GPU, 1000 W: {S['T_gpu']:.0f} °C\nits heat leaves up through TIM1, lid and cold plate", (-15, 7.5))
    callout((dxh, 0.4, ztop - 0.25), f"Hottest DRAM: {S['T_dram_max']:.1f} °C\nbottom core die, PHY edge facing the GPU", (6, -5.5),
            color=C["film_bad"])
    callout((hx0 + 5.5, P.p["hbm_pitch"], ztop), "HBM4 stack, 16-high, 30 W\nedge facing the GPU runs hottest", (1, 8))
    callout((-ix + 1.2, 0, (z_int0 + ztop) / 2 - 0.15), "cut face: interposer + dies", (1, -6))
    fit(ax, cam, ((-ix, ix), (0, iy), (z_int0 - 0.2, ztop + 0.3)), pad=0.04)
    ax.set_title("")
    fig.text(0.02, 0.955, "Whole package, lid lifted off: where it gets hot", fontsize=17, weight="bold")
    fig.text(0.02, 0.918, f"{P.title}. GPU 1000 W + six 16-high HBM4 stacks, liquid cold plate at 35 °C. Front face: cut through the GPU centre and the middle stacks. Height ×{zs:.0f}.",
             fontsize=11, color=C["quiet"])
    cax = fig.add_axes([0.87, 0.2, 0.014, 0.55])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=TMAP), cax=cax)
    cb.set_label("temperature, °C")
    cax.axhline(85, color=C["ink"], lw=1.2); cax.text(2.6, 85, "85 °C DRAM limit", va="center", fontsize=9, transform=cax.get_yaxis_transform())
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- 2. which layer holds the heat, where
def fig_layers(P, out="figs/v3/pkg_layers.png"):
    groups = ["cold plate", "TIM2", "lid", "TIM1", "GPU silicon", "DRAM films", "DRAM silicon"]
    vmax = 16.0
    norm = Normalize(0, vmax)
    ix = P.M["hx"][1] + P.p["int_margin"] + 1.5
    iy = 19.0
    fig, axs = plt.subplots(2, 4, figsize=(15.5, 7.6), gridspec_kw=dict(wspace=0.06, hspace=0.32))
    for ax, g in zip(axs.flat, groups):
        v = P.drop[g]
        ax.pcolormesh(P.xe, P.ye, v.T, cmap=DROP, norm=norm, shading="flat", rasterized=True)
        outlines(ax, P, color="#1f2430", lw=0.7, alpha=0.6)
        ax.set_xlim(-ix, ix); ax.set_ylim(-iy, iy); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        mx = float(v.max())
        hot = g in ("TIM1", "cold plate", "DRAM films", "GPU silicon")
        ax.set_title(f"{g}\nup to {mx:.1f} K" + (" (off scale)" if mx > vmax * 1.5 else ""), fontsize=12, loc="left",
                     color=C["film_bad"] if g == "DRAM films" else C["ink"])
    na = axs.flat[-1]; na.axis("off")
    na.text(0.0, 0.95, "How to read it", fontsize=12, weight="bold", va="top", transform=na.transAxes)
    na.text(0.0, 0.8, "Over the GPU, the drop is spread over\ncold plate, TIM2, lid and TIM1: the\npackage-level path, which films cannot fix.\n\n"
            "Over the HBM, the only concentrated\ndrop is the DRAM films at the PHY edge\nfacing the GPU. That strip is where the\nhottest DRAM sits, and where AlN acts.",
            fontsize=10.5, va="top", color=C["ink"], transform=na.transAxes, linespacing=1.35)
    fig.text(0.125, 0.975, "Which layer holds the temperature drop, and where on the package", fontsize=16, weight="bold", va="top")
    fig.text(0.125, 0.93, f"{P.title}. Each map is the temperature drop across one layer, seen from above (dashed: the PHY strip of each stack).",
             fontsize=10.5, color=C["quiet"], va="top")
    cax = fig.add_axes([0.915, 0.18, 0.011, 0.6])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=DROP), cax=cax, extend="max")
    cb.set_label("temperature drop across the layer, K")
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- 3. the temperature budget: GPU vs DRAM, case by case
GCOL = {"cold plate": "#5b9bd5", "TIM2": "#a9cbe8", "lid": "#b9c0c8", "TIM1": "#efdca5", "GPU silicon": "#5865c9",
        "DRAM silicon": "#cfd6df", "base die": "#7f97b5", "DRAM films": C["film_bad"]}


def fig_stackup(Ps, P20, out="figs/v3/pkg_stackup.png"):
    order = ["cold plate", "TIM2", "lid", "TIM1", "GPU silicon", "DRAM silicon", "DRAM films"]
    rows = [("GPU (every case)", Ps["hb_sio2"], "gpu")] + [(Ps[k].title, Ps[k], "dram") for k in ("today", "hb_sio2", "stage1", "stage2", "all")]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(15.5, 5.6), gridspec_kw=dict(width_ratios=[2.25, 1], wspace=0.33))
    for i, (lab, P, which) in enumerate(rows[::-1]):
        dd, tot, Tk, _ = stackup(P, which)
        x = P.p["t_cool"]
        for g in order:
            v = dd.get(g, 0.0)
            if v <= 0.05:
                continue
            ax.barh(i, v, left=x, color=GCOL[g], height=0.64, edgecolor="white", lw=1.0)
            if v > 2.2:
                ax.text(x + v / 2, i, f"{v:.0f}", ha="center", va="center", fontsize=9,
                        color="white" if g in ("cold plate", "GPU silicon", "DRAM films") else C["ink"])
            x += v
        T = P.S["T_gpu"] if which == "gpu" else P.S["T_dram_max"]
        ax.text(x + 0.8, i, f"{T:.1f} °C", va="center", fontsize=11, weight="bold",
                color=C["aln"] if P.key in ("stage1", "stage2", "all") and which == "dram" else C["ink"])
    ax.axvline(85, color=C["ink"], lw=1, ls=(0, (4, 3)))
    ax.text(85.3, len(rows) - 0.45, "85 °C DRAM limit", fontsize=9, color=C["ink"], va="bottom")
    ax.set_yticks(range(len(rows)), [("DRAM · " + r[0]) if r[2] == "dram" else r[0] for r in rows[::-1]])
    ax.set_xlim(30, 118)
    ax.set_xlabel("°C, from the 35 °C coolant up to the hottest point (each bar adds the drop across one layer)")
    for g in order:
        ax.barh([np.nan], [0], color=GCOL[g], label=g)
    ax.legend(ncol=7, loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False, fontsize=9.5, handlelength=1.1)
    ax.set_title("16-high HBM4: the temperature budget, layer by layer", loc="left", pad=28)
    # right: 16-high vs 20-high, staged
    keys = ["hb_sio2", "stage1", "stage2", "all"]
    lab = ["SiO₂-type\nfilms", "Stage 1", "Stage 2", "All AlN"]
    v16 = [Ps[k].S["T_dram_max"] for k in keys]
    v20 = [P20[k].S["T_dram_max"] for k in keys]
    xx = np.arange(len(keys))
    b1 = ax2.bar(xx - 0.19, v16, 0.36, color=[C["sio2"]] + [C["aln"]] * 3, alpha=0.55, label="16-high, 1000 W GPU")
    b2 = ax2.bar(xx + 0.19, v20, 0.36, color=[C["sio2"]] + [C["aln"]] * 3, label="20-high, 1200 W GPU")
    for x_, a, b in zip(xx, v16, v20):
        ax2.text(x_ - 0.19, a + 0.4, f"{a:.1f}", ha="center", fontsize=9)
        ax2.text(x_ + 0.19, b + 0.4, f"{b:.1f}", ha="center", fontsize=9, weight="bold")
    ax2.axhline(85, color=C["ink"], lw=1, ls=(0, (4, 3)))
    ax2.set_ylim(65, 93); ax2.set_xticks(xx, lab)
    ax2.set_ylabel("hottest DRAM, °C")
    ax2.set_title("Staged AlN, 16-high and 20-high", loc="left")
    ax2.text(-0.45, 92.3, "pale: 16-high · solid: 20-high", fontsize=9, color=C["quiet"], va="top")
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- 4. what AlN changes, on the map
def fig_aln(Ps, out="figs/v3/pkg_aln.png"):
    A, B = Ps["hb_sio2"], Ps["all"]
    (_, _, _), (dxh, dyh, dk) = hot_points(A)
    ix = A.M["hx"][1] + A.p["int_margin"] + 1.5
    iy = 19.0
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 5.4), gridspec_kw=dict(wspace=0.08))
    k = dk
    norm = Normalize(50, 80)
    for ax, P, t in ((axs[0], A, "SiO₂-type films"), (axs[1], B, "All films AlN")):
        core = P.mat[:, :, k] == P.names.index("hbm_core")
        ax.add_patch(Rectangle((-P.M["gx"], -P.M["gy"]), 2 * P.M["gx"], 2 * P.M["gy"], fc="#e5e7eb", ec="none"))
        ax.pcolormesh(P.xe, P.ye, np.ma.masked_where(~core, P.T[:, :, k]).T, cmap=TMAP, norm=norm, shading="flat", rasterized=True)
        outlines(ax, P, color=C["ink"], lw=0.7, alpha=0.6, labels=True)
        ax.set_title(f"{t}: hottest DRAM {P.S['T_dram_max']:.1f} °C", loc="left", fontsize=12)
    dT = A.T[:, :, k] - B.T[:, :, k]
    mask = np.isin(A.mat[:, :, k], [A.names.index("hbm_core")])
    dT = np.where(mask, dT, np.nan)
    pm = axs[2].pcolormesh(A.xe, A.ye, dT.T, cmap=LinearSegmentedColormap.from_list("c", ["#e6f4f1", "#7cc7b8", "#1f9e89", "#0b4f45"]),
                           vmin=0, vmax=np.nanmax(dT), shading="flat", rasterized=True)
    outlines(axs[2], A, color=C["ink"], lw=0.7, alpha=0.6, labels=True)
    axs[2].set_title(f"Cooling from AlN, up to {np.nanmax(dT):.1f} K", loc="left", fontsize=12, color=C["aln"])
    for ax in axs:
        ax.set_xlim(-ix, ix); ax.set_ylim(-iy, iy); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
    c1 = fig.add_axes([0.13, 0.08, 0.5, 0.025])
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=TMAP), cax=c1, orientation="horizontal").set_label("bottom DRAM die temperature, °C")
    c2 = fig.add_axes([0.665, 0.08, 0.23, 0.025])
    fig.colorbar(pm, cax=c2, orientation="horizontal").set_label("SiO₂ minus AlN, K (DRAM dies only)")
    fig.text(0.125, 0.98, "What AlN films change: the bottom DRAM die of every stack, seen from above", fontsize=15, weight="bold", va="top")
    fig.text(0.125, 0.92, "The GPU is untouched (107 °C in both). The cooling sits at the PHY edge of each stack, where the base die's heat climbs the stack.",
             fontsize=10.5, color=C["quiet"], va="top")
    fig.subplots_adjust(bottom=0.18, top=0.82)
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- 1b. side cut through the GPU and the hottest stack
def fig_cut(P, out="figs/v3/pkg_cut.png"):
    """x-z section at the y of the hottest DRAM cell: whole package (left), zoom on the GPU-HBM gap (right)."""
    (_, _, _), (dxh, dyh, dk) = hot_points(P)
    j = int(np.searchsorted(P.ye, dyh) - 1)
    Z = P.ze
    T = P.T[:, j, :]
    mat = P.mat[:, j, :]
    air = P.names.index("air")
    Tm = np.ma.masked_where((mat == air) | (P.zc[None, :] < P.M["z"]["int"][0] / MM - 1e-6), T)
    norm = Normalize(35, 108)
    fig = plt.figure(figsize=(14, 11))
    a1 = fig.add_axes([0.04, 0.53, 0.84, 0.37])
    a2 = fig.add_axes([0.04, 0.05, 0.84, 0.37])
    z = {k: (v[0] / MM, v[1] / MM) for k, v in P.M["z"].items()}
    zt, zd0 = P.M["zgpu_top"] / MM, P.M["zd0"] / MM
    hx0, hx1 = P.M["hx"]
    for ax, ex, xl, zl in ((a1, 6.0, (-28, 28), (z["int"][0], z["tim2"][1] + 0.05)), (a2, 5.0, (9.5, 25.4), (z["int"][0], z["lid"][0] + 0.35))):
        ax.pcolormesh(P.xe, Z, Tm.T, cmap=TMAP, norm=norm, shading="flat", rasterized=True)
        ax.set_xlim(*xl); ax.set_ylim(*zl); ax.set_aspect(ex)
        ax.set_yticks([]); ax.tick_params(labelsize=9)
        for s_ in ("left", "top", "right"):
            ax.spines[s_].set_visible(False)
    # isotherms in the zoom
    xc = P.xc; zc = P.zc
    sel = (xc > 9) & (xc < 26)
    cs = a2.contour(xc[sel], zc, np.ma.filled(Tm[sel].T, np.nan), levels=np.arange(60, 110, 4), colors="white", linewidths=0.6, alpha=0.75)
    a2.clabel(cs, fmt="%d", fontsize=7.5, inline_spacing=2)
    # labels, top panel
    lab = dict(fontsize=10, ha="center", va="center", color="white", weight="bold")
    a1.text(0, (zd0 + zt) / 2, "GPU 1000 W", **lab)
    for s_ in (-1, 1):
        a1.text(s_ * (hx0 + hx1) / 2, (zd0 + zt) / 2, "HBM stack", **lab)
    a1.text(0, sum(z["lid"]) / 2, "copper lid", **{**lab, "color": C["ink"]})
    a1.text(27.8, z["tim2"][1] + 0.25, "cold plate on top\n(water, 35 °C)", fontsize=9, va="center", color=C["plate"], weight="bold")
    a1.text(27.8, sum(z["tim1"]) / 2, "TIM1", fontsize=9, va="center", color=C["quiet"])
    a1.text(27.8, sum(z["tim2"]) / 2 + 0.04, "TIM2", fontsize=9, va="center", color=C["quiet"])
    a1.text(27.8, sum(z["int"]) / 2, "interposer", fontsize=9, va="center", color=C["quiet"])
    a1.set_title(f"Side cut through the GPU and a middle HBM stack (height ×6). GPU {P.S['T_gpu']:.0f} °C; its heat spreads through the lid over the HBM.",
                 loc="left", fontsize=12)
    a1.add_patch(Rectangle((9.5, z["int"][0]), 25.4 - 9.5, z["lid"][0] + 0.35 - z["int"][0], fc="none", ec=C["ink"], lw=1.2, ls=(0, (3, 2))))
    # labels, zoom
    a2.set_title("Zoom on the GPU edge and the HBM stack (height ×5), white lines every 4 °C", loc="left", fontsize=12)
    a2.text(11.2, (zd0 + zt) / 2, "GPU", **lab)
    dm = (P.p["hbm_fp"] - P.p["hbm_die"]) / 2
    a2.annotate("", (hx0 + dm, zt + 0.02), xytext=(hx0 + dm + P.p["phy_w"], zt + 0.02),
                arrowprops=dict(arrowstyle="|-|", color=C["ink"], lw=1, mutation_scale=4), annotation_clip=False)
    a2.text(hx0 + dm + P.p["phy_w"] / 2, zt + 0.065, "PHY strip", fontsize=9, ha="center", color=C["ink"])
    a2.text((hx0 + hx1) / 2 + 2.5, (zd0 + zt) / 2 + 0.1, "HBM: 16 DRAM dies + bond films", **lab)
    a2.text(23.2, zd0 + 0.033, "base (logic) die", fontsize=9, ha="center", va="center", color="white")
    a2.plot(dxh, P.zc[dk], "o", ms=8, mfc="none", mec="white", mew=2)
    a2.annotate(f"hottest DRAM {P.S['T_dram_max']:.1f} °C", (dxh, P.zc[dk]), xytext=(dxh + 2.2, zd0 + 0.2), fontsize=10,
                color=C["film_bad"], weight="bold", arrowprops=dict(arrowstyle="-", color=C["film_bad"]), annotation_clip=False,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none"))
    a2.text(19, sum(z["tim1"]) / 2 + 0.17, "TIM1 + lid: GPU heat arrives from the left", fontsize=9.5, ha="center", color=C["ink"])
    a2.set_xlabel("x, mm from the package centre")
    cax = fig.add_axes([0.925, 0.12, 0.012, 0.66])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=TMAP), cax=cax)
    cb.set_label("temperature, °C")
    cax.axhline(85, color=C["ink"], lw=1.2)
    fig.text(0.04, 0.985, f"{P.title}: the vertical heat path, side view", fontsize=16, weight="bold", va="top")
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    import os
    os.makedirs("figs/v3", exist_ok=True)
    Ps = {k: Pkg(k) for k in ("today", "hb_sio2", "stage1", "stage2", "all")}
    P20 = {k: Pkg(k, "hbm4e20") for k in ("hb_sio2", "stage1", "stage2", "all")}
    for k, P in Ps.items():
        g, gt, gT, _ = stackup(P, "gpu"); d, dt, dT, xy = stackup(P, "dram")
        print(k, "GPU", round(gT, 1), {a: round(b, 1) for a, b in g.items()}, "| DRAM", round(dT, 1), round(dt, 1), xy,
              {a: round(b, 1) for a, b in d.items()}, "| split", P.S.get("hbm_dT_stack_phy"))
    fig_3d(Ps["hb_sio2"]); fig_cut(Ps["hb_sio2"]); fig_layers(Ps["hb_sio2"]); fig_stackup(Ps, P20); fig_aln(Ps)
