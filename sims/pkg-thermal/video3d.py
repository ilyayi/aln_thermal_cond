"""3D video: heat in a 16-high HBM stack, traditional design (SiO2-type films) first, then AlN films.
    python video3d.py render        -> video/stack3d.mp4  (4 scenes, ~36 s)
    python video3d.py still N ...   -> video/v3d/still_N.png (test frames)
Scenes: 1 traditional stack heating up, with the temperature profile up the hottest column;
2 zoom into two die periods (true scale) to show where the heat gets stuck; 3 traditional vs AlN
heating up side by side; 4 the same zoom side by side.
Data from video3d_sim.py (video/v3d/CASE.npz).  The model is one TSV row of a periodic array, so tiling
it by mirroring in y is exact.  Orthographic projection in plain matplotlib: each box face is an image
mapped by an affine transform."""
import json, os, subprocess, sys
from multiprocessing import Pool

import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Polygon
from matplotlib.transforms import Affine2D

from docstyle import C, plt
from fig_period import period_drops
from fig_stack16 import TMAP
from matplotlib.colors import LinearSegmentedColormap

DROPMAP = LinearSegmentedColormap.from_list("drop", ["#f2f6fb", "#b9d3ea", "#6f9fd0", "#3d63a8", "#2b2f73"])

FFMPEG = "ffmpeg"
CASES = [("hb_sio2", "Traditional: SiO₂-type films", C["sio2"]), ("hb_all", "With AlN films", "#3cc7ad")]
BG, FG, DIM, EDGE = "#0d1117", "#e6edf3", "#8b949e", "#c9d1d9"
FILM = "#f4a53a"
VMAX = 21.0
NORM = Normalize(0, VMAX)
FPS = 30
T0, T1 = 1e-5, 0.6
# zoom: two die periods at true scale, at the die edge inside the PHY strip
ZX = (0.0, 0.2)            # mm
ZY = 0.08                  # mm (two TSV pitches deep)
ZZ = ("si0", "si2")        # from the middle of core die 1 to the middle of core die 3
ZSPAN = 0.9                # K, colour span of the zoom (relative to the bottom of the view)
plt.rcParams.update({"font.family": ["Noto Sans", "DejaVu Sans"], "axes.unicode_minus": True, "text.color": FG, "figure.facecolor": BG, "savefig.facecolor": BG, "savefig.bbox": None})

SCENES = [("solo", 360), ("zoom", 180), ("duo", 360), ("zoom2", 210)]


def scene_of(i):
    for name, n in SCENES:
        if i < n:
            return name, i, n
        i -= n
    return SCENES[-1][0], SCENES[-1][1] - 1, SCENES[-1][1]


def t_grow(i, n_grow):
    if i >= n_grow:
        return T1
    return 10 ** (np.log10(T0) + (np.log10(T1) - np.log10(T0)) * i / (n_grow - 1))


def fmt_t(t):
    return f"{t * 1e6:.0f} µs" if t < 1e-3 else f"{t * 1e3:.1f} ms" if t < 0.1 else f"{t * 1e3:.0f} ms"


def ease(s):
    s = float(np.clip(s, 0, 1))
    return s * s * (3 - 2 * s)


# ------------------------------------------------------------------ data
class Case:
    def __init__(self, key):
        d = np.load(f"video/v3d/{key}.npz")
        self.key = key
        self.t = d["t"]
        for k in ("F", "B", "top", "x0", "planes", "die_max"):
            setattr(self, k, d[k])
        self.xe, self.ye, self.ze = d["xe"] / 1000, d["ye"] / 1000, d["ze"] / 1000      # mm
        self.xc, self.zc = 0.5 * (self.xe[1:] + self.xe[:-1]), 0.5 * (self.ze[1:] + self.ze[:-1])
        self.lay = {nm: (a / 1000, b / 1000) for nm, a, b in json.loads(str(d["lay"]))}
        self.kz = list(d["kz"])
        self.W, self.H, self.Hy = self.xe[-1], self.ze[-1], self.ye[-1]
        self.L = 2 * self.Hy * 20                                         # 20 pitches = 0.8 mm
        self.lt = np.log10(np.maximum(self.t, 1e-12))
        self.hot = int(np.argmax(self.B[-1][:, np.searchsorted(self.zc, self.mid("si0"))]))
        self.films = [(self.lay[f"bsp{i}"][0], self.lay[f"beol{i}"][1]) for i in range(16)]

    def mid(self, nm):
        a, b = self.lay[nm]
        return 0.5 * (a + b)

    def at(self, t):
        """Linear interpolation in log-time between saved frames (t = 0 frame is all zeros)."""
        if t <= self.t[1]:
            j, w = 0, t / self.t[1]
        else:
            lt = np.log10(t)
            j = int(np.clip(np.searchsorted(self.lt, lt) - 1, 1, len(self.t) - 2))
            w = float(np.clip((lt - self.lt[j]) / (self.lt[j + 1] - self.lt[j]), 0, 1))
        return {k: (1 - w) * getattr(self, k)[j] + w * getattr(self, k)[j + 1]
                for k in ("F", "B", "top", "x0", "planes", "die_max")}

    # nearest-cell index maps (exact cell values -> crisp films)
    def ixs(self, x0, x1, n):
        s = np.linspace(x0, x1, n)
        return np.clip(np.searchsorted(self.xe, s, side="right") - 1, 0, len(self.xe) - 2)

    def izs(self, z0, z1, n):
        s = np.linspace(z0, z1, n)
        return np.clip(np.searchsorted(self.ze, s, side="right") - 1, 0, len(self.ze) - 2)

    def iys(self, L, n):
        ym = np.mod(np.linspace(0, L, n), 2 * self.Hy)
        ym = np.where(ym > self.Hy, 2 * self.Hy - ym, ym)                 # mirror tiling
        return np.clip(np.searchsorted(self.ye, ym, side="right") - 1, 0, len(self.ye) - 2)


# ------------------------------------------------------------------ projection
class Cam:
    def __init__(self, az, el, zs=1.0):
        a, e = np.radians(az), np.radians(el)
        self.c = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
        self.r = np.array([-np.sin(a), np.cos(a), 0.0])
        self.u = np.cross(self.c, self.r)
        self.zs = zs

    def p(self, P):
        P = np.atleast_2d(np.asarray(P, float)) * np.array([1, 1, self.zs])
        return np.c_[P @ self.r, P @ self.u]


def face(ax, cam, img, P0, E1, E2, norm=NORM, shade=1.0, z=1, cmap=TMAP):
    """Map an (nt, ns) value image onto the parallelogram P0 + s E1 + t E2."""
    rgba = cmap(norm(img))
    rgba[..., :3] *= shade
    o, a, b = cam.p(P0)[0], cam.p(np.add(P0, E1))[0], cam.p(np.add(P0, E2))[0]
    M = np.array([[a[0] - o[0], b[0] - o[0], o[0]], [a[1] - o[1], b[1] - o[1], o[1]], [0, 0, 1]])
    im = ax.imshow(rgba, origin="lower", extent=(0, 1, 0, 1), interpolation="antialiased", zorder=z)
    im.set_transform(Affine2D(M) + ax.transData)


def line3(ax, cam, pts, **kw):
    q = cam.p(pts)
    ax.plot(q[:, 0], q[:, 1], **kw)


def text3(ax, cam, P, s, **kw):
    q = cam.p(P)[0]
    ax.text(q[0], q[1], s, **kw)


def fit(ax, cam, box, pad=0.06):
    (x0, x1), (y0, y1), (z0, z1) = box
    q = cam.p([(x, y, z) for x in (x0, x1) for y in (y0, y1) for z in (z0, z1)])
    dx, dy = np.ptp(q[:, 0]), np.ptp(q[:, 1])
    ax.set_xlim(q[:, 0].min() - pad * dx, q[:, 0].max() + pad * dx)
    ax.set_ylim(q[:, 1].min() - pad * dy, q[:, 1].max() + pad * dy)
    ax.set_aspect("equal"); ax.axis("off")


def box_edges(ax, cam, x0, x1, L, z0, z1, **kw):
    for pts in ([(x0, 0, z0), (x1, 0, z0), (x1, 0, z1), (x0, 0, z1), (x0, 0, z0)],
                [(x0, 0, z1), (x0, L, z1), (x1, L, z1), (x1, 0, z1)], [(x0, 0, z0), (x0, L, z0), (x0, L, z1)]):
        line3(ax, cam, pts, **kw)


# ------------------------------------------------------------------ the whole stack
def draw_block(ax, cam, cs, fr, labels=True, zoombox=0.0):
    W, H, L = cs.W, cs.H, cs.L
    ix, iz, iy = cs.ixs(0, W, 1200), cs.izs(0, H, 560), cs.iys(L, 500)
    face(ax, cam, fr["F"][ix][:, iz].T, (0, 0, 0), (W, 0, 0), (0, 0, H))
    face(ax, cam, fr["top"][ix][:, iy].T, (0, 0, H), (W, 0, 0), (0, L, 0))
    face(ax, cam, fr["x0"][iy][:, iz].T, (0, 0, 0), (0, L, 0), (0, 0, H), shade=0.78)
    box_edges(ax, cam, 0, W, L, 0, H, color=EDGE, lw=0.9, alpha=0.8, zorder=5)
    for nm in [f"si{i}" for i in range(16)]:                      # faint die boundaries
        a = cs.lay[nm][0]
        line3(ax, cam, [(W, 0, a), (0, 0, a), (0, L, a)], color="white", lw=0.4, alpha=0.2, zorder=4)
    g = 0.035                                                     # cold plate above
    pl = cam.p([(0, 0, H + g), (W, 0, H + g), (W, L, H + g), (0, L, H + g)])
    ax.add_patch(Polygon(pl, closed=True, fc=C["plate"], ec="#9cc9f0", lw=0.8, alpha=0.18, zorder=6))
    text3(ax, cam, (W * 0.55, L, H + 0.1), "cold plate on top", color="#9cc9f0", fontsize=10, ha="center", zorder=7)
    if labels:
        line3(ax, cam, [(0, 0, -0.025), (1.5, 0, -0.025)], color=C["heat"], lw=2.5, zorder=7)
        text3(ax, cam, (0.75, 0, -0.3), "PHY strip in the base die: the heat source", color=DIM, fontsize=9.5,
              ha="center", va="top", zorder=7)
        line3(ax, cam, [(1.7, 0, -0.025), (2.3, 0, -0.025)], color=C["cu"], lw=2.5, zorder=7)
        text3(ax, cam, (2.0, 0, -0.3), "TSV band", color=C["cu"], fontsize=9.5, ha="center", va="top", zorder=7)
        text3(ax, cam, (W + 0.05, 0, H / 2), "16 DRAM dies\non a base die", color=DIM, fontsize=9.5, va="center",
              zorder=7)
    if zoombox > 0:                                              # where scene 2 zooms in
        z0, z1 = cs.mid(ZZ[0]), cs.mid(ZZ[1])
        box_edges(ax, cam, ZX[0], ZX[1], ZY, z0, z1, color="white", lw=1.8, alpha=zoombox, zorder=8)


def block_box(cs):
    return (0, cs.W), (0, cs.L), (-0.32, cs.H + 0.15)


# ------------------------------------------------------------------ two die periods, true scale
def zoom_ref(cs):
    """Steady temperature at the bottom of the zoom (colour reference)."""
    fr = cs.at(T1)
    k = cs.izs(cs.mid(ZZ[0]), cs.mid(ZZ[0]), 1)[0]
    return float(fr["F"][cs.ixs(*ZX, 50)][:, k].mean())


def draw_zoom(ax, cam, cs, fr, ref, labels=1.0, film="films", fc=None):
    x0, x1 = ZX
    z0, z1 = cs.mid(ZZ[0]), cs.mid(ZZ[1])
    nrm = Normalize(0, ZSPAN)
    zk = dict(norm=nrm, cmap=DROPMAP)
    ix, iz, iy = cs.ixs(x0, x1, 600), cs.izs(z0, z1, 900), cs.iys(ZY, 300)
    rel = lambda a: ref - a                                       # how far the temperature has dropped
    face(ax, cam, rel(fr["F"][ix][:, iz].T), (x0, 0, z0), (x1 - x0, 0, 0), (0, 0, z1 - z0), **zk)
    top = fr["planes"][:, :, 1 + int(ZZ[1][2:])]                  # planes: base die, then core dies 0..15
    face(ax, cam, rel(top[ix][:, iy].T), (x0, 0, z1), (x1 - x0, 0, 0), (0, ZY, 0), **zk)
    face(ax, cam, rel(fr["x0"][iy][:, iz].T), (x0, 0, z0), (0, ZY, 0), (0, 0, z1 - z0), shade=0.78, **zk)
    box_edges(ax, cam, x0, x1, ZY, z0, z1, color=EDGE, lw=0.9, alpha=0.8, zorder=5)
    if labels <= 0:
        return
    for i in (1, 2):
        a, b = cs.films[i]
        q = [(x1, 0, a), (x1, 0, b)]
        line3(ax, cam, q, color=fc or FILM, lw=4, alpha=labels, zorder=8, solid_capstyle="butt")
        text3(ax, cam, (x1 + 0.006, 0, 0.5 * (a + b)), f"{film}  5 µm", color=fc or FILM, fontsize=11, weight="bold",
              va="center", alpha=labels, zorder=8)
        s0, s1 = cs.lay[f"si{i}"]
        text3(ax, cam, (x1 + 0.006, 0, 0.5 * (s0 + min(s1, z1))), "silicon  25 µm", color=DIM, fontsize=11,
              va="center", alpha=labels, zorder=8)


def zoom_box(cs):
    return (ZX[0], ZX[1] + 0.07), (0, ZY), (cs.mid(ZZ[0]), cs.mid(ZZ[1]))


# ------------------------------------------------------------------ 2D panels
def axis_dark(ax):
    ax.set_facecolor(BG)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#30363d")
    ax.tick_params(colors=DIM, labelsize=9.5)


def colorbar(fig, rect, norm=NORM, ticks=(0, 5, 10, 15, 20), title="temperature rise above the cold plate, K",
             cmap=TMAP):
    cax = fig.add_axes(rect)
    g = np.linspace(norm.vmin, norm.vmax, 256)[None, :]
    cax.imshow(cmap(norm(g)), aspect="auto", extent=(norm.vmin, norm.vmax, 0, 1))
    cax.set_yticks([]); cax.tick_params(colors=DIM, labelsize=9)
    for s in cax.spines.values():
        s.set_visible(False)
    cax.set_xticks(ticks)
    cax.set_title(title, color=DIM, fontsize=9.5, pad=3)


def profile(fig, rect, cs, fr, tc):
    """Temperature up the hottest column (between TSV rows)."""
    ax = fig.add_axes(rect); axis_dark(ax)
    z = cs.zc * 1000
    for a, b in cs.films:
        ax.axhspan(a * 1000, b * 1000, color=FILM, alpha=0.28, lw=0)
    ax.plot(cs.B[-1][cs.hot], z, color=tc, lw=1, alpha=0.3)
    ax.plot(fr["B"][cs.hot], z, color=tc, lw=2.4)
    ax.set_xlim(0, VMAX + 1); ax.set_ylim(0, cs.H * 1000)
    ax.set_xlabel("temperature rise, K", color=DIM, fontsize=10); ax.set_ylabel("height in the stack, µm", color=DIM,
                                                                                 fontsize=10)
    ax.set_title("up the hottest column", color=FG, fontsize=12, loc="left", pad=6)
    ax.text(0.03, 0.98, "orange bands = the thin dielectric films\nbetween dies (5 µm of every 30 µm)",
            transform=ax.transAxes, color=FILM, fontsize=9.5, ha="left", va="top")
    return ax


def zoom_profile(fig, rect, cases, refs, alphas=None):
    """Temperature step by step through the two periods of the zoom, relative to its bottom."""
    ax = fig.add_axes(rect); axis_dark(ax)
    cs = cases[0][0]
    z0, z1 = cs.mid(ZZ[0]) * 1000, cs.mid(ZZ[1]) * 1000
    for i in (1, 2):
        a, b = cs.films[i]
        ax.axhspan(a * 1000, b * 1000, color=FILM, alpha=0.28, lw=0)
    ixm = int(np.argmin(np.abs(cs.xc - 0.5 * sum(ZX))))
    for (cs, tc), ref in zip(cases, refs):
        fr = cs.at(T1)
        ax.plot(ref - fr["F"][ixm], cs.zc * 1000, color=tc, lw=2.6)
    ax.set_ylim(z0, z1); ax.set_xlim(-0.03, ZSPAN)
    ax.set_xlabel("temperature drop from the bottom of the zoom, K", color=DIM, fontsize=10)
    ax.set_ylabel("height, µm", color=DIM, fontsize=10)
    return ax


def chart(fig, rect, data, t):
    ax = fig.add_axes(rect); axis_dark(ax)
    for (key, ttl, tc), cs in zip(CASES, data):
        y = cs.die_max.max(axis=1)
        ax.plot(cs.t[1:], y[1:], color=tc, lw=1.2, alpha=0.3)
        m = cs.t <= t
        tt = np.r_[cs.t[m][1:], t]
        yy = np.r_[y[m][1:], np.interp(np.log10(t), cs.lt[1:], y[1:])]
        ax.plot(tt, yy, color=tc, lw=2.4)
        ax.plot([t], [yy[-1]], "o", color=tc, ms=6)
        ax.text(1.01, yy[-1], f"{yy[-1]:.1f} K", transform=ax.get_yaxis_transform(), color=tc, fontsize=11,
                weight="bold", va="top" if key == "hb_all" else "bottom")      # SiO2 is always the hotter one
    ax.set_xscale("log"); ax.set_xlim(T0, T1); ax.set_ylim(0, VMAX + 1)
    ax.axvline(t, color=DIM, lw=0.8, alpha=0.5)
    ax.set_xticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1]); ax.set_xticklabels(["10 µs", "0.1 ms", "1 ms", "10 ms", "0.1 s"])
    ax.minorticks_off()
    ax.set_title("hottest DRAM die, K above the cold plate", color=DIM, fontsize=9.5, loc="left", pad=3)


def header(fig, title, sub):
    fig.text(0.03, 0.95, title, fontsize=21, weight="bold", color=FG, va="center")
    fig.text(0.03, 0.905, sub, fontsize=13, color=DIM, va="center")


def card(fig, text, a):
    """Big caption at the start of a scene."""
    if a > 0.01:
        fig.text(0.5, 0.5, text, ha="center", va="center", fontsize=30, weight="bold", color=FG, alpha=a, zorder=50,
                 bbox=dict(boxstyle="round,pad=0.6", fc=BG, ec="#30363d", alpha=0.85 * a))


def card_alpha(i):
    return 1.0 if i < 30 else max(0.0, 1 - (i - 30) / 15)


# ------------------------------------------------------------------ frames
def frame(i, out=None):
    sio2, aln = DATA
    scene, j, n = scene_of(i)
    fig = plt.figure(figsize=(16, 9), dpi=120)
    s = j / (n - 1)
    if scene == "solo":
        t = t_grow(j, n - 40)
        cam = Cam(-128 + 18 * np.sin(np.pi * (s - 0.5)), 22, zs=1.5)
        ax = fig.add_axes([0.0, 0.14, 0.64, 0.72])
        fit(ax, cam, block_box(sio2))
        fr = sio2.at(t)
        draw_block(ax, cam, sio2, fr, zoombox=ease((j - (n - 40)) / 30))
        header(fig, "Traditional HBM stack: how the heat gets out", f"power on at t = 0    ·    t = {fmt_t(t)}")
        profile(fig, [0.72, 0.18, 0.25, 0.66], sio2, fr, C["sio2"])
        colorbar(fig, [0.06, 0.08, 0.3, 0.025])
        fig.text(0.42, 0.06, "Cut open through a row of TSVs. 2.4 mm from the die edge, 0.8 mm along it; "
                 "height ×1.5.", fontsize=9.5, color=DIM)
        card(fig, "1 · Traditional design (SiO₂-type films)", card_alpha(j))
    elif scene == "zoom":
        cam = Cam(-122 + 14 * s, 18 + 4 * s)
        ax = fig.add_axes([0.0, 0.1, 0.62, 0.78])
        fit(ax, cam, zoom_box(sio2))
        draw_zoom(ax, cam, sio2, sio2.at(T1), REFS[0], labels=ease((j - 40) / 30))
        header(fig, "Zoom: two die periods, true scale", "steady state · colour = how far the temperature has dropped "
               "(0.9 K span), so you can see where it drops")
        zp = zoom_profile(fig, [0.7, 0.2, 0.26, 0.62], [(sio2, C["sio2"])], REFS[:1])
        zp.set_title("temperature step by step", color=FG, fontsize=12, loc="left", pad=6)
        colorbar(fig, [0.06, 0.08, 0.3, 0.025], Normalize(0, ZSPAN), (0, 0.2, 0.4, 0.6, 0.8),
                 "temperature drop from the bottom of the zoom, K", DROPMAP)
        d = DROPS["hb_sio2"]
        f, si = (d["bsp"] + d["bond"] + d["beol"]) * 1000, d["si"] * 1000
        a = ease((j - 70) / 30)
        fig.text(0.42, 0.075, f"Per die period:  films {f:.0f} mK  ·  silicon {si:.0f} mK", fontsize=15,
                 weight="bold", color=FILM, alpha=a)
        fig.text(0.42, 0.035, f"The thin films are 1/6 of the height but take {f / (f + si):.0%} of the temperature "
                 "drop: that is the bottleneck.", fontsize=11, color=FG, alpha=a)
        card(fig, "2 · Where the heat gets stuck", card_alpha(j))
    elif scene == "duo":
        t = t_grow(j, n - 60)
        cam = Cam(-128 + 18 * np.sin(np.pi * (s - 0.5)), 24 - 4 * s, zs=1.5)
        for k, ((key, ttl, tc), cs) in enumerate(zip(CASES, DATA)):
            ax = fig.add_axes([0.01 + 0.5 * k, 0.25, 0.48, 0.6])
            fit(ax, cam, block_box(cs))
            draw_block(ax, cam, cs, cs.at(t), labels=(k == 0))
            ax.set_title(ttl, color=tc, fontsize=17, weight="bold", loc="left", pad=2)
        header(fig, "Same stack, same power, same cooling: only the films change",
               f"power on at t = 0    ·    t = {fmt_t(t)}")
        colorbar(fig, [0.06, 0.1, 0.3, 0.025])
        chart(fig, [0.47, 0.06, 0.44, 0.15], DATA, t)
        card(fig, "3 · Now swap the films to AlN", card_alpha(j))
    else:
        cam = Cam(-118 + 8 * s, 20)
        for k, ((key, ttl, tc), cs) in enumerate(zip(CASES, DATA)):
            ax = fig.add_axes([0.02 + 0.37 * k, 0.16, 0.34, 0.7])
            fit(ax, cam, zoom_box(cs))
            draw_zoom(ax, cam, cs, cs.at(T1), REFS[k], film="films" if k == 0 else "AlN films", fc=tc)
            ax.set_title(ttl, color=tc, fontsize=16, weight="bold", loc="left", pad=2)
        header(fig, "Two die periods, side by side", "steady state · colour = temperature drop from the bottom of the view, same 0.9 K span in both")
        zp = zoom_profile(fig, [0.76, 0.22, 0.21, 0.6], [(sio2, C["sio2"]), (aln, "#3cc7ad")], REFS)
        zp.set_title("step by step", color=FG, fontsize=12, loc="left", pad=6)
        colorbar(fig, [0.06, 0.08, 0.25, 0.025], Normalize(0, ZSPAN), (0, 0.4, 0.8),
                 "temperature drop from the bottom of the zoom, K", DROPMAP)
        a = ease((j - 30) / 30)
        ds, da = DROPS["hb_sio2"], DROPS["hb_all"]
        fs = (ds["bsp"] + ds["bond"] + ds["beol"]) * 1000
        fa = (da["bsp"] + da["bond"] + da["beol"]) * 1000
        fig.text(0.36, 0.085, f"films per die period:  {fs:.0f} mK  →  {fa:.0f} mK", fontsize=16, weight="bold",
                 color=FG, alpha=a)
        fig.text(0.36, 0.04, f"over 16 dies: {fs * 16 / 1000:.1f} K  →  {fa * 16 / 1000:.1f} K     ·     hottest DRAM "
                 f"{DMAX['hb_sio2']:.1f} K  →  {DMAX['hb_all']:.1f} K above the cold plate", fontsize=12.5,
                 color="#3cc7ad", alpha=a)
        card(fig, "4 · AlN removes most of the bottleneck", card_alpha(j))
    fig.savefig(out or f"video/v3d/frames/{i:04d}.png", dpi=120)
    plt.close(fig)


DATA = REFS = DROPS = DMAX = None


def _init():
    global DATA, REFS, DROPS, DMAX
    DATA = [Case(k) for k, _, _ in CASES]
    REFS = [zoom_ref(c) for c in DATA]
    DROPS = {k: period_drops(k) for k, _, _ in CASES}             # heavy run, average over the 16 periods
    DMAX = {c.key: float(c.die_max[-1].max()) for c in DATA}


def render():
    n = sum(k for _, k in SCENES)
    os.makedirs("video/v3d/frames", exist_ok=True)
    with Pool(6, initializer=_init) as pool:
        pool.map(frame, range(n), chunksize=6)
    subprocess.run([FFMPEG, "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", "video/v3d/frames/%04d.png",
                    "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-preset", "slow",
                    "-movflags", "+faststart", "video/stack3d.mp4"], check=True)
    print("wrote video/stack3d.mp4", n, "frames")


if __name__ == "__main__":
    if sys.argv[1] == "still":
        _init()
        for i in map(int, sys.argv[2:]):
            frame(i, out=f"video/v3d/still_{i}.png")
    else:
        render()
