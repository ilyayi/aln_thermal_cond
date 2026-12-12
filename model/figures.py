"""Make every figure in figures/ from the planning parameters.
Run: python model/figures.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Polygon, FancyArrowPatch
from scipy.ndimage import gaussian_filter

import params as P
import analysis as A

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 130, "savefig.bbox": "tight"})

HT = P.h_tot()
L_SUB = np.sqrt(P.G_SUB / HT)
C_BARE, C_SIO2 = "#6b6b6b", "#d9822b"
C_ALN = ["#9ecae1", "#4292c6", "#2171b5", "#08306b"]
STRIPS = ([("bare substrate", 0.0, 0.0, C_BARE), ("SiO$_2$ 1 µm", P.T_SIO2, P.K_SIO2, C_SIO2)] +
          [(f"AlN {t*1e6:g} µm", t, k, c) for t, k, c in zip(P.T_ALN, P.K_ALN_PLAN, C_ALN)])


def Ld(t, k, ht=HT):
    return np.sqrt((P.G_SUB + k * t) / ht)


def theta(x, L, th0=P.THETA0_TARGET, span=P.SPAN):
    """Rise along a strip with the cold clamp (room temperature) at x = span."""
    return th0 * np.sinh((span - x) / L) / np.sinh(span / L)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name)); plt.close(fig); print("wrote figures/" + name)


# ------------------------------------------------------------------ 1. setup schematic
def fig_setup():
    fig = plt.figure(figsize=(13, 6.2))
    ax = fig.add_axes([0, 0, 0.72, 1]); ax.set_xlim(-3.2, 12.2); ax.set_ylim(0, 8.4); ax.axis("off")
    box = lambda x0, y0, x1, y1, fc, ec="k", lw=1, **kw: ax.add_patch(
        Rectangle((x0, y0), x1 - x0, y1 - y0, fc=fc, ec=ec, lw=lw, **kw))
    txt = lambda x, y, s, **kw: ax.text(x, y, s, fontsize=kw.pop("fs", 8.5), **kw)
    # chamber
    ax.add_patch(FancyBboxPatch((0.9, 0.7), 8.2, 4.6, boxstyle="round,pad=0.05,rounding_size=0.25",
                                fc="#f2f2f2", ec="#444", lw=2))
    txt(1.1, 4.95, "vacuum chamber, < 0.3 Pa (calc 8)", color="#444", fs=9)
    box(3.4, 5.22, 6.6, 5.42, "#bfe3f2", ec="#3a8fb7"); txt(6.75, 5.55, "IR window (ZnSe, or thin plastic film)")
    # camera + laptop
    box(4.0, 6.5, 6.0, 7.6, "#333"); box(4.55, 5.75, 5.45, 6.5, "#666")
    txt(3.85, 7.0, "IR camera, 8-14 µm\nclose-up lens ~20 µm/pixel (calc 7)", fs=9, ha="right")
    box(8.3, 6.6, 10.6, 7.6, "white"); txt(8.45, 6.95, "laptop: Python\nanalysis.py", fs=8.5)
    ax.plot([6.0, 8.3], [7.1, 7.1], "k-", lw=1)
    for xs in (3.0, 7.0):
        ax.plot([5.0, xs], [5.75, 3.25], ls="--", color="#c0392b", lw=0.8)
    # base, post, heater
    box(1.1, 0.72, 8.9, 1.0, "#999")
    box(2.25, 1.0, 2.65, 2.35, "#c9ced6"); txt(2.85, 1.45, "Al post 3×3×12 mm\n(heat leak, calc 10)")
    box(1.85, 2.35, 3.05, 2.85, "#8e5a3c"); txt(1.05, 3.75, "47 Ω resistor + Cu clamp")
    box(2.55, 2.85, 3.15, 3.12, "#b87333")
    # strip
    ax.plot([2.9, 7.25], [3.05, 3.05], color="#111", lw=4.5, solid_capstyle="butt")
    ax.plot([2.9, 7.25], [3.0, 3.0], color="#e8c26a", lw=2.0, solid_capstyle="butt")
    txt(3.2, 4.65, "strip: film side up under the black coat, 10 mm free span", fs=8.5)
    txt(3.2, 4.3, r"heat flows along $x$:  $\theta(x)=\theta_0 e^{-x/L_d}$", color="#1f4e79", fs=8.5)
    # cold clamp + spring + post
    box(7.15, 2.8, 7.65, 3.3, "#b0b0b0")
    zz = np.linspace(7.65, 8.55, 13); ax.plot(zz, 3.05 + 0.12 * np.array([0, 1, -1] * 4 + [0]), "k-", lw=1)
    box(8.55, 1.0, 8.75, 3.4, "#c9ced6"); txt(5.9, 1.3, "cold clamp on a light spring\n(keeps the strip taut)", fs=8)
    # radiation arrows
    for xx in (4.0, 4.8, 5.6):
        ax.add_patch(FancyArrowPatch((xx, 3.2), (xx, 3.95), arrowstyle="->", color="#c0392b", mutation_scale=10))
        ax.add_patch(FancyArrowPatch((xx, 2.9), (xx, 2.2), arrowstyle="->", color="#c0392b", mutation_scale=10))
    txt(5.85, 3.55, "h$_{front}$ (black coat)", color="#c0392b"); txt(5.85, 2.4, "h$_{back}$ (bare substrate)", color="#c0392b")
    # thermocouple + electronics
    ax.plot([2.9], [2.98], "o", color="red", ms=4)
    ax.plot([2.9, 2.4, 0.6], [2.98, 3.35, 3.35], color="red", lw=0.8)
    ax.plot([1.85, 0.6], [2.55, 2.55], color="k", lw=1)
    box(-3.0, 2.0, 0.6, 4.0, "white")
    txt(-2.85, 3.85, "Arduino + MOSFET, 12 V supply\nPWM sets the heater power\nthermocouple amplifier\nlogs heater on/off + clamp T", fs=8, va="top")

    # pump
    box(9.6, 0.7, 11.9, 1.7, "white"); txt(9.7, 0.95, "rotary-vane\nrough pump", fs=8.5)
    ax.plot([9.1, 9.6], [1.2, 1.2], "k-", lw=3)
    ax.set_title("Measurement rig, side view (not to scale)", loc="left", fontsize=11)

    # cross-section
    bx = fig.add_axes([0.74, 0.12, 0.25, 0.8]); bx.set_xlim(0, 10); bx.set_ylim(0, 10); bx.axis("off")
    layers = [("black coat (ε$_{front}$ ≈ 0.95)", 0.5, "#111"), ("film: AlN or SiO$_2$\n(none on the bare strip)", 1.3, "#4292c6"),
              ("substrate, bare back face\n(ε$_{back}$ measured)", 3.0, "#e8c26a")]
    y = 6.2
    for name, h, c in layers:
        y -= h; bx.add_patch(Rectangle((1, y), 5, h, fc=c, ec="k", lw=0.6))
        bx.text(6.3, y + h / 2, name, va="center", fontsize=8)
    bx.add_patch(FancyArrowPatch((3.5, 6.3), (3.5, 8.0), arrowstyle="->", color="#c0392b", mutation_scale=12))
    bx.set_ylim(-1, 10)
    bx.add_patch(FancyArrowPatch((3.5, 1.3), (3.5, -0.2), arrowstyle="->", color="#c0392b", mutation_scale=12))
    bx.text(3.9, 7.3, "h$_{front}$ = 4ε$_{front}$σT$^3$", fontsize=8.5, color="#c0392b")
    bx.text(3.9, 0.3, "h$_{back}$ = 4ε$_{back}$σT$^3$", fontsize=8.5, color="#c0392b")
    bx.text(0.2, 6.5, "camera side", fontsize=8.5)
    bx.text(0.2, 9.6, "Strip cross-section (thicknesses not to scale)", fontsize=10)
    save(fig, "fig1_setup.png")


# ------------------------------------------------------------------ 2. expected camera frames
def fig_expected_ir():
    rng = np.random.default_rng(1)
    px = P.PX_TARGET; W, H = 9.6e-3, 12.8e-3          # strips run along the 9.6 mm side of the frame
    nx, ny = int(W / px), int(H / px)
    x = (np.arange(nx) + 0.5) * px; y = (np.arange(ny) + 0.5) * px
    X, Y = np.meshgrid(x, y)
    clamp = 1.5e-3
    pairs = [("SiO$_2$ 1 µm", P.T_SIO2, P.K_SIO2), ("AlN 1 µm", 1e-6, 6.0), ("AlN 4 µm", 4e-6, 9.0)]
    fig, axs = plt.subplots(1, 3, figsize=(12, 5.6), sharey=True, constrained_layout=True)
    for ax, (name, t, k) in zip(axs, pairs):
        Tm = np.zeros((ny, nx)); Tm[:, x < clamp] = P.THETA0_TARGET
        s = X - clamp
        for (yc, L) in [(3.3e-3, L_SUB), (9.5e-3, Ld(t, k))]:     # bare reference + film strip
            m = (s >= 0) & (np.abs(Y - yc) <= 2.5e-3)
            Tm[m] = theta(s[m], L)
        Tm = gaussian_filter(Tm, 0.8) + rng.normal(0, P.NETD, Tm.shape)
        im = ax.imshow(22 + Tm, cmap="inferno", vmin=22, vmax=32.5, extent=[0, W * 1e3, 0, H * 1e3], origin="lower")
        ax.set_title(f"frame: {name} strip + bare strip", fontsize=10)
        ax.text(2.0, 9.5, name, color="w", fontsize=9, va="center"); ax.text(2.0, 3.3, "bare", color="w", fontsize=9, va="center")
        ax.text(0.15, 6.4, "heater\nclamp", color="k", fontsize=7.5, va="center")
        ax.set_xlabel("x along the strip (mm)")
    axs[0].set_ylabel("mm")
    fig.colorbar(im, ax=axs, label="°C (one raw frame, 50 mK noise)", shrink=0.85)
    fig.suptitle(f"Expected camera frames: steady heating, 10 K rise at the clamp, vacuum, {px*1e6:.0f} µm/pixel, "
                 f"{P.SENSOR[0]}×{P.SENSOR[1]} sensor (planning k values)", fontsize=10.5)
    save(fig, "fig2_expected_ir_frames.png")


# ------------------------------------------------------------------ 3. profiles
def fig_profiles():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.3))
    x = np.linspace(0, 6e-3, 400)
    for name, t, k, c in STRIPS:
        L = Ld(t, k) if t else L_SUB
        a.plot(x * 1e3, theta(x, L), color=c, label=f"{name}  (L$_d$ {L*1e3:.2f} mm)")
        b.semilogy(x * 1e3, theta(x, L), color=c)
        b.plot(L * 1e3, P.THETA0_TARGET / np.e, "o", color=c, ms=4)
    La = np.sqrt(P.G_SUB / P.h_tot(h_extra_per_face=P.H_CONV_AIR))
    a.plot(x * 1e3, theta(x, La), ls="--", color=C_BARE, label=f"bare substrate in AIR (L$_d$ {La*1e3:.2f} mm)")
    b.semilogy(x * 1e3, theta(x, La), ls="--", color=C_BARE)
    b.axhline(P.THETA0_TARGET / np.e, color="k", lw=0.5, ls=":"); b.text(4.3, 4.0, "θ$_0$/e: x = L$_d$", fontsize=8)
    b.axhline(0.05, color="gray", ls="--", lw=1); b.text(3.2, 0.06, "single-frame noise 50 mK", color="gray", fontsize=8)
    b.axhline(0.0003, color="gray", ls=":", lw=1); b.text(3.2, 0.00036, "after averaging 0.3 mK (calc 11)", color="gray", fontsize=8)
    a.set_xlim(0, 4); a.set_xlabel("x (mm)"); a.set_ylabel("θ (K)"); a.legend(fontsize=7.5)
    a.set_title("Temperature rise along each strip (vacuum)", fontsize=10)
    b.set_ylim(1e-4, 12); b.set_xlabel("x (mm)"); b.set_ylabel("θ (K), log scale")
    b.set_title("Log scale: straight lines with slope −1/L$_d$", fontsize=10)
    save(fig, "fig3_profiles.png")


# ------------------------------------------------------------------ 4. design curves
def fig_design():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(15, 4.2))
    t = np.linspace(0, 5e-6, 200)
    for k, ls in zip((3, 6, 10), (":", "-", "--")):
        L = np.sqrt((P.G_SUB + k * t) / HT)
        a.plot(t * 1e6, L * 1e3, "k", ls=ls, lw=1, label=f"AlN k = {k} W/m·K")
        b.plot(t * 1e6, k * t / (P.G_SUB + k * t) * 100, "k", ls=ls, lw=1, label=f"AlN k = {k}")
    for tt, kk, cc in zip(P.T_ALN, P.K_ALN_PLAN, C_ALN):
        a.plot(tt * 1e6, Ld(tt, kk) * 1e3, "o", color=cc)
        b.plot(tt * 1e6, kk * tt / (P.G_SUB + kk * tt) * 100, "o", color=cc)
    a.plot(1, Ld(P.T_SIO2, P.K_SIO2) * 1e3, "s", color=C_SIO2, label="SiO$_2$ 1 µm, k 1.3")
    b.plot(1, P.K_SIO2 * 1e-6 / (P.G_SUB + P.K_SIO2 * 1e-6) * 100, "s", color=C_SIO2, label="SiO$_2$ 1 µm")
    a.axhline(L_SUB * 1e3, color=C_BARE, lw=1); a.text(3.0, L_SUB * 1e3 + 0.04, "bare substrate", color=C_BARE, fontsize=8)
    a.set_xlabel("film thickness (µm)"); a.set_ylabel("decay length L$_d$ (mm)"); a.legend(fontsize=8)
    a.set_title("Decay length (vacuum); dots = planning k", fontsize=10)
    b.set_xlabel("film thickness (µm)"); b.set_ylabel("film share of the sideways heat (%)"); b.set_ylim(0, 100)
    b.legend(fontsize=8); b.set_title("How much of G the film carries", fontsize=10)
    # kinetic theory
    vL, vT = 11000, 6300; v = (3 / (1 / vL**3 + 2 / vT**3)) ** (1 / 3); C = P.RHO_ALN * P.CP_ALN
    Lb = 3 * 285 / (C * v); d = np.logspace(-9.3, -7, 200)
    k = C * v / (1 / Lb + 1 / d) / 3
    c.loglog(d * 1e9, k, "k"); c.axhspan(*P.K_ALN_RANGE, color=C_ALN[1], alpha=0.15)
    c.text(0.6, 3.6, "planning range\n3-10 W/m·K", fontsize=8); c.axhline(285, color="gray", ls=":")
    c.text(0.6, 200, "bulk AlN 285", fontsize=8, color="gray")
    c.set_xlabel("grain size (nm)"); c.set_ylabel("k (W/m·K)")
    c.set_title("Kinetic theory: grains limit k (why thickness matters)", fontsize=10)
    save(fig, "fig4_design_curves.png")


# ------------------------------------------------------------------ 5. losses vs pressure
def fig_losses():
    fig, a = plt.subplots(figsize=(6.5, 4))
    p = np.logspace(-3, 5, 300)
    h_fm = 0.94 * p                                 # free-molecular, calc 8
    h_gas = 1 / (1 / h_fm + 1 / 2.6)                # capped at continuum conduction to walls ~1 cm away
    h_gas = np.where(p > 1e4, h_gas + P.H_CONV_AIR * np.clip((np.log10(p) - 4), 0, 1), h_gas)
    a.loglog(p, h_gas, "k", label="air: conduction (+ convection near 1 atm)")
    hf = P.h_face(P.EPS_FRONT)
    a.axhline(hf, color="#c0392b", label=f"radiation, one face ({hf:.1f} W/m²K)")
    a.axhline(0.05 * hf, color="#c0392b", ls=":", label="5 % of radiation")
    for pp, s in [(0.1, "rotary-vane\npump"), (100, "diaphragm\npump"), (1.013e5, "1 atm")]:
        a.axvline(pp, color="gray", lw=0.8, ls="--"); a.text(pp * 1.3, 0.004, s, fontsize=8, color="gray")
    a.plot(0.31, 0.05 * hf, "o", color="#c0392b"); a.text(0.4, 0.17, "0.3 Pa", fontsize=8, color="#c0392b")
    a.set_ylim(2e-3, 50); a.set_xlabel("pressure (Pa)"); a.set_ylabel("loss per face h (W/m²K)")
    a.legend(fontsize=8, loc="upper left"); a.set_title("Why the vacuum must reach < 0.3 Pa (calc 8)", fontsize=10)
    save(fig, "fig5_losses_vs_pressure.png")


# ------------------------------------------------------------------ 6. analysis demo + planning result
def fig_analysis():
    rng = np.random.default_rng(7)
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 4.4))
    x = np.arange(0, 6e-3, P.PX_TARGET)
    sig = 0.0003
    fits = {}
    for name, t, k, c in [STRIPS[0], STRIPS[1], STRIPS[3]]:
        L = Ld(t, k) if t else L_SUB
        th = theta(x, L) * (1 + rng.normal(0, 0.01)) + rng.normal(0, sig, x.size)
        th = gaussian_filter(th, 0.8)
        Lf, dL, th0, m = A.fit_decay_length(x, th, x_min=0.3e-3, theta_min=0.05, sigma=sig)
        fits[name] = (Lf, t)
        a.semilogy(x[::4] * 1e3, np.clip(th[::4], 1e-4, None), ".", color=c, ms=3)
        a.semilogy(x[m] * 1e3, th0 * np.exp(-x[m] / Lf), "-", color=c, lw=1.2,
                   label=f"{name}: fit L$_d$ = {Lf*1e3:.3f} mm")
    a.axvline(0.3, color="gray", lw=0.8, ls="--"); a.text(0.35, 0.02, "fit starts\n0.3 mm", fontsize=8, color="gray")
    a.axhline(0.05, color="gray", lw=0.8, ls=":"); a.text(3.6, 0.06, "fit stops at 50 mK", fontsize=8, color="gray")
    Ls = fits["bare substrate"][0]
    kS = A.k_film(fits["SiO$_2$ 1 µm"][0], Ls, 1e-6); kA = A.k_film(fits["AlN 1 µm"][0], Ls, 1e-6)
    a.text(2.6, 0.7, f"k$_{{SiO_2}}$ = {kS:.2f},  k$_{{AlN}}$ = {kA:.2f} W/m·K\nratio = {kA/kS:.2f} (h$_{{tot}}$ cancels)", fontsize=9)
    a.set_ylim(1e-2, 15); a.set_xlim(0, 4.5); a.set_xlabel("x (mm)"); a.set_ylabel("θ (K)"); a.legend(fontsize=8)
    a.set_title("Analysis on simulated data (analysis.py)", fontsize=10)
    # planning result
    tt = P.T_ALN * 1e6
    e = np.array([A.k_rel_error(Ld(t, k), L_SUB) for t, k in zip(P.T_ALN, P.K_ALN_PLAN)])
    b.errorbar(tt, P.K_ALN_PLAN, yerr=e * P.K_ALN_PLAN, fmt="o-", color=C_ALN[2], capsize=4, label="AlN, thickness series")
    eS = A.k_rel_error(Ld(P.T_SIO2, P.K_SIO2), L_SUB)
    b.errorbar([1], [P.K_SIO2], yerr=[eS * P.K_SIO2], fmt="s", color=C_SIO2, capsize=4, label="SiO$_2$ 1 µm")
    b.axhspan(*P.K_ALN_RANGE, color=C_ALN[1], alpha=0.1)
    b.set_xscale("log"); b.minorticks_off(); b.set_xticks(tt); b.set_xticklabels([f"{v:g}" for v in tt])
    b.set_ylim(0, 11); b.set_xlabel("film thickness (µm)"); b.set_ylabel("in-plane k (W/m·K)")
    b.text(0.55, 10.2, "HYPOTHETICAL planning numbers, not data", fontsize=9, color="#c0392b", weight="bold")
    b.legend(fontsize=8, loc="center right"); b.set_title("What a successful result looks like (1σ error budget, calc 6)", fontsize=10)
    save(fig, "fig6_analysis_and_expected_result.png")


# ------------------------------------------------------------------ synthetic example data for analysis.py
def example_data():
    """Width-averaged noisy profiles (CSV x_mm, theta_K) to try analysis.py on. SYNTHETIC, not measurements."""
    d = os.path.join(os.path.dirname(OUT), "data"); os.makedirs(d, exist_ok=True)
    rng = np.random.default_rng(11)
    x = np.arange(0, 6e-3, P.PX_TARGET)
    for fn, t, k in [("synthetic_bare.csv", 0, 0), ("synthetic_sio2_1um.csv", P.T_SIO2, P.K_SIO2),
                     ("synthetic_aln_1um.csv", 1e-6, 6.0), ("synthetic_aln_4um.csv", 4e-6, 9.0)]:
        L = Ld(t, k) if t else L_SUB
        th = theta(x, L) + rng.normal(0, 0.0003, x.size)
        np.savetxt(os.path.join(d, fn), np.c_[x * 1e3, th], delimiter=",", fmt="%.4f,%.5f",
                   header="x_mm,theta_K", comments="")
        print("wrote data/" + fn)


if __name__ == "__main__":
    example_data()
    fig_setup(); fig_expected_ir(); fig_profiles(); fig_design(); fig_losses(); fig_analysis()
