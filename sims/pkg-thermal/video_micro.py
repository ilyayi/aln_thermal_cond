"""Heat-spreading video inside a hybrid-bonded stack (micro.stack_slab), SiO2 vs AlN.
    python video_micro.py run CASE     -> video/micro_CASE.npz   (transient, power on at t=0)
    python video_micro.py render       -> video/micro_stack.mp4
Layer values come from the micro cells (BEOL cell A, TSV cell B)."""
import json, os, sys, time
import numpy as np
import micro

SIO2_LINER = dict(k_liner=1.4, G_si_liner=500e6, G_liner_cu=30e6)
ALN_LINER = dict(k_liner=15.0, G_si_liner=100e6, G_liner_cu=100e6)
SIO2_D = dict(beol_kz=3.75, col_kz=10.6, k_bsp=1.3, k_bond=1.3)
ALN_D = dict(beol_kz=18.05, col_kz=30.4, beol_kxy=40.0, k_bsp=15.0, k_bond=15.0)
CASES = {  # key: (title, params)
    "sio2": ("SiO2 everywhere (today)", {**SIO2_D, **SIO2_LINER}),
    "liner": ("AlN TSV liner only", {**SIO2_D, **ALN_LINER}),
    "diel": ("AlN BEOL + bond dielectrics, SiO2 liner", {**ALN_D, **SIO2_LINER}),
    "all": ("AlN everywhere", {**ALN_D, **ALN_LINER}),
}
STEPS = [(1e-7, 10), (3e-7, 7), (1e-6, 7), (3e-6, 7), (1e-5, 7), (3e-5, 7), (1e-4, 7), (3e-4, 7), (1e-3, 5), (3e-3, 5), (1e-2, 4)]


def run(key):
    m, lay, p = micro.stack_slab(CASES[key][1])
    u = 1e-6
    bs = [l for l in lay if l[0] == "bsi"][0]
    kdev = (m.zc >= bs[1] * u) & (m.zc <= (bs[1] + 2) * u)
    ts, frames, hot, tops = [], [], [], []
    t0 = time.time()
    def on(t, T):
        ts.append(t); frames.append(T[:, 0, :].astype(np.float32))
        hot.append(float(T[:, :, kdev].max()))
        tops.append([float(T[:, :, (m.zc >= a * u) & (m.zc <= b * u)].mean()) for _, a, b in lay])
        print(f"{key} t={t:.2e} hot={hot[-1]:.3f} ({time.time()-t0:.0f}s)", flush=True)
    m.transient(p["h_top"], 0.0, p["h_bot"], 0.0, 0.0, STEPS, on_step=on)
    Ts = m.solve(p["h_top"], 0.0, p["h_bot"], 0.0)
    np.savez_compressed(f"video/micro_{key}.npz", t=np.array(ts), frames=np.array(frames), hot=np.array(hot),
                        layer_mean=np.array(tops), steady=Ts[:, 0, :].astype(np.float32),
                        hot_steady=float(Ts[:, :, kdev].max()), xc=m.xc, zc=m.zc, xe=m.xe, ze=m.ze,
                        lay=json.dumps(lay), p=json.dumps({k: v for k, v in p.items() if not callable(v)}, default=str))


def zmap(lay):
    """piecewise-linear stretch: Si layers x0.5, thin layers drawn 4 units tall."""
    a = [lay[0][1]]; v = [0.0]
    for nm, z0, z1 in lay:
        a.append(z1); v.append(v[-1] + ((z1 - z0) * 0.5 if "si" in nm else 4.0))
    return lambda z: np.interp(z, a, v), a, v


def render(out="video/micro_stack.mp4", fps=10):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm
    D = {k: np.load(f"video/micro_{k}.npz") for k in CASES}
    lay = json.loads(str(D["sio2"]["lay"]))
    p = json.loads(str(D["sio2"]["p"]))
    f, a_, v_ = zmap(lay)
    u = 1e-6
    xe = D["sio2"]["xe"] / u; ze = f(D["sio2"]["ze"] / u)
    vmax = max(float(D[k]["frames"].max()) for k in CASES)
    norm = PowerNorm(0.6, 0, vmax)
    t = D["sio2"]["t"]
    nfr = len(t)
    os.makedirs("video/fr", exist_ok=True)
    for fn in os.listdir("video/fr"):
        os.remove(os.path.join("video/fr", fn))
    labels = []
    for nm, z0, z1 in lay:
        c = f(0.5 * (z0 + z1))
        if nm == "bbeol": labels.append((c, "base BEOL"))
        elif nm == "bsi": labels.append((c, "base die Si\n(hotspot at bottom)"))
        elif nm.startswith("si"): labels.append((c, f"DRAM die {int(nm[2:]) + 1}"))
        elif nm.startswith("bond"): labels.append((c, "bond"))
    hs0, hs1 = p["hs"][0], p["hs"][1]
    xs_tsv = [p["pitch"] / 2 + i * p["pitch"] for i in range(int(p["field_x1"] // p["pitch"]))]
    for i in range(nfr + 25):
        j = min(i, nfr - 1)
        fig = plt.figure(figsize=(13.5, 8.6), dpi=110)
        gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.55], hspace=0.38, wspace=0.12,
                              left=0.1, right=0.9, top=0.9, bottom=0.07)
        for n, k in enumerate(CASES):
            ax = fig.add_subplot(gs[n // 2, n % 2])
            ax.pcolormesh(xe, ze, D[k]["frames"][j].T, cmap="inferno", norm=norm, shading="flat", rasterized=True)
            for _, z0, z1 in lay:
                ax.axhline(f(z1), color="w", lw=0.3, alpha=0.5)
            for xc in xs_tsv:
                ax.plot([xc, xc], [f(lay[2][1]), v_[-1]], color="c", lw=0.4, alpha=0.6)
            ax.plot([hs0, hs1], [f(lay[1][1]) + 0.6] * 2, color="lime", lw=3)
            ax.set_xlim(0, p["W"]); ax.set_ylim(0, v_[-1])
            ax.set_title(f"{CASES[k][0]}   hotspot +{D[k]['hot'][j]:.1f} K", fontsize=11)
            ax.set_yticks([c for c, _ in labels] if n % 2 == 0 else [])
            ax.set_yticklabels([s for _, s in labels] if n % 2 == 0 else [], fontsize=7)
            ax.set_xlabel("x (µm)   cyan = TSV columns (40 µm pitch), right side = no TSVs", fontsize=8) if n >= 2 else None
        cax = fig.add_axes([0.915, 0.36, 0.012, 0.54])
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="inferno"), cax=cax, label="temperature rise (K)")
        ax = fig.add_subplot(gs[2, :])
        for k, c, ls in zip(CASES, ("tab:red", "tab:orange", "tab:blue", "tab:green"), ("-", "--", "-", "--")):
            ax.semilogx(t[1:] * 1e3, D[k]["hot"][1:], color=c, ls=ls, label=CASES[k][0])
            ax.plot(t[max(j, 1)] * 1e3, D[k]["hot"][max(j, 1)], "o", color=c)
        ax.set_xlabel("time after power-on (ms)"); ax.set_ylabel("hotspot rise (K)")
        ax.legend(fontsize=8, loc="upper left"); ax.grid(alpha=0.3)
        fig.suptitle(f"Heat spreading inside a 4-high hybrid-bonded stack, 3 W/mm² hotspot in the base die.   t = {t[j]*1e3:.4f} ms"
                     "\n(z stretched: thin BEOL/bond layers drawn taller; cooled from the top)", fontsize=12)
        fig.savefig(f"video/fr/{i:04d}.png"); plt.close(fig)
    os.system(f"ffmpeg -y -loglevel error -framerate {fps} -i video/fr/%04d.png -vf 'scale=trunc(iw/2)*2:trunc(ih/2)*2' "
              f"-c:v libx264 -pix_fmt yuv420p {out}")
    print("wrote", out)


if __name__ == "__main__":
    run(sys.argv[2]) if sys.argv[1] == "run" else render()
