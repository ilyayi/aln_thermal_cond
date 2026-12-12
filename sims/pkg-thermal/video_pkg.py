"""Package-level heat-spreading video (cowos hbm4): GPU + 16-high HBM4 next to it, power on at t=0.
    python video_pkg.py run CASE    -> video/pkg_CASE.npz
    python video_pkg.py render      -> video/pkg_hbm4.mp4
Bond/BEOL values from the micro cells via pkg_micro.WORLDS."""
import json, os, sys, time
import numpy as np
import cowos, pkg_micro

MM = 1e-3
CASES = {"muf": ("Today: µbump + MUF (~10 K·mm²/W per bond layer)", "ubump MUF, no dummy bumps"),
         "hb": ("Hybrid bond, SiO2 dielectrics", "HB SiO2 world"),
         "aln": ("Hybrid bond, AlN dielectrics", "HB all AlN")}
STEPS = [(1e-3, 5), (3e-3, 5), (1e-2, 5), (3e-2, 5), (0.1, 5), (0.3, 5), (1.0, 5), (3.0, 5), (10.0, 5), (30.0, 4)]


def run(key):
    prm = {**pkg_micro.SC["hbm4"], **pkg_micro.WORLDS[CASES[key][1]]}
    m, qg, qh, meta = cowos.build(prm)
    p = meta["p"]
    T0 = m.solve(p["h_top"], p["t_cool"], p["h_bot"], p["t_board"], q_list=[np.zeros(m.shape)])[0]
    m.q = qg + qh
    j0 = int(np.searchsorted(m.ye, max(meta["ycs"][0], 1e-6)) - 1)
    hk = [k for k in m.tags if k.startswith("hbm") and k[3:].isdigit()]
    core = np.zeros(m.shape, bool)
    for k in hk:
        core |= m.tags[k] & (m.mat == m.mat_names.index("hbm_core"))
    ts, frames, tg, td = [], [], [], []
    t0 = time.time()
    def on(t, T):
        ts.append(t); frames.append(T[:, j0, :].astype(np.float32))
        tg.append(float(T[m.tags["gpu"]].max())); td.append(float(T[core].max()))
        print(f"{key} t={t:.3g} gpu={tg[-1]:.1f} dram={td[-1]:.1f} ({time.time()-t0:.0f}s)", flush=True)
    m.transient(p["h_top"], p["t_cool"], p["h_bot"], p["t_board"], T0, STEPS, on_step=on)
    mat = np.array(m.mat_names)[m.mat[:, j0, :]]
    np.savez_compressed(f"video/pkg_{key}.npz", t=np.array(ts), frames=np.array(frames), T_gpu=np.array(tg),
                        T_dram=np.array(td), xe=m.xe, ze=m.ze, mat=mat,
                        meta=json.dumps(dict(hx=meta["hx"], gx=meta["gx"], z=meta["z"], hz=meta["hz"]), default=float))


def render(out="video/pkg_hbm4.mp4", fps=10):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    D = {k: np.load(f"video/pkg_{k}.npz") for k in CASES}
    M = json.loads(str(D["muf"]["meta"]))
    t = D["muf"]["t"]; nfr = len(t)
    lo = min(float(D[k]["frames"].min()) for k in CASES)
    hi = max(float(D[k]["T_dram"].max()) for k in CASES) + 3   # GPU saturates; scale set by the HBM
    norm = Normalize(lo, hi)
    os.makedirs("video/frp", exist_ok=True)
    for fn in os.listdir("video/frp"):
        os.remove(os.path.join("video/frp", fn))
    gx = M["gx"]; hx0, hx1 = M["hx"]
    for i in range(nfr + 25):
        j = min(i, nfr - 1)
        fig = plt.figure(figsize=(13.5, 9.0), dpi=110)
        gs = fig.add_gridspec(4, 1, height_ratios=[1, 1, 1, 0.8], hspace=0.45, left=0.07, right=0.9, top=0.9, bottom=0.06)
        for n, k in enumerate(CASES):
            d = D[k]; ax = fig.add_subplot(gs[n])
            xe = d["xe"] / MM; ze = d["ze"] / MM
            zlo, zhi = M["z"]["int"][0] / MM, M["z"]["lid"][0] / MM + 0.4
            ax.pcolormesh(xe, ze, d["frames"][j].T, cmap="inferno", norm=norm, shading="flat", rasterized=True)
            mat = d["mat"]
            # outline dies
            for pre in ("gpu", "hbm"):
                ax.contour(0.5 * (xe[1:] + xe[:-1]), 0.5 * (ze[1:] + ze[:-1]),
                           np.char.startswith(mat.astype(str), pre).T.astype(float), [0.5], colors="c", linewidths=0.8)
            ax.set_xlim(gx - 4, hx1 + 1.5); ax.set_ylim(zlo, zhi)
            ax.set_ylabel("z (mm)")
            ax.set_title(f"{CASES[k][0]}:   GPU {d['T_gpu'][j]:.1f} °C,  hottest DRAM {d['T_dram'][j]:.1f} °C", fontsize=11)
            ax.text(gx - 3.8, zlo + 0.05 * (zhi - zlo), "GPU", color="k", fontsize=9)
            ax.text(hx0 + 0.3, zlo + 0.05 * (zhi - zlo), "HBM4 16-high", color="w", fontsize=9)
        axb = fig.add_subplot(gs[3])
        for k, c in zip(CASES, ("tab:red", "tab:orange", "tab:green")):
            axb.semilogx(t[1:], D[k]["T_dram"][1:], color=c, label=f"DRAM, {CASES[k][0]}")
            axb.plot(t[max(j, 1)], D[k]["T_dram"][max(j, 1)], "o", color=c)
        axb.semilogx(t[1:], D["muf"]["T_gpu"][1:], "k--", lw=1, label="GPU (all cases)")
        axb.set_xlabel("time after power-on (s)"); axb.set_ylabel("°C"); axb.grid(alpha=0.3); axb.legend(fontsize=8)
        cax = fig.add_axes([0.915, 0.3, 0.012, 0.6])
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="inferno"), cax=cax, label="°C (GPU saturates)", extend="max")
        fig.suptitle(f"GPU 1000 W + HBM4 30 W, x-z cut through the GPU and the middle HBM stack.   t = {t[j]:.3g} s\n"
                     "(z exaggerated; cooled by the cold plate on the lid)", fontsize=12)
        fig.savefig(f"video/frp/{i:04d}.png"); plt.close(fig)
    os.system(f"ffmpeg -y -loglevel error -framerate {fps} -i video/frp/%04d.png -vf 'scale=trunc(iw/2)*2:trunc(ih/2)*2' "
              f"-c:v libx264 -pix_fmt yuv420p {out}")
    print("wrote", out)


if __name__ == "__main__":
    run(sys.argv[2]) if sys.argv[1] == "run" else render()
