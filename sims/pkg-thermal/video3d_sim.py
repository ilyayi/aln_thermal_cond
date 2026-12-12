"""Transient of the 16-high stack (stack16 geometry) for the 3D videos.
    python video3d_sim.py CASE [mesh]   -> video/v3d/CASE.npz
Power switches on at t=0 from a uniform 0 K rise; implicit Euler out to ~0.6 s (steady).
Saved per frame: the two x-z faces (y=0 through a TSV row, y=end between rows), top x-y face,
the two y-z end faces, and x-y planes at the middle of the base die and of every core die."""
import json, sys, time
import numpy as np
import stack16

VIDEO_MESH = dict(hx_far=16.0, hx_tsv=1.0, hx_pad=2.0, hy_tsv=1.0, hy_far=3.0)
STEPS = [(1e-6, 6), (3e-6, 6), (1e-5, 6), (3e-5, 6), (1e-4, 7), (3e-4, 7), (1e-3, 7), (3e-3, 7),
         (1e-2, 7), (3e-2, 7), (1e-1, 3)]


def main(key, mesh="video"):
    t0 = time.time()
    m, lay, p = stack16.build(key, VIDEO_MESH if mesh == "video" else None)
    u = 1e-6
    zc = m.zc / u
    mids = [("bsi", )] + [(f"si{i}",) for i in range(p["n_die"])]
    kz = []
    for (nm,) in mids:
        l = [l for l in lay if l[0] == nm][0]
        kz.append(int(np.argmin(np.abs(zc - 0.5 * (l[1] + l[2])))))
    core = [[l for l in lay if l[0] == f"si{i}"][0] for i in range(p["n_die"])]
    kd = [np.where((zc >= c[1]) & (zc <= c[2]))[0] for c in core]
    print(f"{key}: {m.shape} {np.prod(m.shape)/1e6:.2f}M cells, built {time.time()-t0:.0f}s", flush=True)
    fr = {k: [] for k in ("t", "F", "B", "top", "x0", "xW", "planes", "die_max")}

    def on(t, T):
        fr["t"].append(t)
        fr["F"].append(T[:, 0, :].astype(np.float32)); fr["B"].append(T[:, -1, :].astype(np.float32))
        fr["top"].append(T[:, :, -1].astype(np.float32))
        fr["x0"].append(T[0, :, :].astype(np.float32)); fr["xW"].append(T[-1, :, :].astype(np.float32))
        fr["planes"].append(T[:, :, kz].astype(np.float32))
        fr["die_max"].append([float(T[:, :, k].max()) for k in kd])
        if len(fr["t"]) % 10 == 0:
            print(f"  t={t:.2e}s max={T.max():.3f} ({time.time()-t0:.0f}s)", flush=True)

    T = m.transient(p["h_top"], 0.0, p["h_bot"], 0.0, 0.0, STEPS, on_step=on)
    np.savez_compressed(f"video/v3d/{key}{'' if mesh == 'video' else '_' + mesh}.npz",
                        **{k: np.array(v) for k, v in fr.items()}, xe=m.xe / u, ye=m.ye / u, ze=m.ze / u,
                        kz=np.array(kz), lay=json.dumps(lay), title=stack16.CASES[key][0],
                        p=json.dumps({k: v for k, v in p.items() if isinstance(v, (int, float, str, bool))}))
    print(f"{key}: done {time.time()-t0:.0f}s, final die-0 max {fr['die_max'][-1][0]:.3f}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
