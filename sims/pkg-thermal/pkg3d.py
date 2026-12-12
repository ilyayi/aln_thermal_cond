"""Full-package 3D fields for the proposal's whole-chip maps (cowos hbm4 / hbm4e20, micro-derived layers).
    python pkg3d.py run CASE [SCEN]  -> results/pkg3d/SCEN_CASE.npz   (T, T_gpu-only, T_hbm-only, T at zero power)
    python pkg3d.py list
Stage 2 (AlN caps + AlN ILD in the upper wiring levels) scales the core-die BEOL kz of stage 1 by the
wiring-cell ratio 5.83 / 3.75 (micro_study A: SiO2+AlN15up/AlN15 against SiO2/SiCN)."""
import json, sys, time
import numpy as np
import cowos, pkg_micro

S2_SCALE = 5.83 / 3.75


def stage2():
    w = json.loads(json.dumps(pkg_micro.WORLDS["HB AlN bsp+bond only"]))
    w["core_beol_kz"] *= S2_SCALE
    w["zones"] = [(a, b, {**z, "core_beol_kz": z["core_beol_kz"] * S2_SCALE}) for a, b, z in w["zones"]]
    return w


CASES = {
    "today": ("Today: µbumps + MUF", pkg_micro.WORLDS["ubump MUF, no dummy bumps"]),
    "hb_sio2": ("Hybrid bonding, SiO₂-type films", pkg_micro.WORLDS["HB SiO2 world"]),
    "stage1": ("Stage 1: AlN backside + bond films", pkg_micro.WORLDS["HB AlN bsp+bond only"]),
    "stage2": ("Stage 2: + AlN caps and upper wiring levels", stage2()),
    "all": ("All films AlN", pkg_micro.WORLDS["HB all AlN"]),
}


def run(key, sc="hbm4"):
    t0 = time.time()
    prm = {**pkg_micro.SC[sc], **CASES[key][1]}
    m, qg, qh, meta = cowos.build(prm)
    p = meta["p"]
    T, Tg, Th, T0 = m.solve(p["h_top"], p["t_cool"], p["h_bot"], p["t_board"], q_list=[qg + qh, qg, qh, np.zeros(m.shape)])
    r = cowos.summarize(m, T, meta)
    tags = {k: v for k, v in m.tags.items() if k in ("gpu",) or (k.startswith("hbm") and k[3:].isdigit())}
    np.savez_compressed(f"results/pkg3d/{sc}_{key}.npz", T=T.astype(np.float32), Tg=Tg.astype(np.float32),
                        Th=Th.astype(np.float32), T0=T0.astype(np.float32), mat=m.mat, mat_names=np.array(m.mat_names),
                        xe=m.xe, ye=m.ye, ze=m.ze, **{f"tag_{k}": v for k, v in tags.items()},
                        meta=json.dumps(dict(ycs=meta["ycs"], hx=meta["hx"], gx=meta["gx"], gy=meta["gy"], hz=meta["hz"],
                                             zd0=meta["zd0"], zgpu_top=meta["zgpu_top"], z=meta["z"],
                                             p={k: v for k, v in p.items() if not isinstance(v, (list, dict))}), default=float),
                        summary=json.dumps(r, default=float), title=CASES[key][0])
    print(f"{sc}_{key}: GPU {r['T_gpu']:.1f} DRAM {r['T_dram_max']:.1f} base {r['T_base_max']:.1f} "
          f"{np.prod(m.shape)/1e6:.2f}M cells {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "list":
        print(" ".join(CASES))
    else:
        run(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "hbm4")
