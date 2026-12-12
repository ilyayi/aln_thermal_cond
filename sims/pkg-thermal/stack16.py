"""Heavy run: a fully resolved 16-high HBM4 stack (base die + 16 core dies), every film, TSV,
liner and bond pad drawn explicitly (micro.stack_slab), today's design against AlN films.
    python stack16.py count            # cell counts only
    python stack16.py run CASE         # -> results/stack16/CASE.npz
    python stack16.py list
Slice: x from the die edge on the PHY side (hot strip 0-1.5 mm) inward through the TSV band;
y = half a TSV pitch (mirror planes, so one row of a periodic array)."""
import json, os, sys, time
import numpy as np
import micro
import micro_study as ms

GEOM = dict(n_die=16, W=2400.0, field_x0=1700.0, field_x1=2300.0, base_t=60.0, top_t=60.0,
            hs=(0.0, 1500.0, 0.23), bg_wmm2=0.025, core_wmm2=0.0051,
            h_top=1.5e4, h_bot=1e3, hx_far=8.0, hx_tsv=0.4, hx_pad=1.0, hy_tsv=0.4, hy_far=2.0)
SIO2_LINER, ALN_LINER = ms.ELEM["liner"]
_bt = ms.beol_table()


def beol(combo):
    kz, col = _bt.get(combo, (None, None))      # None until micro_study A has run that combo
    return dict(beol_kz=kz, col_kz=col)


def films(kb, bsp=1.3, bond=1.3):
    return dict(k_bsp=bsp, k_bond=bond)


HB = dict(si_t=25.0)
UB = dict(si_t=30.0, bond_t=15.0, k_bond=1.5, r_pad=12.5, dummy=False, k_pad=60.0)
CASES = {
    "today":   ("Today: microbumps + MUF, SiO2 films", {**UB, **beol("SiO2/SiCN"), **SIO2_LINER, "k_bsp": 1.3}),
    "hb_sio2": ("Hybrid bond, SiO2 films", {**HB, **beol("SiO2/SiCN"), **SIO2_LINER, "k_bsp": 1.3, "k_bond": 1.3}),
    "hb_liner": ("Hybrid bond + AlN TSV liner", {**HB, **beol("SiO2/SiCN"), **ALN_LINER, "k_bsp": 1.3, "k_bond": 1.3}),
    "hb_bsp": ("Hybrid bond + AlN backside + bond films", {**HB, **beol("SiO2/SiCN"), **SIO2_LINER, "k_bsp": 15.0, "k_bond": 15.0}),
    "hb_beol": ("Hybrid bond + AlN in the wiring (BEOL)", {**HB, **beol("AlN15/AlN15"), **SIO2_LINER, "k_bsp": 1.3, "k_bond": 1.3}),
    "hb_all": ("Hybrid bond + AlN in all films", {**HB, **beol("AlN15/AlN15"), **ALN_LINER, "k_bsp": 15.0, "k_bond": 15.0}),
    # staged plan: stage 1 = backside + bond films; stage 2 adds AlN caps, then AlN ILD in the thick upper levels
    "hb_s2_caps": ("Stage 1 + AlN etch-stop caps", {**HB, **beol("SiO2/AlN15"), **SIO2_LINER, "k_bsp": 15.0, "k_bond": 15.0}),
    "hb_s2_up": ("Stage 1 + AlN caps + AlN in upper wiring levels", {**HB, **beol("SiO2+AlN15up/AlN15"), **SIO2_LINER, "k_bsp": 15.0, "k_bond": 15.0}),
    "hb_all_k5": ("All films AlN, k = 5", {**HB, **beol("AlN5/AlN5"), **ALN_LINER, "k_liner": 5.0, "k_bsp": 5.0, "k_bond": 5.0}),
    "hb_all_k60": ("All films AlN, k = 60", {**HB, **beol("AlN60/AlN60"), **ALN_LINER, "k_liner": 60.0, "k_bsp": 60.0, "k_bond": 60.0}),
}


def build(key, extra=None):
    return micro.stack_slab({**GEOM, **CASES[key][1], **(extra or {})})


FINE = dict(hx_far=4.0, hx_tsv=0.15, hx_pad=0.6, hy_tsv=0.2, hy_far=1.5, hz_div=1.6)


def run(key, fine=False):
    t0 = time.time()
    m, lay, p = build(key, FINE if fine else None)
    print(f"{key}: {m.shape} = {np.prod(m.shape)/1e6:.2f}M cells, built {time.time()-t0:.0f}s", flush=True)
    T = m.solve(p["h_top"], 0.0, p["h_bot"], 0.0)
    print(f"{key}: solved {time.time()-t0:.0f}s, max {T.max():.3f}", flush=True)
    u = 1e-6
    zc, xc = m.zc / u, m.xc / u
    core0 = [l for l in lay if l[0] == "si0"][0]
    kd = (zc >= core0[1]) & (zc <= core0[2])
    bs = [l for l in lay if l[0] == "bsi"][0]
    kb = (zc >= bs[1]) & (zc <= bs[1] + 2.0)
    ih = int(np.argmax(T[:, -1, kb].max(axis=1)))               # hottest column (between TSV rows)
    it = int(np.argmin(np.abs(xc - (p["field_x0"] + p["pitch"] / 2 + 4 * p["pitch"]))))   # a TSV column
    os.makedirs("results/stack16", exist_ok=True)
    np.savez_compressed(f"results/stack16/{key}{'_fine' if fine else ''}.npz", T0=T[:, 0, :].astype(np.float32), T1=T[:, -1, :].astype(np.float32),
                        prof_hot=T[ih, -1, :], prof_tsv=T[it, 0, :], x_hot=xc[ih], x_tsv=xc[it],
                        xc=xc, zc=zc, xe=m.xe / u, ze=m.ze / u, ye=m.ye / u, cells=np.prod(m.shape),
                        lay=json.dumps(lay), title=CASES[key][0],
                        dram_max=float(T[:, :, kd].max()), base_max=float(T[:, :, kb].max()),
                        p=json.dumps({k: v for k, v in p.items() if isinstance(v, (int, float, str, bool, list, tuple))}))
    print(f"{key}: DRAM die-0 max rise {T[:, :, kd].max():.3f} K, base {T[:, :, kb].max():.3f} K, {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "count":
        for k in CASES:
            t0 = time.time(); m, lay, p = build(k, FINE if "fine" in sys.argv[2:] else None)
            print(k, f"{time.time()-t0:.0f}s", m.shape, f"{np.prod(m.shape)/1e6:.2f}M", f"height {lay[-1][2]:.0f} um")
    elif cmd == "list":
        print(" ".join(CASES))
    else:
        run(sys.argv[2], fine="fine" in sys.argv[3:])
