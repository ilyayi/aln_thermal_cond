"""Parametric quarter-symmetry model: GPU die + HBM stacks side by side on an interposer
(CoWoS-S class), lidded, cold plate on top.  Units: mm in params, SI inside.

Layout (full package): GPU centred at origin; n_hbm_side stacks in a column on each of
the +x / -x sides.  Quarter model x>=0, y>=0 with adiabatic (= symmetry) planes.
"""
from __future__ import annotations

import copy
import json
import math
import sys
import time

import numpy as np

import pkgtherm as pt

MM, UM = 1e-3, 1e-6

BASE = dict(
    # package / cooling
    pkg_half=27.5, sub_t=1.2, sub_kxy=25.0, sub_kz=1.0,
    c4_t=80, c4_kz=8.0, c4_kxy=0.6,
    interposer="si", int_t=100, rdl_t=6, rdl_kz=1.5, rdl_kxy=20.0, int_margin=1.0,
    ub_t=30, ub_kz=5.0, ub_kxy=0.5,                 # microbump + underfill under dies
    tim1_t=50, tim1_k=6.0, tim1_over="all",         # all | dies (mold top dry/air)
    lid_t=2.5, lid_k=390.0, foot_w=3.0, foot_adh_t=50, foot_adh_k=1.5,
    tim2_t=50, tim2_k=5.0, h_top=20000.0, t_cool=35.0, h_bot=300.0, t_board=45.0,
    mold_k=0.8,
    # GPU
    gpu_w=26.0, gpu_l=33.0, gpu_t=775, gpu_beol_t=12, gpu_beol_kz=1.0, gpu_beol_kxy=20.0,
    k_si=130.0, gpu_p=700.0, hotspots=[],            # [(x_mm, y_mm, w_mm, l_mm, W_full)]
    # HBM
    n_hbm_side=3, hbm_fp=11.0, hbm_die=10.5, gap=0.6, hbm_pitch=11.25,
    hbm_p=15.0, base_frac=0.4, phy_frac=0.6, phy_w=1.5,
    n_core=12, core_t=30, bond_t=16, bond_kz=1.5, bond_kxy=0.5, base_t=60,
    base_beol_t=6, base_beol_kz=1.0, hbm_drop=0,
    core_beol_t=0, core_beol_kz=1.0,                 # explicit core-die BEOL (0 = lumped in bond)
    bond_kz_phy=None,                                # bond kz in the PHY strip (thermal bumps etc.)
    zones=[],                                        # [(x0_mm, x1_mm from die edge at GPU side, {bond_kz, core_beol_kz})]
    hbm_side_mold_k=None,                            # mold inside HBM footprint (default mold_k)
    # AlN / interventions (k overrides per group are set by name below)
    gap_fill_k=None,                                 # material between GPU and HBM column
    # numerics
    hx_fine=0.25, hx_coarse=1.0, hz_si=60,
)

INTERPOSERS = {  # (kxy, kz) of interposer core
    "si": (150.0, 150.0),
    "glass": (1.1, 1.1),
    "organic": (8.0, 0.5),    # RDL interposer: polyimide + Cu lines, lumped
}


def build(p):
    p = {**BASE, **p}
    g = lambda v: v * MM
    u = lambda v: v * UM
    H = p["pkg_half"]
    gx = p["gpu_w"] / 2
    gy = p["gpu_l"] / 2
    hx0 = gx + p["gap"]
    hx1 = hx0 + p["hbm_fp"]
    ny = p["n_hbm_side"]
    ycs = [(i - (ny - 1) / 2) * p["hbm_pitch"] for i in range(ny)]
    ycs = [y for y in ycs if y >= -1e-9]
    ix = hx1 + p["int_margin"]
    iy = max(gy, max(ycs) + p["hbm_fp"] / 2) + p["int_margin"]

    # z stack
    z = [0.0]
    def lay(t):
        z.append(z[-1] + t)
        return z[-2], z[-1]
    zsub = lay(g(p["sub_t"]))
    zc4 = lay(u(p["c4_t"]))
    zint = lay(u(p["int_t"]))
    zrdl = lay(u(p["rdl_t"]))
    zub = lay(u(p["ub_t"]))
    zd0 = z[-1]
    zgpu_top = zd0 + u(p["gpu_t"])
    zbeol = (zd0, zd0 + u(p["gpu_beol_t"]))
    zdev = (zbeol[1], zbeol[1] + u(3))
    # HBM layers
    hz = []
    zz = zd0
    hz.append(("base_beol", zz, zz + u(p["base_beol_t"]))); zz += u(p["base_beol_t"])
    hz.append(("base", zz, zz + u(p["base_t"]))); zz += u(p["base_t"])
    for i in range(p["n_core"]):
        hz.append((f"bond{i}", zz, zz + u(p["bond_t"]))); zz += u(p["bond_t"])
        if p["core_beol_t"] > 0:
            hz.append((f"cbeol{i}", zz, zz + u(p["core_beol_t"]))); zz += u(p["core_beol_t"])
        hz.append((f"core{i}", zz, zz + u(p["core_t"]))); zz += u(p["core_t"])
    hbm_top = zgpu_top - u(p["hbm_drop"])
    if zz > hbm_top + 1e-12:
        raise ValueError(f"HBM stack {zz/UM - zd0/UM:.0f} um taller than allowed {(hbm_top-zd0)/UM:.0f}")
    name, a, _ = hz[-1]
    hz[-1] = (name, a, hbm_top)  # top die absorbs leftover thickness
    ztim_top = zgpu_top + u(p["tim1_t"])
    zlid = (ztim_top, ztim_top + g(p["lid_t"]))
    ztim2 = (zlid[1], zlid[1] + u(p["tim2_t"]))

    zb = [zsub[0], *zsub, *zc4, *zint, *zrdl, *zub, *zbeol, *zdev, zgpu_top, ztim_top,
          *zlid, *ztim2] + [v for _, a, b in hz for v in (a, b)]
    zb = sorted(set(np.round(zb, 12)))
    # z edges: Si thick layers subdivided, thin ones single
    hz_si = u(p["hz_si"])
    def hzf(zm):
        if zsub[0] < zm < zsub[1]:
            return g(0.3)
        if zlid[0] < zm < zlid[1]:
            return g(0.5)
        if zint[0] < zm < zint[1]:
            return u(50)
        return hz_si
    ze = pt.axis_edges(zb, hzf)

    xb = [0, gx, hx0, hx1, ix, H - p["foot_w"], H, hx0 + (p["hbm_fp"] - p["hbm_die"]) / 2,
          hx1 - (p["hbm_fp"] - p["hbm_die"]) / 2, hx0 + (p["hbm_fp"] - p["hbm_die"]) / 2 + p["phy_w"]]
    for z0, z1, _ in p["zones"]:
        xb += [hx0 + (p["hbm_fp"] - p["hbm_die"]) / 2 + z0, hx0 + (p["hbm_fp"] - p["hbm_die"]) / 2 + z1]
    yb = [0, gy, iy, H - p["foot_w"], H]
    for yc in ycs:
        for d in (p["hbm_fp"] / 2, p["hbm_die"] / 2):
            yb += [yc - d, yc + d]
    for (hxs, hys, hw, hl, _) in p["hotspots"]:
        xb += [hxs - hw / 2, hxs + hw / 2]
        yb += [hys - hl / 2, hys + hl / 2]
    xb = [v for v in xb if 0 <= v <= H]
    yb = [v for v in yb if 0 <= v <= H]
    fine = max(ix, iy) + 0.5
    hxf = lambda xm: g(p["hx_fine"]) if xm < fine else g(p["hx_coarse"])
    xe = pt.axis_edges([g(v) for v in xb], lambda xm: hxf(xm / MM))
    ye = pt.axis_edges([g(v) for v in yb], lambda ym: hxf(ym / MM))
    m = pt.Model(xe, ye, ze)
    BIG = 1.0
    A = (-BIG, BIG)
    def box(x0, x1, y0, y1, zr):
        return (g(x0), g(x1), g(y0), g(y1), zr[0], zr[1])

    AIR = 0.03
    # everything starts as air, then layers
    m.paint((-BIG, BIG, -BIG, BIG, 0, ze[-1] + 1), AIR, "air")
    m.paint(box(0, H, 0, H, zsub), (p["sub_kxy"], p["sub_kxy"], p["sub_kz"]), "substrate", "substrate")
    m.paint(box(0, ix, 0, iy, zc4), (p["c4_kxy"], p["c4_kxy"], p["c4_kz"]), "c4", "c4")
    kik = INTERPOSERS[p["interposer"]] if isinstance(p["interposer"], str) else p["interposer"]
    m.paint(box(0, ix, 0, iy, zint), (kik[0], kik[0], kik[1]), "interposer", "interposer")
    m.paint(box(0, ix, 0, iy, zrdl), (p["rdl_kxy"], p["rdl_kxy"], p["rdl_kz"]), "rdl", "rdl")
    # mold everywhere on interposer from ub layer to die top, then dies
    m.paint(box(0, ix, 0, iy, (zub[0], zgpu_top)), p["mold_k"], "mold", "mold")
    if p["gap_fill_k"] is not None:
        m.paint(box(gx, hx0, 0, iy, (zub[1], zgpu_top)), p["gap_fill_k"], "gapfill", "gapfill")
    ubk = (p["ub_kxy"], p["ub_kxy"], p["ub_kz"])
    m.paint(box(0, gx, 0, gy, zub), ubk, "ubump", "ubump")
    m.paint(box(0, gx, 0, gy, zbeol), (p["gpu_beol_kxy"], p["gpu_beol_kxy"], p["gpu_beol_kz"]),
            "gpu_beol", "gpu_beol")
    m.paint(box(0, gx, 0, gy, (zbeol[1], zgpu_top)), p["k_si"], "gpu_si", "gpu")
    m.tags["gpu"] |= m.tags["gpu_beol"]
    side_k = p["hbm_side_mold_k"] if p["hbm_side_mold_k"] is not None else p["mold_k"]
    dm = (p["hbm_fp"] - p["hbm_die"]) / 2
    for si, yc in enumerate(ycs):
        tag = f"hbm{si}"
        ylo, yhi = yc - p["hbm_fp"] / 2, yc + p["hbm_fp"] / 2
        dlo, dhi = yc - p["hbm_die"] / 2, yc + p["hbm_die"] / 2
        m.paint(box(hx0, hx1, ylo, yhi, zub), ubk, "ubump", "ubump")
        m.paint(box(hx0, hx1, ylo, yhi, (zub[1], hbm_top)), side_k, "hbm_mold", "hbm_mold")
        # base die spans full footprint (base die larger than core dies)
        for name, a, b in hz:
            if name == "base_beol":
                m.paint(box(hx0, hx1, ylo, yhi, (a, b)), (20.0, 20.0, p["base_beol_kz"]), "hbm_beol", tag)
            elif name == "base":
                m.paint(box(hx0, hx1, ylo, yhi, (a, b)), p["k_si"], "hbm_base", tag)
            elif name.startswith("bond"):
                m.paint(box(hx0 + dm, hx1 - dm, dlo, dhi, (a, b)),
                        (p["bond_kxy"], p["bond_kxy"], p["bond_kz"]), "hbm_bond", tag)
                if p["bond_kz_phy"] is not None:
                    m.paint(box(hx0 + dm, hx0 + dm + p["phy_w"], dlo, dhi, (a, b)),
                            (p["bond_kxy"], p["bond_kxy"], p["bond_kz_phy"]), "hbm_bond_phy", tag)
            elif name.startswith("cbeol"):
                m.paint(box(hx0 + dm, hx1 - dm, dlo, dhi, (a, b)),
                        (20.0, 20.0, p["core_beol_kz"]), "hbm_cbeol", tag)
            if name.startswith("bond") or name.startswith("cbeol"):
                for z0, z1, zk in p["zones"]:
                    key = "bond_kz" if name.startswith("bond") else "core_beol_kz"
                    if key in zk:
                        kxy = p["bond_kxy"] if key == "bond_kz" else 20.0
                        m.paint(box(hx0 + dm + z0, hx0 + dm + z1, dlo, dhi, (a, b)), (kxy, kxy, zk[key]),
                                "hbm_bond" if key == "bond_kz" else "hbm_cbeol", tag)
            else:
                m.paint(box(hx0 + dm, hx1 - dm, dlo, dhi, (a, b)), p["k_si"], "hbm_core", tag)
    # TIM1 + lid + foot
    if p["tim1_over"] == "all":
        m.paint(box(0, ix, 0, iy, (zgpu_top, ztim_top)), p["tim1_k"], "tim1", "tim1")
    else:
        m.paint(box(0, gx, 0, gy, (zgpu_top, ztim_top)), p["tim1_k"], "tim1", "tim1")
        for yc in ycs:
            m.paint(box(hx0, hx1, yc - p["hbm_fp"] / 2, yc + p["hbm_fp"] / 2, (zgpu_top, ztim_top)),
                    p["tim1_k"], "tim1", "tim1")
    if p["hbm_drop"] > 0:  # TIM fills the step over HBM
        for yc in ycs:
            m.paint(box(hx0, hx1, yc - p["hbm_fp"] / 2, yc + p["hbm_fp"] / 2, (hbm_top, zgpu_top)),
                    p["tim1_k"], "tim1", "tim1")
    m.paint(box(0, H, 0, H, zlid), p["lid_k"], "lid", "lid")
    fa = zsub[1] + u(p["foot_adh_t"])
    for fb in (box(H - p["foot_w"], H, 0, H, (zsub[1], fa)), box(0, H, H - p["foot_w"], H, (zsub[1], fa))):
        m.paint(fb, p["foot_adh_k"], "foot_adh")
    for fb in (box(H - p["foot_w"], H, 0, H, (fa, zlid[0])), box(0, H, H - p["foot_w"], H, (fa, zlid[0]))):
        m.paint(fb, p["lid_k"], "lid")
    m.paint(box(0, H, 0, H, ztim2), p["tim2_k"], "tim2", "tim2")

    # sources (quarter power from full-package numbers)
    q_gpu = np.zeros(m.shape)
    hs_total = sum(h[4] for h in p["hotspots"])
    m.q[:] = 0
    m.source(box(0, gx, 0, gy, zdev), (p["gpu_p"] - hs_total) / 4, "gpu")
    for (hxs, hys, hw, hl, W) in p["hotspots"]:
        # W given for the full die; a hotspot centred on an axis is split by symmetry
        m.source(box(max(0, hxs - hw / 2), hxs + hw / 2, max(0, hys - hl / 2), hys + hl / 2, zdev),
                 W / 4, "gpu_hs")
    q_gpu = m.q.copy()
    m.q[:] = 0
    for si, yc in enumerate(ycs):
        frac = 0.5 if abs(yc) < 1e-9 else 1.0   # stack on the y=0 plane is half inside
        P = p["hbm_p"] * frac
        Pb = P * p["base_frac"]
        base = [l for l in hz if l[0] == "base"][0]
        ylo, yhi = yc - p["hbm_fp"] / 2, yc + p["hbm_fp"] / 2
        ylo_c = max(0, ylo)
        zb_src = (base[1], base[1] + u(5))
        m.source(box(hx0 + dm, hx0 + dm + p["phy_w"], ylo_c, yhi, zb_src), Pb * p["phy_frac"], f"hbm{si}_phy")
        m.source(box(hx0 + dm + p["phy_w"], hx1 - dm, ylo_c, yhi, zb_src), Pb * (1 - p["phy_frac"]))
        cores = [l for l in hz if l[0].startswith("core")]
        dlo = max(0, yc - p["hbm_die"] / 2)
        for _, a, b in cores:
            m.source(box(hx0 + dm, hx1 - dm, dlo, yc + p["hbm_die"] / 2, (a, min(b, a + u(5)))),
                     (P - Pb) / len(cores))
    q_hbm = m.q.copy()
    m.q = q_gpu + q_hbm
    meta = dict(ycs=ycs, hx=(hx0, hx1), gx=gx, gy=gy, hz=hz, zd0=zd0, zgpu_top=zgpu_top,
                z=dict(sub=zsub, c4=zc4, int=zint, rdl=zrdl, ub=zub, tim1=(zgpu_top, ztim_top),
                       lid=zlid, tim2=ztim2), p=p)
    return m, q_gpu, q_hbm, meta


def column(m, T, x_mm, y_mm):
    i = int(np.searchsorted(m.xe, x_mm * MM) - 1)
    j = int(np.searchsorted(m.ye, y_mm * MM) - 1)
    names = m.mat_names
    return [(float(m.zc[k] / UM), float(T[i, j, k]), names[m.mat[i, j, k]]) for k in range(m.shape[2])]


def summarize(m, T, meta):
    r = {}
    r["T_gpu"] = float(T[m.tags["gpu"]].max())
    hb = [k for k in m.tags if k.startswith("hbm") and k[3:].isdigit()]
    r["T_hbm"] = {k: float(T[m.tags[k]].max()) for k in sorted(hb)}
    r["T_hbm_max"] = max(r["T_hbm"].values())
    # where in the hottest stack is the max (layer name)
    hk = max(r["T_hbm"], key=r["T_hbm"].get)
    mask = m.tags[hk]
    flat = np.where(mask, T, -np.inf)
    i, j, k = np.unravel_index(np.argmax(flat), T.shape)
    zz = m.zc[k]
    lay = [n for n, a, b in meta["hz"] if a <= zz <= b]
    r["hbm_hot_at"] = dict(stack=hk, x_mm=float(m.xc[i] / MM), y_mm=float(m.yc[j] / MM),
                           layer=lay[0] if lay else "?")
    # DRAM core dies only (the refresh limit applies there) + stack gradient at PHY column
    core = mask & (m.mat == m.mat_names.index("hbm_core"))
    r["T_dram_max"] = float(T[core].max())
    r["T_base_max"] = float(T[mask & (m.mat == m.mat_names.index("hbm_base"))].max())
    hx0, hx1 = meta["hx"]
    yc = meta["ycs"][int(hk[3:])]
    dm = (meta["p"]["hbm_fp"] - meta["p"]["hbm_die"]) / 2
    for lab, xm in (("phy", hx0 + dm + meta["p"]["phy_w"] / 2), ("mid", (hx0 + hx1) / 2)):
        ii = int(np.searchsorted(m.xe, xm * MM) - 1)
        jj = int(np.searchsorted(m.ye, max(yc, 0.01) * MM) - 1)
        ks = [kk for kk in range(T.shape[2]) if mask[ii, jj, kk]]
        r[f"hbm_dT_stack_{lab}"] = float(T[ii, jj, ks[0]] - T[ii, jj, ks[-1]])
    r["T_lid_max"] = float(T[m.tags["lid"]].max())
    top, bot = m.heat_out(T)
    r["Q_top_frac"] = top / (top + bot)
    return r


def run(params, extra_q=True):
    t0 = time.time()
    m, qg, qh, meta = build(params)
    Ts = m.solve(meta["p"]["h_top"], meta["p"]["t_cool"], meta["p"]["h_bot"], meta["p"]["t_board"],
                 q_list=[qg + qh] + ([qg, qh] if extra_q else []))
    out = summarize(m, Ts[0], meta)
    if extra_q:
        # superposition: rise above the zero-power field (= T with q=0) split by source
        T0 = m.solve(meta["p"]["h_top"], meta["p"]["t_cool"], meta["p"]["h_bot"], meta["p"]["t_board"],
                     q_list=[np.zeros(m.shape)])[0]
        hk = out["hbm_hot_at"]["stack"]
        mask = m.tags[hk]
        flat = np.where(mask, Ts[0], -np.inf)
        idx = np.unravel_index(np.argmax(flat), flat.shape)
        out["hbm_split"] = dict(base=float(T0[idx]), from_gpu=float(Ts[1][idx] - T0[idx]),
                                from_hbm=float(Ts[2][idx] - T0[idx]))
        gm = np.where(m.tags["gpu"], Ts[0], -np.inf)
        gi = np.unravel_index(np.argmax(gm), gm.shape)
        out["gpu_split"] = dict(base=float(T0[gi]), from_gpu=float(Ts[1][gi] - T0[gi]),
                                from_hbm=float(Ts[2][gi] - T0[gi]))
    out["cells"] = int(np.prod(m.shape))
    out["secs"] = round(time.time() - t0, 1)
    return out, (m, Ts, meta)


if __name__ == "__main__":
    params = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    out, _ = run(params)
    print(json.dumps(out, indent=1))
