"""Quarter model: SoC die + on-package LPDDR packages on an organic substrate (Lunar Lake /
Apple-M class).  Flip-chip SoC; each LPDDR package = small substrate + wire-bonded die
stack (DAF between dies) in mold.  Heat spreader / vapor-chamber plate on top: SoC via a
copper shim + TIM, memory via a gap pad (or air).  Units mm/um in params.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

import pkgtherm as pt

MM, UM = 1e-3, 1e-6

BASE = dict(
    pkg_half=13.5, sub_t=1.0, sub_kxy=25.0, sub_kz=1.0,
    soc_w=10.0, soc_l=12.0, soc_t=400, soc_beol_t=12, soc_beol_kz=1.0, k_si=130.0,
    soc_p=30.0, hs=None,                       # hotspot (x,y,w,l,W_full) in die coords
    c4_t=70, c4_kz=6.0, c4_kxy=0.5,
    mem_w=7.5, mem_l=8.0, gap=1.5, n_mem_side=1, mem_p=1.0,
    mem_sub_t=200, mem_sub_kz=1.0, mem_sub_kxy=15.0, mem_ball_t=200, mem_ball_kz=3.0,
    n_mem_die=4, mem_die_t=50, daf_t=10, daf_k=0.3, mem_mold_k=0.8, mem_h=0.8,
    mem_contact="pad", pad_k=3.0,             # pad | air
    soc_tim_t=50, soc_tim_k=5.0, shim_k=390.0,
    plate_t=0.6, plate_kxy=3000.0, plate_kz=30.0,  # vapor chamber (effective)
    h_top=4000.0, t_amb=35.0, h_bot=300.0, t_board=45.0,
    gapfill_k=None,                            # underfill/mold between SoC and memory
    hx_fine=0.2, hx_coarse=0.6, hz=40,
)


def build(p):
    p = {**BASE, **p}
    g = lambda v: v * MM
    u = lambda v: v * UM
    H = p["pkg_half"]
    sx, sy = p["soc_w"] / 2, p["soc_l"] / 2
    mx0 = sx + p["gap"]; mx1 = mx0 + p["mem_w"]
    my0, my1 = 0.0, p["mem_l"] / 2           # one package per side, centred on y=0
    zsub = (0.0, g(p["sub_t"]))
    zc4 = (zsub[1], zsub[1] + u(p["c4_t"]))
    zbeol = (zc4[1], zc4[1] + u(p["soc_beol_t"]))
    zdev = (zbeol[1], zbeol[1] + u(3))
    zsoc_top = zbeol[1] + u(p["soc_t"])
    zball = (zsub[1], zsub[1] + u(p["mem_ball_t"]))
    zmsub = (zball[1], zball[1] + u(p["mem_sub_t"]))
    zmem_top = zmsub[1] + g(p["mem_h"])
    dies = []
    zz = zmsub[1]
    for i in range(p["n_mem_die"]):
        dies.append(("daf", zz, zz + u(p["daf_t"]))); zz += u(p["daf_t"])
        dies.append(("die", zz, zz + u(p["mem_die_t"]))); zz += u(p["mem_die_t"])
    ztop_parts = max(zsoc_top + u(p["soc_tim_t"]), zmem_top + u(100))
    zpad = (zmem_top, ztop_parts)
    zshim = (zsoc_top + u(p["soc_tim_t"]), ztop_parts)
    zplate = (ztop_parts, ztop_parts + g(p["plate_t"]))
    zb = [*zsub, *zc4, *zbeol, *zdev, zsoc_top, *zball, *zmsub, zmem_top, *zpad, *zshim, *zplate]
    zb += [v for _, a, b in dies for v in (a, b)]
    def hzf(zm):
        return g(0.25) if zm < zsub[1] else u(p["hz"])
    ze = pt.axis_edges(sorted(set(np.round(zb, 12))), hzf)
    xb = [0, sx, mx0, mx1, H]
    yb = [0, sy, my1, H]
    if p["hs"]:
        hx, hy, hw, hl, _ = p["hs"]
        xb += [max(0, hx - hw / 2), hx + hw / 2]; yb += [max(0, hy - hl / 2), hy + hl / 2]
    fine = mx1 + 1
    hxf = lambda xm: g(p["hx_fine"]) if xm / MM < fine else g(p["hx_coarse"])
    m = pt.Model(pt.axis_edges([g(v) for v in xb], hxf), pt.axis_edges([g(v) for v in yb], hxf), ze)
    box = lambda x0, x1, y0, y1, zr: (g(x0), g(x1), g(y0), g(y1), zr[0], zr[1])
    m.paint((-1, 1, -1, 1, -1, 1), 0.03, "air")
    m.paint(box(0, H, 0, H, zsub), (p["sub_kxy"], p["sub_kxy"], p["sub_kz"]), "substrate", "substrate")
    if p["gapfill_k"] is not None:
        m.paint(box(sx, mx0, 0, max(sy, my1), (zsub[1], zsoc_top)), p["gapfill_k"], "gapfill", "gapfill")
    m.paint(box(0, sx, 0, sy, zc4), (p["c4_kxy"], p["c4_kxy"], p["c4_kz"]), "c4", "c4")
    m.paint(box(0, sx, 0, sy, zbeol), (20.0, 20.0, p["soc_beol_kz"]), "soc_beol", "soc")
    m.paint(box(0, sx, 0, sy, (zbeol[1], zsoc_top)), p["k_si"], "soc_si", "soc")
    m.paint(box(0, sx, 0, sy, (zsoc_top, zshim[0])), p["soc_tim_k"], "soc_tim", "soc_tim")
    m.paint(box(0, sx, 0, sy, zshim), p["shim_k"], "shim", "shim")
    m.paint(box(mx0, mx1, my0, my1, zball), (0.5, 0.5, p["mem_ball_kz"]), "mem_balls", "mem")
    m.paint(box(mx0, mx1, my0, my1, zmsub), (p["mem_sub_kxy"],) * 2 + (p["mem_sub_kz"],), "mem_sub", "mem")
    m.paint(box(mx0, mx1, my0, my1, (zmsub[1], zmem_top)), p["mem_mold_k"], "mem_mold", "mem")
    dm = 0.4
    for name, a, b in dies:
        m.paint(box(mx0 + dm, mx1 - dm, my0, my1 - dm, (a, b)),
                p["k_si"] if name == "die" else p["daf_k"], "mem_die" if name == "die" else "daf", "mem")
    if p["mem_contact"] == "pad":
        m.paint(box(mx0, mx1, my0, my1, zpad), p["pad_k"], "pad", "pad")
    m.paint(box(0, H, 0, H, zplate), (p["plate_kxy"], p["plate_kxy"], p["plate_kz"]), "plate", "plate")
    m.source(box(0, sx, 0, sy, zdev), p["soc_p"] / 4 - (p["hs"][4] / 4 if p["hs"] else 0))
    if p["hs"]:
        hx, hy, hw, hl, W = p["hs"]
        m.source(box(max(0, hx - hw / 2), hx + hw / 2, max(0, hy - hl / 2), hy + hl / 2, zdev), W / 4)
    q_soc = m.q.copy(); m.q[:] = 0
    nd = sum(1 for d in dies if d[0] == "die")
    for name, a, b in dies:
        if name == "die":
            m.source(box(mx0 + dm, mx1 - dm, my0, my1 - dm, (a, a + u(3))), p["mem_p"] / 2 / nd)
    q_mem = m.q.copy(); m.q = q_soc + q_mem
    return m, q_soc, q_mem, p


def run(params):
    t0 = time.time()
    m, qs, qm, p = build(params)
    T, Ts, Tm, T0 = m.solve(p["h_top"], p["t_amb"], p["h_bot"], p["t_board"],
                            q_list=[qs + qm, qs, qm, np.zeros(m.shape)])
    die = m.mat == m.mat_names.index("mem_die")
    r = dict(T_soc=float(T[m.tags["soc"]].max()), T_mem=float(T[die].max()),
             T_plate=float(T[m.tags["plate"]].max()))
    i = np.unravel_index(np.argmax(np.where(die, T, -np.inf)), T.shape)
    r["mem_split"] = dict(base=float(T0[i]), from_soc=float(Ts[i] - T0[i]), from_mem=float(Tm[i] - T0[i]))
    top, bot = m.heat_out(T)
    r["Q_top_frac"] = top / (top + bot)
    r["secs"] = round(time.time() - t0, 1)
    return r, (m, (T, Ts, Tm, T0), p)


if __name__ == "__main__":
    print(json.dumps(run(json.loads(sys.argv[1]) if len(sys.argv) > 1 else {})[0], indent=1))
