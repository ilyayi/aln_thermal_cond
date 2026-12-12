"""Inside-the-die thermal models (units: um in params).

Cell A  beol_cell(p):  explicit Manhattan BEOL (contacts, alternating x/y Cu lines, vias at
        line crossings, etch-stop caps) on Si, in a small mirror-symmetric box.
        -> effective cross-plane R'' and kz of the BEOL for a given dielectric.
Cell B  tsv_cell(p):   one TSV pitch (quarter cell around a TSV) through a hybrid-bonded
        die period: BEOL (homogenised from cell A, Cu column above the TSV), Si with Cu TSV +
        liner ("wrap"), backside passivation, bond layer with Cu pads.  Repeated n_per times;
        R'' per period from the middle one.
The liner is lumped as one shell whose conductance G_wrap = 1/(t/k + 1/G_si + 1/G_cu)
(per unit area) -- the quantity to measure.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np

import pkgtherm as pt

UM = 1e-6

# dielectric / film options (k in W/mK).  AlN numbers are thin-film values; see RESULTS.
DIEL = {"sio2": 1.4, "lowk": 0.35, "sicn": 1.3, "sin": 1.5, "aln_lo": 5.0, "aln": 15.0, "aln_hi": 60.0}

BEOL_BASE = dict(
    L=2.0, hx=0.025,
    si_t=1.0, k_si=130.0,
    ild="sio2", k_ild=None, cap="sicn", k_cap=None, cap_t=0.025,
    pmd_t=0.15, f_ct=0.02, k_w=60.0,
    # (thickness, pitch, line width fraction, Cu k) for metal levels, bottom up
    levels=[(0.12, 0.2, 0.5, 180.0), (0.15, 0.2, 0.5, 200.0), (0.4, 0.5, 0.5, 300.0), (0.9, 1.0, 0.5, 350.0)],
    via_t=[0.12, 0.15, 0.35], f_via=0.02, k_via=200.0,
    k_ild_xy=None, k_cap_xy=None,          # in-plane k of the films (AlN films are anisotropic)
    up_from=None, k_up=None, k_up_xy=None,  # partial swap: ILD of metal level >= up_from (and its via) gets k_up
    # interface conductances W/m2K: metal/dielectric (incl. Ta/TaN barrier), via-bottom
    # barrier, dielectric/dielectric, Si/dielectric, W/Si (silicide)
    G_md=30e6, G_mm=1e9, G_dd=300e6, G_sid=500e6, G_wsi=1e9,
    seed=1,
)


def _k(p, key):
    v = p["k_" + key]
    return v if v is not None else DIEL[p[key]]


def beol_cell(params=None):
    p = {**BEOL_BASE, **(params or {})}
    rng = np.random.default_rng(p["seed"])
    L, u = p["L"], UM
    k_ild, k_cap = _k(p, "ild"), _k(p, "cap")
    # z layout
    z = [0.0]
    lay = []
    def add(name, t, **kw):
        lay.append(dict(name=name, z0=z[-1], z1=z[-1] + t, **kw)); z.append(z[-1] + t)
    add("si", p["si_t"])
    add("pmd", p["pmd_t"])
    for i, (t, pitch, wf, kcu) in enumerate(p["levels"]):
        add(f"M{i+1}", t, pitch=pitch, wf=wf, kcu=kcu, dir="x" if i % 2 == 0 else "y")
        add(f"cap{i+1}", p["cap_t"])
        if i < len(p["via_t"]):
            add(f"V{i+1}", p["via_t"][i])
    add("sink", 0.05)
    zb = [v for l in lay for v in (l["z0"], l["z1"])]
    xb = [0.0, L]
    for l in lay:
        if l["name"].startswith("M"):
            n = round(L / l["pitch"])
            for j in range(n):
                c = (j + 0.5) * l["pitch"]
                xb += [c - l["wf"] * l["pitch"] / 2, c + l["wf"] * l["pitch"] / 2]
    xe = pt.axis_edges([v * u for v in xb], lambda _: p["hx"] * u)
    def hz(zm):
        for l in lay:
            if l["z0"] * u <= zm <= l["z1"] * u:
                return max(0.01, min(0.05, (l["z1"] - l["z0"]) / 3)) * u
        return 0.05 * u
    ze = pt.axis_edges([v * u for v in zb], hz)
    m = pt.Model(xe, xe, ze)
    def box(x0, x1, y0, y1, l):
        return (x0 * u, x1 * u, y0 * u, y1 * u, l["z0"] * u, l["z1"] * u)
    full = lambda l: box(-1, L + 1, -1, L + 1, l)
    lines = {}
    for l in lay:
        nm = l["name"]
        if nm == "si":
            m.paint(full(l), p["k_si"], "si")
        elif nm == "sink":
            m.paint(full(l), 1e4, "sink")
        elif nm.startswith("cap"):
            kx = p["k_cap_xy"] or k_cap
            m.paint(full(l), (kx, kx, k_cap), "cap")
        elif p["up_from"] and nm[0] in "MV" and int(nm[1:]) >= p["up_from"]:
            m.paint(full(l), (p["k_up_xy"] or p["k_up"], p["k_up_xy"] or p["k_up"], p["k_up"]), "ild")
        else:
            kx = p["k_ild_xy"] or k_ild
            m.paint(full(l), (kx, kx, k_ild), "ild")
        if nm.startswith("M"):
            n = round(L / l["pitch"])
            cs = [(j + 0.5) * l["pitch"] for j in range(n)]
            w = l["wf"] * l["pitch"]
            for c in cs:
                if l["dir"] == "x":
                    m.paint(box(-1, L + 1, c - w / 2, c + w / 2, l), l["kcu"], "cu")
                else:
                    m.paint(box(c - w / 2, c + w / 2, -1, L + 1, l), l["kcu"], "cu")
            lines[nm] = (l["dir"], cs, w)
    # contacts: Si -> M1 lines (M1 runs along x at y=cs)
    d1, cs1, w1 = lines["M1"]
    pmd = [l for l in lay if l["name"] == "pmd"][0]
    s = w1
    slots = [(x, y) for y in cs1 for x in np.arange(s / 2, L, 2 * s)]
    nct = min(len(slots), round(p["f_ct"] * L * L / (s * s)))
    for k in rng.choice(len(slots), nct, replace=False):
        x, y = slots[k]
        m.paint(box(x - s / 2, x + s / 2, y - s / 2, y + s / 2, pmd), p["k_w"], "w")
    # vias at crossings of M_i and M_{i+1}; caps above M_i are pierced
    nvia = []
    for i in range(len(p["via_t"])):
        a, b = lines[f"M{i+1}"], lines[f"M{i+2}"]
        xs = a[1] if a[0] == "y" else b[1]
        ys = a[1] if a[0] == "x" else b[1]
        s = min(a[2], b[2])
        cross = [(x, y) for x in xs for y in ys]
        n = min(len(cross), max(1, round(p["f_via"] * L * L / (s * s))))
        vl = [l for l in lay if l["name"] == f"V{i+1}"][0]
        cl = [l for l in lay if l["name"] == f"cap{i+1}"][0]
        for k in rng.choice(len(cross), n, replace=False):
            x, y = cross[k]
            for l in (cl, vl):
                m.paint(box(x - s / 2, x + s / 2, y - s / 2, y + s / 2, l), p["k_via"], "cu_via")
        nvia.append(n * s * s / (L * L))
    for a_ in ("cu", "cu_via", "w"):
        for b_ in ("ild", "cap"):
            m.tbr[(a_, b_)] = p["G_md"]
    m.tbr[("cu_via", "cu")] = p["G_mm"]
    m.tbr[("w", "cu")] = p["G_mm"]
    m.tbr[("ild", "cap")] = p["G_dd"]
    m.tbr[("si", "ild")] = p["G_sid"]
    m.tbr[("w", "si")] = p["G_wsi"]
    qpp = 1e6
    si = lay[0]
    k0 = int(np.searchsorted(ze, 0.02 * u))
    m.q[:, :, :max(1, k0)] = 0
    vol = m.dx[:, None, None] * m.dy[None, :, None] * m.dz[None, None, :1]
    m.q[:, :, :1] = qpp * (L * u) ** 2 * vol / vol.sum()
    T = m.solve(1e14, 0.0, 1e-12, 0.0, rtol=1e-11)
    kt = int(np.searchsorted(m.zc, si["z1"] * u)) - 1      # top Si cell
    A = m.dx[:, None] * m.dy[None, :]
    Tsi = float((T[:, :, kt] * A).sum() / A.sum())
    Tsi -= qpp * (si["z1"] * u - m.zc[kt]) / p["k_si"]
    t_beol = (lay[-1]["z0"] - si["z1"]) * u
    R = Tsi / qpp
    return dict(R=R, kz=t_beol / R, t=t_beol / u, f_via_actual=nvia, cells=int(np.prod(m.shape)),
                k_ild=k_ild, k_cap=k_cap)


# ---------------------------------------------------------------------- cell B
TSV_BASE = dict(
    pitch=40.0, r_tsv=2.5, t_liner=0.2, k_liner=1.4, G_si_liner=None, G_liner_cu=None,
    k_cu=380.0, k_si=130.0, si_t=25.0, n_per=3, tsv=True,
    # BEOL: homogenised away from the column; column (radius r_col) above the TSV
    beol_t=3.0, beol_kz=1.0, beol_kxy=40.0, r_col=3.5, col_kz=60.0, col_kxy=150.0,
    # backside passivation (Cu nail of radius r_tsv through it), bond layer with pads
    bsp_t=0.5, k_bsp=1.3, bond_t=1.5, k_bond=1.3, r_pad=3.0, dummy_pitch=6.0, dummy_w=2.5,
    dummy=True, G_bond_diel=None, G_bond_cu=None, k_pad=None,
    hx_far=1.0, hx_near=0.05,
)


def wrap_conductance(p):
    """Per-area conductance of the liner shell incl. its two interfaces (W/m2K)."""
    r = p["t_liner"] * UM / p["k_liner"]
    for key in ("G_si_liner", "G_liner_cu"):
        if p.get(key):
            r += 1.0 / p[key]
    return 1.0 / r


def tsv_cell(params=None):
    p = {**TSV_BASE, **(params or {})}
    u = UM
    H = p["pitch"] / 2
    rt, tl = p["r_tsv"], p["t_liner"]
    # square TSV with the same area as the round one; liner shell of the same thickness
    a = math.sqrt(math.pi) * rt / 2          # half side of equal-area square
    ac = math.sqrt(math.pi) * p["r_col"] / 2
    ap = math.sqrt(math.pi) * p["r_pad"] / 2
    G = wrap_conductance(p)
    k_wrap = G * tl * u                       # effective k of the shell incl. TBRs
    # z stack
    z = [0.0]
    lay = []
    def add(name, t):
        lay.append((name, z[-1], z[-1] + t)); z.append(z[-1] + t)
    add("src_si", 2.0)
    for i in range(p["n_per"]):
        add(f"beol{i}", p["beol_t"])
        add(f"si{i}", p["si_t"])
        add(f"bsp{i}", p["bsp_t"])
        add(f"bond{i}", p["bond_t"])
    add("sink", 2.0)
    zb = [v for _, a0, b0 in lay for v in (a0, b0)]
    xb = [0, a, a + tl, ac, ap, H]
    if p["dummy"]:
        n = int(H // p["dummy_pitch"]) + 1
        for j in range(n):
            c = j * p["dummy_pitch"]
            xb += [c - p["dummy_w"] / 2, c + p["dummy_w"] / 2]
    xb = sorted(v for v in set(xb) if 0 <= v <= H)
    near = a + tl + 2.0
    def hxf(xm):
        xm /= u
        if xm < near:
            return min(p["hx_near"] * (1 + 2 * abs(xm - a - tl / 2)), 0.4) * u
        return p["hx_far"] * u
    xe = pt.axis_edges([v * u for v in xb], hxf)
    def hz(zm):
        for nm, a0, b0 in lay:
            if a0 * u <= zm <= b0 * u:
                t = b0 - a0
                return (t / 10 if nm.startswith("si") else max(t / 4, 0.1)) * u
        return u
    ze = pt.axis_edges([v * u for v in zb], hz)
    m = pt.Model(xe, xe, ze)
    def box(x0, x1, y0, y1, zr):
        return (x0 * u, x1 * u, y0 * u, y1 * u, zr[1] * u, zr[2] * u)
    BIG = H + 1
    for L_ in lay:
        nm = L_[0]
        full = box(-1, BIG, -1, BIG, L_)
        if nm in ("src_si", "sink"):
            m.paint(full, p["k_si"] if nm == "src_si" else 1e4, nm)
        elif nm.startswith("beol"):
            m.paint(full, (p["beol_kxy"], p["beol_kxy"], p["beol_kz"]), "beol")
            if p["tsv"]:
                m.paint(box(-1, ac, -1, ac, L_), (p["col_kxy"], p["col_kxy"], p["col_kz"]), "beol_col")
        elif nm.startswith("si"):
            m.paint(full, p["k_si"], "si")
            if p["tsv"]:
                m.paint(box(-1, a + tl, -1, a + tl, L_), k_wrap, "liner")
                m.paint(box(-1, a, -1, a, L_), p["k_cu"], "cu")
        elif nm.startswith("bsp"):
            m.paint(full, p["k_bsp"], "bsp")
            if p["tsv"]:
                m.paint(box(-1, a, -1, a, L_), p["k_cu"], "cu")
        elif nm.startswith("bond"):
            kd = p["k_bond"]
            m.paint(full, kd, "bond")
            pads = []
            if p["tsv"]:
                pads.append((0, 0, ap))
            if p["dummy"]:
                n = int(H // p["dummy_pitch"]) + 1
                for i in range(n):
                    for j in range(n):
                        cx, cy = i * p["dummy_pitch"], j * p["dummy_pitch"]
                        if p["tsv"] and max(cx, cy) < ap + p["dummy_w"]:
                            continue
                        pads.append((cx, cy, p["dummy_w"] / 2))
            for cx, cy, h in pads:
                m.paint(box(cx - h, cx + h, cy - h, cy + h, L_), p["k_pad"] or p["k_cu"], "cu")
    # bond-interface TBRs as a thin factor on the bond layer (series, per material)
    if p["G_bond_diel"] or p["G_bond_cu"]:
        for nm, a0, b0 in lay:
            if not nm.startswith("bond"):
                continue
            t = (b0 - a0) * u
            sel = (m.zc > a0 * u) & (m.zc < b0 * u)
            for mat, Gk in (("bond", "G_bond_diel"), ("cu", "G_bond_cu")):
                if not p[Gk]:
                    continue
                mm = (m.mat == m.mat_names.index(mat)) & sel[None, None, :]
                kz = m.k[..., 2]
                kz[mm] = t / (t / kz[mm] + 1.0 / p[Gk])
    qpp = 1e5
    vol = m.dx[:, None, None] * m.dy[None, :, None] * m.dz[None, None, :1]
    m.q[:] = 0
    m.q[:, :, :1] = qpp * (H * u) ** 2 * vol / vol.sum()
    T = m.solve(1e14, 0.0, 1e-12, 0.0, rtol=1e-11)
    A = m.dx[:, None] * m.dy[None, :]
    def plane(zum):
        k = int(np.searchsorted(m.zc, zum * u))
        return float((T[:, :, k] * A).sum() / A.sum())
    sis = [(a0 + b0) / 2 for nm, a0, b0 in lay if nm.startswith("si")]
    mid = len(sis) // 2
    Rp = (plane(sis[mid - 1]) - plane(sis[mid])) / qpp
    t_per = (p["beol_t"] + p["si_t"] + p["bsp_t"] + p["bond_t"]) * u
    # per-layer breakdown of the middle period (area-averaged plane temps at layer bounds)
    per = [l for l in lay if l[0].endswith(str(mid))]
    bounds = [per[0][1]] + [l[2] for l in per]
    temps = []
    for zum in bounds:
        k = int(np.searchsorted(m.ze, zum * u))
        Tk = 0.5 * (T[:, :, k - 1] + T[:, :, min(k, T.shape[2] - 1)])
        temps.append(float((Tk * A).sum() / A.sum()))
    brk = {per[i][0][:-1]: (temps[i] - temps[i + 1]) / qpp for i in range(len(per))}
    # heat carried by the Cu in the middle Si layer
    km = int(np.searchsorted(m.zc, sis[mid] * u))
    cu = m.mat[:, :, km] == m.mat_names.index("cu") if "cu" in m.mat_names else np.zeros(A.shape, bool)
    flux_cu = 0.0
    if cu.any():
        dTdz = (T[:, :, km + 1] - T[:, :, km - 1]) / (m.zc[km + 1] - m.zc[km - 1])
        flux_cu = float((-m.k[:, :, km, 2] * dTdz * A)[cu].sum() / (qpp * A.sum()))
    return dict(R_period=Rp, kz_period=t_per / Rp, R_layers=brk, cu_flux_frac_si=flux_cu,
                G_wrap=G, cells=int(np.prod(m.shape)))


if __name__ == "__main__":
    which = sys.argv[1]
    prm = json.loads(sys.argv[2]) if len(sys.argv) > 2 else {}
    print(json.dumps((beol_cell if which == "beol" else tsv_cell)(prm), indent=1))


# ---------------------------------------------------------------------- slab for videos
SLAB_BASE = dict(
    W=320.0, pitch=40.0, field_x1=200.0, n_die=4, base_t=40.0, top_t=50.0,
    hs=(60.0, 140.0, 3.0), bg_wmm2=0.2,          # hotspot x0, x1 (um), W/mm2 in the base die
    field_x0=0.0, core_wmm2=0.0,                 # TSV field start; DRAM power per core die (W/mm2)

    hz_div=1.0,                                  # >1 refines z in every layer
    h_top=1e5, h_bot=1e3, hx_far=2.0,
)


def stack_slab(params=None):
    """x-z slab through a TSV row of a hybrid-bonded stack: base die + n_die core dies.
    y spans half a TSV pitch (mirror planes) so it is one row of a periodic TSV array.
    TSVs only for x < field_x1.  Returns model + layer list for plotting."""
    p = {**TSV_BASE, **SLAB_BASE, **(params or {})}
    u = UM
    Hy = p["pitch"] / 2
    a = math.sqrt(math.pi) * p["r_tsv"] / 2
    ac = math.sqrt(math.pi) * p["r_col"] / 2
    ap = math.sqrt(math.pi) * p["r_pad"] / 2
    tl = p["t_liner"]
    k_wrap = wrap_conductance(p) * tl * u
    xs_tsv = [p["field_x0"] + p["pitch"] / 2 + i * p["pitch"]
              for i in range(int((p["field_x1"] - p["field_x0"]) // p["pitch"]))]
    z = [0.0]
    lay = []
    def add(name, t):
        lay.append((name, z[-1], z[-1] + t)); z.append(z[-1] + t)
    add("bbeol", p["beol_t"]); add("bsi", p["base_t"])
    for i in range(p["n_die"]):
        add(f"bsp{i}", p["bsp_t"]); add(f"bond{i}", p["bond_t"]); add(f"beol{i}", p["beol_t"])
        add(f"si{i}", p["top_t"] if i == p["n_die"] - 1 else p["si_t"])
    xb = [0, p["W"], p["hs"][0], p["hs"][1], p["field_x0"], p["field_x1"]]
    for xc in xs_tsv:
        xb += [xc - ap, xc - ac, xc - a - tl, xc - a, xc + a, xc + a + tl, xc + ac, xc + ap]
    pads_x = [i * 6.0 for i in range(int(p["W"] // 6.0) + 1)] if p["dummy"] else []
    xb += [v for c in pads_x for v in (c - p["dummy_w"] / 2, c + p["dummy_w"] / 2)]
    yb = [0, Hy, a, a + tl, ac, ap] + ([v for c in (0, 6.0, 12.0, 18.0) for v in (c - p["dummy_w"] / 2, c + p["dummy_w"] / 2)]
                                        if p["dummy"] else [])
    xb = sorted(v for v in set(np.round(xb, 6)) if 0 <= v <= p["W"])
    yb = sorted(v for v in set(np.round(yb, 6)) if 0 <= v <= Hy)
    def hx(xm):
        xm /= u
        d = min([abs(xm - xc) for xc in xs_tsv] or [1e9])
        return (p["hx_tsv"] if d < a + tl + 0.5 else p["hx_pad"] if d < ap + 1 else p["hx_far"]) * u
    xe = pt.axis_edges([v * u for v in xb], hx)
    ye = pt.axis_edges([v * u for v in yb], lambda ym: (p["hy_tsv"] if ym / u < a + tl + 0.5 else p["hy_far"]) * u)
    def hz(zm):
        for nm, a0, b0 in lay:
            if a0 * u <= zm <= b0 * u:
                t = b0 - a0
                return (t / 8 if "si" in nm else max(t / 3, 0.17)) / p["hz_div"] * u
        return u
    zbk = {v for _, a0, b0 in lay for v in (a0, b0)} | {lay[1][1] + 2.0}
    ze = pt.axis_edges([v * u for v in sorted(zbk)], hz)
    m = pt.Model(xe, ye, ze)
    BIG = 1e4
    def box(x0, x1, y0, y1, L_):
        return (x0 * u, x1 * u, y0 * u, y1 * u, L_[1] * u, L_[2] * u)
    for L_ in lay:
        nm = L_[0]
        full = box(-1, BIG, -1, BIG, L_)
        if "beol" in nm:
            m.paint(full, (p["beol_kxy"], p["beol_kxy"], p["beol_kz"]), "beol", rc=1.9e6)
            for xc in xs_tsv:
                m.paint(box(xc - ac, xc + ac, -1, ac, L_), (p["col_kxy"], p["col_kxy"], p["col_kz"]), "beol_col", rc=3e6)
        elif "si" in nm:
            m.paint(full, p["k_si"], "si")
            if nm != "bsi" or True:
                for xc in xs_tsv:
                    m.paint(box(xc - a - tl, xc + a + tl, -1, a + tl, L_), k_wrap, "liner", rc=2.0e6)
                    m.paint(box(xc - a, xc + a, -1, a, L_), p["k_cu"], "cu")
        elif nm.startswith("bsp"):
            m.paint(full, p["k_bsp"], "bsp", rc=2.0e6)
            for xc in xs_tsv:
                m.paint(box(xc - a, xc + a, -1, a, L_), p["k_cu"], "cu")
        elif nm.startswith("bond"):
            m.paint(full, p["k_bond"], "bond", rc=2.0e6)
            for cx in pads_x:
                if any(abs(cx - xc) < ap + p["dummy_w"] for xc in xs_tsv):
                    continue
                for cy in (0, 6.0, 12.0, 18.0):
                    h = p["dummy_w"] / 2
                    m.paint(box(cx - h, cx + h, cy - h, cy + h, L_), p["k_cu"], "cu")
            for xc in xs_tsv:
                m.paint(box(xc - ap, xc + ap, -1, ap, L_), p["k_pad"] or p["k_cu"], "cu")
    # sources in the base die device layer (bottom 2 um of base Si)
    bs = [l for l in lay if l[0] == "bsi"][0]
    dev = (bs[0], bs[1], bs[1] + 2.0)
    Hy_m = Hy * u
    m.source(box(0, p["W"], -1, BIG, dev), p["bg_wmm2"] * 1e6 * p["W"] * u * Hy_m)
    x0, x1, wmm = p["hs"]
    m.source(box(x0, x1, -1, BIG, dev), (wmm - p["bg_wmm2"]) * 1e6 * (x1 - x0) * u * Hy_m)
    if p["core_wmm2"]:   # core dies face down: devices in the bottom 2 um of each core Si
        for nm, a0, _ in lay:
            if nm.startswith("si"):
                m.source(box(0, p["W"], -1, BIG, (nm, a0, a0 + 2.0)), p["core_wmm2"] * 1e6 * p["W"] * u * Hy_m)
    return m, lay, p
