"""Package cases (cowos) with HBM-stack layers taken from the micro cells (results/microB.jsonl).
Per die period: core BEOL (3 um) kz = 3um / R_beol; bond layer (bsp + bond) kz = t / (R_bsp + R_bond).
TSV field = central 1.5 mm strip (TSV-pitch cell values); rest of the die = no-TSV cell values.
    python pkg_micro.py   -> results/pkgmicro.jsonl"""
import json, os
from multiprocessing import Pool
import cowos
from study import SCEN

rows = {r["label"]: r for r in map(json.loads, open("results/microB.jsonl"))}
TSV_ZONE = (4.5, 6.0)            # mm from the GPU-side die edge


def layer_kz(label, bond_t_um):
    L = rows[label]["R_layers"]
    return 3e-6 / L["beol"], bond_t_um * 1e-6 / (L["bsp"] + L["bond"])


def world(field, rest, bond_t_um, base_beol_kz, bond_kxy):
    cb_f, bk_f = layer_kz(field, bond_t_um)
    cb_r, bk_r = layer_kz(rest, bond_t_um)
    return dict(bond_t=bond_t_um, bond_kz=bk_r, bond_kxy=bond_kxy, core_beol_t=3, core_beol_kz=cb_r,
                base_beol_kz=base_beol_kz,
                zones=[(TSV_ZONE[0], TSV_ZONE[1], dict(bond_kz=bk_f, core_beol_kz=cb_f))])


WORLDS = {
    "ubump NCF":             world("ubump|NCF|p40|linerSiO2", "ubump|NCF|p55|linerSiO2", 15.5, 3.75, 0.5),
    "ubump MUF":             world("ubump|MUF|p40|linerSiO2", "ubump|MUF|p55|linerSiO2", 15.5, 3.75, 0.5),
    "ubump MUF, no dummy bumps": world("ubump|MUF|p40|linerSiO2", "ubump|MUF|pNone|linerSiO2", 15.5, 3.75, 0.5),
    "ubump MUF, AlN liner":  world("ubump|MUF|p40|linerAlN", "ubump|MUF|p55|linerAlN", 15.5, 3.75, 0.5),
    "ubump MUF+AlN filler":  world("ubump|MUF+AlN|p40|linerSiO2", "ubump|MUF+AlN|p55|linerSiO2", 15.5, 3.75, 1.0),
    "HB SiO2 world":         world("p40|si25|lbbb", "pNone|si25|lbbb", 2.0, 3.75, 1.5),
    "HB AlN liner only":     world("p40|si25|Lbbb", "pNone|si25|lbbb", 2.0, 3.75, 1.5),
    "HB AlN BEOL only":      world("p40|si25|lBbb", "pNone|si25|lBbb", 2.0, 18.0, 1.5),
    "HB AlN bsp+bond only":  world("p40|si25|lbBB", "pNone|si25|lbBB", 2.0, 3.75, 8.0),
    "HB all AlN":            world("p40|si25|LBBB", "pNone|si25|lBBB", 2.0, 18.0, 8.0),
    "HB all AlN (k5 films)": world("alnk5|p40", "alnk5|pNone", 2.0, 9.85, 4.0),
    "HB all AlN (k60 films)": world("alnk60|p40", "alnk60|pNone", 2.0, 35.8, 20.0),
}
SC = {"hbm4": SCEN["hbm4"],
      "hbm4e20": dict(SCEN["hbm4"], n_core=20, core_t=20, hbm_p=40, gpu_p=1200)}


def cases():
    out = []
    for sc, S in SC.items():
        for wn, w in WORLDS.items():
            if wn.startswith("ubump") and sc == "hbm4e20":
                continue                          # 20-high needs hybrid bonding
            out.append((f"{sc}|{wn}", {**S, **w}))
    return out


def one(c):
    lab, prm = c
    try:
        r, _ = cowos.run(prm)
    except Exception as e:
        r = {"error": repr(e)}
    r["label"], r["params"] = lab, prm
    return r


if __name__ == "__main__":
    fn = "results/pkgmicro.jsonl"
    done = {json.loads(l)["label"] for l in open(fn)} if os.path.exists(fn) else set()
    todo = [c for c in cases() if c[0] not in done]
    print(len(todo), "cases", flush=True)
    with Pool(int(os.environ.get("WORKERS", 5))) as P, open(fn, "a") as fh:
        for r in P.imap_unordered(one, todo):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            print(r["label"], round(r.get("T_gpu", 0), 1), round(r.get("T_dram_max", 0), 1), r.get("error", ""), flush=True)
