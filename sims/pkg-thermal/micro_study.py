"""Sweeps over the inside-the-die cells (micro.py).
    python micro_study.py A      # BEOL cell: dielectric x via density x seed  -> results/microA.jsonl
    python micro_study.py B      # TSV-pitch cell factorial (needs A)           -> results/microB.jsonl
"""
from __future__ import annotations

import itertools
import json
import os
import sys
from multiprocessing import Pool

import micro

# AlN films: cross-plane k as given, in-plane 5 W/mK (Vaziri AFM 2025: in-plane 2.5-9);
# Cu(barrier)/AlN conductance unknown -> 100 MW/m2K baseline (swept); AlN/Si 100 MW/m2K.
_ALN = dict(k_ild_xy=5.0, k_cap_xy=5.0, G_md=100e6, G_dd=1e9, G_sid=100e6)
COMBOS = {  # BEOL cell variants
    "lowk/SiCN": dict(ild="lowk", cap="sicn"), "SiO2/SiCN": dict(ild="sio2", cap="sicn"),
    "AlN5/AlN5": dict(ild="aln_lo", cap="aln_lo", **_ALN),
    "AlN15/SiCN": dict(ild="aln", cap="sicn", **{**_ALN, "G_dd": 150e6}),
    "AlN15/AlN15": dict(ild="aln", cap="aln", **_ALN),
    "AlN60/AlN60": dict(ild="aln_hi", cap="aln_hi", **_ALN),
    # partial swaps (stage 2): AlN caps only; AlN caps + AlN ILD in the thick upper levels (M3, V3, M4)
    "SiO2/AlN15": dict(ild="sio2", cap="aln", k_cap_xy=5.0, G_dd=150e6),
    "SiO2+AlN15up/AlN15": dict(ild="sio2", cap="aln", k_cap_xy=5.0, G_dd=150e6, up_from=3, k_up=15.0, k_up_xy=5.0),
}
FVIA = (0.002, 0.005, 0.01, 0.02, 0.05)
COLUMN = dict(f_via=0.25, levels=[(0.12, 0.2, 0.9, 180.0), (0.15, 0.2, 0.9, 200.0),
                                  (0.4, 0.5, 0.9, 300.0), (0.9, 1.0, 0.9, 350.0)])


def casesA():
    out = []
    for name, c in COMBOS.items():
        for f in FVIA:
            for s in (1, 2, 3):
                out.append((f"{name}|f{f}|s{s}", dict(c, f_via=f, seed=s)))
        out.append((f"{name}|column", dict(c, **COLUMN)))
    # interface sensitivity at f_via 0.02
    for G in (10e6, 30e6, 100e6, 300e6, 1e9):
        out.append((f"SiO2/SiCN|Gmd{G:g}", dict(COMBOS["SiO2/SiCN"], G_md=G)))
        out.append((f"AlN15/AlN15|Gmd{G:g}", dict(COMBOS["AlN15/AlN15"], G_md=G)))
    for G in (30e6, 100e6, 300e6, 1e9):
        out.append((f"AlN15/AlN15|Gsid{G:g}", dict(COMBOS["AlN15/AlN15"], G_sid=G)))
    for kc in (100.0, 200.0, 400.0):
        out.append((f"SiO2/SiCN|kvia{kc:g}", dict(COMBOS["SiO2/SiCN"], k_via=kc)))
    return out


def _A(args):
    lab, prm = args
    r = micro.beol_cell(prm)
    r["label"] = lab
    r["params"] = {k: v for k, v in prm.items() if k != "levels"}
    return r


def load(fn):
    return [json.loads(l) for l in open(fn)] if os.path.exists(fn) else []


def beol_table(f_via=0.02):
    """{combo: (kz mean over seeds, column kz)} from results/microA.jsonl"""
    rows = load("results/microA.jsonl")
    out = {}
    for name in COMBOS:
        ks = [r["kz"] for r in rows if r["label"].startswith(f"{name}|f{f_via}|")]
        col = [r["kz"] for r in rows if r["label"] == f"{name}|column"]
        if not ks or not col:
            continue
        out[name] = (sum(ks) / len(ks), col[0])
    return out


ELEM = {  # element -> (SiO2-world value, AlN-world value)
    "liner": (dict(k_liner=1.4, G_si_liner=500e6, G_liner_cu=30e6),
              dict(k_liner=micro.DIEL["aln"], G_si_liner=100e6, G_liner_cu=100e6)),
    "beol": ("SiO2/SiCN", "AlN15/AlN15"),
    "bsp": (dict(k_bsp=1.3), dict(k_bsp=micro.DIEL["aln"])),
    "bond": (dict(k_bond=1.3), dict(k_bond=micro.DIEL["aln"])),
}


def casesB():
    bt = beol_table()
    def beolp(combo):
        kz, col = bt[combo]
        return dict(beol_kz=kz, col_kz=col)
    out = []
    names = list(ELEM)
    for pitch in (20, 40, 80, None):
        for si_t in (25, 45):
            for bits in itertools.product((0, 1), repeat=4):
                if pitch is None and bits[0] == 1:
                    continue          # no TSV -> liner irrelevant
                prm = dict(si_t=si_t, pitch=pitch or 40, tsv=pitch is not None)
                for nm, b in zip(names, bits):
                    v = ELEM[nm][b]
                    prm.update(beolp(v) if nm == "beol" else v)
                tag = "".join(n[0].upper() if b else n[0] for n, b in zip(names, bits))
                out.append((f"p{pitch}|si{si_t}|{tag}", prm))
    # wrap-conductance sweep (pitch 40, Si 25): liner only, rest SiO2 world / rest AlN world
    for world in (0, 1):
        for G in (3e5, 1e6, 3e6, 1e7, 3e7, 1e8, 3e8, 1e9, 1e10):
            prm = dict(si_t=25, pitch=40, t_liner=0.2, k_liner=G * 0.2e-6)
            for nm in ("beol", "bsp", "bond"):
                v = ELEM[nm][world]
                prm.update(beolp(v) if nm == "beol" else v)
            out.append((f"wrap|world{world}|G{G:g}", prm))
    # AlN film-k uncertainty for the all-AlN die (no TSV and pitch 40)
    for kd, combo in ((5.0, "AlN5/AlN5"), (15.0, "AlN15/AlN15"), (60.0, "AlN60/AlN60")):
        for pitch in (40, None):
            prm = dict(si_t=25, pitch=pitch or 40, tsv=pitch is not None, k_liner=kd, k_bsp=kd,
                       k_bond=kd, **beolp(combo))
            out.append((f"alnk{kd:g}|p{pitch}", prm))
    # bond-interface TBRs (SiO2 world and AlN world), pitch 40
    for world in (0, 1):
        for Gd in (None, 3e8, 1e8, 3e7):
            prm = dict(si_t=25, pitch=40, G_bond_diel=Gd, G_bond_cu=1e9 if Gd else None)
            for nm in ELEM:
                v = ELEM[nm][world]
                prm.update(beolp(v) if nm == "beol" else v)
            out.append((f"bondtbr|world{world}|G{Gd}", prm))
    # dummy pads off
    out.append(("nodummy|SiO2", dict(si_t=25, pitch=40, dummy=False, **beolp("SiO2/SiCN"))))
    # today's HBM: ubump + MUF/NCF bond layer (bump on every TSV, no dummies), SiO2 vs AlN liner
    for kb, bn in ((0.3, "NCF"), (1.5, "MUF"), (3.0, "MUF+AlN")):
        for pitch in (40, 55, None):
            for li in (0, 1):
                if pitch is None and li:
                    continue
                prm = dict(si_t=30, pitch=pitch or 40, tsv=pitch is not None, bond_t=15, k_bond=kb,
                           r_pad=12.5, dummy=False, k_pad=60.0, bsp_t=0.5, k_bsp=1.3, **beolp("SiO2/SiCN"),
                           **ELEM["liner"][li])
                out.append((f"ubump|{bn}|p{pitch}|liner{'AlN' if li else 'SiO2'}", prm))
    return out


def _B(args):
    lab, prm = args
    r = micro.tsv_cell(prm)
    r["label"] = lab
    r["params"] = prm
    return r


def main():
    exp = sys.argv[1]
    os.makedirs("results", exist_ok=True)
    fn = f"results/micro{exp}.jsonl"
    done = {r["label"] for r in load(fn)}
    cs = [c for c in (casesA() if exp == "A" else casesB()) if c[0] not in done]
    print(f"{exp}: {len(cs)} cases", flush=True)
    with Pool(int(os.environ.get("WORKERS", 6))) as pool, open(fn, "a") as fh:
        for n, r in enumerate(pool.imap_unordered(_A if exp == "A" else _B, cs), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            v = r.get("kz", r.get("R_period"))
            print(f"[{n}/{len(cs)}] {r['label']} {v:.4g}", flush=True)


if __name__ == "__main__":
    main()
