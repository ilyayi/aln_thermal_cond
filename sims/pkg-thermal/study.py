"""Experiment table for the side-by-side (2.5D) study.  Usage:
    python study.py list
    python study.py run EXP [--shard i/n] [--workers N]
Each case writes one JSON line to results/EXP.jsonl (resumable: done labels skipped).
"""
from __future__ import annotations

import json
import os
import sys
from multiprocessing import Pool

import cowos
import mcm

SCEN = {
    # full-package numbers; quarter model handles symmetry
    "h100": dict(gpu_p=700, hbm_p=12, n_core=8, core_t=45, n_hbm_side=3),
    "b200die": dict(gpu_p=600, gpu_w=26, gpu_l=31, hbm_p=18, n_core=12, n_hbm_side=2,
                    hbm_pitch=12.0),
    "hbm4": dict(gpu_p=1000, hbm_p=30, n_core=16, core_t=25, bond_t=12, n_hbm_side=3),
}

TORNADO = [  # (name, param, kind)  kind: 'k' scale both, value for pairs
    ("cold plate h", "h_top"), ("TIM2 k", "tim2_k"), ("lid k", "lid_k"), ("TIM1 k", "tim1_k"),
    ("die Si k", "k_si"), ("GPU BEOL kz", "gpu_beol_kz"), ("ubump+UF kz", "ub_kz"),
    ("interposer RDL kz", "rdl_kz"), ("interposer RDL kxy", "rdl_kxy"),
    ("HBM bond kz", "bond_kz"), ("HBM bond kxy", "bond_kxy"), ("base BEOL kz", "base_beol_kz"),
    ("mold k", "mold_k"), ("C4 kz", "c4_kz"), ("substrate kz", "sub_kz"), ("board h", "h_bot"),
]


def _scale(base, key, f):
    v = {**cowos.BASE, **base}[key]
    return {key: v * f}


def cases(exp):
    out = []
    if exp == "tornado":
        for sc in ("h100", "hbm4"):
            out.append((f"{sc}|base", SCEN[sc]))
            for name, key in TORNADO:
                for f in (0.5, 2.0):
                    out.append((f"{sc}|{name}|x{f}", {**SCEN[sc], **_scale(SCEN[sc], key, f)}))
            for g in (0.3, 1.2, 2.5):
                out.append((f"{sc}|gap|{g}", {**SCEN[sc], "gap": g}))
    elif exp == "sweeps":
        for sc in ("h100", "hbm4"):
            S = SCEN[sc]
            for v in (6, 10, 15, 20, 25, 30, 40):
                out.append((f"{sc}|hbm_p|{v}", {**S, "hbm_p": v}))
            for v in (400, 700, 1000, 1200):
                out.append((f"{sc}|gpu_p|{v}", {**S, "gpu_p": v}))
            for v in (0.15, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0):
                out.append((f"{sc}|gap|{v}", {**S, "gap": v}))
            for v in (3, 6, 12, 25, 50, 86):
                out.append((f"{sc}|tim1_k|{v}", {**S, "tim1_k": v}))
            for v in (3000, 8000, 20000, 40000, 80000):
                out.append((f"{sc}|h_top|{v}", {**S, "h_top": v}))
            for v in ("si", "glass", "organic"):
                out.append((f"{sc}|interposer|{v}", {**S, "interposer": v}))
            for v in (0.3, 0.6, 1.0, 1.5, 3.0, 6.0, 15.0, 60.0):
                out.append((f"{sc}|bond_kz|{v}", {**S, "bond_kz": v}))
            for v in (0, 10, 25, 50, 100):
                out.append((f"{sc}|hbm_drop|{v}", {**S, "hbm_drop": v}))
            for v in (0.3, 0.8, 2.0, 5.0, 15.0):
                out.append((f"{sc}|mold_k|{v}", {**S, "mold_k": v}))
            out.append((f"{sc}|tim1_over|dies", {**S, "tim1_over": "dies"}))
            for v in (1.0, 3.0, 8.0, 15.0):
                out.append((f"{sc}|ub_kz|{v}", {**S, "ub_kz": v}))
    elif exp == "scen":
        for sc, S in SCEN.items():
            out.append((f"{sc}|base", S))
    elif exp == "powermap":
        for sc in ("h100", "hbm4"):
            for gp in (300, 500, 700, 900, 1100, 1300):
                for hp in (5, 10, 15, 20, 25, 30, 40):
                    out.append((f"{sc}|{gp}|{hp}", {**SCEN[sc], "gpu_p": gp, "hbm_p": hp}))
    elif exp == "mcm":
        out.append(("mcm|base", {}))
        for v in (15, 30, 60, 90):
            out.append((f"mcm|soc_p|{v}", {"soc_p": v}))
        for v in (0.5, 1.0, 2.0, 4.0):
            out.append((f"mcm|mem_p|{v}", {"mem_p": v, "soc_p": 60}))
        for v in (2000, 4000, 8000, 15000):
            out.append((f"mcm|h_top|{v}", {"h_top": v, "soc_p": 60}))
        for v in (0.5, 1.5, 3.0, 5.0):
            out.append((f"mcm|gap|{v}", {"gap": v, "soc_p": 60}))
        for c in ("pad", "air"):
            for v in (0.3, 1.0, 3.0, 10.0):
                out.append((f"mcm|{c}|daf_k|{v}", {"daf_k": v, "mem_contact": c, "soc_p": 60}))
        for v in (1.0, 3.0, 8.0):
            out.append((f"mcm|pad_k|{v}", {"pad_k": v, "soc_p": 60}))
        for v in (0.8, 3.0, 10.0):
            out.append((f"mcm|gapfill_k|{v}", {"gapfill_k": v, "soc_p": 60}))
        out.append(("mcm|air|60", {"mem_contact": "air", "soc_p": 60}))
    elif exp == "aln25d":
        # bond-stack options; core-die BEOL explicit (3 um, kz 1) in all of them
        B = dict(core_beol_t=3, core_beol_kz=1.0)
        OPTS = {
            "NCF":            dict(bond_t=15, bond_kz=0.8),
            "MUF":            dict(bond_t=15, bond_kz=1.5),
            "MUF+AlN filler": dict(bond_t=15, bond_kz=3.0),
            "MUF+PHY dummy bumps": dict(bond_t=15, bond_kz=1.5, bond_kz_phy=5.0),
            "MUF+AlN+PHY bumps": dict(bond_t=15, bond_kz=3.0, bond_kz_phy=6.5),
            "HB SiCN":        dict(bond_t=1.5, bond_kz=1.3),
            "HB AlN":         dict(bond_t=1.5, bond_kz=10.0),
            "HB AlN + AlN BEOL": dict(bond_t=1.5, bond_kz=10.0, core_beol_kz=5.0),
            "ideal bonds":    dict(bond_t=1.5, bond_kz=130.0, core_beol_kz=130.0),
        }
        for sc in ("h100", "b200die", "hbm4"):
            S = {**SCEN[sc], **B}
            if sc == "hbm4":
                S.pop("bond_t", None)
            for on, o in OPTS.items():
                out.append((f"{sc}|{on}", {**S, **o}))
        # HBM-internal uncertainty: PHY share of base power
        for sc in ("h100", "hbm4"):
            for bf, pf in ((0.2, 0.5), (0.4, 0.6), (0.5, 0.8)):
                for on in ("MUF", "MUF+AlN filler", "HB SiCN", "HB AlN"):
                    out.append((f"{sc}|physhare {bf}/{pf}|{on}", {**SCEN[sc], **B, **OPTS[on],
                                "base_frac": bf, "phy_frac": pf}))
    else:
        raise SystemExit(f"unknown exp {exp}")
    return out


def _one(args):
    exp, label, params = args
    try:
        r, _ = (mcm if exp == "mcm" else cowos).run(params)
    except Exception as e:  # keep the sweep going
        r = {"error": repr(e)}
    r["label"] = label
    r["params"] = params
    return exp, r


def main():
    a = sys.argv[1:]
    if not a or a[0] == "list":
        for e in ("scen", "tornado", "sweeps", "powermap", "mcm", "aln25d"):
            print(e, len(cases(e)))
        return
    exp = a[1]
    shard = (0, 1)
    workers = 8
    if "--shard" in a:
        i, n = a[a.index("--shard") + 1].split("/")
        shard = (int(i), int(n))
    if "--workers" in a:
        workers = int(a[a.index("--workers") + 1])
    os.makedirs("results", exist_ok=True)
    fn = f"results/{exp}.jsonl" if shard[1] == 1 else f"results/{exp}.{shard[0]}of{shard[1]}.jsonl"
    done = set()
    for f in os.listdir("results"):
        if f.startswith(exp + ".") and f.endswith(".jsonl"):
            for line in open(os.path.join("results", f)):
                try:
                    done.add(json.loads(line)["label"])
                except Exception:
                    pass
    todo = [(exp, l, p) for k, (l, p) in enumerate(cases(exp)) if k % shard[1] == shard[0] and l not in done]
    print(f"{exp}: {len(todo)} to run -> {fn}", flush=True)
    with Pool(workers) as pool, open(fn, "a") as fh:
        for n, (_, r) in enumerate(pool.imap_unordered(_one, todo), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            print(f"[{n}/{len(todo)}] {r['label']} gpu={r.get('T_gpu', r.get('T_soc', 0)):.1f} dram={r.get('T_dram_max', r.get('T_mem', 0)):.1f} {r.get('error','')}", flush=True)


if __name__ == "__main__":
    main()
