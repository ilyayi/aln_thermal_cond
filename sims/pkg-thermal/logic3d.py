"""3D memory-on-logic projection: the stack16 slab with the base die replaced by a logic die that
dissipates a uniform flux under the whole memory stack (imec-style HBM-on-GPU, 12-high).
    python logic3d.py CASE [Q_wmm2] -> results/logic3d/CASE_q{Q}.npz
Same films/cases as stack16; only the power map and the die count change."""
import json, os, sys, time
import numpy as np
import micro, stack16

N_DIE = 12


def run(key, q=1.0):
    t0 = time.time()
    m, lay, p = micro.stack_slab({**stack16.GEOM, **stack16.CASES[key][1], "n_die": N_DIE,
                                   "hs": (0.0, stack16.GEOM["W"], q), "bg_wmm2": q})
    T = m.solve(p["h_top"], 0.0, p["h_bot"], 0.0)
    u = 1e-6
    zc = m.zc / u
    bs = [l for l in lay if l[0] == "bsi"][0]
    kb = (zc >= bs[1]) & (zc <= bs[1] + 2.0)
    kd = np.zeros_like(zc, bool)
    for nm, a, b in lay:
        if nm.startswith("si") and nm[2:].isdigit():
            kd |= (zc >= a) & (zc <= b)
    ih = int(np.argmax(T[:, -1, kb].max(axis=1)))
    os.makedirs("results/logic3d", exist_ok=True)
    out = dict(case=key, q=q, n_die=N_DIE, logic_max=float(T[:, :, kb].max()), dram_max=float(T[:, :, kd].max()),
               top=float(T[:, :, -1].mean()), cells=int(np.prod(m.shape)), secs=round(time.time() - t0))
    np.savez_compressed(f"results/logic3d/{key}_q{q:g}.npz", prof=T[ih, -1, :], zc=zc, lay=json.dumps(lay), **{k: v for k, v in out.items() if k != "case"})
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
