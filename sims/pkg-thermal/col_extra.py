"""Thermal-TSV world: BEOL above each TSV is a dense Cu via column (col kz 200).
Liner variants incl. better AlN interfaces -> results/microB_col.jsonl (appends)."""
import json, micro
from multiprocessing import Pool
base = dict(beol_kz=3.75, col_kz=200.0, col_kxy=200.0, k_bsp=1.3, k_bond=1.3, r_col=3.0)
LIN = {"AlN_G300M": dict(k_liner=15, G_si_liner=300e6, G_liner_cu=300e6),
       "AlN_G1G": dict(k_liner=15, G_si_liner=1e9, G_liner_cu=1e9),
       "AlN60_G1G": dict(k_liner=60, G_si_liner=1e9, G_liner_cu=1e9)}
cases = [(f"col200|p{p}|si{s}|{n}", dict(base, pitch=p, si_t=s, **v))
         for p in (10, 20, 40) for s in (10, 25) for n, v in LIN.items()]
def run(c):
    r = micro.tsv_cell(c[1]); return c[0], r["R_period"], r["cu_flux_frac_si"], micro.wrap_conductance({**micro.TSV_BASE, **c[1]})
if __name__ == "__main__":
    with Pool(8) as P, open("results/microB_col.jsonl", "a") as fh:
        for l, R, cf, G in P.imap(run, cases):
            fh.write(json.dumps(dict(label=l, R_period=R, cu=cf, G_wrap=G)) + "\n")
            print(l, round(R * 1e6, 3), round(cf, 3), f"{G:.3g}", flush=True)
