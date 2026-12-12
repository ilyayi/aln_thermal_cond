"""Figures for the proposal doc (rev 10): per-period R'' breakdown and package DRAM max by world."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

B = {json.loads(l)["label"]: json.loads(l) for l in open("results/microB.jsonl")}
P = {json.loads(l)["label"]: json.loads(l) for l in open("results/pkgmicro.jsonl")}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
C = {"beol": "#4C72B0", "si": "#BBBBBB", "bsp": "#DD8452", "bond": "#C44E52", "ifc": "#8172B3"}
NM = {"beol": "BEOL wiring dielectrics", "si": "Si + TSVs (incl. liner)", "bsp": "backside passivation",
      "bond": "bond dielectric", "ifc": "interfaces between layers"}

# 1: die-period R'' stack
rows = [("SiO₂ everywhere\n(today's HB stack)", "lbbb"), ("AlN TSV liner only", "Lbbb"),
        ("AlN in BEOL only", "lBbb"), ("AlN in backside +\nbond layer only", "lbBB"), ("AlN in all\nfour dielectrics", "LBBB")]
fig, ax = plt.subplots(figsize=(7.5, 3.9))
for i, (name, tag) in enumerate(rows[::-1]):
    r = B[f"p40|si25|{tag}"]
    x = 0
    seg = dict(r["R_layers"], ifc=r["R_period"] - sum(r["R_layers"].values()))
    for k in ("beol", "si", "bsp", "bond", "ifc"):
        v = seg[k] * 1e6
        ax.barh(i, v, left=x, color=C[k], label=NM[k] if i == 0 else None, edgecolor="white", height=0.62)
        x += v
    ax.text(x + 0.03, i, f"{x:.2f}", va="center", fontsize=10, fontweight="bold")
ax.set_yticks(range(len(rows)), [n for n, _ in rows[::-1]])
ax.set_xlabel("Thermal resistance of one die period, K·mm²/W  (lower is better)")
ax.set_xlim(0, 2.05)
ax.legend(loc="upper center", bbox_to_anchor=(0.42, 1.28), ncol=3, frameon=False, fontsize=8.5, handlelength=1)
fig.tight_layout(); fig.savefig("figs/doc/period_R.png", dpi=180); plt.close(fig)

# 2: package DRAM max
W = [("Today: µbump + MUF", "ubump MUF, no dummy bumps", True),
     ("µbump + MUF + dense dummy bumps", "ubump MUF", True),
     ("  … + AlN TSV liner", "ubump MUF, AlN liner", True),
     ("  … + AlN-filled MUF", "ubump MUF+AlN filler", True),
     ("Hybrid bond, SiO₂ dielectrics", "HB SiO2 world", False),
     ("HB + AlN TSV liner only", "HB AlN liner only", False),
     ("HB + AlN BEOL only", "HB AlN BEOL only", False),
     ("HB + AlN backside + bond only", "HB AlN bsp+bond only", False),
     ("HB + AlN in all dielectrics", "HB all AlN", False)]
fig, axs = plt.subplots(1, 2, figsize=(8.8, 4.3), sharey=True, gridspec_kw=dict(width_ratios=[1, 1]))
for ax, sc, title in ((axs[0], "hbm4", "16-high HBM4, 1000 W GPU"), (axs[1], "hbm4e20", "20-high stack, 1200 W GPU")):
    for i, (name, lab, ub) in enumerate(W[::-1]):
        r = P.get(f"{sc}|{lab}")
        if r is None:
            continue
        aln = "AlN" in name and "liner" not in name
        col = "#2a9d8f" if aln else ("#9aa5b1" if ("liner" in name or "dummy" in name) else "#555")
        ax.barh(i, r["T_dram_max"] - 60, left=60, color=col, height=0.62, zorder=2)
        ax.text(r["T_dram_max"] - 0.5, i, f"{r['T_dram_max']:.1f}", va="center", ha="right", fontsize=9, color="white", fontweight="bold", zorder=3)
        if "all" in name:
            lo, hi = P[f"{sc}|{lab} (k60 films)"]["T_dram_max"], P[f"{sc}|{lab} (k5 films)"]["T_dram_max"]
            ax.plot([lo, hi], [i - 0.38] * 2, color="k", lw=1); ax.plot([lo, lo], [i - .46, i - .3], "k", lw=1); ax.plot([hi, hi], [i - .46, i - .3], "k", lw=1)
    ax.axvline(85, color="#c1121f", ls="--", lw=1.2, zorder=0)
    ax.text(85.4, -0.75, "85 °C refresh limit", color="#c1121f", fontsize=8, va="center")
    ax.set_title(title, fontsize=10)
    ax.set_xlim(60, 97); ax.set_ylim(-1.1, len(W) - 0.5)
    ax.set_xlabel("Hottest DRAM die, °C")
axs[1].text(61.5, 5.5, "µbump cases not run\nat 20-high", fontsize=8, color="#777", va="center")
axs[0].set_yticks(range(len(W)), [w[0] for w in W[::-1]])
fig.text(0.99, 0.01, "Whisker: AlN film k 5–60 W/m·K. GPU junction 107 °C (left), 122 °C (right) in every case.",
         ha="right", fontsize=7.5, color="#555")
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig("figs/doc/pkg_dram.png", dpi=180); plt.close(fig)
