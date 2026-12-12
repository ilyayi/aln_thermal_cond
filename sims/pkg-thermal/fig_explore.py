"""P5: AlN gain by stage across the three architectures (numbers from stack16/pkg3d/logic3d runs)."""
import numpy as np
from docstyle import C, plt

arch = ["2.5D HBM4\n16-high", "2.5D HBM\n20-high", "3D memory-on-logic\n12-high (logic die)"]
stages = ["Stage 1: backside + bond films", "Stage 2: + caps + upper wiring", "All AlN (upper bound)"]
gain = np.array([[2.7, 3.8, 5.4], [4.0, 5.7, 8.1], [9.5, 12.5, 16.2]])
cols = ["#8fd3c4", "#3fb39d", C["aln"]]

fig, ax = plt.subplots(figsize=(10, 4.8))
x = np.arange(3); w = 0.26
for j in range(3):
    b = ax.bar(x + (j - 1) * w, gain[:, j], w, color=cols[j], label=stages[j], edgecolor="white")
    for xi, v in zip(x + (j - 1) * w, gain[:, j]):
        ax.text(xi, v + 0.3, f"{v:.1f}", ha="center", va="bottom", fontsize=10)
ax.set_xticks(x, arch)
ax.set_ylabel("Cooler hottest die vs SiO$_2$ films, K")
ax.set_title("The same AlN films are worth ~3x more once memory sits on the logic die", loc="left")
ax.legend(frameon=False, loc="upper left")
ax.set_ylim(0, 20.5)
ax.grid(axis="y", color=C["grid"]); ax.set_axisbelow(True)
ax.text(1.45, 18.3, "heat of the logic die must cross\nevery DRAM film to reach the lid", ha="center", fontsize=9.5, color=C["quiet"])
fig.savefig("figs/v3/pkg_explore.png", dpi=150)
