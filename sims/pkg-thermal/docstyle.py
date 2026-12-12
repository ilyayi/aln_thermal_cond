"""Shared look for the proposal figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = dict(
    si="#cfd6df", si_edge="#9aa6b2", cu="#c97a3d", cu_dark="#8f4f1f",
    sio2="#f4a53a", aln="#1f9e89", film_bad="#e9572f",
    bond="#f6c27a", mold="#4b4f63", interposer="#a7b4c2", substrate="#3f7a5a",
    gpu="#5865c9", hbm="#9db4cf", base="#7f97b5", tim="#efdca5", lid="#b9c0c8",
    plate="#5b9bd5", water="#bfe0f7", heat="#d62828", ink="#1f2430", quiet="#6b7280",
    grid="#e5e7eb", hot="#ff7b00",
)
plt.rcParams.update({
    "font.family": "Noto Sans", "font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
    "axes.edgecolor": "#9ca3af", "axes.labelcolor": C["ink"], "xtick.color": C["quiet"], "ytick.color": C["quiet"],
    "text.color": C["ink"], "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200,
    "savefig.bbox": "tight", "savefig.facecolor": "white", "figure.facecolor": "white",
})
