"""Shared paths, physical constants and plot style for the figure scripts.

The figures are built from cache/ (git-ignored): cell centres and volumes, per-run fill-time and field
snapshots (npz) and the postProcessing/ folders copied from each run. cache_case.py fills it from a
run folder.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "cache"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

# Melt (representative PP-like, see chapter 3)
RHO, CP, KAPPA = 900.0, 2100.0, 0.18
ALPHA = KAPPA / (RHO * CP)          # thermal diffusivity [m2/s]
T_MELT, T_MOULD_HOT, T_MOULD_COLD = 503.0, 503.0, 323.0
P_ATM = 1.0e5
PART_VOLUME = 5.82087e-6            # m3, from the cavity mesh
FILL_TIME = 0.5                     # s, at 100 % (runs stop at 0.45 s = 90 %)

# Plot style: thin marks, recessive grid, text in ink, fixed series colours
INK, MUTED, GRID = "#222222", "#666666", "#dddddd"
SERIES = {"S1": "#2a6fdb", "S2": "#d9622b", "S3": "#2e9e6a", "S4": "#8a5cc7", "S5": "#b5892a",
          "hand": "#222222"}


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.tick_params(labelsize=8, colors=MUTED)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#bbbbbb")


def save(fig, name):
    fig.savefig(FIG / name, bbox_inches="tight", dpi=200)
    plt.close(fig)
    print("wrote", FIG / name)
