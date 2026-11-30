"""The one-dimensional checks of the Lee phase-change model (cases from lee_1d_cases.py, in cache/F/lee1d/):
adiabatic freezing (C < 0) and melting (C > 0) with latent heat against the exact equilibrium, and the frozen front of
a three-phase melt column on a cold wall (no latent heat) against the erf isotherm."""
import re
from math import erf, sqrt

import numpy as np
from scipy.special import erfinv

from common import CACHE, INK, MUTED, SERIES, plt, save, style

D = CACHE / "F" / "lee1d"
CP, L, TACT = 2100.0, 1e5, 400.0


def values(path, n):
    text = path.read_text()
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", text)
    if m:
        return np.full(n, float(m.group(1)))
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(([^)]*)\)", text)
    return np.array([float(x) for x in m.group(2).split()])


def times(case):
    return sorted((p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"[\d.e-]+", p.name)), key=lambda p: float(p.name))


def adiabatic(case, field, n=4):
    rows = [(float(p.name), values(p / "T", n).mean(), values(p / field, n).mean()) for p in times(case)]
    return np.array(rows)


T1 = adiabatic(D / "T1", "alpha.solid")
T2 = adiabatic(D / "T2", "alpha.melt")
exact = CP * 10.0 / L

ny, ly = 200, 3e-3
dy = ly / ny
a = 0.18 / (750 * 2100)
k = erfinv((TACT - 323) / (503 - 323))
col = []
for p in times(D / "T3"):
    t = float(p.name)
    if t == 0:
        continue
    s = values(p / "alpha.solid", ny)
    col.append((t, s.sum() * dy * 1e6, 2 * sqrt(a * t) * k * 1e6))
col = np.array(col)

fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
ax[0].plot(T2[:, 0], T2[:, 2], color=SERIES["S1"], lw=1.8, label="melting, C > 0 (melted fraction)")
ax[0].plot(T1[:, 0], T1[:, 2], color=SERIES["S2"], lw=1.8, label="freezing, C < 0 (frozen fraction)")
ax[0].axhline(exact, color=SERIES["hand"], ls="--", lw=1.2, label=r"exact $c_p\,\Delta T/L$ = 0.21")
ax[0].set_ylabel("phase fraction changed", fontsize=9, color=MUTED)
ax[0].set_title("Adiabatic cell, L = 100 kJ/kg", fontsize=9.5, color=INK, loc="left")
ax[1].plot(T2[:, 0], T2[:, 1], color=SERIES["S1"], lw=1.8, label="melting, from 410 K")
ax[1].plot(T1[:, 0], T1[:, 1], color=SERIES["S2"], lw=1.8, label="freezing, from 390 K")
ax[1].axhline(TACT, color=SERIES["hand"], ls="--", lw=1.2, label=r"exact: $T \to T_a$ = 400 K")
ax[1].set_ylabel("T [K]", fontsize=9, color=MUTED)
ax[1].set_title("Adiabatic cell: temperature", fontsize=9.5, color=INK, loc="left")
ax[2].plot(col[:, 0], col[:, 2], color=SERIES["hand"], ls="--", lw=1.2, label=r"erf isotherm $T_a$ (no latent heat)")
ax[2].plot(col[:, 0], col[:, 1], "o-", color=SERIES["S4"], ms=4, lw=1.4, label="frozen layer (Lee, C = -2000 1/s)")
ax[2].set_ylabel(r"frozen thickness [$\mu$m]", fontsize=9, color=MUTED)
ax[2].set_title("Melt column on a 323 K wall, 15 µm cells", fontsize=9.5, color=INK, loc="left")
for x in ax:
    x.set_xlabel("time [s]", fontsize=9, color=MUTED)
    style(x)
    x.legend(frameon=False, fontsize=7.5)
fig.subplots_adjust(wspace=0.32)
save(fig, "freeze-lee-1d.png")
print(f"T1 frozen {T1[-1, 2]:.5f}, T {T1[-1, 1]:.2f} K | T2 melted {T2[-1, 2]:.4f}, T {T2[-1, 1]:.3f} K | "
      f"T3 at {col[-1, 0]:.2f} s: frozen {col[-1, 1]:.1f} um vs erf {col[-1, 2]:.1f} um")
