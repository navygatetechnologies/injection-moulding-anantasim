"""S4 packing: gate inflow against the conduction-shrinkage law, melt mass against the integrated inflow, the trapped
air against the ideal-gas law, and where the air ends up."""
import numpy as np

from common import CACHE, ALPHA, SERIES, INK, MUTED, plt, save, style
from cache_s4 import rho_melt, R_AIR
from matplotlib.colors import ListedColormap

V = np.load(CACHE / "mesh_C_V.npz")["V"]; C = np.load(CACHE / "mesh_C_V.npz")["C"]
s = np.load(CACHE / "fill_S4.npz"); h = s["hist"]
f = np.loadtxt(CACHE / "S4/postProcessing/inletFlux/0/surfaceFieldValue.dat", comments="#")
t, q = f[:, 0], -f[:, 1]
rin = rho_melt(3.1e6, 503.0)
A_WALL = 7.385e-3          # cavity wall + sealed vent area [m2]
OFFSET = 0.212             # volume-mean melt contact time at the end of filling [s]
drdT = (rho_melt(3e6, 451.0) - rho_melt(3e6, 449.0)) / 2

fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
ax[0].loglog(t[t > 1e-3], q[t > 1e-3], color=SERIES["S4"], lw=1.5, label="S4 gate inflow")
tt = np.logspace(-1.3, 0, 50)
ax[0].loglog(tt, A_WALL * (-drdT) * 180 * np.sqrt(ALPHA / (np.pi * (tt + OFFSET))) / rin, color=SERIES["hand"], ls="--",
             lw=1.2, label=r"shrinkage estimate $A\,|\partial\rho/\partial T|\,\Delta T\sqrt{a/\pi t_c}/\rho$")
ax[0].set_xlabel("time since the hold started [s]", fontsize=9, color=MUTED); ax[0].set_ylabel(r"inflow [m$^3$/s]", fontsize=9, color=MUTED)

Vin = np.concatenate([[0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(t))])
ax[1].plot(h[:, 0], (h[:, 3] - h[0, 3]) * 1e3, "o", ms=4, color=SERIES["S4"], label=r"melt mass gained $\int\alpha\rho\,dV$")
ax[1].plot(t, Vin * rin * 1e3, color=SERIES["hand"], lw=1.2, ls="--", label="integrated gate inflow")
ax[1].set_xlabel("time since the hold started [s]", fontsize=9, color=MUTED); ax[1].set_ylabel("mass [g]", fontsize=9, color=MUTED)

ax2 = ax[2]; ax3 = ax2.twinx()
ax2.semilogy(h[:, 0], h[:, 2] * 1e9, "o-", ms=3.5, color=SERIES["S4"], lw=1.2, label="trapped air volume")
ideal = h[:, 4] * R_AIR * h[:, 6] / h[:, 5]
ax2.semilogy(h[1:, 0], ideal[1:] * 1e9, color=SERIES["hand"], ls="--", lw=1.2, label=r"$mRT/p$ (ideal gas)")
ax3.plot(h[:, 0], h[:, 6], color=SERIES["S2"], lw=1.0, label="mean air temperature")
ax2.set_xlabel("time since the hold started [s]", fontsize=9, color=MUTED); ax2.set_ylabel(r"air volume [mm$^3$]", fontsize=9, color=MUTED)
ax3.set_ylabel("air temperature [K]", fontsize=9, color=SERIES["S2"]); ax3.tick_params(labelsize=8, colors=SERIES["S2"])
for sp in ("top",): ax3.spines[sp].set_visible(False)
for a in ax:
    style(a)
ax[0].legend(frameon=False, fontsize=7.5); ax[1].legend(frameon=False, fontsize=8)
h1, l1 = ax2.get_legend_handles_labels(); h2, l2 = ax3.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, frameon=False, fontsize=8, loc="upper right")
save(fig, "pack-S4.png")

# where the air is: at the start (S2 end state) and after 1 s of holding
fig, ax = plt.subplots(1, 2, figsize=(10, 4.6))
x, y, z = C[:, 0] * 1, C[:, 1], C[:, 2]
for a, key, title in ((ax[0], "a0", "start of hold (end of S2 fill)"), (ax[1], "a_end", "after 1 s at 31 bar")):
    air = s[key] < 0.5
    a.scatter(x[~air][::7], y[~air][::7], s=0.3, color="#d9dde3", rasterized=True)
    sc = a.scatter(x[air], y[air], s=2.0, c=z[air], cmap="viridis", vmin=0, vmax=10, rasterized=True)
    a.set_title(f"air cells, {title}: {((1 - s[key]) * V).sum() * 1e9:.0f} mm$^3$", fontsize=9, color=INK, loc="left")
    a.set_aspect("equal"); a.set_xlabel("x [mm]", fontsize=8, color=MUTED); a.tick_params(labelsize=7, colors=MUTED)
cb = fig.colorbar(sc, ax=ax, fraction=0.03); cb.set_label("height z [mm]", fontsize=8)
save(fig, "pack-S4-air.png")
