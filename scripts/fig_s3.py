"""S3 (melt density from a temperature table): pressure vs S1/S2, the melt volume and mass balance, and the
melt density across the back plate at the end of the run."""
import numpy as np

from common import CACHE, P_ATM, SERIES, INK, MUTED, plt, save, style
from cache_case import rho_tab
import pp_pvt

Q = 1.164e-5
rows = pp_pvt.rho_table_1bar()
rin = rho_tab(np.array([503.0]), rows)[0]


def series(run):
    d = np.loadtxt(CACHE / run / "postProcessing" / "inletPressure" / "0" / "surfaceFieldValue.dat", comments="#")
    return d[:, 0], (d[:, 1] - P_ATM) / 1e5


fig, ax = plt.subplots(1, 3, figsize=(13, 3.7))
for run in ("S1", "S2", "S3"):
    t, p = series(run)
    ax[0].plot(t, p, color=SERIES[run], lw=1.5, label=run)
ax[0].set_xlabel("time [s]", fontsize=9, color=MUTED); ax[0].set_ylabel("inlet over-pressure [bar]", fontsize=9, color=MUTED)

h = np.load(CACHE / "fill_S3.npz")["hist"]
t, vol, mass = h[:, 0], h[:, 1], h[:, 2]
ax[1].plot(t, 100 * (vol / (Q * t) - 1), "o-", color=SERIES["S3"], ms=3.5, lw=1.3, label=r"volume $\int\alpha\,dV$ vs $Qt$")
ax[1].plot(t, 100 * (mass / (rin * Q * t) - 1), "s-", color=INK, ms=3.5, lw=1.0, label=r"mass $\int\alpha\rho(T)\,dV$ vs $\rho_{in}Qt$")
ax[1].axhline(0, color=MUTED, lw=0.6)
ax[1].set_xlabel("time [s]", fontsize=9, color=MUTED); ax[1].set_ylabel("deviation [%]", fontsize=9, color=MUTED)

m = np.load(CACHE / "mesh_C_V.npz"); C = m["C"]
d = np.load(CACHE / "fill_S3.npz")
r = np.hypot(C[:, 0], C[:, 1]); z = C[:, 2]
for r0, mk in ((8.0, "o"), (12.0, "s"), (16.0, "^")):
    sel = (np.abs(r - r0) < 0.5) & (z < 1.5) & (d["a45"] > 0.5)
    bins = np.linspace(0, 1.5, 6); zm = 0.5 * (bins[1:] + bins[:-1])
    ib = np.clip(np.digitize(z[sel], bins) - 1, 0, 4)
    rho = rho_tab(d["T45"][sel], rows)
    ax[2].plot([rho[ib == i].mean() for i in range(5)], zm, mk + "-", ms=4, lw=1, label=f"r = {r0:.0f} mm")
ax[2].axvline(rin, color=MUTED, lw=0.6, ls="--")
ax[2].set_xlabel(r"melt density $\rho(T)$ [kg/m$^3$]", fontsize=9, color=MUTED); ax[2].set_ylabel("z through the back plate [mm]", fontsize=9, color=MUTED)
for a in ax:
    style(a); a.legend(frameon=False, fontsize=8)
save(fig, "fill-S3.png")
