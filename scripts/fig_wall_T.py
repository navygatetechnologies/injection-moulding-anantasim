"""S2 (cold mould): temperature across the back plate at r = 12 and 16 mm, against the two-sided erf conduction
solution with the local contact time (0.45 s minus the cell's fill time)."""
import numpy as np
from scipy.special import erf

from common import CACHE, ALPHA, T_MELT, T_MOULD_COLD, SERIES, INK, MUTED, plt, save, style

m = np.load(CACHE / "mesh_C_V.npz"); C = m["C"]
S2 = np.load(CACHE / "fill_S2.npz")
x, y, z = C[:, 0], C[:, 1], C[:, 2]
r = np.hypot(x, y)
H = 1.5                                                    # plate thickness [mm]
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
for ax, r0 in zip(axs, (12.0, 16.0)):
    sel = (np.abs(r - r0) < 0.5) & (z < H) & ~np.isnan(S2["ft"])
    tc = 0.45 - S2["ft"][sel]
    zz, TT = z[sel], S2["T45"][sel]
    bins = np.linspace(0, H, 6)                            # the five 0.3 mm cell layers
    ib = np.clip(np.digitize(zz, bins) - 1, 0, len(bins) - 2)
    zm = 0.5 * (bins[1:] + bins[:-1])
    Tm = np.array([TT[ib == i].mean() if np.any(ib == i) else np.nan for i in range(len(zm))])
    Ts = np.array([TT[ib == i].std() if np.any(ib == i) else np.nan for i in range(len(zm))])
    t = np.median(tc)
    zf = np.linspace(0, H, 200)
    d = 2 * np.sqrt(ALPHA * t) * 1e3                       # mm
    # The plate's back face (z = 0) is a mould wall everywhere; its front face (z = H) is a wall between the blades.
    Te = T_MOULD_COLD + (T_MELT - T_MOULD_COLD) * erf(zf / d) * erf((H - zf) / d)
    ax.plot(Te, zf, color=SERIES["hand"], ls="--", lw=1.2, label=f"erf, contact time {t:.2f} s")
    Tcell = np.array([Te[(zf >= bins[i]) & (zf <= bins[i + 1])].mean() for i in range(len(zm))])
    ax.plot(Tcell, zm, "s", mfc="none", mec=SERIES["hand"], ms=6, label="erf averaged over each 0.3 mm cell")
    ax.errorbar(Tm, zm, xerr=Ts, fmt="o", ms=4, color=SERIES["S2"], lw=0.8, label="S2 cells (mean ± sd)")
    ax.axvline(T_MOULD_COLD, color=MUTED, lw=0.6)
    ax.set_title(f"r = {r0:.0f} mm", fontsize=9, color=INK, loc="left")
    ax.set_xlabel("T [K]", fontsize=9, color=MUTED)
    style(ax); ax.legend(frameon=False, fontsize=8)
    print(f"r {r0}: {sel.sum()} cells, median contact {t:.3f} s, wall-cell T {Tm[0]:.0f}/{Tm[-1]:.0f} K, "
          f"erf cell-average {Tcell[0]:.0f}/{Tcell[-1]:.0f} K, erf at centre {Te[np.argmin(abs(zf - zm[0]))]:.0f} K, frozen-layer depth (T<400K) erf "
          f"{zf[np.argmax(Te > 400)]:.3f} mm")
axs[0].set_ylabel("z through the back plate [mm]", fontsize=9, color=MUTED)
save(fig, "fill-wallT-S2.png")
