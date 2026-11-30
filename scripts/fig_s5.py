"""S5 (Maxwell / Oldroyd-B melt): gate pressure against S1 and the Newtonian Hele-Shaw estimate, and the wall shear
stress and first normal-stress difference against the fully developed Oldroyd-B slit values."""
import numpy as np

from common import CACHE, P_ATM, SERIES, INK, MUTED, plt, save, style
import hand_impeller

ETA_P, LAM, H, Q, RHO = 900.0, 0.002, 1.5e-3, 1.164e-5, 900.0

fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
for run in ("S1", "S5"):
    d = np.loadtxt(CACHE / run / "postProcessing/inletPressure/0/surfaceFieldValue.dat", comments="#")
    ax[0].plot(d[:, 0], (d[:, 1] - P_ATM) / 1e5, color=SERIES[run], lw=1.5,
               label="S1 Cross (shear-thinning)" if run == "S1" else "S5 Maxwell, $\\lambda$ = 2 ms")
hn, _, _ = hand_impeller.history(newtonian_eta=1000.0)
hc, _, _ = hand_impeller.history()
ax[0].plot(hn[:, 0], hn[:, 1] / 1e5, color=SERIES["hand"], ls="--", lw=1.2, label="Hele-Shaw, Newtonian 1000 Pa s")
ax[0].plot(hc[:, 0], hc[:, 1] / 1e5, color=SERIES["hand"], ls=":", lw=1.2, label="Hele-Shaw, Cross")
ax[0].set_xlabel("time [s]", fontsize=9, color=MUTED); ax[0].set_ylabel("gate over-pressure [bar]", fontsize=9, color=MUTED)

m = np.load(CACHE / "mesh_C_V.npz"); C = m["C"]; d = np.load(CACHE / "fill_S5.npz")
x, y, z = C.T; r = np.hypot(x, y); a = d["a45"]
tau = -d["sig45"] * RHO                      # OpenFOAM's Maxwell sigma = -tau_p / rho
xx, xy, xz, yy, yz, zz = tau.T
trr = (x * x * xx + 2 * x * y * xy + y * y * yy) / np.maximum(r * r, 1e-12)
trz = (x * xz + y * yz) / np.maximum(r, 1e-9)
radii = np.arange(8, 23, 1.0)
N1s, Ts = [], []
for r0 in radii:
    sel = (np.abs(r - r0) < 0.5) & (z < 0.3) & (a > 0.99)
    N1s.append(np.median(trr[sel] - zz[sel])); Ts.append(np.median(trz[sel]))
rr = np.linspace(8, 22, 100)
gd = 6 * (Q / (2 * np.pi * rr * 1e-3 + 64e-3)) / H ** 2 * (1 - 2 * 0.15e-3 / H)   # at the first cell centre
ax[1].plot(radii, np.array(Ts) / 1e5, "o", ms=4, color=SERIES["S5"], label=r"S5 $\tau_{rz}$ (first cell)")
ax[1].plot(rr, ETA_P * gd / 1e5, color=SERIES["S5"], ls="--", lw=1.1, label=r"$\eta_p\dot\gamma$")
ax[1].plot(radii, np.array(N1s) / 1e5, "s", ms=4, color=SERIES["S2"], label=r"S5 $N_1=\tau_{rr}-\tau_{zz}$ (first cell)")
ax[1].plot(rr, 2 * ETA_P * LAM * gd ** 2 / 1e5, color=SERIES["S2"], ls="--", lw=1.1, label=r"$2\eta_p\lambda\dot\gamma^2$")
ax[1].set_xlabel("radius on the back plate [mm]", fontsize=9, color=MUTED); ax[1].set_ylabel("polymer stress [bar]", fontsize=9, color=MUTED)
for a_ in ax:
    style(a_); a_.legend(frameon=False, fontsize=8)
save(fig, "elastic-S5.png")
