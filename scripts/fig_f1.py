"""F1 (fill with freezing): inlet pressure against S1/S2, frozen volume history, freeze time per cell against the
conduction estimate, and where the frozen skin is (top view and a section through the hub)."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.special import erfinv

from common import ALPHA, CACHE, INK, MUTED, P_ATM, SERIES, plt, save, style

F = np.load(CACHE / "F" / "F1.npz")
m = np.load(CACHE / "mesh_C_V.npz"); C, V = m["C"], m["V"]
wd = np.load(CACHE / "F" / "wall_distance.npy")          # mm
x, y, z = C[:, 0], C[:, 1], C[:, 2]
r = np.hypot(x, y)
af, T = F["af"], F["T"]
fz = af > 0.5
K = erfinv((400 - 323) / (503 - 323))
t_cond = (wd * 1e-3 / (2 * K)) ** 2 / ALPHA


def inlet(run):
    base = CACHE / ("F" if run == "F1" else run) / "postProcessing" / "inletPressure" / "0" / "surfaceFieldValue.dat"
    d = np.loadtxt(base, comments="#")
    return d[:, 0], (d[:, 1] - P_ATM) / 1e5


# ---------- Figure 1: pressure, frozen volume, freeze timing ----------
fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.8))
for run, label in (("S2", "S2: viscosity rises as the melt cools"), ("S1", "S1: isothermal melt, no freezing"),
                   ("F1", "F1: isothermal melt + Lee freezing")):
    t, p = inlet(run)
    ax[0].plot(t, p, color=SERIES.get(run, SERIES["S4"]), lw=1.6 if run != "F1" else 2.2,
               ls="--" if run == "S1" else "-", label=label)
ax[0].set_ylabel("inlet over-pressure [bar]", fontsize=9, color=MUTED)
ax[0].set_title("Filling pressure", fontsize=9.5, color=INK, loc="left")
st = F["steps"]
ax[1].plot(st[:, 0], st[:, 2] * F["V_total"] * 1e9, color=SERIES["S4"], lw=1.8)
ax[1].set_ylabel(r"frozen volume $\int\alpha_f\,dV$ [mm$^3$]", fontsize=9, color=MUTED)
ax[1].set_title("Frozen polymer in the cavity", fontsize=9.5, color=INK, loc="left")
pred = F["fill_t"][fz] + t_cond[fz]
ax[2].scatter(pred, F["freeze_t"][fz] + np.random.default_rng(1).uniform(-0.006, 0.006, fz.sum()), s=3,
              color=SERIES["S4"], alpha=0.35, linewidths=0, label="frozen cells (jittered: fields written every 0.025 s)")
lim = (0.05, 0.47)
ax[2].plot(lim, lim, color=SERIES["hand"], ls="--", lw=1.2, label="fill time + conduction time to 400 K")
ax[2].set_xlim(lim); ax[2].set_ylim(lim)
ax[2].set_xlabel("fill time + erf time for the cell centre to reach 400 K [s]", fontsize=8.5, color=MUTED)
ax[2].set_ylabel("time the cell froze [s]", fontsize=9, color=MUTED)
ax[2].set_title("When each cell froze", fontsize=9.5, color=INK, loc="left")
for a_ in ax[:2]:
    a_.set_xlabel("time [s]", fontsize=9, color=MUTED)
for a_ in ax:
    style(a_)
ax[0].legend(frameon=False, fontsize=7.5); ax[2].legend(frameon=False, fontsize=7.2, loc="lower right")
fig.subplots_adjust(wspace=0.33)
save(fig, "freeze-F1-history.png")

# ---------- Figure 2: where the frozen skin is ----------
seq = LinearSegmentedColormap.from_list("seq", ["#efe9f7", "#c9b5e6", "#a07fd3", "#7b4fbd", "#5a2f98", "#3a1866"])
heat = LinearSegmentedColormap.from_list("heat", ["#2a4f8f", "#6c93c9", "#d8dde6", "#f0b48a", "#d9622b", "#8a2c10"])
fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1, 1.25]})
h = 0.5
rng = (-26, 26, -26, 26)
n = int((rng[1] - rng[0]) / h)
ix = np.clip(((x - rng[0]) / h).astype(int), 0, n - 1); iy = np.clip(((y - rng[2]) / h).astype(int), 0, n - 1)
fv = np.zeros((n, n)); cav = np.zeros((n, n))
np.add.at(fv, (iy, ix), af * V * 1e9)
np.add.at(cav, (iy, ix), V)
img = np.ma.masked_where(cav == 0, fv)
im = ax.imshow(img, origin="lower", extent=rng, cmap=seq, interpolation="nearest", vmin=0, vmax=float(np.percentile(fv[fv > 0], 99)))
ax.set_aspect("equal"); ax.tick_params(labelsize=7, colors=MUTED)
ax.set_title("Frozen volume per 0.5 mm column, seen from above", fontsize=9.5, color=INK, loc="left")
ax.set_xlabel("x [mm]", fontsize=8, color=MUTED); ax.set_ylabel("y [mm]", fontsize=8, color=MUTED)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label("[mm$^3$]", fontsize=8); cb.ax.tick_params(labelsize=7)
for s in ax.spines.values():
    s.set_color("#cccccc")
# the section plane through the axis at the angle with the most frozen cells (they sit between the blade roots)
TH = np.radians(142.5)
s_ = x * np.cos(TH) + y * np.sin(TH)
n_ = -x * np.sin(TH) + y * np.cos(TH)
sec = np.abs(n_) < 0.3
filled = sec & (F["am"] + af > 0.5)
sc = bx.scatter(s_[filled], z[filled], c=T[filled], s=4, cmap=heat, vmin=323, vmax=503, linewidths=0)
fs = sec & fz
bx.scatter(s_[fs], z[fs], s=10, facecolors="none", edgecolors=INK, linewidths=0.6, label="frozen cells")
bx.set_xlim(-14, 14); bx.set_ylim(-0.5, 10.5); bx.set_aspect("equal")
bx.set_title("Section through the axis at 142.5°: T at 0.45 s", fontsize=9.5, color=INK, loc="left")
bx.set_xlabel("distance along the section [mm]", fontsize=8, color=MUTED); bx.set_ylabel("z [mm]", fontsize=8, color=MUTED)
bx.tick_params(labelsize=7, colors=MUTED)
cb = fig.colorbar(sc, ax=bx, fraction=0.035, pad=0.02); cb.set_label("T [K]", fontsize=8); cb.ax.tick_params(labelsize=7)
bx.legend(frameon=False, fontsize=7.5, loc="upper right")
fig.subplots_adjust(wspace=0.42)
save(fig, "freeze-F1-map.png")
print(f"frozen cells {fz.sum()}, in the section {fs.sum()}")
