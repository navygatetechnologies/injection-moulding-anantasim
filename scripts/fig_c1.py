"""C1 mould cooling: temperature history against the slab solutions, energy balance, and the time-to-ejection map."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from common import CACHE, INK, MUTED, SERIES, plt, save, style
from hand_cooling import (CP_W, T_EJECT, annulus_cooling, coolant, slab_centre_T)

d = np.load(CACHE / "C" / "C1.npz")
cols = str(d["cols"]).split()
H = {c: d["hist"][:, i] for i, c in enumerate(cols)}
t = H["t"]
m = np.load(CACHE / "C" / "mesh_CV.npz")
C = m["part_C"] * 1e3
x, y, z = C[:, 0], C[:, 1], C[:, 2]
r = np.hypot(x, y)


def pp_series(name, col=-1):
    """Last column of a postProcessing .dat file (merged over restarts), as (t, value)."""
    files = sorted((CACHE / "C" / "C1" / "postProcessing").glob(f"**/{name}/**/*.dat"))
    rows = []
    for f in files:
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            try:
                rows.append((float(parts[0]), float(parts[col])))
            except ValueError:
                pass
    a = np.array(sorted(set(rows)))
    return (a[:, 0], a[:, 1]) if len(a) else (np.array([]), np.array([]))


# ---------- Figure 1: part temperature history and energy balance ----------
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.5, 4.2))
ts = np.linspace(0.05, t.max(), 400)
ax.plot(t, H["Tp_max"], color=SERIES["S2"], lw=2, label="part, hottest cell (C1)")
ax.plot(t, H["Tp_avg"], color=SERIES["S1"], lw=2, label="part, volume average (C1)")
ax.plot(t, H["T_pin"], color="#7a8794", lw=1.2, ls="-.", label="steel core pin in the bore (C1)")
ax.plot(ts, slab_centre_T(ts, 1.5e-3, 323.0), color=SERIES["hand"], lw=1, ls="--",
        label="1.5 mm wall centre, walls 323 K (hand)")
th, Th, _ = annulus_cooling(t.max(), 2e-3, 6e-3, lambda s: np.interp(s, t, H["T_pin"]),
                            lambda s: np.interp(s, t, H["T_rim"]))
ax.plot(th, Th, color=SERIES["hand"], lw=1, ls=":", label="hub ring r 2-6 mm, walls at C1 steel T (1D radial)")
ax.axhline(T_EJECT, color=INK, lw=0.8)
ax.text(t.max(), T_EJECT + 3, "ejection 366 K", ha="right", va="bottom", fontsize=8, color=INK)
ax.set_xlabel("time [s]", fontsize=9, color=MUTED); ax.set_ylabel("T [K]", fontsize=9, color=MUTED)
ax.set_title("Part temperature", fontsize=10, color=INK, loc="left")
ax.legend(fontsize=7.5, frameon=False, loc="upper right"); style(ax)

# energy: heat given up by part and mould against heat carried out by the water
E0 = {k: H[k][0] for k in ("E_part", "E_mould", "E_coolant")}
released = (E0["E_part"] - H["E_part"]) + (E0["E_mould"] - H["E_mould"]) + (E0["E_coolant"] - H["E_coolant"])
mdot = coolant()["mdot"]
Qw = mdot * CP_W * (H["T_out_bulk"] - 318.0)
Ew = np.concatenate([[0.0], np.cumsum(0.5 * (Qw[1:] + Qw[:-1]) * np.diff(t))])
A_out = 2 * 0.07 * 0.07 + 4 * 0.07 * 0.04 - 8 * np.pi * 0.004 ** 2
Qo = 10.0 * A_out * (H["Tm_avg"] - 298.0)
Eo = np.concatenate([[0.0], np.cumsum(0.5 * (Qo[1:] + Qo[:-1]) * np.diff(t))])
bx.plot(t, E0["E_part"] - H["E_part"], color=SERIES["S2"], lw=1.2, ls="--", label="released by the part")
bx.plot(t, released, color=SERIES["S2"], lw=2, label="released by part + mould + water")
bx.plot(t, Ew + Eo, color=SERIES["S1"], lw=2, label="carried out by the water + lost from the mould faces")
bx.plot(t, Eo, color="#7a8794", lw=1.2, ls=":", label="lost from the mould faces (h = 10, estimate)")
tq, q = pp_series("qInterface")
if len(tq):
    Eq = np.concatenate([[0.0], np.cumsum(0.5 * (np.abs(q[1:]) + np.abs(q[:-1])) * np.diff(tq))])
    bx.plot(tq, Eq, color=SERIES["S3"], lw=1.5, ls="--", label="through the channel walls, $\\int Q\\,dt$")
bx.set_xlabel("time [s]", fontsize=9, color=MUTED); bx.set_ylabel("energy [J]", fontsize=9, color=MUTED)
bx.set_title("Energy balance", fontsize=10, color=INK, loc="left")
bx.legend(fontsize=7.5, frameon=False, loc="upper left"); style(bx)
save(fig, "cool-C1-history.png")

# ---------- Figure 2: time to reach the ejection temperature ----------
te = d["t_eject"].astype(float)
te_plot = np.where(np.isnan(te), t.max() + 1, te)
vmax = float(np.nanmax(te)) if np.any(~np.isnan(te)) else t.max()
seq = LinearSegmentedColormap.from_list("seq", ["#fde9d6", "#f6b98a", "#ec8a4c", "#d9622b", "#a8431b", "#6e2a10"])
fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.0), gridspec_kw={"width_ratios": [1, 1.15]})


def column_max(ax, sel, a, b, val, rng, h, title):
    n = (int((rng[1] - rng[0]) / h), int((rng[3] - rng[2]) / h))
    ia = np.clip(((a[sel] - rng[0]) / h).astype(int), 0, n[0] - 1)
    ib = np.clip(((b[sel] - rng[2]) / h).astype(int), 0, n[1] - 1)
    img = np.full((n[1], n[0]), -np.inf)
    np.maximum.at(img, (ib, ia), val[sel])
    img = np.ma.masked_invalid(np.where(np.isinf(img), np.nan, img))
    im = ax.imshow(img, origin="lower", extent=rng, cmap=seq, vmin=0, vmax=vmax, interpolation="nearest")
    ax.set_title(title, fontsize=10, color=INK, loc="left"); ax.set_aspect("equal")
    ax.tick_params(labelsize=7, colors=MUTED)
    for sp in ax.spines.values():
        sp.set_color("#cccccc")
    return im


im = column_max(axs[0], np.ones(len(x), bool), x, y, te_plot, (-26, 26, -26, 26), 0.35,
                "Top view: latest time through the thickness")
axs[0].set_xlabel("x [mm]", fontsize=8, color=MUTED); axs[0].set_ylabel("y [mm]", fontsize=8, color=MUTED)
sec = np.abs(y) < 0.4
column_max(axs[1], sec, x, z, te_plot, (-14, 14, -0.5, 10.5), 0.25, "Section y = 0 through the hub")
axs[1].set_xlabel("x [mm]", fontsize=8, color=MUTED); axs[1].set_ylabel("z [mm]", fontsize=8, color=MUTED)
cb = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=0.05, pad=0.12, aspect=40)
cb.set_label("time for the part to fall below 366 K [s]", fontsize=9, color=INK); cb.ax.tick_params(labelsize=8)
save(fig, "cool-C1-eject-map.png")
