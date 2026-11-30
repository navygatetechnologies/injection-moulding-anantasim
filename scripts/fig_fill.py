"""Fill-time maps (time at which the melt fraction first passed 0.5) on plate and blade sections, S1 vs S2."""
import numpy as np
from common import CACHE, save, plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch
m = np.load(CACHE / "mesh_C_V.npz"); C, V = m["C"], m["V"]
x, y, z = C[:, 0], C[:, 1], C[:, 2]; r = np.hypot(x, y); th = np.arctan2(y, x)
blue = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
cmap = LinearSegmentedColormap.from_list("seqblue", blue)
UNF = "#e8772e"; INK = "#222222"; MUTED = "#666666"
S = {k: np.load(CACHE / f"fill_{k}.npz") for k in ("S1", "S2")}
def grid_map(ax, sel, val, unf, title, h=0.3):
    n = int(52 / h); bins = np.linspace(-26, 26, n + 1)
    xs, ys = x[sel], y[sel]
    ix = np.clip(np.digitize(xs, bins) - 1, 0, n - 1); iy = np.clip(np.digitize(ys, bins) - 1, 0, n - 1)
    s = np.zeros((n, n)); c = np.zeros((n, n)); u = np.zeros((n, n)); tot = np.zeros((n, n))
    v = val[sel]; uu = unf[sel]
    np.add.at(tot, (iy, ix), 1); np.add.at(u, (iy, ix), uu)
    ok = ~uu; np.add.at(s, (iy[ok], ix[ok]), v[ok]); np.add.at(c, (iy[ok], ix[ok]), 1)
    img = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    img = np.ma.masked_where((tot == 0) | (u / np.maximum(tot, 1) > 0.5), img)
    ext = [-26, 26, -26, 26]
    im = ax.imshow(img, origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=0.45, interpolation="nearest")
    um = np.ma.masked_where(~((tot > 0) & (u / np.maximum(tot, 1) > 0.5)), np.ones((n, n)))
    ax.imshow(um, origin="lower", extent=ext, cmap=ListedColormap([UNF]), vmin=0, vmax=1, interpolation="nearest")
    ax.set_title(title, fontsize=10, color=INK, loc="left"); ax.set_aspect("equal")
    ax.set_xlim(-26, 26); ax.set_ylim(-26, 26); ax.tick_params(labelsize=7, colors=MUTED)
    for sp in ax.spines.values(): sp.set_color("#cccccc")
    return im
# Figure 1: plate mid-plane and blade mid-height sections, S1 vs S2
fig, axs = plt.subplots(2, 2, figsize=(10, 10.6))
for i, k in enumerate(("S1", "S2")):
    ft = S[k]["ft"]; unf = np.isnan(ft)
    lab = "S1 mould 503 K" if k == "S1" else "S2 mould 323 K"
    im = grid_map(axs[0, i], (z > 0.3) & (z < 1.2), ft, unf, f"{lab}: back plate, middle three cell layers")
    grid_map(axs[1, i], (z > 5.0) & (z < 6.0), ft, unf, f"{lab}: blades and hub at mid-height (z = 5.5 mm)")
for a in axs[:, 0]: a.set_ylabel("y [mm]", fontsize=8, color=MUTED)
for a in axs[1, :]: a.set_xlabel("x [mm]", fontsize=8, color=MUTED)
cb = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=0.035, pad=0.06, aspect=40)
cb.set_label("Fill time: when the melt fraction first passed 0.5 [s]  (written every 0.025 s)", fontsize=9, color=INK); cb.ax.tick_params(labelsize=8)
fig.legend(handles=[Patch(color=UNF, label="Still air at 0.45 s (end of run, 90 % fill)")], loc="lower center", bbox_to_anchor=(0.5, 0.005), frameon=False, fontsize=9)
save(fig, "fill-sections-S1S2.png")
# Figure 2: blades unrolled, radius vs height, mean over the 8 blades
fig, axs = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
blade = (z > 1.6) & (r > 6.3)
rb = np.linspace(6.3, 24.2, 61); zb = np.linspace(1.5, 9.5, 28)
for i, k in enumerate(("S1", "S2")):
    ft = S[k]["ft"]; unf = np.isnan(ft)
    ir = np.clip(np.digitize(r[blade], rb) - 1, 0, len(rb) - 2); iz = np.clip(np.digitize(z[blade], zb) - 1, 0, len(zb) - 2)
    s = np.zeros((len(zb) - 1, len(rb) - 1)); c = np.zeros_like(s); u = np.zeros_like(s); t = np.zeros_like(s)
    np.add.at(t, (iz, ir), 1); np.add.at(u, (iz, ir), unf[blade])
    ok = ~unf[blade]; np.add.at(s, (iz[ok], ir[ok]), ft[blade][ok]); np.add.at(c, (iz[ok], ir[ok]), 1)
    frac = u / np.maximum(t, 1)
    img = np.ma.masked_where((t == 0) | (frac > 0.5), s / np.maximum(c, 1))
    ext = [rb[0], rb[-1], zb[0], zb[-1]]
    im = axs[i].imshow(img, origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=0.45, aspect="auto", interpolation="nearest")
    axs[i].imshow(np.ma.masked_where(~((t > 0) & (frac > 0.5)), np.ones_like(s)), origin="lower", extent=ext, cmap=ListedColormap([UNF]), aspect="auto", interpolation="nearest")
    lab = "S1 mould 503 K" if k == "S1" else "S2 mould 323 K"
    axs[i].set_title(f"{lab}: blade face, all 8 blades averaged", fontsize=10, color=INK, loc="left")
    axs[i].set_xlabel("radius [mm]  (hub at 6, blade tip vent at 24)", fontsize=8, color=MUTED); axs[i].tick_params(labelsize=7, colors=MUTED)
axs[0].set_ylabel("height z [mm]  (plate top 1.5, blade top 9.5)", fontsize=8, color=MUTED)
cb = fig.colorbar(im, ax=axs, fraction=0.03, pad=0.02); cb.set_label("Fill time [s]", fontsize=9); cb.ax.tick_params(labelsize=8)
fig.legend(handles=[Patch(color=UNF, label="Still air at 0.45 s in most blades")], loc="lower center", bbox_to_anchor=(0.45, -0.07), frameon=False, fontsize=9)
save(fig, "fill-blades-S1S2.png")
# numbers
for k in ("S1", "S2"):
    ft = S[k]["ft"]; unf = np.isnan(ft)
    plate = z < 1.5; bl = blade
    print(k, "plate first filled", np.nanmin(ft[plate]), "blade first filled", np.nanmin(ft[bl]),
          "| unfilled vol: plate", round(V[unf & plate].sum()*1e9), "blades", round(V[unf & bl].sum()*1e9), "hub", round(V[unf & ~plate & ~bl].sum()*1e9), "mm3")
    u = unf & bl; print("   unfilled blade cells: r median", np.median(r[u]).round(1), " z median", np.median(z[u]).round(1), " share with z>7:", (z[u] > 7).mean().round(2), " r>20:", (r[u] > 20).mean().round(2))
    u = unf & plate; print("   unfilled plate cells: r median", np.median(r[u]).round(1) if u.any() else None)
