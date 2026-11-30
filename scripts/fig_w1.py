"""W1 warpage: radial shrinkage (top view), the dishing profile of the plate underside, and von Mises stress on a
section through a blade root."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

from common import CACHE, INK, MUTED, SERIES, plt, save, style

d = np.load(CACHE / "W" / "W1.npz")
P, U, vm, T = (d[k].astype(float) for k in ("P", "U", "vm", "T"))
x, y, z = P[:, 0] * 1e3, P[:, 1] * 1e3, P[:, 2] * 1e3
r = np.hypot(x, y)
ur = (U[:, 0] * x + U[:, 1] * y) / np.maximum(r, 1e-9) * 1e3 * 1e3      # um
uz = U[:, 2] * 1e6                                                          # um
seq = LinearSegmentedColormap.from_list("seq", ["#e8f0fb", "#a9c6ef", "#5f97e0", "#2a6fdb", "#1a4c9e", "#0e2d5e"])
heat = LinearSegmentedColormap.from_list("heat", ["#fde9d6", "#f6b98a", "#ec8a4c", "#d9622b", "#a8431b", "#6e2a10"])


def binned(ax, sel, a, b, val, rng, h, cmap, vmin, vmax, how="mean", norm=None):
    n = (int((rng[1] - rng[0]) / h), int((rng[3] - rng[2]) / h))
    ia = np.clip(((a[sel] - rng[0]) / h).astype(int), 0, n[0] - 1)
    ib = np.clip(((b[sel] - rng[2]) / h).astype(int), 0, n[1] - 1)
    if how == "max":
        img = np.full((n[1], n[0]), -np.inf)
        np.maximum.at(img, (ib, ia), val[sel])
        img = np.ma.masked_invalid(np.where(np.isinf(img), np.nan, img))
    else:
        s = np.zeros((n[1], n[0])); c = np.zeros_like(s)
        np.add.at(s, (ib, ia), val[sel]); np.add.at(c, (ib, ia), 1)
        img = np.ma.masked_where(c == 0, s / np.maximum(c, 1))
    kw = dict(norm=norm) if norm is not None else dict(vmin=vmin, vmax=vmax)
    im = ax.imshow(img, origin="lower", extent=rng, cmap=cmap, interpolation="nearest", **kw)
    ax.set_aspect("equal"); ax.tick_params(labelsize=7, colors=MUTED)
    for sp in ax.spines.values():
        sp.set_color("#cccccc")
    return im


# ---------- Figure 1: radial shrinkage and dishing ----------
fig = plt.figure(figsize=(11.5, 4.6))
ax = fig.add_subplot(1, 2, 1)
im = binned(ax, np.ones(len(x), bool), x, y, -ur, (-26, 26, -26, 26), 0.4, seq, 0, float(np.percentile(-ur, 99.5)))
ax.set_title("Inward radial displacement, top view (mean through the height)", fontsize=9.5, color=INK, loc="left")
ax.set_xlabel("x [mm]", fontsize=8, color=MUTED); ax.set_ylabel("y [mm]", fontsize=8, color=MUTED)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label("$-u_r$ [µm]", fontsize=8); cb.ax.tick_params(labelsize=7)

bx = fig.add_subplot(1, 2, 2)
base = z < 1e-3 * 1e3 * 1e-3 + 1e-6
ref = uz[base & (r < 4)].mean()
sel = base & (r >= 2.0)
bx.scatter(r[sel], uz[sel] - ref, s=1.0, color=SERIES["S1"], alpha=0.25, linewidths=0, label="plate underside nodes (W1)")
edges = np.linspace(2, 25, 24)
mid = 0.5 * (edges[1:] + edges[:-1])
mean = [np.mean(uz[sel & (r >= a) & (r < b)] - ref) for a, b in zip(edges[:-1], edges[1:])]
bx.plot(mid, mean, color=SERIES["S1"], lw=2, label="mean at each radius")
bx.axhline(0, color="#999999", lw=0.8)
bx.set_xlabel("radius [mm]", fontsize=9, color=MUTED); bx.set_ylabel("$u_z$ relative to the hub base [µm]", fontsize=9, color=MUTED)
bx.set_title("Dishing: the plate rim lifts towards the blade side", fontsize=9.5, color=INK, loc="left")
bx.legend(fontsize=7.5, frameon=False, loc="upper left"); style(bx)
fig.subplots_adjust(wspace=0.42)
save(fig, "warp-W1-displacement.png")

# ---------- Figure 2: von Mises stress through a blade root ----------
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.5, 4.0), gridspec_kw={"width_ratios": [1.6, 1]})
i = int(np.argmax(vm))
sec = np.abs(x - x[i]) < 0.6
im = binned(ax, sec, y, z, vm / 1e6, (-14, 14, -0.5, 10.5), 0.45, heat, 0, float(vm.max() / 1e6), how="max")
ax.plot(y[i], z[i], marker="o", ms=7, mfc="none", mec=INK, mew=1.2)
ax.annotate("max %.0f MPa" % (vm[i] / 1e6), xy=(y[i], z[i]), xytext=(y[i] + 3, z[i] - 3.5), fontsize=8, color=INK,
            arrowprops=dict(arrowstyle="->", lw=0.7, color=INK))
ax.set_title("von Mises stress, section x = %.1f mm (hub, bore and blade roots)" % x[i], fontsize=9.5, color=INK, loc="left")
ax.set_xlabel("y [mm]", fontsize=8, color=MUTED); ax.set_ylabel("z [mm]", fontsize=8, color=MUTED)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label("[MPa]", fontsize=8); cb.ax.tick_params(labelsize=7)

q = np.linspace(0, 100, 401)
bx.plot(np.percentile(vm / 1e6, q), q, color=SERIES["S2"], lw=2)
for p, ty in ((50, 35), (99, 62), (99.9, 50)):
    v = np.percentile(vm / 1e6, p)
    bx.plot([v], [p], "o", color=SERIES["S2"], ms=4)
    bx.annotate(f"{p:g} %: {v:.1f} MPa", xy=(v, p), xytext=(v + 3.0, ty), fontsize=7.5, color=INK,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTED))
bx.set_xlabel("von Mises [MPa]", fontsize=9, color=MUTED); bx.set_ylabel("share of nodes below [%]", fontsize=9, color=MUTED)
bx.set_title("Distribution over all nodes", fontsize=9.5, color=INK, loc="left"); style(bx)
fig.subplots_adjust(wspace=0.3)
save(fig, "warp-W1-stress.png")
