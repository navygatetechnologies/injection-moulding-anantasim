"""Mould-cooling layout (C0/C1): the impeller cavity inside the steel block, with the four cooling channels.
Drawn from the refined impeller surface and the planned block and channel dimensions."""
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from common import CACHE, INK, MUTED, plt, save

BLOCK = ((-35, 35), (-35, 35), (-15, 25))                 # mm
CH_R = 4.0
CHANNELS = [(15, -8), (-15, -8), (15, 17), (-15, 17)]     # (y, z) of each channel axis, along x
X_SPAN = (-35, 35)

V = np.load(CACHE / "refined.npy") * 1e3
n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None] + 1e-30
light = np.array([0.4, -0.5, 0.75]); light /= np.linalg.norm(light)
shade = 0.35 + 0.6 * np.clip(n @ light, 0, 1)


def cylinder(y0, z0, r, x0, x1, nth=28):
    th = np.linspace(0, 2 * np.pi, nth + 1)
    quads = []
    for a, b in zip(th[:-1], th[1:]):
        quads.append([(x0, y0 + r * np.cos(a), z0 + r * np.sin(a)), (x1, y0 + r * np.cos(a), z0 + r * np.sin(a)),
                      (x1, y0 + r * np.cos(b), z0 + r * np.sin(b)), (x0, y0 + r * np.cos(b), z0 + r * np.sin(b))])
    return quads


def box_edges(ax):
    (x0, x1), (y0, y1), (z0, z1) = BLOCK
    for xs, ys, zs in [((x0, x1), (y, y), (z, z)) for y in (y0, y1) for z in (z0, z1)] + \
                      [((x, x), (y0, y1), (z, z)) for x in (x0, x1) for z in (z0, z1)] + \
                      [((x, x), (y, y), (z0, z1)) for x in (x0, x1) for y in (y0, y1)]:
        ax.plot(xs, ys, zs, color="#7a8794", lw=0.8)


fig = plt.figure(figsize=(12, 5.4))
ax = fig.add_subplot(1, 2, 1, projection="3d")
ax.add_collection3d(Poly3DCollection(V, facecolors=np.c_[0.85 * shade, 0.55 * shade, 0.25 * shade], edgecolors="none"))
for (y, z) in CHANNELS:
    ax.add_collection3d(Poly3DCollection(cylinder(y, z, CH_R, *X_SPAN), facecolors=(0.2, 0.5, 0.9, 0.55),
                                         edgecolors="none"))
box_edges(ax)
ax.set_xlim(-36, 36); ax.set_ylim(-36, 36); ax.set_zlim(-16, 26); ax.set_box_aspect([72, 72, 42])
ax.view_init(22, -58); ax.set_axis_off()
ax.text2D(0.02, 0.96, "steel block 70 × 70 × 40 mm (outline), impeller cavity (orange),\n"
          "4 water channels Ø8 mm along x (blue), inlet at x = −35, outlet at x = +35",
          transform=ax.transAxes, fontsize=8.5, color=INK, va="top")

# section x = 0 (y-z plane)
ax2 = fig.add_subplot(1, 2, 2)
(y0, y1), (z0, z1) = BLOCK[1], BLOCK[2]
ax2.add_patch(plt.Rectangle((y0, z0), y1 - y0, z1 - z0, facecolor="#cfd6dd", edgecolor="#7a8794", lw=1))
# cavity section at x = 0: triangles crossing x = 0 -> sample the part as points
cen = V.mean(1)
sel = np.abs(cen[:, 0]) < 0.6
ax2.scatter(cen[sel, 1], cen[sel, 2], s=1.2, color="#d9822b")
for (y, z) in CHANNELS:
    ax2.add_patch(plt.Circle((y, z), CH_R, facecolor="#3f84e5", edgecolor="#1f4f9a"))
ax2.annotate("4 mm steel", xy=(15, -4), xytext=(22, 3), fontsize=8, color=INK, arrowprops=dict(arrowstyle="->", lw=0.6))
ax2.annotate("back plate z 0–1.5", xy=(-22, 0.75), xytext=(-33, 7), fontsize=8, color=INK, arrowprops=dict(arrowstyle="->", lw=0.6))
ax2.annotate("blade tops z 9.5", xy=(10, 9.5), xytext=(18, 23), fontsize=8, color=INK, arrowprops=dict(arrowstyle="->", lw=0.6))
ax2.set_xlim(-37, 37); ax2.set_ylim(-17, 27); ax2.set_aspect("equal")
ax2.set_xlabel("y [mm]", fontsize=9, color=MUTED); ax2.set_ylabel("z [mm]", fontsize=9, color=MUTED)
ax2.set_title("section x = 0: block (grey), part outline (orange), channels (blue)", fontsize=9, color=INK, loc="left")
ax2.tick_params(labelsize=8, colors=MUTED)
save(fig, "cooling-layout.png")
