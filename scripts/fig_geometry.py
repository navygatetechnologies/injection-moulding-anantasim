"""Shaded renders of the refined impeller surface with the boundary roles (gate, vents, walls)."""
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from common import CACHE, plt, save

V = np.load(CACHE / "refined.npy") * 1e3          # triangles (n, 3, 3) in mm
reg = np.load(CACHE / "refined_reg.npy")          # CAD face index per triangle
n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
n /= np.linalg.norm(n, axis=1)[:, None] + 1e-30
light = np.array([0.4, -0.5, 0.75])
light /= np.linalg.norm(light)
shade = 0.35 + 0.6 * np.clip(n @ light, 0, 1)
cen = V.mean(1)
regr = np.array([np.hypot(V[reg == i][:, :, 0], V[reg == i][:, :, 1]).min() for i in range(reg.max() + 1)])
role = np.zeros(len(V), int)
role[reg == 53] = 1                                                   # gate: ring on the hub top (CAD face 54)
tipreg = [i for i in range(reg.max() + 1) if regr[i] > 23.3 and i != 0]
role[np.isin(reg, tipreg + [0])] = 2                                  # vents: plate rim + blade-tip faces
base = np.array([[0.80, 0.80, 0.82], [0.85, 0.33, 0.17], [0.16, 0.44, 0.86]])
col = base[role] * shade[:, None]


def draw(ax, sel, edges, elev, azim, lims):
    pc = Poly3DCollection(V[sel], facecolors=col[sel], edgecolors=(0, 0, 0, 0.35) if edges else "none",
                          linewidths=0.15 if edges else 0)
    ax.add_collection3d(pc)
    ax.set_xlim(*lims[0]); ax.set_ylim(*lims[1]); ax.set_zlim(*lims[2])
    ax.set_box_aspect([lims[0][1] - lims[0][0], lims[1][1] - lims[1][0], lims[2][1] - lims[2][0]])
    ax.view_init(elev, azim)
    ax.set_axis_off()


fig = plt.figure(figsize=(9, 5.2))
ax = fig.add_subplot(111, projection="3d")
draw(ax, np.ones(len(V), bool), False, 35, -60, [(-26, 26), (-26, 26), (0, 10)])
save(fig, "geometry-overview.png")

box = (np.abs(cen[:, 0]) < 9) & (np.abs(cen[:, 1]) < 9)
fig = plt.figure(figsize=(6, 5))
ax = fig.add_subplot(111, projection="3d")
draw(ax, box, True, 40, -60, [(-9, 9), (-9, 9), (0, 10)])
save(fig, "geometry-hub.png")

tipc = V[reg == tipreg[0]].reshape(-1, 3).mean(0)
box2 = np.linalg.norm(cen[:, :2] - tipc[:2], axis=1) < 6
fig = plt.figure(figsize=(6, 5))
ax = fig.add_subplot(111, projection="3d")
draw(ax, box2, True, 30, np.degrees(np.arctan2(tipc[1], tipc[0])) + 20,
     [(tipc[0] - 6, tipc[0] + 6), (tipc[1] - 6, tipc[1] + 6), (0, 10)])
save(fig, "geometry-tip.png")
print(f"{len(V)} triangles, {len(tipreg)} blade-tip vent faces")
