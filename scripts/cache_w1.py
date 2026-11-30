"""W1 (warpage after ejection): displacement, stress and the staged CFD temperature on the FE nodes, plus the
exact volume-change check, into cache/W/.

Reads the Code-Aster result (case_res.vtk: TETRA10 + Displacement, Stress, Equivalent_Stress) and the staged
coupling file coupling/warp.xyzt (x y z T[degC] per CFD cell) of the W1 simulation folder.
"""
import sys
from pathlib import Path

import meshio
import numpy as np
from scipy.spatial import cKDTree

from common import CACHE

ALPHA, T_REF = 1.5e-4, 25.0


def tet_volumes(P, tets):
    a, b, c, d = (P[tets[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a)) / 6.0


def main(sim):
    sim = Path(sim)
    m = meshio.read(sim / "case_res.vtk")
    P = m.points
    tets = m.cells_dict["tetra10"]
    U = m.point_data["Displacement"]
    vm = m.point_data["Equivalent_Stress"][:, 0]
    S = m.point_data["Stress"]
    cloud = np.loadtxt(sim / "coupling" / "warp.xyzt", comments="#")
    T_node = cloud[cKDTree(cloud[:, :3]).query(P)[1], 3]      # the nearest-cell value the deck applied

    v0 = tet_volumes(P, tets[:, :4])
    v1 = tet_volumes(P + U, tets[:, :4])
    # volume-average temperature over the FE mesh (quadratic-tet nodal average per element)
    T_el = T_node[tets].mean(axis=1)
    T_mean = float((T_el * v0).sum() / v0.sum())
    dv = float(v1.sum() / v0.sum() - 1.0)

    out = CACHE / "W"
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "W1.npz", P=P.astype(np.float32), U=U.astype(np.float32), vm=vm.astype(np.float32),
                        S=S.astype(np.float32), T=T_node.astype(np.float32), tets=tets[:, :4].astype(np.int32),
                        V0=v0.sum(), V1=v1.sum(), T_mean=T_mean)
    print("nodes %d, tets %d | V0 %.4e m3 | dV/V %.4f %% | <T> %.2f degC -> 3a(Tref-<T>) %.4f %%"
          % (len(P), len(tets), v0.sum(), 100 * dv, T_mean, 300 * ALPHA * (T_REF - T_mean)))


if __name__ == "__main__":
    main(sys.argv[1])
