"""Distance of every cavity cell centre to the nearest mould-wall face centre, into cache/F/wall_distance.npy.

The wall patch is exported with `surfaceMeshExtract -patches '(walls)' walls.obj` from the cavity mesh (OpenFOAM v2412
has no wall-distance function object or checkMesh field). For a wall-adjacent cell the nearest wall face is its own
face, so the distance is its wall-normal distance; further in it is the distance to the nearest wall face centre.

    python3 wall_distance.py <walls.obj>
"""
import sys

import numpy as np
from scipy.spatial import cKDTree

from common import CACHE


def face_centres(obj_path):
    verts, centres = [], []
    with open(obj_path) as fh:
        for line in fh:
            if line.startswith("v "):
                verts.append([float(v) for v in line.split()[1:4]])
            elif line.startswith("f "):
                if isinstance(verts, list):
                    verts = np.array(verts)
                idx = [int(tok.split("/")[0]) - 1 for tok in line.split()[1:]]
                centres.append(verts[idx].mean(axis=0))
    return np.array(centres)


def main(obj_path):
    C = np.load(CACHE / "mesh_C_V.npz")["C"]
    fc = face_centres(obj_path)
    scale = 1e3 if np.abs(fc).max() < 1.0 and np.abs(C).max() > 1.0 else 1.0     # OBJ in m, cache in mm
    d, _ = cKDTree(fc * scale).query(C)
    (CACHE / "F").mkdir(parents=True, exist_ok=True)
    np.save(CACHE / "F" / "wall_distance.npy", d)
    print(f"{len(fc)} wall faces, {len(C)} cells; distance min {d.min():.4f} median {np.median(d):.3f} max {d.max():.3f} "
          f"(cache units); wall-adjacent cells (d < 0.2) {int((d < 0.2).sum())}")


if __name__ == "__main__":
    main(sys.argv[1])
