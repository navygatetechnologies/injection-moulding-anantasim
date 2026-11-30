"""S4 packing: reduce every written time to the totals the report needs (melt and air volume and mass, trapped-air
pressure and temperature), keep the end fields, and copy postProcessing/ into cache/S4/."""
import shutil
import sys
from pathlib import Path

import numpy as np

from common import CACHE
from foamread import read_field

C_RPOLY = (8.160123e-04, 1.166126e-06, -2.895557e-10, -1.126231e-12, 4.891843e-15)
R_AIR = 8314.46 / 28.9


def rho_melt(p, T):
    C0, C1, C2, C3, C4 = C_RPOLY
    return 1.0 / (C0 + C1 * T + C2 * T * T - C3 * p - C4 * p * T)


def main(sim):
    sim = Path(sim)
    V = np.load(CACHE / "mesh_C_V.npz")["V"]
    times = sorted((d.name for d in sim.iterdir() if d.is_dir() and d.name.replace(".", "").isdigit()), key=float)
    rows = []
    for t in times:
        a = read_field(sim / t / "alpha.melt"); T = read_field(sim / t / "T"); p = read_field(sim / t / "p")
        air = a < 0.5
        Va = ((1 - a) * V)
        rows.append([float(t), (a * V).sum(), Va.sum(), (a * rho_melt(p, T) * V).sum(),
                     (Va * p / (R_AIR * T)).sum(),
                     (p[air] * V[air]).sum() / max(V[air].sum(), 1e-30) if air.any() else np.nan,
                     (T[air] * V[air]).sum() / max(V[air].sum(), 1e-30) if air.any() else np.nan,
                     T[air].max() if air.any() else np.nan,
                     (a * T * V).sum() / (a * V).sum(), p.max(), p.min()])
        print(f"t {t}: melt {rows[-1][1]*1e9:.1f} mm3, air {rows[-1][2]*1e9:.1f} mm3, p_air {rows[-1][5]/1e5:.1f} bar, "
              f"T_air mean {rows[-1][6]:.0f} max {rows[-1][7]:.0f} K, melt mass {rows[-1][3]*1e3:.4f} g")
    end = times[-1]
    np.savez(CACHE / "fill_S4.npz", hist=np.array(rows), a_end=read_field(sim / end / "alpha.melt"),
             T_end=read_field(sim / end / "T"), p_end=read_field(sim / end / "p"),
             a0=read_field(sim / "0" / "alpha.melt"), T0=read_field(sim / "0" / "T"), p0=read_field(sim / "0" / "p"))
    dst = CACHE / "S4" / "postProcessing"
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(sim / "postProcessing", dst)


if __name__ == "__main__":
    main(sys.argv[1])
