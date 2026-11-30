"""Copy what the figures need from one fill run into cache/: fill time per cell, end-time fields, and the
melt volume and (optionally) melt mass at every written time.

    python3 cache_case.py <run name> <sim folder> [--rho-table]
"""
import shutil
import sys
from pathlib import Path

import numpy as np

from common import CACHE
from foamread import read_field
import pp_pvt


def rho_tab(T, rows):
    """Linear table with linear extrapolation of the end segments (as OpenFOAM's nonUniformTable)."""
    t = np.array([r[0] for r in rows], float); v = np.array([r[1] for r in rows], float)
    out = np.interp(T, t, v)
    lo, hi = T < t[0], T > t[-1]
    out[lo] = v[0] + (T[lo] - t[0]) * (v[1] - v[0]) / (t[1] - t[0])
    out[hi] = v[-1] + (T[hi] - t[-1]) * (v[-1] - v[-2]) / (t[-1] - t[-2])
    return out


def main(run, sim, with_rho):
    sim = Path(sim)
    V = np.load(CACHE / "mesh_C_V.npz")["V"]
    times = sorted((p.name for p in sim.iterdir() if p.is_dir() and p.name.replace(".", "").isdigit() and p.name != "0"),
                   key=float)
    rows = pp_pvt.rho_table_1bar()
    ft = np.full(len(V), np.nan)
    hist = []
    for t in times:
        a = read_field(sim / t / "alpha.melt")
        ft[np.isnan(ft) & (a > 0.5)] = float(t)
        rec = [float(t), float((a * V).sum())]
        if with_rho:
            T = read_field(sim / t / "T")
            rec.append(float((a * rho_tab(T, rows) * V).sum()))
        hist.append(rec)
    end = times[-1]
    np.savez(CACHE / f"fill_{run}.npz", ft=ft, T45=read_field(sim / end / "T"), a45=read_field(sim / end / "alpha.melt"),
             nu45=read_field(sim / end / "generalizedNewtonian:nu"), hist=np.array(hist))
    dst = CACHE / run / "postProcessing"
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(sim / "postProcessing", dst)
    print(f"{run}: {len(times)} times, last {end}; cached")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], "--rho-table" in sys.argv)
