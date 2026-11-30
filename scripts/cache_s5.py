"""S5 (Maxwell melt): fill time per cell, end fields (alpha, sigma.melt, U, p) and postProcessing/ into cache/."""
import shutil
import sys
from pathlib import Path

import numpy as np

from common import CACHE
from foamread import read_field


def main(sim):
    sim = Path(sim)
    V = np.load(CACHE / "mesh_C_V.npz")["V"]
    times = sorted((d.name for d in sim.iterdir() if d.is_dir() and d.name.replace(".", "").isdigit() and d.name != "0"),
                   key=float)
    ft = np.full(len(V), np.nan)
    for t in times:
        a = read_field(sim / t / "alpha.melt")
        ft[np.isnan(ft) & (a > 0.5)] = float(t)
    end = times[-1]
    np.savez(CACHE / "fill_S5.npz", ft=ft, a45=read_field(sim / end / "alpha.melt"), sig45=read_field(sim / end / "sigma.melt"),
             U45=read_field(sim / end / "U"), p45=read_field(sim / end / "p"))
    dst = CACHE / "S5" / "postProcessing"
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(sim / "postProcessing", dst)
    print("cached S5", len(times), "times, end", end)


if __name__ == "__main__":
    main(sys.argv[1])
