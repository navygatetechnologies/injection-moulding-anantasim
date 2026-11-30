"""F1 (fill with freezing, icoReactingMultiphaseInterFoam): fill time and freeze time per cell, end-time fields, and
the melt / frozen volume history (written times from the fields, every time step from the solver log), into cache/.

    python3 cache_f1.py <sim folder>
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np

from common import CACHE
from foamread import read_field

_FRAC = re.compile(r"^alpha\.(melt|frozen|air) volume fraction = ([0-9.eE+-]+)")


def log_history(log: Path) -> np.ndarray:
    """(t, melt fraction, frozen fraction) of the domain at every time step, from the solver's own alpha lines."""
    rows, t, cur = [], None, {}
    for line in log.read_text(errors="replace").splitlines():
        if line.startswith("Time = "):
            if t is not None and {"melt", "frozen"} <= cur.keys():
                rows.append((t, cur["melt"], cur["frozen"]))
            t, cur = float(line.split("=")[1]), {}
        else:
            m = _FRAC.match(line)
            if m:
                cur[m.group(1)] = float(m.group(2))     # the last line of a step wins (after the final corrector)
    if t is not None and {"melt", "frozen"} <= cur.keys():
        rows.append((t, cur["melt"], cur["frozen"]))
    return np.array(rows)


def main(sim):
    sim = Path(sim)
    V = np.load(CACHE / "mesh_C_V.npz")["V"]
    times = sorted((p.name for p in sim.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e-]+", p.name) and p.name != "0"),
                   key=float)
    fill_t = np.full(len(V), np.nan)
    freeze_t = np.full(len(V), np.nan)
    hist = []
    for t in times:
        am = read_field(sim / t / "alpha.melt")
        af = read_field(sim / t / "alpha.frozen")
        fill_t[np.isnan(fill_t) & (am + af > 0.5)] = float(t)
        freeze_t[np.isnan(freeze_t) & (af > 0.5)] = float(t)
        hist.append((float(t), float((am * V).sum()), float((af * V).sum())))
    end = times[-1]
    out = CACHE / "F"
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / "F1.npz", fill_t=fill_t, freeze_t=freeze_t, T=read_field(sim / end / "T"),
             am=read_field(sim / end / "alpha.melt"), af=read_field(sim / end / "alpha.frozen"),
             hist=np.array(hist), steps=log_history(sim / "log.icoReactingMultiphaseInterFoam"), V_total=V.sum(),
             end=float(end))
    dst = out / "postProcessing"
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(sim / "postProcessing", dst)
    h = np.array(hist)
    print(f"F1: {len(times)} times, last {end}; melt {h[-1, 1] * 1e9:.1f} mm3, frozen {h[-1, 2] * 1e9:.2f} mm3, "
          f"cells frozen >0.5: {int(np.isfinite(freeze_t).sum())}")


if __name__ == "__main__":
    main(sys.argv[1])
