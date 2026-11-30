"""C1 (transient mould cooling): per write time, part/mould/coolant temperature statistics and stored energy,
the hottest part point, a per-cell time to reach the ejection temperature, end snapshots and postProcessing/.

Needs cache/C/mesh_CV.npz (cell centres and volumes per region, written once from the cooling mesh).
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np

from common import CACHE, CP, RHO
from foamread import read_field
from hand_cooling import CP_S, CP_W, RHO_S, RHO_W, T_EJECT

T_REF = 318.0          # energy datum = coolant inlet temperature
SNAP_TIMES = (1, 2, 5, 10, 20, 30)


def is_time(name):
    try:
        float(name)
        return True
    except ValueError:
        return False


def field(path, n):
    a = read_field(path)
    if a is None:
        txt = open(path, "rb").read().decode(errors="ignore")
        a = np.full(n, float(re.search(r"internalField\s+uniform\s+([^;]+);", txt).group(1)))
    return a


def main(sim):
    sim = Path(sim)
    m = np.load(CACHE / "C" / "mesh_CV.npz")
    Cp_, Vp, Vm, Vc = m["part_C"], m["part_V"], m["mould_V"], m["coolant_V"]
    times = sorted((d.name for d in sim.iterdir() if d.is_dir() and is_time(d.name)), key=float)
    Cm, Cc = m["mould_C"], m["coolant_C"]
    rm = np.hypot(Cm[:, 0], Cm[:, 1])
    pin = (rm < 2.0e-3) & (Cm[:, 2] > 1.5e-3) & (Cm[:, 2] < 9.5e-3)          # steel core pin in the bore
    rim = (rm > 6.0e-3) & (rm < 6.6e-3) & (Cm[:, 2] > 1.5e-3) & (Cm[:, 2] < 9.5e-3)  # steel round the hub
    Uc = read_field(sim / times[-1] / "coolant" / "U")      # the frozen velocity, written at every time
    out = Cc[:, 0] > Cc[:, 0].max() - 0.5e-3                                      # last cell layer before the outlet
    w_out = np.clip(Uc[out, 0], 0, None) * Vc[out]
    t_arr, rows, snaps = [], [], {}
    t_eject = np.full(len(Vp), np.nan)
    prev_t, prev_T = None, None
    for t in times:
        tf = float(t)
        Tp = field(sim / t / "part" / "T", len(Vp))
        Tm = field(sim / t / "mould" / "T", len(Vm))
        Tc = field(sim / t / "coolant" / "T", len(Vc))
        imax = int(np.argmax(Tp))
        rows.append([tf, Tp.max(), (Tp * Vp).sum() / Vp.sum(), Tp.min(), (Tm * Vm).sum() / Vm.sum(), Tm.max(),
                     Tc.max(), RHO * CP * ((Tp - T_REF) * Vp).sum(), RHO_S * CP_S * ((Tm - T_REF) * Vm).sum(),
                     RHO_W * CP_W * ((Tc - T_REF) * Vc).sum(), *Cp_[imax],
                     (Tm[pin] * Vm[pin]).sum() / Vm[pin].sum(), (Tm[rim] * Vm[rim]).sum() / Vm[rim].sum(),
                     (Tc[out] * w_out).sum() / w_out.sum()])
        # time to ejection temperature, linear between write times
        if prev_T is not None:
            cross = np.isnan(t_eject) & (Tp < T_EJECT)
            w = (prev_T[cross] - T_EJECT) / np.maximum(prev_T[cross] - Tp[cross], 1e-12)
            t_eject[cross] = prev_t + np.clip(w, 0, 1) * (tf - prev_t)
        prev_t, prev_T = tf, Tp
        if any(abs(tf - s) < 1e-6 for s in SNAP_TIMES):
            snaps[f"Tp_{tf:g}"] = Tp.astype(np.float32)
        t_arr.append(tf)
    end = times[-1]
    snaps["Tp_end"] = read_field(sim / end / "part" / "T").astype(np.float32)
    snaps["Tm_end"] = read_field(sim / end / "mould" / "T").astype(np.float32)
    cols = "t Tp_max Tp_avg Tp_min Tm_avg Tm_max Tc_max E_part E_mould E_coolant xmax ymax zmax T_pin T_rim T_out_bulk"
    np.savez_compressed(CACHE / "C" / "C1.npz", hist=np.array(rows), cols=cols, t_eject=t_eject.astype(np.float32),
                        **snaps)
    dst = CACHE / "C" / "C1" / "postProcessing"
    if dst.exists():
        shutil.rmtree(dst)
    if (sim / "postProcessing").exists():
        shutil.copytree(sim / "postProcessing", dst)
    print("cached C1:", len(times), "times, end", end, "| not ejected cells:", int(np.isnan(t_eject).sum()))


if __name__ == "__main__":
    main(sys.argv[1])
