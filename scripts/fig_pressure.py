"""Inlet over-pressure and melt volume vs time for the fill runs, against the generalised Hele-Shaw estimate."""
import numpy as np

from common import CACHE, P_ATM, PART_VOLUME, FILL_TIME, SERIES, INK, MUTED, plt, save, style
import hand_impeller


def series(run, fo, fname):
    d = np.loadtxt(CACHE / run / "postProcessing" / fo / "0" / fname, comments="#")
    return d[:, 0], d[:, 1]


def main(runs=("S1", "S2")):
    hand, _, _ = hand_impeller.hand_history() if hasattr(hand_impeller, "hand_history") else hand_impeller.history()
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for run in runs:
        t, p = series(run, "inletPressure", "surfaceFieldValue.dat")
        ax[0].plot(t, (p - P_ATM) / 1e5, color=SERIES[run], lw=1.6, label=run)
        t, v = series(run, "meltVolume", "volFieldValue.dat")
        ax[1].plot(t, v * 1e9, color=SERIES[run], lw=1.6, label=run)
        print(f"{run}: p_in - p_atm at {t[-1]:.3f} s = {(p[-1] - P_ATM) / 1e5:.1f} bar; melt volume {v[-1] * 1e9:.1f} mm3 "
              f"vs Q t = {PART_VOLUME / FILL_TIME * t[-1] * 1e9:.1f} mm3 ({(v[-1] / (PART_VOLUME / FILL_TIME * t[-1]) - 1) * 100:+.2f} %)")
    ax[0].plot(hand[:, 0], hand[:, 1] / 1e5, color=SERIES["hand"], lw=1.2, ls="--", label="Hele-Shaw estimate (503 K)")
    tt = np.linspace(0, 0.45, 10)
    ax[1].plot(tt, PART_VOLUME / FILL_TIME * tt * 1e9, color=SERIES["hand"], lw=1.2, ls="--", label=r"$Q\,t$")
    ax[0].set_xlabel("time [s]", fontsize=9, color=MUTED); ax[0].set_ylabel("inlet over-pressure [bar]", fontsize=9, color=MUTED)
    ax[1].set_xlabel("time [s]", fontsize=9, color=MUTED); ax[1].set_ylabel(r"melt volume $\int\alpha\,dV$ [mm$^3$]", fontsize=9, color=MUTED)
    for a in ax:
        style(a); a.legend(frameon=False, fontsize=8, labelcolor=INK)
    save(fig, "fill-pressure-volume-" + "".join(runs) + ".png")


if __name__ == "__main__":
    main()
