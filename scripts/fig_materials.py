"""Cross-WLF melt viscosity: zero-shear viscosity vs temperature (with the no-flow cap) and flow curves."""
import numpy as np

from common import INK, MUTED, plt, save, style

D1, D2, A1, A2, TAU, N, CAP = 8.612e11, 263.15, 25.0, 51.6, 2.5e4, 0.3, 1e5


def eta0(T):
    T = np.asarray(T, float)
    e = D1 * np.exp(-A1 * (T - D2) / (A2 + T - D2))
    return np.minimum(e, CAP)


def eta(T, gd):
    e0 = eta0(T)
    return e0 / (1 + (e0 * gd / TAU) ** (1 - N))


if __name__ == "__main__":
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    T = np.linspace(300, 550, 400)
    ax[0].semilogy(T, D1 * np.exp(-A1 * (T - D2) / (A2 + T - D2)), color=MUTED, lw=1, ls=":", label="WLF, uncapped")
    ax[0].semilogy(T, eta0(T), color="#2a6fdb", lw=1.8, label=r"$\eta_0(T)$ used (cap $10^5$ Pa s)")
    for Tm, mk in ((323, "s"), (503, "o")):
        ax[0].plot(Tm, eta0(Tm), mk, color=INK, ms=5)
        ax[0].annotate(f"{eta0(Tm):.3g} Pa s at {Tm} K", (Tm, eta0(Tm)), xytext=(6, 6), textcoords="offset points",
                       fontsize=8, color=INK)
    ax[0].set_xlabel("T [K]", fontsize=9, color=MUTED); ax[0].set_ylabel(r"$\eta_0$ [Pa s]", fontsize=9, color=MUTED)
    gd = np.logspace(-1, 5, 300)
    for Tm, c in ((443, "#8a5cc7"), (473, "#2e9e6a"), (503, "#2a6fdb")):
        ax[1].loglog(gd, eta(Tm, gd), color=c, lw=1.6, label=f"{Tm} K")
    ax[1].set_xlabel(r"shear rate $\dot\gamma$ [1/s]", fontsize=9, color=MUTED)
    ax[1].set_ylabel(r"$\eta$ [Pa s]", fontsize=9, color=MUTED)
    for a in ax:
        style(a); a.legend(frameon=False, fontsize=8)
    save(fig, "material-cross-wlf.png")
    print(f"eta0(503) = {eta0(503):.1f}, eta0(323) uncapped = {D1*np.exp(-A1*(323-D2)/(A2+323-D2)):.3g}")
