"""Cross-law lubrication integrals (slit and pipe) and the centre-gated cap estimate used in the 2D/cap checks.

Lubrication (fully developed, isothermal 503 K) pieces in series:
  gate stub  : pipe, radius a, length Ls          (Rabinowitsch integral)
  top disk   : radial slit, gap h, r0=a .. Rm     (local slit law with q = Q/(2 pi r))
  skirt      : annular slit, gap h, width 2 pi Rm, length up to Lk
Cross: eta = eta0 / (1 + (eta0*gd/tau*)^(1-n)), n = 0.3 (Moldflow) -> n_OF 0.7.
Corner/entrance losses and the fountain front are ignored (expect +-20 %).
"""
import numpy as np
from scipy.optimize import brentq

eta0, taus, nM = 1000.0, 2.5e4, 0.3
a, Ls = 1.5e-3, 2.0e-3            # stub radius, length
h = 1.5e-3                        # wall thickness
Ro, Ri = 15e-3, 13.5e-3
Rm = 0.5 * (Ro + Ri)              # skirt mid radius
Lk = 10.5e-3                      # skirt length (inner depth)


def gd_of_tau(tau):
    """Invert tau = eta(gd)*gd for the Cross law (monotone)."""
    if tau <= 0:
        return 0.0
    f = lambda g: eta0 * g / (1 + (eta0 * g / taus) ** (1 - nM)) - tau
    hi = tau / eta0 * 10
    while f(hi) < 0:
        hi *= 10
    return brentq(f, 0.0, hi, xtol=1e-14, rtol=1e-12)


def slit_q(G):
    """Flow per unit width in a slit of gap h for pressure gradient G: q = 2 int_0^{h/2} y gd(G y) dy."""
    y = np.linspace(0, h / 2, 401)
    g = np.array([gd_of_tau(G * yy) for yy in y])
    return 2 * np.trapezoid(y * g, y)


def pipe_Q(G):
    """Q = pi int_0^a r^2 gd(G r / 2) dr."""
    r = np.linspace(0, a, 401)
    g = np.array([gd_of_tau(G * rr / 2) for rr in r])
    return np.pi * np.trapezoid(r * r * g, r)


def solve_G(fun, target):
    lo, hi = 1.0, 1e6
    while fun(hi) < target:
        hi *= 10
    return brentq(lambda G: fun(G) - target, lo, hi, rtol=1e-8)


def pressures(Q, nr=60):
    dp_stub = solve_G(pipe_Q, Q) * Ls
    r = np.geomspace(a, Rm, nr)
    G_r = np.array([solve_G(slit_q, Q / (2 * np.pi * rr)) for rr in r])
    disk_cum = np.concatenate([[0], np.cumsum(0.5 * (G_r[1:] + G_r[:-1]) * np.diff(r))])
    G_sk = solve_G(slit_q, Q / (2 * np.pi * Rm))
    return dp_stub, r, disk_cum, G_sk


if __name__ == "__main__":
    import sys
    U_in = float(sys.argv[1]) if len(sys.argv) > 1 else 0.7
    A = np.pi * a * a
    Q = U_in * A
    V_stub = A * Ls
    V_disk = np.pi * Ro ** 2 * h
    V_skirt = np.pi * (Ro ** 2 - Ri ** 2) * Lk
    V = V_stub + V_disk + V_skirt
    print(f"U_in {U_in} m/s  Q {Q:.3e} m3/s  V {V*1e9:.0f} mm3  fill time {V/Q:.3f} s")
    dp_stub, r, disk_cum, G_sk = pressures(Q)
    print(f"stub dp {dp_stub/1e5:.2f} bar | disk dp {disk_cum[-1]/1e5:.2f} bar | skirt grad {G_sk/1e5*1e-3:.3f} bar/mm"
          f" -> full skirt {G_sk*Lk/1e5:.2f} bar | total {(dp_stub+disk_cum[-1]+G_sk*Lk)/1e5:.2f} bar")
    # inlet over-pressure vs time (front position from volume)
    t_stub = V_stub / Q
    for frac in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        t = frac * V / Q
        Vm = Q * t - V_stub
        if Vm <= 0:
            p = 0.0
            where = "stub"
        elif Vm <= np.pi * (Rm ** 2 - a ** 2) * h:
            Rf = np.sqrt(Vm / (np.pi * h) + a * a)
            p = dp_stub + np.interp(Rf, r, disk_cum)
            where = f"disk r={Rf*1e3:.1f} mm"
        else:
            Vsk = Vm - np.pi * (Rm ** 2 - a ** 2) * h
            Lf = min(Lk, Vsk / (np.pi * (Ro ** 2 - Ri ** 2)))
            p = dp_stub + disk_cum[-1] + G_sk * Lf
            where = f"skirt {Lf*1e3:.1f} mm down"
        print(f"t {t:.3f} s ({frac*100:3.0f} %)  front {where:18s}  p_in-p_vent {p/1e5:6.2f} bar")
