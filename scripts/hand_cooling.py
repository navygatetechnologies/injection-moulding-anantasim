"""Hand values for the mould-cooling runs C0 (steady coolant flow) and C1 (transient cooling).

Coolant: four straight channels, diameter D, length L, in parallel, constant-property water as set in the runs.
Part: PP slab cooling between walls held at the mould temperature (centre-line criterion).
Mould: steel block with the cavity and the channels removed.
"""
import numpy as np

from common import CP, KAPPA, RHO, T_MELT

# Coolant (as in constant/coolant/thermophysicalProperties)
RHO_W, MU_W, CP_W, PR_W = 998.0, 9.59e-4, 4181.0, 6.62
K_W = MU_W * CP_W / PR_W
D, L, N_CH, U_W, T_W_IN = 0.008, 0.070, 4, 1.2, 318.0
# Steel mould
RHO_S, CP_S, K_S = 7800.0, 500.0, 30.0
BLOCK_V = 0.070 * 0.070 * 0.040
T_MOULD0 = 323.0
T_EJECT = 366.0                       # ejection criterion: hottest part point below this
ALPHA_P = KAPPA / (RHO * CP)


def coolant():
    re = RHO_W * U_W * D / MU_W
    f_blasius = 0.316 * re ** -0.25
    f_petukhov = (0.790 * np.log(re) - 1.64) ** -2
    dp = f_blasius * L / D * 0.5 * RHO_W * U_W ** 2
    nu_db = 0.023 * re ** 0.8 * PR_W ** 0.4
    nu_gn = (f_petukhov / 8) * (re - 1000) * PR_W / (1 + 12.7 * np.sqrt(f_petukhov / 8) * (PR_W ** (2 / 3) - 1))
    mdot = N_CH * RHO_W * U_W * np.pi * D ** 2 / 4
    return dict(Re=re, f=f_blasius, dp=dp, Nu_DB=nu_db, Nu_Gn=nu_gn, h_DB=nu_db * K_W / D, h_Gn=nu_gn * K_W / D,
                mdot=mdot, k_w=K_W, wetted=N_CH * np.pi * D * L)


def slab_centre_time(s, t_wall, t_melt=T_MELT, t_eject=T_EJECT, alpha=ALPHA_P):
    """First-term Fourier solution: time for the centre plane of a slab of thickness s to reach t_eject."""
    return s ** 2 / (np.pi ** 2 * alpha) * np.log(4 / np.pi * (t_melt - t_wall) / (t_eject - t_wall))


def slab_centre_T(t, s, t_wall, t_melt=T_MELT, alpha=ALPHA_P, nterms=50):
    """Centre-plane temperature of a slab (thickness s, walls at t_wall, uniform start t_melt), full series."""
    t = np.atleast_1d(t)
    th = np.zeros_like(t, dtype=float)
    for n in range(nterms):
        k = 2 * n + 1
        th += 4 / np.pi * (-1) ** n / k * np.exp(-(k * np.pi / s) ** 2 * alpha * t)
    return t_wall + (t_melt - t_wall) * th


def cylinder_centre_T(t, r0, t_wall, t_melt=T_MELT, alpha=ALPHA_P, nterms=30):
    """Axis temperature of a long solid cylinder (radius r0) with its surface at t_wall."""
    from scipy.special import j0, j1, jn_zeros
    lam = jn_zeros(0, nterms)
    t = np.atleast_1d(t)
    th = np.zeros_like(t, dtype=float)
    for ln in lam:
        th += 2 / (ln * j1(ln)) * np.exp(-ln ** 2 * alpha * t / r0 ** 2)
    return t_wall + (t_melt - t_wall) * th


def contact_temperature(t_part=T_MELT, t_mould=T_MOULD0):
    """Interface temperature of two semi-infinite bodies brought into contact (effusivity-weighted)."""
    e_p = np.sqrt(KAPPA * RHO * CP)
    e_s = np.sqrt(K_S * RHO_S * CP_S)
    return (e_p * t_part + e_s * t_mould) / (e_p + e_s)


def annulus_cooling(t_end, r_in, r_out, t_wall_in, t_wall_out, t_melt=T_MELT, alpha=ALPHA_P, n=81):
    """1D radial conduction across a long annulus (r_in..r_out) whose walls follow the given temperature
    histories (callables of t). Explicit finite differences. Returns (t, max T, radius of the max)."""
    r = np.linspace(r_in, r_out, n)
    dr = r[1] - r[0]
    dt = 0.2 * dr ** 2 / alpha
    T = np.full(n, float(t_melt))
    rf = 0.5 * (r[1:] + r[:-1])
    ts, tmax, rmax = [0.0], [T.max()], [r[n // 2]]
    t = 0.0
    while t < t_end:
        T[0], T[-1] = t_wall_in(t), t_wall_out(t)
        flux = rf * np.diff(T) / dr
        T[1:-1] += dt * alpha * np.diff(flux) / (r[1:-1] * dr)
        t += dt
        i = int(np.argmax(T))
        ts.append(t); tmax.append(T[i]); rmax.append(r[i])
    return np.array(ts), np.array(tmax), np.array(rmax)


if __name__ == "__main__":
    c = coolant()
    print("coolant: Re %.0f  f %.4f  dp(L) %.0f Pa  Nu_DB %.1f  Nu_Gn %.1f  h_DB %.0f  h_Gn %.0f W/m2K  mdot %.3f kg/s"
          % (c["Re"], c["f"], c["dp"], c["Nu_DB"], c["Nu_Gn"], c["h_DB"], c["h_Gn"], c["mdot"]))
    print("contact T PP/steel: %.1f K" % contact_temperature())
    for s in (1.0e-3, 1.5e-3, 2.0e-3, 3.0e-3):
        print("slab s=%.1f mm: t_c(323 K wall) %.2f s, t_c(contact T wall) %.2f s"
              % (s * 1e3, slab_centre_time(s, T_MOULD0), slab_centre_time(s, contact_temperature())))
    m_part = RHO * 5.82087e-6
    print("part enthalpy to 323 K: %.0f J;  mould heat capacity ~%.0f J/K" % (m_part * CP * (T_MELT - T_MOULD0),
                                                                           RHO_S * CP_S * BLOCK_V))
