"""Generalised Hele-Shaw estimate of the inlet over-pressure while the impeller fills (isothermal 503 K Cross melt).

Pieces in series: the hub annulus (gap 4 mm, effective length 4.25 mm) and then the back plate and the 8 blades as
parallel slits of the same gap h = 1.5 mm, so a single slit law with total flow width W(r) = 2 pi r + 8 * 8 mm.
The front radius follows from the filled volume. Fountain flow, corners and the hub-to-plate turn are ignored
(expected accuracy about +-30 %).
"""
import numpy as np
from scipy.optimize import brentq

import cross_lubrication as c

V = 5820e-9


def history(t_fill=0.5, fracs=np.linspace(0.02, 0.9, 45), newtonian_eta=None):
    """Gate over-pressure vs time. newtonian_eta: use the Newtonian slit law q = G h^3 / (12 eta) instead of Cross."""
    Q = V / t_fill
    if newtonian_eta is not None:
        dp_hub = 12 * newtonian_eta * (Q / (2 * np.pi * 4e-3)) / (4e-3) ** 3 * 4.25e-3
        r = np.linspace(6e-3, 24e-3, 40)
        W = 2 * np.pi * r + 8 * 8e-3
        G = 12 * newtonian_eta * (Q / W) / (1.5e-3) ** 3
        return _front(Q, t_fill, fracs, dp_hub, r, G)
    c.h = 4e-3
    dp_hub = c.solve_G(c.slit_q, Q / (2 * np.pi * 4e-3)) * 4.25e-3
    c.h = 1.5e-3
    r = np.linspace(6e-3, 24e-3, 40)
    W = 2 * np.pi * r + 8 * 8e-3
    G = np.array([c.solve_G(c.slit_q, Q / w) for w in W])
    return _front(Q, t_fill, fracs, dp_hub, r, G)


def _front(Q, t_fill, fracs, dp_hub, r, G):
    cum = np.concatenate([[0], np.cumsum(0.5 * (G[1:] + G[:-1]) * np.diff(r))])
    Vhub = np.pi * (6e-3 ** 2 - 2e-3 ** 2) * 8.5e-3
    out = []
    for frac in fracs:
        Vt = frac * V
        V0 = Vhub + np.pi * (6e-3) ** 2 * 1.5e-3
        if Vt <= V0:
            out.append((frac * t_fill, dp_hub * min(1.0, Vt / Vhub)))
            continue
        rf = brentq(lambda x: Vhub + np.pi * x ** 2 * 1.5e-3 + 2021e-9 * (x - 6e-3) / 18e-3 - Vt, 6e-3, 25e-3)
        out.append((frac * t_fill, dp_hub + np.interp(rf, r, cum)))
    return np.array(out), dp_hub, cum[-1]


if __name__ == "__main__":
    h, dp_hub, dp_full = history()
    for t, p in h[::5]:
        print(f"t {t:.3f} s  p_in - p_vent {p / 1e5:5.1f} bar")
    print(f"hub {dp_hub / 1e5:.2f} bar, full flow path {(dp_hub + dp_full) / 1e5:.1f} bar")
