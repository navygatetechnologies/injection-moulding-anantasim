"""Representative PP pvT (two-domain Tait form) and the fits derived from it for S3 (rho(T) at 1 bar) and S4
(rPolynomial melt density and a polynomial zero-shear viscosity).

Anchors (typical PP, not a specific grade): melt 0.75 g/cm3 at 503 K, solid 0.905 g/cm3 at 296 K, transition
b5 = 413 K at zero gauge pressure, melt compressibility from the Tait B(T) = b3m exp(-b4m (T - b5)).
"""
import numpy as np

B5 = 413.0
B1M, B2M = 1.25e-3, 9.2e-7         # m3/kg, m3/(kg K)      melt: v0 = b1m + b2m (T - b5)
B1S, B2S = 1.15e-3, 3.8e-7         # m3/kg, m3/(kg K)      solid: v0 = b1s + b2s (T - b5)
B3M, B4M = 1.0e8, 4.7e-3           # Pa, 1/K               melt B(T)
B6 = 1.5e-7                        # K/Pa                  transition shift dT/dp
C_TAIT = 0.0894


def v_melt(T, p=0.0):
    v0 = B1M + B2M * (T - B5)
    B = B3M * np.exp(-B4M * (T - B5))
    return v0 * (1 - C_TAIT * np.log(1 + p / B))


def v_solid0(T):
    return B1S + B2S * (T - B5)


def rho_table_1bar(T=(300, 350, 380, 400, 408, 418, 430, 460, 490, 520, 550)):
    """rho(T) at atmospheric pressure, the transition spread over 408-418 K (linear in the table)."""
    rows = []
    for t in T:
        rho = 1 / v_solid0(t) if t <= 408 else 1 / v_melt(t)
        rows.append((t, round(rho, 1)))
    return rows


def rpolynomial_fit(Tr=(400, 520), pr=(0, 50e6)):
    """Least-squares fit 1/rho = C0 + C1 T + C2 T^2 - C3 p - C4 p T to the Tait melt branch."""
    T, p = np.meshgrid(np.linspace(*Tr, 25), np.linspace(*pr, 26))
    T, p = T.ravel(), p.ravel()
    A = np.c_[np.ones_like(T), T, T ** 2, -p, -p * T]
    C, *_ = np.linalg.lstsq(A, v_melt(T, p), rcond=None)
    err = A @ C / v_melt(T, p) - 1
    return C, np.abs(err).max()


if __name__ == "__main__":
    print("S3 rho(T) table at 1 bar:", rho_table_1bar())
    C, e = rpolynomial_fit()
    print("S4 rPolynomial C =", " ".join(f"{c:.6e}" for c in C), f" max rel err {e:.2e}")
    for T in (400, 450, 503):
        b = (1 / v_melt(T, 1e6) - 1 / v_melt(T, 0)) / 1e6 * v_melt(T, 0)
        print(f"  T {T}: rho(1 bar) {1/v_melt(T):.1f}, rho(300 bar) {1/v_melt(T,30e6):.1f}, compressibility {b:.2e} 1/Pa")
