"""How psi^6 co-genesis partitions matter between the six-psion singlet S and three-psion baryons N (L.24 draft).

Above confinement, psi^6 seeds dissolve into the psion plasma; only the exact charges (N_L, N_R) survive, in the
ratio 2:1 of the (4,2) sector. After confinement the same charge can sit in one S or in two N (N + N <-> S conserves
N_L and N_R). One-species Boltzmann model: Y_N + 2 Y_S = Y_B, with
  dY_S/dt = s <sigma v> (Y_N^2 - Y_S / K(T)),  K = Y_S,eq / Y_N,eq^2 (Saha, binding B = 2 m_N - m_S),
<sigma v> = eps * 4 pi / m_N^2 (eps = suppression of S formation relative to a geometric strong cross section).
Units: m_N = 1 GeV, g* = g*_s = 10.75, Y_B = 8.7e-11.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MPl, gs, YB, gN, gS = 1.22e19, 10.75, 8.7e-11, 2.0, 1.0


def run(Bf, eps, mN=1.0):
    B = Bf * mN; mS = 2 * mN - B; sv = eps * 4 * np.pi / mN**2

    def lnK(T):
        s = 2 * np.pi**2 * gs * T**3 / 45
        return np.log(s * (gS / gN**2) * (mS / mN**2)**1.5 * (2 * np.pi / T)**1.5) + B / T

    def Xeq(T):
        lk = lnK(T) + np.log(YB)
        if lk > 600: return 0.5
        k = np.exp(lk)
        return brentq(lambda X: X - k * (1 - 2 * X)**2, 0, 0.5)

    def rhs(u, y):
        T = mN * np.exp(-u); X = y[0]
        s = 2 * np.pi**2 * gs * T**3 / 45; H = 1.66 * np.sqrt(gs) * T**2 / MPl
        lk = lnK(T)
        back = YB * X * np.exp(-min(lk, 700))
        return [s * sv * ((YB * (1 - 2 * X))**2 - back) / H / YB]

    sol = solve_ivp(rhs, [np.log(5.0), np.log(1e6)], [Xeq(mN / 5)], method='Radau', rtol=1e-9, atol=1e-14)
    X = min(max(sol.y[0, -1], 0), 0.5)
    r = X / (1 - 2 * X) if X < 0.5 else np.inf
    return r, r * mS / mN


if __name__ == "__main__":
    print(" B/mN    eps     n_S/n_N    Omega_S/Omega_N")
    for Bf in [1e-3, 1e-2, 0.05, 0.2, 0.5]:
        for eps in [1.0, 1e-6, 1e-12]:
            r, om = run(Bf, eps)
            print(f"{Bf:6.3f}  {eps:6.0e}  {r:10.3g}  {om:10.3g}")
    # suppression needed for Omega_S/Omega_N = 5.36
    print("\neps needed for Omega_S/Omega_N = 5.36:")
    for Bf in [1e-3, 1e-2, 0.05, 0.2, 0.5]:
        f = lambda le: np.log(run(Bf, 10**le)[1] / 5.36)
        le = brentq(f, -12, -2, xtol=1e-3)
        print(f"  B/mN = {Bf:5.3f}: eps = {10**le:.2e}")
