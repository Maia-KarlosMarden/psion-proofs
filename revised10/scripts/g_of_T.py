"""G_N(T) in the corrected PH (revision 7, L.21).

In the corrected theory no saddle has action S (L.19): S = 6 Ne/be = 6 ln(Lambda/m_e) is power counting, not a
Euclidean action, so there is no thermal action S(T) to compute. Three readings of the broken-phase relation
M_Pl^2 = K^-1 M^2 e^{S/g^2} at temperature T are compared:
  A  S is a condensate action, S(T)/S(0) = (M(T)/M0)^p  (former O2 model; no basis after L.19)
  B  S = 6 Ne/be is a pure number and every cascade rung tracks M(T): S(T) = S(0), G(T)/G(0) = (M0/M(T))^2
  C  the exponent comes from running down to an infrared cutoff that the bath replaces by T:
     S(T) = 6 ln(Lambda / mu_IR),  mu_IR^2 = m_e^2 + T^2,  G(T)/G(0) = (mu_IR/m_e)^(6/g^2)
M(T): mean-field NJL, N = 6 Dirac states, 3-momentum cutoff = Lambda_meta, M0 = Lambda_meta (as p_onset_targets.py).
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

N = 6
g2 = 2 * np.pi**2 / 3
be, Ne = 325 / 1152, 10
S0 = 6 * Ne / be
A = S0 / g2                                   # S/g^2 = 32.32, e^{S/g^2} = 1.09e14
Lm, MPl0, me = 1.2662e12, 1.2209e19, 0.51099895e-3


def I(M, T):
    occ = (lambda E: 1 - 2 / (np.exp(E / T) + 1)) if T > 0 else (lambda E: 1.0)
    return quad(lambda p: p * p / np.sqrt(p * p + M * M) * occ(np.sqrt(p * p + M * M)), 0, 1, limit=200)[0] / (2 * np.pi**2)


invG = 4 * N * I(1.0, 0)


def M_of_T(T):
    g = lambda M: 4 * N * I(M, T) - invG
    return brentq(g, 1e-12, 1.2, xtol=1e-15) if g(1e-12) > 0 else 0.0


Tc = brentq(lambda T: 4 * N * I(1e-12, T) - invG, 0.05, 2)
print(f"S0 = {S0:.3f}, S0/g^2 = {A:.3f}, e^(S0/g^2) = {np.exp(A):.3e};  Tc = {Tc:.4f} Lambda_meta")

print("\nT/Lam   M/M0        G/G0 [A, p=1]  G/G0 [A, p=2]  G/G0 [B]")
for t in [0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.53]:
    m = M_of_T(t)
    print(f"{t:5.2f}  {m:.6f}  {np.exp(A*(1-m)):12.4g}  {np.exp(A*(1-m*m)):12.4g}  {1/m**2:9.4g}")

# low-T asymptotics: 1 - M/M0 ~ c (T/M0)^{3/2} e^{-M0/T}
for t in [0.05, 0.08, 0.10]:
    d = 1 - M_of_T(t)
    print(f"low T: T = {t}: (1 - M/M0) / [(T)^1.5 e^(-1/T)] = {d/(t**1.5*np.exp(-1/t)):.2f}")

# near Tc: M/M0 ~ c sqrt(1 - T/Tc)
t = 0.538
cTc = M_of_T(t) / np.sqrt(1 - t / Tc)
print(f"near Tc: M/M0 = {cTc:.3f} sqrt(1 - T/Tc)")

# reading B: thermal-bath condition of P-F10, M_Pl(T) > 7.9e13 .. 2.4e16 GeV
for Mmin in [7.9e13, 2.4e16]:
    mreq = Mmin / MPl0
    print(f"reading B: M_Pl(T) > {Mmin:.1e} GeV  <=>  M/M0 > {mreq:.2e}  <=>  1 - T/Tc > {(mreq/cTc)**2:.1e}")

# reading C at BBN temperatures (MeV)
ex = 6 / g2                                     # = 9/pi^2
print(f"\nreading C exponent 6/g^2 = {ex:.4f}")
for T in [0.07, 0.3, 0.5, 0.8, 1.0]:
    r = ((me**2 + (T*1e-3)**2) / me**2) ** (ex / 2)
    print(f"  T = {T:4.2f} MeV: G/G0 = {r:.3f}")
print("  BBN bound (Alvey et al. 2020, 2 sigma): G_BBN/G0 = 0.99 +0.06 -0.05  -> reading C excluded")
