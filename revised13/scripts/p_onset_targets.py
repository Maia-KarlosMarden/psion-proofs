"""P-onset quantitative targets (PH §13.8). Mean-field NJL, N=6 Dirac psion states, 3-momentum cutoff
= Lambda_meta, gap M0 = Lambda_meta at T=0. Models S(T)/S(0) = (M(T)/M0)^p, p = 1, 2."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
N, Lm = 6, 1.2609e12
def I(M, T):
    occ = lambda E: 1 - 2/(np.exp(E/T) + 1) if T > 0 else 1.0
    return quad(lambda p: p*p/np.sqrt(p*p + M*M)*occ(np.sqrt(p*p + M*M)), 0, 1)[0]/(2*np.pi**2)
invG = 4*N*I(1.0, 0)
def M_of_T(T):
    g = lambda M: 4*N*I(M, T) - invG
    return brentq(g, 1e-6, 1.2) if g(1e-6) > 0 else 0.0
Tc = brentq(lambda T: 4*N*I(1e-6, T) - invG, 0.05, 2)
print(f"T_c = {Tc:.3f} Lambda_meta; M_ind/Lambda_meta = {np.sqrt(N/(12*np.pi**2)):.3f} (symmetric phase is sub-Planckian-cutoff)")
Ts = np.linspace(0.01, Tc*0.999, 300); Ms = np.array([M_of_T(T) for T in Ts])
for smin in [0.26, 0.47, 0.61]:
    for p in [1, 2]:
        t = Ts[Ms**p >= smin].max()
        print(f"s_min={smin}, S ~ M^{p}: T_RH,max = {t:.3f} Lambda_meta = {t*Lm:.2e} GeV")
print(f"inflation: H_inf < 2 pi T_c = {2*np.pi*Tc*Lm:.2e} GeV (Gibbons-Hawking temperature below T_c)")
etaB, s_ng = 6.12e-10, 7.04
for e, lab in [(25/169, "eps_psi"), (25/169*4/9, "eps_psi*eps_conf")]:
    r = etaB/((28/79)*e*0.75*s_ng)
    print(f"non-thermal decays, eps={lab}: T_RH/m = {r:.2e}; m=Lambda_meta -> T_RH = {r*Lm:.2e} GeV; "
          f"m=m_DM -> {r*Lm*2/35:.2e} GeV")
print(f"old dilution xi*^-3 = {434.09**-3:.2e};  e^-xi_DM = {np.exp(-2/35*434.09):.2e};  "
      f"n_DM/n_B needed = {5.36*0.93827/(2*Lm/35):.2e}")
