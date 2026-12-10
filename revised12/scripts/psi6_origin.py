"""P-psi6: origin of the six-psion operator.
(1) Instanton ('t Hooft) vertices: zero modes per field = 2T(rep). Matter violation compatible with exact Q, M
    needs dN_L : dN_R = 2 : 1 (theorem, nl_nr_violation.py). Any gauge group acting L/R-symmetrically gives
    dN_L = dN_R, hence dN = 0. Checked for SU(3) colour, SU(2)_meta (reading R2) and a proto-weak SU(2) on (k, k+3).
(2) Quantum gravity (no exact global symmetries) breaks N_L, N_R and M at the Planck scale: rates.
(3) Cogenesis requirement on the psi^6 scale; bounds on M violation from dark-matter lifetime."""
from fractions import Fraction as F
import math
T = lambda dim_fund: F(1, 2)                       # index of the fundamental
# (1) indices
print("SU(3) colour: L triplet (0,1,2) 2T =", 2*F(1, 2), "| R triplet (3,4,5) 2T =", 2*F(1, 2), "-> dN_L = dN_R")
Tspin = lambda j: F(int(2*j), 2) * (F(int(2*j), 2) + 1) * (int(2*j) + 1) / 3
print("SU(2)_meta (R2): L = spin-1 2T =", 2*Tspin(1), "| R = spin-1 2T =", 2*Tspin(1), "-> dN_L = dN_R")
Q = [F(k - 2, 3) for k in range(6)]
Y = [Q[c + 3] - F(1, 2) for c in range(3)]          # doublets (psi_{c+3}, psi_c): Y = Q_upper - 1/2
print("proto-weak SU(2) doublets (k, k+3): hypercharges", [str(y) for y in Y], " sum Y =", sum(Y),
      "(nonzero: U(1)_Y-SU(2)^2 anomaly) ; one instanton = 3 zero modes (odd: Witten anomaly), and its",
      "vertex is T3-neutral -> dN_L = dN_R")
print("=> no instanton of the PH's gauge candidates produces a Q- and M-conserving psi^6.")
# (2)+(3) rates
hbar, MPl, Lm = 6.582e-25, 1.22089e19, 1.2609e12
G = lambda m, M, d: m**(2*d - 7) / M**(2*d - 8)      # dimension-d operator, decay of mass m
print(f"psi^6 (d=9) from gravity at M_Pl, heavy state m_X = Lambda_meta: Gamma/m_X = {G(Lm, MPl, 9)/Lm:.1e} (useless for cogenesis)")
for BR in [1e-2, 1e-5]:
    print(f"cogenesis needs BR(psi^6) >~ {BR:g}: psi^6 scale <~ {Lm*BR**(-0.1):.2e} GeV (vs nucleon bound >~ 2.7e6 GeV)")
for m, lab in [(2.5, "window A, m ~ 2.5 GeV"), (2*Lm/35, "window B, m = 7.2e10 GeV")]:
    for d in (6, 7, 8):
        for M, Ml in [(Lm, "Lambda_meta"), (MPl, "M_Pl")]:
            tau = hbar / G(m, M, d)
            flag = "OK" if tau > 1e26 else "EXCLUDED"
            print(f"  {lab}: M-violating d={d} at {Ml:11s}: tau = {tau:.1e} s  [{flag}, need > 1e26 s]")
