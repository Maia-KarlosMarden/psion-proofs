"""Search for a saddle with action S = 6 Ne/be in the corrected PH, and the alternative reading of e^{-S}.
(1) Candidate classical Euclidean solutions and their actions:
    - vortex (winding 1/6): absent (pi_1 = 0, L.16);
    - chiral domain wall: action sigma x Area -> infinite in infinite volume; tunnelling between the two degenerate
      vacua is volume-suppressed;
    - instanton of a gauge field with coupling g^2 = 2 pi^2/3 (if one existed): S_inst = 8 pi^2 |nu| / g^2 = 12 |nu|.
(2) Identity of the cascade: m_e = Lambda e^{-Ne/be}  =>  S = 6 Ne/be = 6 ln(Lambda/m_e), i.e. e^{-S} = (m_e/Lambda)^6.
    The factor 6 is then the mass dimension of a four-fermion operator (psibar psi)^2: rho = c6 <O_6>_IR / Lambda^2
    with <O_6>_IR ~ m_e^6, the power counting of a dimension-6 vacuum operator, not a tunnelling amplitude.
(3) What c6 would have to be, for a factorised condensate <psibar psi> = -(m^3/4 pi^2) l, l = ln(Lambda^2/m^2) + 1."""
import math
be, Ne = 325/1152, 10; S = 6*Ne/be; g2 = 2*math.pi**2/3
GN, me, Kme = 6.70883e-39, 0.51099895e-3, 1.173093
Lm = math.sqrt(Kme/GN)*math.exp(-S/(2*g2))
print(f"S = {S:.4f};  6 ln(Lambda/m_e) = {6*math.log(Lm/me):.4f}  (identity once K is fixed by m_e)")
print(f"instanton quantum 8 pi^2/g^2 = {8*math.pi**2/g2:.4f};  S / (8 pi^2/g^2) = {S/(8*math.pi**2/g2):.4f}  (not an integer)")
print(f"S/g^2 = {S/g2:.4f}; e^-S = {math.exp(-S):.4e} = (m_e/Lambda)^6 = {(me/Lm)**6:.4e}")
C_req = 2.26510e-3
l = math.log(Lm**2/me**2) + 1
for N, lab in [(1, "electron condensate (one Dirac field)"), (6, "six psion species")]:
    c6 = C_req * 16 * math.pi**4 / (N**2 * l**2)
    print(f"{lab}: rho = c6 N^2 l^2 m^6/(16 pi^4 Lambda^2) -> required c6 = {c6:.3e}  (l = {l:.2f})")
print("F17 check: rho ~ m_e^6/Lambda^2 with m_e, Lambda ~ G^-1/2  =>  rho ~ G^-2: d ln rho/d ln G =", -2)
