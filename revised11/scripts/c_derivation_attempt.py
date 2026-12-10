"""Attempt to derive C in rho_L = C Lambda_meta^4 e^{-S} (corrected theory, revised5).
(1) Required C once K is fixed by m_e (L.17).
(2) Candidate saddles: (a) chiral-wall dilute gas: prefactor ~ (S_w/2pi)^{n_zm/2} x (det ratio)^{-1/2}, with the
    det ratio scheme-dependent by the cocycle e^{2.17433}; (b) tunnelling between the two degenerate chiral vacua is
    suppressed by e^{-sigma x Area} -> 0 in infinite volume, so it shifts no vacuum energy.
(3) The closed form Nc/(27 pi^4) vs the required value."""
import math
GN, me_obs, Lm0, K0, Kme = 6.70883e-39, 0.51099895e-3, 1.2609e12, 1.16335, 1.173093
be, Ne = 325/1152, 10; S = 6*Ne/be; g2 = 2*math.pi**2/3
Lm = math.sqrt(Kme/GN)*math.exp(-S/(2*g2))
rho_obs = 2.515e-47
C_req = rho_obs/(Lm**4*math.exp(-S)); C_pap = 6/(27*math.pi**4)
print(f"Lambda_meta (K from m_e) = {Lm:.4e} GeV; e^-S = {math.exp(-S):.4e}")
print(f"C required = {C_req:.5e};  Nc/(27 pi^4) = {C_pap:.5e}  ({(C_pap/C_req-1)*100:+.2f}%)")
print(f"identity check: rho = C m_e^6/Lambda^2 -> C_req = {rho_obs*Lm**2/me_obs**6:.5e}")
for nzm in (1, 4):
    for lab, det in [("GY", 1/48), ("KM", math.exp(3/(2*math.pi)))]:
        pref = (S/(2*math.pi))**(nzm/2) * det**-0.5
        print(f"wall dilute gas, {nzm} zero mode(s), {lab}: prefactor ~ {pref:.3g}  (vs C_req {C_req:.3g}: ratio {pref/C_req:.3g})")
print("scheme spread of any wall prefactor: factor", f"{math.exp(2.17433):.2f}")
