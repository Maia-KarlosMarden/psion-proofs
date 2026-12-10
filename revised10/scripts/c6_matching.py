"""Next step for C: matching G_UV (psibar psi)^2 onto the electron-scale operator (ebar e)^2 and its vacuum value.
(1) Operator mapping by power counting: e ~ Z^(1/2) psi psi psi / Lambda^3, so (ebar e)^2 contains 12 psion fields
    while (psibar psi)^2 contains 4; the 8 extra fields close on the condensate, <psibar psi> ~ Lambda^3 each pair,
    i.e. at O(1) cost in units of Lambda: no extra power suppression; c6 = G_UV Lambda^2 x Z_e^2 x kappa.
    Z_e (bound-state normalisation, Bethe-Salpeter) and G_UV are not determined in the PH -> c6 cannot be computed.
(2) Scale dependence of the factorised matrix element: rho = c6 l^2 m^6/(16 pi^4 Lambda^2), l = ln(mu^2/m^2) + 1.
(3) Natural sizes of c6 versus the required value."""
import math
C_req, me = 2.26510e-3, 0.51099895e-3
GN, Kme, be, Ne = 6.70883e-39, 1.173093, 325/1152, 10
S = 6*Ne/be; g2 = 2*math.pi**2/3
Lm = math.sqrt(Kme/GN)*math.exp(-S/(2*g2))
for mu, lab in [(Lm, "mu = Lambda_meta"), (math.sqrt(Lm*me), "mu = sqrt(Lambda m_e)"), (me, "mu = m_e")]:
    l = math.log(mu**2/me**2) + 1
    print(f"{lab:22s}: l = {l:6.2f}  required c6 = {C_req*16*math.pi**4/l**2:.3g}")
nat = {"NDA strong coupling 16 pi^2": 16*math.pi**2, "tree, g^2 = 2 pi^2/3": g2,
       "one loop g^2/16pi^2": g2/(16*math.pi**2), "two loop g^2/(16pi^2)^2": g2/(16*math.pi**2)**2}
for k, v in nat.items():
    print(f"natural c6, {k:28s}: {v:.3g}")
print(f"orders of magnitude explained by e^-S alone: {S/math.log(10):.1f} of {-math.log10(2.515e-47/Lm**4):.1f}")
