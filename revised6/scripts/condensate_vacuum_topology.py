"""Does a winding-1/6 vortex exist in the corrected PH? Symmetries of eq. (1) acting on the condensate.
(1) U(1)_Q, U(1)_N, U(1)_M are diagonal phases psi_k -> e^{i a_k} psi_k; every bilinear psibar_k Gamma psi_k (no
    label change) is invariant, so the neutral diagonal condensate <psibar psi> breaks none of them: no phase to wind.
(2) Axial rotation psi -> exp(i alpha gamma5) psi maps S = psibar psi -> cos(2 alpha) S + i sin(2 alpha) P
    (P = psibar gamma5 psi). Both four-fermion terms of eq. (1) are products of non-gamma5 bilinears, hence invariant
    only if sin(2 alpha) = 0: U(1)_A is broken explicitly to Z4 on psi, i.e. Z2 (S -> -S) on the condensate.
(3) Vacuum manifold of <S>: two points {+v, -v}: pi_0 = Z2 (domain walls / kinks), pi_1 = 0 (no vortices of any winding)."""
import numpy as np
g0 = np.array([[1,0,0,0],[0,1,0,0],[0,0,-1,0],[0,0,0,-1]], complex)
sx, sy, sz = (np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.array([[1,0],[0,-1]]))
def gk(s): Z = np.zeros((4,4), complex); Z[:2,2:] = s; Z[2:,:2] = -s; return Z
g5 = 1j*g0@gk(sx)@gk(sy)@gk(sz)
rng = np.random.default_rng(1)
psi = rng.normal(size=4) + 1j*rng.normal(size=4)
bar = lambda p: p.conj()@g0
S = lambda p: bar(p)@p; P = lambda p: bar(p)@g5@p
from scipy.linalg import expm
inv = []
for a in np.linspace(0, 2*np.pi, 721)[:-1]:
    p2 = expm(1j*a*g5)@psi
    if abs(S(p2)**2 - S(psi)**2) < 1e-9 and abs(S(p2) + S(psi)) * abs(S(p2) - S(psi)) < 1e-9:
        inv.append(round(a/np.pi, 3))
print("alpha/pi leaving S^2 invariant (sampled):", sorted(set(inv)))
a = 0.3; p2 = expm(1j*a*g5)@psi
print("check S' = cos(2a) S + i sin(2a) P:", np.isclose(S(p2), np.cos(2*a)*S(psi) + 1j*np.sin(2*a)*P(psi)))
print("=> residual symmetry on the condensate: Z2 (S -> -S); vacua {+v,-v}; walls yes, vortices no.")
