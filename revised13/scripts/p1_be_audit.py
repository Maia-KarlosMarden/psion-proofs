"""P1 audit: can gamma(O_e) = 1/b_e = 1152/325 come from the 2PI kernel of eq. (1)?

Required (repository docs/P2P12_SpectralProof.md, Lemma 1): Lambda d ln(lambda)/d Lambda = gamma(O_e) = 1/b_e over
Ne = 10 e-folds, so that ln(m_e/Lambda) = -Ne/b_e = -35.45.

One-loop Wilsonian estimate at the paper's fixed point G_UV Lambda^2 = g^2 = 2 pi^2/3, massless psions:
a contact vertex acting on a pair (psi_a psi_b, a != b) of O_e = psi_0 psi_1 psi_2 gives, from a momentum shell,
  delta O = (G Lambda^2 / 8 pi^2) * (2/4) * (gamma^mu x gamma_mu) * O * dl
(factor 2: cross term of (sum_a psibar_a psi_a)^2 for a != b; 1/4: angular average of k-slash x k-slash / k^4).
The J.Sigma term of eq. (1) couples an L bilinear to an R bilinear and does not act on the all-L operator (0,1,2).
"""
import numpy as np

s = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
I2, Z = np.eye(2), np.zeros((2, 2))
g = [np.block([[Z, -1j * si], [1j * si, Z]]) for si in s] + [np.block([[Z, I2], [I2, Z]])]
for a in range(4):
    for b in range(4):
        assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * np.eye(4))
P = sum(np.kron(m, m) for m in g)
vals, counts = np.unique(np.round(np.linalg.eigvals(P).real, 9), return_counts=True)
print("eigenvalues of gamma^mu x gamma_mu on two-spinor space:", dict(zip(vals, counts)))

gL2 = 2 * np.pi**2 / 3
pref = gL2 / (8 * np.pi**2)
g_pair_max = pref * 0.5 * np.abs(vals).max()
g_Oe_max = 3 * g_pair_max
target = 1152 / 325
print(f"G Lambda^2 / 8 pi^2 = {pref:.4f};  max |gamma_pair| = {g_pair_max:.4f};  max |gamma(O_e)| (3 pairs) = {g_Oe_max:.4f}")
print(f"required 1/b_e = {target:.4f};  shortfall factor = {target / g_Oe_max:.2f}")
need = target / (3 * 0.5 * np.abs(vals).max()) * 8 * np.pi**2
print(f"coupling needed at one loop: G Lambda^2 = {need:.1f} = {need / gL2:.1f} x the fixed point; "
      f"{need / (2 * np.pi**2 / 6):.1f} x G_c = 2 pi^2/N (N = 6)")
print(f"exponent needed: Ne/b_e = {10 * target:.2f};  one-loop maximum over 10 e-folds: {10 * g_Oe_max:.2f}")

# structural: the closed forms in j used for b_e (P2P12A_Calculation.md)
j = 5 / 2
b0 = (4 * j + 3) / (2 * j + 1)
Znp = 2**(2 * j) / (2 * j)**2
be = b0 / (Znp * (2 * j + 1))
print(f"\nclosed forms in j = 5/2: b0 = {b0:.4f} (13/6), Z_NP = {Znp:.4f} (32/25), b_e = {be:.6f} (325/1152 = {325/1152:.6f})")
print("these assume a j = 5/2 multiplet; under reading R2 (J spin-1 on L, Sigma spin-1 on R) the labels are 3 + 3")
