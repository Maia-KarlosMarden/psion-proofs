"""Gap 3: can eps_psi = 25/169 be rebuilt as a two-body process under option A?
(1) The only charge- and M-conserving completion of the 2<->3 hop is the exchange (psibar3 psi2)(psibar2 psi3)
    (lr_hop_check.py). It maps |A:2, B:3> <-> |A:3, B:2>: N_L and N_R are unchanged, so the chirality asymmetry
    (N_L - N_R)/(N_L + N_R) of any state is conserved by eq. (1) plus exchange.
(2) As a two-level mixing, H = [[0, t], [t, dE]] gives sin^2(2 theta) = 4t^2/(dE^2 + 4t^2): 25/169 needs
    dE/t = 24/5, a free ratio (degenerate configurations give maximal mixing, 1).
(3) Only psi^6 changes N_L, N_R, always with dN_L : dN_R = 2 : 1, so the chirality content of generated matter is
    (dN_L - dN_R)/(dN_L + dN_R) = 1/3 exactly; the CP asymmetry is a separate quantity (epsilon_CP of psi^6)."""
from fractions import Fraction as F
import itertools, numpy as np
m = [(k % 3) - 1 for k in range(6)]; L = lambda k: k < 3
for occ in itertools.product(range(6), repeat=2):          # two psions in orbitals A, B
    a, b = occ
    if (a, b) == (2, 3):
        swapped = (3, 2)
        print("exchange |A2,B3> -> |A3,B2>: N_L before/after =", sum(L(k) for k in occ), sum(L(k) for k in swapped),
              "| M before/after =", sum(m[k] for k in occ), sum(m[k] for k in swapped))
for ratio in [0, 1, F(24, 5), 10]:
    t = 1.0; dE = float(ratio) * t
    print(f"dE/t = {ratio}: two-level eps = sin^2(2 theta) = {4*t*t/(dE*dE+4*t*t):.5f}" + ("  (= 25/169)" if ratio == F(24, 5) else ""))
print("25/169 =", 25/169, "| psi^6 chirality content of generated matter:", F(4 - 2, 4 + 2))
