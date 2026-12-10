"""Gap 1: operators violating N_L, N_R while conserving Q, M (and Z6).
Theorem: dQ = dM = 0 and Q = (-N_L + 2 N_R + M)/3  =>  dN_L = 2 dN_R, dN = 3 dN_R; a Lagrangian term has an even
number of fermion fields => dN even => dN in 6Z. Minimal operator: six psion fields, dN = +-6, d(N_L, N_R) = +-(4, 2).
Here: enumerate the minimal operators psi^6 (label multisets with N_L = 4, N_R = 2, Q = 0, M = 0) and split each
into pairs of integer-charge N = 3 singlets, i.e. the pairs of composites the operator creates or destroys."""
import itertools
from fractions import Fraction as F
Q = [F(k - 2, 3) for k in range(6)]; m = [(k % 3) - 1 for k in range(6)]
for dNR in range(-3, 4):                         # general check of the theorem on small cases
    dN = 3 * dNR
    assert (dN % 2 == 0) == (dN % 6 == 0)
ops = [t for t in itertools.combinations_with_replacement(range(6), 6)
       if sum(k < 3 for k in t) == 4 and sum(Q[k] for k in t) == 0 and sum(m[k] for k in t) == 0
       and max(t.count(k) for k in t) <= 4]       # Pauli: 4 Dirac components per label
assert all(sum(t) % 6 == 0 for t in ops)          # Z6 automatic
print(f"minimal operators psi^6 (dim 9): {len(ops)}; Z6-invariant automatically")
singlet = lambda t: sum(t) % 6 in (0, 3) and sum(Q[k] for k in t).denominator == 1
name = {(0, 1, 2): "e", (0, 4, 5): "p", (0, 1, 5): "n/nu_tau", (0, 2, 4): "nu_mu", (1, 2, 3): "nu_e",
        (0, 3, 3): "D_p", (2, 2, 2): "D_e"}
pairs = set()
for t in ops:
    for a in itertools.combinations(range(6), 3):
        A = tuple(sorted(t[i] for i in a)); B = tuple(sorted(t[i] for i in range(6) if i not in a))
        if singlet(A) and singlet(B):
            pairs.add(tuple(sorted([A, B])))
print("pairs of N=3 singlets created/destroyed together (dN = 6):")
for A, B in sorted(pairs):
    lab = lambda X: name.get(X, str(X))
    print(f"  {lab(A):>9} + {lab(B):<9}  Q=({sum(Q[k] for k in A)},{sum(Q[k] for k in B)})  "
          f"M=({sum(m[k] for k in A)},{sum(m[k] for k in B)})")
# single-composite decay needs dN = 3: forbidden (odd)
print("single N=3 composite -> mesons requires dN = -3: odd, forbidden by Lorentz invariance")
# rate estimates for a dim-9 operator with scale Lambda_meta
Lm, hbar = 1.2609e12, 6.582e-25
for mass, lab in [(0.938, "nucleon-scale process"), (Lm, "decay of a heavy state at Lambda_meta")]:
    G = mass**11 / Lm**10
    print(f"{lab}: Gamma ~ m^11/Lambda^10 = {G:.1e} GeV -> tau ~ {hbar/G/3.156e7:.1e} yr")
print("nucleon-decay bound tau > 1e33 yr needs scale >", f"{(0.938**11 / (hbar/(1e33*3.156e7)))**0.1:.1e} GeV")
