"""'t Hooft anomaly matching for eq. (1): can a symmetry force a light composite fermion (electron)?

Dirac reading (adopted): each label k = 0..5 is a Dirac psion = one left-handed + one right-handed Weyl fermion with the
same charges. Every continuous symmetry of eq. (1) (U(1)_L, U(1)_R, U(1)_M, U(1)_Q, diagonal SU(2)_meta) is vector-like,
so all its 't Hooft anomalies vanish identically and matching imposes no massless composite.
Chiral reading (rejected here): if L labels were left-handed and R labels right-handed Weyl fields, U(1)_Q would be chiral;
its cubic and mixed-gravitational anomalies are computed below.
"""
from fractions import Fraction as F

Q = [F(k - 2, 3) for k in range(6)]
NL = [1, 1, 1, 0, 0, 0]; NR = [0, 0, 0, 1, 1, 1]; M = [k % 3 - 1 for k in range(6)]
charges = {"Q": Q, "N_L": NL, "N_R": NR, "M": M}

print("Dirac reading: anomaly = sum_left X^3 - sum_right X^3 over Weyl components")
for name, X in charges.items():
    a3 = sum(F(x)**3 for x in X) - sum(F(x)**3 for x in X)
    a1 = sum(F(x) for x in X) - sum(F(x) for x in X)
    print(f"  U(1)_{name}: cubic = {a3}, gravitational = {a1}")
print("  -> all zero: no anomaly to match, no massless composite fermion required")

print("\nChiral reading (L labels left-handed, R labels right-handed):")
left, right = range(3), range(3, 6)
for name, X in charges.items():
    a3 = sum(F(X[k])**3 for k in left) - sum(F(X[k])**3 for k in right)
    a1 = sum(F(X[k]) for k in left) - sum(F(X[k]) for k in right)
    print(f"  U(1)_{name}: cubic = {a3}, gravitational = {a1}")
print("  -> U(1)_Q is anomalous (cubic -5/3, gravitational -3): a photon cannot couple consistently; reading excluded")
