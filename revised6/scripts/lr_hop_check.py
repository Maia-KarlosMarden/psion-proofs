"""Item (a): can the kink's L-R hop (k=2 <-> k=3, App. J.6.3) be written so that it conserves electric charge,
and does M (= sum of m = colour - 1, reading R2) survive?  Q_k = (k-2)/3."""
from fractions import Fraction as F
Q = [F(k - 2, 3) for k in range(6)]; m = [(k % 3) - 1 for k in range(6)]; L = lambda k: k < 3
print("single-particle hop 2->3: dQ =", Q[3] - Q[2], "(former table: dQ = 5/3) -> violates U(1)_Q in both tables")
print("charge-conserving four-fermion completions (psibar_3 psi_2)(psibar_a psi_b):")
for a in range(6):
    for b in range(6):
        if Q[3] - Q[2] + Q[a] - Q[b] == 0:
            dM = (m[3] - m[2]) + (m[a] - m[b]); dNL = (-1) + (L(a) - L(b))
            kind = "exchange (no occupation change)" if (a, b) == (2, 3) else ""
            cond = "condensate <psibar_a psi_b> carries Q = %s" % (Q[b] - Q[a])
            print(f"  a={a}, b={b}: dM={dM:+d}, dN_L={dNL:+d}, dI={(3-2+a-b)%6}  {kind}  [{cond}]")
# CF-CC style inter-composite exchange keeps N_L, N_R, M: e + p -> nu + n
ini, fin = (0, 1, 2, 0, 4, 5), (0, 1, 5, 0, 2, 4)
for name, t in [("e+p", ini), ("nu+n", fin)]:
    print(name, "N_L =", sum(L(k) for k in t), " M =", sum(m[k] for k in t), " Q =", sum(Q[k] for k in t))
