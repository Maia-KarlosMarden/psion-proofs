"""DM recount after the charge correction (PH App. L.8). The paper's 39-state census (proofs/P_dark_matter.py)
is not reproducible from the text; this script (1) compares neutral Z6 singlets under the former and the
conserved charges, (2) tests irreducibility (no neutral-singlet sub-multiset), (3) decomposes the ground DM state."""
import itertools
from fractions import Fraction as F
from itertools import product
Qold = [F(1, 9), F(-5, 9), F(-5, 9), F(10, 9), F(4, 9), F(4, 9)]
Qnew = [F(k - 2, 3) for k in range(6)]
def neutral(N, Q):
    return {m for m in itertools.combinations_with_replacement(range(6), N)
            if sum(m) % 6 == 0 and sum(Q[k] for k in m) == 0}
for N in [3, 6, 9, 12]:
    o, n = neutral(N, Qold), neutral(N, Qnew)
    print(f"N={N}: neutral Z6 singlets  former={len(o)}  conserved={len(n)}  common={len(o & n)}")
for m in [(0, 0, 1, 1, 2, 2, 3, 4, 5), (0, 0, 0, 0, 0, 0, 1, 1, 4), (0, 0, 0, 0, 0, 1, 1, 1, 3)]:
    print(m, "Q former =", sum(Qold[k] for k in m), " Q conserved =", sum(Qnew[k] for k in m))
def irreducible_counts(ok, Nmax, step=1):
    out = {}
    for N in range(step, Nmax + 1, step):
        c_ = 0
        for m in itertools.combinations_with_replacement(range(6), N):
            c = [m.count(i) for i in range(6)]
            if ok(c) and not any(0 < sum(s) < N and ok(s) for s in product(*[range(x + 1) for x in c])):
                c_ += 1
        if c_: out[N] = c_
    return out
okQ = lambda Q: (lambda c: sum(c) > 0 and sum(i*c[i] for i in range(6)) % 6 == 0 and sum(Q[i]*c[i] for i in range(6)) == 0)
print("irreducible neutral singlets, former charges (N<=21):", irreducible_counts(okQ(Qold), 21))
okB = lambda c: (sum(c) > 0 and sum(i*c[i] for i in range(6)) % 6 == 0 and c[0]+c[3] == c[1]+c[4] == c[2]+c[5]
                 and 3*(c[3]+c[4]+c[5]) == sum(c))
print("irreducible colour-balanced neutral singlets (charge-independent, N<=30):", irreducible_counts(okB, 30, 3))
print("ground DM (0,0,1,1,2,2,3,4,5) = (1,2,3) + (0,2,4) + (0,1,5):",
      sorted((1, 2, 3) + (0, 2, 4) + (0, 1, 5)) == [0, 0, 1, 1, 2, 2, 3, 4, 5])
