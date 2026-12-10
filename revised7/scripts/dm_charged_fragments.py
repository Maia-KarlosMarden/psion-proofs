"""Stricter DM fragmentation test: the repo criterion only checks neutral fragments. A neutral state can also
fragment into two charged singlets (Q, -Q), e.g. an e- -like plus a p-like composite. Here a fragment is any
proper sub-multiset s with I(s) in {0,3} and integer charge; the complement then also qualifies."""
import itertools
from fractions import Fraction as F
from itertools import product
def run(Q, label, Nmax=27):
    def singlet(c, need_neutral):
        q = sum(Q[i]*c[i] for i in range(6)); I = sum(i*c[i] for i in range(6)) % 6
        return I in (0, 3) and (q == 0 if need_neutral else q.denominator == 1)
    res = {}
    for N in range(4, Nmax+1):
        n = 0
        for m in itertools.combinations_with_replacement(range(6), N):
            c = [m.count(i) for i in range(6)]
            if not singlet(c, True): continue
            if not any(0 < sum(s) < N and singlet(s, False) for s in product(*[range(x+1) for x in c])): n += 1
        if n: res[N] = n
    print(f"{label}: stable against neutral AND charged two-body fragmentation (4<=N<={Nmax}): {res}")
run([F(1,9),F(-5,9),F(-5,9),F(10,9),F(4,9),F(4,9)], "former charges")
run([F(k-2,3) for k in range(6)], "conserved charges", 18)
