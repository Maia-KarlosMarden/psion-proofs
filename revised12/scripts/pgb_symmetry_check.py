"""P-SIDM, step 0: what symmetry is the 3 MeV 'Z6 pseudo-Goldstone' the Goldstone of?
With the conserved charges Q_k = (k-2)/3, the label phase omega^k (omega = e^{2 pi i/6}) that defines the Z6 index
I = sum k mod 6 satisfies k = 3Q + 2 per psion, hence I = 3Q + 2N (mod 6) for any composite: the Z6 is the element
exp(i pi Q) exp(2 pi i N/3) of U(1)_Q x U(1)_N. A condensate that leaves Q and N unbroken leaves it unbroken."""
import itertools
from fractions import Fraction as F
Q = [F(k - 2, 3) for k in range(6)]
ok = True
for N in range(1, 7):
    for t in itertools.combinations_with_replacement(range(6), N):
        q = sum(Q[k] for k in t)
        if q.denominator == 1 and (sum(t) - (3*q + 2*N)) % 6 != 0: ok = False
print("I = 3Q + 2N (mod 6) for every integer-charge state with N <= 6:", ok)
print("observability rule I in {0,3}  <=>  N = 0 mod 3 (for integer Q):",
      all(((3*sum(Q[k] for k in t) + 2*len(t)) % 6 in (0, 3)) == (len(t) % 3 == 0)
          for N in range(1, 7) for t in itertools.combinations_with_replacement(range(6), N)
          if sum(Q[k] for k in t).denominator == 1))
# label shift k -> k+1 (the map relating the paper's six vacua) changes each psion's charge by 1/3 (k=5 -> 0: by -5/3)
print("label shift k->k+1 changes Q per psion by:", [str(Q[(k+1) % 6] - Q[k]) for k in range(6)], "-> not a symmetry of exact U(1)_Q")
# Goldberger-Treiman-size coupling g ~ m/f with f_pi = 0.4994 MeV
f = 0.4994e-3
for m, lab in [(0.938, "nucleon"), (0.511e-3, "electron"), (2.5, "dark baryon (window A)")]:
    g = m / f; print(f"{lab:24s}: g ~ m/f = {g:.3g}, alpha = g^2/4pi = {g*g/12.566:.3g}")
print("SIDM target alpha ~ 1e-4 -> g ~", f"{(1e-4*12.566)**0.5:.3g}", "for the dark baryons")
