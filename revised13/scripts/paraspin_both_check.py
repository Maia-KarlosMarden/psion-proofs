"""Full 't Hooft check of the matched assignment found by paraspin_both.py (L.27 draft).

Assignment: ordinary colour on the L-sector psions (3), R-sector psions colourless;
left-handed paraspin doublets D_L = (+1/3, -2/3) [Y = -1/6], D_R = (+1, 0) [Y = +1/2];
right-handed partners are paraspin singlets with the same charges (U(1)_Q vector-like). Meta-colour multiplicity 3.
IR: one Standard-Model family as meta-colour-singlet composites:
  l = LLL doublet (0,-1), e^c, nu^c from right-handed LLL;  q = LLR doublet (2/3,-1/3) in colour 3bar,
  u^c, d^c from right-handed LLR (colour 3).
Fields are left-handed Weyl: (mult, su2 dim, colour: 1/3/3b, Y, N_L, N_R).
"""
from fractions import Fraction as F

def anomalies(fields):
    A = {}
    add = lambda k, v: A.__setitem__(k, A.get(k, 0) + v)
    cd = {"1": (1, 0, 0), "3": (3, F(1, 2), 1), "3b": (3, F(1, 2), -1)}   # dim, Dynkin T, cubic A
    for m, d2, c, Y, NL, NR in fields:
        dc, Tc, Ac = cd[c]
        T2 = F(1, 2) if d2 == 2 else 0
        n = m * d2 * dc
        for name, X in (("Y", Y), ("NL", NL), ("NR", NR)):
            add(f"SU2^2 {name}", m * dc * T2 * X)
            add(f"SU3^2 {name}", m * d2 * Tc * X)
            add(f"{name}^3", n * X**3)
            add(f"grav {name}", n * X)
        for a, b in (("Y", "NL"), ("Y", "NR"), ("NL", "NR")):
            Xa = {"Y": Y, "NL": NL, "NR": NR}
            add(f"{a}^2 {b}", n * Xa[a]**2 * Xa[b]); add(f"{a} {b}^2", n * Xa[a] * Xa[b]**2)
        add("SU3^3", m * d2 * Ac)
        add("Witten (doublets x colour) mod 2", m * dc * (1 if d2 == 2 else 0))
    A["Witten (doublets x colour) mod 2"] %= 2
    return A

UV = []
for meta in range(3):
    UV += [(1, 2, "3", F(-1, 6), 1, 0),                                   # D_L
           (1, 1, "3b", -F(1, 3), -1, 0), (1, 1, "3b", F(2, 3), -1, 0),  # conj of right-handed L (Q = 1/3, -2/3)
           (1, 2, "1", F(1, 2), 0, 1),                                    # D_R
           (1, 1, "1", F(-1), 0, -1), (1, 1, "1", F(0), 0, -1)]          # conj of right-handed R (Q = 1, 0)
IR = [(1, 2, "1", F(-1, 2), 3, 0), (1, 1, "1", F(1), -3, 0), (1, 1, "1", F(0), -3, 0),
      (1, 2, "3b", F(1, 6), 2, 1), (1, 1, "3", F(-2, 3), -2, -1), (1, 1, "3", F(1, 3), -2, -1)]
a, b = anomalies(UV), anomalies(IR)
allok = True
for k in sorted(set(a) | set(b)):
    ok = a.get(k, 0) == b.get(k, 0); allok &= ok
    print(f"  {k:34s} UV {str(a.get(k, 0)):>7}  IR {str(b.get(k, 0)):>7}  {'ok' if ok else 'MISMATCH'}")
print("all matched:", allok)
