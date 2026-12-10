"""H-paraspin: 't Hooft anomaly matching for composite leptons (L.25 draft).

UV (per colour of a confining SU(3) on k mod 3; colour-blind charge Q' = -1/3 for L-sector psions, +2/3 for R-sector):
  * L-sector psions: left-handed paraspin doublet with Y = Q' + 1/6 = -1/6; right-handed singlets with Q = +1/3, -2/3.
  * R-sector psions: Dirac (vector-like), paraspin singlets -> cancel in every anomaly.
All fields written as left-handed Weyl (right-handed -> charge conjugates).  B = psion number.
Variant "both": paraspin on the left-handed components of both sectors.
IR candidates: colour-singlet three-psion composites, also written as left-handed Weyl.
"""
from fractions import Fraction as F
from itertools import product

def anomalies(fields):
    # fields: list of (mult, dim_SU2 (1 or 2), Y, B, NL, NR)
    A = {}
    def add(k, v): A[k] = A.get(k, 0) + v
    for m, d, Y, B, NL, NR in fields:
        T = F(1, 2) if d == 2 else 0
        for name, X in (("Y", Y), ("B", B), ("NL", NL), ("NR", NR)):
            add(f"SU2^2 {name}", m * T * X)
            add(f"{name}^3", m * d * X**3)
            add(f"grav {name}", m * d * X)
        add("B^2 Y", m * d * B * B * Y); add("B Y^2", m * d * B * Y * Y)
        add("NL^2 Y", m * d * NL * NL * Y); add("NL Y^2", m * d * NL * Y * Y)
        add("Witten #doublets mod 2", m * (1 if d == 2 else 0))
    A["Witten #doublets mod 2"] %= 2
    return A

y = F(1, 6)
# ---- UV, paraspin on L-sector only ----
UV = []
for c in range(3):
    UV += [(1, 2, F(-1, 3) + y, 1, 1, 0),                  # left doublet, L-sector
           (1, 1, -F(1, 3), -1, -1, 0), (1, 1, F(2, 3), -1, -1, 0),   # conj of right singlets Q=+1/3, -2/3
           (1, 1, F(2, 3), 1, 0, 1), (1, 1, -F(2, 3), -1, 0, -1)]     # R-sector Dirac pair
# ---- IR: one lepton family as composites of three L-sector psions ----
IR = [(1, 2, F(-1, 2), 3, 3, 0),     # (nu, e)_L
      (1, 1, F(1), -3, -3, 0),       # e_R  (conjugate, Q = -1)
      (1, 1, F(0), -3, -3, 0)]       # nu_R (conjugate, Q = 0)
a_uv, a_ir = anomalies(UV), anomalies(IR)
print("Paraspin on L-sector only:  anomaly   UV   IR   match")
ok = True
for k in sorted(set(a_uv) | set(a_ir)):
    u, i = a_uv.get(k, 0), a_ir.get(k, 0); ok &= (u == i)
    print(f"  {k:24s} {str(u):>6} {str(i):>6}   {'yes' if u == i else 'NO'}")
print("  all matched:", ok)

# composite charges check
print("\nLLL doublet charges Q = -1 + 3y + T3:", [str(-1 + 3 * y + t) for t in (F(1, 2), F(-1, 2))])
print("right-handed L-sector triples (one per colour, each Q in {+1/3, -2/3}): totals",
      sorted({str(sum(p)) for p in product((F(1, 3), F(-2, 3)), repeat=3)}))

# ---- variant: paraspin on both sectors: SU2^2 X coefficients that massless doublets must reproduce ----
UV2 = []
for c in range(3):
    UV2 += [(1, 2, F(-1, 3) + y, 1, 1, 0), (1, 2, F(2, 3) + y, 1, 0, 1)]
a2 = anomalies(UV2)
print("\nParaspin on both sectors: SU2^2 B =", a2["SU2^2 B"], " SU2^2 NL =", a2["SU2^2 NL"], " SU2^2 NR =", a2["SU2^2 NR"])
print("  -> massless doublets must carry net (N_L, N_R) = (3, 3); with (nu,e) [N_L = 3] the rest needs N_R = 3,")
print("     i.e. a doublet with Q = 2 + 3y +- 1/2 =", [str(2 + 3 * y + t) for t in (F(1, 2), F(-1, 2))])
