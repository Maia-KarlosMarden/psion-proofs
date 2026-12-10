"""Two-level (preon) test of H-paraspin: do three-psion composites contain one quark family? (L.26 draft)

Left-handed Weyl constituents (meta-colour 3): paraspin doublet D = (f1: +1/3, f2: -2/3) from the L sector, f3 (+2/3)
from the R sector. Conjugates of right-handed fields (meta-colour 3bar, paraspin singlets): -1/3, +2/3, -2/3.
Meta-colour singlets: three 3's or three 3bar's. A quark family needs a left-handed paraspin DOUBLET with
charges (+2/3, -1/3) [Q_L], plus singlets -2/3 [u^c] and +1/3 [d^c].
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr

def su2_content(n_doublets):
    # total paraspin from n spin-1/2 doublets (multiplicities ignored, Pauli handled loosely: s-wave colour-antisymmetric)
    from collections import Counter
    tot = Counter({F(0): 1})
    for _ in range(n_doublets):
        new = Counter()
        for S, m in tot.items():
            for s in (S - F(1, 2), S + F(1, 2)):
                if s >= 0: new[s] += m
        tot = new
    return sorted(tot)

Qp = {"D": F(-1, 3) + F(1, 6), "f3": F(2, 3)}        # hypercharge-like centre of D: Q = Y + T3 with Y_D = -1/6
found = []
print("meta-colour 3 x 3 x 3 (left-handed):")
for combo in cwr(["D", "f3"], 3):
    nD = combo.count("D"); Ycomb = sum(Qp[c] for c in combo)
    for T in su2_content(nD):
        Qs = [Ycomb + t for t in [T - k for k in range(int(2 * T) + 1)]]
        tag = "doublet" if T == F(1, 2) else ("singlet" if T == 0 else f"T={T}")
        print(f"  {'+'.join(combo):10s} {tag:8s} Q = {[str(q) for q in Qs]}")
        found.append((tag, tuple(Qs)))
print("meta-colour 3bar^3 (conjugates of right-handed, paraspin singlets):")
conj = [F(-1, 3), F(2, 3), F(-2, 3)]
sing = sorted({sum(c) for c in cwr(conj, 3)})
print("  charges:", [str(q) for q in sing])
quark_doublet = any(t == "doublet" and set(q) == {F(2, 3), F(-1, 3)} for t, q in found)
print("\nleft-handed paraspin doublet with Q = (+2/3, -1/3) present:", quark_doublet)
print("u^c (-2/3) singlet present:", F(-2, 3) in sing, "; d^c (+1/3) singlet present:",
      any(t == "singlet" and q == (F(1, 3),) for t, q in found) or F(1, 3) in sing)
