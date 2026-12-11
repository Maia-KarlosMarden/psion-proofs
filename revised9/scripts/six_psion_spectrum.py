"""Six-psion s-wave spectrum with Pauli antisymmetry (C(12,6) = 924 states), classified by meta-spin.

Same single-particle space as meta_spin_spectrum.py (label k = 0..5 x Dirac spin, all psions in one s-wave orbital).
Energies compared for two meta-spin interactions:
  (i)  eq. (1) cross term only:      E_JS = <J_tot . Sigma_tot>
  (ii) full meta-colour Casimir:     E_C  = sum_{i<j} t_i . t_j = [T(T+1) - N*2]/2   (N spin-1 psions)
Thresholds: two three-psion meta-singlets have E_C = -3 each, total -6; a six-psion singlet has E_C = -6.
"""
import numpy as np, itertools
from fractions import Fraction as Fr
from collections import Counter, defaultdict

NP = 6
sp = [(k, s) for k in range(6) for s in range(2)]
n = 12
r2 = np.sqrt(2)
S1 = [np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / r2,
      np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / r2,
      np.diag([-1, 0, 1]).astype(complex)]
sh = [np.array([[0, 1], [1, 0]]) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.diag([.5, -.5])]


def one_body(L=None, R=None, spin=None):
    h = np.zeros((n, n), complex)
    for i, (k, s) in enumerate(sp):
        for j, (k2, s2) in enumerate(sp):
            v = 0
            if L is not None and k < 3 and k2 < 3 and s == s2: v += L[k, k2]
            if R is not None and k >= 3 and k2 >= 3 and s == s2: v += R[k - 3, k2 - 3]
            if spin is not None and k == k2: v += spin[s, s2]
            h[i, j] = v
    return h


basis = list(itertools.combinations(range(n), NP))
bidx = {b: i for i, b in enumerate(basis)}
B = len(basis)


def lift(h):
    H = np.zeros((B, B), complex)
    nz = [(j, i, h[j, i]) for i in range(n) for j in range(n) if h[j, i] != 0]
    for bi, b in enumerate(basis):
        occ = set(b)
        for (j, i, v) in nz:
            if i not in occ or (j != i and j in occ): continue
            if j == i:
                H[bi, bi] += v; continue
            # c_j^dag c_i sign: number of occupied orbitals strictly between
            lo, hi = sorted((i, j))
            sgn = (-1) ** sum(1 for o in occ if lo < o < hi)
            new = tuple(sorted((occ - {i}) | {j}))
            H[bidx[new], bi] += sgn * v
    return H


Jt = [lift(one_body(L=m)) for m in S1]
St = [lift(one_body(R=m)) for m in S1]
Dt = [lift(one_body(spin=m)) for m in sh]
NL = lift(one_body(L=np.eye(3))).real
J2 = sum(a @ a for a in Jt); S2 = sum(a @ a for a in St)
Tt = [Jt[i] + St[i] for i in range(3)]; T2 = sum(a @ a for a in Tt)
D2 = sum(a @ a for a in Dt); Mz = Tt[2]
for A_ in (J2, S2, T2, D2, Mz, NL):        # sanity: Hermitian and mutually commuting
    assert np.allclose(A_, A_.conj().T)
assert np.allclose(T2 @ D2, D2 @ T2) and np.allclose(J2 @ T2, T2 @ J2)

A = sum(c * O for c, O in zip(np.random.default_rng(7).normal(size=6), [NL, J2, S2, T2, D2, Mz]))
w, V = np.linalg.eigh(A)
ev = lambda O, v: (v.conj() @ O @ v).real
q2j = lambda x: round((-1 + np.sqrt(1 + 4 * x)) / 2 * 2) / 2
recs = Counter()
for i in range(B):
    v = V[:, i]
    nl = round(ev(NL, v))
    recs[(nl, NP - nl, q2j(ev(J2, v)), q2j(ev(S2, v)), q2j(ev(T2, v)), q2j(ev(D2, v)), round(ev(Mz, v)))] += 1
assert sum(recs.values()) == B
mult = defaultdict(Counter)
for (nl, nr, J, S, T, D, m), c in recs.items():
    mult[(nl, nr, J, S, T, D)][m] += c

print(f"{B} states, {len(mult)} (NL,NR,J,Sig,T,S) classes")
print("\nMeta-singlets (T = 0), all six-psion:")
print("NL NR  J Sig  S_Dirac  copies  Q    E_JS   E_C")
for key in sorted(mult):
    nl, nr, J, S, T, D = key
    if T != 0: continue
    copies = mult[key][0] // int(2 * D + 1)
    EJS = (T * (T + 1) - J * (J + 1) - S * (S + 1)) / 2
    EC = (T * (T + 1) - 2 * NP) / 2
    print(f"{nl}  {nr}   {J:g}  {S:g}    {D:g}       {copies}    {Fr(-nl + 2 * nr, 3)}   {EJS:+.1f}  {EC:+.1f}")

print("\nLowest E_JS classes per sector (all T):")
for nl in range(NP + 1):
    rows = [(((T*(T+1) - J*(J+1) - S*(S+1)) / 2), J, S, T, D) for (a, b, J, S, T, D) in mult if a == nl]
    if not rows: continue
    rows.sort()
    e, J, S, T, D = rows[0]
    print(f"  ({nl},{NP-nl}): min <J.Sig> = {e:+.1f} at J={J:g}, Sig={S:g}, T={T:g}, S_Dirac={D:g}")

print("\nThreshold comparison (full Casimir): six-psion singlet E_C = -6.0; two three-psion singlets = -3.0 + -3.0 = -6.0")
