"""Full s-wave three-psion spectrum with Pauli antisymmetry, classified by meta-spin.

Single-particle states: label k = 0..5 (L: 0,1,2; R: 3,4,5) x Dirac spin up/down (non-relativistic s-wave limit,
all three psions in the same orbital, so label x spin must be totally antisymmetric: 220 states).
J^a: spin-1 on L labels (m = k - 1), Sigma^a: spin-1 on R labels (m = k - 4); T = J + Sigma (SU(2)_meta diagonal);
M = T_z = sum(colour - 1); Q = (-N_L + 2 N_R + M)/3.
The contact term (psibar J psi)(psibar Sigma psi) of eq. (1) has no exchange part between L and R labels, so in the
s-wave its energy is proportional to <J_tot . Sigma_tot> = [T(T+1) - J(J+1) - Sigma(Sigma+1)]/2 (Lande rule); the
G_UV (psibar psi)^2 term gives the same energy to every Pauli-allowed pair and does not split the spectrum.
"""
import numpy as np, itertools
from fractions import Fraction as Fr
from collections import Counter, defaultdict

sp = [(k, s) for k in range(6) for s in range(2)]
idx = {st: i for i, st in enumerate(sp)}
n = 12
r2 = np.sqrt(2)
S1 = [np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / r2,
      np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / r2,
      np.diag([-1, 0, 1]).astype(complex)]
sh = [np.array([[0, 1], [1, 0]]) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.diag([.5, -.5])]


def one_body(L=None, R=None, spin=None):
    h = np.zeros((n, n), complex)
    for (k, s), i in idx.items():
        for (k2, s2), j in idx.items():
            v = 0
            if L is not None and k < 3 and k2 < 3 and s == s2: v += L[k, k2]
            if R is not None and k >= 3 and k2 >= 3 and s == s2: v += R[k - 3, k2 - 3]
            if spin is not None and k == k2: v += spin[s, s2]
            h[i, j] = v
    return h


basis = list(itertools.combinations(range(n), 3))
bidx = {b: i for i, b in enumerate(basis)}
B = len(basis)


def lift(h):
    H = np.zeros((B, B), complex)
    for bi, b in enumerate(basis):
        occ = list(b)
        for p in range(3):
            i = occ[p]
            for j in range(n):
                if h[j, i] == 0 or (j != i and j in occ): continue
                new = occ.copy(); new[p] = j
                perm = sorted(range(3), key=lambda t: new[t])
                H[bidx[tuple(sorted(new))], bi] += np.linalg.det(np.eye(3)[perm]) * h[j, i]
    return H


Jt = [lift(one_body(L=m)) for m in S1]
St = [lift(one_body(R=m)) for m in S1]
Dt = [lift(one_body(spin=m)) for m in sh]
NL = lift(one_body(L=np.eye(3))).real
J2 = sum(a @ a for a in Jt); S2 = sum(a @ a for a in St)
Tt = [Jt[i] + St[i] for i in range(3)]; T2 = sum(a @ a for a in Tt)
D2 = sum(a @ a for a in Dt); Mz = Tt[2]

A = sum(c * O for c, O in zip(np.random.default_rng(1).normal(size=6), [NL, J2, S2, T2, D2, Mz]))
w, V = np.linalg.eigh(A)
ev = lambda O, v: (v.conj() @ O @ v).real
q2j = lambda x: round((-1 + np.sqrt(1 + 4 * x)) / 2 * 2) / 2
recs = Counter()
for i in range(B):
    v = V[:, i]
    nl = round(ev(NL, v))
    recs[(nl, 3 - nl, q2j(ev(J2, v)), q2j(ev(S2, v)), q2j(ev(T2, v)), q2j(ev(D2, v)), round(ev(Mz, v)))] += 1
assert sum(recs.values()) == 220
mult = defaultdict(list)
for (nl, nr, J, S, T, D, m), c in recs.items():
    mult[(nl, nr, J, S, T, D)].append(m)
print("NL NR  J  Sig  T  S_Dirac  <J.Sig>   M:Q")
for key in sorted(mult):
    nl, nr, J, S, T, D = key
    js = (T * (T + 1) - J * (J + 1) - S * (S + 1)) / 2
    qs = " ".join(f"{m:+d}:{Fr(-nl + 2 * nr + m, 3)}" for m in sorted(set(mult[key])))
    tag = "  meta-singlet" if T == 0 else ""
    print(f"{nl}  {nr}   {J:g}   {S:g}   {T:g}   {D:g}     {js:+5.1f}   {qs}{tag}")
print("\nLLL with J = 3 (contains (2,2,2) and (0,0,0)):", any(k[0] == 3 and k[2] == 3 for k in mult), "-> Pauli-forbidden in s-wave")
print("RRR with Sigma = 3:", any(k[0] == 0 and k[3] == 3 for k in mult))
