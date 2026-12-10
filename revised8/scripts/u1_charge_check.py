"""Item A of the QED-matching programme: does the electric charge Q of Table 1 commute with the
(psibar J psi)(psibar Sigma psi) interaction of eq. (1)? Two readings of J, Sigma; conserved diagonal charges;
a charge assignment that is conserved and reproduces every observable three-body charge (Q = nR - 1)."""
import numpy as np, itertools
Q1 = np.array([1, -5, -5, 10, 4, 4])/9                                   # Table 1
def spin(j):
    m = np.arange(-j, j+1); d = len(m); Jp = np.zeros((d, d))
    for i in range(d-1): Jp[i+1, i] = np.sqrt(j*(j+1) - m[i]*(m[i]+1))
    return [(Jp+Jp.T)/2, (Jp-Jp.T)/2j, np.diag(m).astype(complex)]
def embed(M, idx):
    A = np.zeros((6, 6), complex); A[np.ix_(idx, idx)] = M; return A
R = {"R1 (spin-5/2 on all labels)": (spin(2.5), spin(2.5)),
     "R2 (spin-1 on L, spin-1 on R)": ([embed(M, [0, 1, 2]) for M in spin(1)], [embed(M, [3, 4, 5]) for M in spin(1)])}
def terms(A, B):
    return [(i, j, k, l) for i, j, k, l in itertools.product(range(6), repeat=4)
            if abs(sum(A[a][i, j]*B[a][k, l] for a in range(3))) > 1e-12]
def violating(T, Q): return [t for t in T if abs(Q[t[0]]+Q[t[2]]-Q[t[1]]-Q[t[3]]) > 1e-12]
Qnew = (np.arange(6) - 2)/3                                                 # (k-2)/3 = (mJ + 1/2)/3
Qquark = np.array([-1, -1, -1, 2, 2, 2])/3
for name, (A, B) in R.items():
    T = terms(A, B)
    print(f"{name}: {len(T)} terms; violate Q(Table 1): {len(violating(T, Q1))}; "
          f"violate (k-2)/3: {len(violating(T, Qnew))}; violate (-1/3, 2/3): {len(violating(T, Qquark))}")
    print("   e.g. Table-1 violation:", violating(T, Q1)[:2])
obs = [t for t in itertools.combinations(range(6), 3) if sum(t) % 3 == 0]
for lab, Q in [("Table 1", Q1), ("(k-2)/3", Qnew), ("(-1/3,2/3)", Qquark)]:
    print(f"{lab:11s} observable triple charges:", [round(sum(Q[list(t)]), 6) for t in obs])
# example of a tree-level Q-violating rearrangement with Table 1 (reading R2): proton (0,4,5) -> (1,4,4)
print("proton (0,4,5): Q =", round(sum(Q1[[0, 4, 5]]), 4), "-> (1,4,4): Q =", round(sum(Q1[[1, 4, 4]]), 4),
      "; I =", (1+4+4) % 6, "(observable sector)")
