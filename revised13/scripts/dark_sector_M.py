"""New dark sector of the PH: the extra exact charge M of eq. (1) in reading R2 (J on L, Sigma on R).
Conserved diagonal charges in R2: N_L, N_R, M (sum of m = colour - 1). With Q_k = (k-2)/3:
Q = (-N_L + 2 N_R + M)/3. All SM triples have M = 0; states with M != 0 form a separate superselection sector."""
import itertools
from fractions import Fraction as F
Q = [F(k - 2, 3) for k in range(6)]; m = [(k % 3) - 1 for k in range(6)]
obs = [t for t in itertools.combinations(range(6), 3) if sum(t) % 3 == 0]
print("M of SM triples:", {t: sum(m[k] for k in t) for t in obs})
for N in range(1, 7):
    rows = [(t, int(sum(Q[k] for k in t)), sum(m[k] for k in t)) for t in itertools.combinations_with_replacement(range(6), N)
            if sum(t) % 6 in (0, 3) and sum(Q[k] for k in t).denominator == 1 and sum(m[k] for k in t) != 0]
    print(f"N={N}: {len(rows)} integer-charge singlets with M!=0; neutral:", [(t, M) for t, q, M in rows if q == 0][:6])
