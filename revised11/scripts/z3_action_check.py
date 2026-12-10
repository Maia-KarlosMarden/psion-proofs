"""Is the Z3 action of §6 (observable iff sum k = 0 mod 3, k = 0..5) the same as App. F.2's? And which
counting does Table 11 use? Checks Table 2 (8 observable triples, 3 neutral, 1 with Q=-1)."""
import itertools
from fractions import Fraction as F
w = [k % 3 for k in range(6)]                     # sum k mod 6 in {0,3}  <=>  sum k = 0 mod 3
print("§6 phases k mod 3:", w, "== App. F.2 phases (0,1,2,0,1,2):", w == [0, 1, 2, 0, 1, 2])
trip = list(itertools.combinations(range(6), 3))
obs = [t for t in trip if sum(t) % 3 == 0]
print("distinct-k triples:", len(trip), "; observable (Z3-invariant):", len(obs), obs)
# charge rule of Theorem 6.3: Q = nR - 1 with R: k >= 3
Q = {t: sum(k >= 3 for k in t) - 1 for t in obs}
print("Q values:", Q, "\n neutral:", [t for t in obs if Q[t] == 0], " Q=-1:", [t for t in obs if Q[t] == -1])
def count(N, maxmult):
    return sum(1 for m in itertools.combinations_with_replacement(range(6), N)
               if sum(m) % 3 == 0 and max(m.count(k) for k in set(m)) <= maxmult)
print("N : Molien (unbounded) | labels <=2 (12 states, s-wave) | distinct labels")
for N in range(1, 13):
    print(N, ":", count(N, N), "|", count(N, 2), "|", count(N, 1))
