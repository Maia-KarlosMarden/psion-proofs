"""Audit of App. F.2: Molien series of Z3 on C^6 (two copies of the regular representation, phases 0,1,2,0,1,2).
Bosonic (symmetric-algebra) invariant counts vs fermionic (exterior-algebra) counts, and the two '20's."""
import itertools, math
w = [0, 1, 2, 0, 1, 2]
def inv(N, bosonic=True):
    it = itertools.combinations_with_replacement(range(6), N) if bosonic else itertools.combinations(range(6), N)
    return sum(1 for m in it if sum(w[i] for i in m) % 3 == 0)
bos = [inv(N) for N in range(1, 21)]
print("bosonic Z3 invariants N=1..12:", bos[:12], " sum N=1..20:", sum(bos))
assert bos[:10] == [2, 7, 20, 42, 84, 156, 264, 429, 670, 1001] and bos[11] == 2066 and sum(bos) == 76761
print("fermionic Z3 invariants N=0..6:", [inv(N, False) for N in range(7)])
print("all antisymmetric triples C(6,3) =", math.comb(6, 3), "; of which Z3-invariant:", inv(3, False))
print("with Z2 = (-1)^N also imposed, odd N vanish:", [inv(N) if N % 2 == 0 else 0 for N in range(1, 7)])
