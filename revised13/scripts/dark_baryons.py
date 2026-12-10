"""Item (b) under option A (U(1)_L x U(1)_R x U(1)_M exact, reading R2).
Sectors are labelled by the conserved (N_L, N_R, M). Checks: (1) every integer-charge singlet meson
psi_i psibar_j (I = i - j in {0,3}) has M = 0, so M cannot be shed into mesons; (2) at net psion number 3 each
(N_L, N_R, M) sector with M != 0 holds exactly one state (M = 0 sectors are not unique), so the neutral M != 0 states are the unique, hence stable,
occupants of their sectors, independently of any mass ordering."""
import itertools
from fractions import Fraction as F
from collections import defaultdict
Q = [F(k - 2, 3) for k in range(6)]; m = [(k % 3) - 1 for k in range(6)]; L = lambda k: k < 3
mes = [(i, j) for i in range(6) for j in range(6) if (i - j) % 6 in (0, 3)]
print("singlet mesons:", len(mes), "| integer Q:", all((Q[i]-Q[j]).denominator == 1 for i, j in mes),
      "| all M = 0:", all(m[i] - m[j] == 0 for i, j in mes))
sec = defaultdict(list)
for t in itertools.combinations_with_replacement(range(6), 3):
    if sum(t) % 6 in (0, 3) and sum(Q[k] for k in t).denominator == 1:
        sec[(sum(L(k) for k in t), sum(not L(k) for k in t), sum(m[k] for k in t))].append(t)
print("N=3 singlet sectors (N_L, N_R, M): states")
for key in sorted(sec):
    print(f"  {key}: {[(t, 'Q=%s' % sum(Q[k] for k in t)) for t in sec[key]]}")
for t in [(0, 3, 3), (2, 2, 2)]:
    print(t, "constituent charges:", [str(Q[k]) for k in t], "| labels repeated:", max(t.count(k) for k in t),
          "(>2 needs spatial excitation)")
