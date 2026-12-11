"""Search for a colourless, spin-1/2, Q = -1 state in the s-wave psion spectrum (L.24).

(a) two-psion meta-singlets (spin-1 meta-spin is a real representation, so SO(3) singlets exist at N = 2);
(b) sectors with Q = -1 at M = 0 for N = 0 mod 3 (SU(3) singlets), and whether an s-wave can hold them
    (at most 6 L and 6 R single-particle states: 3 labels x 2 Dirac spins).
"""
import io, contextlib, os
from fractions import Fraction as Fr

here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "meta_spin_spectrum.py")).read()
src = (src.replace("basis = list(itertools.combinations(range(n), 3))", "basis = list(itertools.combinations(range(n), 2))")
          .replace("perm = sorted(range(3), key=lambda t: new[t])", "perm = sorted(range(2), key=lambda t: new[t])")
          .replace("np.linalg.det(np.eye(3)[perm])", "np.linalg.det(np.eye(2)[perm])")
          .replace("for p in range(3):", "for p in range(2):")
          .replace("assert sum(recs.values()) == 220", "")
          .replace("recs[(nl, 3 - nl,", "recs[(nl, 2 - nl,"))
g = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(src, g)
n2 = sum(g["recs"].values())
singlets2 = [(k, Fr(-k[0] + 2 * k[1], 3)) for k in sorted(g["mult"]) if k[4] == 0]
print(f"two-psion s-wave states: {n2}")
for k, q in singlets2:
    print(f"  meta-singlet (NL,NR)=({k[0]},{k[1]}) J={k[2]:g} Sig={k[3]:g} Dirac S={k[5]:g}  Q={q}")

print("\ncolourless (N = 0 mod 3) sectors with Q = -1 at M = 0:")
cands = []
for N in (3, 6, 9, 12):
    for NL in range(N + 1):
        NR = N - NL
        if Fr(-NL + 2 * NR, 3) == -1:
            cands.append((N, NL, NR, NL <= 6 and NR <= 6, N % 2 == 1))
            print(f"  N={N}: (NL,NR)=({NL},{NR})  s-wave allowed: {NL <= 6 and NR <= 6}  fermion: {N % 2 == 1}")
