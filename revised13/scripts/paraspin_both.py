"""H-paraspin re-postulated on both sectors (L.27 draft).

Paraspin doublets on the left-handed components of both sectors, with sector hypercharges chosen so that
  LLL doublet = leptons (0, -1)  ->  D_L = (+1/3, -2/3),
  LLR doublet = quarks  (2/3, -1/3)  ->  D_R = (+1, 0).
Ordinary colour: L psions colour singlets, R psions colour triplets (rishon-like), so LLL is colourless and LLR a
colour triplet. Then: (1) charges of all three-psion doublets/quartets; (2) 't Hooft budget for SU(2)_pi^2 x N_L and
SU(2)_pi^2 x N_R against one Standard-Model family.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr

centre = {"L": F(1, 3) - F(1, 2), "R": F(1) - F(1, 2)}   # Y of D_L, D_R
def multiplets(n):
    out = {F(0): 1}
    for _ in range(n):
        new = {}
        for S, m in out.items():
            for s in (S - F(1, 2), S + F(1, 2)):
                if s >= 0: new[s] = new.get(s, 0) + m
        out = new
    return sorted(out)

print("three-psion paraspin multiplets (all constituents are doublets):")
for combo in cwr("LR", 3):
    Y = sum(centre[c] for c in combo)
    col = {0: "1", 1: "3", 2: "3x3", 3: "3x3x3"}[combo.count("R")]
    for T in multiplets(3):
        Qs = [Y + T - k for k in range(int(2 * T) + 1)]
        print(f"  {''.join(combo)}  colour {col:6s} T={str(T):3s}  Q = {[str(q) for q in Qs]}")

# 't Hooft budget: SU(2)^2 x N_X = sum over left-handed doublets of N_X * (colour dim) * 1/2, meta-colour multiplicity 3
uv_NL = 3 * 1 * F(1, 2)          # D_L: colour singlet
uv_NR = 3 * 3 * F(1, 2)          # D_R: colour triplet
fam_NL = 3 * 1 * F(1, 2) + 2 * 3 * F(1, 2)    # lepton doublet (N_L = 3) + quark doublet (N_L = 2, 3 colours)
fam_NR = 0 + 1 * 3 * F(1, 2)                  # quark doublet (N_R = 1, 3 colours)
print(f"\nSU(2)^2 N_L: UV = {uv_NL}, one SM family = {fam_NL}  (lepton doublet alone = {F(3,2)})")
print(f"SU(2)^2 N_R: UV = {uv_NR}, one SM family = {fam_NR}")
print("-> the lepton doublet exhausts the N_L budget; a massless quark doublet would need", fam_NL - uv_NL, "more")

# ---- systematic scan: sector hypercharges and ordinary-colour placement ----
# A Standard-Model family needs a colourless doublet with Q = (0, -1) and a colour-triplet doublet with Q = (2/3, -1/3),
# and the SU(2)^2 x {N_L, N_R, Y} 't Hooft coefficients of the UV doublets must equal those of exactly
# {lepton doublet + quark doublet x 3 colours}.
import itertools
reps = {"1": (1, 0), "3": (3, 1), "3b": (3, -1)}     # (dim, triality)
def colour_has_triplet(trial_list, want):            # triality bookkeeping: 3 x 3 x 3bar etc.
    return sum(trial_list) % 3 == want % 3
grid = [F(k, 6) for k in range(-9, 10)]
sols = []
for yL, yR in itertools.product(grid, grid):
    for cL, cR in itertools.product(reps, reps):
        dL, tL = reps[cL]; dR, tR = reps[cR]
        lep, qrk = None, None
        for combo in cwr("LR", 3):
            nL, nR = combo.count("L"), combo.count("R")
            Y = nL * yL + nR * yR
            tri = (nL * tL + nR * tR) % 3
            if (Y + F(1, 2), Y - F(1, 2)) == (F(0), F(-1)) and tri == 0:
                lep = (nL, nR)
            if (Y + F(1, 2), Y - F(1, 2)) == (F(2, 3), F(-1, 3)) and tri != 0 and (dL > 1 or dR > 1):
                qrk = (nL, nR)
        if not (lep and qrk): continue
        uvNL, uvNR, uvY = 3 * dL * F(1, 2), 3 * dR * F(1, 2), 3 * F(1, 2) * (dL * yL + dR * yR)
        fNL = (lep[0] + 3 * qrk[0]) * F(1, 2); fNR = (lep[1] + 3 * qrk[1]) * F(1, 2)
        fY = (F(-1, 2) + 3 * F(1, 6)) * F(1, 2)
        sols.append((yL, yR, cL, cR, lep, qrk, uvNL == fNL and uvNR == fNR and uvY == fY))
print(f"\nscan: {len(sols)} assignments give a lepton doublet and a quark doublet; "
      f"anomaly-matched by exactly one family: {sum(1 for s in sols if s[-1])}")
for s in sols[:12]:
    print("  yL={} yR={} colour L={} R={} lepton {} quark {} matched={}".format(*[str(x) for x in s]))
