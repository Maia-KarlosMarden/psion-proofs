"""Gap 2: the PH has no cascade-level rule (repository: cascade_level_anchors.py; three anchors only), so the
masses of D_p, D_e cannot be derived yet. This maps the windows consistent with psi^6 co-genesis (§13.9):
Omega_DM/Omega_b = r (m_Dp + m_De)/m_p, r = BR(D_p D_e)/BR(baryonic pairs)."""
import math
Lm, b, mp, ratio = 1.2609e12, 325/1152, 0.93827, 5.364
m = lambda l: Lm * math.exp(-l / b)
print("cascade rungs: " + ", ".join(f"l={l}: {m(l):.3g} GeV" for l in range(6, 11)))
print("required r for (l_Dp, l_De) on integer rungs:")
for l1 in range(6, 11):
    print("  " + "  ".join(f"({l1},{l2}): r={ratio*mp/(m(l1)+m(l2)):.2g}" for l2 in range(l1, 11)))
mDM = 2 * Lm / 35; xiDM = (2/35) * 434.09
r_heavy = ratio * mp / (2 * mDM)
print(f"heavy window (Landau top, m = 2*Lambda/35 = {mDM:.3g} GeV each): r = {r_heavy:.2e}")
print(f"  compare (4pi/3) e^-xi_DM / 2 = {(4*math.pi/3)*math.exp(-xiDM)/2:.2e} (xi_DM = {xiDM:.2f}): "
      "the former direct route is this branching suppression")
print("light window, r ~ 1: m_Dp + m_De ~", f"{ratio*mp:.2f} GeV (between rungs 8 and 7)")
