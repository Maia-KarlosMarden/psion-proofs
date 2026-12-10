"""P-K: provenance of K(xi) = 1.16335 (recovered from the author's June 2026 working sessions, not in the repository).
K(xi) = [K_0(xi) I_0(xi) / (K_{1/6}(xi) I_{1/6}(xi))]^{1/2}, xi = sqrt(pi/3)/6 = m_e/m_Z6 (m_Z6 = 6 sqrt(3/pi) m_e):
a 2D Gel'fand-Yaglom ratio for a winding-1/6 vortex of the Z6 condensate, l = 0 mode only.
The all-l sum recorded in the same session gave 1.13683; l = 0 was adopted because it matched better."""
import numpy as np
from scipy.special import kv, iv
xi = np.sqrt(np.pi/3)/6
K_l0 = np.sqrt(kv(0, xi)*iv(0, xi)/(kv(1/6, xi)*iv(1/6, xi)))
print(f"xi = {xi:.8f}, K_l0 = {K_l0:.6f}")
for lab, K in [("l = 0", K_l0), ("all l (recorded 1.13683)", 1.13683)]:
    me = 0.5089*np.sqrt(K/1.16335); inv = 1.1214e-123*(K/1.16335)**2
    print(f"{lab:26s} m_e = {me:.4f} MeV ({(me/0.51099895-1)*100:+.2f}%), rho G^2 = {inv:.4e} ({(inv/1.1320e-123-1)*100:+.2f}%)")
