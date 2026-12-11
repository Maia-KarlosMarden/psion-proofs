"""T-latent: mean-field NJL condensation energy of the psion (N=6 Dirac states) vs the latent heat
required by xi* = 434 (PH §13.6). 3-momentum cutoff Lam = 1; G fixed by the gap equation at gap M."""
import numpy as np
from scipy.integrate import quad
def cond_energy(M, N=6):
    I1 = quad(lambda p: p**2/np.sqrt(p*p + M*M), 0, 1)[0]/(2*np.pi**2)
    I0 = quad(lambda p: p**2*(np.sqrt(p*p + M*M) - p), 0, 1)[0]/(2*np.pi**2)
    return -(N*M*M*I1 - 2*N*I0)          # Omega(0) - Omega(M*) > 0, in Lam^4
gs, xs = 106.75, 434.09
need = np.pi**2*gs/30                     # T_reh = Lam requires Delta V = rho_rad(Lam)
for M in [0.5, 1, 2, 3]:
    c = cond_energy(M); Treh = (30*c/(np.pi**2*gs))**0.25
    print(f"M/Lam={M}: c={c:.4f}, T_reh/Lam={Treh:.3f}, dilution at T_n=Lam/434: {(1/(xs*Treh))**3:.2e}, "
          f"xi_DM if T_reh/T_n=434: {(2/35)*xs/Treh:.0f}")
print(f"required c = {need:.1f}; dilution required = {xs**-3:.2e}; xi_DM in paper = {(2/35)*xs:.1f}")
