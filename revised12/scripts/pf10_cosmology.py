"""P-F10: can a thermal radiation era exist at T ~ Lambda_meta if G_N there is the pre-condensation value?
Uses the paper's own relations: G_N = K Lam^-2 exp(-S/g^2) (broken phase), G(T>Lam) = 12 pi^2/(Nc Lam^2) (F10)."""
import numpy as np
Lm, MPl0, K, S, g2, Nc, gs = 1.2609e12, 1.22089e19, 1.16335, 212.677, 2*np.pi**2/3, 6, 106.75
c = 1.66*np.sqrt(gs)                                  # H = c T^2 / M_Pl (radiation era)
M_ind = Lm*np.sqrt(Nc/(12*np.pi**2))                  # Planck mass in the symmetric phase (F10)
print(f"exp(S/g^2) = {np.exp(S/g2):.3e};  M_Pl0/Lam = {MPl0/Lm:.3e};  G(sym)/G_obs = {(MPl0/M_ind)**2:.2e}")
print(f"symmetric phase: M_ind = {M_ind:.3e} GeV = {M_ind/Lm:.3f} Lam;  H/T at T=Lam = {c*Lm/M_ind:.0f}")
for alpha in [np.pi/6, 0.1, 0.03]:
    Gam = alpha**2                                    # thermalisation rate / T
    Mmin = c*Lm/Gam                                   # need H < Gamma at T = Lam
    frac = 1 - 2*np.log(MPl0/Mmin)/(S/g2)             # share of the condensate exponent S/g^2 that must survive
    print(f"alpha={alpha:.3f}: thermal bath at T=Lam needs M_Pl(T) > {Mmin:.2e} GeV "
          f"({Mmin/MPl0:.1e} of today's) -> exponent S(T)/S(0) >= {frac:.2f}")
print(f"broken phase, today's M_Pl: H/T at T=Lam = {c*Lm/MPl0:.1e} (thermal era fine)")
