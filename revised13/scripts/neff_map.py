"""delta_L -> mu_nu/T map, sphaleron constraint, and xi* supercooling requirements (PH §13.5-13.6)."""
import numpy as np
from scipy.special import zeta
from scipy.optimize import brentq
z3 = zeta(3)
eta_flav = lambda xi: (np.pi**2*xi + xi**3) / (12*z3)            # (n-nbar)/n_gamma, one flavour
dNeff = lambda xi: 3*(30/(7*np.pi**2)*xi**2 + 15/(7*np.pi**4)*xi**4)
print("xi=0.123: dNeff=%.4f, total eta_L=%.4f" % (dNeff(.123), 3*eta_flav(.123)))
for lab, etaL in [("dL=0.370 total", 0.370), ("dL=0.370 per flavour", 3*0.370)]:
    xi = brentq(lambda x: 3*eta_flav(x) - etaL, 0, 5)
    print(f"{lab}: xi={xi:.3f}, dNeff={dNeff(xi):.3f}")
etaB = 6.02e-10; etaL = -(51/28)*etaB                            # SM sphalerons, B-L conserved
xi = brentq(lambda x: 3*eta_flav(x) - abs(etaL), 0, 1)
print(f"sphaleron: eta_L={etaL:.2e}, |xi|={xi:.1e}, dNeff={dNeff(xi):.1e}")
print(f"xi=0.123 above T_EW would give eta_B ~ {(28/51)*3*eta_flav(.123):.3f}")
Lm, MPl, gs, xs = 1.2609e12, 1.22089e19, 106.75, 434.09
Tn = Lm/xs; DV = np.pi**2/30*gs*Lm**4; H = np.sqrt(8*np.pi*DV/3)/MPl
print(f"dilution={xs**-3:.3e}, T_n={Tn:.3e} GeV, S3/T~{4*np.log(Tn/H):.1f}")
fpi = np.sqrt(3/np.pi)*0.51099895e-3; DVB = 4.5*fpi**4
print(f"App.B latent^(1/4)={DVB**.25:.2e} GeV vs needed {DV**.25:.2e} GeV; T_n max {(DVB*30/(np.pi**2*gs))**.25/xs*1e6:.2f} keV")
