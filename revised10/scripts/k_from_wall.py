"""P-K, step 2: one-loop prefactor of the saddle that does exist, the Z2 chiral wall (App. B-D).
K = (det ratio)^(-1/2) = exp(-Gamma), Gamma = (1/2) ln(det ratio) = -(1/2) zeta'(0)  [paper's convention, App. D].
Schemes recorded in the paper: GY (1D, zero mode removed) det'/det = 1/48 -> Gamma_GY = -(1/2) ln 48;
KM (4D heat kernel) zeta'_diff(0) = -3/(2 pi) -> Gamma_KM = 3/(4 pi); cocycle Gamma_GY - Gamma_KM = -2.17433.
Both conventions (K = e^{-Gamma} and its inverse) are shown, since the paper never fixed which enters G_N."""
import math
me_pred, K0, me_obs, inv0, inv_obs = 0.5088725, 1.16335, 0.51099895, 1.1214e-123, 1.1320e-123
G_GY, G_KM = -0.5*math.log(48), 3/(4*math.pi)
print(f"cocycle Gamma_GY - Gamma_KM = {G_GY-G_KM:.5f} (paper: -2.17433); scheme ratio e^|cocycle| = {math.exp(abs(G_GY-G_KM)):.2f}")
for lab, K in [("GY, e^-Gamma", math.exp(-G_GY)), ("GY, e^+Gamma", math.exp(G_GY)),
               ("KM, e^-Gamma", math.exp(-G_KM)), ("KM, e^+Gamma", math.exp(G_KM))]:
    me = me_pred*math.sqrt(K/K0)
    print(f"{lab:13s}: K = {K:.4f}  -> m_e = {me:.4f} MeV ({(me/me_obs-1)*100:+.1f}%)")
K_me = K0*(me_obs/me_pred)**2
inv = inv0*(K_me/K0)**2
print(f"K fixed by the observed m_e (second anchor): K = {K_me:.5f}; then rho_L G_N^2 = {inv:.4e} ({(inv/inv_obs-1)*100:+.2f}%), conditional on C")
