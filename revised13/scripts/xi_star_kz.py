"""Exit 3 for T-latent: xi* as a Kibble-Zurek frozen correlation length (in units of 1/Lambda_meta),
with one unit of chirality per correlation volume. No supercooling, no latent heat needed.
eta_B ∝ xi*^-3 (one defect zero mode per volume (xi*/Lam)^3), xi_DM = m_DM * (xi*/Lam)."""
import numpy as np
Lm, MPl, gs, target = 1.2609e12, 1.22089e19, 106.75, 434.09
H = 1.66*np.sqrt(gs)*Lm**2/MPl                 # radiation-era Hubble rate at T_c = Lambda_meta (observed GN)
q = Lm/(2*H)                                   # tau_Q/tau_0, Hubble quench, tau_0 = 1/Lambda_meta
print(f"tau_Q/tau_0 = {q:.3e};  exponent needed for xi*=434: {np.log(target)/np.log(q):.3f}")
classes = {"mean field, z=2": (0.5, 2), "mean field, z=1": (0.5, 1),
           "3D Ising, z=2.02": (0.630, 2.02), "3D Ising, z=1": (0.630, 1),
           "3D XY (Z6 clock), z=2": (0.672, 2), "3D XY (Z6 clock), z=1.5": (0.672, 1.5),
           "3D XY (Z6 clock), z=1": (0.672, 1)}
for k, (nu, z) in classes.items():
    e = nu/(1 + z*nu); xi = q**e
    print(f"{k:26s} exponent={e:.3f}  xi*={xi:7.1f}  eta_B/eta_B(434)={(target/xi)**3:9.1f}  "
          f"prefactor a (xi0=a/Lam) to reach 434: {target/xi:.2f}")
# F10 of the paper: G_N above Lambda_meta is ~1e15 G_obs -> H larger by ~sqrt(1e15)
qF10 = q/np.sqrt(1e15)
print(f"with F10 (G 1e15 larger above Lambda_meta): tau_Q/tau_0 = {qF10:.3e} -> quench not adiabatic; xi* ~ O(1)")
