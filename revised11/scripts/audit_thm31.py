#!/usr/bin/env python3
"""audit_thm31.py -- numerical audit of Theorem 3.1 of PH_Foundations
(rho_Lambda = C * Lmeta^4 * exp(-S),  C = Nc/(27 pi^4),  S = 6 Ne/be).

Checks (PASS/FAIL where the paper makes a claim; INFO where it is a calibration):
  1  closed-form ledger and master invariant rho_L*GN^2
  2  me from the cascade; rho_L in GeV^4
  3  identity  rho_L = C * me^6 / Lmeta^2   (e^{-S} = (me/Lmeta)^6 by definition of S)
  4  kink identities sigma_dw = N0 = (2/3) m f^2 = 4 f^3  (m = 6 f, lambda = 9/2)
  5  Gel'fand-Yaglom ratio det'/det = 1/48 for -d2/dy2 + 4 - 6 sech^2(y)
  6  sensitivity: both observables depend on x = Ne/be
  7  scheme cocycle  Gamma_GY - Gamma_KM  and its factor exp(+2.17433)
  8  look-elsewhere: how many simple forms (p/q) pi^-k hit the needed C
Needs numpy, scipy.   Usage: python audit_thm31.py
"""
import math, sys
from fractions import Fraction
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal

pi = math.pi
Nc, Ne = 6, 10
be = 325 / 1152
g2 = 2 * pi**2 / 3
K = 1.16335
GN = 6.70883e-39                 # GeV^-2 (CODATA 2018)
ME_OBS = 0.511e-3                # GeV
RHO_OBS = 2.515e-47              # GeV^4 (Planck 2018 chain, App. E)
INV_OBS = 1.1320e-123

fails = []
def check(name, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + name + " :: " + detail)
    if not ok:
        fails.append(name)

# ---- 1. ledger and master invariant --------------------------------------
S = 6 * Ne / be
C = Nc / (27 * pi**4)
ledger = {"ln C": math.log(C), "2 ln K": 2 * math.log(K),
          "-2 S/g2": -2 * S / g2, "-S": -S}
tot = sum(ledger.values())
inv = math.exp(tot)
inv_closed = C * K**2 * math.exp(-S * (1 + 3 / pi**2))
check("ledger = closed form", abs(tot - math.log(inv_closed)) < 1e-9,
      "sum of logs %.3f  -> %.4e ; paper 1.1214e-123" % (tot, inv))
check("master invariant within 1%", abs(inv / INV_OBS - 1) < 0.01,
      "pred/obs = %.5f" % (inv / INV_OBS))

# ---- 2. me and rho_L ------------------------------------------------------
Lmeta = math.sqrt(K / GN) * math.exp(-S / (2 * g2))
me = Lmeta * math.exp(-Ne / be)
rho = C * Lmeta**4 * math.exp(-S)
check("Lmeta = 1.2609e12 GeV", abs(Lmeta / 1.2609e12 - 1) < 1e-4, "%.4e" % Lmeta)
check("me within 0.5%", abs(me / ME_OBS - 1) < 0.005, "me = %.5f MeV (%+.3f%%)" % (me * 1e3, 100 * (me / ME_OBS - 1)))
check("rho_L within 1%", abs(rho / RHO_OBS - 1) < 0.01, "rho = %.4e GeV^4 (%+.3f%%)" % (rho, 100 * (rho / RHO_OBS - 1)))

# ---- 3. identity rho = C me^6 / Lmeta^2 -----------------------------------
alt = C * me**6 / Lmeta**2
check("rho = C me^6/Lmeta^2 (exact rearrangement)", abs(alt / rho - 1) < 1e-10,
      "%.6e vs %.6e   [so e^-S is (me/Lmeta)^6 by definition of S, not a computed saddle action]" % (alt, rho))

# ---- 4. kink identities ---------------------------------------------------
trap = getattr(np, "trapezoid", None) or np.trapz
f, m = 1.0, 6.0
lam = m**2 / (8 * f**2)
xs = np.linspace(-20, 20, 400001)
sig = f * np.tanh(m * xs / 2)
dsig = np.gradient(sig, xs)
N0 = trap(dsig**2, xs)
sdw = trap(np.sqrt(2 * lam) * (f**2 - sig**2) * dsig, xs)
check("lambda = 9/2 from m = 6f", abs(lam - 4.5) < 1e-12, "lambda = %.3f" % lam)
check("sigma_dw = N0 = 4 f^3", abs(N0 - 4) < 1e-5 and abs(sdw - 4) < 1e-5,
      "N0 = %.6f, sigma_dw = %.6f   [virial identity of any phi^4 kink: no Z6 content]" % (N0, sdw))

# ---- 5. Gel'fand-Yaglom ratio --------------------------------------------
def gy(L, N):
    h = 2 * L / (N + 1)
    y = -L + h * np.arange(1, N + 1)
    d0 = 2 / h**2 + 4 + 0 * y
    d = d0 - 6 / np.cosh(y)**2
    e = np.full(N - 1, -1 / h**2)
    lm, l0 = eigvalsh_tridiagonal(d, e), eigvalsh_tridiagonal(d0, e)
    # zero mode (lowest eigenvalue of M) removed; all N of the vacuum operator kept
    return math.exp(np.sum(np.log(lm[1:])) - np.sum(np.log(l0))), lm[1]
r2, _ = gy(6, 2000)
r4, shape = gy(6, 4000)
rich = (4 * r4 - r2) / 3
check("det'/det = 1/48", abs(rich * 48 - 1) < 2e-4,
      "box L=6, Richardson %.6f vs %.6f (rel %.1e); shape mode %.5f (exact 3)" % (rich, 1 / 48, rich * 48 - 1, shape))

# ---- 6. sensitivity to x = Ne/be -----------------------------------------
x0 = Ne / be
cm = 1 + 3 / g2
cr = 6 * (1 + 3 / pi**2)
dx_me = math.log(ME_OBS / me) / (-cm)
dx_rho = math.log(INV_OBS / inv) / (-cr)
inv_from_me = inv * math.exp(-cr * dx_me)
print("INFO  x = Ne/be = %.5f ; dln(me)/dx = -%.4f ; dln(rho GN^2)/dx = -%.4f" % (x0, cm, cr))
print("INFO  x required by me alone %.5f (%+.1e) ; by rho GN^2 alone %.5f (%+.1e)" %
      (x0 + dx_me, dx_me / x0, x0 + dx_rho, dx_rho / x0))
print("INFO  x fixed by me exactly -> rho GN^2 = %.4e (%+.2f%% vs obs)" % (inv_from_me, 100 * (inv_from_me / INV_OBS - 1)))
print("INFO  1%% change in be -> ln(rho) shifts by %.2f (factor %.1f); one unit of Ne -> factor e^%.2f" %
      (cr * x0 * 0.01, math.exp(cr * x0 * 0.01), cr / be))

# ---- 7. scheme cocycle ----------------------------------------------------
G_GY = 0.5 * math.log(1 / 48)
G_KM = 3 / (4 * pi)
coc = G_GY - G_KM
check("cocycle = -2.17433", abs(coc + 2.17433) < 1e-5, "%.5f ; factor exp(-coc) = %.3f on C if not absorbed" % (coc, math.exp(-coc)))

# ---- 8. look-elsewhere ----------------------------------------------------
C_need = C * INV_OBS / inv
def hits(pmax, qmax, ks):
    vals = {(Fraction(p, q), k) for p in range(1, pmax + 1) for q in range(1, qmax + 1) for k in ks}
    h = [(a, k) for a, k in vals if abs(float(a) * pi**(-k) / C_need - 1) <= 0.0093]
    return len(vals), sorted(h, key=lambda t: (t[0].numerator + t[0].denominator, t[1]))
n1, h1 = hits(12, 100, range(0, 7))
n2, h2 = hits(9, 40, range(2, 6))
print("INFO  C_needed = %.5e (paper %.5e, ratio %.4f)" % (C_need, C, C_need / C))
print("INFO  broad family   %5d forms (p<=12,q<=100,k=0..6): %d within +-0.93%%" % (n1, len(h1)))
print("INFO  narrow family  %5d forms (p<=9,q<=40,k=2..5):   %d within +-0.93%%: %s" %
      (n2, len(h2), [(str(a), k) for a, k in h2]))

print("\n%d check(s) failed" % len(fails) if fails else "\nall checks passed")
sys.exit(1 if fails else 0)
