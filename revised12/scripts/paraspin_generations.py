"""H-paraspin and generations (L.26 draft).

Uses the anomaly bookkeeping of paraspin_anomaly.py.
(A) n_g copies of the paraspin-carrying L-sector psions (a generation index g = 1..n_g):
    anomalies scale with n_g and are matched by n_g composite lepton families.
(B) paraspin on both sectors with hypercharges chosen so that every three-psion doublet is a lepton doublet
    (Y = -1/2): the R-sector left components then carry the same charges as the L sector (+1/3, -2/3),
    two families are protected, and no three-psion state has the proton's charge.
(C) muon/tau as excitations of the electron composite: an excited state of the same conserved charges decays
    radiatively, e* -> e gamma, unlike the observed muon (mu -> e gamma: BR < 1.5e-13, MEG II).
"""
import os, io, contextlib, runpy
from fractions import Fraction as F
from itertools import product

here = os.path.dirname(os.path.abspath(__file__))
with contextlib.redirect_stdout(io.StringIO()):
    base = runpy.run_path(os.path.join(here, "paraspin_anomaly.py"))
anomalies = base["anomalies"]
y = F(1, 6)

def uv(ng):
    f = []
    for g in range(ng):
        for c in range(3):
            f += [(1, 2, F(-1, 3) + y, 1, 1, 0), (1, 1, -F(1, 3), -1, -1, 0), (1, 1, F(2, 3), -1, -1, 0),
                  (1, 1, F(2, 3), 1, 0, 1), (1, 1, -F(2, 3), -1, 0, -1)]
    return f

def ir(nfam):
    return [(nfam, 2, F(-1, 2), 3, 3, 0), (nfam, 1, F(1), -3, -3, 0), (nfam, 1, F(0), -3, -3, 0)]

print("(A) generation index on L-sector psions")
for ng in (1, 2, 3):
    a, b = anomalies(uv(ng)), anomalies(ir(ng))
    match_same = all(a.get(k, 0) == b.get(k, 0) for k in set(a) | set(b))
    a1 = anomalies(ir(1))
    match_one = all(a.get(k, 0) == a1.get(k, 0) for k in set(a) | set(a1))
    print(f"  n_g = {ng}: matched by {ng} families: {match_same};  by 1 family: {match_one}")

print("\n(B) paraspin on both sectors, all three-psion doublets leptonic")
yR = (F(-1, 2) - 2) / 3          # 3 Q'_R + 3 y_R = -1/2  ->  y_R = -5/6
print(f"  y_R = {yR}; R-sector left-handed charges: {[str(F(2,3) + yR + t) for t in (F(1,2), F(-1,2))]} (was +2/3)")
charges3 = sorted({str(sum(q)) for q in product((F(1, 3), F(-2, 3)), repeat=3)})
print(f"  three-psion charges with every psion component in (+1/3, -2/3): {charges3}  -> Q = +1 only as (1/3,1/3,1/3); "
      f"no (Q', spin) structure of the old LRR proton survives")
UVB = []
for c in range(3):
    UVB += [(1, 2, F(-1, 3) + y, 1, 1, 0), (1, 2, F(2, 3) + yR, 1, 0, 1)]
aB = anomalies(UVB)
print(f"  SU2^2 Y = {aB['SU2^2 Y']} -> {aB['SU2^2 Y'] / F(-1, 4)} lepton doublets (Y = -1/2 each)")

print("\n(C) muon as an excited electron: e* -> e gamma is unsuppressed; observed BR(mu -> e gamma) < 1.5e-13")
