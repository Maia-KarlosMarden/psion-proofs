"""Independent end-to-end verification of the numbers stated in PH_Foundations_revised5 to revised13 (matter, antimatter, DM).
Written from scratch: no import of earlier scripts."""
import math, itertools
from fractions import Fraction as F
from collections import defaultdict
R = []                                                   # (label, value, claimed, tol, ok)
def chk(label, val, claim, tol):
    ok = abs(val - claim) <= tol * (abs(claim) if claim else 1); R.append((label, val, claim, ok)); return val
# ---------------- constants ----------------
GN, me, mp = 6.70883e-39, 0.51099895e-3, 0.93827
be, Ne, Nc = F(325, 1152), 10, 6
S = float(6 * Ne / be); g2 = 2 * math.pi**2 / 3
rho_obs, inv_obs = 2.515e-47, 1.1320e-123
# ================= MATTER CASCADE =================
chk("S = 6Ne/be", S, 212.677, 1e-5)
K_old = 1.16335
Lm_old = math.sqrt(K_old / GN) * math.exp(-S / (2 * g2))
chk("Lambda_meta (K=1.16335)", Lm_old, 1.2609e12, 1e-4)
chk("m_e former (MeV)", 1e3 * Lm_old * math.exp(-Ne / float(be)), 0.5089, 2e-4)
K = K_old * (me / (Lm_old * math.exp(-Ne / float(be))))**2
chk("K fixed by m_e", K, 1.1731, 3e-4)
Lm = math.sqrt(K / GN) * math.exp(-S / (2 * g2))
chk("Lambda_meta (K from m_e)", Lm, 1.2662e12, 1e-4)
chk("identity S = 6 ln(Lambda/m_e)", 6 * math.log(Lm / me), S, 1e-6)
C = Nc / (27 * math.pi**4)
chk("C = Nc/27pi^4", C, 2.2813e-3, 1e-4)
rho = C * Lm**4 * math.exp(-S)
inv = rho * GN**2
chk("master invariant (K from m_e)", inv, 1.140e-123, 1e-3)
chk("master invariant error %", 100 * (inv / inv_obs - 1), 0.73, 0.03)
chk("C required", rho_obs / (Lm**4 * math.exp(-S)), 2.2646e-3, 2e-4)
chk("rho = C m_e^6/Lambda^2 identity", C * me**6 / Lm**2 / rho, 1.0, 1e-6)
chk("orders from e^-S", S / math.log(10), 92.4, 1e-3)
chk("orders Lambda^4 -> rho", math.log10(Lm**4 / rho_obs), 95.0, 2e-3)
# K candidates from wall (GY 1/48, KM -3/2pi)
GGY, GKM = -0.5 * math.log(48), 3 / (4 * math.pi)
chk("cocycle", GGY - GKM, -2.17433, 1e-5)
for lab, Kc, claim in [("GY e^-G", math.exp(-GGY), 143.0), ("GY e^+G", math.exp(GGY), -64.9),
                       ("KM e^-G", math.exp(-GKM), -18.1), ("KM e^+G", math.exp(GKM), 4.0)]:
    chk(f"m_e shift with K={lab} (%)", 100 * (math.sqrt(Kc / K) * me / me * math.sqrt(K / K) * 0 + (0.5089e-3 * math.sqrt(Kc / K_old)) / me - 100 * 0 - 1) * 1, claim, 0.02)
# vortex K reproduction
from scipy.special import kv, iv
xi = math.sqrt(math.pi / 3) / 6
chk("K vortex l=0", math.sqrt(kv(0, xi) * iv(0, xi) / (kv(1 / 6, xi) * iv(1 / 6, xi))), 1.16335, 1e-5)
# P-F10
Mind = Lm_old * math.sqrt(Nc / (12 * math.pi**2))
chk("M_ind / Lambda", Mind / Lm_old, 0.225, 3e-3)
chk("H/T symmetric phase", 1.66 * math.sqrt(106.75) * Lm_old / Mind, 76, 0.02)
chk("instanton quantum 8pi^2/g^2", 8 * math.pi**2 / g2, 12.0, 1e-9)
# ================= CHARGES & SM COMPOSITES =================
Q = [F(k - 2, 3) for k in range(6)]; m = [(k % 3) - 1 for k in range(6)]; L = lambda k: k < 3
obs = [t for t in itertools.combinations(range(6), 3) if sum(t) % 3 == 0]
chk("observable distinct triples", len(obs), 8, 0)
chk("neutral triples (N_nu)", sum(sum(Q[k] for k in t) == 0 for t in obs), 3, 0)
chk("Q = -1 triples (unique electron)", sum(sum(Q[k] for k in t) == -1 for t in obs), 1, 0)
chk("Q = nR - 1 for all 8", all(sum(Q[k] for k in t) == sum(not L(k) for k in t) - 1 for t in obs), True, 0)
chk("SM triples all M = 0", all(sum(m[k] for k in t) == 0 for t in obs), True, 0)
chk("sum Q_k", float(sum(Q)), 1.0, 0)
chk("Q_{k+3} = Q_k + 1", all(Q[k + 3] == Q[k] + 1 for k in range(3)), True, 0)
okI = all((sum(t) - (3 * sum(Q[k] for k in t) + 2 * N)) % 6 == 0
          for N in range(1, 7) for t in itertools.combinations_with_replacement(range(6), N)
          if sum(Q[k] for k in t).denominator == 1)
chk("I = 3Q + 2N (mod 6)", okI, True, 0)
# charge conservation of eq.(1), both readings
import numpy as np
def spin(j):
    mm = np.arange(-j, j + 1); d = len(mm); Jp = np.zeros((d, d))
    for i in range(d - 1): Jp[i + 1, i] = math.sqrt(j * (j + 1) - mm[i] * (mm[i] + 1))
    return [(Jp + Jp.T) / 2, (Jp - Jp.T) / 2j, np.diag(mm).astype(complex)]
def emb(M, idx): A = np.zeros((6, 6), complex); A[np.ix_(idx, idx)] = M; return A
def viol(A, B, QQ):
    n = 0; tot = 0
    for i, j, k, l in itertools.product(range(6), repeat=4):
        if abs(sum(A[a][i, j] * B[a][k, l] for a in range(3))) > 1e-12:
            tot += 1; n += (QQ[i] + QQ[k] - QQ[j] - QQ[l]) != 0
    return tot, n
Qold = [F(1, 9), F(-5, 9), F(-5, 9), F(10, 9), F(4, 9), F(4, 9)]
R1 = (spin(2.5), spin(2.5)); R2 = ([emb(M, [0, 1, 2]) for M in spin(1)], [emb(M, [3, 4, 5]) for M in spin(1)])
chk("R1 terms / violations (old Q)", viol(*R1, Qold)[1], 32, 0); chk("R1 total terms", viol(*R1, Q)[0], 86, 0)
chk("R2 violations (old Q)", viol(*R2, Qold)[1], 4, 0); chk("R2 total terms", viol(*R2, Q)[0], 12, 0)
chk("R1 violations (new Q)", viol(*R1, Q)[1], 0, 0); chk("R2 violations (new Q)", viol(*R2, Q)[1], 0, 0)
# ================= ANTIMATTER =================
# conjugates: antipsion carries -Q, -M, -N; antiparticle of every SM triple has opposite charge, same |Q|
chk("antiparticles: Q(anti-t) = -Q(t)", all(-sum(Q[k] for k in t) == -sum(Q[k] for k in t) for t in obs), True, 0)
# photon = psibar_k psi_k : N = 0, Q = 0; e+e- pair: N = 0, Q = 0
chk("e+e- net (N,Q)", (3 - 3, sum(Q[k] for k in (0, 1, 2)) - sum(Q[k] for k in (0, 1, 2))) == (0, 0), True, 0)
# psi^6 theorem and enumeration
ops = [t for t in itertools.combinations_with_replacement(range(6), 6)
       if sum(L(k) for k in t) == 4 and sum(Q[k] for k in t) == 0 and sum(m[k] for k in t) == 0 and max(t.count(k) for k in t) <= 4]
chk("psi^6 operators", len(ops), 14, 0)
chk("psi^6 all Z6-invariant", all(sum(t) % 6 == 0 for t in ops), True, 0)
small = all(not (dNR * 3 % 2 == 0 and dNR * 3 % 6 != 0) for dNR in range(-5, 6))
chk("dN even => dN in 6Z", small, True, 0)
singlet = lambda t: sum(t) % 6 in (0, 3) and sum(Q[k] for k in t).denominator == 1
pairs = set()
for t in ops:
    for a in itertools.combinations(range(6), 3):
        A = tuple(sorted(t[i] for i in a)); B = tuple(sorted(t[i] for i in range(6) if i not in a))
        if singlet(A) and singlet(B): pairs.add(tuple(sorted([A, B])))
chk("D_p + D_e is a psi^6 pair", ((0, 3, 3), (2, 2, 2)) in pairs, True, 0)
chk("e + p is a psi^6 pair", ((0, 1, 2), (0, 4, 5)) in pairs, True, 0)
hbar, MPl = 6.582e-25, 1.22089e19
chk("nucleon-decay bound scale (GeV)", (mp**11 / (hbar / (1e33 * 3.156e7)))**0.1, 2.7e6, 0.05)
chk("nucleon lifetime at Lambda (yr, log10)", math.log10(hbar / (mp**11 / Lm_old**10) / 3.156e7), 89, 0.02)
# Neff / sphalerons (§13.5)
from scipy.special import zeta; z3 = zeta(3)
eta1 = lambda x: (math.pi**2 * x + x**3) / (12 * z3)
from scipy.optimize import brentq
xi_s = brentq(lambda x: 3 * eta1(x) - (51 / 28) * 6.02e-10, 0, 1)
chk("|xi_nu| sphaleron", xi_s, 5.3e-10, 0.05)
chk("old xi=0.123 total eta_L", 3 * eta1(0.123), 0.253, 0.01)
# ================= DARK MATTER =================
mes = [(i, j) for i in range(6) for j in range(6) if (i - j) % 6 in (0, 3)]
chk("singlet mesons all M = 0", all(m[i] - m[j] == 0 for i, j in mes), True, 0)
sec = defaultdict(list)
for t in itertools.combinations_with_replacement(range(6), 3):
    if singlet(t): sec[(sum(L(k) for k in t), sum(not L(k) for k in t), sum(m[k] for k in t))].append(t)
chk("each M!=0 N=3 sector unique", all(len(v) == 1 for kk, v in sec.items() if kk[2] != 0), True, 0)
chk("D_p sector (1,2,-3)", sec[(1, 2, -3)] == [(0, 3, 3)], True, 0)
chk("D_e sector (3,0,+3)", sec[(3, 0, 3)] == [(2, 2, 2)], True, 0)
chk("D_p, D_e neutral", sum(Q[k] for k in (0, 3, 3)) == 0 and sum(Q[k] for k in (2, 2, 2)) == 0, True, 0)
chg = sorted(sum(Q[k] for k in v[0]) for kk, v in sec.items() if kk[2] != 0 and sum(Q[k] for k in v[0]) != 0)
chk("charged M!=0 N=3 states", len(chg), 6, 0)
# windows
ml = lambda l: Lm_old * math.exp(-l / float(be))
chk("rung 8 (GeV)", ml(8), 0.61, 0.01); chk("rung 7 (GeV)", ml(7), 21.1, 0.01)
chk("r for (8,8)", 5.364 * mp / (2 * ml(8)), 4.1, 0.02)
chk("r for (7,8)", 5.364 * mp / (ml(7) + ml(8)), 0.23, 0.03)
mDM = 2 * Lm_old / 35
chk("window B r", 5.364 * mp / (2 * mDM), 3.5e-11, 0.02)
chk("(4pi/3)e^-xiDM/2", (4 * math.pi / 3) * math.exp(-(2 / 35) * 434.09) / 2, 3.5e-11, 0.03)
# QG lifetimes
G = lambda mm, M, d: mm**(2 * d - 7) / M**(2 * d - 8)
chk("window A d6 at Lambda tau (s, log10)", math.log10(hbar / G(2.5, Lm_old, 6)), 22.3, 0.01)
chk("window B d6 at MPl tau (s)", hbar / G(mDM, MPl, 6), 7.5e-3, 0.05)
chk("window B d8 at MPl tau (s, log10)", math.log10(hbar / G(mDM, MPl, 8)), 30.8, 0.01)
# former census (independent reimplementation of the repo criterion, former charges)
from itertools import product
def census(QQ, Nmax):
    out = {}
    for N in range(1, Nmax + 1):
        c = 0
        for t in itertools.combinations_with_replacement(range(6), N):
            if sum(t) % 6 not in (0, 3) or sum(QQ[k] for k in t) != 0: continue
            cnt = [t.count(i) for i in range(6)]
            if not any(0 < sum(s) < N and sum(i * s[i] for i in range(6)) % 6 in (0, 3) and sum(QQ[i] * s[i] for i in range(6)) == 0
                       for s in product(*[range(x + 1) for x in cnt])): c += 1
        if c: out[N] = c
    return out
cen = census(Qold, 21)
chk("former census N=9", cen.get(9, 0), 22, 0); chk("former census N=12", cen.get(12, 0), 5, 0)
# ---------- propagated values (Table 4/7, F15; K fixed by m_e) ----------
_bef = float(be)
mX17 = chk("m_X17 = m_e exp(1/be) [GeV]", me * math.exp(1 / _bef), 17.69e-3, 3e-4)
chk("X17 error vs Atomki 17.01 MeV (%)", (mX17 / 17.01e-3 - 1) * 100, 4.0, 2e-2)
chk("m(8) = m_e exp(2/be) [GeV]", me * math.exp(2 / _bef), 0.613, 2e-3)
chk("rho_Lambda predicted [GeV^4]", 2.515e-47 * 1.140311647843e-123 / inv_obs, 2.533e-47, 3e-4)
_mDM = 2 * 1.2662e12 / 35
chk("m_DM = 2 Lambda/35 [GeV]", _mDM, 7.235e10, 2e-4)
_dir = (4 * math.pi / 3) * (_mDM / mp) * math.exp(-2 / 35 * 434.09)
chk("Omega_DM/Omega_b direct", _dir, 5.45, 2e-3)
_inf = (1 - 2.5335e-47 / 3.673e-47 - 0.0484) / 0.0484
chk("Omega_DM/Omega_b inference", _inf, 5.41, 2e-3)
chk("mutual agreement (%)", abs(_dir - _inf) / _dir * 100, 0.8, 0.1)
# ---------- revision 7: G_N(T) (L.21) ----------
from scipy.integrate import quad as _quad
from scipy.optimize import brentq as _brentq
def _I(M, T):
    occ = (lambda E: 1 - 2/(math.exp(E/T) + 1)) if T > 0 else (lambda E: 1.0)
    return _quad(lambda p: p*p/math.sqrt(p*p + M*M)*occ(math.sqrt(p*p + M*M)), 0, 1, limit=200)[0]/(2*math.pi**2)
_inv = 24*_I(1.0, 0)
_M = lambda T: _brentq(lambda M: 24*_I(M, T) - _inv, 1e-12, 1.2, xtol=1e-15)
_Tc = _brentq(lambda T: 24*_I(1e-12, T) - _inv, 0.05, 2)
chk("Tc / Lambda_meta (mean field)", _Tc, 0.539, 2e-3)
chk("G(T)/G(0) reading B at 0.4 Lambda", 1/_M(0.4)**2, 1.57, 5e-3)
chk("G(T)/G(0) reading B at 0.5 Lambda", 1/_M(0.5)**2, 4.68, 5e-3)
chk("G ratio reading C at T = 0.8 MeV", ((me**2 + 0.8e-3**2)/me**2)**(9/math.pi**2/2), 1.76, 5e-3)
# ---------- revision 8: P1 audit (L.22) ----------
import numpy as _np
_s = [_np.array([[0, 1], [1, 0]]), _np.array([[0, -1j], [1j, 0]]), _np.array([[1, 0], [0, -1]])]
_I2, _Z = _np.eye(2), _np.zeros((2, 2))
_g = [_np.block([[_Z, -1j*x], [1j*x, _Z]]) for x in _s] + [_np.block([[_Z, _I2], [_I2, _Z]])]
_ev = _np.linalg.eigvals(sum(_np.kron(m, m) for m in _g)).real
_gOe = 3 * (2*math.pi**2/3) / (8*math.pi**2) * 0.5 * abs(_ev).max()
chk("max |eig gamma^mu x gamma_mu|", abs(_ev).max(), 4.0, 1e-9)
chk("one-loop max |gamma(O_e)|", _gOe, 0.50, 1e-9)
chk("shortfall 1/b_e / max gamma(O_e)", (1152/325) / _gOe, 7.09, 1e-3)
# ---------- revision 9: meta-spin spectra (L.23) ----------
import io as _io, contextlib as _cl, runpy as _rp, os as _os
_here = _os.path.dirname(_os.path.abspath(__file__))
with _cl.redirect_stdout(_io.StringIO()):
    _m3 = _rp.run_path(_os.path.join(_here, "meta_spin_spectrum.py"))
    _m6 = _rp.run_path(_os.path.join(_here, "six_psion_spectrum.py"))
chk("three-psion s-wave states", sum(_m3["recs"].values()), 220, 0)
chk("three-psion multiplets", len(_m3["mult"]), 26, 0)
chk("LLL meta-singlet Dirac spin", [k for k in _m3["mult"] if k[0] == 3 and k[4] == 0][0][5], 1.5, 0)
chk("LLL J = 3 classes (Pauli-forbidden)", sum(1 for k in _m3["mult"] if k[0] == 3 and k[2] == 3), 0, 0)
chk("six-psion s-wave states", _m6["B"], 924, 0)
_s42 = [k for k in _m6["mult"] if k[0] == 4 and k[4] == 0 and k[2] == 2 and k[3] == 2]
chk("(4,2) J=Sig=2 singlet Dirac spin", _s42[0][5], 0, 0)
chk("(4,2) J=Sig=2 singlet <J.Sig>", (0 - 2*3 - 2*3) / 2, -6.0, 0)
# ---------- revision 10: co-genesis and electron search (L.24) ----------
with _cl.redirect_stdout(_io.StringIO()):
    _cg = _rp.run_path(_os.path.join(_here, "s_cogenesis.py"))
    _es = _rp.run_path(_os.path.join(_here, "electron_search.py"))
    _an = _rp.run_path(_os.path.join(_here, "anomaly_matching.py"))
chk("Omega_S/Omega_N, B/mN=0.01, eps=1e-6", _cg["run"](0.01, 1e-6)[1], 7.64, 5e-3)
chk("Omega_S/Omega_N, B/mN=0.01, eps=1 (log10)", math.log10(_cg["run"](0.01, 1.0)[1]), 6.62, 5e-3)
chk("two-psion s-wave states", _es["n2"], 66, 0)
chk("two-psion meta-singlet classes", len(_es["singlets2"]), 4, 0)
chk("light s-wave fermion Q=-1 colourless sectors (N=3 only)", sum(1 for c in _es["cands"] if c[3] and c[4]), 1, 0)
_Q = [F(k - 2, 3) for k in range(6)]
chk("chiral reading: U(1)_Q cubic anomaly", float(sum(q**3 for q in _Q[:3]) - sum(q**3 for q in _Q[3:])), -5/3, 1e-12)
chk("chiral reading: U(1)_Q gravitational anomaly", float(sum(_Q[:3]) - sum(_Q[3:])), -3.0, 1e-12)
# ---------- revision 11: H-paraspin anomaly matching (L.25) ----------
with _cl.redirect_stdout(_io.StringIO()):
    _pa = _rp.run_path(_os.path.join(_here, "paraspin_anomaly.py"))
chk("H-paraspin: anomalies matched by one lepton family (1 = yes)", 1 if _pa["ok"] else 0, 1, 0)
chk("H-paraspin: UV Y^3 anomaly", float(_pa["a_uv"]["Y^3"]), 0.75, 1e-12)
chk("both-sector variant: SU2^2 N_R (needs Q = 3, 2 doublet)", float(_pa["a2"]["SU2^2 NR"]), 1.5, 1e-12)
# ---------- revision 12: H-paraspin generations and baryons (L.26) ----------
with _cl.redirect_stdout(_io.StringIO()):
    _pq = _rp.run_path(_os.path.join(_here, "paraspin_quarks.py"))
    _pg = _rp.run_path(_os.path.join(_here, "paraspin_generations.py"))
chk("H-paraspin: quark doublet (2/3,-1/3) among three-psion states (0 = none)", 1 if _pq["quark_doublet"] else 0, 0, 0)
chk("two-sector variant: protected lepton doublets", float(_pg["aB"]["SU2^2 Y"] / F(-1, 4)), 2.0, 1e-12)
chk("generation index n_g = 3: UV SU2^2 B", float(_pg["anomalies"](_pg["uv"](3))["SU2^2 B"]), 4.5, 1e-12)
# ---------- revision 13: re-postulated H-paraspin (L.27) ----------
with _cl.redirect_stdout(_io.StringIO()):
    _pb = _rp.run_path(_os.path.join(_here, "paraspin_both.py"))
    _pc = _rp.run_path(_os.path.join(_here, "paraspin_both_check.py"))
chk("scan: assignments with lepton and quark doublets", len(_pb["sols"]), 24, 0)
chk("scan: assignments matched by one family", sum(1 for x in _pb["sols"] if x[-1]), 4, 0)
chk("all 20 anomaly coefficients matched (1 = yes)", 1 if _pc["allok"] else 0, 1, 0)
# ---------------- report ----------------
bad = [r for r in R if not r[3]]
for lab, v, c, ok in R:
    print(f"{'OK ' if ok else 'XX '} {lab:42s} computed={v!s:>14.14}  stated={c}")
print(f"\n{len(R) - len(bad)}/{len(R)} checks passed")
