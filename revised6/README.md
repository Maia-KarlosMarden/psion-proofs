# Psion Hypothesis — revised6 (December 2026)

`paper/PH_Foundations_revised6.tex` / `.pdf` is an audited revision of PH Foundations v8.6.
Every change is recorded in Appendix L (L.5–L.20) of the paper; `scripts/` holds one script per
result. `scripts/verify_revised5.py` recomputes all numbers of this revision from scratch
(68 checks: matter cascade, charges, antimatter and ψ⁶, dark sector, former census).

```
cd revised6/scripts
python3 verify_revised5.py          # expect: 68/68 checks passed
for f in *.py; do python3 "$f" > /dev/null || echo "FAIL $f"; done
```
Requirements: Python 3, numpy, scipy. `dm_census_repo.py` is the repository's
`P_dark_matter.py` parametrised by the charge table (defaults reproduce the former 39 states).

## Main changes with respect to v8.6

| Area | Change | Paper |
|---|---|---|
| Electric charge | Q_k = (k−2)/3 is the exact Noether charge of eq. (1); the former table was not conserved | §1–2, L.8 |
| Z6 | I ≡ 3Q + 2N (mod 6): charge quantisation, not an independent symmetry | L.14 |
| Gravity | Sakharov proper: metric fundamental, graviton massless (no composite graviton) | §7.1, A.2.6 |
| Cascade | K(ξ)=1.16335 rested on a winding-1/6 vortex absent in the corrected theory; K is fixed by m_e, which becomes a second anchor | L.15–L.17 |
| Dark energy | e^{−S} = (m_e/Λ_meta)^6: seesaw vacuum energy of a dimension-6 operator; C is an open matching problem; ρ_Λ G_N² = 1.140×10⁻¹²³ (+0.73%) | L.18–L.20 |
| Dark matter | 39-state census withdrawn; dark baryons D_p=(0,3,3), D_e=(2,2,2) stable by exact M | §14.1, L.9 |
| Matter–antimatter | ΔN ∈ 6ℤ theorem; ψ⁶ co-genesis (external input); ε_ψ = 25/169 retired | §13.9–13.11, L.10–L.13 |
| Cosmology | P-F10 resolved: hot era begins in the broken phase; r ≲ 3×10⁻⁴ | §13.7–13.8 |
| Predictions | 18 registered, 13 active (F7, F10, F12 withdrawn; F5a, F11 suspended) | Table 4 |

## Inputs of this revision
G_N and m_e (mass–gravity–cosmology), Δm²₂₁ (neutrino sector), and the scale and CP
phase of the six-psion operator ψ⁶.

## Known items not in this folder
`x17_vertex.py`, cited in the paper, is not present in any branch of this repository.
`cascade_anchor.py` in `psion-proofs.zip` (v8.3) still uses K = 1.16335 and treats m_e as a
prediction; it is superseded by L.17 and `scripts/k_from_wall.py`.
