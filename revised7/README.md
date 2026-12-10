# Psion Hypothesis — revised7 (December 2026)

`paper/PH_Foundations_revised7.tex` / `.pdf` is revised6 plus one new result, the
finite-temperature Newton constant G_N(T) (Appendix L.21). Every change since v8.6 is recorded
in Appendix L (L.5–L.21); `scripts/` holds one script per result. `scripts/verify_revised7.py`
recomputes all numbers from scratch (76 checks: matter cascade, charges, antimatter and ψ⁶,
dark sector, former census, G_N(T)).

```
cd revised7/scripts
python3 verify_revised7.py          # expect: 76/76 checks passed
for f in *.py; do python3 "$f" > /dev/null || echo "FAIL $f"; done
```
Requirements: Python 3, numpy, scipy.

## Changes with respect to revised6

| Area | Change | Paper |
|---|---|---|
| S(T) | S = 6N_e/b_e is a pure number, not a condensate action (L.19), so it does not depend on T | L.21 |
| G_N(T) | G_N(T)/G_N(0) = [M(0)/M(T)]²: 1.01, 1.13, 1.57, 4.7 at T/Λ_meta = 0.2, 0.3, 0.4, 0.5; Boltzmann-suppressed below ~0.15 Λ_meta, nil from BBN to today | §13.8, L.21 |
| Reheating bound | T_RH ≲ T_c = 0.539 Λ_meta (was 0.41–0.53 Λ_meta from the model S ∝ M^p) | §13.7–13.8, Tables 9/15 |
| Infrared reading | an exponent set by running down to an infrared cutoff would give G_BBN/G_0 ≈ 1.76; excluded by BBN (Alvey et al. 2020) | L.21 |
| Open problem O2 | now the gap M(T) beyond mean field, not a thermal action S(T) | §13.8 |

All other content is as in `revised6/` (see its README for the changes with respect to v8.6).

## Known items not in this folder
`x17_vertex.py`, cited in the paper, is not present in any branch of this repository.
`cascade_anchor.py` in `psion-proofs.zip` (v8.3) still uses K = 1.16335; superseded by L.17.
