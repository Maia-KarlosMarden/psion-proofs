# Psion Hypothesis — revised8 (December 2026)

`paper/PH_Foundations_revised8.tex` / `.pdf` is revised7 plus one result: open problem P1, the
derivation of the cascade parameter b_e = 325/1152 from the 2PI kernel, is closed negative
(Appendix L.22). Every change since v8.6 is recorded in Appendix L (L.5–L.22); `scripts/` holds one
script per result. `scripts/verify_revised8.py` recomputes all numbers from scratch (79 checks).

```
cd revised8/scripts
python3 verify_revised8.py          # expect: 79/79 checks passed
for f in *.py; do python3 "$f" > /dev/null || echo "FAIL $f"; done
```
Requirements: Python 3, numpy, scipy.

## Changes with respect to revised7

| Area | Change | Paper |
|---|---|---|
| P1 (b_e) | Not derivable from eq. (1): the closed forms in j = 5/2 assume a spin-5/2 multiplet absent under reading R2 (3 ⊕ 3 labels), and the one-loop anomalous dimension of O_e = ψ₀ψ₁ψ₂ at the fixed point is at most 0.50, against 1/b_e = 3.545 required | §2.3, L.22 |
| b_e | empirical parameter of this revision | §2.3, A.3 |
| F1 (ρ_Λ G_N²) | suspended: the +0.73% agreement depends on two open inputs, C and b_e | Table 4, §19 |
| Predictions | 18 registered, 12 active (F7, F10, F12 withdrawn; F1, F5a, F11 suspended) | abstract, Table 4 |

Parameter-free content of the mass–gravity–cosmology sector: F2, F17 and the null statements they
imply (constant G_N m_e²/ħc and ρ_Λ/m_e⁴, i.e. w = −1).

All other content is as in `revised7/` and `revised6/` (see their READMEs).

## Known items not in this folder
`x17_vertex.py`, cited in the paper, is not present in any branch of this repository.
`cascade_anchor.py` in `psion-proofs.zip` (v8.3) still uses K = 1.16335; superseded by L.17.
