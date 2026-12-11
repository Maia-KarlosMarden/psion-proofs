# Psion Hypothesis — revised9 (December 2026)

`paper/PH_Foundations_revised9.tex` / `.pdf` is revised8 plus Appendix L.23: the meta-spin structure
of the three- and six-psion spectra. Every change since v8.6 is recorded in Appendix L (L.5–L.23);
`scripts/` holds one script per result. `scripts/verify_revised9.py` recomputes all numbers from
scratch (86 checks).

```
cd revised9/scripts
python3 verify_revised9.py          # expect: 86/86 checks passed
for f in *.py; do python3 "$f" > /dev/null || echo "FAIL $f"; done
```
Requirements: Python 3, numpy, scipy.

## Changes with respect to revised8

| Area | Change | Paper |
|---|---|---|
| Meta-spin | M is the projection T_z of the diagonal SU(2)_meta of eq. (1); in the s-wave the L–R term is J·Σ = ½[T(T+1) − J(J+1) − Σ(Σ+1)] | L.23 |
| Three psions | 220 Pauli-allowed s-wave states, 26 multiplets; only meta-singlets have integer charge throughout; the six singlets reproduce the nucleon–Δ pattern | L.23 |
| Electron | the Q = −1 all-left meta-singlet has Dirac spin 3/2; Theorem 6.2 counts labels only; new open problem P-e | §6, L.23 |
| Dark baryons | D_e = (2,2,2) Pauli-forbidden in the s-wave; D_p sits in the stretched T = 3 multiplet with fractional partners | §14.1, L.23 |
| Fractional charge | new open problem P-frac: needs a confining SU(3) on k mod 3 (SO(3) meta-spin confinement admits fractional two-psion singlets), or T_RH ≲ M₀/75 if psions are free | L.23 |
| Six psions | 924 states; neutral scalar meta-singlet (4,2), J = Σ = 2, bound by 2κ′ below two LLR singlets if the L–R term is attractive; new hypothesis P-S | L.23 |

New scripts: `meta_spin_spectrum.py`, `six_psion_spectrum.py`. All other content is as in
`revised8/` and earlier folders.

## Known items not in this folder
`x17_vertex.py`, cited in the paper, is not present in any branch of this repository.
`cascade_anchor.py` in `psion-proofs.zip` (v8.3) still uses K = 1.16335; superseded by L.17.
