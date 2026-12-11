# Psion Hypothesis — revised10 (December 2026)

`paper/PH_Foundations_revised10.tex` / `.pdf` is revised9 plus Appendix L.24: the co-genesis of the
six-psion singlet S and the search for the electron. Every change since v8.6 is recorded in
Appendix L (L.5–L.24); `scripts/` holds one script per result. `scripts/verify_revised10.py`
recomputes all numbers from scratch (93 checks).

```
cd revised10/scripts
python3 verify_revised10.py         # expect: 93/93 checks passed
for f in *.py; do python3 "$f" > /dev/null || echo "FAIL $f"; done
```
Requirements: Python 3, numpy, scipy.

## Changes with respect to revised9

| Area | Change | Paper |
|---|---|---|
| Co-genesis of S | ψ⁶ seeds dissolve above confinement; after it, N + N ↔ S decides the split. Unsuppressed formation turns almost all baryon number into S (excluded); Ω_S/Ω_b = 5.36 needs S formation suppressed by 10⁻⁶–10⁻⁸ | L.24 |
| Electron | no light, colourless, spin-½, Q = −1 state at N = 3, 6, 9; all 't Hooft anomalies of the vector-like symmetries vanish, so none is forced; the chiral reading of L/R makes U(1)_Q anomalous | L.24 |
| Leptons | electron, muon, tau and neutrinos lie outside eq. (1); m_e is an external anchor | abstract, §6, L.24 |
| Predictions | F2, F3, F6, F15, F17 suspended pending P-e; 7 of 18 active (F4, F5b, F8, F9, F13, F14, F16) | Table 4 |

New scripts: `s_cogenesis.py`, `electron_search.py`, `anomaly_matching.py`. All other content is as in
`revised9/` and earlier folders.

## Known items not in this folder
`x17_vertex.py`, cited in the paper, is not present in any branch of this repository.
`cascade_anchor.py` in `psion-proofs.zip` (v8.3) still uses K = 1.16335; superseded by L.17.
