# Psion Hypothesis — revised11 (December 2026)

`paper/PH_Foundations_revised11.tex` / `.pdf` is revised10 plus Appendix L.25: hypothesis
H-paraspin, a candidate resolution of the electron problem (P-e). `scripts/verify_revised11.py`
recomputes all numbers from scratch (96 checks).

```
cd revised11/scripts
python3 verify_revised11.py         # expect: 96/96 checks passed
```

## Changes with respect to revised10

| Area | Change | Paper |
|---|---|---|
| H-paraspin ([T4]) | left-handed L-sector psions carry a hidden two-valued chiral index (paraspin, SU(2)_π); confining SU(3) on k mod 3; Q = Q′ + T₃ + 1/6 on the doublet | L.25 |
| Electron spin | the colour-singlet LLL state now has a spin-½ paraspin doublet with Q = 0, −1: (ν_e, e) | L.25 |
| Anomaly matching | all 17 't Hooft anomaly conditions of the UV psions are matched exactly by one massless composite lepton family (ν, e)_L, e_R, ν_R; paraspin on both sectors would instead require a Q = (3, 2) doublet | L.25 |
| Open | dynamics of the unbroken phase, electroweak gauging, generations, origin of ε (new open problem P-para) | Tables 9/15 |

New script: `paraspin_anomaly.py`. Predictions unchanged (7 of 18 active); F2, F15, F17 can be
restated conditional on H-paraspin.
