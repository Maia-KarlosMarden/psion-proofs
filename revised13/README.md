# Psion Hypothesis — revised13 (December 2026)

`paper/PH_Foundations_revised13.tex` / `.pdf` is revised12 plus Appendix L.27: hypothesis H-paraspin
re-postulated, giving one complete Standard-Model family. `scripts/verify_revised13.py` recomputes all
numbers (102 checks).

```
cd revised13/scripts
python3 verify_revised13.py         # expect: 102/102 checks passed
```

## Changes with respect to revised12

| Area | Change | Paper |
|---|---|---|
| Postulates ([T4]) | paraspin on the left-handed components of both sectors: D_L = (+1/3, −2/3), Y = −1/6; D_R = (+1, 0), Y = +1/2; ordinary colour SU(3)_c on the L sector; meta-colour on k mod 3; generation index | L.27 |
| Search | 24 assignments give a lepton and a quark doublet; 4 match the anomalies, all one solution up to L↔R and 3↔3̄ | L.27 |
| Composites | leptons = LLL (ν, e), spin ½, no quartet; quarks = LLR (u, d) = (2/3, −1/3); baryons = three quarks; colourless hadrons have integer charge | L.27 |
| Anomalies | all 20 't Hooft coefficients match one SM family with SM hypercharges; UV gauge anomalies vanish, so SU(3)_c × SU(2) × U(1)_Y is gaugeable with psions alone | L.27 |
| Open | dynamics of the protected phase, fermion masses, generation mixing, spectrum and dark matter in the new frame | P-para |

New scripts: `paraspin_both.py`, `paraspin_both_check.py`.
