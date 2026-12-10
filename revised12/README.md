# Psion Hypothesis — revised12 (December 2026)

`paper/PH_Foundations_revised12.tex` / `.pdf` is revised11 plus Appendix L.26, a negative result for
hypothesis H-paraspin (L.25). `scripts/verify_revised12.py` recomputes all numbers (99 checks).

```
cd revised12/scripts
python3 verify_revised12.py         # expect: 99/99 checks passed
```

## Changes with respect to revised11

| Area | Change | Paper |
|---|---|---|
| Generations | a generation index on the paraspin-carrying psions gives n_g protected lepton families; three need a third postulate; paraspin on both sectors protects two and removes the proton; μ, τ as excited electrons are excluded by μ → eγ (MEG II) | L.26 |
| Baryons | with paraspin, L- and R-sector psions fall in different charge classes; mixed composites become fractional (LLR: 4/3, 1/3, −2/3; LRR: 5/3, 2/3) and the proton disappears; y = ½ restores integer charges but turns the LLL doublet into (p, n) | L.26 |
| Preon reading | no left-handed paraspin doublet with quark charges (2/3, −1/3) exists among three-psion states | L.26 |
| Status | H-paraspin repairs the leptons but destroys the baryon sector; not a viable origin of a full SM family in its present form | L.25 note, abstract, P-para |

New scripts: `paraspin_generations.py`, `paraspin_quarks.py`.
