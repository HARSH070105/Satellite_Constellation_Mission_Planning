# Python implementation

Same engine as `../matlab` (numpy/scipy/matplotlib). `python run_demo.py` is the one-file entry point.

```
vpnt/core.py       Shell/Walker/SSO elements, J2-secular propagation, equal-area grid, coverage+DOP+Doppler engine
vpnt/defs.py       constellations: proposed(), vyomic_244(), xona(), old_vyompnt200(), parametric variants
vpnt/deorbit.py    drag lifetime (orbit-averaged), disposal ΔV
vpnt/isl.py        RF-ISL topology (ring / paired / paired+temporary / grid)
vpnt/search.py     fast Nvis-only evaluator used by the design search
vpnt/explorer.py   matplotlib interactive explorer  (python -m vpnt.explorer [--snapshot out.png])
scripts/           design_search, design_refine, evaluate_constellation, compare_architectures, analyze_{deorbit,safety,isl,spares,phasing,epochs}
tests/test_core.py 16 unittest tests (no pytest needed)
results/           reference JSON used for MATLAB↔Python parity and the report tables
```
Examples: `python scripts/evaluate_constellation.py proposed 15` · `python scripts/compare_architectures.py --quick` ·
`python scripts/analyze_deorbit.py`.
