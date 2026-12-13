# Reproducing the cubic frequency checks

Python 3, NumPy and python-flint are required. From the conditional-cubic evidence directory, run the original full-frequency and known-ticket checks respectively.

```sh
python3 -B check.py | cmp - results.json
python3 -B tickets.py | cmp - ticket-results.json
```

From the adaptive-cuts evidence directory, run four independent registrations.

```sh
python3 -B check.py | cmp - results.json
python3 -B leakage_check.py | cmp - leakage-results.json
python3 -B adaptive_soft_check.py | cmp - adaptive-soft-results.json
python3 -B adaptive_hard_check.py | cmp - adaptive-hard-results.json
```

The first two adaptive programs audit two-affine Fourier-box screening and whole-partition movement, including two nontrivial absolute upper bounds. The latter two exercise the exact soft decisions and the affine short-step/smoothing dichotomy in the article. The larger public root-window searches use true FLINT lattice reductions. The smaller same-ticket programs use direct frequency searches and independent true-law comparisons. The 150-bit hard-cut program checks the public branch classification without a full-grid probability calculation. No executable claims a fast factor on arbitrary inputs.

The matching TeX is standalone and rebuilds with standard latexmk -pdf. The main article and these preregistered controls comprise this checkpoint. 
