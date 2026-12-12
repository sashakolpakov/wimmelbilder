# Replaying the full and paired direction controls

The two protocols were frozen separately. From this directory, using Python 3 and python-flint 0.9, run

    python3 -B check.py > replay.json
    cmp replay.json results.json
    python3 -B antipodal_check.py > antipodal-replay.json
    cmp antipodal-replay.json antipodal-results.json

check.py computes the complete integer template using a cyclic polynomial multiplication and compares every table entry to literal integer sums on the stated small arms. Its all-address fixture constructs signs from known native factors and gives only the signs and prime addresses to the blind verifier. The 88-bit fixture deliberately mimics incorrect translated templates on every native exceptional arm. In these concrete fixtures the retained local squared residues are singletons, so error-correcting rational reconstruction suffices. The general monic CRT list algorithm is not exercised.

antipodal_check.py imports the same exact table constructor. Its first fixture minimizes the retained absolute mass by choosing the smaller absolute value at each opposite pair. For the hostile synthetic records the blind decoder uses only agreement with the displayed labels, with no input flag disclosing their selection convention. Its 239-bit run checks eight local arms only. The separate n=35 fixture generates actual outer primes and supplies the directions using its known factorization. Neither executable obtains the hypothesized native sign direction from a bare composite.
