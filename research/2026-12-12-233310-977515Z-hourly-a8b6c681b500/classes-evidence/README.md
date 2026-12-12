# Finite coherent binomial class and tail controls

Run these commands from this folder with Python 3, using python-flint for the first checker.

    python3 -B check.py | cmp - results.json
    python3 -B broad_check.py | cmp - broad-results.json

The small rational populations and Gram systems check near-coincident, repeated and exactly cancelling frequencies. The small-class inequality has a conservative absolute constant; the second separate protocol gives rigorous binary-size examples where the explicit inequality is below one. Rounded ratios and leverage values in the JSON are descriptive. The endpoint checks themselves use exact rational linear algebra. The native interval tests use the published portable factor-or-clear verifier and accompanying quadratic-ring product library, copied verbatim for a standalone replay. Those two helpers are archived at commit 79f69ad9b748159ee0f301ae3d5e0514d474f552 in the affine and native product evidence. Neither check estimates the frequency of successful inputs to factoring.
