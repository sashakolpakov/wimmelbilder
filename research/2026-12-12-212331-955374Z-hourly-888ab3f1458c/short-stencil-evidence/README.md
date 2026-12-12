# Reproducing the short-stencil comparisons

Use Python 3 with python-flint. Keep the three scripts in one directory. Each emits the corresponding JSON to standard output.

```sh
python3 -B check.py | cmp - results.json
python3 -B sign_check.py | cmp - sign-results.json
python3 -B normalized_check.py | cmp - normalized-results.json
```

The first comparison grades the small quotient-algebra determinant and the Taylor series against dense rational cyclic inversions. It also checks the width-one formula and the bound for multiplicative ratios. The second counts all direct gcd outcomes at admissible small addresses and at a fixed 239-bit input. The third compares the normalized calculation, which uses just one extra digit modulo the input, with the determinant. The known primes in the second test grade the expected high-order sign. Each coefficient calculation takes only the modulus, difference width, precision and public address or coefficient index.

For one direct computation import `Normalized` from `normalized_check`, then call `Normalized(n, d, B).read(a=a)` for the marked residue, or `.read(j=j)` for the individual coefficient multiplied by the modulus. The routine assumes that n is odd, B is positive and every prime dividing n exceeds d+1. Check the last condition by dividing by the integers through d+1. The marked routine takes a unit a. Dense reference inversions in the first suite run on the small inputs only.

The four protocols record the sequence in which the candidate methods and the finite comparisons were specified. The SHA-256 manifest covers the protocols, programs, declared outputs and this file.
