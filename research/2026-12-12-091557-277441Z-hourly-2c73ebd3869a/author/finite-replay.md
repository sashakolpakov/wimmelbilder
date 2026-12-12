# Finite replay of shared Jacobi readings

The release candidate is `jacobi-shift-panels-on-a-shared-polynomial-difference.md`, SHA-256 `98fa7498231acd8c4754270f0c6dad200ba2cab5a56791034dd414536744d296`. The standalone script `check.py` has SHA-256 `4693f181f63ac53d96a34570bb05f917e02e53464145a54f2d537a743602319b` and uses Python 3 and SymPy. Run it with `python3 check.py`.

The run checked 3,050 complete-sum identities by summing over every residue of 11 odd moduli, including prime powers and mixed exponents. It checked the three-colour urn probability bound at its maximizing multinomial probabilities for all 363 triples of counts of sizes 1 through 11.

A four-query adaptive example at arity ten included the unshifted Jacobi symbol, a polynomial chosen using its value and two multiplicatively dependent tests. Exact field block counts, followed by CRT, give the following total variation distances to the three-case model, rounded only for display.

| Modulus | Distance |
| --- | --- |
| 221 | 0.12554205 |
| 1147 | 0.07493113 |
| 4757 | 0.03345875 |
| 11663 | 0.02287320 |
| 35557 | 0.07531044 |

The distances apply to this one test. The proof controls the whole allowed class of adaptive clients. All checks are reproducible from the script without posterior sampling.
