# Translated Kummer and native Frobenius controls

Run with the Python standard library:

```sh
python3 -B check.py > replay.json
cmp replay.json results.json
```

The frozen protocol precedes the experiment. The program enumerates the entire
curves `y^2=x^3-34^2*x` over 59 and 79, including infinity and all 2-torsion.
It checks all 30,000 entries of the six translated Kummer sign matrices and
728,000 group associativity triples. The group orders are 60 and 80; the three
Kummer signs have four equally sized joint classes, and their common kernel
equals the doubles subgroup of order 15 and 20. Each individual translated
matrix has rank one. The stored special values explain why assigning ordinary
character zero at a torsion point would give a different statement.

The `n=77,a=2` control uses known 7 and 11 only as reference fields. Native
Frobenius has CRT coefficient 43; the ordinary public exponent gives 25. All
170 elements of the two native quadratic algebras satisfy their local
Frobenius formula. Modulo 77, `(1+T)^77=41+29T`, whereas `1+T^77=1+25T`.
Thus public composite powering is not this native linear Frobenius map.

The final nine controls merely count monomials in symmetric powers and in a
specified involution-fixed subspace. They do not assert that every occurrence
of the word 'mode' means that subspace. No experiment acquires a hidden-prime
character, produces a factor-sensitive native matrix from the bare modulus,
or establishes all-input concentration in the target running time.

Public archive inventory: `protocol.md`, `check.py`, `results.json`, this
README, `arithmetic-independent-whole-review.md`, and `manifest.json`.
Generated replay files are not part of the inventory.
