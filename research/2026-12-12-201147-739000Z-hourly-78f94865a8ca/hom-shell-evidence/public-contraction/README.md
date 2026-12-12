# Conjugate evaluation of classical modular polynomials

The production command takes an odd composite modulus, a unit discriminant, the two coefficients of a quadratic-algebra element and a prime-level cutoff. For example, use `python3 -B hecke.py 493 3 7 2 13`. The output contains the residue at every chosen level, the product and its gcd with the public modulus. Its only arithmetic inputs are the displayed public integers and coefficient files. The known factors used for local grading appear in the checkers. For (X=a+b\sqrt D) and (Y=a-b\sqrt D), a pair of distinct exponents (i>j) contributes ((XY)^j(X^{i-j}+Y^{i-j})). The power sums follow a two-term recurrence in the trace and norm. Diagonal exponents contribute a single ((XY)^j).

## Replays

Run from this directory with standard-library Python 3.10 or later.

```sh
python3 -B check.py | cmp - results.json
python3 -B diagonal.py | cmp - diagonal-results.json
python3 -B diagonal.py --fetch | cmp - diagonal-results.json
```

The first two commands use only the archived files. The third also downloads and rechecks the original full coefficients for levels 35 and 55. It compares their lengths, digests and every reduced coefficient with the archived numerical snapshots. The level-65 download exceeded the registered two-MiB limit. The offline snapshots store all nonzero coefficients modulo their public levels and are sufficient to evaluate the original polynomials modulo those levels. The independent scalar checks in `diagonal.py` use the two known prime-level tables, Sylvester determinants and the two native Kronecker congruences. Their grading factors are separate from the direct public-level evaluation.

## Coefficient provenance

The six short prime-level files preserve Sutherland’s published integer coefficients. His table supplies one triangle of each symmetric polynomial and requests citation of the relevant computational papers. The two composite-level snapshots contain integer residues computed from his published tables. The file `tables.json` records the source URLs, byte counts, hashes and size-limit decision. [Andrew V. Sutherland, Classical modular polynomials](https://math.mit.edu/~drew/ClassicalModPolys.html). [Bröker, Lauter and Sutherland, Modular polynomials via isogeny volcanoes](https://arxiv.org/abs/1001.0402). [Bruinier, Ono and Sutherland, Class polynomials for nonholomorphic modular functions](https://arxiv.org/abs/1301.5672).

All fixtures and cutoffs are finite. For each cutoff the output separately reports whether direct trial through the same bound would find a divisor. A zero at a covered inert characteristic and an incidental small isogeny before that characteristic are distinct events. On an arbitrary input, evaluating every level up to the square root requires a numerical-size menu. This experiment does not implement a compressed evaluation for that menu or an algorithm for acquiring the single diagonal scalar at large levels.
