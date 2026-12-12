# Conic height and parameter checks

The [four companion papers](../../research/2026-12-12-030026-435317Z-hourly-84d1b3756774/INDEX.md) give the proofs behind these checks. The two catalogues below use positive primitive coordinate triples ordered by the largest coordinate. The first 32 points of each held-out channel include all ties at its cutoff.

## Published numerical results

| Input | Complete range | Proper coordinate gcds |
|---|---|---|
| Selected conic at \(N=4087\) | All 18 triples through height 29,797,885,831,992 | Ranks 4, 5, 9, 11, 18 |
| First held-out row at \(N=21353\) | First 32 triples in each of three channels | 4, 1, 0 points |
| Second held-out row at \(N=21353\) | First 32 triples in each of three channels | 0, 1, 3 points |

Both held-out rows came from the same modulus. The construction of the two eligible input rectangles used the known factors. The subsequent point enumeration used the conic coefficients. No larger modulus in that collection supplied an eligible rectangle. The counts therefore measure these six specific conics. The standalone implementation reproduces the six fixed cutoffs, all 192 triples and their gcds. [Held-out implementation](public-six-conic-height-replay-20261212.py) · [Results](public-six-conic-height-replay-results-20261212.json) · [Replay and provenance](public-six-conic-height-replay-provenance-20261212.md)

The independently regenerated 4087 catalogue also provides the input for the coordinate-batch comparison. In the specified slice through the full height cutoff, the only parameter is \(j=-4\), with coordinate gcds \((1,67,61)\). Over the separate range \(0\leq j<32\), the three product gcds are 61, 4087 and 67. The middle product includes leaves with both prime divisors. [Complete catalogue](replay_six_prime_conic_4087.json) · [Coordinate-batch output](replay_conic_coordinate_batch.json)

## Running the checks

From this directory, the following checks use Python 3's standard library.

```sh
python3 replay_six_prime_conic_4087.py
python3 replay_conic_coordinate_batch.py
python3 check_six_prime_conic_smith_content.py smith-public-conic-fixture.json
python3 check_conic_parameter_short_lifts.py
python3 check-haar-small-pell-norm-windows.py pell-replay.json
python3 conic-batch-product-algorithm-check-20261212.py
```

The public Smith fixture uses the independently regenerated 4087 point and seed. The check covers all 32 content divisors, 210 primitive parameter checks and one tangent return. The original 72-conic verification used a locally reviewed fixture. [Public fixture](smith-public-conic-fixture.json) · [Public fixture receipt](smith-public-conic-check.json)

The planted rational slope check requires `python-flint` and `sympy`. Run `python3 check-projective-binary-quadratic-windows-20261212.py` to reproduce the scaled lattice determinant, reduced norm and the direction \((7,5)\). The finite exhaustive check of the Pell-type bound works on twelve small parameter choices. [Rational slope results](check-projective-binary-quadratic-windows-20261212.json) · [Pell-type bounds](check-haar-small-pell-norm-windows.json)

The batch-product algebra check records 300 block-product cases and 48,960 tests of the factor-or-empty-leaf guarantee. It writes its JSON output to `/tmp/conic-batch-product-algorithm-check-20261212.json`. [Batch algorithm tests](conic-batch-product-algorithm-check-20261212.json)

[File sizes and SHA-256 hashes](EVIDENCE.json)
