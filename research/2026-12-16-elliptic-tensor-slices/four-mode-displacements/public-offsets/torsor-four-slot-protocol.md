# Four torsor curves on one product section

Freeze the first four published modulus-derived genus-one programs, the odd clock lcm(1,3,…,255), 32 odd index multipliers per curve, and the four-slot section before running the panel. Divide each live abscissa by its own curve parameter b. Each quotient is a square at both native primes. Compare products on the first two lines against scaled products on the last two lines. Use two written scales, the independent domain-separated Jacobi-negative unit from arm zero of the bilinear test and the Jacobi-negative coefficient d of the first torsor. The latter tests a deterministic link to the first curve. Apply both scales to the same indexed independent-square control. Reject nonunit charts and credit proper divisors from trajectory construction separately.

The decimal-only input file contains the three existing 28-input panels and 96 ordinary smaller products. The runner receives only these decimals and labels. The label is used for reporting and does not enter the arithmetic. Each scale covers at most 1,048,576 depth tuples per input, evaluated as a monic polynomial on the list of right-hand products. Record the product gcd and recover any witness by direct modular substitution. Test all 15 proper restrictions to that witness by replacing omitted normalized coordinates by one. This local check concerns the particular witness.

Run with the workspace FLINT Python and capture the JSONL stream.

```sh
python3 torsor-four-slot-section.py torsor-four-slot-inputs.jsonl > torsor-four-slot-rows.jsonl
```
