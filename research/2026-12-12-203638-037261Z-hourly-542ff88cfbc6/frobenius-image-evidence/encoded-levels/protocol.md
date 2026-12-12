# Fixed arithmetic replay of encoded modular levels

This control freezes a replay after exploring the same examples. Its fixtures and hit counts are disclosed here. There is no held-out sample. Check a proposed exact obstruction at the fixed public input n=35, t²=22, j=5+31t. The public evaluation receives n, the quadratic parameters, and a chosen public coefficient table. Known native fields are used separately to verify the explanation. The finite test does not implement an unbounded-level evaluator.

1. Use the complete reduced triangular coefficient tables for levels 35 and 55 and the exact smaller tables for levels 5, 7 and 11 from the previously published archive. Evaluate the symmetric scalar in the public trace and norm. At the fixed input, require residues 20 and 1 for levels 5 and 35.
2. Compute the curve point counts directly in the two explicit native fields. At 5 the field has t²=2 and j=t. At 7 its two sites have j=1 and 2. Check traces −6, −3 and −4, respectively. Enumerate all two-by-two matrices over the field of seven elements that commute with a companion matrix of characteristic polynomial X²+6X+25, and retain the complete rank distribution.
3. At each native prime for levels 35 and 55, exhaust the quadratic field. Compare the public evaluated scalar to the norm of the coprime native-level diagonal by a separate polynomial calculation, and retain both misses and hits. The exploratory hit counts were 4/25 and 4/49 for level 35, and 3/25 and 3/121 for level 55. These count points in the entire field, including the embedded prime field and exceptional j-values.

Run `python3 -B check.py` from the bundle. All arithmetic is exact and uses the Python standard library.
