# Conjugate elliptic shell: independent reference-field evidence

These files are public-clear for the parent-authorized conjugate-shell
checkpoint. The original protocol preceded that authorization and retains
its original statement that it requested no archive. No private research
notes, downloaded reference PDFs or unrelated files are included.

Run with the Python standard library:

```sh
python3 -B check.py > replay.json
cmp results.json replay.json
python3 -B tensor_check.py > tensor-replay.json
cmp tensor-results.json tensor-replay.json
```

The original suite checks 2,761 allowed ordered split pairs over nine known
prime fields, 189 canonical conjugate curves, 17,475 affine Frobenius images
and 27 scaled quaternion Gram identities. Both special invariants 0 and
1728 are excluded from this finite geometric cohort.

The separately registered tensor supplement independently counts points
over F(q²) for all 137 allowed prime-field canonical models. It checks all
2,761 ordered pairs by exact rational Hom matrices and integer Sylvester
resultants, and checks 189 conjugate-curve zero discriminants. The 2,180
certified nonisogenous pairs with q>16 have nonzero discriminant modulo q.
Six ordered nonisogenous pairs at q=5,7,11 have zero discriminant modulo q;
these are reported explicitly and lie outside the theorem's sufficient
cutoff. Both outputs have reproduced byte-for-byte.

All native primes, traces and class labels are known reference data. The
geometric classification invokes the mathematics of the manuscript; the
checker does not construct isogenies between curves of the same class.
Neither program computes hidden native Frobenius, a modular-polynomial
product over an unknown prime range, or a quarter-time shell contractor.
The controls assert no lift over a prime-power coefficient ring.

The separate public modular-polynomial evaluator is maintained and reviewed
in another evidence bundle. Its numerical counts were compared against the
manuscript in the whole-file receipt; it is not part of this code inventory.
