# Exact Legendre common-component controls

These public-cleared numerical controls accompany the native-Frobenius discussion. They verify forward identities with the native characteristic supplied as reference data. They do **not** extract a common component from the two short circuits over an unfactored modulus.

Run with Python 3 and `python-flint`:

```sh
python3 -B check.py > replay.json
cmp replay.json results.json
```

The author used `/Users/sasha/.venvs/global/bin/python3`. The script itself has no machine-specific imports or paths. Two fresh-process executions of the final code produced identical output.

For the Legendre curve `y^2=x(x-1)(x-lambda)`, the binary slope ladder computes `F=x([n]P)` and `G=y([n]P)b_n(P)` as reduced rational functions of x. The known-field grading computes `W=x([n/p]P)^p`, removes exponent multiples of p from the characteristic-index pair to obtain U,V, and checks `F=U(W), G=V(W)` exactly. Removing exponent multiples is an explicitly characteristic-dependent reference operation. In particular the script does not infer p from n.

All 11 fixtures passed. Seven base-field cases include n=35 at both native primes and the repeated-prime index n=25. Four extension-field cases use a genuinely non-base Legendre parameter. For `F_25=F_5[a]/(a^2-2)`, `lambda=a` gives `W(lambda)=4a`, not a. For `F_49=F_7[a]/(a^2-3)`, it gives `W(lambda)=6a`, not a. Every fixture verifies the degrees `n^2,2n^2,n^2/p` and the normalized values at 0,1,infinity and lambda. These are regular rational-map values after cancellation; they do not license substitution into an unreduced circuit at a chart pole.

The shared-output fiber is tested explicitly. At p=5, lambda=2, the outer numerator gcd for `U(X)=V(X)=0` is

`X (X^2+2X+3)`.

It has three distinct geometric roots, whereas the desired component value at the marked input is just zero. In `F_25` the other two roots are `4+3a` and `4-3a`, with `a^2=2`. At p=7, lambda=2, the same gcd is `X^4`: there is one geometric root but excessive multiplicity. For n=35 the original common-output fiber degrees are respectively 735 and 700, while the W-zero fiber degrees are 245 and 175. Thus a marked output fiber gcd is not the normalized right component. Scans of all 165 outer field addresses also record ordinary degree-one fibers in every fixture; no generic extraction complexity is inferred from this finite scan.

The protocol discloses five earlier exploratory base-field cases. The extension fields, additional n=35 cases and fiber grading were registered before their mathematical runs. The first implementation run stopped because this python-flint version treats its scalar zero as truthy; scalar tests were corrected to explicit equality with zero. No fixture or mathematical assertion was removed. The final code also records the outer gcd coefficients and distinct-root counts, refining the preregistered multiplicity report.

The archive inventory is exactly `protocol.md`, `check.py`, `results.json`, this `README.md`, and `manifest.json`. Scratch output and interpreter caches are excluded.
