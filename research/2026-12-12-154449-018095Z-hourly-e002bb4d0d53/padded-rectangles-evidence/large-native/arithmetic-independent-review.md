# Independent 239-bit forward-count receipt

December 12, 2026. **PASS for the four registered rectangles.** This is an independent finite accuracy check requested by the parent, implementing the large-input part of `/tmp/20261212-padded-angular-rectangles/protocol.md`. It makes no claim about factor acquisition or a general rectangle-counting runtime.

The local `protocol.md` fixed all four cases before execution. With the prescribed grading factors `p=664613997892457936451903530140184963` and `q=996920996838686904677855295210326351`, the native modulus has 239 bits. The public residue modulus is `m=2^127-1`.

Put `s=(p-1)/2`, `S=s(s-1)`, and `T=2qS`. Direct common-quantile ranks give

`X1=q+floor(R/(s-1))`, `X3=3q+floor(R/s)`, `0<=R<T`.

The native LattE model uses the integer variables `(R,a,b)` and the two literal floor remainders. The first two cases restrict `Delta=X3-X1` and leave the other frame coordinate full. They are counted on the entire rank interval, without a distributional approximation.

For the second frame, write `R=kS+r`. The direct floors give `Delta=2q-k-e`, where `e=floor(r/(s-1))-floor(r/s)` is either zero or one. For every interior difference, each `r` has exactly one valid `k`. Also

`W=X1+s Delta-n=(1-s)floor(r/(s-1))+s floor(r/s)`.

Thus the two genuinely joint rectangles reduce to a three-variable native floor polytope on `0<=r<S`, multiplied by the number of selected interior differences. This reduction is explicit; a generic five-variable count was not attempted.

The independent shear calculation uses `I=r mod(s-1)` and `B=r mod s`. Their joint values are uniform on the Cartesian rectangle by CRT, and `W=I-B`. For each interior `Delta`, all `S` such values occur. At `Delta=0` only negative `W` occurs; at `Delta=2q` only nonnegative `W` occurs. The checker counts these three-variable `(Delta,I,B)` regions with clipped arithmetic sums. This includes the endpoint correction in the first rectangle. All probabilities are exact rational numbers with common unreduced denominator `T`; `results.json` preserves each full numerator and denominator as well as its reduced fraction.

Both frames have determinant one modulo `m`. Frame A is `((1,0),(-1,1))`; frame B is `((1-s,s),(-1,1))`. There are two rectangles in each frame, and both axes are restricted in both frame-B cases. Since `m>2q` and `m>2s`, the registered angular intervals have the stated unambiguous difference/noise interpretations.

All four native counts exactly equal the shear counts. All four LattE calls completed within their registered 45-second limits. A fresh replay was byte-identical:

```sh
python3 -B check.py /tmp/20261212-angular-fixed-lag/latte-env/bin/count > replay-results.json
cmp results.json replay-results.json
```

The LattE input follows the half-unit padding of the earlier `shared_gap.py`. The header uses the actual three-variable dimension because these bounded native polytopes have four constraint rows. Each output is checked against both the LattE result file and stdout.

Frozen artifact SHA-256 values:

- `protocol.md`: `9173324a59fd8def33bd1821fea7cd1c0363ba22035b51d66dea88e30b637be8`
- `check.py`: `39bc6d887efc2cfe8b9619fe387c3012138459d33a5464e57ee72592c9545efa`
- `results.json` and fresh `replay-results.json`: `7e28b01c450c0840c29072b07c37f765ee9aa109cbec3ffc8c27fef14ed8b8ca`

The factors and deliberately aligned frame are grading inputs. This suite does not invoke the production sampler, factor-return branch, or Haar-reference branch, and does not extrapolate the observed runtime to arbitrary frames. It supplies the requested independent forward-count controls only. All files in this receipt are public-clear; no manuscript or Git state was changed.
