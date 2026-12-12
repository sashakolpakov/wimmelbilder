# Independent 239-bit forward-rectangle grading

December 12, 2026. This fixes the four cases before executing the new checker and instantiates the parent's registration in `/tmp/20261212-padded-angular-rectangles/protocol.md`.

Use the grading primes

`p=664613997892457936451903530140184963`,

`q=996920996838686904677855295210326351`,

and `n=pq`, `m=2^127-1`, `s=(p-1)/2`, `S=s(s-1)`, `T=2qS`.

The two native integers are `X1=q+floor(R/(s-1))` and `X3=3q+floor(R/s)` for a uniform integer rank `0<=R<T`. Factors and the aligned frame are grading inputs only. This is forward counting, not production sampling or factor discovery.

Use frame A with rows `(1,0),(-1,1)`. Grade the rectangles whose first coordinate is full and whose second coordinate lies respectively in `[0,floor(m/256))` and `[floor(m/256),floor(m/128))`. Since `m>2q`, this second coordinate is the actual difference, with no wrap. Count directly using the three integer variables `R,a,b` and the constraints `0<=R<T`, `0<=R-(s-1)a<s-1`, `0<=R-sb<s`, and the specified difference interval for `2q+b-a`. Compare the native count with the exact three-variable shear law, including the half-weight endpoint at difference zero.

Use frame B with rows `(1-s,s),(-1,1)`, also determinant one. The coordinates are `n+W` and `Delta`, where `W=X1+sDelta-n`. Grade two rectangles with `Delta` intervals `[floor(m/512),floor(m/256))` and `[floor(m/256),floor(m/128))`. Their first coordinate is the cyclic translate by `n` of `[-floor(s/3),floor(s/5))` and `[-floor(3s/4),-floor(s/4))`, respectively. Both axes are restricted.

For frame B write `R=kS+r`, `0<=r<S`, `0<=k<2q`. The two direct native floors show that each interior value `1<=Delta<2q` occurs for exactly one `k` at every fixed `r`. Thus the native count is the difference-interval length times a three-variable `r,a,b` count imposing `0<=r<S`, the two remainder bounds, and `(1-s)a+sb` in the specified `W` interval. Independently, the shear law has `I` uniform in `[0,s-1)`, `B` uniform in `[0,s)`, and `W=I-B`; its difference-interval count times the triangular integer count supplies the comparison. Evaluate the triangular count by clipped arithmetic sums, without scanning either large interval.

The native polytopes are counted with LattE using the half-unit integer padding convention in the prior `shared_gap.py` wrapper. Here the bounded image has four rows and three variables, so the input header is generalized explicitly instead of invoking the wrapper's square-matrix-only interface. Cap each native call at 45 seconds and record any timeout as a limitation, not a passed count. Preserve exact integer counts, the full common rank denominator, and reduced rational probabilities. All four candidate rectangles are fixed here; no factor-return or Haar-reference sampler branch is exercised.
