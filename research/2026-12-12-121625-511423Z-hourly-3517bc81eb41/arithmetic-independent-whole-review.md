# Independent whole-proof review and exact finite regression

PASS for `shift-averaged-energies-of-quadratic-sums-and-factor-recovery.md`, 11,027 bytes, SHA-256 `5b2158c7cfd304d483d49567d686c0341e6c0bf5776948c621926b6c5b733d2a`.

I read the whole manuscript, the cited fixed-order angle-grid construction, the full-modulus quadratic root-window proof, and the marked quadratic-phase polygon source. I independently checked equations (1)–(6), the nonunit/common-multiplier case, constant-error padding, cube-layer splitting, and the distinction between specified-pair acquisition and an unacquired multiplier average. This receipt is public-clear. No source manuscript or Git state was changed.

The common-multiplier identity follows either from the expanded r=x-y sum and parity folding or from Parseval: for d=gcd(t,n), the supported Gaussian frequencies are multiples of d and their parity Fourier energy is d^-2. This includes t=0 and all odd prime powers. The local cyclic order sum gives J(p^e)=(p^(2e+1)+1)/(p+1), with J(n)<n^2. The manuscript's u>=8w padding makes the recovered integer's error at most1/6, hence rounding is safe.

The all-input splitting trial is valid on the actual six-dimensional quotient algebra. At a prime with Phi6(p)|K, the irreducible cubic/quadratic tensor is a field and all Kth powers have coefficient rank at most one. K is odd, so at every other odd prime the Kth powers in a split field-coordinate matrix retain at least two possible nonzero values. The rank test separates with absolute positive probability; for primes at least5 the displayed local events alone give a lower bound greater than1/2048. Saturation retains full prime powers and the cube layers decrease total bit length geometrically. The factors used in that proof are not algorithm inputs. The moment evaluator remains an explicit source assumption.

For the independent two-time mean, subtracting the ordinary roots leaves exactly the two mixed-root parity signs. Their squared mean is 2+2rho_n(av)=4-8||[(a/2)v]_n/n||. Both the unit-a and distinct-prime-semiprime qualifications are required. The quadratic-window cost then follows from the stated constant-slope inverse.

For equation (6), completing the frequency-k Gaussians gives the phase (u^-1-t^-1)k^2/4+(u-t)a^2/4, and their scalar product is n Jacobi(tu,n), also at repeated prime powers. The inverse-lag relation gives u^-1-t^-1=h. The compensation cancels exactly the multiplier-dependent phase and sign. The two-gcd rejection probability and the binary precision guards are polynomially bounded as stated. An uncompensated or independently averaged reading does not follow from this compensated identity.

## Independent finite controls

The protocol was saved before the first execution; equation (6)'s case list was added before that execution after the manuscript arrived. The standard-library checker uses exact integer polynomials modulo cyclotomic polynomials, exact rational arithmetic and explicit finite field/tensor arithmetic. It uses no floating-point exponential comparisons. Two executions produced byte-identical JSON.

- 2,493 complete-shift trace cases at every odd n from3 through49, all multipliers and the declared offsets.
- 127 exact divisor-sum/gcd-average comparisons and336 perturbed padding recoveries. These fixtures use the stronger declared u>=64w guard and errors +/-1/8; the manuscript's u>=8w, error1 guarantee was checked algebraically above.
- 288 exact independent-time mixed responses on15,21,35,55,77.
- 3,060 exact checks of equation (6), including n=9,25,27,45, with both a and c nonzero.
- 32 Phi6 divisibility cases; all15,625 elements of one irreducible cubic-times-quadratic tensor over F5 had rank at most one after exponent21.
- Two625-matrix split controls: each had480 nonzero powered determinants; conditional on all four entries nonzero,192 of256 were nonzero, at exponents1 and3.

These are finite identity and local-law controls. They do not implement the asserted external polygon algorithm or supply the missing full multiplier average, and they are not an asymptotic factoring benchmark.

## Artifact bindings

- `protocol.md`: 2651 bytes; SHA-256 `4440782acc412bb2f9a79a072278bd186d38a7f5604340fb35e957ed1fefba6a`.
- `check.py`: 6768 bytes; SHA-256 `a6f533acbd481a19d442d38b658b1ae5f75600e44a53b7c128a41c4556bc335f`.
- `results.json`: 850 bytes; SHA-256 `eea5bb5e70e03b36a70b6ef5d25be3a2d8636711c9c26376ba3ecae93e5c69fa`.
- `replay.json`: 850 bytes; SHA-256 `eea5bb5e70e03b36a70b6ef5d25be3a2d8636711c9c26376ba3ecae93e5c69fa`.
