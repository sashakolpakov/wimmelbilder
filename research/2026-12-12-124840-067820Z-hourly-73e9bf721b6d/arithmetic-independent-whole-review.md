# Independent review of balanced-prime grid coverage

Public-clear whole-proof and replay receipt for `balanced-prime-coverage-of-coarsened-quadratic-grids.md`, 7914 bytes, SHA-256 `4d87570d8d9466083bde7b2ce61e99ea30204274401f07992853048b1bb2c4ba`.

Result: PASS. I read the complete final source and checked the fixed-pad population bound, preset-list and gcd qualifications, lower bound, arbitrary input-dependent small-cofactor bound, and the weighted Fermat inversion. No correction is requested.

The exact gap condition gives (1). With H<=X/8 it puts every successful slope d/e in [1/2,3]. Choosing the largest prime-power divisor of a fixed pad only enlarges the accepted gap. After removing that full prime power, for each divisor of the remaining R there is at most one admissible exponent: the ratio step is at least nine and the allowed ratio interval has endpoint ratio six. Distinct prime ratios are reduced fractions separated by at least 1/(4X^2). The resulting bound is tau(R)+O(XH*tau(R)/sqrt(R)); tau(R)<=2sqrt(R), together with its uniform subpower bound for R<=X^C, proves (2). The preset-list and noncoprime-exit qualifications have the claimed counts. The lower bound uses only the total number of primes in the broad interval and Cauchy--Schwarz; it does not assume a prime-density theorem in the short pieces.

For fully adaptive pads, after making P the full power of its prime, the reduced denominator is at most R on the nonnegative-exponent side, while the reduced numerator is at most R on the negative-exponent side. The ratio bounds therefore imply height h<=3R in both cases. There are at most 2h possible reduced fractions of height h. Each actual R is at least h/3, so all its possible windows are contained in the common enlarged window used in (4). This justifies counting the whole input-dependent family without enumerating its pads.

For (5), writing d=g*a and e=g*b gives g^2*a*b=P*R and

`(a*p-b*q)^2 <= 4F*a*b/R`.

Dividing by `(a*p+b*q)+2sqrt(a*b*n) >= 4sqrt(a*b*n)` proves the first excess bound. The height inequality gives sqrt(a*b)<=3R. Every successful integer sum is therefore among the stated `floor(3F/sqrt(n))+1` candidates beginning at ceil(sqrt(4*a*b*n)). This includes the endpoint and zero-discriminant cases. Trying both signs, checking divisibility by 2a, and verifying the resulting proper divisor is sufficient. Enumerating the O(Y^2) slopes and these sums gives the displayed bit-work bound from n,F,Y alone, with no supplied pad or factorization. The negative certificate is restricted to the stated balanced semiprime and coprime-pad promises.

I read and freshly replayed both standard-library checkers. Each replay matched its frozen JSON byte-for-byte:

- Independent fixture `check.py`: SHA-256 `94338cf14c2fe59e2ef324bd2ee5364dedaa3c7e61318845ef7e20509c1bcd8d`; `results.json` and `replay.json`: `934bd6b88da7c3014883863096b58f1bc9dfb2062a299f2518fa128102822b69`. It checks 663390 allocations on 210 balanced semiprimes, finds 925 useful allocations, and recovers a verified factor on all 122 distinct covered inputs.
- Author fixture `/tmp/semiprime-fixed-grid-coverage/check.py`: `ed974dc320626eecd974c1f92036e29a689e441ecd5b39bf639b804e4d9f5bb7`; `results.json` and fresh `arithmetic-replay.json`: `face8d0e36af5ae13c190c06c1695edb6bbff8fefae2102f1a7f789774b00627`. Its 36 pads, two size bands and three budgets give 1239 useful allocations and 429 covered input-budget cases, all recovered by the weighted-discriminant algorithm.

These finite results agree with the final manuscript. They validate the finite reductions and formulas, not the asymptotic population estimates. No manuscript or Git state was changed. This receipt and the replay may accompany the public evidence.
