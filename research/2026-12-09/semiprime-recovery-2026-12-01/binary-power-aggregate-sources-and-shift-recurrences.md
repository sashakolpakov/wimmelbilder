# Binary-power aggregate sources: a scoped audit

The [explicit bank](/Users/sasha/rumor/semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md), reviewed at SHA256 `07cdab93f65911af8ed56060e878da92db5eacad487cb81a5369285ba42ec944`, has at most 36 affine reciprocal factors with powers of binary length O(L), numerical size 2^O(L), and

    log Phi(X,Y) = -96(L+1)(XY-N)^2 + e(X,Y),

with uniformly bounded error. The needed operation is an absolute-error approximation to the sum of Phi squared on the same operand pairs and prefixes. No inspected active source prices it polynomially in binary power lengths. This is a source-contract finding, not an impossibility theorem.

## What the inspected sources pay

* The [complex-affine polygon supplier, lines 17 and 35–60](/Users/sasha/rumor/semiprime-recovery-2026-12-01/complex-affine-reciprocal-measurements-on-lattice-polygons.md:17) charges numerical powers. [THRESHOLD_PRODUCT_TRANSFER, lines 22–35 and 78](/Users/sasha/morerumor/THRESHOLD_PRODUCT_TRANSFER.md:22) retains degree K=k(B+1) for total power k on a compatible written graph.
* [RATIONAL_CARRY_PROJECTION, lines 7–15](/Users/sasha/morerumor/RATIONAL_CARRY_PROJECTION.md:7) prices recurrence powering polynomially in log p and the actual degree d of acquired finite-characteristic rational expressions. No small d for this bank is supplied. [FROBENIUS_PAIRED_RANGE_PARITY, lines 3–14 and 18–26](/Users/sasha/morerumor/FROBENIUS_PAIRED_RANGE_PARITY.md:3) compresses cyclic ranges using characteristic-two cancellation with charged sparse defects; it does not retain real attenuation.
* [Rational Gaussian acquisition, lines 13–38 and 45–95](/Users/sasha/rumor/wimmelbilder/notes/rational-gaussian-theta-acquisition.md:13) evaluates two-dimensional lattice Gaussians with positive-definite rational quadratic decay, quadratic phase and fixed-degree weight in polynomial binary input length and precision, even with ill-conditioned metrics. Normalized theta evaluation avoids separately forming huge factors. Here the decay is quartic. Adding Z=XY introduces an unsupplied nonlinear constraint; a quadratic-phase evaluator at each frequency does not acquire its frequency integral.

## Dense shift recurrence for the actual bank

Fix a permitted integer X and discard its nonzero Y-independent factors. Then

    f(Y) = c product_nu (alpha_nu Y + beta_nu)^(-E_nu),

where c and all active alpha_nu are nonzero and E_nu>=2^(4m), m=3L+10. The Y^4 term ensures an active factor. The numerator is constant, so poles cannot cancel; merged poles have their orders added.

Suppose sum_{j=0}^r p_j(Y)f(Y+j)=0 as rational functions, with polynomial p_j over C, not all zero. Let j* be the largest active index and rho an original pole of minimal real part. At rho-j*, any other active shifted term would require an original pole rho-(j*-j), with smaller real part. Thus only the j* term has a pole there. Its coefficient must vanish to that pole order, giving deg p_j*>=2^(4m).

Nevertheless f'/f supplies a first-order differential equation whose coefficient degrees are bounded by the number of affine factors and whose coefficients have polynomial binary length. Compact differential data therefore need not supply a cheap dense polynomial-coefficient shift recurrence. This argument does not cover finite-window identities, circuit-encoded coefficients or approximate recurrences.

There is also no rational antidifference. All powers are even, so f is positive at real nonpoles. The negative Y^4 term supplies real poles. Every real pole is an integer: the roots are ell=±2^m, with Y-slopes ±1 and integer offsets. Pole orders are even and leading Laurent coefficients positive. At the maximum real-pole order their sum in the integer shift orbit is positive. For rational R, coefficients of each fixed Laurent order in R(Y+1)-R(Y) telescope to zero on every orbit. This is the necessity direction of [Chen–Singer, Definition 2.3 and Proposition 2.5, printed p.115](https://singer.math.ncsu.edu/papers/YAAMA1465.pdf#page=6). The conclusion permits complex rational R; finite definite sums and other representations are outside its scope.

## Continuous logarithmic cancellation

The [FLINT hypergeometric documentation, Numerical integration, lines 364–381](https://flintlib.org/doc/algorithms/special-functions/hypergeometric.html#numerical-integration) centers sums of logarithms and cancels large linear terms before rigorous quadrature. Its examples are one-dimensional hypergeometric integrals with stated parameter conditions. This is an actual stable-evaluation operation, not a discrete two-operand lattice sum or a uniform binary-parameter complexity theorem for arbitrary log products. Its [bit-burst section, lines 287–291](https://flintlib.org/doc/algorithms/special-functions/hypergeometric.html#the-bit-burst-algorithm) uses a holonomic differential equation and local Taylor recurrences; it does not acquire an affordable summation equation for Phi.

The remaining dependency is the joint quartic-Gaussian or binary-power sum with certified absolute error. No general complexity lower bound or all-input quarter-exponent result follows. This was a symbolic source audit with no target runs or simulations.
