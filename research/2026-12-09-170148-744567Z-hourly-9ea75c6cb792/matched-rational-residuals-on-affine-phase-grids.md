# Matched rational residuals on affine phase grids

This note acquires certain joint residual weights with cost polynomial in the logarithm of their width. The two operands retain their actual affine-grid correlation. The input maps must have the matching structure stated below; arbitrary unrelated rational maps are not included.

Let \(t\in\mathbb Z^k\) range over a supplied bounded rational polytope in a binary box, and let \(z,w\) be supplied affine root-of-unity phases of \(t\). Additional affine phases and polynomial or rational-product marks are allowed as in [the uniform affine source](growing-dimension-traces-and-sampling-of-affine-rational-products.md). A binary harmonic of a phase is another affine phase: reduce its frequency modulo the modulus. For different moduli pass to their least common multiple, whose bit length is bounded by the sum of the input lengths. Thus \(z/w\), \(zw\), \(z^a/w^b\), and \(z^aw^b\) add at most four affine coordinates and do not charge the numerical harmonics.

For \(\delta>0\), supplied as a positive rational, the primary positive weight is
\[
 W_\delta(t)=\frac{\delta^2}{\delta^2+|R(t)|^2}. \tag{1}
\]
All rational expressions below use their reduced univariate representations. Genuine occupied poles are excluded. Their absence and polynomial-bit denominator guards can be acquired by the exact root-of-unity tests in [the affine product sampler](exact-sampling-of-rational-products-on-affine-cyclic-grids.md); alternatively supply guards. No cancellation between poles on different axes is presumed. Domain restrictions that avoid poles may be supplied as canonical angle intervals or linear conditions before applying the source.

Write \(S\ge2\) for the total input length, numerical univariate degrees, factor occurrences, guard exponents and requested absolute precision, and \(d\) for the parameter variables plus the affine angle axes used after the transformations. Each residual below has an absolute trace algorithm costing
\[
 (2S)^{O(d\log(d+1))}. \tag{2}
\]
In particular, at fixed dimension the cost is polynomial in \(\log^+(1/\delta)\), not in \(1/\delta\). The theorem includes traces under further written linear restrictions, so it retains canonical operands and their prefixes. The nonnegative weight (1) also has an exact normalized sampler with the same expected invoice. Its normalization is justified below, not supplied as an oracle.

**A common fractional-linear map.** Let
\[
 M(u)=\frac{\alpha u+\beta}{\gamma u+\eta},\qquad
 \Delta=\alpha\eta-\beta\gamma ,
\]
with Gaussian-rational coefficients. If \(\Delta=0\), its reduced pole-free value is constant and the difference residual is zero. Otherwise put \(E(u)=|\gamma u+\eta|^2\) on the unit circle. For
\(R=M(z)-M(w)\), the exact identity
\[
 M(z)-M(w)=\frac{\Delta(z-w)}
 {(\gamma z+\eta)(\gamma w+\eta)}
\]
gives
\[
 W_\delta=
 \frac{\delta^2E(z)E(w)}
 {\delta^2E(z)E(w)+|\Delta|^2|1-z/w|^2}. \tag{3}
\]
Each summand of the denominator is a nonnegative product of univariate rational factors on the axes \(z,w,z/w\). This is precisely the positive-denominator contract of [the affine-orbit source](affine-orbit-traces-of-products-of-rational-phases.md), with all guards paid by the reduced univariate factors. It proves (2) without subdividing near a curved level set.

**Cosine coordinates and binary harmonics.** Define \(C(z)=z+z^{-1}\). For unit \(z,w\), the quantities \(a=C(z)\) and \(b=C(w)\) are real and
\[
 C(z)-C(w)=(z-w)(1-(zw)^{-1}),\qquad
 (a-b)^2=|1-z/w|^2|1-zw|^2. \tag{4}
\]
Consequently \(R=M(C(z))-M(C(w))\) has (3) with \(E(z)\) replaced by \(|\gamma C(z)+\eta|^2\), and with its final chord square replaced by the product in (4). These are still univariate factors on the four affine axes \(z,w,z/w,zw\). Replace \(z,w\) by any written binary harmonics independently. The same conclusion applies to the resulting Chebyshev-coordinate differences, with only the frequency bit lengths charged.

This equality test has only the two global alternatives \(z=w\) or \(zw=1\). At \(z=e_n(x)\), \(w=e_n(y)\), it means \(x\equiv y\pmod n\) or \(x\equiv-y\pmod n\). It does not include independently chosen signs at different prime-power factors of \(n\), and therefore does not sample the mixed signs in \(x^2\equiv y^2\pmod n\).

**A positive divided difference with many terms.** A polynomial-size matched family is obtained by taking real rational
\[
 f(x)=a_0+\beta x+\sum_{j=1}^J\frac{c_j}{\lambda_j-x},
 \qquad \beta,c_j\ge0,\qquad \lambda_j\notin[-2,2].
\]
Zero coefficients can be removed. For \(a=C(z)\), \(b=C(w)\),
\[
 f(a)-f(b)=(a-b)K(a,b),\qquad
 K(a,b)=\beta+\sum_{j=1}^J
 \frac{c_j}{(\lambda_j-a)(\lambda_j-b)}. \tag{5}
\]
Every summand of \(K\) is nonnegative on the full real square, because both factors in its denominator have the same sign. Expand \(K^2\) into its at most \((J+1)^2\) ordered products. Each is a nonnegative separable product in \(a,b\), hence a product of univariate rational factors in \(z,w\). Equations (4) and (5) express
\(\delta^2+|f(a)-f(b)|^2\) as a nonnegative sum of such products after adding the two chord axes. This proves (2) with polynomial dependence on \(J\). The distance of a pole from the interval may be exponentially small; its logarithmic guard, rather than its reciprocal distance, is charged. The same proof works on any supplied common real interval outside all \(\lambda_j\), when membership has already been imposed by valid affine-angle panels. No general curved interval pullback is assumed.

**Matched product residuals.** There are genuine product examples. Handle \(c=0\) directly after reduction: the second map is zero, so \(R=0\) and \(W_\delta=1\) on the domain where the first map is defined. For \(c\ne0\), let \(A\) be a nonzero matched map above. The reduced pair \(A(a)\) and \(c/A(b)\) gives
\[
 A(a)\frac{c}{A(b)}-c
 =c\,\frac{A(a)-A(b)}{A(b)}. \tag{6}
\]
Require the denominators of the actual two reduced maps to be pole-free. Clearing the univariate factors in (6) gives the same positive-product denominator; it is not necessary to treat an intermediate reciprocal representation as defined at a removed pole. For example, for a fractional-linear \(A(u)=(\alpha u+\beta)/(\gamma u+\eta)\), the numerator of (1) becomes
\(\delta^2|\gamma a+\eta|^2|\alpha b+\beta|^2\), and the other denominator summand is \(|c\Delta|^2|a-b|^2\).

A different direct identity uses the real Cayley coordinate
\[
 T(z)=i\,\frac{1+z}{1-z},\qquad |z|=1,\ z\ne1.
\]
On the prescribed pole-free domain,
\[
 T(z)T(w)-1=\frac{-2(1+zw)}{(1-z)(1-w)}, \tag{7}
\]
so its kernel is
\[
 \frac{\delta^2|1-z|^2|1-w|^2}
 {\delta^2|1-z|^2|1-w|^2+4|1+zw|^2}.
\]
Only the product angle is added. The target \(-1\) instead gives numerator \(-2(z+w)\) for the residual and therefore a difference angle. The target zero is already separable.

For a general real target \(c\), the cleared Cayley numerator, apart from its sign, is
\[
 H_c(z,w)=(1+c)(1+zw)+(1-c)(z+w). \tag{8}
\]
If \(c\notin\{0,1,-1\}\), this is an irreducible four-term polynomial over \(\mathbb C\): its bidegree is \((1,1)\), and the coefficient matrix has determinant \(4c\ne0\). It is not a Laurent binomial. Over \(\mathbb C\), every nonconstant univariate rational factor of a monomial phase has only Laurent-binomial irreducible divisors. Thus (8) has no such product factorization as a rational-function identity on the two-dimensional torus. This identifies the limit of the displayed factorization route; it is not a claim about arbitrary grid-specific interpolation, canonical-coordinate encodings, or another contraction, nor a claim that every positive-width denominator lacks a different useful representation.

**Guards, normalization, and combinations.** On an occupied point every univariate rational value is bounded above by its coefficient one-norm and acquired denominator guard. Hence \(|R|\le2^{\operatorname{poly}(S)}\) in each stated family, and
\[
 2^{-\operatorname{poly}(S)}\le W_\delta\le1. \tag{9}
\]
After clearing denominators, its new denominator has a lower bound from the \(\delta^2\) term times the squared nonvanishing original denominators. This is a polynomial-bit guard. The source therefore computes unnormalized cumulative sums at every requested precision. A bounded-lattice count decides emptiness and finds a witness when necessary. At any nonempty domain, (9) is a lower bound for the total mass. The single-uniform-number, lazy cumulative comparison of the uniform affine sampler then gives the claimed exact output law; it does not require all conditional cells to have a mass lower bound. Multiplication by a supplied nonnegative pure rational product is also allowed, using that source's support test and witness guard.

Finite sums of the displayed squared residuals, with nonnegative rational coefficients and the same positive \(\delta^2\), are acquired as well: clear their univariate denominators jointly and expand only the written positive product sums. The actual occurrence count, new axes, and any resulting expansion are charged in \(S,d\). An unspecified compressed expansion is not free.

The common Möbius identity was checked independently by the conic branch; the cosine, Cayley and positive divided-difference extensions arose in the paired source audit. These operations retain both coordinates and exact normalized positive laws. Their matching identities locate affine phase coincidences; no useful all-input divisor visibility or \(L_N[1/4,O(1)]\) factorization follows without an additional source.
