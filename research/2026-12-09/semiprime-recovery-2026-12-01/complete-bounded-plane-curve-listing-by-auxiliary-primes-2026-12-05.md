# Complete bounded plane-curve listing by auxiliary primes

Let \(F\in\mathbb Z[X,Y,Z]\) be a homogeneous form of degree \(d\ge1\), irreducible over \(\mathbb Q\). Given an integer \(H\ge1\), there is a Las Vegas algorithm that lists every rational point of \(F=0\) of projective height at most \(H\). Height is the maximum absolute coordinate of a primitive integer representative. If \(\ell(F)\) denotes the written coefficient length, the expected bit work is
\[
                    H^{2/d}\operatorname{poly}(d,\ell(F),\log(H+1)).       \tag{1}
\]
The algorithm accepts an equation and a height bound. It acquires every residue class it uses, handles the geometrically singular points separately, and returns primitive representatives with a fixed sign convention. All returned points satisfy exact integer checks. Randomness affects the running time.

Heath-Brown uses a bank of primes to cover bounded smooth points and a derivative equation for singular points. Here the prime bank and every residue class are computed, and each smooth class is handled by the coefficient lattice of the local listing theorem. Elkies gives a constructive result for a fixed curve and divisor with a height exponent \(2/d+\varepsilon\). The bound (1) tracks the written size and numerical degree of the supplied equation. [Heath-Brown, Lemma 4 and its application](https://arxiv.org/pdf/math/0405392#page=15) · [Elkies, Theorem 3](https://arxiv.org/pdf/math/0005139#page=11) · [Smooth-class listing](listing-plane-curve-points-in-a-smooth-residue-class-2026-12-05.md)

## Prime size and coverage

Divide \(F\) by the content of its coefficients. The reduction of the resulting primitive form is nonzero at every prime. Set
\[
  D=\max\{d,\lceil\log_2(H+1)\rceil\},\qquad
  g=\frac{(d-1)(d-2)}2,\qquad r-1=dD-g.
\]
Here \(r\) is the coefficient lattice rank in the smooth-class theorem. Since \(D\ge d\), one has \(g\le d^2/2\) and \(r-1\ge dD/2\), including \(d=1\). In particular,
\[
    \frac{2D}{r-1}-\frac2d=\frac{2g}{d(dD-g)}\le\frac2D.
\]
The smooth-class theorem applies at a prime \(p\) as soon as
\[
                    p>\sqrt2\,r^{1/(r-1)}H^{2D/(r-1)}.
\]
The right-hand side is at most \(8\sqrt2 H^{2/d}\). Indeed \(r\ge2\) gives \(r^{1/(r-1)}\le2\) and the choice of \(D\) gives \(H^{2/D}\le4\). The degree \(D\) and all per-class inputs are consequently bounded in length by polynomials in the original parameters and \(\log p\).

Let \(B=d\|F\|_1H^{d-1}\), where \(\|F\|_1\) is the sum of the absolute coefficients, and take \(K=1+\lceil\log_2(B+1)\rceil\) distinct primes above the threshold. A primitive integer representative \(P\) reduces to a projective point at every prime. At a geometrically smooth point of height at most \(H\), some entry \(b\) of \(\nabla F(P)\) is a nonzero integer with \(|b|\le B\). If the reduction were singular at every bank prime, their product would divide \(b\). Their product is at least \(2^K>B\). Thus every such point is covered simultaneously, for every possible bank. The argument only requires smoothness at the point's reduction.

For an explicit bank, let \(M\) be the smallest power of two at least
\[
            \max\{64,\ 16\lceil H^{2/d}\rceil,\ 64(K+1)^2\}.
\]
The ceiling is computed by comparing integer \(d\)-th powers with \(H^2\). All arithmetic defining the bank has polynomial bit cost. The interval \((M,2M]\) has more than \(3M/(5\log M)\) primes, where the logarithm in this inequality is natural. This is greater than \(2K\) by monotonicity of \(M/\log M\) and \(\log(64(K+1)^2)\le6(K+1)\). Draw uniform integers in this interval, using deterministic primality tests and rejecting repeated primes. At least half the original eligible primes remain before each new draw succeeds. Thus the bank takes expected \(O(K\log M)\) proposals and polynomial bit work in the written parameters. Also \(M=O(H^{2/d}+(K+1)^2)\). [Certified prime sampler and dyadic bound](random-prime-rejection-and-expected-work-2026-12-05.md#sampling-and-sound-rejection)

## Computing the residue classes and integer points

At each bank prime, use the disjoint charts \([x:y:1]\), \([x:1:0]\), and \([1:0:0]\). In the first chart, reduce the coefficients and process each \(x\in\mathbb F_p\) in the univariate equation \(F(x,Y,1)=0\). The polynomial in \(x,Y\) before specialization is nonzero, since homogeneity makes dehomogenization injective in fixed degree. Fix one nonzero coefficient of \(Y^j\) as a polynomial in \(x\). It has degree at most \(d\). Thus at most \(\min(d,p)\) slices are identically zero, and listing all \(p\) values of \(Y\) in each of these slices costs at most \(dp\) field records.

In every other slice, a nonzero constant gives the empty list. For a nonconstant polynomial \(f\), compute \(\gcd(f,Y^p-Y)\) using modular powering. The gcd is completely split and squarefree. The Las Vegas splitting routine draws random polynomials of degree less than the current factor's degree and tests the square character of their values by modular powering and gcd. For any two roots, interpolation gives independent uniform values, so a trial separates them with probability at least \(4/9\). Each proper split decreases the remaining number of splits needed, and there are at most \(d-1\). The expected bit work of this root enumeration is polynomial in \(d,\log p\) and the written coefficients. The second chart uses the same univariate calculation or lists all \(p\) values if its equation is zero. The last chart is a single test. Thus complete residue enumeration and the subsequent gradient tests cost \(p\operatorname{poly}(d,\log p,\ell(F))\) in expectation. There are at most \(2dp+p+1\) residue records. [Exact finite-field root enumeration](random-prime-rejection-and-expected-work-2026-12-05.md#a-complete-short-list-in-a-univariate-interval)

Run the local listing theorem in every enumerated smooth residue class, with the same original height bound \(H\) and degree \(D\). The threshold holds throughout the bank and the local routine outputs at most \(dD\) directions per class. Include the geometrically singular rational points by intersecting \(F\) with any of its nonzero partial derivatives, then checking all partials and the height. For \(d=1\) the singular list is empty. For \(d\ge2\) the two forms are coprime over \(\mathbb Q\) because \(F\) is irreducible and the partial has smaller degree. They have no common geometric component because rationality would make all the conjugate components of \(F\) common. The rational intersection routine lists this finite set in polynomial bit work. It uses affine elimination and the separate line-at-infinity calculation. [Rational projective intersection routine](automatic-line-and-conic-listing-from-lattice-covers-2026-12-05.md#projective-directions-shared-by-several-factors)

Normalize accepted representatives and sort them to remove duplicates. The logarithm of the number of candidates is polynomial in the written parameters, so this step satisfies the same bit bound. Every geometrically smooth bounded point has at least one bank class and every singular bounded point is in the derivative calculation. The finite-field splitting and prime searches terminate with probability one and finite mean cost. As all bank primes are at most \(2M\), the total expected work is \(M\operatorname{poly}(d,\ell(F),\log(H+1))\). The polynomial bound on \(K\) and the estimate for \(M\) give (1). This argument allows rationally irreducible forms with more than one geometric component.

## Use with a supplied lattice cover

In the existing lattice-cover calculation, retain the finite exception list and factor the common curve over \(\mathbb Q\). Apply (1) to each irreducible factor at its own degree \(d_i\), using a bound on primitive directions from the original box. Retain the exact support, box, and original value tests for every listed direction. The cost beyond factorization and finite exceptions is the sum of \(H^{2/d_i}\) times polynomial work per component and per tested direction. The line and conic algorithms remain available when their own bounds are smaller. [Finite exceptions and common-curve reduction](projective-exception-list-from-vanishing-forms-2026-12-05.md) · [Support tests and lower-degree listings](automatic-line-and-conic-listing-from-lattice-covers-2026-12-05.md#completion-and-cost)

Write \(Q_\alpha(N)=(\log N)^\alpha(\log\log N)^{1-\alpha}\). On supplied cover data, the curve-listing part has expected cost \(\exp(O(Q_\alpha(N)))\) when the total written data and numerical degrees have that bound and \(\log H/d_i=O(Q_\alpha(N))\) on every component handled by this enumeration. Each of these conditions must be paid for under the actual source law if the data themselves are random. The listing theorem establishes neither that cover input and cost condition on a useful set of original records nor the required probability of joint matching and a usable saved root. Those remain open for the original expected-time factoring problem. [Original probability requirement](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
