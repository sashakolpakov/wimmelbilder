# Balanced-prime incidence for fixed-arity elliptic two-torsion tensors

Let \(p,q\) be independent uniform primes in \([P,2P]\), conditioned on being distinct. The four distinct-CM cubic coefficient tests in this benchmark have probability \(O(P^{-c})\), for some absolute \(c>0\), of finding any proper factor at one of the eight powers \(N,N+1,\ldots,N+7\), where \(N=pq\). The estimate includes the Jacobi choice of quartet and all fourteen proper subsets. It applies to every fixed menu of coefficients, determinants and hyperdeterminants of the tested type, including the Schläfli invariant. The exponent \(c\) in the elementary proof can be extremely small. The independently measured 0/28 on each high-size panel is a finite result. [Four-CM protocol](elliptic-four-curve-protocol.md) · [Benchmark and direct checks](elliptic-four-curve-results.md)

## Uniform statement and the arithmetic input

Fix the arity \(k\) (four in the experiment), the coordinate basis \(1,X_i,X_i^2\), and an upper bound \(D_0\) for the degree of each polynomial probe of the tensor coefficients (24 suffices). Fix a function \(h(P)=P^{o(1)}\). Allow all monic separable rational cubics \(f_i\), rational linear forms \(C+\sum_i t_i X_i\), and rational polynomial probes of degree at most \(D_0\) whose written scalar coefficients have height at most \(h(P)\). Rational height here is the maximum of the absolute numerator and positive denominator in lowest terms. All quantities may be selected after seeing \(N\) or earlier answers. Form the coefficient vector of the \(m\)-th power of the linear form in \(\bigotimes_i\mathbb Q[X_i]/(f_i)\), with \(m=BN+j>0\). Test the numerator of the chosen probe modulo \(N\). Allow all \(|j|\le h(P)\) and positive integers \(B\le h(P)\). A further prewritten list of \(P^{o(1)}\) positive multipliers \(B\le P^{1/2+o(1)}\) per dyad is also allowed, including the reported size-dependent multiplier with boundedly many values on the dyad.

For fixed \(k,D_0\), the probability that even one of these probes produces a proper gcd is \(O(P^{-c(k,D_0)})\) as \(P\to\infty\). The threshold from which the bound holds may depend on the height schedule. Fixed arity, fixed probe degree, and the initial coefficient height are essential hypotheses of this statement. An algorithm that chooses a seed coordinate of height comparable to \(N\), iterates fresh elliptic points with new rational functions, or lets arity increase with \(P\) need not lie in this family.

## Expansion before either native reduction

Let \(K\) be the compositum of the splitting fields of the \(k\) cubics. It is Galois over \(\mathbb Q\), of degree at most \(d=6^k\); the field may vary with the chart. Product evaluation at the \(3^k\) triples of roots diagonalizes the tensor over \(K\). Each value of the raised form is \(u^m\), where \(u=C+\sum_i t_i\xi_i\). Invert each three-point Vandermonde matrix and expand the polynomial probe. Omitting zero eigenvalues for positive \(m\), and putting any constant monomial at base 1, gives a fixed-length sum
\[
           G(m)=\sum_{z} w_z z^m,\qquad z,w_z\in K.
\]
The number of terms is bounded in terms of \(k,D_0\) alone. For example each monomial of degree \(D_0\) uses at most \((3^k)^{D_0}\) products before grouping. All bases and coefficients have algebraic height \(P^{o(1)}\), uniformly over the data. Explicitly one can multiply each by an integer of size \(P^{o(1)}\) to obtain an algebraic integer with every complex conjugate bounded by \(P^{o(1)}\). This follows by clearing the cubic denominators, using the elementary bound on roots of a monic polynomial, and inverting nonzero root differences by their norms. There is only a bounded number of field operations and the degree is bounded. The rational discriminants and denominators of the cubics also have height \(P^{o(1)}\). At all sufficiently large native primes in the dyad the cubics have good separable reduction. Their splitting fields and compositum are unramified there: the inertia action fixes each root, since integral roots with distinct reductions cannot be permuted by inertia. Thus a Frobenius element exists as used below.

The order \(M=|\mu(K)|\) of the roots of unity is uniformly bounded in terms of \(d\), since \(\varphi(M)\le d\). Partition the nonzero bases by their ratios modulo \(\mu(K)\). Fix a residue \(\nu\pmod M\) of the **actual integer exponent** \(m=BN+j\). In each class keep one representative \(a\), multiply its weights by \((z/a)^\nu\), and add them before reducing at either prime. Both native primes see the same \(\nu\). A row with all combined coefficients zero therefore gives the global zero, which has gcd \(N\). Otherwise delete the zero weights. The remaining bases have pairwise ratios of infinite multiplicative order in characteristic zero. Every remaining coefficient \(c_a\), every nonzero base, and every denominator is a unit at all native primes for sufficiently large \(P\). Indeed their cleared nonzero rational norms have magnitude \(P^{o(1)}<P\). This argument also controls a zero or pole created solely by reduction. It involves the heights of coefficients *before* multiplying by \(a^j\); the bounds require no height estimates on these potentially long powers.

## The order exception

For a prime ideal \(\mathfrak p\) of \(K\) over \(r\in[P,2P]\), let \(\sigma\) be its arithmetic Frobenius, so \(a^r\equiv\sigma(a)\bmod\mathfrak p\). If \(s\) denotes the other prime, the reduced probe can be evaluated in the residue field as
\[
        \sum_{a} (c_a a^j)\big(\sigma(a)^B\big)^s .
\]
Here \(c_a a^j\) remains a unit for positive or negative \(j\). In bounding zero density it is harmless to test each possible \(\nu\) on the whole interval of \(s\).

Let \(H=\lfloor P^{1/5}\rfloor\). For a pair of surviving representatives write \(a/b=U/V\) with nonzero algebraic integers \(U,V\) of the same subpower archimedean bounds and unit denominators at \(r\). An order at most \(H\) of \((\sigma(a)/\sigma(b))^B\bmod\mathfrak p\) forces \(r\) to divide
\[
          \prod_{t=1}^H\left|\operatorname{Norm}_{K/\mathbb Q}
                    (U^{Bt}-V^{Bt})\right|.
\]
Conjugating the prime ideal leaves the rational norm unchanged. Each factor is a nonzero integer by the grouping of torsion ratios. Its logarithm is \(O_d(Bt\log(2H_0))\), where \(H_0=P^{o(1)}\) bounds the conjugates of \(U,V\). The number of exceptional \(r\) is at most the log of the displayed product divided by \(\log P\). There are only \(P^{o(1)}\) rational input charts, probes, shifts, multiplier choices, torsion classes and pairs of bases: all counts except the written heights and list sizes are bounded constants. After dividing by the number of primes in the dyad, the exceptional proportion is \(O(P^{-1/10+o(1)})\) even with the larger multiplier list.

## Zeros in the cofactor interval

On a remaining prime, for each fixed chart and \(\nu\), all ratios of distinct bases \(b_i=\sigma(a_i)^B\) have residue-field order greater than \(H\). The following count holds in any field. For \(t\) such bases let \(U_t\) bound the largest density of zeros of a nonempty sum \(f(x)=\sum_i c_i b_i^x\) with nonzero field coefficients in an integer interval of length \(L\asymp P\). We may take \(U_1=0\). If a particular sum has zero density \(\delta\), count pairs of zeros with positive difference \(v<L\). For the at most \(L/H\) lags at which the difference \(f(x+v)-b_t^v f(x)\) vanishes formally, use the trivial bound \(L\). For each other lag that difference is a nonempty sum on at most \(t-1\) surviving bases and the pair count is \(\le L U_{t-1}\). Consequently
\[
          \delta^2\le L^{-1}+2/H+2U_{t-1},\qquad
          U_t\le C_t H^{-1/2^{t-1}} .
\]
Restricting the cofactor to primes costs a factor \(O(\log P)\). The maximum possible \(t\) is fixed independently of \(P\). The union over the entire chart menu costs \(P^{o(1)}\); a second union over the two native prime roles accounts for every proper divisor. The diagonal and the exceptional prime proportion fit the same final power bound.

The four fixed CM models selected on each input use bounded initial heights. Their native spectra may live in extension fields and are covered by this reduction. The separate [rational-grid certificate](elliptic-four-rational-incidence.md) uses an auxiliary prime to check that every registered rational-grid probe is formally nonzero in both parities. The general bound handles identically zero parity or torsion classes by their globally identical value.

## A bounded number of simultaneous slices

One fixed-degree polynomial may also compare a bounded number of different slices with powers \(B_i N+j_i\) from the same subpower-height menus. Take their common splitting field, still of bounded degree. A typical monomial before reduction is now
\[
  w\prod_i z_i^{B_iN+j_i}
  = \left(w\prod_i z_i^{j_i}\right)\left(\prod_i z_i^{B_i}\right)^N .
\]
Delete zero eigenvalues first; at the stated positive original exponents their contribution is zero. Group the remaining new bases modulo roots of unity using the actual residue of \(N\), and drop each identically zero group at both primes. The number of terms remains bounded. The logarithms of the heights of the new nonzero bases and coefficients are at most \(P^{o(1)}\) for subpower \(B_i,|j_i|\). This time a nonzero grouped coefficient can have numerator norm greater than \(P\). Count the primes dividing all its nonzero cleared numerator and denominator norms: even over the entire parameter menu they occupy proportion \(P^{-1+o(1)}\) in the dyad. For remaining primes apply the norm and differencing argument to the new bases with outer multiplier 1. The resulting proper-divisor probability is power-small as before. This covers, for example, differences or bounded-size determinants built from several exponent settings instead of one.
