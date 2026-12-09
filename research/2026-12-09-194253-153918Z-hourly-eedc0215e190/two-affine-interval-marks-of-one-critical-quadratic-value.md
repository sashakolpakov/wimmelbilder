# Two affine interval marks of one critical quadratic value

Let \(n=pq\) be a product of two distinct odd primes, whose factors are not supplied, and put \(L=\lceil\log_2(2n)\rceil\). Draw one critical projective line with weight \(D=\gcd(v,n)\), reference \((1,0)^t\), and a uniform primitive generator \((u,v)^t\) on it. For a supplied unit \(c\bmod n\) write \(Q=u^2-cv^2\).

After the entire transverse coordinate \(u\) is returned, supply two affine marks and two cyclic intervals. The exact joint law
\[
 \left(u,\ \mathbf1_{[A_1Q+B_1]_n\in I_1},\
              \mathbf1_{[A_2Q+B_2]_n\in I_2}\right)              \tag{1}
\]
has a sampler in polynomial expected bit work. Both answers refer to the **same original \(Q\)**. They are not independent calls to a one-bit marginal. The result also holds after conditioning the original record on \(0<\gcd(v,n)<n\), using the constant-normalization mode selection already acquired in [progression observations](arithmetic-progression-observations-of-a-critical-quadratic-value.md).

The two marks may differ arbitrarily; their written coefficients are charged. A proper gcd of an \(A_i\) with \(n\) supplies the factors. A zero coefficient modulo \(n\), or an empty or full interval, leaves at most one nonconstant observation, which the [single-bit source](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md) supplies. Hence suppose \(A_1,A_2\) are units and both intervals are nontrivial.

The same base source acquires the transverse coordinate and all exceptional slope flags. Its only unfactored branch is the fair proper mixed law: \(T=v/u\) is zero at one of \(p,q\), chosen fairly, and uniform among units at the other. The remaining discussion concerns this law with a fixed unit \(u\). At a supplied factorization, an actual mixed \(Q\) is sampled in polynomial bit work.

## 1. Searching a whole frequency square

For an integer \(H\ge4\), first search deterministically for prime factors through \(\min(H^2,\lfloor\sqrt n\rfloor)\). The Pollard--Strassen factorial-block procedure costs \(H\operatorname{poly}(L+\log H)\). If it does not factor the semiprime, then \(p,q>H^2>2H\).

One can then test the entire square
\[
       |a_1|,|a_2|\le H,\qquad
       h=A_1a_1+A_2a_2\pmod n                                \tag{2}
\]
for a proper gcd with \(n\), again in \(H\operatorname{poly}(L+\log H)\) bit work. Form the monic polynomial
\[
                 f(X)=\prod_{a_2=-H}^{H}(X+A_2a_2)
\]
modulo \(n\), and evaluate it at all \(X=A_1a_1\), \(-H\le a_1\le H\), by monic subproduct and remainder trees. Fast polynomial arithmetic works over \(\mathbb Z/n\mathbb Z\) here without division by an unknown unit. [Factorial blocks and their ring invoice](sampling-product-congruences-by-prime-size.md)

For each row compute the unique residue \(a_2=-A_1A_2^{-1}a_1\bmod n\). If it has a representative in \([-H,H]\), that row has a known global-zero factor. Skip the row: every other linear factor is a unit at both primes, because their differences are \(A_2(a_2'-a_2)\) with nonzero absolute difference at most \(2H<p,q\).

For any other row, a nonunit value of \(f\) reveals a factor. If its gcd is \(n\), the row contains distinct roots at \(p\) and \(q\); a common root would have been the global zero just excluded. Descend its product tree, evaluating the child products at this one row and taking gcds. The two local roots eventually separate, producing a proper gcd. The work along this descent is \(O(H\operatorname{poly}(L))\). Thus an unsuccessful whole search certifies
\[
 \gcd(A_1a_1+A_2a_2,n)\in\{1,n\}
                  \quad\hbox{for every }|a_1|,|a_2|\le H.       \tag{3}
\]
The certificate is about all these frequencies, not just sampled tickets.

For any fixed unit frequency \(h\bmod n\), the mixed quadratic characteristic function obeys
\[
       \left|\mathbb E e_n(hQ)\right|
                      \le3/\sqrt{\min(p,q)}.                  \tag{4}
\]
This follows from the unit quadratic Gauss coefficient \((\chi(a)\tau_\ell-1)/(\ell-1)\) at the nonzero-slope prime. All characteristic coefficients, including nonunit frequencies, are computable in polynomial bit work after the factors are known. The uniform scalar \(Y\bmod n\) has coefficient \(\mathbf1_{n\mid h}\). Hence every global-zero term cancels against this **same scalar-grid baseline**, while (3) and (4) control the other low frequencies.

## 2. Positive continuous smoothing, sampled on the actual grid

At a failed search scale \(H\), put
\[
 \eta=\frac{16L}{H},\qquad \rho=1-\eta,\qquad
 G=\frac{4096L^2}{H},\qquad g=16G.                              \tag{5}
\]
We will start at \(H_0=2^{21}L^2\), so \(g_0=1/32\), and only use a scale with \(H^2<\sqrt n\). In particular \(0<\eta<1/2\), \(\log H\le L\), and all parameters have polynomial bit length.

Let \(f_i\) be the indicator of the interval \(I_i/n\) on the real circle, with its given half-open endpoint convention. Convolve it with the positive continuous Poisson kernel
\[
  K_\rho(t)=\frac{1-\rho^2}{1-2\rho\cos(2\pi t)+\rho^2},
 \qquad P_i=f_i*K_\rho .
\]
Then \(0\le P_i\le1\). This is continuous smoothing of the actual indicator, subsequently evaluated at the actual affine grid points. It does not replace the target or its uniform comparison measure by a continuous distribution.

If an interval is represented by an unwrapped arc \([a,d)\) of length at most one, its smoothed value at \(\theta\) is
\[
 d-a+\frac1\pi\operatorname{Im}\!\left[
  \log(1-\rho e^{2\pi i(\theta-d)})
 -\log(1-\rho e^{2\pi i(\theta-a)})\right].                     \tag{6}
\]
Both logarithms have positive real part in their arguments, at least \(1-\rho\). Principal arguments suffice, and (6) is computable to absolute error \(2^{-b}\) in polynomial work in \(L+b\).

The interval error \(e_i=|f_i-P_i|\) has total variation at most four. Also
\[
                   \int_0^1 e_i(t)\,dt
                  \le8\eta\log(2/\eta).                       \tag{7}
\]
For example, average the symmetric-difference bound \(2|t|\) for a shifted interval against the kernel, and use
 \(K_\rho(t)\le2\eta/(\eta^2+8t^2)\) on \(|t|\le1/2\). This proves (7) by integration.

Every affine marginal of the mixed law has interval discrepancy at most \(4L/\sqrt{\min(p,q)}\) from the uniform \(n\)-grid, by the original one-axis Gauss score. The uniform grid itself has discrepancy at most \(1/n\) from Lebesgue measure. Integration by parts for a bounded-variation function therefore transfers (7) to either marginal, with error at most four times the relevant discrepancy.

All factors below are evaluated at their own affine phases \((A_i x+B_i)/n\). For one of the four Boolean patterns put \(f=f_1f_2\), replacing either factor by its complement as appropriate, and let \(P=P_1P_2\) with the corresponding complements. The elementary bound
\[
                  |f-P|\le|f_1-P_1|+|f_2-P_2|
\]
and the preceding estimates show that each of
\[
 r_{\mu,+}=\mathbb E_\mu f(1-P),\quad
 r_{\mu,-}=\mathbb E_\mu(1-f)P                                \tag{8}
\]
is at most \(G\), for both \(\mu=\mathcal L(Q)\) and \(\mu=\mathcal L(Y)\). The generous constant in (5) covers the displayed bounds. Each quantity in (8) is a genuine Bernoulli-coin probability: draw the target or uniform scalar, evaluate the affine indicators and (6), and toss the remaining nonnegative factor.

## 3. A bounded exact Fourier score for the smoothed difference

The Fourier coefficients along axis \(i\), including its affine offset, are
\[
 b_i(a)=\rho^{|a|}\widehat f_i(a)e_n(aB_i),\qquad
 |\widehat f_i(a)|\le\min(1,1/(\pi|a|))\quad(a\ne0).
\]
Complemented intervals have the same bounds. The difference
 \(\mathbb E P(Q)-\mathbb E P(Y)\) is the absolutely convergent double Fourier sum with multiplier
\[
 \mathbb E e_n((A_1a_1+A_2a_2)Q)
                      -\mathbf1_{n\mid A_1a_1+A_2a_2}.          \tag{9}
\]

It has an unbiased real score \(Z_P\), computable after factorization, with \(|Z_P|\le G\). Here is an explicit importance envelope. In each low-frequency coordinate \(|a|\le H\), assign probability \(1/2\) to zero. Otherwise choose a dyadic magnitude block uniformly, then a uniform integer and a fair sign, returning a zero contribution if its magnitude exceeds \(H\). The coefficient divided by its sampling probability has magnitude at most \(4(\lceil\log_2(H+1)\rceil+1)\). On the low-low part, (3) makes (9) zero or bounded by \(3/\sqrt{\min(p,q)}<3/H\).

In a tail coordinate draw
 \[
          a=\pm(H+1+J),\qquad
          \Pr(J=j)=(1-\rho)\rho^j,\quad j\ge0.
 \]
Its coefficient/probability ratio has magnitude at most
\[
              \frac{2\rho^{H+1}}{(1-\rho)(H+1)}
                  \le 2e^{-16L}.
\]
Choose the low-low, low-tail, tail-low and tail-tail cases with equal probabilities, multiply by the inverse case probability, and take real parts. Equation (9) is always bounded by two on the tail cases. These estimates give \(|Z_P|\le4096L^2/H\), including the tails; no Fourier terms were discarded.

The geometric integer is generated by inverse logarithms and an independent uniform tape, with successively refined enclosures. Its expected bit length and arithmetic cost are polynomial in \(L\); repeated geometric coin flips are unnecessary. In the tail ratio the powers cancel symbolically, leaving only \(\rho^{H+1}\), the reciprocal magnitude and phases. Binary powers and (6) are evaluated as enclosed real numbers, rather than storing an exact rational numerator with numerical exponent length. The same guards give polynomial work per requested absolute precision for \(Z_P\).

## 4. The exact indicator correction

For each of the four probabilities in (8), use a fixed-gap linear Bernoulli factory to draw a coin of mean \(r/(2G)\le1/2\), and multiply that bit by \(2G\). The resulting nonnegative score has mean \(r\), magnitude at most \(2G\), and expected work \(O(G^{-1}\operatorname{poly}(L))\). The factory is applied only after the factors are known, so its input coins are the inexpensive physical or uniform draws described above. It covers \(r=0\) without a zero test. [Fixed-gap linear factories and bit guards](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md#4-expected-bit-work) · [Huber, Theorem 1](https://arxiv.org/pdf/1308.1562)

The identity
\[
 f=P+f(1-P)-(1-f)P
\]
gives the exact discrepancy score
\[
 S=Z_P+Z_{\mathrm{target},+}-Z_{\mathrm{target},-}
             -Z_{\mathrm{uniform},+}+Z_{\mathrm{uniform},-}.
\]
It satisfies
\[
 \mathbb E S=\Pr(Q\hbox{ has the pattern})
                  -\Pr(Y\hbox{ has the pattern}),\qquad
 |S|\le9G<g,                                                   \tag{10}
\]
with expected work \(O(G^{-1}\operatorname{poly}(L))\). Unlike the bounded score in the original interval source, this score is not inexpensive on every call. Its inverse-width work must be paid in the final algorithm.

Order the four patterns as \(00,01,10,11\). Their three cumulative events are \(00\), the complement of the first interval mark, and the complement of \(11\). Thus each cumulative event has a score of the form (10), or the cheaper one-axis score, with the same bound \(g\). There is no growing sum of pattern scores.

Their uniform probabilities are exactly computable without factors. Discard patterns with uniform count zero; they are empty on the entire scalar grid and hence also have target probability zero. Retain the original labels on the remaining categories. For example a joint interval condition amounts to counting integer triples \((x,z_1,z_2)\) with \(0\le x<n\) and
\[
       a_i\le A_i x+B_i-nz_i<a_i+h_i,\qquad i=1,2,
\]
where \([a_i,a_i+h_i)\) is an unwrapped integer lift of the cyclic interval. Each allowed \(x\) has exactly one choice of each quotient. This is a bounded rational polytope in dimension three with polynomial-bit data. The fixed-dimensional lattice-count terminal gives the count in polynomial bit work. Complements are cyclic arcs as well. [Uniform lattice terminal and its dimension invoice](growing-dimension-traces-and-sampling-of-affine-rational-products.md)

## 5. Nested searches and a gate before each expensive score

Take \(H_j=2^jH_0\), with \(H_0=2^{21}L^2\). At each stage perform both searches in §1, stopping at the first discovered factor. If already \(H_0^2\ge\lfloor\sqrt n\rfloor\), direct factorization costs polynomial work; otherwise the initial searches also cost polynomial work. The schedule necessarily stops by \(H_j^2\ge\lfloor\sqrt n\rfloor\).

An unsuccessful stage certifies each true cumulative probability within \(g_j=65536L^2/H_j\) of its exact uniform reference. Use the same single-uniform-variable construction as the finite threshold bank: place strips of radius \(2g_j\) about the at most three nominal cumulative boundaries, and refine the strips only when the uniform variable remains in their union. Outside the strips the label is settled. [Connected strips and the exact conditional categorical law](listed-threshold-banks-for-an-original-critical-quadratic-value.md)

The search at \(H_{j+1}\) is reached with probability at most \(12g_j\). Its cost is \(H_{j+1}\operatorname{poly}(L)\), so each level contributes polynomial expected work. There are \(O(L)\) levels. If a factor is first found at stage \(j+1\), build all scores using the **previously certified scale \(H_j\)**, not the new scale where a short proper frequency may have been found.

Consider one connected component \([a,d]\) of the previous strips, of width \(w\). The finite-bank proof supplies three positive channels: an actual mixed draw covers its internal bins and any clipped edge bins, while each nonclipped edge has mean \(2g_j\pm\mathbb E S\). Their means sum to \(w\). The component is reached with probability exactly \(w\).

Implement an edge channel in the following order:

1. Open an independent gate of probability \(4g_j\le1/8\).
2. Only on opening, compute its expensive score \(S\).
3. Toss a coin of probability \(1/2\pm S/(4g_j)\), and return that edge only on success.

The resulting edge mean is exactly \(2g_j\pm\mathbb E S\). Its expected score work is
\[
        4g_j\cdot O(G_j^{-1}\operatorname{poly}(L))
                                      =\operatorname{poly}(L), \tag{11}
\]
because \(g_j=16G_j\). On a closed gate no score, residual factory or target draw is performed.

Choose the three channels uniformly and repeat until acceptance. Their total success probability per trial is \(w/3\), and each trial has polynomial expected bit work by (11). Hence the conditional cost is \((3/w)\operatorname{poly}(L)\); multiplication by the component's reach probability \(w\) pays it. There are at most three components. This is the actual inverse-width accounting; evaluating a score on every closed edge attempt would not give the claimed bound.

The rational strips have \(O(L)\)-bit endpoints. The Fourier and Poisson computations, all auxiliary factory coins, and the final score comparisons use successively refined absolute enclosures against independent uniform tapes. Geometric precision tails pay polynomial arithmetic. The fixed-gap factory's expected bit bound is uniform in \(G_j^{-1}\) after the factor \(G_j^{-1}\) already displayed; (11) pays that factor. These arguments establish the stated exact polynomial expected bit work for (1), including zero-probability patterns.

## 6. Scope of the coupled source

The original latent slope decomposition is kept until the pair of marks is produced. The two answers therefore retain the same-\(Q\) correlation, including in the proper-transverse-divisor mode; no synchronization of independently sampled marginals is used.

The frequency-square operation is specific to two affine axes. With \(r>2\), the direct generalization builds a degree-\(O(H)\) polynomial and evaluates it at \(O(H^{r-1})\) written partial sums. That numerical inventory is not covered by the present \(H\operatorname{poly}(L)\) invoice. Uniform atom counting also has its separate dimension cost, and a full \(r\)-bit bank has up to \(2^r\) categories. No uniform polynomial bound for a growing number of affine marks, no adaptive normalized refinement of a returned pattern, and no all-input \(L_N[1/4,O(1)]\) factorization algorithm follows here.

The batch-frequency search, smoothing correction and gated expensive-score completion were developed with ROOT and independently challenged by the biased-conic reviewer.
