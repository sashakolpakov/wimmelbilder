# A swap test for the factor sum

Let \(N=pq\) with primes \(3<p<q<2p\), let \(X=\lceil\sqrt N\rceil\), and put \(n=\lceil\log_2(2N)\rceil\). There is a public randomized procedure which, given a lag \(h\bmod U\) for a known power of two \(U>64X^2\), either returns a verified proper divisor or produces a sign. After its deterministic small-prime checks pass, the sign has exact mean
\[
 G_N(h)=\gamma_N\cos(2\pi h(p+q)/U),
 \qquad \frac1{X^2\operatorname{poly}(n)}\le\gamma_N\le\frac{O(1)}{X^2}.
 \tag{1}
\]
Each sign costs expected polynomial bit time. The factor sum and the amplitude can both be unknown to the procedure. The two nonzero Fourier coefficients of this mean each have size \(\gamma_N/2\). The construction uses the individual row evaluations from [Crossed modular-inverse Fourier readings](crossed-modular-inverse-fourier-readings.md). The extra random linear phase below exchanges the two coordinates between copies of the product.

## Windows, bases and labels

Choose \(U\) to be the least power of two exceeding \(64X^2\). Use the same even window \(w\) throughout. One explicit choice takes \(J=1000n\) and convolves the indicator of \([-2X,2X]\cap\mathbb Z\) with the uniform integer interval of radius \(\lfloor X/8\rfloor\) and \(J\) further uniform integer intervals of radius \(\lfloor X/(8J)\rfloor\). Its values lie in \([0,1]\), it equals one on \(|x|\le7X/4\), and its support is in \(|x|\le9X/4\). If \(X<32J\), trial division through \(X\) costs polynomial time in \(n\) and finds a factor.

Sieve the first \(4n+4\) odd primes. Return any verified proper divisor of \(N\) encountered, and also test 2. The sieve takes polynomial time. For example, \(\binom{2s}{s}\ge4^s/(2s+1)\), and each prime's power in this binomial is at most \(2s\), by the factorial valuation formula. Thus \(\pi(2s)\log(2s)\ge s\log4-\log(2s+1)\), which gives enough primes below \(O((n+1)^2)\). Choose two distinct primes \(\ell_1,\ell_2\) uniformly from the list. Write \(T,C\) for their respective least powers at least \(5X\), and let \(L=\lceil5X\rceil\). In particular \(5X\le T<5\ell_1X\) and \(5X\le C<5\ell_2X\).

Write \(e_m(z)=\exp(2\pi i z/m)\). To establish the finite identity, begin with independent uniform labels \(t\bmod T,\ c\bmod C,\ s\bmod L\). Define
\[
 \xi(x,y)=e_C(c(x-N/y))e_T(t(N/x-y)),\qquad
 d(x,y)=\prod_{i=1}^2 e_{\ell_i}(b_i u_i(x-y)).
\]
Here \(x\) is a unit modulo \(T\) and \(y\) is a unit modulo \(C\). The \(b_i\) are independent fair bits and \(u_i\) independent uniform residues modulo \(\ell_i\), independent of the other labels. Set \(\sigma=(-1)^{b_1+b_2}\). For an address \(a\bmod U\) use two products
\[
 \begin{split}
 Z_1(a)&=\sum_{x,y}w(x)w(y)e_U(a(x+y))\,\xi(x,y)\,e_L(sx)d(x,y),\\
 Z_2(a)&=\sum_{x,y}w(x)w(y)e_U(a(x+y))\,\xi(x,y)\,e_L(sy).
 \end{split}                                                     \tag{2}
\]
Each double sum is a product of two single rows. Its \(x\)-row has inverse phase \(e_T(tN/x)\) and a linear phase. Its \(y\)-row has inverse phase \(e_C(-cN/y)\) and a linear phase. Each row is real by negating its coordinate. In particular all extra phases in (2) can be applied by changing linear frequencies at the original evaluators. The windows can be identical even for nearby prime factors.

## Exact cancellation of the other frequencies

Average \(\sigma Z_1(a+h)\overline{Z_2(a)}\) over a uniform \(a\) and the labels. First the two pairs have the same integer sum \(k=x+y=x'+y'\), since the diameter of either sum's support is at most \(9X<U\). The uniform \(s\) imposes \(x=y'\pmod L\); the coordinate diameter is less than \(L\), so \(x=y'\) and \(x'=y\). Both coordinates consequently are units at both bases. Now the \(t,c\) averages impose, respectively,
\[
 T\mid(x-y)(xy-N),\qquad C\mid(x-y)(xy-N).
\]
Indeed the two inverse-phase differences are \(N/x-y-(N/y-x)=(x-y)(1-N/(xy))\) and \(x-N/y-(y-N/x)=(x-y)(1-N/(xy))\). The bit and residue labels impose the two necessary unit conditions with a fixed scaling,
\[
 \mathbb E_{b,u}\,\sigma d(x,y)=\tfrac14
       \mathbf1_{\ell_1\nmid(x-y)}\mathbf1_{\ell_2\nmid(x-y)}.
\]
Thus \(TC\mid xy-N\) on every surviving pair. Since \(TC\ge25X^2>N+(9X/4)^2\), this forces \(xy=N\) in the integers. The trivial factorizations are outside the window, and \(w\) equals one on the four signed ordered proper factorizations. If both bases avoid \(p-q\), these give two copies at \(k=p+q\) and two at \(k=-(p+q)\). With the factor \(1/4\) their sum at lag \(h\) is exactly \(\cos(2\pi h(p+q)/U)\). If either base divides \(p-q\), every contribution vanishes. The shared uniform \(s\) enforces the swap. Disjoint real windows can exclude the unswapped diagonal while leaving other modular collisions.

## Pricing a bounded sign

For a base \(\ell\), its selected modulus \(V\), and inverse label \(r\bmod V\), set \(v=\min(v_\ell(r),\log_\ell V)\), taking the full exponent at zero. An integer envelope for either real row with this inverse label, uniformly in its linear phase, is
\[
 H_V(r)=256\lceil\sqrt{\ell V}\rceil\,\ell^{\lceil v/2\rceil}.    \tag{3}
\]
Here is an explicit bound. At a Fourier index \(j\bmod V\) the normalized grid coefficient of the shifted window \(w(z)e(\alpha z)\) is its interval Fourier product at \(\alpha-j/V\), with a prefactor \(1/V\). With \(d\) the circular distance from \(j\) to \(\alpha V\), its magnitude is at most \(\min(5X/V,2V/(Xd^2))\), interpreting the second term as infinite at zero. The first bound uses the total mass; the second uses the two geometric-sum bounds from the initial interval and the radius-\(\lfloor X/8\rfloor\) smoothing. The remaining normalized factors have modulus at most one. Summing out to distance \(\lceil V/X\rceil\) and summing \(1/d^2\) beyond gives coefficient one-norm at most 32, since \(V/X\ge5\).

The complete sum at this grid point is \(K_V(j,\pm rN)=\sum_{z\bmod V}^{*}e_V(jz\pm rN/z)\). It has magnitude at most \(2\sqrt{\ell V\gcd(j,r,V)}\). To see this, remove the common gcd \(g\) with the modulus; if \(g<V\) each reduced unit has \(g\) lifts. At reduced modulus \(\ell^m\), \(m\ge2\), invert the variable if necessary so the first coefficient \(A\) is a unit. Splitting \(z=z_0+\ell^{\lceil m/2\rceil}u\) forces \(Az_0^2=B\bmod\ell^{\lfloor m/2\rfloor}\). There are at most two unit roots at the half modulus and at most \(\ell\) lifts per root, with only one lift for even \(m\). The surviving inner sum has length \(\ell^{\lfloor m/2\rfloor}\). For \(m=1\) enumerate \(\ell\) residues; for \(g=V\) the sum is \(\varphi(V)\). These bounds prove (3). They also give a polynomial evaluator for each retained complete sum, using elementary lifting at the known prime \(\ell=\operatorname{poly}(n)\).

Let \(D(t,c)=H_T(t)^2 H_C(c)^2\), and let \(\bar D\) be its average over the original uniform \(t,c\) at the chosen bases. Sample \(t,c\) with probability proportional to \(D(t,c)\), keeping all other labels uniform. This change of law only requires sampling a valuation class with weight equal to its size times \(H_V(r)^2\), followed by a uniform residue in that class. All weights are known integers, with polynomially many bits and \(O(n)\) classes. The ordinary valuation bound \(\mathbb E_{\rm unif}\ell^v\le1+\log_\ell V\) gives
\[
 TC\le\bar D\le O\bigl(TC\ell_1^2\ell_2^2(1+\log T)(1+\log C)\bigr)
       \le X^2\operatorname{poly}(n).                             \tag{4}
\]
At one uniform \(a\), independently replace each of the two rows of \(Z_1(a+h)\) and the two rows of \(Z_2(a)\) by a sign of conditional mean equal to that row divided by its envelope (3). Return the product of the four signs times \(\sigma\). Independence of these four auxiliary signs is essential even when some rows coincide. Their conditional mean multiplies to the expression in the preceding section divided by \(D(t,c)\), so the tilted label law leaves the cosine divided by the public \(\bar D\) on good base pairs and gives zero on the others. Fewer than \(n\) listed primes divide \(p-q\); sampling two distinct primes from \(4n+4\) gives good bases with probability greater than \(1/2\). Thus
\[
 \gamma_N=\mathbb E_{\ell_1,\ell_2}
       \frac{\mathbf1_{\gcd(\ell_1\ell_2,p-q)=1}}{\bar D}.
\]
Equation (4) proves both sides of (1). The procedure samples this law using the public labels and envelopes.

The tilt maximizes the common gain within the pointwise reweighting rule just used. If \(\mu\) is the uniform label law and the proposal is \(\nu\), a common gain \(g\) requires multiplying the normalized four-row product at each label by \(g\mu(t,c)D(t,c)/\nu(t,c)\). Requiring this multiplier to be at most one gives \(g\bar D\le1\), attained by the stated proposal. This comparison treats the envelope capacities as given. One may also return the real normalized four-row product times \(\sigma\), approximated to adequate precision, in place of its four sign draws. This conditional expectation has the same ideal mean and removes the auxiliary sign variance. Its remaining label and address variance would need its own estimate to justify a lower sample cost.

## Numerical accuracy and reading the signal

The window must stay fixed when computing a sign to higher precision. A polynomial-cost first pass computes any row to error \(2^{-12n}\). Indeed outside \(16VJ/X\) indices of circular distance from the linear frequency, each radius-\(\lfloor X/(8J)\rfloor\) normalized interval factor has modulus at most \(1/2\), using \(X\ge32J\). The discarded one-norm is at most \((4X+1)2^{-J}\); multiplying by the trivial complete-sum bound \(V\) leaves ample accuracy. There are only \(O(1+VJ/X)=\operatorname{poly}(n)\) retained terms. All phase denominators have \(O(n+\log n)\) bits, so interval arithmetic at polynomial bit cost suffices for this first pass, treating a zero geometric denominator by its limiting interval length.

For a row \(A\) with envelope \(H\), compare a fresh uniform binary fraction to \((1+A/H)/2\) to draw its sign. After \(12n\) random bits and the first-pass error bound, an undecided comparison has probability \(O(2^{-12n})\), uniformly in the row. On this event directly tabulate the *same* window by \(J+1\) finite convolutions and sum its \(O(X)\) row terms to successively higher precision until the comparison is decided. The rational window weights have \(O(J\log(2X))\) bits. Direct tabulation costs \(O(JX^2\operatorname{poly}(n))\); recomputing a row at \(v\) bits costs \(O(X\operatorname{poly}(n,v))\). The unconditional probability of remaining undecided after \(v\) bits and comparable numerical accuracy is \(O(2^{-v})\). Summing these costs gives expected polynomial bit time, with probability zero of an infinite tie. This fallback yields the exact mean (1). Capping just the numerical comparison at the first pass and returning a fair sign when undecided changes the mean at every lag by at most \(O(2^{-12n})\).

In particular a uniform public \(h\) and this one sign have correlation \(\gamma_N/2\) with \(\cos(2\pi h(p+q)/U)\), and zero correlation with cosines at every other frequency except its negative. One explicit readout scores all integer candidates \(k\in[2,\lceil3X\rceil]\) against the same independent lag/sign samples. By Hoeffding and a union bound, \(O(\gamma_{\min}^{-2}\log(U/\delta))\) samples suffice for error probability at most \(\delta\), using the uniform explicit lower bound \(\gamma_{\min}=1/(2\max_{\ell_1,\ell_2}\bar D)\). Here \(p+q<3X\), and candidates are below \(U/2\). Check \(k^2-4N\) for a nonnegative integer square and the resulting integer factors for a proper divisor of \(N\). This example readout evaluates \(O(X)\) candidate scores per sample; \(O(\log(2/\gamma_{\min}))\) fractional bits of cosine precision suffice after increasing the absolute sample constant. The exact cancellation removes all competing Fourier coefficients, but the normalization in this bounded query still gives \(\gamma_N=X^{-2+o(1)}\). An improved normalization or a cheaper way to use its weak signal would require another argument. The coverage proved here is for the stated balanced semiprimes.

A blind trace guess gives a stronger pure sign with one candidate check. Draw \(k\) uniformly from \(1,\ldots,3X\), perform the square and proper-factor checks above, and on success return a sign of mean \(\cos(2\pi hk/U)\); otherwise return a fair sign. Only \(k=p+q\) passes, so the gain is exactly \(1/(3X)\) at expected polynomial cost. The swap calculation supplies an exact isolation identity, with smaller gain than this direct check. To quantify the information in its sign alone, fix an input passing the preliminary checks and compare two interfaces that reveal only the returned bit. One makes independent calls to (1); the other returns independent fair bits. A caller can use the same public computation and choose each of \(m\) lags from its previous transcript. Given that transcript and the caller's coins, the next sign has mean \(z=\gamma_N\cos(2\pi h(p+q)/U)\). Its relative entropy against a fair sign is at most its chi-squared divergence \(z^2\le\gamma_N^2\). The chain rule and Pinsker's inequality bound the total variation of the two transcript laws by \(\gamma_N\sqrt{m/2}\). Thus \(m=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) such bits can change the success probability of the same public computation by only \(o(1)\). The comparison concerns this one-bit interface with internal labels and timings hidden; it leaves the baseline's own factoring probability unrestricted.
