# Summing a family of arcs for the two factor cosines

Let \(N=pq\) with odd primes \(p<q<2p\), \(e(t)=\exp(2\pi i t)\), and \(z=v/\ell\) with prime \(\ell\asymp N^{1/4}\). For
\[
 L(z,\tau)=\sum_{m,j\ge1} j\cos(2\pi jz)e(mj\tau)
\]
the integral of \(e^{2\pi}e(-N\alpha)L(z,\alpha+i/N)/\sqrt N\) over the circle gives the four divisor terms. Removing the terms indexed by \(1,N\) leaves the two factor cosines. The individual series value is computable to \(b\) bits in time polynomial in \(b+\log N\). Here we calculate part of the integral at once. [Elliptic evaluation and divisor terms](elliptic-addresses-for-the-two-factor-cosines.md)

### Which arcs can be summed

Use the shell \(\sqrt N/8\le c<\sqrt N/4\). At each selected \(c\) take all arcs \(\alpha=a/c+h/N\) modulo one, with \(a\) running over reduced residues and \(-1\le h\le1\). Centers are separated by at least \(16/N\). Write \(d\) for the product of the primes occurring to exponent exactly one in \(c\), with empty product one. Fix \(1\le Y\le N^{1/8}\) with \(Y<\ell\), and \(0<\lambda\le1/2\). Select \(d\le Y\) and either \(\|cz\|\ge\lambda\) or \(cz\in\mathbb Z\). Here \(\|\cdot\|\) is distance to the nearest integer. The test includes \(z=0\) at every eligible denominator.

For every fixed \(N,v\), the real integral over this union can be estimated within \(\rho\), with probability \(1-\delta\), in expected bit work polynomial in
\[
     \log(2N),\quad Y,\quad 1/\lambda,\quad 1/\rho,\quad\log(2/\delta)
\]
for \(0<\rho,\delta\le1/2\) and rational parameters of the indicated bit size. In particular the work fits \(\exp(O(Q_N))\) when \(Y,1/\lambda,1/\rho=\exp(O(Q_N))\) and confidence is fixed, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The same price and accuracy apply asymptotically when the two elementary axis series are subtracted before integrating. No lower bound on a factor's Fourier coefficient in this partial reading is used or obtained.

### Summing over numerators

Fix \(c,h\), set \(J=c(h+i)/N\), and choose \(A\equiv-a^{-1}\pmod c\). The transformed period is \(\tau'=A/c-1/(cJ)\). Put \(r=\{-cz\}\) and \(b=cz+r\), an integer. In the transformed cosecant formula the \(k\)-th argument is
\[
 Az+(r+k)\tau'=A(b+k)/c-(r+k)/(cJ).
\]
The terms independent of \(a\) disappear when summed with \(e(-Na/c)\). Indeed \((N,c)=1\), and every eligible \(c\) is nonsquarefree for sufficiently large \(N\), since a squarefree one would have \(c=d\le Y\). Its Ramanujan sum is then zero. Bounded small inputs can be summed directly. [Cosecant identity](https://dlmf.nist.gov/23.8.E3) · [Transformed formula, including the quasi-period term](elliptic-addresses-for-the-two-factor-cosines.md)

Write \(S(m,n;c)=\sum^*_{a\bmod c} e((ma+n a^{-1})/c)\). For \(r+k\ne0\), put \(\sigma_k=\operatorname{sgn}(r+k)\). Expand the cosecant square as \(-4\sum_{j\ge1}j e(\sigma_k j[Az+(r+k)\tau'])\). The normalized integral for denominator \(c\) becomes
\[
 \frac{e^{2\pi}\sqrt N}{2c^2}
 \int_{-1}^1\frac{e(-h)}{(h+i)^2}
 \sum_{\substack{k\in\mathbb Z,\ j\ge1\\k+r\ne0}}
 j\,e\!\left(\frac{-j|k+r|N}{c^2(h+i)}\right)
 S\!\left(-N,-\sigma_k j(b+k);c\right)\,dh. \tag{1}
\]
If \(z=0\) the Laurent expansion cancels the pole and leaves constants with zero Ramanujan sum. For \(z\ne0\) and \(r=0\), the omitted \(k=0\) term is a multiple of \(\csc^2(\pi A z)\). Here \(\ell\mid c\) and \(\ell^2\mid c\) since \(d<\ell\). Translation \(a\mapsto a+c/\ell\) preserves the units, \(a\bmod\ell\), and the cosecant, while its multiplier \(e(-N/\ell)\ne1\). The exceptional term therefore sums to zero. Conjugate arcs pair in the original integral, so the sum is real.

### The cost of a complete sum at one denominator

Factor \(c=d v_0^3 w^2\), where \(d,v_0\) are squarefree, \((d,v_0w)=1\), and \(v_0\) contains the primes with odd exponent at least three. This representation is unique. The generator below supplies the factorizations. Chinese remaindering expresses \(S\) as a product over prime powers with both parameters multiplied by local units. Its first parameter remains a unit. Sum directly at the exponent-one part at cost \(O(d)\) arithmetic operations.

At a prime power \(l^{2t}\), \(t\ge1\), write \(a=x+l^t y\). Summing in \(y\) leaves \(l^t\) times a phase for each unit \(x\bmod l^t\) satisfying \(m x^2\equiv n\bmod l^t\). At \(l^{2t+1}\), write \(a=x+l^t(s+l k)\) with \(s\bmod l,\ k\bmod l^t\). The \(k\)-sum imposes the same condition. For each surviving \(x\), expansion of the inverse through the quadratic term gives \(l^t\) times a phase and a complete quadratic Gauss sum in \(s\bmod l\). Its linear coefficient is \((m-nx^{-2})/l^t\bmod l\), computed using a lifted inverse, and its quadratic coefficient is \(n x^{-3}\bmod l\), a unit. For odd \(l\) complete the square and use the usual prime Gauss sum of magnitude \(\sqrt l\). At \(l=2\) sum its two terms explicitly. Each unit congruence has at most two roots for odd \(l\), at most four for \(l=2\). Extract odd-prime roots by randomized finite-field square root extraction and simple-root lifting. At \(2\) test the two lifts of each surviving root at every level. These procedures use expected polynomial bit work in \(\log c\) and the requested precision, apart from the explicit \(d\) loop. Thus uniformly in the second frequency,
\[
       |S(m,n;c)|\ \ll\ d\, 2^{\omega(v_0w)}\sqrt{v_0^3w^2}. \tag{2}
\]
Here \(\omega\) counts distinct primes. The absolute constant includes the single dyadic local factor. The zero second parameter is covered by the same calculation.

### Sampling the denominators and the integral

Choose \(d\) uniformly from \(1,\ldots,\lfloor Y\rfloor\). Choose a dyadic exponent \(t\ge0\) with probability \(2^{-\lfloor t/2\rfloor-2}\), then a uniformly random factored integer \(v_0\in[2^t,2^{t+1})\). Its proposal probability is comparable to \(v_0^{-3/2}\). The exponent can be generated by a geometric draw and a fair bit, stopping with zero weight when its range already exceeds the shell. Test the two squarefreeness conditions. Given \(d,v_0\), the allowable positive \(w\)'s form an integer interval with endpoints of size comparable to \(W=N^{1/4}/(\sqrt d\,v_0^{3/2})\). When nonempty its length is \(O(W)\), and a uniform factored draw there costs expected polynomial work in \(\log N\). Indeed for large \(W\) the endpoints have ratio \(\sqrt2\). For bounded \(W\) the nonempty intervals cost constant work. Range-reject Kalai's uniform factored draw from an initial interval. Use weight zero when the interval is empty or the coprimality or label condition fails. Every selected denominator has exactly one representation in the proposal. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Use the real part of (1)'s integrand at an independent uniform \(h\in[-1,1]\), multiplied by two and by the inverse proposal probability. The exponential envelope of the mode \((k,j)\) is \(\exp(-2\pi j|k+r|N/[c^2(1+h^2)])\). Summing this envelope times \(j\) costs \(O(\lambda^{-2})\) in absolute mass. Equation (2) and \(c\asymp\sqrt N\) bound the integrand before importance weighting by \(O(\lambda^{-2}\sqrt{d/c}\,2^{\omega(v_0w)})\). Multiplication by \(O(W)\) for the choice of \(w\) contributes a net factor \(O(v_0^{-3/2})\), which the \(v_0\) proposal absorbs. The full draw is therefore bounded by
\[
          O(Y\lambda^{-2}2^{\omega(v_0)+\omega(w)}).
\]
The mean of \(4^{\omega(w)}\) on each such interval is \(O((1+\log N)^3)\). To see this, dominate by the ordered four-divisor function and sum its four-factor count over the initial interval, giving \(\sum_{n\le x}\tau_4(n)\le x(1+\log x)^3\). The range rejection above has bounded expected overhead. On the \(t\)-th dyad the corresponding mean for \(v_0\) is \(O((1+t)^3)\), summable against \(2^{-\lfloor t/2\rfloor-2}\). These estimates give second moment \(O(Y^2\lambda^{-4}(1+\log N)^3)\). Independent group means followed by a median give the stated failure probability.

For a finite bit implementation take \(B=C\log(2N/(\lambda\rho))\) with a sufficiently large absolute constant. Keep \(|k|\le B+2\) and \(1\le j\le B/\lambda+2\). The geometric tails, including polynomial weights in \(j\), are \(O(\operatorname{poly}(1/\lambda,B)e^{-\Omega(B)})\), since \(N/c^2\) stays between two positive constants. Use a uniformly drawn midpoint on a mesh of size \(2^{-O(B)}\), with a sufficiently large exponent. Differentiating the exponent with respect to \(h\) multiplies its envelope by \(O(j|k+r|)\). The other prefactors and inverse proposal probabilities are polynomially bounded in \(N,1/\lambda\) on nonzero draws. These bounds make truncation and midpoint biases each at most \(\rho/8\). Compute roots of unity and elementary functions to \(O(B+\log(B+2))\) fractional bits with a sufficiently large constant and allow another \(\rho/8\) for rounding. The retained term count is polynomial in \(B,1/\lambda\). This pays the warranted absolute error even when a draw is much larger than its mean.

For the series with \(m,j\ge2\), the excluded \(m=1\) terms are half the sum of \(P(e(\tau\pm z))\), \(P(x)=x/(1-x)^2\), and the \(j=1\) terms use \(e(\tau)/(1-e(\tau))\). The overlap has magnitude at most one. If \(\|cz\|\ge\lambda\), the squared reciprocal distances of \(a/c\pm z+h/N\) from the integers sum to \(O(c^2/\lambda^2)\) over \(a\), provided \(c/N\le\lambda/2\). This follows by ordering distances on the \(1/c\) grid. If \(cz\) is integral the resonant numerator is nonunit, including for \(z=0\), and the same estimate holds over reduced residues. The first-power reciprocal sum for the \(j=1\) terms is \(O(c\log(2c))\). After integration and normalization the two axes cost \(O(1/(\sqrt N\lambda^2))\) in absolute contribution per denominator. Summing the interval lengths \(O(W)\) over \(d\le Y,v_0\ge1\) gives \(O(N^{1/4}\sqrt Y)\) denominators in the shell. The full axis correction is \(O(N^{-1/4}\sqrt Y/\lambda^2)=o(\rho)\) in the stated quarter regime. Running the estimator at half the requested tolerance suffices for sufficiently large \(N\).

### What is still needed for factoring

The selected arcs have total length \(O(N^{-1/4}\sqrt Y)\), since each denominator contributes at most \(2c/N\). Their signed contribution is computed at inverse-quarter precision. Their length gives no bound on the missing signed integral. For the full reading the factor residues have constant Fourier amplitude throughout \(p<q<2p\); aligned or opposite residues add in the cosine. A comparable lower bound for this estimated partial reading would also suffice on a resolving prime grid. The estimates above establish neither that lower bound nor an evaluation of the complement, which includes denominators with large exponent-one part. [Factor-residue verification and its cost](paired-factor-cosines-on-public-prime-grids.md) · [Separate calculation for the unweighted sine series](major-arc-cancellation-for-a-labeled-divisor-series.md)
