# Equal-strength Fourier labels at every factor ratio

For \(N=pq\) with distinct primes, it is possible to use a single public family of phase readings whose coefficient at \(N\) equals
\[
 a_N\{\cos(2\pi pz)+\cos(2\pi qz)\},\qquad c\le a_N\le C
\]
for absolute positive constants. Computing a reading at a specified phase takes polynomial bit time on the small label grids. Extracting its coefficient with the same efficiency remains open. For \(p<q<2p\) one scale suffices. At arbitrary ratios the construction adds at most \(2\lceil\log_2 N\rceil+1\) scales before subtracting the two known divisor contributions. The equal label weights hold exactly as a consequence of exchanging a divisor with its cofactor.

The simplest mask already shows the effect. Give \((m,j)\in\mathbb Z^2\) weight \(\tfrac12\exp(2\pi-\pi(m^2+j^2)/N)\), attach the phase \(e(mj\alpha+jz)\), and take its ordinary \(N\)-th Fourier coefficient in \(\alpha\). Only \(mj=N\) survives. The two ordered proper pairs have the same weight because \(p^2+q^2=2N+(q-p)^2\). After including both signs and removing the two public divisor labels, the result is exactly
\[
 e^{-\pi(q-p)^2/N}\{\cos(2\pi pz)+\cos(2\pi qz)\}.
\]
In particular its common amplitude is greater than \(e^{-\pi/2}>0.20\) throughout \(p<q<2p\). The calculation below also identifies the mask obtained by differentiating the two complementary readings and gives a pointwise evaluation algorithm for both masks (set the polynomial weight to a constant for the simple mask).

## A Gaussian in the difference of the two factors

Write \(e(x)=\exp(2\pi i x)\), \(\tau=\alpha+i/N\), and \({\cal C}_N(F)=e^{2\pi}\int_0^1 e(-N\alpha)F(\alpha)\,d\alpha\). For \(T>0\) put
\[
 u=j/\sqrt{TN},\qquad v=m\sqrt{T/N}.
\]
Define the periodic reading
\[
 B_T(\alpha,z)=\frac18\sum_{m,j\in\mathbb Z}
 \left((u+v)^2-\frac1{2\pi}\right)
        e^{-\pi(u^2+v^2)}e(mj\alpha+jz).
 \tag{1}
\]
Gaussian decay justifies termwise integration. Orthogonality selects \(mj=N\), when \(uv=1\). Combining the two equal-sign choices and using \(u^2+v^2-2=(u-v)^2\) gives
\[
 {\cal C}_N(B_T)=\sum_{d\mid N}
 K\!\left(\frac d{\sqrt{TN}}-\frac{\sqrt{TN}}d\right)\cos(2\pi dz),
 \qquad K(x)=\left(1-\frac1{8\pi}+\frac{x^2}{4}\right)e^{-\pi x^2}.
 \tag{2}
\]
This also follows by taking \(-T^{-1/2}\partial_{\log T}\) of the primal coefficient in the Gaussian splitting formula. The horizontal row in (1) has zero coefficient at \(N\). The polynomial in (1) gives the stated derivative kernel, although a plain Gaussian also produces the even positive coefficient kernel \(e^{-\pi x^2}\), up to a fixed normalization. The equalization only needs this reciprocal symmetry. [Gaussian splitting formulas](gaussian-splitting-of-the-two-factor-readings.md)

At \(T=1\) subtract the \(d=1,N\) terms in (2). Both remaining coefficients are \(K((q-p)/\sqrt N)\). The function \(K\) decreases strictly with \(|x|>0\), by differentiating with respect to \(x^2\). If \(p<q<2p\), then \((q-p)/\sqrt N<1/\sqrt2\), giving the positive lower bound \(K(1/\sqrt2)\).

For arbitrary ratios take all \(T=2^h\), \(-J\le h\le J\), \(J=\lceil\log_2 N\rceil\), with unit weight. The transformation \((d,T)\mapsto (N/d,1/T)\) negates the argument of \(K\). The total coefficient of \(d\) equals that of \(N/d\). For each \(1\le d\le N\) there is an \(h\) within \(1/2\) of \(\log_2(d^2/N)\), so at this scale \(|x|\le2^{1/4}-2^{-1/4}\). This gives a uniform lower bound. At distance \(k\ge2\) from the ideal logarithmic scale, \(|x|\ge(3/4)2^{k/2}\). Summing the resulting doubly exponentially decreasing upper bounds over the scales gives a uniform upper bound. These two statements prove the claim about \(a_N\).

For an odd prime grid \(\ell\nmid N\), the normalized discrete Fourier transform in \(z=b/\ell\) therefore has magnitude at least \(a_N/2\) at each distinct residue in \(\{\pm p,\pm q\}\) and is zero elsewhere. Coincident labels add with positive signs. On every grid, any one such \(g\) gives \((g+N/g)^2=(p+q)^2\bmod\ell\). Consequently constant-accuracy coefficient readings on small grids recover the factors by CRT and integer square roots. For example, any table error less than \(K(1/\sqrt2)/8\) suffices on every grid, allowing the same additional error for its numerical transform. The two public axis terms from \(1,N\) are computable by (2) at the required precision. [Small-grid CRT verification](factor-cosine-contrast-across-factor-ratios.md)

## Price of evaluating a phase

Here \(\alpha,z\) are rationals given in binary, \(T\) is one of the dyadic scales above, and the requested additive error is \(2^{-b}\). A direct bidimensional iteration up to \(\sqrt N\) is unnecessary. For \(T\ge1\), apply one-dimensional Gaussian Poisson summation to the \(j\)-sum in (1), or differentiate the primal sum before removing its horizontal row. The resulting shifted lattice expression, including all horizontal rows, is
\[
 -\frac{\sqrt{TN}}8\sum_{\lambda}\bar\lambda^2 e^{-\pi|\lambda|^2},
 \qquad
 \lambda=\sqrt{TN}\,(m\tau+k+z),\quad m,k\in\mathbb Z .
 \tag{3}
\]
The moment identity used here is
\[
 \int_{\mathbb R}(x-i a)^2 e^{-\pi A x^2}e(-jx)\,dx
 = A^{-1/2}e^{-\pi j^2/A}
 \left[\frac{1}{2\pi A}-(a+j/A)^2\right].
\]
For \(T<1\), exchange \(j,m\) and \(T,1/T\) in (1) before applying the same identity. The mark \(e(jz)\) becomes an exterior linear character of the longitudinal index, so (3) then uses \(\sqrt{N/T}(m\tau+k)\), multiplies each summand by \(e(mz)\), and uses prefactor \(-\sqrt{N/T}/8\). Thus in both evaluations the plane lattice has area \(S=\max(T,1/T)\ge1\), and a reduced basis is found by rational Gauss reduction after removing the common scalar \(\sqrt{SN}\).

For completeness, let \(\lambda_1\) be the shortest vector length. It is at least \(1/\sqrt N\) by the longitudinal imaginary spacing and horizontal period. Lines parallel to a shortest primitive vector have spacing \(h=S/\lambda_1\gg1\) since \(\lambda_1^2\le2S/\sqrt3\). Only \(O(R+1)\) such lines have perpendicular distance at most \(R\) from the origin, also for a lattice translate. Along one line with perpendicular distance \(t\), the absolute sum before the exterior prefactor is \(O((1+t^2)(1+1/\lambda_1)e^{-\pi t^2})\), by a one-dimensional Gaussian moment bound. Hence \(R=C_0\sqrt{b+\log(2N)+1}\) with a sufficiently large absolute \(C_0\) suffices to discard the distant lines. On a retained line with \(\lambda_1\ge1\) sum directly after clipping the longitudinal coordinate at a constant multiple of \(R\). When \(\lambda_1<1\), Poisson summation along this line turns its linear twist into a frequency shift and gives a Gaussian with frequency spacing \(1/\lambda_1>1\) times an explicit polynomial of degree at most two. Its prefactors grow at most polynomially in \(N,t\). The same cutoff bounds the tail. The projection onto the line merely translates the one-dimensional Gaussian and contributes a unit complex phase in its transform. All cutoffs may be rounded outwards by one lattice layer. Squared lengths of the unscaled input basis are rational, and the translations, twists and prefactors have polynomial bit precision cost. This proves a bound polynomial in \(b,\log N\) and the input bit lengths. It prices pointwise measurements for (1) at all the stated scales.

## What the phase samples recover

At \(z=0\), a uniform phase estimate of the \(N\)-th coefficient of (1) at \(T=1\) has variance \(\Omega(N)\), even for the real demodulated reading. Indeed take \(9/8\le m/\sqrt N,j/\sqrt N\le5/4\). There are \(\gg N\) pairs, each making a positive constant contribution to a frequency \(r=mj\in[81N/64,25N/16]\). At each such \(r\), and also at \(2N-r\), all terms of the corresponding coefficient have positive sign since \((u+v)^2\ge4mj/N\) for \(mj>0\). Other dyadic scales preserve this positivity. In the real demodulated reading the two frequencies \(r,2N-r\) therefore reinforce one another. Cauchy–Schwarz on the \(O(N)\) values of \(r\) followed by Parseval gives the variance bound for the single scale and for the unaveraged sum of scales. Subtracting the two known axis *coefficients* does not change this variance. The bound is for this specific estimator.

The same issue occurs at **each individual grid frequency** \(g\), even if all labels share a random phase and one first averages the demodulated reading over \(M\) equispaced translates of that phase. Take \(M\) a power of two up to \(\exp(CQ_N)\) and \(\ell=O(\log N)\) an odd prime coprime to \(N\). The projected coefficient keeps \(j\equiv g\bmod\ell\); the translates keep \(mj\equiv N\bmod M\). Assume \(N\) odd. On each scale \(|h|\le \tfrac12\log_2 N\), restrict to \(9/8\le u,v\le5/4\) and to odd \(m\). For each such \(m\), the two congruences select one class of \(j\bmod M\ell\). The lengths of both integer intervals are \(\gg N^{1/4}\); counting that class gives \(\gg N/(M\ell)\) pairs on each scale. Each contributes a positive absolute constant. For every frequency in this band all contributions are positive, as are those at the reflected frequency. The square of the sum at a surviving frequency therefore dominates the sum of the individual squares there, even when different scales or pairs give the same frequency. Parseval gives variance \(\gg N/(M\ell)\) for \(T=1\) and \(\gg N\log N/(M\ell)\) for the unaveraged sum over scales, on every \(g\). This applies to the real average over a uniformly random common shift. Its exact group mean is unchanged by the translates. The estimate also holds if the terms with \(|m|=1\) or \(|j|=1\) are first deleted from (1), since the counted rectangle avoids both and the remaining summands keep their signs. More general joint decoding and other quadrature rules are outside this variance calculation.

There is another literal evaluation rule. Integrating the full row at a fixed nonzero \(m\) annihilates all its terms unless \(m\mid N\). One can check every sampled \(|m|\) by gcd, including multiples of a prime factor. The cost of finding a useful row this way admits a direct bound that allows adaptive choices of the Gaussian scale and grid.

Suppose positive integers \(k\) are drawn with mass proportional to
\(w(k)=P(k)E(k)H(k)\), where \(P\) is a polynomial of degree at most \(D\) nonnegative on the positive integers, \(E\) is nonnegative and nonincreasing, and \(H\) is an arbitrary nonnegative \(B\)-periodic weight. Assume finite positive total mass. This includes a Gaussian envelope \(E(k)=\exp(-\pi k^2/X^2)\), any width \(X>0\), and a specified residue on a public grid. For a prime \(p\) put \(L=\lfloor(p-1)/((D+1)B)\rfloor\). Then
\[
 \Pr(p\mid k)\le\frac{2^D}{L+2^D}.
 \tag{4}
\]
For each positive multiple \(a\) of \(p\) and each \(1\le t\le L\), the vanishing \((D+1)\)-st backward difference at step \(Bt\) bounds \(P(a)\) above by the sum of the odd-indexed terms \(\binom{D+1}{i}P(a-iBt)\). Multiplying by \(E(a)H(a)\) and using monotonicity and periodicity bounds \(w(a)\) by the corresponding positive sum of \(w(a-iBt)\). For fixed \(i\ge1\) these points are distinct as \(t\) varies and lie in \([a-p+1,a-1]\). The sum of odd binomial coefficients is \(2^D\). Summing in \(t\) and then in \(a\) proves (4). For a plain Gaussian and \(X=p\), the atom at \(p\) alone has mass \(\gg1/p\).

Conditional on any past record, (4) still applies to a next draw of the displayed form. If \(p<q<2p\), \(D=O(Q_N)\), \(B=\exp(O(Q_N))\), then even \(\exp(O(Q_N))\) such draws have probability at most \(N^{-1/2+o(1)}\) of a proper gcd, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Arbitrary combined arithmetic block integrals and other proposal laws are outside this calculation. The full coefficient has equally strong factor labels across factor ratios. An affordable classical operation that integrates the phase with sufficient cancellation is still missing.

## A public split by factor size and gap

Some inputs already have elementary quarter-cost guarantees. Testing consecutive candidates by trial division finds \(p\) in that budget if \(p\le\exp(O(Q_N))\). An even \(N\) has the immediate factor two. For odd \(N\), test \(a^2-N\) for being a square from \(a=\lceil\sqrt N\rceil\) upwards. This reaches \(a=(p+q)/2\) within
\[
 1+\frac{p+q}{2}-\sqrt N
 =1+\frac{(q-p)^2}{2(\sqrt q+\sqrt p)^2}
 \ \le\ 1+\frac{(q-p)^2}{8\sqrt N}
\]
tests. Thus \(q-p\le N^{1/4}\exp(O(Q_N))\) also suffices, with a polynomial bit cost per test. The two searches can be interleaved without knowing which condition holds. In the middle, comparability \(p<q<2p\) ensures the single-scale Fourier contrast proved above, yet allows gaps comparable to \(\sqrt N\). The dyadic extension preserves the label strength also when, for example, \(p=N^{0.4+o(1)}\). At those ratios the full coefficient still has to be obtained. The complementary-phase result for the earlier elliptic series separately prices the contribution near rational centers on one of the public dyadic trials. [Phase cutoffs across factor ratios](scaling-the-rational-phase-cutoffs-across-factor-ratios.md)
