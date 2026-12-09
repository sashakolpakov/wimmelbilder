# Fourier power of the unrestricted square source

The [fixed-bin proof](fixed-bin-factor-bit-readings.md#an-exact-arithmetic-signal) and the [balanced-period proof](balanced-period-fourier-reduction.md) use unrestricted square draws for a product of distinct odd primes. The [unit-conditioned all-input proof](all-input-unit-square-fourier-reduction-2026-12-05.md) treats repeated prime powers with a different spatial law. Here we extend the unrestricted law. Its exact unnormalized Fourier power is publicly computable at a specified frequency. The expected quarter-exponent consequence remains conditional on a classical sampler for the normalized law.

## The square source and its power

Let \(N\) be a positive odd nonsquare composite. Fix a unit \(d\bmod N\) with Jacobi symbol \((d/N)=-1\). Let \(R\) be uniform on all residue classes modulo \(N\), including zero and nonunits, and \(b\) an independent fair bit. Set \(A=d^bR^2\bmod N\) and define
\[
 f(x)=N\Pr(A=x)-1,\qquad
 \widehat f(k)=\frac1N\sum_{x\bmod N}f(x)e^{-2\pi i kx/N}.
\]
A signed spatial record is obtained by a fair choice between \(A\) with weight \(+2\) and a uniform residue with weight \(-2\). For the output \((X,W)\) this gives \(\mathbb E[W\mathbf1_{X=x}]=f(x)/N\). The naming unit stays fixed and successive records use fresh coins.

The mean is zero, so \(\widehat f(0)=0\). For \(1\le k<N\), put \(g=\gcd(k,N)\), \(m=N/g\) and \(a=k/g\). The variable \(R\bmod m\) is uniform, and the uniform arm has zero additive coefficient at nonzero \(k\). With
\[
 G_m(u)=\sum_{x\bmod m}e^{2\pi i u x^2/m},
\]
the coefficient is
\[
 \widehat f(k)=\frac{G_m(-a)+G_m(-ad)}{2m}.
\tag{1}
\]
We will use the following two elementary identities for odd \(m\) and units \(u,d\bmod m\):
\[
 |G_m(u)|^2=m,\qquad G_m(ud)=(d/m)G_m(u).
\tag{2}
\]
For the magnitude, the change of variables \((x,y)\mapsto(x-y,x+y)\) is bijective modulo \(m\). It turns the double sum for \(|G_m(u)|^2\) into \(\sum_{v,w\bmod m}e^{2\pi i uvw/m}\). Summing over \(w\) gives zero except at \(v=0\), where it gives \(m\).

For the ratio at an odd prime \(p\), write \(\chi_p\) for the Legendre character, with \(\chi_p(0)=0\). Each \(t\bmod p\) has \(1+\chi_p(t)\) square roots. The constant term in this count contributes zero to \(G_p(u)\), and the substitution \(t\mapsto d^{-1}t\) multiplies the character sum by \(\chi_p(d)\). At \(p^e\), \(e\ge2\), write \(x=y+p^{e-1}z\), where \(y\bmod p^{e-1}\) and \(z\bmod p\). The \(z^2\) term vanishes modulo \(p^e\). The sum over \(z\) is zero unless \(p\mid y\), in which case it equals \(p\). Setting \(y=pw\) in those terms gives \(G_{p^e}(u)=pG_{p^{e-2}}(u)\), with \(G_1=1\). The ratio at \(p^e\) is therefore \(\chi_p(d)^e\), including the ratio \(1\) for even \(e\). The Chinese remainder theorem expresses the global sum as the product of the prime-power sums with fixed unit multipliers in their arguments. In each factor, replacing \(u\) by \(ud\) multiplies by the local ratio. Their product is \((d/m)\).

Equations (1) and (2) give the exact power
\[
 w(k)=|\widehat f(k)|^2=
 \begin{cases}
 0, & k=0,\\[2mm]
 \dfrac{1}{m}\,\mathbf1_{\{(d/m)=1\}},
 & 1\le k<N,\quad m=N/\gcd(k,N).
 \end{cases}
\tag{3}
\]
The classical evaluation \(G_m(u)=(u/m)\varepsilon_m\sqrt m\), with \(\varepsilon_m=1\) for \(m\equiv1\pmod4\) and \(i\) for \(m\equiv3\pmod4\), gives the primitive amplitude at a specified unit \(u\) as a signed real or imaginary square root. Formula (3) needs only the ratio and magnitude in (2). A draw from normalized power is a global sampling operation. [Murty and Pathak, Theorem 1.1 and Lemma 5.1](https://ncatlab.org/nlab/files/RamMurtyPathak-GaussSum.pdf)

## Normalization and public access

For every divisor \(m>1\) of \(N\), the frequencies of reduced denominator \(m\) are \(k=(N/m)a\), with \(1\le a<m\) and \(\gcd(a,m)=1\). Thus the normalization is
\[
 Z=\sum_{k\bmod N}w(k)
   =\sum_{\substack{m\mid N,\ m>1\\(d/m)=1}}\frac{\varphi(m)}{m}.
\tag{4}
\]
It is positive. If \(p^2\mid N\), then \(p^2<N\) because \(N\) is nonsquare, and \((d/p^2)=1\). For squarefree \(N\), a prime divisor with positive local sign gives a contributing denominator. If all local signs are negative, their product is negative, so the number of primes is odd and, by compositeness, at least three. The product of any two is a proper denominator with sign \(+1\). In all cases, \(m=N\) is excluded by the sign of \(d\). Every frequency with \(w(k)>0\) has \(1<m<N\), so its gcd with \(N\) is a proper divisor.

At a specified \(k\), the gcd, the exact quotient \(m\), and the Jacobi symbol give the rational number \(w(k)\) in deterministic polynomial bit work. Formula (4) describes the normalizer for the proof. The descriptor offers neither a factorization nor a list of divisors or their totients. In particular, a query returning positive \(w(k)\) has already encountered a proper gcd at that same \(k\).

For \(N=pq\) with distinct odd primes, name \(p\) as the prime with \((d/p)=1\). The only positive denominator is \(p\). We have \(Z=(p-1)/p\) and each nonzero multiple of \(q\) below \(N\) has normalized mass \(1/(p-1)\). For integers \(0\le h\le N\), the exact normalized mass of the prefix \(0\le k<h\) is
\[
 \frac{\max\{0,\lfloor(h-1)/q\rfloor\}}{p-1}.
\tag{5}
\]
This formula uses the hidden \(p,q\). The public pointwise comparison in (3) supplies no efficient method here for cumulative masses, for normalization, or for drawing a supported frequency. This observation gives no runtime lower bound.

## Conditional expected work

Suppose a classical routine, for every eligible pair \((N,d)\), uses its public descriptor, signed spatial records and the exact pointwise access (3). Suppose it returns a frequency within total variation \(1/12\) of \(w/Z\) with uniform expected bit work and expected query count bounded by
\[
 \operatorname{poly}(\log N)\exp(O(Q_N)),
 \qquad Q_N=(\log N)^{1/4}(\log\log N)^{3/4}.
\]
Then the probability that its answer gives a verified proper divisor is at least \(11/12\). Finite small inputs can be handled directly. No sampler with the required bound is acquired here.

The search for \(d\) uses uniform residue trials. The sign is a nontrivial character on units since \(N\) is nonsquare, so half the units are eligible. The bound \(\varphi(N)/N\ge 1/(1+\log_2 N)\) from the [unit-conditioned proof](all-input-unit-square-fourier-reduction-2026-12-05.md#5-the-paid-spatial-description) gives polynomial expected search cost. A signed record and a pointwise query also have polynomial expected cost uniformly conditional on the history before a fresh call. Summing these conditional bounds over adaptively requested calls charges all record production. The actual implementation can stop on any verified proper gcd during naming-unit trials or record production. On the same random tapes, the ideal procedure continues through those exits, so its success probability lower-bounds actual success and its work upper-bounds actual work. This accounting retains the original unrestricted reference law.

Repeat with the same eligible \(d\) and fresh coins until a proper factor is found. Reaching the \(j\)-th attempt has probability at most \((1/12)^{j-1}\), and its conditional expected work has the uniform bound above. The sum of the expected costs has the same scale even when cost and success within one attempt are dependent.

For arbitrary positive integer input \(N\ge2\), remove factors of two, use exact deterministic primality testing, and reduce a perfect power to its base while recording the multiplicity. Each unreduced composite is odd and nonsquare. After a verified proper factor, recurse on the divisor and its quotient. As in the [unit-conditioned recursion](all-input-unit-square-fourier-reduction-2026-12-05.md#6-the-precise-conditional-complexity-consequence), a split preserves the total prime multiplicity across the active inputs, and a compression strictly reduces it. There are at most \(\log_2N\) prime leaves and at most that many compressions. Summing the uniform conditional expected costs over this \(O(\log N)\)-node tree gives complete expected \(L_N[1/4,O(1)]\) work under the sampler assumption. Final primality and product checks certify the factorization.

The spatial source and semiprime identity are inherited from the linked completed proofs. This note supplies their unrestricted prime-power extension and the corresponding conditional access model. The calculation is elementary, with no literature priority claim or experimental runs.
