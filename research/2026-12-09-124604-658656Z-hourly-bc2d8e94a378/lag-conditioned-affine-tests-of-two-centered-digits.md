# Affine tests of two centered digits at a prescribed lag of slope three

Let \(n>1\) be odd, with the exact number \(r=\omega(n)\le4\) supplied. Put \(e_m(v)=\exp(2\pi i v/m)\), and write \([v]_m\) for the least nonnegative residue. Fix arbitrary lows \(u_1,u_2\in[0,n)\). Independently draw \(U_i=u_i+nj_i\bmod n^2\) from the law proportional to \(\big|\sum_{z^2=1\bmod n^2}e_{n^2}(U_i z)\big|^2\), conditional on the indicated low. Define the lag \(Z=[j_2-3j_1]_n\).

For every \(t\in\mathbb Z/n\), there is an exact sampler for the complete path of any fixed-depth tree of affine strided interval tests of \((j_1,j_2)\) conditional on \(Z=t\). The expected bit work is polynomial in the input length. More generally, take an independent \(A\in\mathbb Z/n\) with a supplied exact sampler, allowing its prior to depend on the public \(t\). Conditional on \(Z+A=t\bmod n\), one can return **the full value of \(A\) and the requested test path**. This uses a constant expected number of prior draws even for a point mass. The path can depend on \(A,t,u_1,u_2\), preceding test bits and an independent public random seed. The theorem charges the prior sampler and test construction at their actual costs. Fixed depth refers to the number of requested tests of the two hidden digits. This result arose in joint discussion of equality conditioning. [Independent centered digits and affine tests](affine-interval-tests-of-independent-centered-digits.md)

## Density of the lag

For a whole prime power \(d=p^e\parallel n\), put \(P_d=n/d\). The local density of \(j_i=x\bmod d\) relative to uniform is
\[
 f_{i,d}(x)=1+\cos\!\left(\frac{4\pi [P_d^{-2}(u_i+nx)]_{d^2}}{d^2}\right).
 \tag{1}
\]
The inverse is taken modulo \(d^2\). Indeed, the two signs for roots of one on this prime power squared give \(1+\tfrac12\sum_{z=\pm2}e_{d^2}(P_d^{-2}u_i z)e_d(P_d^{-1}xz)\). The CRT factors the conditional digit law into these mean-one local densities. This also proves (1) at zero and nonunit lows. [Local sign expansion](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

The density of \(Z=t\) relative to uniform on this component is
\[
 L_d(t)=d^{-1}\sum_{x\bmod d} f_{1,d}(x)f_{2,d}(3x+t).
\]
In this product a pair \(z_1,z_2\in\{0,2,-2\}\) survives averaging only if \(z_1+3z_2=0\bmod d\). The nine integer sums are the distinct even numbers from \(-8\) to \(8\). Of the odd prime powers \(d>1\), only \(d=3\) divides a nonzero sum. Thus \(L_d=1\) for all \(d\ne3\). At \(d=3\) the second factor is constant in \(x\), giving \(L_3(t)=f_{2,3}(t)\). Write \(L(t)=n\Pr(Z=t)\). Then
\[
 L(t)=
 \begin{cases}
 f_{2,3}(t),&3\parallel n,\\
 1,&\text{otherwise}.
 \end{cases}
 \qquad 1-\cos(\pi/9)\le L(t)\le 2 .
 \tag{2}
\]
The lower bound uses the minimum of cosine on the nine-point grid. For any anchor prior, \(n\Pr(Z+A=t)=\mathbb E_A L(t-A)\). If \(3\parallel n\), draw \(A\) and accept with probability \(L(t-A)/2\), repeating with fresh proposals until acceptance. Otherwise retain the first proposal. This gives the exact conditional anchor, and \(L(t-A)\) evaluated at an unconditioned draw is a bounded estimator of the displayed normalized probability. An independent uniform binary fraction and successively refined certified cosine enclosures implement each coin in expected polynomial bit work. We now condition on the fixed lag \(b=[t-A]_n\), using \(b=t\) in the unanchored case.

## Sampling the tests on a fixed fiber

On the fiber write \(j_1=x,\ j_2=[3x+b]_n\). The conditional CRT coordinates of \(x\) are independent, with local densities \(f_{1,d}(x)f_{2,d}(3x+b)/L_d(b)\). Strip all powers of \(3,5,7\) from \(n\) by exact division. Write \(P\) for their product with full multiplicities and \(N=n/P\). For each present \(d=p^e\) with \(p=3,5,7\), propose \(x_d\) uniformly modulo \(d\) and accept with probability \(f_{1,d}(x_d)f_{2,d}(3x_d+b)/4\). Both factors are bounded by two. The average acceptance is \(L_d(b)/4\), bounded below uniformly by (2). Lazy cosine evaluation again has polynomial expected bit cost, including for large \(e\). Combine the accepted coordinates into \(x_P=[x]_P\), taking \(x_P=0\) for \(P=1\). If \(N=1\) this already determines the tests.

For \(N>1\) use \(x=x_P+P s,\ s\bmod N\). The remaining density relative to uniform \(s\) is a finite sum \(\sum_k c(k)e_N(ks)\). Use the expansion with positive signs as in (1). A pair of addresses \(Z_i\bmod N^2\), having local labels \(z_i\in\{0,2,-2\}\) on each whole prime power squared, contributes at \(k=[Z_1+3Z_2]_N\). Its coefficient equals
\[
 2^{-a_1-a_2}
 e_{N^2}\!\left(P^{-2}(u_1 Z_1+u_2 Z_2)\right)
 e_N\!\left(P^{-1}\{x_P Z_1+(3x_P+b)Z_2\}\right),
 \tag{3}
\]
where \(a_i\) counts the nonzero labels of \(Z_i\). To see the scaling, CRT on \(P^2,N^2\) gives the \(i\)-th phase on \(N^2\) as \(e_{N^2}(P^{-2}(u_i+nj_i)Z_i)\). Substituting \(n=PN\) and the fiber parameter gives (3) times \(e_N(ks)\). The remaining local mean factors all equal one.

The differences of the nine possible sums \(z_1+3z_2\) are units at every prime dividing \(N\). At a supplied \(k\), compute \(\gcd(N,k-\lambda)\) for the nine sums \(\lambda\). These pairwise coprime gcds must multiply to \(N\) to give an address. On a match, \(\lambda\) uniquely specifies \(z_1,z_2\) on each of the corresponding gcd blocks. Their squares give \(Z_i\bmod N^2\) by CRT. For each \(i\), the product \(E\) of its active blocks is a unitary divisor of \(N\) and \(a_i=\omega(E)\). We know \(\omega(N)=r-\omega(P)\). Recognize one and prime powers by exact integer root and primality tests on \(E,N/E\). If neither part is one or a prime power, both counts must be two. This prices every requested coefficient, and there are at most \(9^{\omega(N)}\) nonzero coefficients, all of modulus at most one. In particular \(c(0)=1\).

After substitution each tree test has the form \([C(x_P+Ps)+D]_n\in I\). Set \(r_0=[Cx_P+D]_P\). The least residue in the test is
\[
 r_0+P\left[C s+(Cx_P+D-r_0)/P\right]_N .
\]
Keeping precisely the sites of \(I\) congruent to \(r_0\bmod P\) gives a cyclic interval modulo \(N\), possibly empty or full. Thus the entire tree is a univariate affine interval tree. Its coefficients and offsets can be reconstructed for every hypothetical path from the supplied test rules.

For completeness, let \(h\) be the fixed depth and \(L_0=\lceil\log_2(2N)\rceil\). For each leaf indicator \(H(s)\) the univariate algorithm builds a nonnegative envelope of total mass at most \((1+2L_0)^h\) dominating \(\left|N^{-1}\sum_s H(s)e_N(ks)\right|\) at each \(k\). Its mass on any frequency interval is computable in polynomial bit work by splitting the \(h\) interval Fourier envelopes into signed dyadic intervals and counting lattice points in fixed dimension. Bisect and discard intervals of mass at most \(\varepsilon\). The search uses \(O((1+(1+2L_0)^h/\varepsilon)L_0)\) interval queries. Applying (3) at the listed singleton frequencies drops at most \(9^{\omega(N)}\varepsilon\) from the leaf probability in absolute error. Each retained leaf character sum is computed to the same absolute precision by fixed-dimensional weighted counting with the physical interval constraints. [Envelope, character evaluation and lazy selection](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

At refinement \(v\ge1\) use \(\varepsilon=2^{-v}/(16\cdot2^h9^{\omega(N)})\) and certify each retained weighted term to absolute error \(\varepsilon\). All leaf cumulative boundaries then have error at most \(2^{-v}/8\). Compare to the same uniform binary fraction throughout, reading \(v+3\) bits. Ambiguity requires distance \(O(2^{-v})\) to one of at most \(2^h\) boundaries, including when some coincide. The \(O_h(2^v\operatorname{poly}(\log n))\) work per refinement through \(L_0\) therefore gives polynomial expected work, with polynomial dependence also on the written test parameters. On the branch still ambiguous at \(L_0\), scan all \(N\) frequencies once and cache the matching addresses. That branch has probability \(O_h(1/N)\). All further refinements use only the cached terms, at polynomial precision cost paid by the same geometric ambiguity bound. Uniformity of these invoices in \(b,x_P,u_1,u_2\) permits the prior and small-prime draws above. The sampler returns the requested leaf almost surely. A request for both full hidden words would require a separate cost bound when test depth grows with \(\log n\).
