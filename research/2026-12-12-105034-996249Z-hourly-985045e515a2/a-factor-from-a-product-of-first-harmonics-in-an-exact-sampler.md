# A factor from a product of first harmonics in an exact sampler

An exact sampler on an odd squarefree semiprime already returns all the inputs to a nonnegative product whose mean determines a prime factor. Its bandwidth is two and its row count is logarithmic. The sampler runs in polynomial expected time. The reduction asks for a constant **absolute** error on the unnormalized product mean. A rare event dominates this mean, and its contribution can be quantified for ordinary independent draws.

## The output and its score

Let \(n=pq\) with distinct odd primes, and choose a public Jacobi-minus unit \(g\). Label the positive prime of \(g\) by \(p\) and the negative prime by \(q\). A Jacobi computation supplies the tag without identifying either label. Put \(L=\lceil\log_2(2n)\rceil\), \(h=24L\), and \(r=5L\). Take the planted, bit-averaged target model of [Canonical bins of an aligned quadratic evaluation](https://github.com/sashakolpakov/wimmelbilder/blob/6642dd2619da/research/2026-12-12-104324-338563Z-hourly-de7d5006a8e1/canonical-bins-of-an-aligned-quadratic-evaluation.md). One unit parent \(U\) is shared by all \(h\) independent monic quadratic rows. The first and second unit targets at \(U,U^2\) are \(1,g^{B_i}\), with independent fair bits integrated into the likelihood before normalization. The output on row \(i\) is \(S_i=f_i(U)\) and \(Z_i=f_i(1)+E_i\pmod n\). The independent reporting errors have the discrete Fejér law of bandwidth two,

\[
 \Pr(E_i=e)=\frac{1+\cos(2\pi e/n)}n .
\]

This bandwidth is admissible for every such \(n,g\), since \(q\ge3\). The cited sampler needs no balance promise or input factors at this bandwidth. Use the first \(r\) **distinct** output rows and form

\[
 T=\prod_{i=1}^r\left(1+\cos\frac{2\pi(Z_i-S_i)}n\right),
 \qquad \mu=\mathbb E T,\qquad A=(3/2)^r-1 .
\]

The other rows enter the posterior through their observations. The random variable satisfies \(0\le T\le2^r\). On a realized transcript it can be evaluated to absolute error \(2^{-b}\) in polynomial time in \(L+b\). For example, clamp each factor approximation to \([0,2]\) and approximate it within \(2^{-b-r}/r\). Telescoping bounds the product error by \(2^{-b}\).

## The mean and its precision

With these parameters,

\[
 \left|\mu-\left(1+\frac{A}{q-1}\right)\right|<1/16 .
\]

To see this, let \(C\) denote the negative-prime event \(U=1\pmod q\). The bit-averaged target leaves \(\Pr(C)=1/(q-1)\), independently of the positive-prime parent. On \(C^c\), conditional on the full positive-prime state and the posted \(S_i\), all \(Z_i\) are independent uniform residues. The reason is that the aligned value is uniform on a length-\(q\) progression and the error kernel has only frequencies \(0,\pm1\). Consequently \(\mathbb E[T\mid C^c]=1\) exactly. On \(C\) and \(U=1\pmod p\), all \(f_i(1)=S_i\pmod n\), so the independent errors give \(\mathbb E[T\mid C,U=1\bmod p]=(3/2)^r\). Indeed the cosine mean of the error is \(1/2\).

The probability of a generic positive-prime parent is

\[
 \beta_p=\frac{p-2}{(2-1/p)^h+p-2}\le n(5/3)^{-h}.
\]

Its contribution to the discrepancy is at most \(2^r\beta_p/(q-1)\le 2^r n(5/3)^{-h}<1/16\), using \((5/3)^2>2\) and \(n<2^L\). This proves the claim including for unbalanced inputs.

The neighboring predictions \(1+A/(j-1)\) and \(1+A/j\) for candidate integers \(3\le j<n\) differ by at least \(A/n^2>2\). The last inequality follows from \((3/2)^5>4\) and \(2^L\ge2n\). An estimate of \(\mu\) within \(1/4\) therefore identifies \(q\) uniquely by a binary search among these decreasing rational predictions and a final division check. All comparisons need polynomially many bits. This transfers semiprime factorization to the stated aggregate. Directly averaging the available samples has a different cost.

## Independent simulation

Total variance through the indicator of \(C\) gives the exact lower bound

\[
 \operatorname{Var}(T)\ge(q-2)(\mu-1)^2 .
\]

For \(t\) independent transcripts, the probability any has \(C\) is at most \(t/(q-1)\). Conditional on none having \(C\), the sample mean is nonnegative with expectation one. Markov's inequality therefore gives

\[
 \Pr(\overline T_t\ge \mu/2)\le \frac{t}{q-1}+\frac2\mu .
\]

On balanced semiprimes \(q\asymp\sqrt n\), this tends to zero whenever \(t=o(\sqrt n)\). This calculation applies to the empirical mean and leaves analytic or coupled ways of computing the aggregate open. The result uses a polynomial-time sample from the stated joint law and a polynomial-time score for each sample. An algorithm computing the score's mean within the required absolute error in \(L_n[1/4,O(1)]\) time remains open.
