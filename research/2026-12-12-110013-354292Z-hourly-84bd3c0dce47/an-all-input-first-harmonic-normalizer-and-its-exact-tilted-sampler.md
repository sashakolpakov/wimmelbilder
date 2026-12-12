# An all-input first-harmonic normalizer and its exact tilted sampler

Alexander Kolpakov — Thanksgiving 2026

For every odd modulus \(n>1\), one prescribed unit observation and one independently averaged unit observation give an exact quadratic sampler. A product of \(r\) first harmonics of its numerical outputs has mean \(1+((3/2)^r-1)/\varphi(n)\). Both the original joint law and its reweighting by that product can be sampled in expected polynomial bit time, including their common hidden parent. An additive \(1/4\) estimate of the unnormalized mean at \(r=5\lceil\log_2(2n)\rceil\) would give the full factorization. The second target here is independently Haar on all units at each row. A bit shared across several native primes in the earlier planted model couples their likelihoods and requires separate analysis. [First-harmonic products for a planted semiprime](https://github.com/sashakolpakov/wimmelbilder/blob/059565ee6f45186e2b8081d612aec4f0c501da76/research/2026-12-12-105034-996249Z-hourly-985045e515a2/a-factor-from-a-product-of-first-harmonics-in-an-exact-sampler.md)

## An exact joint law

Let \(U\) be uniform on the units modulo \(n\), shared by \(r\) independent monic quadratics \(f_i(T)=T^2+A_iT+B_i\) with uniform coefficients. At each \(p^a\parallel n\), mask a unit evaluation by a fresh uniform unit square and replace a nonunit evaluation by a fresh uniform unit. Use independent masking randomness at the two sites \(U,U^2\) and across rows and prime powers. Condition the first masked reading at \(U\) to equal one. For the second, draw a fresh Haar-unit target and condition on its equality with the masked reading at \(U^2\), integrating the target before normalizing. For any realized second masked reading, this equality has probability exactly \(1/\varphi(n)\). Thus it leaves the distribution from the first constraint unchanged. The averaged likelihood factorizes across rows even if the two sites coincide.

Post the true \(S_i=f_i(U)\) and the smoothed aligned value \(Z_i=f_i(1)+E_i\bmod n\), with independent errors of law
\[
      K(e)=\frac{1+\cos(2\pi e/n)}{n},\qquad e\bmod n.
\]
An exact error draw proposes a uniform residue \(e\) and accepts with probability \((1+\cos(2\pi e/n))/2\), of mean \(1/2\). Comparison with fresh uniform bits using certified trigonometric enclosures has a geometric precision tail and polynomial expected bit cost. Ordinary Taylor bounds after argument reduction suffice. The same coin implements the bounded cosine rejections below.

For every fixed \(U\), \(A_i,S_i\) were independent uniform before observation, by the bijection \(B_i=S_i-U^2-A_iU\). Hence the parent stays Haar and the \(A_i\) stay uniform, independently of all \(S_i\). At \(p\), the posterior field value of \(S_i\) has the law of the square of a uniform field element: zero has probability \(1/p\), and every nonzero square has probability \(2/p\). Higher digits are uniform conditional on the field value, because the first likelihood depends only on the field quadratic character. These laws are independent across prime powers.

To sample one \(S_i\) without a factor list, draw a uniform residue \(x\bmod n\) and trial-factor its gcd with \(n\). At each discovered prime \(p\), extract the full power \(p^a\parallel n\) and use a fresh uniform multiple of \(p\) modulo \(p^a\). On the complementary cofactor use \(x^2\). Conditional on the set of discovered primes, \(x\) is Haar on the units of that cofactor; the square is uniform on its unit squares, including the required higher digits. Combine by CRT. The expected sum of the distinct primes in the gcd is \(\sum_{p\mid n}p/p=\omega(n)\), which bounds the number of trial candidates apart from a constant and polynomial bit overhead. This uses a separate ticket and separate random choices per row. Drawing \(A_i\), computing \(B_i\), and drawing \(E_i\) completes the joint sample.

Even the integrated second target can be posted if desired. For \(v=f_i(U^2)\), set \(d=\gcd(n,v^L)\), with \(L=\lceil\log_2(2n)\rceil\) and modular powering. This contains precisely the full native powers at which \(v\) is a nonunit. On \(d\) draw a Haar unit, and on \(n/d\) multiply \(v\) by the square of an independent Haar unit. Their CRT combination is the second target conditional on the polynomial data. All formulas below integrate over this optional output.

## The scalar and the tilted parent

Write \(e_n(t)=\exp(2\pi i t/n)\). Conditionally on \(U=u\),
\[
  f_i(U)-f_i(1)=(u-1)(u+1+A_i)
\]
is uniform on the subgroup \((u-1)\mathbb Z/n\mathbb Z\), independently across rows and independently of \(S\). Its primitive character average is exactly \({\bf1}_{u=1\bmod n}\), including repeated native prime factors. The first Fourier coefficient of \(K\) is \(1/2\) for every odd \(n\ge3\). For supplied rational \(-1\le\kappa_i\le1\), put
\[
 T=\prod_{i=1}^r\left(1+\kappa_i\cos(2\pi(Z_i-S_i)/n)\right),
 \qquad W=\prod_{i=1}^r(1+\kappa_i/2).
\]
Each factor is nonnegative. The conditional expectation of \(T\) is \(W\) at \(u=1\) and one at every other unit. Therefore
\[
       \mathbb E T=1+\frac{W-1}{\varphi(n)}.                         \tag{1}
\]

For the law tilted by \(T\), first choose an ambient residue: give residue one weight \(W\) and each other residue weight one. This needs only a rational coin with probability \(W/(n-1+W)\) for the special atom and a uniform draw on the other \(n-1\) residues otherwise. Repeat on a nonunit. Its acceptance is \((\varphi(n)-1+W)/(n-1+W)\ge(\varphi(n)-1)/(n-1)\). Since \(\varphi(n)\ge2\) and \(n/\varphi(n)=\prod_{p\mid n}(1+1/(p-1))\le1+\omega(n)\), the expected trial count is polynomial in \(L\). The product bound follows by ordering the distinct primes and using \(p_j-1\ge j\). This gives precisely the tilted parent at every supplied choice of the \(\kappa_i\).

At this parent, generate each row separately from its original fixed-parent law above and retain it with probability \((1+\kappa_i\cos(2\pi(Z_i-S_i)/n))/2\). Conditional acceptance is \(1/2\) at every \(u\ne1\) and \((1+\kappa_i/2)/2\ge1/4\) at \(u=1\). Retry only that row. Fixed-parent conditional independence makes the resulting bank exactly the desired tilted joint law, including \(U,A_i,B_i,S_i,E_i,Z_i\). If generating an optional second target, do so after acceptance of its row. The expected bit cost is polynomial in \(r,L\) and the written lengths of all coefficients. In particular, sampling the parent near its tilted transition does not need \(\varphi(n)\) or the normalizing scalar in (1).

## Integer recovery and checks

Take all \(\kappa_i=1\), \(r=5L\), and \(A=(3/2)^r-1\). The candidates \(1+A/j\), \(1\le j\le n\), are decreasing, and neighboring values differ by at least \(A/n^2>2\). Indeed \(2^L\ge2n\) and \((3/2)^5>4\). One estimate of (1) within \(1/4\) recovers the integer \(\varphi(n)\) by binary search. The score of one transcript is computable to any \(2^{-b}\) absolute error in polynomial bit time in \(b,L\), by approximating each bounded factor to \(2^{-b-r}/r\).

To split a composite given \(H=\varphi(n)\), first handle primes, exact integer powers and factors of two. At any remaining cofactor \(m\mid n\), \(\varphi(p^a)\mid H\) for each \(p^a\parallel m\). Write \(H=2^v t\) with \(t\) odd. For a uniform unit \(a\bmod m\), try \(\gcd(a^{2^jt}-1,m)\) for \(0\le j\le v\). At different odd primes the two-parts of the multiplicative orders of the reductions of \(a\) are independent. In the cyclic field unit group the \(2\)-adic order exponent has no atom exceeding \(1/2\). Hence two distinct bases have different such exponents with probability at least \(1/2\); one ladder gcd then includes one prime and excludes the other. Verify proper divisors by division and recurse, reusing \(H\). This gives full verified factorization in polynomial expected overhead when the stated scalar is supplied; a failed probabilistic estimate can be retried with independently amplified accuracy. Even inputs reduce to their odd part.

Under the original law \(\Pr(U=1)=1/\varphi(n)\), and \(\mathbb E[T\mid U\ne1]=1\). Total variance gives \(\operatorname{Var}(T)\ge(\varphi(n)-1)(\mathbb ET-1)^2\). For \(s\) independent untilted draws, a union bound and Markov's inequality give \(\Pr(\overline T_s\ge\mathbb ET/2)\le s/\varphi(n)+2/\mathbb ET\). This applies to ordinary empirical means. Equation (1) prices the oracle precision even when the original and tilted joint samplers are both available.

There is a lower-variance unbiased estimator at every tilt. Count independent uniform ambient residues up to and including the first unit. The count \(G\) is geometric of mean \(n/\varphi(n)\), so
\[
 \widehat\mu=1+\frac{W-1}{n}G,\qquad
 \operatorname{Var}(\widehat\mu)=(\mathbb ET-1)^2(1-\varphi(n)/n).       \tag{2}
\]
All arithmetic in (2) is rational. Compute \(W-1\) exactly and keep the signed correction separately when the mean is close to one; \(W=1\) returns one exactly. The correction itself has relative variance \(1-\varphi(n)/n\) when nonzero. The whole estimator has relative variance at most one since \(\mathbb ET\ge1/2\). Independent averaging therefore gives relative accuracy \(\epsilon\) with constant confidence in \(O(\epsilon^{-2})\) expected-polynomial-cost draws; median amplification gives higher confidence. It gives constant absolute accuracy in polynomial expected work throughout \(|W-1|\le n\,\operatorname{poly}(L)\), since \(n/\varphi(n)\le1+L\). At amplified \(W\) of order \(n^2\) and \(\varphi(n)\) of order \(n\), unit absolute error asks for order \(1/n\) relative accuracy in the correction. The relative bound alone does not price that precision at subexponential quarter-scale cost.

Exact finite controls at \(n=9,15,21,25,27,45\) enumerate 81,800 parent/coefficient states, average out the second target at every field-support pattern, and check the whole joint table of \(S_i\) and the centered difference at each of 88 parents. They verify primitive-character cancellation in the cyclotomic quotient and compare 176 parent probabilities under the two rational tilt profiles. Seven moduli, also including 175, pass both perturbed-scalar endpoint decodes. Exhaustive base ladders on all four moduli with distinct prime factors meet the one-half success bound. These tests use known small factors for the reference calculations.
