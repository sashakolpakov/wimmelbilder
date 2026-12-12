# A single factored Jacobi numerator in the identity class

Let \(N\) be an odd composite integer, \(X=\lfloor\sqrt N\rfloor\), and \(p\) its least prime divisor. We construct a positive, fully factored \(H<4096N^3\) with \(H\equiv1\bmod 8N\). A draw costs expected polynomial bit work in \(\log N\). Its ordinary signed Jacobi prefix, averaged over the source and corrected by a universal square contribution, separates \(y<p\) from \(y\ge p\). The input to the remaining Fourier-sum problem is one real character with a period of \(O(\log N)\) bits. Computing its required ensemble mean at the factoring target cost remains open.

## A prime chosen by modular inversion

Put \(Q=8N\), \(J=32N\). Generate an exact uniform integer \(R\in[1,JQ]\) with its prime factorization. Reject the trial if \((R,Q)>1\). Form
\[
            s=Q+[R^{-1}]_Q,\qquad H=Rs ,
\]
where the brackets give the least nonnegative residue. Reject unless \(s\) is prime and \(s\nmid R\). Restart the entire trial after any rejection. The last condition makes \(s\) an odd prime of exponent one in \(H\). Factored uniform integer generation takes expected polynomial bit work; ordinary deterministic primality tests suffice. [Kalai, *Generating Random Factored Numbers, Easily*](https://doi.org/10.1007/s00145-003-0051-5)

Before the \(s\nmid R\) test, every prime \(Q<s<2Q\) has the same probability. Indeed the unit classes of \(R\) are uniform and inversion permutes them. Given such an \(s\), put \(r_s=[s^{-1}]_Q\). The possible \(R\)'s are precisely
\[
                 r_s+Qj,\qquad 0\le j<J ,
 \tag{1}
\]
with equal probabilities, including their actual factorizations from the generator. No oracle for factoring an integer on a prescribed progression is used. The joint probability per raw trial of passing the unit and prime tests is exactly \((\pi(2Q)-\pi(Q))/Q\), which is of order \(1/\log Q\) for sufficiently large \(Q\) by the ordinary prime number theorem. On each progression at most a fraction \(1/s+1/J\) fails the last test, since \(Q\) is invertible modulo \(s\). After this test the prime marginal is weighted by its number of retained indices. All later mean bounds hold uniformly in \(s\), so no uniformity of that final marginal is required. We have \(H<JQ\,2Q=4096N^3\), \(H\equiv1\bmod Q\), and all prime factors of \(H\) are supplied.

## Finite mean and the least prime

For an odd \(1\le x\le X\), call its primes dividing \(N\) native, and its remaining primes external. Define
\[
 m_N(x)=
 \begin{cases}
 0,&\text{some external prime has odd exponent in }x,\\
 \displaystyle\prod_{\ell\mid x,\ \ell\nmid N}(1-1/\ell),
       &\text{otherwise}.
 \end{cases}                                                     \tag{2}
\]
The empty product has value one. With \(s\) fixed and (1) unrestricted, \(H=s r_s+sQj\). Modulo a native prime this is always one. Modulo the product of the distinct external primes in \(x\) it is a bijective affine map of \(j\), since \(s>Q>X\). The complete mean is therefore (2): an odd local exponent has a Legendre symbol of mean zero; an even positive exponent contributes its unit density. The Jacobi symbol is bounded by one. A terminal partial period gives error at most \(2x/J\) relative to the complete mean, including \(x=1\). Conditioning on \(s\nmid R\) changes a bounded mean by at most \(2(1/s+1/J)\). Consequently, uniformly for every prefix \(y\le X\),
\[
 \left|\mathbb E\sum_{1\le x\le y,\ x\ {\rm odd}}(H/x)
                 -\sum_{1\le x\le y,\ x\ {\rm odd}}m_N(x)\right|
 \le \frac{X(X+1)}{J}+2X\left(\frac1Q+\frac1J\right).
 \tag{3}
\]
The right side is below \(1/16\) for all sufficiently large \(N\); a fixed initial range can be handled directly. The same bound holds with any fixed multipliers of magnitude at most one inside both sums.

Put
\[
                 B(A)=\sum_{\substack{a\le A\\a\ {\rm odd}}}
                                \frac{\varphi(a)}a .
\]
At \(x=a^2\) the value \(m_N(x)\) is at least \(\varphi(a)/a\), with equality if \(p\nmid a\) and no other native prime divides \(a\). Before \(p\) all nonsquares have an external prime to odd order, so (2) gives a total of exactly \(B(\lfloor\sqrt y\rfloor)\). At and above \(p\) the nonsquare \(p\) has weight one, all other nonsquare terms are nonnegative, and all square terms still dominate the baseline. Thus the corrected ideal mean is zero below \(p\) and at least one thereafter, on every input, including prime powers.

The universal baseline itself has a constant-absolute-error, polynomial-bit-cost estimator. For completeness, expand \(\varphi(a)/a=\sum_{d\mid a}\mu(d)/d\). For odd \(d\) subtract the main term \(A/(2d)\) from the number of odd multiples \(d k\le A\); the residual is bounded by one. Add back \(A\sum_{d\ {\rm odd}}\mu(d)/(2d^2)=4A/\pi^2\). Beyond a cutoff \(D\ge\max(A,4A/\varepsilon)\) the absolute residual sum is at most \(A/(2D)\). On each dyadic block \(R_0\le d<2R_0\) up to \(D\), a uniform factored integer \(d\) estimates the remaining sum on that block: multiply its residual times \(\mu(d)/d\) by the block length, and use zero for even \(d\). Each resulting observation has absolute value at most one. Dyadic draws including the last truncated block can instead be taken on its full dyadic interval and set to zero past \(D\). Generate a uniform factored integer up to the upper endpoint and reject the lower half. Numerical cost is polynomial in \(\log(2A),1/\varepsilon\) and \(\log(1/\zeta)\) for failure probability \(\zeta\), by stratified averaging with a guard for \(O(\log(2D))\) blocks. Evaluate the elementary constant with \(O(\log(2A/\varepsilon))\) guard bits. No factorization of \(N\) enters this calculation.

## A Fourier estimate that suffices

On \(P=2\operatorname{rad}(H)\) define \(w_H(x)={\bf1}_{x\ {\rm odd}}(x/H)\). Reciprocity gives \(w_H(x)=(H/x)\) for positive odd \(x\), since \(H\equiv1\bmod 8\). Its complete mean is exactly zero: the local factor at the private prime \(s\) is nonprincipal. Its specified Fourier coefficients are computable from the supplied factors by ordinary prime Gauss and unit-indicator transforms. Use the negative-exponent normalized Fourier transform, \(e(z)=\exp(2\pi iz)\), \(D_y(k)=\sum_{x=1}^y e(kx/P)\), and \(K=\lfloor P/D\rfloor\), where \(4\le D=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\). Take \(D\le P/4\), which holds at these scales for large inputs since \(s>8N\). The full real signed prefix is
\[
           2\Re\sum_{k=1}^{K}\widehat w_H(k)D_y(k)
               +\sum_{k=K+1}^{P-K-1}\widehat w_H(k)D_y(k).       \tag{4}
\]
In particular no term of order \(\sqrt y\) is being treated as a zero-frequency Fourier coefficient. The square baseline is a physical interval statistic.

The second sum in (4) has an unbiased endpoint estimator whose individual observations have magnitude \(O(D\log(2P))\) before numerical rounding. Consequently its mean over a fresh \(H\) on each draw is available to fixed absolute error in \(D^2\operatorname{poly}(\log N)\) expected bit work; apply the bounded-observation estimate to the joint draw. [Sharp global bands and endpoint estimator, equations (2)–(4)](https://github.com/sashakolpakov/wimmelbilder/blob/a2759da2e8820cd758c20e9bf5a837368d2263de/research/2026-12-12-073600-372027Z-hourly-e585c160e10e/sharp-global-frequency-bands-of-a-jacobi-interval-reading.md)

It suffices to obtain the expectation of the **one-sided real first sum before its factor of two** to absolute error \(1/16\) on each queried prefix. Use errors \(1/16\) for each of the complementary band and the square baseline, plus the error in (3); the total is at most \(5/16\). The threshold \(1/2\) separates the two cases. Binary search, ordinary divisor verification, and amplification across \(O(\log N)\) adaptive queries give a verified split if the missing estimator has the claimed uniform cost and constant success probability. Cofactors can be treated recursively, with direct primality and small-factor tests. Knowing the factorization of \(H\) prices each individual Fourier coefficient; a target-cost joint estimate of these signed terms is still needed. The comparison with the earlier complete-progression mean for \(1+Nk\) is that this sampler returns the actual prime factorization of its numerator. [Progression means and the two-scale variance calculation](https://github.com/sashakolpakov/wimmelbilder/blob/a7298a9817e24d4a9279976ce1b9a90b0d342034/research/2026-12-12-064212-858488Z-hourly-c2b6904448b9/two-scale-variance-for-signed-jacobi-interval-readings.md)

## Signed low-frequency means that can already be evaluated

The following comparisons use **unfiltered** draws, keeping \(s\mid R\) as well. The prime then has exactly its uniform law and the conditional progression is exactly (1). In (4) add the zero-frequency term \(y\widehat w_H(0)\). It is zero unless \(H\) is a square, and in that case equals \(y\varphi(\operatorname{rad} H)/(2\operatorname{rad} H)\). It is computable on every draw. A square requires \(s\mid R\), so, for \(J\ge32N\), the second moment of the zero-frequency term is at most \(X^2(1/Q+1/J)/4=O(1)\). Independent groups of samples and a median therefore price its mean to absolute error \(\varepsilon\) at numerical cost polynomial in \(1/\varepsilon,\log N,\log(1/\zeta)\). The same reasoning applies to the reference below.

**An unconditional reference with the same correcting-prime distribution.** Draw \(s\) uniformly among the primes in \((Q,2Q)\) by primality rejection. Independently of its native residues, condition a uniform factored \(R\in[1,JQ]\) only on \(R\equiv s^{-1}\bmod8\). Set \(H=Rs\). It still has \(H\equiv1\bmod8\), its actual factors are known, and the inverse-prime sampler and this reference have identical marginal laws for \(s\). Now \(R\mid s\) ranges over an ordinary progression of length \(JN\) and step eight. Every odd \(x\le X\) is covered by complete cycles up to per-word error \(2x/(JN)\). Without a native congruence the complete mean vanishes at every nonsquare and equals \(\varphi(a)/a\) at \(x=a^2\). Hence the entire signed physical prefix mean is \(B(\lfloor\sqrt y\rfloor)+O(X(X+1)/(JN))\). For any \(0<\varepsilon\le1\) choose, for example, \(J=\lceil 64N/\varepsilon\rceil\). Estimate the baseline, the zero frequency and the complementary band, and take half of their signed difference as prescribed by (4). This **computes the real signed near-zero ensemble mean itself** for this reference, to absolute error \(\varepsilon\), in expected bit work polynomial in \(D,1/\varepsilon,\log(2N)\) and the confidence logarithm. The baseline and the two sampled terms can each use tolerance \(\varepsilon/4\). The full Fourier terms need not be individually enumerated. The reference omits the condition \(Rs\equiv1\bmod N\) that supplies the prime signal.

**Two prescribed residue classes.** Let \(\alpha,\alpha'\) be units modulo \(Q\), each one modulo eight. In the inverse-prime sampler replace \(R^{-1}\) by \(\alpha R^{-1}\), keeping the unfiltered prime test. Then \(H\equiv\alpha\bmod Q\), \(s\) is uniform among the same primes, and (1) has initial residue \(r_s=[\alpha s^{-1}]_Q\). At any odd word \(x\) the ideal mean is \(m_N(x)(\alpha/d_x)\), where \(d_x\) is the product of the native primes occurring to odd order in \(x\); use value one for \(d_x=1\). This notation describes the proof; the algorithm never factors \(x\) or \(N\). If \(\alpha'\equiv\alpha v^2\bmod N\) for a supplied unit \(v\), the two ideal means agree at **every** word. Their entire finite physical prefix means thus differ by at most \(2X(X+1)/J\). Choosing \(J=\lceil64N/\varepsilon\rceil\) and subtracting the paid complementary and zero-frequency differences as in (4) computes the **difference** of the two real low-arc means to absolute error \(\varepsilon\) with the same cost as for the reference. Either individual term can retain the native signal. The identity class and the unconditional reference supply a further contrast: computing that particular low-arc difference to constant error would suffice for the all-input factor test, since its reference value is now available.

## Finite verification

For \(N=15,25,35,77,105,143,221\), the exact checker enumerated the accepted \((s,R)\) pairs with \(J=32N\), retaining the \(s\nmid R\) test. It compared all 56 positive prefixes through \(\lfloor\sqrt N\rfloor\) with (2) and with the square-calibrated threshold. Every comparison passed; the largest absolute discrepancy between the finite and complete means was \(10/48033<0.000209\), at \(N=35\). A separate enumeration at \(N=15,J=17\) gave exactly the same 363 accepted pairs and multiplicities when generated directly from raw \(R\) or from (1). These finite fixtures exercise the sampler and the threshold. They use exhaustive enumeration to obtain the physical means, so they supply no timing evidence for the missing signed evaluation. The prime-correction construction, the centered square estimator and the distinction between the restricted and free references were developed in the collaborative research discussion.

An independent check evaluated the Fourier sums directly on small periods and compared them with a physical-space implementation of the complementary band. Across 10,016 combinations of draw, prefix and aperture the largest reconstruction error was below \(3.7\times10^{-15}\). At \(N=25,J=2\) the finite physical-prefix error contributed exactly \(1/64\) to the one-sided real low-frequency comparison, illustrating why the estimates include a finite-progression error. At \(J=1024N\) the largest exact bias on the same one-sided scale was \(1/204800\) at \(N=25\) and \(17/14192640\) at \(N=77\). Both signs occurred among the low-frequency ensemble means. The square-baseline algorithm and its separate error estimate are given in the companion proof. [Odd-square calibration](https://github.com/sashakolpakov/wimmelbilder/blob/a9d7db9e759ad520db8923ff9dac4bc9f46ae595/research/2026-12-12-075839-762950Z-hourly-d1961cb49170/calibrating-odd-square-contributions-in-jacobi-prefix-means.md)
