# Square-root accuracy for long Legendre prefix means

Fix an odd composite integer \(N\). Choose a unit \(r\bmod N\), lift it to \(a\bmod 4N\) with \(a\equiv1\bmod4\), and sample a prime \(s\equiv a\bmod 4N\). This paper concerns the expected value of one ordinary, unweighted prefix of the Legendre character of \(s\). The prefix length is common to all queried classes. A fixed power saving over the square root of that length in **mean absolute error over the classes** suffices for classical all-input factor recovery. A direct algorithm achieves a smaller saving by extracting the small prime divisors of \(N\). Its exact mean square error for the leading term follows from quadratic character orthogonality.

## The finite prime average

Write \(L=\lceil\log_2(N+2)\rceil\). For an integer \(K\ge1\) fix
\[
 T=(N+2)^K,\qquad Y=A(N+2)^{48(K+1)},\qquad
 M(r)=\mathbb E_{Y<s\le 2Y,\ s\equiv a\ (4N)}
                  \sum_{x=1}^{T}(x/s).
\]
The distribution on the primes in the progression is exactly uniform. The positive effective constant \(A\) can depend on the fixed \(K\). Uniform integer proposals in that progression and primality rejection produce a draw in expected polynomial bit work. We use the absolute effective progression error \(O(Y^{11/12}\log Y)\) from Corollary 1.2 of the October 5 paper. The single-prime prefix argument at \(r=1\) uses the same estimate. [Primary prime-progression estimate](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf) [Single-prime Legendre prefix construction](https://github.com/sashakolpakov/wimmelbilder/blob/053f73c72afbb521c2352d431aa9db62c5602596/research/2026-12-12-081144-851935Z-hourly-0659ab93413d/one-prime-legendre-prefix-means-in-the-identity-class.md)

For \(x\le T\), let \(d\) be the unique squarefree integer for which \(x/d\) is an integer square. Since \(s>T\), quadratic reciprocity identifies \((x/s)\) with the real character on \(s\) of primitive fundamental discriminant \(D=d\) if \(d\equiv1\bmod4\), or \(D=4d\) otherwise, using the trivial character for \(d=1\). It is constant on the reduced lifts of \(a\bmod4N\) if \(D\mid4N\), equivalently \(d\mid\operatorname{rad}(N)\). Its value there is \((r/d)\), with value one for \(d=1\). Otherwise its sum over the reduced lifts modulo \(\operatorname{lcm}(4N,D)\) is zero. Indeed, a primitive character is nontrivial on the kernel of reduction to \(4N\) if its conductor does not divide \(4N\). This includes every even \(d\) because \(8\mid D\).

The number of lifts is \(\varphi(\operatorname{lcm}(4N,D))/\varphi(4N)\). Apply the progression error to each lift and divide by the prime count \(\gg Y/[\varphi(4N)\log Y]\). The per-word error for an external kernel is \(O(NT Y^{-1/12}\log^2Y)\). The sum of its absolute values over all words is at most one on increasing \(A\). Grouping the exact native terms by \(d\) gives, uniformly in \(r\),
\[
 \left| M(r)-\sum_{d\mid\operatorname{rad}(N)}
                 (r/d)\lfloor\sqrt{T/d}\rfloor\right|\le1,
 \qquad
 \left|M(r)/\sqrt T-F(r)\right|\le
                (1+2^{\omega(N)})/\sqrt T,\qquad
 F(r)=\prod_{p\mid N}(1+(r/p)/\sqrt p).                     \tag{1}
\]
Here and below products over \(p\mid N\) use distinct primes. Factorizations in (1) are used in the proof. They are unnecessary to sample the prime or to specify the prefix. For any fixed \(K\), the input, prime modulus and endpoint each have \(O_K(L)\) bits.

## Decoding the prime factors from a power saving

Fix \(\delta>0\) and choose \(K=\lceil10/\min(\delta,1/2)\rceil\). Suppose a procedure on this family has
\[
  \mathbb E_{r,\,\mathrm{coins}}|\widetilde M(r)-M(r)|
                     \le C T^{1/2-\delta},                  \tag{2}
\]
where \(r\) is uniform on the units modulo **each** supplied \(N\). Assume its mean work over this same distribution is \(L_N[1/4,O(1)]\), where we use \(L_N[1/4,O(1)]=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\). The reduction below yields verified complete factorization within that expected work up to polynomial bit factors. Equation (2) measures absolute error before averaging over classes, so cancellation of positive and negative errors across distinct inputs does not enter the assumption.

Let \(D_0=2^h\) be the smallest power of two at least \(16(L+1)^2\). Draw independent uniform units \(b,u_1,\ldots,u_h\bmod N\). Uniform units can be drawn by gcd rejection in expected polynomial bit work, since \(N/\varphi(N)\le\prod_{p\mid N}(1-1/p^2)^{-1}\prod_{p\mid N}(1+1/p)\le\zeta(2)(1+\log N)\). For each \(v\in\{0,1\}^h\) query
\[
                    r_v=b\prod_i u_i^{v_i}\pmod N .
\]
Every one of these classes is individually uniform because of \(b\). The queries may be dependent. Markov's inequality and a union bound in (2) show that for sufficiently large \(N\), with probability at least \(7/8\), all \(\widetilde M(r_v)/\sqrt T\) differ from the corresponding \(F(r_v)\) by at most \(N^{-5}\). In detail, the mean normalized evaluator error is at most \(CT^{-\delta}\le C(N+2)^{-10}\), and the deterministic error in (1) is at most \((1+N)/\sqrt T\). Each \(F\ge 3^{-\omega(N)}\ge 1/N\), since \(p\ge3\). Logs of the accurate values therefore have absolute error at most \(2N^{-4}\); standard guarded arithmetic can add another \(N^{-4}\) at polynomial cost. Discard a batch with any normalized report outside \([1/(2N),2N]\) before taking logarithms. Since \(F\le 2^{\omega(N)}\le N\), every accurate batch passes this test.

For each \(p\mid N\), write \((u_i/p)=(-1)^{w_{p,i}}\). The vectors \(w_p\) are independent uniform elements of \(\{0,1\}^h\) by the Chinese remainder theorem. With probability at least \(7/8\) they are all nonzero and distinct, by a union bound. On the Boolean cube,
\[
 \log F(r_v)=\tfrac12\sum_{p\mid N}\log(1-1/p)
       +\sum_{p\mid N}(b/p)\operatorname{atanh}(p^{-1/2})(-1)^{v\cdot w_p}.
                                                                  \tag{3}
\]
Thus each occupied nonzero normalized Walsh coefficient has absolute value \(\operatorname{atanh}(p^{-1/2})\). The transform preserves the pointwise absolute error bound on each coefficient. An empty coefficient has magnitude below \(1/(2\sqrt N)\) on the accurate batch. For every larger coefficient take the nearest integer to \(1/\tanh^2 |c|\). On a neighborhood of each true value of radius \(3N^{-4}\), the derivative has magnitude \(O(N^{3/2})\), using \(p\le N\). Guarded evaluation and rounding recover exactly \(p\) for large \(N\). Test primality and divide out each full prime power. Accept only when the verified factors reconstruct \(N\). Small inputs can be handled directly. Independent retries have bounded expected count, and linearity of expectation bounds the work of each full batch under the average work hypothesis, including unsuccessful batches. Keeping all the original queries permits recovery of repeated prime factors from the original input. The Walsh isolation step adapts an earlier receiver for quadratic unit counts. [Quadratic unit counts and Walsh isolation](https://github.com/sashakolpakov/wimmelbilder/blob/eac92e5c4c8bb4cbf28caef80cd3792d5e67da29/research/2026-12-08/semiprime-recovery-2026-12-01/precision-and-walsh-receivers-for-quadratic-unit-counts.md)

## An attained saving for the same class average

For \(B\ge2L\), find all prime divisors \(p\le B\) of \(N\) by trial division. On a supplied \(r\) evaluate the subproduct \(F_B(r)\) of (1) on those primes. The work is \(O(B\operatorname{poly}(L))\) at the needed polynomial bit precision for fixed \(K\). The quadratic signs on distinct primes are independent fair signs on a uniform unit. Hence
\[
 \mathbb E_r |F(r)-F_B(r)|^2=
   \prod_{p\mid N,\ p\le B}(1+1/p)
       \left(\prod_{p\mid N,\ p>B}(1+1/p)-1\right)
    \ll (1+\log N)L/B.                                         \tag{4}
\]
The first product is at most \(\sum_{d\le N}1/d\), and the second product before subtracting one is at most \(\exp(L/B)\). Thus \(\sqrt T F_B(r)\) is an actual estimator of \(M(r)\) with mean absolute error \(O(\sqrt T L/\sqrt B+N+1)\), including rounding of the output to unit precision. Taking \(B=\exp(c(\log N)^{1/4}(\log\log N)^{3/4})\) buys a subpower saving at the requested work scale. For distinct balanced primes \(N=pq\) larger than \(B\), (4) is exactly \(1/p+1/q+1/N\). The mean absolute error on the leading factor \(F\) in that case is at least \(1/\sqrt p\) for \(p\le q\), by correlation with \((r/p)\). This quantifies the truncation for this estimator. The fixed-power saving in (2) remains an additional requirement.

For comparison, the signed class average of \(F\) is exactly one, since every nonconstant product of independent signs has mean zero. Thus the mean of the signed leading error of simply returning \(\sqrt T\) is zero on every input. The first absolute moment in (2) and the attainable second-moment bound in (4) distinguish that cancellation from the accuracy needed to decode (3).

## Two scalar calibrations

The residual norm in (4) has an arithmetic interpretation. If \(\psi(N)=N\prod_{p\mid N}(1+1/p)\) denotes Dedekind's psi function, then
\[
 \mathbb E_r|F-F_B|^2=\psi(N)/N-\prod_{p\mid N,\ p\le B}(1+1/p).
\]
The second term is known from the trial step. An absolute error less than \(1/(3N)\) on this one squared norm suffices to round the integer \(\psi(N)\). There is also an unbiased nonnegative draw for this squared norm. Remove all prime powers on the small-prime list from \(N\), leaving \(m\), and return zero when \(m=1\). For independent uniform residues \(U,V\bmod m\), let \(a=\Pr((U,m)=1)\) and \(c=\Pr(\gcd(U,V,m)=1)\). CRT gives \(c/a=\prod_{p\mid m}(1+1/p)\). Take \(Z=1\) if \((U,m)>1\) and \(\gcd(U,V,m)=1\), and zero otherwise. Independently draw uniform residues until the first unit modulo \(m\), and let \(G\) count those draws including the success. Then \(\mathbb E[ZG]=(c-a)/a\). Multiplying \(ZG\) by the known small-prime product gives the required observation in expected polynomial gcd work after trial stripping, using the earlier bound on \(1/a\). For \(m=pq\) with distinct balanced primes, the probability of a positive observation is \(c-a=\Theta(m^{-1/2})\). The probability that any of \(L_m[1/4,O(1)]\) such draws is positive tends to zero as \(m\) grows. The expectation identity and the precision needed to read it are separate statements.

Averaging (3) before the Walsh queries also gives
\[
       2\mathbb E_r\log F(r)=\log(\varphi(N)/N).
\]
For example, let \(K=12\). Then (1) and \(F\ge1/N\) ensure that \(M(r)>0\) for all classes and that replacing \(F(r)\) by \(M(r)/\sqrt T\) in the logarithm costs \(O(N^{-4})\) uniformly. For all sufficiently large \(N\), a single estimate of \(\mathbb E_r\log(M(r)/\sqrt T)\) with absolute error \(1/(100N)\) recovers \(\varphi(N)\) by exponentiating twice the estimate, multiplying by \(N\) and rounding. This is the logarithm of the within-class mean followed by the average over classes. The order matters. Given the totient, its known multiple of every \(p-1\) supplies the usual randomized square-root-of-one splitting algorithm. Specifically, write \(\varphi(N)=2^t u\) with \(u\) odd. For two distinct odd primes dividing the current cofactor the orders' 2-adic valuations of a random unit are independent and match with probability at most one half, since each local valuation has no atom larger than one half. If they differ, a gcd in the squaring chain starting at the \(u\)-th power splits the cofactor. The original totient is a multiple of the exponent on every such cofactor. Pure prime powers can be recognized by integer roots and primality tests. This calibration identifies a sufficient single scalar. Its fine evaluation remains open.


Independent arithmetic checks covered 120,120 complete unit lifts at 2,620 address and class pairs. They verified (4) in 28 cases, recovered the prime divisors on eight separated Walsh cubes, and reproduced the signed coefficient sums on two deliberately colliding cubes. These checks use finite class counts and arithmetic values. The prime-height guarantee enters through the cited progression estimate.
