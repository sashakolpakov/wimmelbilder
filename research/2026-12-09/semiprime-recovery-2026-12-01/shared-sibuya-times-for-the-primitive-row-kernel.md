# Shared Sibuya times for the primitive-row Gibbs kernel

Let \(P_b\) be the primitive-row Gibbs kernel on odd \(b\ge3\), and \(L=\lceil\log_2(2b)\rceil\). The [binary-time endpoint source](endpoint-bridges-and-primitive-row-gibbs-updates.md) samples \(P_b^T\) at expected cost
\[
 (1+\min\{\sqrt T,b^{1/4}\})\operatorname{poly}(L,\log(T+1)).
 \tag{1}
\]
Only a primitive starting row is supplied; no ideal seed or supplied factorization is needed. Requested ideal output additionally charges its written coordinates.

For rational \(0<\alpha<1\), this note acquires the GLOBAL kernel
\[
                       F_\alpha(P_b)=I-(I-P_b)^\alpha       \tag{2}
\]
by a shared random time, with expected bit cost
\[
 [1+b^{(1/2-\alpha)_+/2}]
       \operatorname{poly}(L,\operatorname{bits}\alpha,1/\alpha).
 \tag{3}
\]
The numerical \(1/\alpha\) is charged. At \(\alpha=1/2\) the cost is polynomial. This is an endpoint sampler, not a fine scalar trace or useful-output conditioning source.

## Exact generation of the shared time

For \(t\ge1\), put
\[
 p_\alpha(t)=(-1)^{t-1}\binom{\alpha}{t}
 =\frac{\alpha}{t}\prod_{i=1}^{t-1}(1-\alpha/i)
 =\frac{\alpha\Gamma(t-\alpha)}
        {\Gamma(1-\alpha)\Gamma(t+1)}.                    \tag{4}
\]
These positive probabilities sum to one: the binomial expansion and monotone convergence give
\[
                 \mathbb E z^T=1-(1-z)^\alpha,\quad0\le z\le1.
 \tag{5}
\]
Draw \(j\ge0\) geometrically with ratio \(2^{-\alpha}\), then \(t\) uniformly in \([2^j,2^{j+1})\). Its proposal mass is
\(q_\alpha(t)=(1-2^{-\alpha})2^{-(1+\alpha)j}\). Since \(H_{t-1}\ge\log t\) and \(1-2^{-\alpha}\ge\alpha/2\),
\[
 p_\alpha(t)\le\alpha t^{-1-\alpha}
       \le\alpha2^{-(1+\alpha)j}\le2q_\alpha(t).           \tag{6}
\]
Accept with probability \(p_\alpha(t)/(2q_\alpha(t))\). Acceptance is exactly \(1/2\).

Here \(H_n=\sum_{i=1}^n1/i\). Both coins are implemented by certified real enclosures and lazy fair-bit comparisons. Formula (4) is evaluated in logarithms, without a product of numerical length \(t\). The [Gamma source's logarithmic normalization](binary-order-gamma-radial-terminals.md#4-logarithmic-normalization-and-written-output-size) extends to positive rational arguments as follows. At absolute log precision \(2^{-r}\), choose \(R=r+10\), shift \(x\) upward by an integer \(n\le16R+1\) until \(x+n\ge16R\), and use
\(\log\Gamma(x)=\log\Gamma(x+n)-\sum_{i<n}\log(x+i)\).
If no shift is needed, take \(n=0\). The [positive-real Stirling remainder](https://dlmf.nist.gov/5.11#ii) is bounded by the first omitted term. Retaining \(R-1\) correction terms and using
\(|B_{2R}|\le4(2R)!/(2\pi)^{2R}\) gives error below \(64R2^{-6R}<2^{-r}\). Summation guards and rational Bernoulli recurrence cost polynomial work.

Apply this to \(t-\alpha,1-\alpha,t+1\). Leading terms may have size \(O(t\log t)\), but their integer parts use only \(O(\log(t+1))\) bits. Multiplication guards cost \(O(\log(t+1)+\operatorname{bits}\alpha)\) additional precision. Evaluate the log of the acceptance ratio directly; its exponential lies in \([0,1]\). Thus an absolute \(2^{-r}\) acceptance enclosure costs polynomial work in \(r+\log(t+1)+\operatorname{bits}\alpha\), even near \(\alpha=0,1\). No dense factorial or long product is formed.

Geometric generation of \(j\) costs expected polynomial work in \(\operatorname{bits}\alpha\) and \(1/\alpha\); the same is true of all moments of \(j+1\). The accepted draw has at most twice any proposal expectation. Consequently exact time generation, including its output bits and lazy comparisons, has that expected invoice. In particular the dependence on numerical \(1/\alpha\) cannot be silently replaced by its written length.

## The global endpoint and its price

Draw this one \(T\), then invoke (1) with fresh independent randomness. Positivity justifies the countable mixture
\[
           F_\alpha(P_b)=\sum_{t\ge1}p_\alpha(t)P_b^t.     \tag{7}
\]
The Gibbs operator is reversible and positive semidefinite; (5) identifies (7) with its principal spectral power in (2). The implementation uses only the positive mixture, not spectral computation. This is ONE shared time for every prime component:
\[
 \mathbb E\bigotimes_{p\mid b}K_p^T
       \ne\bigotimes_{p\mid b}\mathbb E K_p^T
\]
in general. Endpoint fiber refreshes are already priced by (1).

Let \(B=b^{1/4}\). A dyadic time block has probability at most
\(2(1-2^{-\alpha})2^{-\alpha j}\). Splitting at
\(j=\lceil2\log_2 B\rceil\) gives
\[
 \mathbb E[(1+\min\{\sqrt T,B\})(L+\log(T+1)+
             \operatorname{bits}\alpha)^c]
 \le [1+B^{(1-2\alpha)_+}]
       \operatorname{poly}_c(L,\operatorname{bits}\alpha,1/\alpha)
 \tag{8}
\]
for each fixed \(c\). Below the split bound the geometric sum by its length times its largest term; above it use the geometric tail and its polynomial moments. This proves (3), including the polynomial factors in the endpoint algorithm, and counts long searches even on unsuccessful outputs.

For fixed \(0<\alpha<1\), the numerical expectation is more explicitly
\[
 \mathbb E\min\{\sqrt T,B\}=
 \begin{cases}
 \Theta_\alpha(B^{1-2\alpha}),&\alpha<1/2,\\
 \Theta(\log(2B)),&\alpha=1/2,\\
 \Theta_\alpha(1),&\alpha>1/2 .
 \end{cases}                                               \tag{9}
\]
Indeed (6) has the companion lower bound
\(p_\alpha(t)\ge e^{-1}\alpha(1-\alpha)t^{-1-\alpha}\).
For \(t\ge2\), separate the first factor and use
\(\log(1-z)\ge-z-z^2\) for \(z\le1/2\),
\(H_{t-1}-1\le\log t\), and \(\sum_{i\ge2}i^{-2}\le1\).
The \(t=1\) case is immediate. Integral comparison then proves (9).
At \(\alpha=1/2\),
\(p_\alpha(t)=\binom{2t}{t}/[(2t-1)4^t]\).

## Exact semiprime visibility and composition

Start at public row \((1,0)\), of depth \(b\). For distinct primes \(b=pq\), put \(\lambda_p=(p-1)/(p+1)\). At a fixed shared time \(t\), proper-depth probability is
\(\tfrac12(1-(\lambda_p\lambda_q)^t)\). Therefore the exact mixed-law probability is
\[
 \eta_\alpha=
 \frac12(1-\lambda_p\lambda_q)^\alpha
 =\frac12\left(\frac{2(p+q)}{(p+1)(q+1)}\right)^\alpha.
 \tag{10}
\]
The local flip probability is \(2^{\alpha-1}(p+1)^{-\alpha}\), but the flips are correlated through the shared time. On a fixed balanced-prime band,
\(\eta_\alpha=\Theta(b^{-\alpha/2})\), with constants uniform for \(0<\alpha\le1\). Combining (3) with fresh repetition gives the proved \(b^{1/4}\operatorname{poly}(L,\operatorname{bits}\alpha,1/\alpha)\) factor invoice when \(0<\alpha\le1/2\), and \(b^{\alpha/2}\) times those polynomial factors when \(\alpha>1/2\). Renewal accounting remains valid when endpoint work and factor exposure are correlated.

For \(0<\alpha,\beta<1\), functional composition satisfies
\[
       F_\alpha(F_\beta(P_b))=F_{\alpha\beta}(P_b).         \tag{11}
\]
This means Sibuya-\(\alpha\) time applied to the kernel \(F_\beta(P_b)\); it is not ordinary multiplication of two one-step kernels. It follows either from (5) by composing generating functions or from the positive spectral calculus. The acquired implementation collapses to parameter \(\alpha\beta\) and pays (3) with that parameter. It does not presume a cheap binary-time endpoint source for \(F_\beta(P_b)\). Without such collapse, the expected number of inner-kernel steps in a literal Sibuya-time construction is infinite, since \(\mathbb ET=\infty\). This statement does not preclude early stopping on a verified factor.

For repeated square-root fractionalization the effective parameter is \(2^{-r}\). The per-draw numerical exponent becomes \(1/4-2^{-r-1}\), while balanced useful mass is of order \(b^{-2^{-r-1}}\). The combined proved factor invoice remains \(b^{1/4}\) up to the explicit polynomial factors, rather than becoming a target-cost source.

## An all-input visibility guarantee

For \(0<\alpha\le1/2\), telescoping (4) gives
\[
 \Pr(T>n)=\prod_{k=1}^n(1-\alpha/k)
       \ge e^{-1}(n+1)^{-\alpha}.                         \tag{12}
\]
Use \(\log(1-z)\ge-z-z^2\), \(H_n\le1+\log n\) for \(n\ge1\), and \(\sum k^{-2}\le2\); then \(\alpha+2\alpha^2\le1\). The case \(n=0\) is immediate.

The published endpoint proof gives proper-depth probability at least \(3/16\) on every odd composite, from \((1,0)\), at EVERY integer
\(t\ge T_*=100\lceil\sqrt b\rceil(L+1)^3\): its mixing error only decreases, and the monotonicity comparison holds at all times. Consequently this mixed law has
\[
 \Pr(1<D<b)\ge\frac{3}{16e}T_*^{-\alpha}
       \ge c\,b^{-\alpha/2}(L+1)^{-3\alpha},               \tag{13}
\]
for an absolute \(c>0\). Combining this with (3) and verified repetition again gives a \(b^{1/4}\operatorname{poly}(L,\operatorname{bits}\alpha,1/\alpha)\) all-input factor invoice for \(0<\alpha\le1/2\). Primality tests and recursion supply complete factorization with polynomial overhead.

Writing \(Q_b=(\log b)^{1/4}(\log\log b)^{3/4}\), a rational choice \(\alpha\asymp Q_b/L\) gives \(\exp(-O(Q_b))\) useful mass. The current source still pays the numerical factor \(b^{1/4-\alpha/2}=b^{1/4}\exp(-\Theta(Q_b))\); it does not achieve the all-input quarter-exponent target.

The shared-time source and its total cost are positive acquired operations. Equations (9)--(13) price this construction, not a lower bound on other algorithms. ROOT proposed checking the composition invoice and the all-input tail transfer. No target arithmetic run or numerical experiment was used.
