# Threshold comparisons for a shared-time row experiment

Let \(P\) be the primitive-row Gibbs transition on an odd modulus \(b\), starting at full depth, and let \(F_\alpha=I-(I-P)^\alpha\), \(0<\alpha<1\). Its random-time construction draws one shared integer \(T\) and takes \(T\) transitions. This note gives two scalar readouts. Each uses a strict decision about a probability. The work of drawing one endpoint, as priced in the source, is only one cost in estimating such a probability. [Shared-time sampler and semiprime formula](semiprime-recovery-2026-12-01/shared-sibuya-times-for-the-primitive-row-kernel.md)

## One fixed threshold on a specified semiprime

Suppose \(b=pq\) with distinct primes. Handle 2, 3 and bounded small inputs by trial division. Write \(s=p+q\); then \(s\le b/4\) for all sufficiently large \(b\) since \(p,q\ge5\). The shared-time probability of a proper depth is
\[
       \eta_\alpha=\tfrac12 u(s)^\alpha,\qquad u(x)=\frac{2x}{b+x+1}.
\]
Indeed after a fixed time \(T\) the proper-depth probability is \((1-(\lambda_p\lambda_q)^T)/2\), where \(\lambda_p=(p-1)/(p+1)\) and similarly for \(q\). The shared time has generating function \(1-(1-z)^\alpha\). Substitution gives the displayed formula.

To compare \(s\) with a positive integer plus one half, write that threshold as \(m\) and set \(\alpha_*=\log(1/2)/\log u(m)\). For \(1\le m\le b/4+1\) one has \(0<\alpha_*<1\) for large \(b\), and \(\eta_{\alpha_*}>1/4\) if and only if \(s>m\). A rational \(\alpha\) within \(c/(bL^2)\) of \(\alpha_*\) suffices for a fixed small \(c>0\), where \(L=\operatorname{bitlen}(b)\). Indeed \(\alpha_*\gg1/L\), \(u'(x)\gg1/b\) on the searched range, and \(\frac{d}{du}(u^{\alpha_*}/2)\ge\alpha_*/2\) there. The half-integer gap gives separation \(\gg1/(bL)\) from \(1/4\), while changing \(\alpha\) changes the probability at rate at most \(\tfrac12|\log u(s)|=O(L)\). Standard certified logarithms therefore give a suitable rational with \(O(L)\) written bits. Binary search uses \(O(L)\) strict comparisons at the same threshold and recovers \(s\). The roots of \(x^2-sx+b\) are the two primes.

## A fixed parameter and two possible numbers of steps

Take \(\alpha=1/2\), \(F=F_{1/2}\). The operator identity \(P=2F-F^2\) gives a fixed experiment for any event \(E\) and starting state. With probability \(2/3\) take one \(F\) step and test \(E\). With probability \(1/3\) take two consecutive \(F\) steps and test the complement of \(E\). The probability of success is \((1+P(E))/3\), so its strict majority equals the strict majority for \(P(E)\). Both sampling branches have polynomial expected bit cost. The second step starts from the actual intermediate row.

From full depth, one ordinary Gibbs sweep returns to full depth with probability \(b/\psi(b)\), valid for all odd prime powers jointly. Thus a majority decision for this fixed experiment with \(E\) the full-depth event compares \(\psi(b)\) with \(2b\). Equality is impossible for odd \(b>1\): its largest prime divisor \(p\) divides none of the factors \(q+1\) for \(q\mid b\). The linear-length reduction can therefore recover the complete factorization of an input using \(O(L)\) such exact majority decisions at its padded odd moduli. The additional work is expected polynomial. Sampling the experiment gives a coin; a close majority comparison has its own precision cost. [One-sweep depth law](semiprime-recovery-2026-12-01/endpoint-bridges-and-primitive-row-gibbs-updates.md) · [Linear-length abundance queries](linear-size-abundance-queries-for-factorization.md)
