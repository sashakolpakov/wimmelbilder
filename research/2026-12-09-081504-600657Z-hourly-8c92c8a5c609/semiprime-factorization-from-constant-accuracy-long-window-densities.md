# Semiprime factorization from constant-accuracy densities on arbitrarily long binomial windows

Fix an integer \(D\ge1\). For \(n=pq\) with distinct odd primes \(p<q\), put \(B_n(x)=[n\mid\binom{2x}{x}]\). Suppose a query estimates the fraction of positive sites in an ordinary integer interval \([z,z+H)\) to absolute error \(\epsilon_D\). There is a positive constant \(\epsilon_D\) for which polynomially many adaptive queries and polynomial additional bit work recover both factors. Every queried length is at least \(n^D\); all addresses have \(O_D(\log n)\) bits. The queries use the original modulus. Fresh estimates correct with probability at least \(3/4\) at each requested address also suffice for verified factorization in expected polynomial work apart from the evaluations.

The allowed error in the count is \(\epsilon_D H\). The algorithm chooses the locations. A promise only at uniformly random starts is a different interface. Known factors supply the randomized estimates by sampling sites and applying the factorial valuation formula. An evaluator at the chosen windows is still required for target-time semiprime factorization.

## Periodic tests below a carry threshold

Choose \(k=2D+1\), and put \(l=k-1,\ P=p^l,\ Q=q^l,\ \lambda=1-2^{-l}\). For a prime \(r\) let \(A_r\) indicate an outgoing carry among the lowest \(l\) positions when doubling. This indicator has period \(r^l\). Its zero set consists of words with all digits in \(\{0,\ldots,(r-1)/2\}\). Its mean is \(1-((r+1)/(2r))^l=\lambda+O_k(1/r)\). On an interval of length \(H\) any function of modulus at most one and period \(r^l\) has mean within \(2r^l/H\) of its full-period mean.

Write \(e(t)=\exp(2\pi i t)\). The absolute Fourier coefficient of \(A_q\) at \(1/Q\) is at least \(c=\pi^{-1}(2/5)^{k-2}\). The nonconstant coefficient is the negative of the digit-box coefficient. Its magnitude is the product for \(i=1,\ldots,l\) of \(q^{-1}|\sum_{a=0}^{(q-1)/2}e(-a/q^i)|\). At \(i=1\) this equals \(1/(2q\sin(\pi/(2q)))\ge1/\pi\). At \(i\ge2\) the terms lie in an arc of width at most \(\pi/q\); projection onto its central direction gives a factor at least \(\tfrac12\cos(\pi/(2q))>2/5\).

Choose a fixed rational \(\delta>0\) with \((1+\delta)^k\le3/2\). For \(q/p\ge1+\delta\), on every interval,
\[
 \left|H^{-1}\sum_x A_p(x)e(-x/Q)\right|
 \le \frac{2P}{H}+\frac{P}{H|\sin(\pi P/Q)|}
 \le C_{k,\delta}\,Q/H .
\]
Split into complete \(P\)-blocks plus endpoints and sum the block rotations geometrically. For the last bound use \(P/Q\le(1+\delta)^{-l}<1\) and \(|\sin(\pi v)|\ge2\min(v,1-v)\) on \([0,1]\). The local coefficient of \(A_q\) differs from its complete coefficient by at most \(2Q/H\). Taking \(H\ge C Q\) for sufficiently large fixed \(C=C_k\) gives \(\mathbb E|A_p-A_q|\ge c/2\) on every such interval. The fixed constants below allow increasing \(C\) and removing bounded small primes by trial division.

Write \(T_r=(r^k+1)/2\). Below \(T_p\) neither prime can have a carry at or above its \(k\)-th position. Hence \(B_n=A_p A_q\) there. On every length-\(H\) interval wholly below \(T_p\), the identity \(2A_pA_q=A_p+A_q-|A_p-A_q|\) bounds the mean by \(\lambda-c/5\) in the separated-ratio case after increasing \(C\). Throughout \([T_p,p^k)\) the \(k\)-th position gives a \(p\)-carry, and \(B_n\ge A_q\). Thus the mean on any length-\(H\) interval wholly in that range is at least \(\lambda-c/20\) after trial division and enlarging \(C\).

## Two tests at the larger prime

Before \(T_q\), always \(B_n\le A_q\). Its window mean there is at most \(\lambda+2Q/H\). On \([T_q,q^k)\) the larger prime certainly divides the binomial. The smaller prime divides whenever at least one of its lowest \(k\) digits is strictly high. This has mean \(1-((p+1)/(2p))^k\) on its full period \(p^k\). Consequently at \(H\ge C\max(Q,p^k)\) the mean of \(B_n\) throughout any window in this second range is at least \(\lambda+3\cdot2^{-k}/4\) for sufficiently large \(C,p\). Taking \(2Q/H\le 2^{-k}/4\) separates the pre- and post-threshold windows by a fixed gap.

For \(q/p<1+\delta\) use a second post-threshold estimate at the shorter length \(H\ge C Q\). Every site of \([T_q,p^k)\) is positive because the two \(k\)-th carries are both present. The interval extends past \(5T_q/4\) for sufficiently large inputs since \(q^k/p^k\le3/2\). Below \(T_q\) use \(B_n\le A_q\) as before. These estimates use bounds independent of any unknown primes once \(k\) is fixed.

## Recovering the location without knowing the factors

Try each of the three tests and all dyadic lengths from the first at least \(n^D\) through the first at least \(2C n^k\). The useful lengths below are in that list, since \(Q\ge n^{(k-1)/2}=n^D\). Set the classification level strictly between the respective pre- and post-threshold bounds, choosing rational levels and a rational \(\epsilon_D\) smaller than one quarter of each gap. For the close-ratio test one may use the same level as in the preceding larger-prime test. This choice requires only fixed constants.

For clarity suppose a tested length has an unknown threshold \(T\) with low classification on every window wholly in \([0,T)\), and high classification on every window wholly in \([T,5T/4)\), with \(H<T/100\). Use forward windows starting at \(z\). Scan a geometric grid starting at zero and one, with each subsequent positive integer \(\lceil1.04z\rceil\), until the first high or until passing \(2n^k\). There is a grid point between \(T\) and \(1.1T\) for large inputs. Thus the first high occurs at a start no later than \(1.1T\), and no high is possible at \(z\le T-H\). Bisect between zero (low) and this first high, retaining a low and a high endpoint until adjacent. Every high on this segment is greater than \(T-H\), and every low is smaller than \(T\) by the post-threshold guarantee. The high endpoint supplies \(\widehat T\) with \(|\widehat T-T|\le H+1\). Arbitrary answers on windows crossing the transition do not affect the conclusion. Implement all searches with these finite caps; if zero is reported high or no high is found, skip that search.

If it is a smaller-prime test, infer \(p\) from the \(k\)-th root of \(2\widehat T-1\), then infer \(q\) by division into \(n\). Take a nearest integer for the final estimate. The real-root error in \(p\) is \(O_k(H/p^{k-1})\), by the mean value theorem since \(H<T/100\). A root rounded to the nearest integer incurs an additional \(O(1)\) error; for the smaller-prime test this is absorbed since \(H\ge C Q\ge p^{k-1}\). Thus the resulting error in \(q\) is \(O_k(1+Hq/p^k)\). In a larger-prime test the estimate directly has error \(O_k(1+H/q^{k-1})\). Integer root bounds suffice for these computations.

For a close ratio use \(CQ\le H<2CQ\) and the full-positive interval at \(T_q\). Here \(H/T_q=O_k(1/q)\). The estimate of \(q\) is within a constant. For separated ratios put
\[
                 X=(q/p)^k,\qquad Y=p^k/q^{k-1},\qquad XY=q .
\]
If \(X\le\sqrt q\), use the smaller-prime test with \(CQ\le H<2CQ\). Since \(Y\ge\sqrt q\), \(H/T_p=O_k(q^{-1/2})\), and the inferred \(q\) is within \(O_k(1+X)\). Otherwise \(Y<\sqrt q\). Use the larger-prime test with \(C\max(Q,p^k)\le H<2C\max(Q,p^k)\). Its \(H/T_q=O_k(q^{-1/2})\) and the error in \(q\) is \(O_k(1+Y)\). Both plateaus extend through \(5T/4\). Therefore some center is within \(C'_k\sqrt q\) of the larger factor, uniformly in the imbalance. Bounded inputs where \(H<T/100\) is not assured are handled directly. The algorithm need not select a length or branch using the factors.

## Completing the approximate divisor

We give the uniform linear-polynomial lattice estimate for the last step. [Coppersmith, Section 11, Theorem 4](https://doi.org/10.1007/s001459900030)

Let \(L=\lceil\log_2(n+1)\rceil,\ t=L+2,\ d=2t\). For an integer center \(a\) and positive integer width \(V\), use the polynomials of successive degrees \(0,\ldots,d-1\)
\[
 n^{t-i}(x+a)^i\quad(0\le i<t),\qquad x^j(x+a)^t\quad(0\le j<t).
\]
Embed their coefficients after substituting \(Vx\) as rows of an integer lattice of determinant \(n^{t(t+1)/2}V^{d(d-1)/2}\), by triangularity. LLL returns a nonzero integer combination \(G(Vx)\) of norm at most \(2^{(d-1)/4}\) times the determinant to the power \(1/d\). At \(x_0=q-a\) with \(|x_0|\le V\), \(G(x_0)\) is divisible by \(q^t\) and has absolute value at most
\[
 \sqrt d\,2^{(d-1)/4}n^{(t+1)/4} V^{t-1/2}.
\]
When \(V\le\sqrt q/16\), division by \(q^t\) gives at most \(\sqrt d\,2^{(d-1)/4}16^{-t+1/2}n^{1/8}<1\) using \(q\ge\sqrt n\). Hence \(G(x_0)=0\). List its integer roots by polynomial-time univariate factorization over the rationals and verify by division. The dimension and bit lengths are polynomial in \(\log n\) for the attempted centers.

For each positive estimate \(y\) use \(V=\max(1,\lfloor\sqrt y/32\rfloor)\) and interval centers on a grid of spacing \(V\) about \(y\) out to distance \(2C'_k\sqrt y+2+V\). There are \(O_k(1)\) intervals. For a useful estimate, \(y/q=1+O_k(q^{-1/2})\), so \(V\le\sqrt q/16\) for sufficiently large inputs and one interval contains \(q\). Constants for fixed \(k\) can be chosen directly from the displayed bounds. Bad estimates may be tested at the same polynomial cap. If the evaluator is randomized, take medians of independent calls to make the per-query failure probability less than the reciprocal of ten times the public query cap. Repeat with fresh randomness after any failed pass. A density evaluator at the claimed cost across all the chosen windows remains to be found.

## A factor-free estimate at coarser precision

For arbitrary moduli there is a uniform positive result at a different accuracy. Write \(m\ge2,\ D\ge24\), and assume every prime \(r\mid m\) satisfies \(b_r=\log_r m\ge T\), where \(T\ge1\). On **every** ordinary window of length \(H\ge m^D\) the fraction of negative sites is at most
\[
                       2T\exp(-(D-1)T/8).
\]
Indeed for \(r^a\parallel m\) the first \(h=\lfloor D b_r\rfloor\ge(D-1)b_r\) digits of a uniform site in the window have density at most twice uniform modulo \(r^h\). Each strictly high digit forces a carry and their reference count is binomial with success probability at least \(1/3\). Since \(a/h\le1/(D-1)\), Hoeffding bounds failure by \(2e^{-h/8}\). The function \(b e^{-(D-1)b/8}\) is decreasing on \(b\ge1\), and \(\sum_{r\mid m}1/b_r\le1\). Summing gives the estimate, independently of the start.

In particular \(T=1\) always permits the public estimate one with the displayed error. For a supplied power \(m=u^t\) one may use \(T=t\) without factoring \(u\). Any fixed positive error tolerance is met on every such window by choosing a sufficiently large **constant** \(t\) (for fixed \(D\ge24\)). The modulus then has only constant bit-length inflation. Increasing \(t\) proportionally to \(\log\log m\) permits inverse-polynomial error in the bit length. This explains why the precision in the semiprime theorem and its input promise matter. The power example concerns queries at that modulus; preprocessing its base can change the modulus.

Conversely take \(m=3q\) with \(q>2\cdot3^D\) an odd prime. On \([0,m^D)\) the upper quotient \(\lfloor x/q^D\rfloor<3^D\) is a single low base-\(q\) digit. If all \(D\) lower digits are low, doubling incurs no \(q\)-carry at all. Complete periods here give at least \(((q+1)/(2q))^D\ge2^{-D}\) negative mass. Thus a universal constant-one prediction on semiprimes at this window length cannot guarantee arbitrarily small additive error.

There is a corresponding sampling operation under multiplicative padding. Let \(m=f u^t\), where only the factorization of \(f\) is supplied, and allow common primes. On a window of length at least \(m^D\), sample a uniform site until \(B_f=1\), treating \(B_1\) as constant one. Factorial valuations implement this exactly. Its acceptance is at least \(1-2e^{-(D-1)/8}\) by the same digit test applied to \(f\), since \(m^D\ge f^D\). The total variation from uniform conditional on \(B_m=1\) is
\[
 \Pr[B_m=0\mid B_f=1]\le
 \frac{2t e^{-(D-1)t/8}}{1-2e^{-(D-1)/8}} .
\]
Only primes dividing \(u\) can cause the discrepancy, and \(\log_r m\ge t\) for each. Their full valuation requirements at \(m\), including overlap with \(f\), are at most \(\log_r m\), so the same sum bound applies. This prices a normalized positive-address approximation even with unknown base \(u\).
