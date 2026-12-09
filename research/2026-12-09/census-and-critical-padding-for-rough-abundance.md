# A second-order count of rough abundant integers and the critical padding scale

Write \(\log\) for natural logarithms. Fix \(0<c<1\), and take \(F\) to be either the usual divisor sum \(\sigma\) or the Dedekind function \(\psi(n)=n\prod_{p\mid n}(1+1/p)\). Let \(H_F(X)\) count the odd integers \(z\in[X,2X)\) with least prime divisor at least \(c\sqrt{\log z}\) and \(F(z)>2z\). Put \(y=c^2\log X\) and \(\ell=\log y\). Then
\[
 \log H_F(X)=\log X-y+
       \left(\frac{\pi^2}{6}+o(1)\right)\frac{y}{\ell^2}.                 \tag{1}
\]
The same formula holds with \(F(z)\ge2z\). In particular, for every fixed \(C\), sufficiently large shells contain more than \(C X^{1-c^2}\) strictly positive sites.

At the critical exception bound \(C X^{1-c^2}\) per dyadic shell, an abundance decision source on the specified rough odd integers suffices for comparisons of \(F(N)\) at query lengths \(O_c(L(\log(2L))^2)\), \(L=\lceil\log_2(2N)\rceil\). The additional work is expected polynomial. The constructive statement takes fixed rational \(c^2\) (or an effective approximation of \(c^2\) with polynomial bit cost), a sufficiently large fixed shell threshold, and a fixed exceptional set. Conversely, on balanced semiprime inputs \(b\), the exceptional set can erase every positive rough multiple of \(b\) in the query range \(\log z=o(\log b(\log\log b)^2)\) along a sequence of inputs. This last assertion concerns a comparison that encodes its input by a multiple of the unsplit cofactor.

Weingartner obtained the coefficient \(\pi^2/6\) in the expansion for limiting natural densities of integers with large abundancy or large \(n/\varphi(n)\). The finite interval here has a growing least-prime cutoff and a fixed abundance threshold. The proof below treats those parameters together. [Weingartner, Theorem 1](https://arxiv.org/pdf/1011.4262#page=1)

## The tilted prime product

Use the prime interval \(R\le p\le2y\), where \(R=\sqrt y+O(1)\). Either of the weights
\[
 a_p^+=-\log(1-1/p),\qquad a_p^-=\log(1+1/p)
\]
satisfies \(a_p=1/p+O(1/p^2)\). We use the quantitative prime number theorem, for instance \(\pi(x)=\operatorname{Li}(x)+O_A(x/\log^A x)\) for every fixed \(A\). Partial summation yields, for every fixed \(B\),
\[
 \sum_{R\le p\le y}a_p=\log 2+O_B(\ell^{-B}),\qquad
 \sum_{R\le p\le y}\log p=y+O_B(y/\ell^B).
                                                                    \tag{2}
\]
Indeed the main integral for the first sum is \(\int_{\sqrt y}^y dt/(t\log t)=\log 2\), and replacing \(1/p\) by \(a_p\) costs \(O(y^{-1/2})\). Moving the lower endpoint by \(O(1)\) fits both errors. The same prime estimate controls intervals of length \(y/\ell\) in \([y/2,2y]\). [Fiori, Kadiri and Swidinsky, *Sharper bounds for the error term in the Prime Number Theorem*](https://arxiv.org/abs/2206.12557)

Set \(s_0=y\ell,\ f_p=s a_p-\log p,\ Z(s)=\prod_{R\le p\le2y}(1+\exp f_p)\). Uniformly along \(s=s_0+o(y)\),
\[
 \log Z(s)-s\log 2=-y+
      \left(\frac{\pi^2}{6}+o(1)\right)\frac{y}{\ell^2}.                \tag{3}
\]
Subtract \(\sum_{R\le p\le y} f_p\) from \(\log Z\). For \(p=y(1+v/\ell)\) and \(v\) in any fixed compact interval, \(f_p=-v+o(1)\) uniformly. The residual summand tends to \(\log(1+\exp(-|v|))\), using \(\log(1+\exp(-f_p))\) below \(y\) and \(\log(1+\exp f_p)\) above. The prime count in a fixed \(v\)-interval, divided by \(y/\ell^2\), tends to its length. For the tails in \([y/2,2y]\), each unit \(v\)-bin contains \(O(y/\ell^2)\) primes, and the residual is \(O(\exp(-c_0|v|))\) for an absolute \(c_0>0\). This follows by differentiating \(s a_p-\log p\) as a real function of \(p\) on this range, with derivative between two negative constant multiples of \(\ell/y\). For \(R\le p<y/2\) one has \(f_p\ge\ell/2\) for large \(y\). The limiting integral is \(2\int_0^\infty\log(1+e^{-v})\,dv=2\sum_{j\ge1}(-1)^{j+1}/j^2=\pi^2/6\). Applying (2) to the subtracted sum proves (3).

Independently include each prime with probability \(q_p=\exp f_p/(1+\exp f_p)\). Denote the squarefree support product by \(D\) and \(A(D)=\sum_{p\mid D}a_p\). For any target \(\mu=\log2+o(\ell^{-2})\) there is \(s=s_0+o(y)\) with \(\mathbb E_s A(D)=\mu\). At \(s_0\), the difference between the mean and \(\sum_{R\le p\le y}a_p\), scaled by \(\ell^2\), tends to
\[
 \int_{\mathbb R}\left(\frac{1}{1+e^v}-{\boldsymbol 1}_{v\le0}\right)dv=0 .
\]
The same unit-bin bounds apply, with an extra \(O(1/y)\) per prime for \(p\ge y/2\). Below \(y/2\) the total is \(O(e^{-\ell/2}\sum a_p)\). For \(|s-s_0|\le y\), the derivative of the mean is \(\sum a_p^2q_p(1-q_p)\gg1/(y\ell^2)\), by the primes with \(|v|\le1\). Monotonicity and these two estimates give the asserted tuning. Uniformly in \(s\), \(\operatorname{Var}_s A(D)\le\sum a_p^2=O(y^{-1/2})\). At the tuned values, \(\mathbb E_s\log D=y+O(y/\ell)\), by (2) and the same exponential bin bounds for \(|q_p-{\boldsymbol 1}_{p\le y}|\), now weighted by \(\log p\). Also \(\operatorname{Var}_s\log D=O(y\ell^2)\). In particular,
\[
 \Pr_s\big\{|A(D)-\mu|\le\tfrac12\ell^{-4},\
                 \log D\le y(1+\ell^{-1/2})\big\}=1-o(1).                \tag{4}
\]
The exact mass of each support is \(\exp(sA(D))/(D Z(s))\).

## The shell count

For the upper bound take \(R=\sqrt y,\ a_p=a_p^+,\ s=s_0\). At arbitrary exponents \(e\ge1\), \(\sigma(p^e)/p^e\le(1-1/p)^{-1}\) and \(\psi(p^e)/p^e=1+1/p\). Every site counted under either convention has \(\sum_{p\mid z,\ p\ge R}a_p\ge\log2\). Expanding the positive weights \(1+(\exp(sa_p)-1){\boldsymbol 1}_{p\mid z}\) and counting multiples by \(\lfloor 2X/d\rfloor\le2X/d\) gives the upper bound
\[
 2X e^{-s\log2}\prod_{p\ge R}\left(1+\frac{\exp(sa_p)-1}{p}\right).
\]
Inside \([R,2y]\) its logarithmic product differs from \(\log Z(s)\) by \(O(\sum 1/p)=O(1)\). Beyond \(2y\) the log product is at most
\[
 O\left(s e^{s/(2y-1)}\sum_{n>2y}n^{-2}\right)=O(\sqrt y\,\ell).
\]
Here the subtraction of \(1\) in the numerator ensures convergence. Formula (3) gives the desired upper bound.

For the lower bound take \(R=c\sqrt{\log(2X)}\), \(a_p=a_p^-\), and tune the mean to \(\log2+\ell^{-4}\). On the event in (4), \(\log2<A(D)\le\log2+2\ell^{-4}\) and \(D\le X^{c^2+o(1)}\). Inverting the support probabilities shows that the sum of \(1/D\) over this event is at least \((1-o(1)) Z(s)e^{-s(\log2+2\ell^{-4})}\). Each support can be completed with any prime \(P\in[X/D,2X/D)\). There are \(\gg X/(D\log X)\) such primes uniformly, and \(P>2y\) since \(c<1\) is fixed. The factors in \([R,2y]\) identify \(D\) uniquely. These strictly abundant squarefree products satisfy the roughness condition for both functions. The loss \(2s\ell^{-4}=O(y/\ell^3)\) and the factor \(\log X\) are negligible on the scale of (3). This proves (1).

## A comparison at critical exception density

Assume at most \(C X^{1-c^2}\) rough integers in each sufficiently large dyadic shell have an erroneous decision. The construction below gives exponentially small probability of querying an exceptional input in one comparison, for all sufficiently large \(N\). If the source is randomized on good inputs, its good-input success margin and its uniform work bound are separate requirements. Fresh query construction and independent source coins allow ordinary majority amplification.

Choose a dyadic shell \(X=2^n\) with \(n=\lceil C_1 L\,\operatorname{bitlen}(2L)^2\rceil\), with a fixed sufficiently large integer \(C_1\) chosen below. In this construction only, take \(y\) integral in \([c^2\log(2X),c^2\log(2X)+3]\), \(R=\lceil\sqrt y\rceil,\ h=\operatorname{bitlen}(y)\), and \(\ell=\log y\). The additive slack allows certification by rational arithmetic. Thus \(y=c^2\log X+O(1)\), and \(y/\ell^2\) exceeds an arbitrarily large fixed multiple of \(L\) by increasing \(C_1\).

To compare \(F(N)>K+1/2\) for integer \(K\), write \(N=dr\), keeping a known fully factored \(d\) coprime to \(r\). First remove full powers of every prime up to \(\max(4L^2,3y)\). The question becomes \(F(r)>K_r+1/2\) with \(K_r=\lfloor K/F(d)\rfloor\). If \(r=1\) or is prime, decide directly. Otherwise \(\log(F(r)/r)\le\sum_{p\mid r}2/p<1/(2L)\). Handle directly \(K_r<r\) or \(K_r\ge(1+1/L)r\). In the remaining case set \(T=2r/(K_r+1/2)\). Then \(1<T<2\) and \(\log T=\log2+O(1/L)\). [Shunia, Lemma 2.1, gives the coprime multiplier comparison](https://arxiv.org/pdf/2611.34242)

Use \(a_p=a_p^-\) and tune the mean of \(A(D)\) to \(\log T-2/h^4\) within \(1/(10h^4)\), using an integer \(s\). The preceding mean and derivative bounds place a real solution at \(s=s_0+o(y)\), and a unit step in \(s\) changes the mean by at most \(O(y^{-1/2})\). Choose an integer \(j\) within two of \(y\ell\) by rational approximation. Bisection over integers in \([j-y-2,j+y+2]\), with certified log approximations accurate within \(1/(100h^4)\) in the mean comparison, finds such an integer for large inputs. Each inclusion probability is now the exact rational
\[
 q_p=\frac{(1+1/p)^s}{p+(1+1/p)^s}.
\]
All its numerator and denominator bit lengths are \(O(y\ell^2)\). Draw these independent coins and keep the support only when
\[
 1+\frac{1}{2h^4}\le \frac{T}{P_D}\le1+\frac{4}{h^4},\qquad
 P_D=\prod_{p\mid D}(1+1/p),\qquad \log D\le y(1+2/\sqrt h).
\]
The last upper cutoff can be rounded to an integer bit cap with \(O(1)\) slack. The variance bounds above show acceptance probability \(1-o(1)\), since the required widths are fixed multiples of \(\ell^{-4}\) and \(y/\sqrt\ell\). Repeat until accepted. Each accepted support has probability at most \(2e^{s\log T}/(D Z(s))\).

Start the squarefree multiplier \(m\) with this \(D\). In increasing order, consider unused primes \(2y<p\le3y\). Append a prime only if \(P_m(1+1/p)\le T\). Stop on equality. On the first strict crossing, **leave that prime out** and keep the last product below \(T\). The reserve has log-abundancy \(\asymp1/\ell\), exceeding the required \(O(h^{-4})\). There are at most \(O(y/h^4)\) appended reserve primes, because each contributes at least \(1/(4y)\) to \(\log P_m\). Their logarithmic product cost is \(O(y/\ell^3)\).

After a strict crossing put \(u=(T/P_m-1)^{-1}\). It exceeds the skipped prime. Stop if \(u\ge8r\). Otherwise find a prime \(p\in[u,2u]\) by dovetailing random tests in \([\lceil u\rceil,\lceil u\rceil+\lceil u^{3/4}\rceil]\) with ascending primality tests starting at \(\lceil u\rceil\). Accept only \(p\le2u\). For large \(u\) the short interval has \(\gg u^{3/4}/\log u\) primes, so both searches can return only \(p-u\le2u^{3/4}\), with expected \(O(\log u)\) tests. For the bounded small range the ascending search suffices. If \(p\mid r\), move its full power into \(d\), discard this construction and restart the original comparison. Otherwise append \(p\). Equality \(u=p\) terminates exactly. In the strict case the updated \(u'=u(p+1)/(p-u)\ge2u+1>p\), and \(u'\ge u^{9/8}\) for sufficiently large \(u\). Summing the logarithms backwards from the last tested \(u<8r\) bounds the correction primes' total log cost by \(18\log(8r)+O(1)\) on every path. All corrections exceed \(2y\) and are new. The products and rational tests here have polynomial bit length. [Guth and Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=3)

Write \(V=rm\) on a completed attempt. Then
\[
 \log(V/D)\le O(y/\ell^3)+19\log(8r)+O(1),\qquad
 \log V\le y+o(y).
\]
The threshold \(2r/P_m\) lies in \([K_r+1/2,K_r+3/4]\), since \(1\le T/P_m\le1+1/(8r)\). Thus \(F(V)-2V=mP_m(F(r)-2r/P_m)\) has the requested sign and absolute value at least \(m/4\). A fresh prime \(P\) sampled uniformly by rejection in the rational interval \([X/V,2X/V)\) exceeds \(64N+3y\) for large inputs since \(\log(X/V)\ge(c^{-2}-1-o(1))y\gg\log N\). In particular \(P\nmid V\), all correction primes being below \(16r\), and \(F(V)\le4V\). Consequently \(F(VP)-2VP=P(F(V)-2V)+F(V)\) retains the sign. The integer \(VP\) is odd, lies in the chosen shell and has every prime divisor at least \(c\sqrt{\log(2X)}\).

For a fixed integer \(z\) in this shell, its prime factors in \([R,2y]\) determine the only possible support \(D\). None can come from \(r\), the reserve, the corrections or the last prime. Given \(D\) and any successful correction history, the conditional probability of outputting \(z\) is at most \(O(V\log X/X)\), by the prime count and the unique required final value \(P=z/V\). Multiply this bound by the accepted-support probability, bound \(V/D\) uniformly over histories, and sum their conditional probabilities (including the possibility of a collision). The resulting bound on the probability of **both** completing this attempt and outputting this \(z\), given the past at its start, is
\[
 \frac{O(\log X)}{X}
   \frac{e^{s\log T}}{Z(s)}
   \exp\big(O(y/\ell^3)+19\log(8r)+O(1)\big).
\]
The support factor \(D\) cancels between the sampling probability and the final prime density. Using \(s>0,\ T<2\) and (3), multiplication by \(C X^{1-c^2}\) leaves at most
\[
 \exp\left[-\left(\frac{\pi^2}{6}+o(1)\right)\frac{y}{\ell^2}
                    +19\log(8N)\right].                               \tag{5}
\]
Indeed \(y-c^2\log X=O(1)\) and \(\log\log X=o(y/\ell^2)\). Fix \(C_1\) so (5) is \(e^{-\Omega(L)}\). The estimates are uniform over \(r,K_r\) remaining in range, since their mean targets are within \(O(1/L)+O(h^{-4})=o(\ell^{-2})\) of \(\log2\). At most \(L\) collisions can remove a new prime from the cofactor. Summing (5) over these attempts is valid without conditioning on eventual completion at a particular attempt. Finite initial sizes and shells below the effective guarantee may be handled by direct factorization. All sieves, exact coins, prime tests and discarded constructions cost expected polynomial time in the written input. Binary search recovers \(F(N)\) with \(O(L)\) such comparisons for a source exact off its exceptions. For \(\sigma\), full factorization from the integer is the Bach–Miller–Shallit reduction. [Bach, Miller and Shallit, Theorem 2](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf)

For \(E=\psi(N)\), every \(p+1\) for \(p\mid N\) divides \(E\). At a composite odd cofactor \(m\) with two distinct primes \(p,q\), draw uniform \(d\) modulo \(m\) and \(w=A+BX\) in \((\mathbb Z/m)[X]/(X^2-d)\). Test the norm of \(w\) by gcd, taking a proper factor or retrying on gcd \(m\). When the norm is a unit, form \(w/\bar w\), with \(\bar w=A-BX\). With constant probability \(d\) is a nonsquare at both \(p,q\) and \(w\) is nonzero in both local quadratic fields. A nonunit elsewhere then already yields a proper gcd. In the unit case the two local ratios are independent uniform elements of the cyclic norm-one groups of orders \(p+1,q+1\). Raising to the odd part of \(E\) leaves uniform elements of their nontrivial Sylow \(2\)-subgroups. Their order exponents differ with probability at least \(1/2\), because either exponent has maximum point mass \(1/2\). Successive squarings and gcds of \(m\) with both coefficients of the ratio power minus one find a proper factor in that event. Recursion, perfect-power and primality tests, and product verification finish in expected polynomial work for the correct \(E\). For either function one may cap extraction at a polynomial bound with constant success probability, verify the result, and restart with fresh readings if verification fails.

## Which queries can be exceptional at equality

Fix a balanced semiprime \(b=pq\) with distinct primes \(p,q\asymp\sqrt b\). On a rough site \(z=bu\) in a dyadic shell, the total log-abundancy contributed by these two primes, including any repeated powers in \(z\), is \(O(b^{-1/2})\). Bound the remaining log-abundancy by the sum of \(a_t^+\) over eligible primes \(t\mid u\). Apply the preceding upper product bound to \(u\le2X/b\) with threshold \(\log2-O(b^{-1/2})\), and now put \(y=c^2\log X\) exactly. The number of positive rough multiples of \(b\) in the shell is at most
\[
 \frac{X^{1-c^2}}{b}\,
  \exp\left[\left(\frac{\pi^2}{6}+o(1)\right)\frac{y}{(\log y)^2}
                  +O(y\log y/\sqrt b)\right].                          \tag{6}
\]
Allowing \(p,q\) again in the upper bound over divisors of \(u\) only enlarges it. Counting by \(\lfloor(2X/b)/d\rfloor\le 2X/(bd)\) costs no additive unit per support.

For any prescribed size ceiling \(\log z\le g(b)=o(\log b(\log\log b)^2)\), the exponential correction in (6) is \(b^{o(1)}\) uniformly on the relevant shells \(b/2\le X\le\exp g(b)\). Thus all such positive rough multiples fit within \(C X^{1-c^2}\) exceptions for any fixed \(C>0\) and all sufficiently large \(b\). Choose a sequence of balanced semiprimes whose relevant dyadic shell ranges are disjoint. The union of these positive multiples over the sequence is a single permissible exceptional set. Returning a negative decision there erases all the specified positive comparisons. This includes every fixed linear bit-length budget. The obstruction concerns positive queries divisible by the selected unsplit input. Other query formats or independent factor discoveries require their own analysis.

## The leading query-length coefficient for prescribed comparisons

Take a dyadic shell with \(\log X=(K+o(1))\log N(\log\log N)^2\). Every fixed \(K>12/(\pi^2 c^2)\) suffices in the critical comparison construction above. The refinement uses the probability of the particular correction primes in addition to the randomness of the initial support and final prime.

At a correction with \(u<8r\), let \(w=\max(u^{3/4},u^2/(64r))\). Draw a **uniform** prime in \([u+w,u+2w]\), using exact primality tests and integer endpoints. Rounding \(w\) up to an integer preserves the following bounds. Here \(u>2y\) grows uniformly, \(w\le u/4\) for large inputs, and the interval contains \(\gg w/\log u\) primes by the same short-interval theorem. The point probability is \(O(\log u/w)\). If \(w\) comes from \(u^{3/4}\), the update \(u'=u(p+1)/(p-u)\) gives \(u'\gg u^{5/4}\). If \(w\) comes from \(u^2/(64r)\), then \(u'\ge(32-o(1))r\) and the loop terminates. In both cases \(u'=O(r)\) and \(p\) times the point probability of choosing it is at most \(C(\log u)u'/u\). A collision with \(r\) still restarts the comparison. On a completed path the primes are strictly increasing, the number of steps is \(O(\log\log(3r))\), and the total log size is \(O(\log r)\) by backward summation. Telescoping gives path probability at most \(r\exp[O((\log\log(3r))^2)]/m_{\rm corr}\), where \(m_{\rm corr}\) is the product of correction primes. An empty path satisfies the same bound.

For fixed \(z,r\), recover the original support from \([R,2y]\), then the deterministic reserve. The spreading prime is the unique factor above \(\max(64N,3y)\). After dividing it, \(r\), the support and the reserve out of \(z\), the remaining ordered correction primes are determined. This uniqueness is used only in counting the probability of a fixed \(z\). The factor \(m_{\rm corr}\) cancels against its contribution to \(V\) in the point probability of the spreader. The factor \(r\) in \(V\) and the factor \(r\) in the path bound remain. Thus (5) improves to
\[
   \exp\!\left[-(G+o(1))y/\ell^2+(2+o(1))\log N\right],
       \qquad G=\pi^2/6.
\]
Since \(y/\ell^2=(Kc^2+o(1))\log N\), the stated coefficient makes even a union over all collision restarts negligible.

For a converse with explicit scope, fix an unsplit cofactor \(r\) and \(r^{\alpha+o(1)}\) threshold labels. Suppose the sets of possible query addresses for distinct labels are disjoint and each contains only rough \(z=rm\) with \(F(m)/m\ge2-O(1/\log r)\). In the construction above \(m\) now includes the final spreading prime. Write \(I(m)=F(m)/m\). For distinct integer labels \(K_r\), the effective threshold \(2r/I(m)\) belongs to disjoint open intervals \((K_r,K_r+1)\). Before spreading the threshold is at least \(K_r+1/2\), and spreading decreases it by at most \(2r/P<1/4\). Also \(K_r\le(1+O(1/\log r))r\) gives the required abundancy of \(m\).

In each shell up to \(\log X\le(K+o(1))\log r(\log\log r)^2\), the union of the addresses, divided in size by \(X^{1-c^2}\), is at most \(r^{-1+Gc^2K+o(1)}\). Apply the upper product bound to \(m\le2X/r\) at threshold \(\log2-O(1/\log r)\). The threshold change costs \(O(y\ell/\log r)=o(\log r)\) in the log bound. Sum the normalized counts over the polynomially many shells and average over labels. One label has normalized count in every shell at most \(r^{-1-\alpha+Gc^2K+o(1)}\). When \(Gc^2K<1+\alpha\), a permissible fixed exceptional set can flip all addresses for this selected label along a sequence of inputs with disjoint shell ranges. Requiring disjoint calibrated supports for all integer thresholds in \([r,r+r/\log r]\) gives \(\alpha=1\), hence the same strict coefficient boundary \(12/(\pi^2c^2)\) for this requirement. This converse concerns worst-case prescribed thresholds. A factoring procedure can use other calculations, fewer thresholds or overlapping address sets.
