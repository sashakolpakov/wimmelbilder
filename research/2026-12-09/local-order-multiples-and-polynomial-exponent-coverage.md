# From local hits to an order multiple, and a test of polynomial proposals

An affordable list of nonzero exponents may give a modular hit with appreciable probability even when no individual entry is known to annihilate the full group at a prime divisor. At the classical \(L_N[1/4,O(1)]\) scale, a list chosen independently of the tested group element can be converted into one written integer divisible by \(p-1\) for some proper \(p\mid N\). We give the bit cost and then count how often an integer obtained from a prescribed polynomial menu in the full input \(N\) can have this property.

## Converting a hit probability into a divisibility guarantee

Use an odd composite \(N\), \(L_N=\operatorname{bitlen}(N)\), and the finite summary of rational intervals with zero removed in the [strided exponent receiver](sharing-strided-exponent-intervals-for-factor-witnesses.md#a-summary-of-nonzero-exponents-can-replace-the-originating-templates). Its distinct offset denominators have product \(C\). A supplied positive integer \(A_0\) determines \(D=\operatorname{oddpart}(A_0 C)\). There are \(U\) represented points \(t\), all with \(Ct\) a nonzero integer. Choose \(g\) uniformly among units modulo \(N\) for the probability calculation. The stripped base is \(h_0=g^{(2D)^{L_N}}\). Suppose the probability of \(h_0^{Ct}=1\bmod p\) for some point \(t\) and some prime \(p\mid N\) is at least \(\rho>0\).

Construct the positive integer

\[
 Z=(2D)^{L_N}\prod_t |Ct|.
\]

On any hit, \(g^Z=1\bmod p\) at one of the primes. Reduction of a uniform unit is uniform in the cyclic group of order \(p-1\), also for nonsquarefree \(N\). The probability of this last equality at \(p\) is exactly \(1/i_p\), where \(i_p=(p-1)/\gcd(p-1,Z)\). Hence \(\rho\le\sum_{p\mid N}1/i_p\), and some \(i_p\le L_N/\rho\). Thus the explicitly acquired integer \(Z\lceil L_N/\rho\rceil!\) is a multiple of \(p-1\) for some \(p\mid N\). A supplied lower bound for \(\rho\) suffices. Forming the product and factorial is polynomial bit work in \(U\), the written data sizes and \(L_N/\rho\), counting the numerical size of the factorial argument. These costs retain the quarter index whenever these parameters are \(\exp(O(Q_N))\), for \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The conversion pays for all \(U\) represented points.

Conversely a written positive multiple \(M\) of \(p-1\) supplies the one-point summary \(t=M\) with probability one. It also permits direct extraction. After a perfect-power check, there are two distinct residue primes \(p,q\). Write \(M=2^v m\) with \(m\) odd. Scan the gcds of \(g^{m2^j}-1\) with \(N\) for \(0\le j\le v\). At \(j=v_2(p-1)-1\) the local probability of equality to one at \(p\) is exactly \(1/2\). The \(q\) component is independent, so the probability the two equality bits differ is exactly \(1/2\), regardless of the \(q\) probability. This scan includes that \(j\); no knowledge of \(p,q\) is needed. Sampling \(g\) from \(1,\ldots,N-1\) and taking its gcd first includes the nonunit cases. [Earlier local order-multiple search](round40_digit_exponents.md) · [Predecessor acquisition and its fixed-input condition](semiprime-class-masks/predecessor-exponent-acquisition.md)

For random summaries, take their randomness independently of the tested unit on each fixed \(N\). If the joint local-hit probability is at least \(\rho\), and the mean cost of producing the summary and charging its explicit \(m+\sqrt U\) invoice is \(C_N\), truncate this work at \(4C_N/\rho\), before drawing the base. The retained hit probability is at least \(3\rho/4\). Retained summaries with conditional hit probability at least \(\rho/2\) therefore occur with probability at least \(\rho/4\). Applying the construction with the common factorial \(\lceil2L_N/\rho\rceil!\) yields a qualifying positive multiple on those attempts. All other retained summaries can be tried and their outputs checked. Height and bit costs must fit the target scale, including on the unsuccessful attempts. This converts a per-input local-hit promise into an order-multiple source of sufficient frequency; it does not apply when the choice of exponents sees the group element being tested.

## Coverage on balanced prime pairs for full-input polynomial proposals

Let \(R\to\infty\) and take distinct primes \(p,q\in[R,2R)\) with \(N=pq\). Write \(H\) for the number of primes in this interval. The prime number theorem gives \(H\asymp R/\log R\). Consider a finite menu of formally nonzero integer polynomials \(F_j\), fixed for the dyadic scale. For each input the search may choose any entry using the full \(N\). Set \(d=\sum_j\deg F_j\) and \(B=\sum_j\log_2(\operatorname{content}(F_j))\), with each content the positive gcd of the absolute coefficients. Put \(F=\prod_j F_j\); it has degree \(d\) and log content \(B\) by Gauss's lemma. The use of this formal product in the count does not require its dense expansion. [Prime counting asymptotic](https://dlmf.nist.gov/27.2.E3)

For \(Y\ge2\), bound the fraction of pairs on which one of \(p-1,p+1,q-1,q+1\) has every prime divisor \(>Y\) represented among the prime divisors of a nonzero menu output. We also charge any input at which the formal product evaluates to zero as an exception. This overcounts successful proposals and handles entries that vanish numerically. In particular the bound applies if one of these local orders has residual index at most \(T\le Y\) after taking the gcd with any nonzero product of menu values, with arbitrary multiplicities and additional prime support at most \(Y\).

Let \(\Psi(X,Y)\) count the positive integers at most \(X\) with no prime divisor above \(Y\). Fix the orientation and write \(m=p-\epsilon\) for \(\epsilon=\pm1\). There are at most \(\Psi(3R,Y)\) smooth choices of \(m\), hence at most that many \(p\). There are at most \(B\) distinct primes dividing the content of \(F\). Exclude \(p\) if any such prime \(\lambda>Y\) divides \(p-\epsilon\); this accounts for at most \(B(1+R/Y)\) integers \(p\). For each remaining nonsmooth \(m\), choose any one prime \(\lambda>Y\) dividing \(m\), as a function of \(p\) alone. A covered pair must have

\[
 0=F(pq)=F(\epsilon q)\pmod\lambda .
\]

The polynomial is nonzero modulo \(\lambda\), so at most \(d\) residue classes are available to \(q\). Each contains at most \(1+R/Y\) integers of the interval. At a numerical zero of \(F(pq)\) this congruence still holds. Counting ordered distinct pairs and allowing both orientations and signs gives absolute upper bound

\[
 O\!\left(\frac{\Psi(3R,Y)+(B+d)(1+R/Y)}{H-1}\right).
\]

Only the total prime population uses an asymptotic for primes. The counts in progressions bound all integers, uniformly in the coefficients. The argument extends the repository's count for a box of linear exponents, with the degree replacing the number of linear residue choices. Earlier fixed-input marker constructions reach specific missed orders by a different route. [Linear exponent pools on balanced primes](semiprime-class-masks/shared-exponent-ratio.md#pooling-partial-divisors) · [Fixed-input marker construction](semiprime-fixed-input-torsion/child-prime-progression-supply.md)

## Size of the exceptional prime population

All logarithms below are natural. Write \(L=\log R,\ s=\sqrt{L\log L/2},\ Y=e^s,\ u=L/s\). Take \(\lambda_0=\log u-3\log\log u\), positive for sufficiently large \(R\), and \(\sigma=1-\lambda_0/s\). Eventually \(\sigma\ge3/4\). Rankin's bound, obtained by summing \((3R/m)^\sigma\) over smooth \(m\), gives

\[
 \Psi(3R,Y)\le(3R)^\sigma\prod_{\ell\le Y,\ \ell\ \mathrm{prime}}
                (1-\ell^{-\sigma})^{-1}.
\]

In the log Euler product the terms of order two and higher total \(O(1)\), by \(\sigma\ge3/4\). The linear terms sum to at most \(e^{\lambda_0}\sum_{\ell\le Y}1/\ell\). An elementary reciprocal-prime bound follows by taking \(a=1+1/s\): for \(\ell\le Y\) we have \(\ell^{-1}\le e\ell^{-a}\), and \(\sum_\ell\ell^{-a}\le\log\zeta(a)\le\log(1+s)\) by the Euler product and the integral test. Thus the whole log product is \(O(1+u\log(1+s)/(\log u)^3)=o(u)\). On dividing by \(R\), the main log term is \(-u\lambda_0+O(1)=-(1-o(1))s\). This proves \(\Psi(3R,Y)/R\le\exp(-(1-o(1))s)\). [Euler product and Dirichlet series for zeta](https://dlmf.nist.gov/25.2)

If \(\log(2+B+d)=o(s)\), the exceptional fraction in the preceding section is therefore at most \(\exp(-(1-o(1))s)\). Equivalently, in the balanced input scale this is \(\exp(-(\tfrac12-o(1))\sqrt{\log N\log\log N})\), uniformly through the band. In particular degrees, log contents, number of proposals and residual thresholds bounded by \(\exp(O(Q_N))\) fit this statement with the indicated aggregate budgets. Random menus chosen independently of the prime pair and satisfying uniform budgets obey the same bound by conditioning. A proposal \(P(N)/D_0(N)\) with integer value and nonzero denominator is covered after clearing coefficient denominators so both polynomials are integral. The degree and content budgets apply to the cleared numerator \(P\).

This counts an arithmetic mechanism using the **prime support** of the proposed exponents. It includes full-input shifts such as \(N-j\), and \(N^j-1\) for a priced set of degrees. A new coefficient chosen using the input from outside the counted catalog, a nonlinear digit operation with no such polynomial representation, or a proper gcd exposed by a separate intermediate test can have different coverage. The result supplies a quantitative test of these polynomial sources and leaves construction of an affordable local multiple on every input open.
