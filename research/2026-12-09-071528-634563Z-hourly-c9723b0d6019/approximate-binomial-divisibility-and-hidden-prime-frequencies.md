# Factoring two-prime inputs from noisy midpoint divisibility

Let \(n=pq\) be a product of distinct odd primes \(p<q\). Suppose a repeatable bit \(g(u)\) can be queried at chosen indices \(0\le u<n\) and disagrees with
\[
 B_n(u)=\left[n\mid {2u\choose u}\right]
\]
on at most \(2^{-17}n\) indices. There is a randomized algorithm that returns the verified factors in expected polynomial work and queries in \(\log n\), in addition to the cost of the answers. The error bound applies separately at the input \(n\), and the erroneous indices can be chosen adversarially. In each trial the queries are prepared together. Each index is marginally uniform on \(\mathbb Z/n\), with correlations between the two indices of a pair. The conclusion also holds for a repeatable reading in \([0,1]\) at the same normalized mean absolute error, with polynomial-bit access to its values.

## A Fourier coefficient at an unknown factor

Use \(\widehat f(k)=n^{-1}\sum_{u=0}^{n-1}f(u)e^{-2\pi iku/n}\). Set \(f(u)=1_{u<n/2}B_n(u)\). Trial division handles \(p\le2048\). For the remaining inputs, \(2u<n<q^2\) throughout this half. The valuation of the binomial coefficient at \(q\) therefore consists of a single possible carry, which occurs exactly when \(u\bmod q>q/2\). All the nonzero terms of \(f\) have their phases at frequency \(p=n/q\) in the same open semicircle.

Under the uniform law on all \(n\) indices, the event
\[
 u<n/2,\qquad u\bmod p>p/2,\qquad u\bmod q>q/2
\]
has probability at least \(1/128\). The CRT writes \(u/n=x+y\bmod1\) on independent grids of orders \(p,q\). The strict residue tests select sets \(A,B\) of densities at least \(.49\), since the CRT coefficients permute the individual grids. Call \(x\) bad if at most \(q/16\) members of \(B\) land in the target half-circle after translation by \(x\). For two bad points at circle distance \(d\), the union of their half-circles for \(y\) contains at most \(q/8\) members of \(B\), and its complement has at most \(q(1/2-d)+2\) grid points. Hence \(d\le1/2-.49+1/8+2/q<.16\). All bad points lie within \(.16\) of any one of them, leaving at least \(.49p-(.32p+2)\ge.15p\) good members of \(A\). The event has probability at least \(.15/16>1/128\). Both primes divide the binomial there by the lowest-digit carry. [Fixed-modulus midpoint divisibility](fixed-modulus-midpoint-divisibility.md)

Let \(\delta=1/1024\). Removing the \(\delta\)-bands just inside the edges of the supporting semicircle discards mass at most \(2\delta+2/q\le3/1024\), by uniformity of \(u\bmod q\). On its interior the sine has magnitude at least \(4\delta\) by concavity. Taking the imaginary part with its common sign gives
\[
 |\widehat f(p)|\ge(1/128-3/1024)\,4/1024=20/2^{20}>2^{-16}.
\]
Consequently \(h(u)=1_{u<n/2}g(u)\) still has \(|\widehat h(p)|>2^{-17}\). More generally, for a prime \(q\mid n\) with \(q\ge\sqrt n\), suppose \(f\) has mass \(\mu>0\) under the full grid. If \(q\ge16/\mu\), edge width \(\mu/8\) leaves at least \(\mu/2\) mass with sine magnitude at least \(\mu/2\), giving a coefficient of magnitude at least \(\mu^2/4\) at \(n/q\).

## Finding every large coefficient in one batch

For any real \(|h|\le1\) and threshold \(0<\tau\le1\), a trial lists all \(k\) with \(|\widehat h(k)|\ge\tau\) with probability at least \(3/4\). The work and sample count are polynomial in \(\log n,1/\tau\), using only the integer \(n\) and a query interface for \(h\). Earlier divisor tests also use significant Fourier algorithms. [Weighted square windows and hidden harmonics](semiprime-recovery-2026-12-01/weighted-square-windows-and-hidden-factor-harmonics.md)

Bisect \([0,n)\) into a tree of contiguous integer frequency intervals down to singletons. For a node \(I\), put \(D_I(t)=\sum_{k\in I}e^{-2\pi ikt/n}\). For independent uniform \(x,t\),
\[
 E_I=\sum_{k\in I}|\widehat h(k)|^2
 =\mathbb E\,h(x)h(x-t)\operatorname{Re}D_I(t).
\]
Use centered representatives of \(\mathbb Z/n\). Make one bin for zero and one bin per sign for each nonempty range \(2^j\le|t|<2^{j+1}\). Choose a bin uniformly and then a site uniformly in it, giving the explicit law \(\nu(t)\). Let \(J\le2\lceil\log_2 n\rceil+1\) count the bins. For \(x\) uniform and independently \(t\sim\nu\), use the estimator
\[
 h(x)h(x-t)\operatorname{Re}D_I(t)/(n\nu(t)).
\]
Its mean is \(E_I\) and its absolute value is at most \(J\). At zero use \(|D_I(0)|=|I|\le n\). Else the geometric series gives \(|D_I(t)|\le1/|\sin(\pi t/n)|\le n/(2|t|)\) and the selected bin has at most \(|t|\) sites.

One bank of \(O(J^2\tau^{-4}\log(8n))\) independent pairs estimates all fewer than \(2n\) node energies to error \(\tau^2/8\) simultaneously, with probability at least \(3/4\), by Hoeffding's inequality and a union bound. Query the supplied \(g\) at both indices of each pair and apply the public mask locally. For every visited node compute the geometric quotient with \(O(\log n+\log(1/\tau))\) working bits, up to an absolute constant multiplier. Its nonzero denominator has modulus at least \(4/n\), its numerator modulus at most two, and \(1/(n\nu(t))\le J\). These bounds allow a further \(\tau^2/8\) error per summand, including rounding of \(h\), by binary elementary-function evaluation with guard bits. Reduce the integer phases modulo \(n\) before evaluation.

Retain nodes with estimated energy at least \(\tau^2/2\) and visit their children. Abort a trial if a level retains more than \(4/\tau^2\) nodes. On the simultaneous good event, every large mode survives, each retained node has true energy at least \(\tau^2/4\), and disjointness and Parseval imply the cap. Thus the arithmetic cost is also polynomial in the stated parameters. With \(\tau=2^{-17}\), take gcds with \(n\) at the listed singletons. A list containing \(p\) supplies both factors. Repeat with fresh randomness until a proper factor is verified. The constants establish an asymptotic bound.

## Two families with nearly constant answers

Let \(B_n\) again be the full unmasked decision. Both extremes arise on rough composite inputs with \(L=\lceil\log_2(n+1)\rceil\).

* Choose a prime \(p\ge5\), a prime \(p<q<2p\), \(a=\lceil\log p\rceil\), and \(n=p^a q\). On the uniform grid modulo \(n\), the first \(a\) base-\(p\) digits of \(u\) are independent and uniform. Above these positions there can be only one further carry, since \(\lfloor u/p^a\rfloor<2p\) and its digit at position \(a+1\) is at most one. An outgoing carry requires a digit at least \((p-1)/2\). For \(p^a\) to divide \({2u\choose u}\), at least \(a-1\) of the first \(a\) digits must meet this test. Hence \(\Pr(B_n=1)\le(a+1)((p+1)/(2p))^{a-1}=\exp(-\Omega(\sqrt L))\).
* For growing \(k\), choose a prime \(p_i\) in each interval \((2^{k+i},2^{k+i+1})\), \(0\le i<k\), and put \(n=\prod_i p_i\). Bertrand's postulate supplies these distinct primes and \(L=\Theta(k^2)\). For each \(p\mid n\), take \(t=\lfloor\log_p n\rfloor-1\ge k/2-2\). Uniform \(u<n\) gives any residue modulo \(p^t\) probability at most \(2/p^t\). Failure at \(p\) requires all \(t\) low digits to be at most \((p-1)/2\). Its probability is at most \(2((p+1)/(2p))^t\). The union bound gives \(\Pr(B_n=0)\le\exp(-\Omega(\sqrt L))\).

In both families the least prime factor is \(\exp(\Omega(\sqrt L))\). The lower-half positive indicator and upper-half negative indicator are each within \(\exp(-\Omega(\sqrt L))\) in normalized \(\ell^1\) of zero or of a public half-interval indicator. At a nonzero frequency \(h\) with \(1<\gcd(h,n)<n\), its centered magnitude \(|h|\) is at least the least prime factor. The normalized Fourier coefficient of an interval is at most \(1/(2|h|)\) by the geometric-series bound above. Thus every such frequency of both masks has magnitude at most \(\exp(-\Omega(\sqrt L))\) on these families. An adversary at the allowed constant error can answer with the corresponding constant bit on every index for sufficiently large family members. This estimate concerns the original uniform index range and modulus. Other choices of modulus and arithmetic on the input still require separate analysis.
