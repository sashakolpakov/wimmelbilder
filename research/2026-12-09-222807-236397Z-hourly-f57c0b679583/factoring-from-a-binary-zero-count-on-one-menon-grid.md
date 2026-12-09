# Factoring from a binary zero count on one Menon grid

Let \(n>1\) be odd. Choose a uniform divisor \(m\mid n\), put \(d=n/m\), and draw \(J\) independent words on its grid. A word is \(du\), where \(0\le u<m\) is uniform subject to \(\gcd(du-1,n)=1\). Let \(C\) be the number of words equal to zero. One draw of the full count at \(J=100n^3\) suffices to find a verified proper divisor with constant probability on every input having at least two distinct prime factors. On a product \(n=pq\) of two distinct odd primes, the weaker observation \(1_{C\ge T}\) suffices at \(J=n\). The algorithm chooses a threshold \(T\) on each call, and the source chooses a fresh independent divisor and fresh words.

The two receivers use polynomial bit work in \(\log n\) outside their source calls. The number of individual grid words is a binary parameter. The [interactive interval sampler](interactive-interval-observations-with-one-hidden-menon-divisor.md) gives one zero flag per round, with cost polynomial in the numerical number of rounds. Obtaining the binary count at polynomial cost in its written length is a separate source requirement.

## Recovering a factor from the count

The number of grid sites and the conditional count law are
\[
 B=B_m=m\prod_{p\mid m,\ p\nmid d}(1-1/p),\qquad C\mid m\sim\operatorname{Bin}(J,1/B).
\]
Each prime in the product excludes one residue and all other primes exclude none. Zero is always present. If \(C=0\), declare the attempt unsuccessful. Otherwise round \(J/C\) to the nearest integer, using either convention for an exact tie. With probability at least \(0.91\) conditional on *each* divisor, this integer equals \(B\). Indeed the variance is at most \(J/B\), so
\[
 \Pr\!\left(\left|C-J/B\right|\ge\frac{J}{3B^2}\ \middle|\ m\right)\le9B^3/J\le0.09 .
\]
On the strict interior event \(C>0\) and \(|J/C-B|<B/(3B-1)\le1/2\). Accept a proposed divisor only if it lies strictly between 1 and \(n\) and divides \(n\). Guesses outside \([1,n]\) can be discarded.

For a correct guess, first try \(\gcd(B,n)\). At a prime power \(v^e\parallel n\) write \(j=v_v(m)\). The local factor in \(B\) is \(v^j\) for \(j<e\), and \(v^{e-1}(v-1)\) for \(j=e\). The largest prime of \(n\) cannot occur to its full exponent in \(B\), since none of the smaller primes or their predecessors is divisible by it. Thus \(n\nmid B\). If any \(e\ge2\), then \(j>0\) at that site with probability \(e/(e+1)\ge2/3\) over the uniform divisor. On this event \(v\mid B\) and the gcd is proper.

Run the following additional test whenever the gcd gave no split. Draw a uniform unit \(a\bmod n\) and write \(B=2^j h\) with \(h\) odd. Test \(\gcd(n,a^{2^i h}-1)\) for \(0\le i\le j\), using modular powering and successive squaring. Unit rejection costs at most \(1+\log_2 n\) mean proposals by the elementary totient bound. For squarefree \(n\), the event \(m>1\) has probability at least \(3/4\). Then \(p-1\mid B\) for at least one prime \(p\mid m\). Choose any other prime \(q\mid n\) for the analysis. If \(q-1\nmid B\), the terminal test includes \(p\), while the fraction of units modulo \(q\) satisfying \(a^B=1\) is \(\gcd(B,q-1)/(q-1)\le1/2\). If \(q-1\mid B\), both groups have their odd orders killed by \(h\). Their first successful ladder levels are the exponents of two in the local orders of \(a\). These are independent by CRT. In a cyclic group with even order, its uniform element has probability at most \(1/2\) at each such exponent: on its cyclic \(2^s\)-part there is one identity and \(2^{i-1}\) elements of order \(2^i\) for \(1\le i\le s\). Thus the two levels differ with probability at least \(1/2\), giving a proper gcd regardless of the other primes.

Both tests use the observed integer alone and need no squarefreeness decision. The probability of a verified split is at least \(0.91\cdot(3/4)\cdot(1/2)\) on every mixed-base input. For full factorization strip 2, recognize primes and perfect powers, and repeat at each composite residual using its own modulus and count parameter. Independent retries take a constant mean number of calls per split. Conversely, with the prime factorization one draws the divisor by choosing independent uniform local exponents, computes \(B\), and draws the binary-sized binomial count in polynomial expected bit work. [Exact binomial sampling with binary parameters](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

## One fresh threshold bit at \(J=n\) for a semiprime

Here \(p<q\). The four equally likely grid sizes are \(1,p-1,q-1,(p-1)(q-1)\), in strictly increasing order. The first count is deterministically \(n\). The second-largest count *mean* is \(\mu=n/(p-1)\), and the last two conditional counts are stochastically dominated by \(W\sim\operatorname{Bin}(n,1/(p-1))\), by coupling the individual Bernoulli trials. Write \(A(T)=\Pr(C\ge T)\). Chebyshev's inequality for \(W\), whose variance is at most \(\mu\), gives for integer thresholds in \([0,n]\)
\[
 \begin{aligned}
 T\le\mu-6\sqrt\mu &\implies A(T)\ge\tfrac14+\tfrac14(1-1/36),\\
 T\ge\mu+6\sqrt\mu &\implies A(T)\le\tfrac14+\tfrac34(1/36).
 \end{aligned}
\]
The estimates hold even when the middle binomial components overlap.

Start with lower endpoint 0 classified as high and upper endpoint \(n+1\) classified as low, both known exactly. Bisect at integer midpoints. Estimate \(A(T)\) from independent fresh bits, replacing the lower endpoint if its sample mean is at least \(3/8\), and the upper endpoint otherwise. For \(L=\lceil\log_2(2n)\rceil\) and \(0<\delta<1/2\), \(O(\log((L+1)/\delta))\) bits at each of at most \(L+1\) tested thresholds give simultaneous errors at most \(1/32\) with probability \(1-\delta\), by Hoeffding's inequality conditionally on each queried threshold and a union bound. On that event both outer regions are classified correctly. The lower endpoint is always below \(\mu+6\sqrt\mu\), and the upper exceeds \(\mu-6\sqrt\mu\). Upon adjacency the lower endpoint \(T_*\) satisfies \(|T_*-\mu|\le6\sqrt\mu+1\), independent of all decisions in the intermediate band.

Let \(y\) be \(nT_* /(n+T_*)\) rounded to the nearest integer. The map sends \(\mu\) to \(q\) and has derivative at most one on the positive half-line. Since \(\mu=q p/(p-1)\le3q/2\),
\[
                    |y-q|\le 6\sqrt{3q/2}+2 .
\]
A polynomial-time univariate lattice computation recovers the larger divisor from this accuracy for every imbalance. Here are the size guards for the [approximate-divisor completion lemma](semiprime-factorization-from-constant-accuracy-long-window-densities.md#completing-the-approximate-divisor). For \(n<2^{32}\) trial division suffices. Otherwise \(q\ge\sqrt n\ge2^{16}\). A successful estimate has \(q/2\le y\le2q\) and \(|y-q|\le8\sqrt q\). Discard an estimate \(y<2^{14}\). Use \(V=\lfloor\sqrt y/32\rfloor\) and centers \(a=y+jV\) for integers \(|j|\le\lceil16\sqrt y/V\rceil+1\), with upward rounding of the square root permitted in this cap. The number of centers is bounded by an absolute constant because \(\sqrt y/64\le V\). For a successful estimate one has \(V\le\sqrt q/16\) and at least one center satisfies \(|a-q|\le V\). The lemma lists all such offsets using an integer lattice of dimension \(2(\lceil\log_2(n+1)\rceil+2)\); verify every candidate by division. Its arithmetic remains polynomial even on a failed estimate. A constant \(\delta\) and fresh retries give a verified factor in polynomial expected work and calls. This threshold theorem assumes two distinct odd prime factors.
