# Effective simultaneous carry windows for bounded total multiplicity

Fix a bound \(r\ge2\) on the number of prime factors counted with multiplicity. The following finite counting argument gives computable constants in a reduction from factorization to approximate answers about central binomial divisibility. It also gives a count of physical indices with prescribed fractional parts for two separated sets of periods. The constants give an asymptotic bound. A separate argument obtains a uniform search independent of the multiplicity bound by taking limits of the phases. [Bounded multiplicity and approximate divisibility](bounded-multiplicity-inputs-and-approximate-binomial-decisions.md)

## A finite count for separated periods

The inputs for the counting lemma are integer periods in \([1,n)\) labeled either minus or plus. There is at least one minus period. All minus periods precede all plus periods in increasing order. Include the sentinel \(n\) at the end of the list. The list length including the sentinel is at most \(d\). Write \(P\) for the last minus period. Assume that the smallest period and the ratio from \(P\) to its successor (possibly \(n\)) both exceed a computable constant depending only on \(d\).

There is a dyadic \(c\le1/4\) from a finite \(d\)-dependent menu and a set of retained plus periods with the following properties. On all \(0\le u<cn\), each omitted plus period \(D\) satisfies \(u/D<1/2\). For at least \(\gamma_d n\) integer indices in this cut, every minus period has \(\{-u/D\}\) and every retained plus period has \(\{u/D\}\) in \([\eta_d,1/4]\). Here \(\eta_d,\gamma_d>0\) are effective and uniform over the period lists. Braces denote fractional part.

The constants below specify one finite construction. For \(C\ge2\) put \(\rho_0=1/16\) and, for \(0\le i<d\), set
\[
 T_i=\lceil4/\rho_i\rceil^d,\qquad
 \rho_{i+1}=\min\{\rho_i/2,\ 1/(32T_i C^d)\}.
\]
Write \(\rho=\rho_d\), \(K=\lceil 8/\rho\rceil\) and \(H(C)=\lceil 1000d\,C^dK^d/\rho\rceil\). Starting at \(C_0=2\), put \(C_{j+1}=2H(C_j)\) for \(0\le j<d\). There are at most \(d-1\) adjacent ratios of periods including the sentinel. Thus one interval \([C_j,C_{j+1})\) is empty of ratios. Use this \(C=C_j\) and split between every pair with ratio at least \(C_{j+1}\). Within each cluster the largest period is at most \(C^d\) times the smallest. Consecutive clusters have gap ratio at least \(H(C)\). The input lower bounds in the preceding paragraph can both be taken to be \(C_d\). Each cluster preceding the sentinel cluster has a single sign. Omit the plus periods in the sentinel cluster. Each is at least \(n/C^d\). Take \(c=2^{-\lceil\log_2(4C^d)\rceil}\), so that \(1/(8C^d)\le c\le1/(4C^d)\).

Construct a real shift \(s\), initially zero. Process the remaining clusters in increasing order. For a cluster with smallest and largest periods \(A,B\), use its sign \(\sigma=-1\) or \(+1\). If \(i\) clusters are already processed, set \(h=\sigma A/(8T_i)\). There is an integer \(1\le m\le T_i\) such that \(\|mh/D\|\le\rho_i/4\) for every old period. Indeed the phase vectors of \(0,h,\ldots,T_i h\) occupy at most \(T_i\) cells when each old coordinate is divided into \(\lceil4/\rho_i\rceil\) intervals. Choose a difference between two in the same cell. Replace \(s\) by \(s+mh\). The added shift has magnitude at most \(A/8\). For every new \(D\), the signed increment \(\sigma mh/D\) belongs to \([1/(8T_iC^d),1/8]\). The effect of the old shift on that coordinate has magnitude at most \(d/H(C)\). This is at most \(\rho_d\) by construction.

After \(i\) steps the signed phases of all processed coordinates lie in \([\rho_i,1/4-\rho_i]\). The assertion is vacuous initially. Old phases at the next step move by at most \(\rho_i/4\) modulo one. New phases have lower margin at least \(4\rho_{i+1}-\rho_d\) and upper value at most \(1/8+\rho_d\). This proves the assertion by induction. The last processed period is at most \(n/H(C)\), so \(|s|\le dn/H(C)\). Round \(s\) to the nearest integer \(s_0\). Since every period exceeds \(C_d\ge 1/\rho\), the change in each signed phase is at most \(\rho/2\).

To obtain a count, partition the vectors \((x/D\bmod1)_D\), \(0\le x\le\lfloor cn/2\rfloor\), into at most \(K^d\) cells of coordinate width \(1/K\), using all retained periods. Some cell contains at least \(cn/(2K^d)\) integers. Subtract its least member from every member, getting distinct nonnegative differences \(t\le cn/2\) with \(\|t/D\|\le1/K\) on all retained coordinates. Discard \(t<|s_0|+1\), losing at most \(dn/H(C)+2\) points. This is at most \(cn/(4K^d)\), since \(n>C_d\ge 2H(C)\) and \(c\ge1/(8C^d)\). Each surviving \(u=s_0+t\) is in \([0,cn)\), with every required signed phase in \([\rho/4,1/4]\). Taking minima of \(c/(4K^d)\) and \(\rho/4\) over the finite menu proves the claim. Finding the shift or the cell for the unknown prime periods is unnecessary in the reduction.

## Extracting a prime from approximate divisibility

Write \(B_n(u)=[n\mid {2u\choose u}]\) for \(0\le u<n\). Let \(n=\prod_i p_i^{a_i}\) with \(\sum_i a_i\le r\). Primality, trial division and perfect-power tests allow us to assume there are at least two distinct odd primes, each exceeding any specified computable constant in \(r\). Choose \(P=p^a\) largest among the exact prime powers \(p_i^{a_i}\). Use as minus periods all \(p_i^t\) for \(1\le t\le a_i\), and as plus periods all \(p^j<n\) for \(j>a\). There are at most \(d=r+r^2+1\) entries including the sentinel because \(\log_p n\le a\,\omega(n)\le r^2\), where \(\omega(n)\) counts distinct primes. The successor to \(P\) has ratio to \(P\) at least the least prime factor of \(n\), even if it is the sentinel. Thus the counting lemma applies after trial division.

Write \(\eta=\eta_d,\ \gamma=\gamma_d\). On the unit circle use a piecewise linear \(0\le G\le1\) equal to one on \([\eta,1/4]\), zero on \([1/2,1]\) and at zero, and linear on the remaining intervals. Let \(\mathcal J\) comprise the exponents of the retained plus periods. Consider
\[
 B_n(u)\,1_{u<cn}\,[-\sin(2\pi u/p)]
       \prod_{j\in\mathcal J}G(u/p^j).
\]
This product is nonnegative. Where the gates and cut are nonzero all positions above \(a\) in the carry sum \(\sum_{j\ge1}[\{u/p^j\}>1/2]\) contribute zero, including the omitted plus periods and all \(p^j\ge n\). If \(B_n(u)=1\), all first \(a\) terms must then contribute one, including \(j=1\), which fixes the sign. At every site counted by the lemma the minus periods force all required prime valuations, all retained gates equal one, and the sine magnitude is at least \(4\eta\). The mean over \(0\le u<n\) is therefore at least \(z=4\eta\gamma\).

Convolve \(G\) with a normalized Fejér kernel of sufficiently large order \(F\), giving \(0\le G_F\le1\) with uniform error at most \(z/(4d)\). An effective \(F(d)\) follows by integrating the Lipschitz bound against \(\min(F,1/(4F\|t\|^2))\), which gives \(O((1+\log F)/(F\eta))\) error. Each Fourier coefficient of \(G_F\) has magnitude at most one. Replacing every gate reduces the mean by at most \(z/4\). Expanding the product and sine now yields a frequency
\[
 \xi=\pm 1/p+\sum_{j\in\mathcal J} b_j/p^j,\qquad |b_j|\le F,
\]
at which the absolute exponential sum of \(B_n(u)1_{u<cn}\), normalized by \(n\), is at least \(b_0=3z/[4(2F+1)^d]\). The absolute sum of expansion coefficients is at most \((2F+1)^d\), including the two sine terms. The witness exponents and coefficients need not be computed. In particular \(\xi\) is within \(2F/(pP)\) of one of \(\pm1/p\).

Let \(g\in[0,1]\) be a fixed reading with \(n^{-1}\sum_u |g(u)-B_n(u)|\le b_0/4\). Choose an integer \(K_1>4\pi/b_0\), set \(W=K_1n\), and for each public cut \(c\) in the menu extend \(g(u)1_{u<cn}\) by zero to \(\mathbb Z/W\). Rounding \(\xi W\) to its nearest integer incurs at most \(\pi/K_1\) phase error in the mean normalized by \(n\). The extended reading therefore has a Fourier coefficient of magnitude at least \(b_0/(2K_1)\) at this bin. Apply the interval-energy search to the extended reading. It also works for even \(W\) by placing the antipodal shift in just one signed bin. All indices outside the cut have known value zero. [Nonadaptive energy search and bit precision](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)

For \(p^2\le n\), the centered index \(h\) of this bin satisfies
\[
 \left|\,|h|/W-1/p\,\right|\le(2F+1)/p^2.
\]
Trial-divide also through \(4(2F+1)\). For larger \(p\) the centered frequency is nonzero and its reciprocal \(W/|h|\) is within \(2(2F+1)\) of \(p\). For \(p^2>n\) one has \(a=1\), no plus periods, and \(\xi=\pm1/p\) lies exactly on the grid since \(p\mid W\). Testing the indicated integer neighborhoods by division therefore yields a verified split. Fresh trials give finite expected polynomial work in \(\log n\) for fixed \(r\). A bit with a fixed adversarial fraction \(b_0/4\) of incorrect answers meets the reading hypothesis. If the interface supplies such readings at each residual modulus, recursive verified splitting gives complete factorization on the bounded-multiplicity family. The algorithm does not compute the readings from \(n\). The general uniform-index decision can be exponentially close to a constant as \(r\) grows. [Examples with nearly constant decisions](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)
