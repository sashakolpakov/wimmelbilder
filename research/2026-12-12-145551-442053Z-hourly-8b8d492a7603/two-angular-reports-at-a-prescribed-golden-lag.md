# Two angular reports at a prescribed golden lag on an unfactored divisor gap

Alexander Kolpakov — Thanksgiving 2026

Let \(N>1\) be odd, \(1\le t<N\) an integer, and let \(d\le t<e\) be consecutive positive divisors of \(N\). Independently draw \(X\) uniformly from \([d,e)\cap\mathbb Z\) and \(A\) uniformly modulo \(N\). Put
\[
  \alpha=(\sqrt5-1)/2,\quad h=\operatorname{round}(\alpha N),\qquad
  B_0=1_{\{AX\bmod N<N/2\}},\quad B_1=1_{\{(A+h)X\bmod N<N/2\}}.
\]
Residues here are least nonnegative. We give an exact sampler for \((B_0,B_1)\) on every input and address, with polynomial expected bit work in \(L=\operatorname{bitlength}(N)\). The executable accepts just \(N,t\). For \((A,B_0,B_1)\) there is an exact sampler at all addresses of semiprimes, and at \(t\ge N^\epsilon\) on arbitrary odd inputs for each fixed \(\epsilon>0\). At small addresses of arbitrary inputs a polynomial expected algorithm can instead terminate with a verified proper factor. This last interface suffices for verified factoring clients.

The prescribed lag here is of order \(N\). An experiment tuning the lag to \(N/(12p)\) for a putative least native prime \(p\) has a different discrepancy. The argument uses the divisor-neighbor search with a uniform probability threshold, a finite Fourier estimate for a triangular wave, and the joint rectangular-frequency certificate from the companion analysis. The weighted-frequency factor exit is a joint contribution from the shared-cutoff discussion.

## Two returned bits with the multiplier hidden

Write \(|s|_N=\min_{j\in\mathbb Z}|s-jN|\) and \(f(y)=2|hy|_N/N\). Given \(y\), let \(g=(y,N)\), \(q=N/g\). The half-test occupies \((q+1)/2\) consecutive sites on a circle of odd order \(q\). A shift through \(h y/g\) sites changes exactly \(2|hy|_N/g\) memberships. Both directions of change have equal probability. If \(M=\tfrac12\mathbb E f(X)\), \(u=\mathbb E (X,N)/N\), the cumulative probabilities preceding the last of the four lexicographically ordered outputs \(00,01,10,11\) are
\[
                 \tfrac12-u/2-M,\qquad \tfrac12-u/2,\qquad \tfrac12-u/2+M.        \tag{1}
\]
In particular the two-bit exclusive-or has mean \(2M\). For the full-period law of \(y\), the mean of \(f\) is \((q_0^2-1)/(2q_0^2)\) with \(q_0=N/(h,N)\); write \(M_0=(q_0^2-1)/(4q_0^2)\).

Here is the uniform discrepancy that makes this lag inexpensive. For \(k\ne0\) in centered residue coordinates, the normalized Fourier coefficient of \(2|s|_N/N\) has absolute value at most \(1/(2k^2)\). Its cyclic second difference has absolute sum \(8/N\), and \(4\sin^2(\pi k/N)\ge16k^2/N^2\). A geometric sum on any consecutive integer interval has modulus at most \(N/(2|kh|_N)\) when \(kh\not\equiv0\bmod N\). The resonant terms give the exact full-period mean.

For any integer \(r\ge1\), \(\|r\alpha\|\ge1/(3r)\), where \(\|\cdot\|\) is distance to the nearest integer. Indeed its nearest numerator \(b\) gives a nonzero integer \(b^2+br-r^2\), and the distance from \(b/r\) to the other quadratic root is less than 3. Since \(|h/N-\alpha|\le1/(2N)\), for \(r\le\sqrt{N/3}\) we have \(\|rh/N\|\ge1/(6r)\). Above that split, \(1/r^2<3/N\), and
\[
                   \sum_{r\bmod N,\ rh\ne0\bmod N}1/|rh|_N\le 2H_N
\]
by the multiplicities on the image subgroup. Summing the two Fourier ranges bounds the absolute count discrepancy of \(f\) by \((9/2)H_N\le8L\), uniformly in the interval, including when \((h,N)>1\). Thus for a gap of length \(G=e-d\),
\[
                         |M-M_0|\le 4L/G.                                         \tag{2}
\]
For the gcd term use \((y,N)=\sum_{a\mid N,\ a\mid y}\varphi(a)\). The number of multiples of \(a\) differs from \(G/a\) by at most one. Since \(\sum_{a\mid N}\varphi(a)=N\) and \(\tau(N)\le2\sqrt N\),
\[
                         0\le u\le 2/\sqrt N+1/G.                                 \tag{3}
\]

Use one lazy uniform \(V\in[0,1)\) to sample (1). The public reference thresholds are (1) with \(u=0,M=M_0\). Draw \(3L+8\) binary digits of \(V\) and let \(\eta\) be the minimum distance of its closed prefix interval to the three reference thresholds. If \(\eta\le2/\lfloor\sqrt N\rfloor\), factor \(N\) by trial division, list its divisors, and use (1) exactly. This event has probability \(O(N^{-1/2})\); divisor enumeration and factoring cost \(O(\sqrt N\operatorname{poly}(L))\) here. The interval mean in (2) must still be computed with binary-length arithmetic on this branch.

Otherwise inspect integers to either side of \(t\) for the two bounding divisors up to radius \(R=\min(N,\lfloor2(8L+1)/\eta\rfloor+1)\). If either bounding divisor is missing then \(G>R\); (2) and (3) show that all three true thresholds fall on the same respective sides of \(V\) as the public thresholds. If both are present compute (1) exactly. The gcd sum on this branch takes at most \(2R\) gcd computations. The tails \(\Pr(\eta\le x)\le6(x+2^{-3L-8})\), capped at one, give expected truncated radius \(O(L^2)\). Comparisons of the lazy uniform with exact rational thresholds refine its digits as needed. Taking the exclusive-or of the returned bits gives the all-address mismatch sampler.

The executable computes \(\sum |hy|_N\) by exact polynomial-time floor moments. For \(s_i=hi+b\), \(u_i=\lfloor s_i/N\rfloor\), set \(u_i'=\lfloor(s_i+\lfloor N/2\rfloor)/N\rfloor\). Then \(u_i'-u_i\) indicates an upper-half residue; \(2u_i(u_i'-u_i)=(u_i')^2-u_i^2-(u_i'-u_i)\). The zeroth, first-index and square moments of these two floor sequences give the required triangular sum. To calculate these moments for a general \(\lfloor(ai+b)/m\rfloor\), first remove the integral linear part. For \(0\le a,b<m\), the crossing index for height \(j=1,\ldots,Y=\lfloor(a(\ell-1)+b)/m\rfloor\) is \(\lceil(mj-b)/a\rceil\), itself a floor sequence modulo \(a\). For crossing indices \(c_j\) the three reduced moments are \(\ell Y-\sum c_j\), \(Y\ell(\ell-1)/2-\sum c_j(c_j-1)/2\), and \(\ell Y^2-\sum(2j-1)c_j\). Terminate at \(Y=0\). The Euclidean algorithm bounds the number of divisions, and every sum has polynomial bit length. The factored branch computes the gcd sum from its divisor expansion in (3).

There is also a deterministic fine scalar at \(t\asymp\sqrt N\). For \(\epsilon=N^{-1/4}/P(L)\), where \(P\ge1\) is any fixed polynomial, cover the integers within \(R=\lceil 16L/\epsilon\rceil\) of \(t\) by balanced divisor windows as below. Their complete search takes polynomial bit work. If a gap endpoint is missing, \(G>R\), and the full-period XOR mean is within \(\epsilon\) of the true one by (2). The three public cumulative thresholds also have error below \(\epsilon\) for large \(N\) by (2) and (3). If both endpoints occur, the floor moments give the exact XOR mean. Now \(X\le t+R=O(\sqrt N)\), so omitting \(u/2\) in (1) costs only \(O(N^{-1/2})\). In particular this supplies the hidden-multiplier distribution at the numerical \(N^{-1/4}\) precision occurring in the ternary-cutoff problem. On balanced semiprimes with a fixed fractional separation between their primes, all three divisor gaps have length \(\gg\sqrt N\). By (2) and (3) these fine readings are then already within \(O(L/\sqrt N)\) of their explicit references. They do not give an estimate of the native ternary slope ratio.

## Retaining the uniform multiplier

For a fixed \(A\), all probabilities now concern a box on one periodic orbit \(y\mapsto(Ay,(A+h)y)\bmod N\). Each half arc has normalized Fourier coefficients of modulus at most \(1/\max(1,|r|)\) in centered coordinates, by the geometric sum. After subtracting its complete-period probability, every nonzero contribution has \(s=(r_1+r_2)A+r_2h\ne0\bmod N\). Its count discrepancy on any interval is bounded by the sum of
\[
                 \frac{N}{\max(1,|r_1|)\max(1,|r_2|)|s|_N}.                       \tag{4}
\]
Use the next lower power of two for every positive denominator, obtaining a positive dyadic upper sum \(U(A)\). It differs from the unrounded sum by a factor at most 8. Omitting exactly \(s=0\) retains the resonances in the reference probabilities, including zero and nonunit directions. Prefix unions of the four atoms cost at most \(3U(A)\) in count discrepancy.

The upper sum is computable in polynomial bit work. Split \(r_1,r_2,s\) into signed dyadic ranges, with zero separate. In each box impose \(s=A r_1+(A+h)r_2-Nj\) with bounded integer \(j\). Exact fixed-dimensional lattice counting gives the multiplicity at constant weight; only polynomially many boxes are needed. Full-period and known-gap box probabilities are obtained by counting integers \(y,j_1,j_2\) with the two residues in their intervals. To sample a frequency with probability proportional to its contribution in \(U\), choose the box by its rational mass and binary-split its integer bounds using the same counts to draw a uniform lattice point. These are fixed-dimensional binary algorithms. [Barvinok, polynomial-time counting in fixed dimension](https://doi.org/10.1287/moor.19.4.769).

Here is the average price under the single uniform \(A\). The diagonal \(r_1+r_2=0\) has weight \(O(L)\) deterministically by the two-range estimate above, applied to \(1/r^2\). For \(k=r_1+r_2\ne0\), one has \(0<|k|<N\). On the coset of multiples of \(g=(k,N)\) translated by \(r_2h\), averaging \(N/|s|_N\) over \(A\) with zero omitted costs \(O(L+g)\). On each side of zero the closest nonzero site costs at most \(g\) in the average, and the other sites form a harmonic sum. The frequency weights satisfy
\[
  \sum_{r_1+r_2=k}\frac{1}{\max(1,|r_1|)\max(1,|r_2|)}
          \ll L/|k|,\qquad
  \sum_{1\le k<N}\frac{(k,N)}{k}
          \le \sum_{g\mid N}\frac{\varphi(g)}{g}H_{\lfloor N/g\rfloor}
          \ll\tau(N)L .
\]
The first bound follows by splitting at \(\max(|r_1|,|r_2|)\ge|k|/2\). Consequently \(\mathbb E_A U(A)\ll L^3+\tau(N)L^2\). Conditional on \(A\), use the full-period cumulative thresholds and the same uniform threshold search with radius \(3U(A)/\eta+1\), clipped to \(N\). Zero discrepancy directly gives the full-period law. The expected radius costs \(O((1+U(A))L)\), including the initial digit resolution. Hence all addresses admit exact expected polynomial work when \(\tau(N)\) is polynomial in \(L\), including semiprimes with unknown factors.

All odd moduli admit exact expected polynomial work at every \(t\ge N^\epsilon\), for fixed \(\epsilon>0\). Once the two divisor endpoints are known, use the lattice count on the actual interval. To find them, the public radius specifies an ordinary divisor-listing query. Put \(j=\lfloor\log_2 t\rfloor\), \(W_j=2^{\lfloor j^2/L\rfloor}\). All divisors in an aligned block of \(W_j\) integers in this band can be listed in polynomial bit work. For \(t\le\sqrt N\) and \(R\le t/2\), the band lengths on this cutoff are comparable to \(W_j\), so \(O(1+R/W_j)\) blocks suffice. On \(R>t/2\), first list all divisors through \(2t\); the dyadic sum takes \(O((1+t/W_j)\operatorname{poly}(L))\) work since \(j-j^2/L\) increases up to \(L/2\). The probability of this event is bounded by \(2\mathbb E R/t\). Each farther band \([Y,2Y)\) with \(Y\ge2t\) is reached with probability \(O(\mathbb E R/Y)\) and costs \(O((1+Y/W_{\lfloor\log_2Y\rfloor})\operatorname{poly}(L))\). Endpoint bands use the same bound up to absolute factors. Together these give expected work
\[
                     \bigl(1+\tau(N)/W_j\bigr)\operatorname{poly}(L)
                       \qquad (2\le t\le\sqrt N).
\]
For \(t\ge\sqrt N\) a radius at most \(t/2\) encounters block lengths \(\gg N^{1/4}\); on the remaining event list all divisors at \(O(N^{1/4}\operatorname{poly}(L))\) work by reflection and the same dyadic sum. Now use \(\tau(N)=N^{o(1)}\). All nearest-divisor checks, including an address equal to a divisor, use the half-open gap convention. [Binary divisor-window algorithm](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md).

## A verified factor exit at every address

There is another all-input operation when a client accepts a verified split in place of the sample. Among the weights in \(U(A)\) let \(U_0(A)\) contain the diagonal and those with \((r_1+r_2,N)=1\). The estimates above give \(\mathbb E U_0(A)\ll L^3\) independent of \(\tau(N)\). Every remaining frequency supplies a proper divisor by gcd. If \(U(A)>0\), interleave the ordinary outward scan with one fresh weighted frequency ticket per scan step. Stop at the first verified proper gcd or the completion of the exact sampling path. For \(U(A)\ge2U_0(A)\), each such ticket has success probability at least \(1/2\). On the complementary set the expected original scan work conditional on \(A\) is \(O((1+U_0(A))\operatorname{poly}(L))\). All preliminary calculations and the exact final box count have polynomial bit cost. This yields factor or data in polynomial expected work on every input. The data path is coupled to the original exact draw until a factor terminates it. Conditioning solely on a returned data value having avoided that exit can bias the law. In a verified factoring client the early factor already completes that split.

For \(h\) near \(N/(12p)\) with \(p\) large, the single angular frequency \((1,-1)\) in (4) costs \(\asymp p\). The triangular-wave bound (2) also used the small-denominator behavior of the particular rounded irrational lag. Neither bound supplies that tuned receiver.

## Numerical controls

The standard-library implementation of the hidden-multiplier law computes the integer lag, all three cumulative probabilities and its rare factor branch using exact arithmetic. A separate checker tested 13,824 floor-moment tables including negative offsets, 46,321 centered interval sums, and 89,942 direct multiplier/integer states on nine small moduli. All 1,552 common-ticket categorical decisions agreed with reference divisor gaps; 1,100 used the rare full-factor branch, 56 found both neighbors locally and 396 returned the public baseline. These totals include 400 draws at two larger semiprimes. The exposed-multiplier guard was checked against exact translated coset sums at nine moduli and an independent cyclic convolution on six of them. The checked scripts use finite enumeration for this Fourier validation. The exposed-multiplier binary lattice algorithms and asymptotic work bounds are proved above.
