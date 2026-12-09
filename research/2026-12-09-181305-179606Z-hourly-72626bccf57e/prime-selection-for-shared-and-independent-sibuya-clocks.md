# Prime selection for shared and independent Sibuya clocks

Let \(n\ge3\) be odd, \(L=\lceil\log_2(2n)\rceil\), and supply a primitive row \((u,v)\bmod n\), so \(\gcd(u,v,n)=1\). One Gibbs sweep chooses \(c\) uniformly subject to \(cv=0\bmod n\), then refreshes the primitive row uniformly subject to \(cv'=0\bmod n\). The earlier row-kernel paper supplies its full prime-power transitions and uniform endpoint refresh at prescribed depth. The earlier Sibuya paper supplies the exact shared clock and the balanced-semiprime probability. We apply the interval-occupancy prime selector to these kernels. [Primitive-row Gibbs updates](semiprime-recovery-2026-12-01/endpoint-bridges-and-primitive-row-gibbs-updates.md) · [Shared Sibuya times](semiprime-recovery-2026-12-01/shared-sibuya-times-for-the-primitive-row-kernel.md) · [Exact selection of marked prime divisors](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md)

For rational \(0<\alpha<1\), take a positive integer time \(T\) with probability generating function \(\mathbb E z^T=1-(1-z)^\alpha\). For \(\alpha=1\) put \(T=1\). Write \(F_\alpha(K)=I-(I-K)^\alpha=\mathbb E K^T\) for a reversible positive semidefinite stochastic matrix \(K\). There are two endpoint laws. One draws a single \(T\) and takes \(T\) global sweeps. The other assigns independent times of the same law to the local prime-power chains, then combines the endpoints by CRT.

**Theorem.** On every odd modulus, each law has an exact full-row sampler with expected bit cost
\[
 \exp\!\big(O(\alpha^{-2}\log(2/\alpha))\big)
      \operatorname{poly}(L,\operatorname{bits}(\alpha),1/\alpha).
 \tag{1}
\]
In particular the cost is polynomial at every fixed positive \(\alpha\). From \((1,0)\) on any odd composite \(n\), let a successful row mean \(1<\gcd(v',n)<n\). With absolute comparison constants, the two success probabilities satisfy
\[
 \eta_{\rm shared}\asymp
     \left(\min\left\{1,\sum_{p\mid n}\frac1{p+1}\right\}\right)^\alpha,
 \qquad
 \eta_{\rm independent}\asymp
     \min\left\{1,\sum_{p\mid n}(p+1)^{-\alpha}\right\}.
 \tag{2}
\]
Sums are over distinct prime bases, including on inputs with repeated powers.

## A prescribed time and a shared random time

At \(p^e\parallel n\) the depth is \(j=\min(v_p(v),e)\), with depth \(e\) when \(v=0\bmod p^e\). The transition on \(0,\ldots,e\) is
\[
 K(j,i)=w_i p^{-|j-i|},\qquad
 w_0=w_e=\frac p{p+1},\qquad w_i=\frac{p-1}{p+1}\quad(0<i<e).
\]
Its stationary distribution \(\pi\) is proportional to \(w_i\). The Gibbs construction gives reversibility, positive semidefiniteness, and stochastic monotonicity in the initial depth as proved in the row-kernel source. Conditional on the depth after any positive time, the local endpoint row is uniform in that depth fiber.

At a written time \(t\ge1\), mark each prime where the final depth differs from its starting depth. Conditional on \(t\), these marks are independent and have probabilities \(a_p=1-K^t(j,j)\le\min(1,2t/p)\) by the union bound on a first move. Every entry of \(K\) is at least \(p^{-2e}/2\), and multiplying on the left by a stochastic matrix preserves that lower bound. Hence \(K^t(j,j)\) and the off-diagonal row sum each exceed or equal \(p^{-2e}/2\). For a supplied prime, compute \(K^t\) by rounded binary matrix powering. Downward rounding keeps row sums at most one. In maximum row-sum norm the product error is at most the two input errors plus \((e+1)\) rounding units. Computing \(h+\lceil\log_2(t+1)\rceil+\lceil\log_2(e+1)\rceil+O(1)\) fractional bits therefore suffices for \(h\) output bits. The lower bounds give \(O(L)\) extra guard bits for drawing the endpoint from its off-diagonal row at a marked prime.

Put \(E(x)=\exp(O((1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3}))\). Apply the \(a_p\le Ck/p\) case of the prime selector with \(k=\min(t,n)\). This lists exactly the changed prime bases in expected \(E(\min(t,n)+2)\operatorname{poly}(L,\log(t+1))\) bit work. Let \(D_0=\gcd(v,n)\). For each listed \(p\) draw the new exponent \(i\ne j\) and replace \(p^j\) by \(p^i\) in \(D_0\), obtaining \(D\). To refresh the entire row, choose \(v'=Dz\bmod n\) with \(z\) uniform among units modulo \(n/D\) and choose \(u'\bmod n\) uniformly subject to \(\gcd(u',D)=1\). Use \(z=0\) for \(n/D=1\). These two elementary gcd rejections cost polynomial expected work and give a uniform row at depth \(D\). At time zero the supplied row is already the endpoint.

For the shared clock draw \(T\) once by the Sibuya source, then apply this time-\(T\) sampler. The source uses a geometric dyadic block followed by a within-block uniform proposal with acceptance \(1/2\). It charges polynomial work in the written parameters and numerical \(1/\alpha\). In particular, \(j=\lfloor\log_2 T\rfloor\) has block mass at most \(2\cdot2^{-\alpha j}\). Conditional endpoint work on block \(j\) is at most \(\exp(C(1+j)^{2/3}(1+\log(2+j))^{1/3})\operatorname{poly}(L,j+1)\). For \(j\ge j_0=C_0\alpha^{-3}\log(2/\alpha)\), with \(C_0\) sufficiently large, the exponent is at most \((\alpha\log2)j/2\). Below \(j_0\) it is \(O(\alpha^{-2}\log(2/\alpha))\). Above \(j_0\) the geometric tail pays every fixed polynomial moment. This gives (1), with the dependence on clock bit length included.

## Independent local clocks and certified local entries

Now use one mark per prime with probability \(a_p=1-F_\alpha(K)(j,j)\). Conditional on its local time, the chance of no move along the entire local trajectory is at least \((1-1/p)^{2T}\), since \(K(j,j)\ge(1-1/p)^2\). Averaging gives \(a_p\le[1-(1-1/p)^2]^\alpha\le 2p^{-\alpha}\). The complement \(1-a_p\) and every entry of the averaged row have the same \(p^{-2e}/2\) lower bound as at fixed positive time. The marks are independent under this clock convention. The \(p^{-\delta}\) bound of the prime selector, with \(\delta=\alpha\) and numerical prefactor two, proves (1) once the local entries can be evaluated to arbitrary absolute precision.

For that evaluation set \(A=I-K\). Its rational characteristic polynomial has degree \(d=e+1\le L+1\) and has polynomial bit height after clearing every matrix entry by \((p+1)p^e\). Reversibility gives diagonalizability, and its eigenvalues lie in \([0,1]\). Take the square-free part of the cleared polynomial. Its degree is at most \(d\) and all its roots remain in \([0,1]\). More explicitly, the primitive integer square-free part has leading coefficient at most \(((p+1)p^e)^d\), since it divides the primitive characteristic polynomial. Its nonzero integer discriminant gives separation at least \(2^{-\operatorname{poly}(L)}\) because every other root difference in the discriminant product has modulus at most one. Zero is a root, so this also bounds every positive eigenvalue away from zero. Isolate and refine the distinct real roots in polynomial bit work in \(L\) and requested precision. [Sagraloff and Mehlhorn, *Computing Real Roots of Real Polynomials*](https://arxiv.org/abs/1308.4088)

For each distinct eigenvalue \(\nu\) its spectral projection is \(\prod_{\mu\ne\nu}(A-\mu I)/(\nu-\mu)\). These products involve at most \(d-1\) bounded-norm numerators and denominators of magnitude at least \(2^{-\operatorname{poly}(L)}\). Thus \(h+\operatorname{poly}(L)\) absolute working bits suffice for \(h\) output bits after enlarging the polynomial for the \(d\) products and their sum. Use zero exactly for \(0^\alpha\), and logs and exponentials for positive \(\nu^\alpha\). On the isolated positive spectrum the derivative has magnitude at most \(1/\nu\). Summing the projections with multipliers \(\nu^\alpha\) yields \(A^\alpha\), hence the full row of \(F_\alpha(K)\), in \(\operatorname{poly}(L,h,\operatorname{bits}(\alpha))\) bit work. At selected primes use the normalized off-diagonal row, then perform the same prescribed-depth refresh. Fresh binary-tape comparisons with certified cumulative probabilities give exact draws with polynomial expected bit overhead.

## Probability of obtaining a proper divisor

Start from top depth \(e\) at every prime. Define \(d_p(t)=1-K^t(e,e)\) and \(f_t(x)=1-(1-x)^t\). In symmetric coordinates \(A\) is self-adjoint. Its spectrum lies in \([0,U]\), \(U=4/(p+1)\le1\), since the Gershgorin disks of \(I-K\) have centers and radii \(1-K(i,i)\le2/(p+1)\). Also \(A(e,e)=1/(p+1)=U/4\), unchanged by diagonal similarity. Concavity bounds \(f_t(x)\) below by \(x f_t(U)/U\). Jensen's inequality for the spectral probability at coordinate \(e\) gives the upper bound. Thus
\[
  \tfrac14 f_t(U)\le d_p(t)\le f_t(U/4),\qquad
  d_p(t)\asymp\min(1,t/(p+1)).
\]
The last comparison uses \((1-e^{-1})\min(1,tx)\le f_t(x)\le\min(1,tx)\). At fixed shared \(t\) the chance of any departure from top is \(1-\prod_p(1-d_p(t))\). It is comparable to \(\min(1,\sum_p d_p(t))=\Theta(\min(1,t\sum_p1/(p+1)))\). With \(z=\min(1,\sum_p1/(p+1))\), this is comparable to \(f_t(z)\). Taking the shared-time expectation gives order \(z^\alpha\) by the clock generating function. For independent clocks, averaging the individual spectral bounds instead gives
\[
       \tfrac14(4/(p+1))^\alpha
       \le\mathbb E d_p(T)\le(1/(p+1))^\alpha.
\]
The independent product of local survival probabilities gives the second order in (2) for any departure. For instance, if all \(h\) prime bases lie in \([P,2P]\) and \(h\le P^\alpha\), the two expressions scale as \((h/P)^\alpha\) and \(h/P^\alpha\), respectively.

With at least two prime bases, all-bottom is the only departure that fails to give a proper divisor. From the top, monotonicity gives probability of bottom at most \(\pi_0\le1/2\) at every time, by comparison with a stationary start. For distinct bases \(p,q\), all-bottom requires departure at \(p\) and bottom at \(q\). At fixed shared time those events are independent, hence all-bottom takes at most half the mass of any departure. Average over that time. The same argument applies directly to the independent-clock product. For a single prime power \(p^e\) with \(e\ge2\), the likelihood ratio \(K^t(e,i)/\pi_i=(K^t{\bf1}_{\{e\}})(i)/\pi_e\) is increasing in \(i\) by reversibility and monotonicity. In particular the mass of depth one is at least \((\pi_1/\pi_0)\) times the mass of depth zero, with \(\pi_1/\pi_0=(p-1)/p\ge2/3\). Interior depths therefore comprise at least \(2/5\) of all departures. This proves (2) including every repeated-power case.

On a balanced semiprime both success probabilities are \(\Theta(n^{-\alpha/2})\), uniformly in \(0<\alpha\le1\). Fresh repetition multiplies the expected sampling cost by inverse success probability. In the general upper bound (1), balancing \(\alpha\log n\) against \(\alpha^{-2}\log(2/\alpha)\) gives \(\log\)-work \(O((\log n)^{2/3}(\log\log n)^{1/3})\), above the all-input quarter scale. A uniformly fast method to obtain a useful departure at that scale remains open.

The original constructions of the Gibbs kernel and the shared Sibuya clock are credited to the linked recovery manuscripts. The prime-selection implementation and the comparisons in (2) arose in joint discussion.
