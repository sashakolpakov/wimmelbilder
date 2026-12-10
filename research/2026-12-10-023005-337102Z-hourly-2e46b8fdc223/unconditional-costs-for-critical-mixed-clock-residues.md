# Unconditional sampling costs for critical mixed-clock residues

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). Write \(W\) for the time of the \(K\)-th success in independent trials of rate \(1/B\). Use the public mixed-clock menu: \(d\) is the least power of two at least \(L^2\), \(M=2\lceil n^{3/2}/2\rceil,\ P=4M,\ R=dP,\ H_0=2d^2M^2+1,\ K=5^{16}[16nR(4H_0+1)]^8\). Put \(t=\lfloor\sqrt K/(64n)\rfloor\). For \(1\le j\le L\), write \(m=2^j\), take \(q_j\) nearest to \(K/[d(t+1/m)]\) subject to \(q_j\equiv1\bmod d\), and set \(A=dq_j\). For all sufficiently large inputs these are positive and satisfy
\[
 32n\sqrt K\le A\le128n\sqrt K,\qquad
 K/A=t+1/m+\xi,\qquad |\xi|\le C d^2/n^2,\qquad \log K=O(L).
\]
Ties may be settled deterministically. A fixed finite initial range uses direct arithmetic. [Period construction and two-clock readout](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

**Without supplied totient bits**, one can sample the exact full residue \([W]_A\) in expected bit work
\[
                         (1+\sqrt{n/m})\operatorname{poly}(L).              \tag{1}
\]
Thus the residues and any rotations or interval marks at \(d\) and \(q_j\) come from the same timestamp. Each new call draws a fresh timestamp. A previously returned \([W]_A\) may be used for any further marks determined by this residue. Formula (1) charges one selected product period per fresh draw. In particular, writing \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), the top levels with \(n/m\le \exp(O(Q))\) have \(\exp(O(Q))\) expected cost. The dyadic factor receiver also uses lower levels. [Mixed-residue factor receiver](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#reading-the-two-half-intervals)

## Interpolating the full residue mass

Put \(e(x)=\exp(2\pi i x)\), \(\theta_h=2\pi h/A\), and \(G_x(\theta)=[1+x(e^{-i\theta}-1)]^{-1}\). For each proposed residue \(y\) use
\[
 F_y(x)=\Re\sum_{-A/2<h\le A/2} e(-hy/A)\,
       G_x(\theta_h)^K\exp(-iKx\theta_h)\,e\big(h(1/m+\xi)x\big).
\]
At every integer \(x\) the last two factors multiply to \(e(-htx)=1\). At \(x=B\), Fourier inversion therefore gives exactly \(A\Pr([W]_A=y)\). The real interpolation removes the integer part \(t\) of the mean phase. The fractional coefficient \(1/m\) remains in its derivative because the value of \(B\bmod m\) is unknown. [Centered interpolation with a supplied residue](sampling-a-mixed-clock-residue-from-low-totient-bits.md#interpolation-at-the-known-mean-phase)

On the whole interval \(n/(L+1)\le x\le n\), for sufficiently large \(n\),
\[
 |F_y(x)|\le C_0(L+1),\qquad
 |F_y'(x)|\le C_1\left(\frac{(L+1)^3}{n}
                  +(L+1)^2(1/m+|\xi|)+1/n\right).                      \tag{2}
\]
Indeed \(|G_x|^{-2}=1+4x(x-1)\sin^2(\theta_h/2)\), and the period bounds give \(|G_x|^K\le\exp[-c\min(h^2/(L+1)^2,K)]\). Its absolute moments of orders \(0,1,2\), summed over frequencies, are \(O((L+1)^{1,2,3})\), respectively, by Gaussian summation and \(A^3 e^{-cK}\ll1\). For \(z=e^{-i\theta}-1\), the inequality \(|1+xz|\ge1\) implies
\[
       |-z/(1+xz)-i\theta|\le (x+1)\theta^2.
\]
Differentiating a centered summand now costs at most \(|G_x|^K[K(x+1)\theta_h^2+2\pi |h|(1/m+|\xi|)]\). Since \(K(x+1)/A^2=O(1/n)\), this proves (2).

At integer test points the phase cancellation above makes evaluation particularly simple. To obtain \(s\) absolute bits, use \(|h|\le C(L+1)\sqrt{s+\log(2A)+1}\) if \(s+\log(2A)+1\le cK/4\), reducing \(c\) if necessary. The tail estimate pays for all omitted modes. Otherwise \(A=O(K)=O(s+L+1)\) and full finite summation suffices. The rational arguments of the trigonometric functions can be reduced before evaluation. Binary powering, the guarded denominator \(|1+xz|\ge1\), and the number of summands require only \(O(L+\log(2+s))\) extra precision bits. This takes \(\operatorname{poly}(s+L)\) bit work. The same computation at the integer \(B\) is available once the factorization is known.

## One threshold and complete small-prime searches

For a cutoff \(1\le X\le\lceil\sqrt n\rceil\), determine every prime base \(p\le X\) of \(n\) in \(O((1+\sqrt X)\operatorname{poly}(L))\) bit work. For clarity, take \(a=\lceil\sqrt X\rceil\) and construct \(\prod_{i=1}^a(z+i)\) modulo the current cofactor. Fast product-tree construction and multipoint evaluation at \(0,a,2a,\ldots\) cover the full blocks up to \(X\), and the last partial block costs \(O(a)\) further multiplications. Inspect the block gcds. A nontrivial block gcd, including the entire cofactor, permits an ordinary scan of that block for a nonunit integer \(i\le X\). Factor \(i\) by trial division in \(O(\sqrt X\operatorname{poly}(L))\), extract its common prime bases to their full powers from the cofactor, and repeat. There are at most \(L\) successful rounds. A pass with only unit gcds proves the list complete. At the final cutoff any remaining cofactor is prime or one. [Costa and Harvey, description of Strassen's block-product algorithm](https://arxiv.org/pdf/1201.2116#page=2)

Put \(x_X=n\prod_{p\mid n,\,p\le X}(1-1/p)\). Each \(x_X\) is integral. Ordering the distinct prime divisors gives \(B\ge n/(L+1)\), and
\[
                 0\le x_X-B\le n\sum_{p\mid n,\ p>X}1/p\le nL/X .
\]
Propose \(y\) uniformly modulo \(A\), draw one uniform \(V\in[0,1)\), and hold both fixed. Take an integer \(H\ge2C_0(L+1)\) of order \(L+1\). Accept precisely when \(V<F_y(B)/H\). At dyadic cutoffs \(X=1,2,4,\ldots\), capped at \(\lceil\sqrt n\rceil\), evaluate \(F_y(x_X)/H\) and \(V\) to absolute error \(1/X\). The derivative bound makes the total comparison uncertainty at most
\[
                   D_*/X,\qquad D_*=\operatorname{poly}(L)(1+n/m)
\]
with a fixed effective polynomial. Decide immediately if the enclosures are disjoint. Otherwise advance to the next cutoff. With complete factors, refine the exact comparison to resolution. For fixed \(y\) its excess precision has a geometric *unconditional* tail because \(V\) is uniform. This bound also pays for reaching the final comparison by previous tests of the same \(V\).

Conditional on the proposed \(y\) *before* testing \(V\), the probability of reaching the successor of \(X\) is at most \(\min(1,2D_*/X)\), upon increasing the fixed polynomial for rounding widths. A dyadic sum therefore bounds the expected arithmetic search charge per proposal by
\[
 \operatorname{poly}(L)\sum_{X\ {\rm dyadic}\le 2\sqrt n}
       \sqrt X\,\min(1,C D_*/X)
              \le \operatorname{poly}(L)(1+\sqrt{n/m}).
\]
Split the sum at \(D_*\) to see the two geometric tails. The remaining evaluation work through the ordinary stages is polynomial in \(L\). The mean acceptance is \(1/H\) since the normalized masses sum to \(A\). Fresh proposals until acceptance prove (1), allowing the work on one proposal to depend on its outcome.

This cost can also be capped by an independently run verified complete-factorization algorithm of expected cost \(F(n)\), plus polynomial bit work. Interleave its steps with the cutoff sampler. If the factors become available, use them to finish the **same** comparisons on the held proposal tape and on subsequent proposals. The returned word then agrees pathwise with the original acceptance rule. Charging all exact comparisons on proposals initiated before their first acceptance costs only \(\operatorname{poly}(L)\) in expectation. The simultaneous execution gives the better of the two expected bounds up to a constant and this additive polynomial. Factors and verified cutoff lists may be cached across calls. Every call still uses fresh proposal and threshold randomness conditional on the previously returned words and its chosen level. [Verified subpower factorization bound](sampling-product-congruences-by-prime-size.md)

## Two phase comparisons

There is an exact label with a simpler noise law at the same numerical cost. Let \(\rho=1-1/m\) and draw \(Y=B+G_1-G_2\bmod m\), with independent geometric variables \(\Pr(G_i=k)=(1-\rho)\rho^k,\ k\ge0\). At signed offset represented by \(0\le s<m\) its wrapped mass is
\[
        K_m(s)=\frac{(1-\rho)(\rho^s+\rho^{m-s})}
                         {(1+\rho)(1-\rho^m)} .
\]
This follows by summing the two-sided geometric series. The functions \(mK_m\) are bounded above and below by positive constants, and adjacent arguments on the circle change their value by \(O(1/m)\), directly from the formula and \(\rho^m\le e^{-1}\). Use a uniform candidate \(y\bmod m\) and accept with probability \(mK_m([y-B]_m)/C\) for a fixed envelope \(C\). At the partial totient \(x_X\) the comparison uncertainty is \(O(nL/(mX)+1/X)\). Use the same threshold and cutoff sum as before. The rational powers with exponents at most \(m\) are evaluable to \(s\) absolute bits in \(\operatorname{poly}(L+s)\) work by bounded binary powering. This gives (1) for the geometric label.

Its first character has mean
\[
  \mathbb E e(Y/m)= e(B/m)\frac{(1-\rho)^2}
                               {(1-\rho)^2+4\rho\sin^2(\pi/m)} .
\]
The positive multiplier is at least \(1/(1+4\pi^2)\). Thus constant-accuracy sample means of the real and imaginary parts determine \(B/m\) on the circle to any fixed sufficiently small error in turns, uniformly in \(j\). With \(O(\log(2L))\) fresh samples per level all readings can succeed together with probability at least \(0.95\). If only levels \(m_0,\ldots,2^L\) in the dyadic menu are read, start at \(2^L\ge2n\) with \(0<B/2^L<1/2\). Successively halve the modulus, lifting the next observed phase to the nearest continuation of the doubled previous estimate. Phase error below \(1/16\) turn leaves each lift unambiguous. This gives an interval of width \(O(m_0)\) containing \(B\). Taking every level gives an exact integer by rounding. Alternatively a baby-step giant-step search of the last width costs \(O(\sqrt{m_0}\operatorname{poly}(L))\). Batched modular powers of independent units find a nonzero annihilator in the proposed positive exponent interval when it contains \(B\), with constant probability of verified factorization. Failed bounded attempts permit an independent restart. Comparing this completion cost with (1) records the price of leaving out the lower levels. [Two-list annihilator search and verification](certifying-short-relations-between-two-native-pilot-scales.md#two-lists-of-powers)

A different pair of bounded scores uses only uniform integers and gcd tests. Write \(\Delta=n-B\) and supply any integer upper bound \(1\le\overline\Delta\le n\) on \(\Delta\), for instance \(n\). Set \(\delta=\min(1/4,m/(8\overline\Delta))\) in radians and \(\lambda=2\pi n/(m\sin\delta)\). Take \(\operatorname{Pois}(\lambda)\) independent uniform residues modulo \(n\) and let \(Z\) count the nonunits. Poisson thinning gives
\[
 \mathbb E\,[e(n/m)\exp(-i\delta Z)]
   = e(B/m)\exp[-(2\pi\Delta/m)\tan(\delta/2)] .
\]
The amplitude is bounded below by an absolute positive constant. Either component of this unit-modulus score can be read as a signed bit by a final randomized rounding. The cost is \(O((1+n/m+n\overline\Delta/m^2)\operatorname{poly}(L))\). For an exact bit implementation split the parameter among \(O(1+n/m+n\overline\Delta/m^2)\) independent Poisson draws of means at most one, using a public integer upper bound on \(\lambda\). For each such draw compare a uniform threshold against its cumulative probabilities from the exponential series. The required precision and the count have summable tails, uniformly for these small means. The terminal trigonometric coin can likewise be compared lazily. This construction supplies fresh phase readings. The shared-clock sampling statement in (1) supplies the full residue on each requested draw.
