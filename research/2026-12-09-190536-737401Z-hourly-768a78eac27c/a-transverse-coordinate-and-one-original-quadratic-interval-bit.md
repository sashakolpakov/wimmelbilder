# A transverse coordinate and one original quadratic interval bit

Let \(n=pq\) be the product of two distinct odd primes, whose factors are not supplied, and let \(L=\lceil\log_2(2n)\rceil\). Draw a projective line over \(\mathbb Z/n\mathbb Z\) with weight \(D=\gcd(v,n)\), and then a uniform primitive generator \((u,v)^t\) on that line. The reference line is \((1,0)^t\). Supply a unit \(c\bmod n\) and put \(Q=u^2-cv^2\bmod n\).

There is an exact sampler, in polynomial expected bit work, of
\[
       \left(u,\ \mathbf1_{[AQ+B]_n\in I}\right),                 \tag{1}
\]
where \(A,B\) and the cyclic interval \(I\) may be supplied after the entire first coordinate \(u\) has been returned. The bound is uniform in the interval, including a singleton or a true probability zero. This is a bit of the **original** quadratic value, with no extra square mask. It does not supply the value \(Q\), or successive consistent bits of one unreturned \(Q\).

The critical line and transverse-coordinate law are the ones in [linear observations of a critical two-reference line](linear-observations-of-critical-two-reference-ideal-depths.md). The separate full quadratic and masked-coordinate samplers do not imply (1); its new step is an interval-bit contractor for a quadratic image on an unknown proper CRT progression. The rare-work convention is essential: a particular execution can find the factors and take numerical work, while the mean work of the exact observation is polynomial.

## 1. The conditional slope law

At a prime \(\ell\mid n\), the reference point has weight \(\ell\), and the other \(\ell\) projective points have weight one. Thus \(\Pr(u=0\bmod\ell)=1/(2\ell)\). Conditional on a nonzero value of \(u\), the slope \(T=v/u\) has probabilities
\[
 \Pr(T=0)=\frac{\ell}{2\ell-1},\qquad
 \Pr(T=t)=\frac1{2\ell-1}\quad(t\ne0).                         \tag{2}
\]
Conditional on \(u=0\), the second coordinate is uniform among units. The two local conditional laws remain independent by CRT.

First draw the exact transverse scalar \(u\) by the cited polynomial-expected sampler. If \(1<\gcd(u,n)<n\), the factors are known and the full conditional generator is easy to sample. If \(u=0\bmod n\), draw \(v\) uniformly among units and evaluate the bit directly. Only \(\gcd(u,n)=1\) needs further work. Likewise a proper gcd of \(A\) with \(n\) reveals the factors; \(A=0\bmod n\) is deterministic. Hence assume both \(u,A\) are units.

Put \(\eta_\ell=1/(2\ell-1)\). Equation (2) is exactly the mixture
\[
 \eta_\ell\delta_0+
 (1-\eta_\ell)\left(\tfrac12\delta_0+
                    \tfrac12\operatorname{Unif}(\mathbb F_\ell^*)\right).
                                                                    \tag{3}
\]
The independent exceptional flags of probability \(\eta_\ell\le1/\ell\) are acquired by one uniform gcd ticket. Draw \(V\bmod n\), trial-factor \(\gcd(V,n)\), and retain each exposed \(\ell\) with probability \(\ell/(2\ell-1)\). Discovery at the two primes is independent. The expected trial work is polynomial, since, up to bit factors, its cost is bounded by one plus the sum of the prime bases in the gcd, whose mean is two. This includes the ticket \(V=0\). [Uniform-gcd tickets and their bit accounting](sampling-product-congruences-by-prime-size.md)

If the ticket exposes any prime, factorization of this semiprime is complete. Sample the conditional flag mixture locally, forcing zero at retained primes and using the fair mixture in (3) elsewhere, then evaluate the actual bit. If no prime is exposed, both exceptional flags are zero. The remaining fair local choices can be made without their prime labels: with probabilities \(1/4,1/4,1/2\), respectively, both slopes are zero, both are uniform units, or exactly one is zero. The first branch gives \(Q=u^2\). The second is sampled by one uniform unit \(T\bmod n\) and \(Q=u^2-cu^2T^2\). In the last branch the prime carrying the zero slope is fair between \(p\) and \(q\).

More generally, an exposed but unretained prime causes no problem: its factored branch also uses the fair local mixture. Consequently the algorithm implements the product expansion of (3), rather than identifying “not exposed” with the entire event of an unretained flag.

## 2. A supplied-factor score for the mixed branch

Fix the unit values \(u,A,c\), the offset, and an interval of length \(h\); put \(s=h/n\). Let \(F\) be the probability of the bit in the fair mixed branch. If the factors are supplied, a direct \(F\)-coin costs polynomial expected bit work: choose the atomic prime fairly, put \(T=0\) there, draw a uniform unit at the other prime, combine by CRT and evaluate the interval.

There is also a supplied-factor real score \(S\) satisfying
\[
       \mathbb E S=F-s,\qquad
       |S|\le \frac{4L}{\sqrt{\min(p,q)}}.                       \tag{4}
\]
One score, including its evaluation to \(b\) absolute fractional bits, costs polynomial in \(L+b\). No interval-counting oracle is used.

For example, take the zero slope at \(p\) and the unit slope at \(q\). The affine quadratic output lies in the known coset \(r+p\mathbb Z\bmod n\), where \(r=[Au^2+B]_p\). Intersect a consecutive integer lift of \(I\) with this coset. The resulting indices form a consecutive interval \(K\) modulo \(q\), of length \(k\), and
\[
               |k/q-h/n|\le1/q.                               \tag{5}
\]
The random index has the form \(\alpha+\beta t^2\bmod q\), with \(\beta\) a unit and \(t\) uniform among nonzero residues. Its positive Fourier coefficient at \(w\ne0\bmod q\) is
\[
 H_q(w)=\frac{e_q(w\alpha)}{q-1}
       \left(\chi_q(w\beta)\tau_q-1\right),\qquad
 |\tau_q|=\sqrt q,\qquad |H_q(w)|\le3/\sqrt q.                  \tag{6}
\]
Here \(\tau_q=\sqrt q\) for \(q=1\bmod4\), and \(i\sqrt q\) for \(q=3\bmod4\). These are the complete quadratic Gauss sums. Their evaluation uses the known prime, not a scan of its residues. [Primitive quadratic Gauss transforms](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf)

Let \(l=\lceil\log_2q\rceil\). Choose \(j\) uniformly in \(0,\ldots,l-1\), an integer \(m\) uniformly in \([2^j,2^{j+1})\), and a fair sign. Set \(w=\pm m\), returning zero for the Fourier part when \(m>(q-1)/2\). Otherwise its real value is
\[
 \frac{2l\,2^j}{q}
       \Re\left(H_q(w)\sum_{x\in K}e_q(-wx)\right).              \tag{7}
\]
Add the deterministic correction \(k/q-s\). Every nonzero frequency is sampled with its exact inverse weight, so Fourier inversion proves the required expectation. The geometric sum has magnitude at most \(q/(2m)\), and (6) bounds (7) by \(3l/\sqrt q\). Equation (5) proves (4). Choose the orientation fairly to obtain the mixed score.

The geometric denominator in (7) has magnitude at least \(4/q\). Square roots and trigonometric functions of rational turns therefore need only \(O(L)\) additional guard bits. Requested absolute score accuracy and any later division by a public strip width require only their written bit lengths. This is the same dyadic-frequency device used for [interval observations of character-product laws](interval-observations-of-products-of-quadratic-character-laws.md), here applied to the actual conditional quadratic progression.

## 3. Nested strips acquire the bit without a prime scale

The factors need not be found before using (4). For a positive integer \(R\), all prime factors up to \(R\) can be found deterministically in
\[
                         \sqrt R\,\operatorname{poly}(L)       \tag{8}
\]
bit work. The factorial block, subproduct and remainder-tree procedure uses monic division modulo \(n\), and scans a nonunit block to recover a prime; no division by an unknown unit is required. [The explicit Pollard–Strassen range search](sampling-product-congruences-by-prime-size.md)

Set
\[
 R_0=(256L)^2,\quad R_j=4^jR_0,\quad
 g_j=\frac{8L}{\sqrt{R_j}}=2^{-j}/32.                           \tag{9}
\]
All these strip parameters are rational. Stop the schedule at the first \(J\) with \(R_J\ge\lfloor\sqrt n\rfloor\), using search limit \(\lfloor\sqrt n\rfloor\) when it is smaller. If already \(R_0\ge\lfloor\sqrt n\rfloor\), complete factorization costs polynomial in \(L\), and draw the direct \(F\)-coin. Otherwise search through \(R_0\) at the outset. A discovered prime again permits a direct \(F\)-coin.

After an unsuccessful search through \(R_j\), both primes exceed \(R_j\), and (4) proves
\[
                         |F-s|\le g_j.                         \tag{10}
\]
Define nested intervals
\[
 B_j=[a_j,b_j]=[\max(0,s-2g_j),\ \min(1,s+2g_j)].
\]
Draw one uniform real \(U\in[0,1]\) using random bits. If \(U\notin B_0\), return one when \(U<s\), and zero otherwise. If \(U\in B_0\), search through \(R_1\). If no prime is found, narrow to \(B_1\), using the same \(U\), and again decide outside it by comparison with \(s\). Continue in this way.

At the first successful search, say through \(R_j\), the previous search certified (10) for \(g=g_{j-1}\). Conditional on reaching this search, \(U\) is uniform on \(B_{j-1}=[a,b]\). Discard its unread bits. The required residual success probability is exactly
\[
                            \frac{F-a}{b-a}.                   \tag{11}
\]
The following operations produce that coin without computing \(F\).

* If \(B_{j-1}\) is not clipped, \(a=s-2g,\ b=s+2g\). Take the score (4), now that the factors are known, and flip a coin with probability
  \[
                              \tfrac12+S/(4g).
  \]
  Because both primes exceed \(R_{j-1}\), this is in \([1/4,3/4]\), and its mean is (11).
* If the lower endpoint is clipped, \(a=0,\ b=s+2g\). Here \(s<2g\), \(b\le4g<1\), and
  \[
                  F/b\le(s+g)/(s+2g)\le3/4.
  \]
  Use a fixed-gap linear Bernoulli factory of scale \(1/b\) on independent direct \(F\)-coins. Its expected number of input coins is \(O(1/b)\). This includes \(F=0\).
* If the upper endpoint is clipped, apply the preceding construction to \(1-F\), with width \(1-a\), and complement its answer.

Both endpoints cannot be clipped since \(g\le1/32\). Endpoint equalities can be assigned to either adjacent case; they have no effect on the law. The empty and full intervals are answered directly. At the last scheduled search a prime must be found, so the procedure terminates almost surely.

To check exactness, at each unsuccessful search the true threshold \(F\) lies inside the smaller central interval in (10). Hence every decision outside \(B_j\) agrees with \(\mathbf1_{U<F}\). Conditional on the first successful search, (11) is exactly the still-undecided probability under that same initial uniform variable. A new coin of mean (11) completes the law; it need not reproduce an unobserved realization of \(U\). In particular, no decision that \(F\) is zero, or comparison with an unknown exact interval count, is made.

## 4. Expected bit work

The initial search is polynomial. The \(j\)-th later search is reached with probability
\[
             |B_{j-1}|\le4g_{j-1}=O(L/\sqrt{R_{j-1}}).
 \]
Since \(R_j=4R_{j-1}\), multiplying this probability by (8) gives polynomial work per level. There are \(O(L)\) levels. This accounts for all unsuccessful searches and for the numerical search on the rare successful branch.

On an interior successful strip the score and one lazy comparison cost polynomial in \(L\); \(1/g_{j-1}\) has only \(O(L)\) bits. On a clipped lower strip, its reach probability is exactly \(b\). Multiplying by the \(O(1/b)\) expected direct-coin count of the factory leaves polynomial unconditional work; the upper strip is identical.

For precision and auxiliary work, Huber's linear factory has expected at most \(9.5C/\epsilon\) input flips for \(Cp\le1-\epsilon\), including \(p=0\). Here \(C=1/b\) and \(\epsilon=1/4\). [Huber, *Nearly optimal Bernoulli factories for linear functions*, Theorem 1 and §2.2](https://arxiv.org/pdf/1308.1562) Its stage threshold grows geometrically, whereas the probability of passing a stage is bounded by an absolute constant strictly below one half when the fixed initial gap is \(1/4\). The changing scale remains at most a constant times \(C\). Geometric overshoots, rational parameter coins and counters have polynomial bit cost in \(L\) and the stage number; the same stage estimate bounds their total expected work by \(O(C\operatorname{poly}(L))\). Thus multiplying by the strip's reach probability pays the auxiliary work as well as the input flips.

The rational strip endpoints have \(O(L)\) bits. Comparisons with one uniform binary tape stop almost surely, with expected polynomial bit cost over the \(O(L)\) tests. A supplied-factor score is compared using successively refined absolute enclosures and a fresh tape. Its geometric precision tail pays polynomial arithmetic even at exact score zero. All data-dependent choices of the affine interval after observing \(u\) are allowed, provided their written size is charged.

The source outputs the one record (1). Repeating it with fresh conditional quadratic values is permitted. Reusing its scalar marginal or its internal bit coins as if they were a sequence of conditional prefixes of one hidden value would change the joint law. Indeed the full unmasked pair \((u,Q)\) reveals \(\gcd(Q-u^2,n)=\gcd(v^2,n)\), which splits a squarefree semiprime with constant probability. [The full joint receiver and the distinct masked source](joint-quadratic-values-and-transverse-gcds-of-critical-ideal-generators.md)

The nested-strip construction and the endpoint factory accounting were developed in discussion with ROOT. They acquire this observation in polynomial expected work; they do not constitute an all-input \(L_N[1/4,O(1)]\) factorization algorithm.
