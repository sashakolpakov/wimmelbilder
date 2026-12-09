# Warm coarse joint digits from prime bands

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and prescribe a unit \(u\bmod n\). Set
\[
 F_n(a)=\sum_{z^2=1\ (n^2)}e_{n^2}(az),\qquad
 \pi_{u,m}(j)=
 \frac{|F_n(u+nj)|^{2m}}{\sum_{v\bmod n}|F_n(u+nv)|^{2m}},
 \quad j\bmod n,
\]
where \(m\ge1\) is supplied in binary. Draw \(j\) with law \(\pi_{u,m}\) and an independent uniform \(t\bmod n\). For \(1\le B\le n\), use the \(B\) bins with endpoints \(\lfloor bn/B\rfloor\). There is an exact sampler returning
\[
                         A=[2j+t]_n,\qquad \operatorname{bin}_B(t)
 \tag{1}
\]
with expected work
\[
 \left[1+\min\left(n^{1/4},\sqrt B+
                       \frac{Bn^{1/4}}{\sqrt m}\right)\right]
                       \operatorname{poly}(L,\log(2m)).
 \tag{2}
\]
The assertion holds for every written \(u\); it does not average over lows or input integers. The numerical dependence on \(B\) is charged. More generally, replace \(n^{1/4}\) in (2) by any public bound \(K(n)\le n^{1/4}\) for an acquired verified full factorization routine, with polynomial bit factors absorbed in the displayed polynomial. No new factoring bound is asserted.

This is a physical two-coordinate output. At the written conic low frequency \(w=(u,0)\), with \(\lambda=1\), the high pair has law \(\pi_{u,1}(j)\) times the uniform law of \(t\). Conditioning \(m\) full high pairs at that same low to be equal gives precisely \(\pi_{u,m}(j)\) times uniform \(t\). The factorization follows from the critical points \((z,0)\), \(z^2=1\bmod n\), and their opposite lifts. [Conic critical-point formula](one-complete-high-digit-of-the-conic-fourier-intensity.md) [Equality powers and their exact local sampler](equality-powers-of-centered-digits-and-physical-differences.md)

The proof combines doubled-modal prime-band localization with a Gaussian tail and an exact rare correction. The localization was developed in the joint coarse-modal discussion. The bound is polynomial in \(B,L,\log m\) whenever \(m\ge n^{1/2}\), or more generally \(m\ge K(n)^2\). It does not return the full normal word at that cost.

## Doubled normal coordinates

Write \(D=p^e\parallel n\) and \(P=n/D\). Let \(r_D\) be the least signed residue of \(2P^{-2}u\bmod D\). There is a centered coordinate \(x_D\bmod D\) such that
\[
 2P^{-2}(u+nj)\equiv r_D+D x_D\pmod {D^2},\qquad
 \Pr(x_D=x)\ \propto\
          \cos^{2m}\!\left(\pi(x+r_D/D)/D\right).
 \tag{3}
\]
The \(x_D\) are independent over the whole prime powers. With \(D\) known, the shifted-cosine envelope in the equality-powers source gives an exact draw in expected \(\operatorname{poly}(L,\log m)\) work, including all binomial aliases.

Define the ordinary integer sum
\[
                        H=\sum_{D\parallel n}P^2(r_D+D x_D).
 \tag{4}
\]
Then \(2(u+nj)\equiv H\bmod n^2\), so
\[
                         t=A-(H-2u)/n\pmod n.
 \tag{5}
\]
The quotient in (5) is integral. It is not necessary that \(H\) be a canonical residue. Working with the doubled normal avoids an uncontrolled half-period choice from dividing a modular representative by two.

The change \((j,t)\mapsto(j,A)\) preserves the product law: \(A\) is uniform and independent of \(j\). Draw \(A\) first. As the algorithm reveals prime factors, sample their actual \(x_D\)'s from (3), independently of \(A\) and the still unrevealed coordinates. This ordering retains the desired law.

## A Gaussian tail uniform in the shift

For the unnormalized local weight \(w_D(x)\), the known envelope proves
\[
 \frac{w_D(x)}{w_D(0)}
       \le \exp[-\pi^2m(x^2-|x|)/D^2],\qquad
 \sum_x\frac{w_D(x)}{w_D(0)}
                    \ge c\max(1,D/\sqrt m).
 \tag{6}
\]
For \(|x|\ge2\), \(x^2-|x|\ge x^2/2\). Summing the Gaussian tail and dividing by the second bound gives, for a sufficiently large absolute \(C_0\),
\[
 \Pr\{|x_D|>2+C_0D\sqrt{L/m}\}\le 2^{-24L}/L.
 \tag{7}
\]
The event is empty if its cutoff exceeds the signed grid. The bound is uniform as \(r_D/D\) approaches either half endpoint; the additive two is needed there.

After revealing every prime divisor through \(T\), all unrevealed whole powers satisfy \(D>T\). Let \(H_{\rm known}\) be the sum of actual sampled contributions in (4) at revealed powers. Since \(\omega(n)\le L\), (7) implies
\[
 \Pr\left\{\left|\frac{H-H_{\rm known}}n\right|>
       C_1nL/T+C_1nL^{3/2}/\sqrt m\right\}\le2^{-24L}.
 \tag{8}
\]
This holds conditional on \(A\) and all revealed samples. The unrevealed coordinates still have their independent original laws. It bounds an ordinary real sum before reduction modulo \(n\).

Use a rational upper bound \(\mathcal R_T\) within a constant factor of the radius in (8), computed by integer square comparisons. If the circle interval of that radius about
\[
                          A-(H_{\rm known}-2u)/n
 \tag{9}
\]
lies strictly inside one bin \(b_0\), that bin has conditional mass at least \(1-2^{-24L}\). If the radius is at least a half-period, make no certification. Endpoints and period wraps are retained.

## An exact rare-tail correction

The following general procedure converts a certified likely output into an exact one. Suppose the true failure probability of an output \(b_0\) is \(q\le\delta/2\), where \(\delta>0\) is known and dyadic. After a one-time computation of cost \(K\), suppose one true draw has expected cost \(C\).

Return \(b_0\) with probability \(1-\delta\). On the remaining branch perform the computation and simulate a coin of mean \(q/\delta\). Its input \(q\)-coins are independent true draws tested for inequality to \(b_0\). If it returns zero, return \(b_0\). If it returns one, draw repeatedly until a nonreference output occurs, and return that output. Its unconditional nonreference mass is exactly \(q\), with the true conditional distribution.

Huber's linear Bernoulli factory uses at most \(19/\delta\) expected input flips when \(q/\delta\le1/2\). Its rational-parameter algorithm has a geometric stage tail faster than \(2^{-j}\); conditional coin work at stage \(j\) is \(O(2^j/\delta)\), and parameter bit lengths are polynomial in \(j+\log(1/\delta)\). Geometric draws and known-parameter coins admit lazy exact implementations. Consequently the same bound, with a polynomial factor in \(\log(1/\delta)\), prices bit operations as well. [Huber, Theorem 1, Section 2.2 algorithm and Section 3 stage bounds](https://arxiv.org/pdf/1308.1562)

The outer branch pays the amplification: \(\delta\cdot O(1/\delta)\) is constant. The final rejection costs \(C/q\) when reached, but its unconditional entry probability is \(q\). It therefore costs \(O(C)\) in expectation too. If \(q=0\), this stage is entered with probability zero. The one-time computation contributes \(\delta K\). There is no numerical evaluation or positive lower bound for \(q\).

For a certified bin in (9), use \(\delta=2^{-20L}\). On that rare branch factor the remaining cofactor. Keeping \(A\) and all already sampled coordinates fixed, fresh draws of the unrevealed coordinates from (3) provide exact conditional \(q\)-coins and exact true bins. Thus every certificate can be completed to an exact output with polynomial expected additional work. The factorization cost on this branch is negligible. The Gaussian tail has not been discarded.

## Prime ranges and the work bound

Use thresholds \(T=2,4,8,\ldots\). Pollard--Strassen factorial search finds every prime divisor through \(T\), with its whole exponent, in \(\sqrt T\,\operatorname{poly}(L)\) work. Remove discovered powers and recognize a prime remaining cofactor directly. The [prime-size source](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges) gives the explicit search and its work, including composite product-tree gcds.

At a fixed threshold, imagine all local coordinates that would have been revealed by that threshold sampled in advance. Their values are independent of uniform \(A\). The chance that (9) is within \(\mathcal R_T\) of any of the \(B\) boundaries is therefore at most
\[
 \min\left(1,C_2BL/T+
                  C_2BL^{3/2}/\sqrt m+C_2B/n\right).
 \tag{10}
\]
The last term counts integer rounding at the boundaries. Reaching the next range implies this boundary event. Thus (10) prices an adaptive execution without incorrectly conditioning uniformity after its stopping decision.

Stop the ranges at a constant multiple of \(\min(K(n)^2,\sqrt n)\). If no bin has certified, factor and draw the remaining coordinates. At threshold \(\sqrt n\) the factorial search itself completes the factorization. The factorization-supplied local sampler then gives the exact output. For earlier thresholds \(T\le\sqrt n\), the \(B/n\) term is bounded by \(B/T\).

The dyadic cost sum has bounds
\[
 \sum_T\sqrt T\,\min(1,C_3BL/T)\ll\sqrt{BL},\qquad
 \sum_{T\le K(n)^2}\sqrt T\,BL^{3/2}/\sqrt m
                         \ll BK(n)L^{3/2}/\sqrt m .
 \tag{11}
\]
At a cutoff \(T\asymp K(n)^2\), (10) times the final cost \(K(n)\) adds
\[
                       O(BL/K(n)+BK(n)L^{3/2}/\sqrt m).
 \tag{12}
\]
For \(B\le K(n)^2\), the first term in (12) is at most \(\sqrt B\,L\). For larger \(B\), factor at the outset instead. Sampling at most \(L\) revealed coordinates and implementing the exact corrections costs only a bit polynomial. Factoring at the outset is always an alternative of cost \(K(n)\operatorname{poly}(L,\log m)\). Taking the better public option proves (2) and its \(K(n)\) version.

The expectation is over the actual uniform \(A\), revealed local samples and rare corrections, for each fixed \(n,u,m\). It is not an average over integer inputs. The output retains the whole first digit and a coarse second digit from the same powered word. The invoice does not allow choosing \(A\), refining its accompanying bin for free, removing the numerical \(B\), or replacing \(2j+t\) by an undoubled sum. At small \(B\), the returned record can agree with a public approximation on most draws while an infrequent path performs full factoring. No all-input factor visibility at the required budget follows merely from this source.
