# Collisions of two independent squared globally tilted lows

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\) for a fixed \(R>1\). The factors are hidden. Write \(L=\lceil\log_2(2n)\rceil\), \(A=n/\sqrt m\), and use a supplied positive integer \(m\) in the public range
\[
                m\ge256RnL,\qquad A\ge1000R.                      \tag{1}
\]
For each of **two independent draws**, choose \((u,J_1,J_2)\bmod n\) from the globally normalized weights \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\), with \(F_n(t)=\sum_{v^2=1\bmod n^2}\exp(2\pi i vt/n^2)\), and retain the squared low \(Y=u^2\bmod n\). Use either all lows or only unit lows on both draws. Let \(F(n)\) bound the cost of a verified factorization, for example \(n^{1/4}\operatorname{poly}(L)\). [Native single-low marginal and its known sampler](sampling-the-globally-tilted-common-low-at-binary-power.md)

* The equality bit \({\bf1}_{Y_1=Y_2}\) has an exact sampler of expected cost \(O_R(F(n)/A^3)+\operatorname{poly}_R(L)\). For all lows the same cost gives the full record which returns \(\bot\) at inequality and \(\gcd(Y_1,n)\) at equality. This record gives a verified proper divisor with its actual probability \(\Theta_R(A^{-3})\).
* For all lows, consider one public randomized bit. On inequality return zero. On equality put \(g=\gcd(Y_1,n)\) and retain with probability \(1/4,1/2,1\) according as \(g=1,\ 1<g<n,\ g=n\). This bit is exactly samplable in expected polynomial time when also \(A\ge64R\sqrt L\).
* A single fine **probability reading** of the ordinary all-low equality at \(m=\lceil256RnL\rceil\) suffices to recover \(p,q\) in polynomial time. The separation comes from the one sign at the zero square.

The two draws are independent before the readout. Since \(q/p\) is bounded, their public power satisfies \(m=\Theta_R(p^4/A^2)\). The algorithm computes \(A\) from \(n,m\) and never asks for a pair conditioned on square equality.

## The two component probabilities

For \(d=p,q\), write \(r=[2(n/d)^{-2}u]_d\) in centered representatives and
\[
 Z_d(r)=\sum_{|x|\le(d-1)/2}\cos^{2m}\!\left(\pi(r+dx)/d^2\right),
 \qquad T_j(d)=\sum_{r\bmod d} Z_d(r)^j .
\]
Under the all-low law the rows are independent across the two primes, with local probability \(Z_d(r)^2/T_2(d)\). For unit lows remove \(r=0\). The multiplier relating \(u\) to \(r\) is a unit and each \(Z_d\) is even. At a prime, equality of two squares means equal or opposite residues, with a single possibility at zero. Define
\[
 z_d=\frac{Z_d(0)^4}{T_2(d)^2},\qquad
 e_d=\frac{2(T_4(d)-Z_d(0)^4)}{T_2(d)^2}.
\]
These are the probabilities of a zero-square collision and a nonzero-square collision. For all lows the total collision probability is \((e_p+z_p)(e_q+z_q)\). The probabilities of returning \(1,p,q,n\) in the gcd record are respectively \(e_p e_q,\ z_p e_q,\ e_p z_q,\ z_p z_q\). Under unit lows the collision probability is the product of \(e_d^U=2(T_4(d)-Z_d(0)^4)/(T_2(d)-Z_d(0)^2)^2\). [Local row weights and CRT normalization](sampling-the-globally-tilted-common-low-at-binary-power.md#the-local-row-law)

Put \(H_d=d^2/\sqrt m\) and \(b_j=4^{-jm}\binom{2jm}{jm}\) for \(j=2,4\). Then \(A/R\le H_d\le RA,\ H_pH_q=A^2\), and \(\alpha_d=m/d^2\ge256L\). For \(t_j=d^2 b_j\),
\[
 |T_j(d)-t_j|\le 4t_j e^{-H_d^2/8}+n^{-100},
 \qquad |Z_d(0)^4-1|\le n^{-100}.                               \tag{2}
\]
Indeed the terms of \(Z_d(r)\) with \(x\ne0\) are each at most \(\exp(-\pi^2\alpha_d/4)\), since \(|x+r/d|\ge1/2\) and \(\log\cos v\le-v^2/2\) on the centered range. Replacing \(Z_d(r)^j\) by its central-digit contribution costs at most \(32d^2\exp(-\pi^2\alpha_d/4)\) in the sum, since \(Z_d(r)\le2\). Completing the central \(r\)-grid to all centered residues modulo \(d^2\) costs at most another \(d^2\exp(-\pi^2\alpha_d/4)\). These errors fit the stated \(n^{-100}\) bound, as does the estimate for \(Z_d(0)^4\).

The complete grid averages \(\cos^{2jm}\). Its sum is \(d^2b_j\) times one plus the sum of the nonzero binomial ratios at multiples of \(d^2\). For \(a\ge0\) the ratio \(\binom{2jm}{jm+a}/\binom{2jm}{jm}\le\exp(-a^2/(2jm))\) follows by multiplying the consecutive ratios; it is zero beyond the support. The two tails together are at most \(4e^{-H_d^2/8}\), proving (2). The elementary central bounds \(1/(2\sqrt{jm})\le b_j\le1/\sqrt{jm+1}\) follow by induction. In particular \(H_d/4\le t_j\le H_d\). All \(b_j\) admit certified additive precision in polynomial time in the requested bits and \(\log(2m)\) by binary factorial-log arithmetic. [Precision for binomial coefficients at binary powers](sampling-two-physical-lags-at-one-hidden-low.md#drawing-the-labels-without-a-numerical-m-inventory)

## A public probability interval for the gcd record

The local approximation \(v_d=2t_4/t_2^2\) has product
\[
                v_pv_q=\frac{4b_4^2}{n^2b_2^4}=v ,
\]
which is public. Each of \(e_d,\ e_d+z_d,\ e_d^U\) differs from \(v_d\) by at most \(10^4/H_d^2\). To verify the bound, (2) gives \(|T_j-t_j|<1/100\), and every denominator before squaring, including \(T_2-Z_d(0)^2\), is at least \(H_d/5\) and within two of \(t_2\). The numerators differ from \(2t_4\) by at most five. Use the derivative of the inverse square on \([H_d/5,\infty)\). Each local probability and \(v_d\) is at most \(100/H_d\). The products giving the all-low unit-square collision, all-low total collision and unit-low total collision therefore all lie within \(2\cdot10^6R/A^3\) of \(v\).

Use a single uniform threshold in \([0,1)\). In the all-low case order the possible outputs \(1,p,q,n,\bot\) on consecutive intervals of their true lengths. Below a public lower bound on \(e_pe_q\), return \(1\); above a public upper bound on the total collision, return \(\bot\). All unknown cuts lie in the displayed interval about \(v\). On entry into that interval factor \(n\) and evaluate the exact cuts until the threshold comparison resolves. The unit-low case uses just the one cut for the equality bit. The public interval can be rounded outward on a dyadic grid of mesh at most \(n^{-10}\), with an extra grid step for the error in \(v\). Its probability is \(O_R(A^{-3})\).

After factoring, each \(T_j(d)\) can be evaluated to absolute error \(2^{-t}\) in \(O_R(A\operatorname{poly}(L,t))\) bit work. Set \(G=100(t+L+1)\) and retain \(|r|\le H_d\sqrt G\), \(|x|\le1+\sqrt{G/\alpha_d}\), intersecting with the centered grids. For discarded rows every digit weight is at most \(\exp(-\pi^2r^2/H_d^2)\), since \(|x+r/d|\ge |r|/d\). On retained rows every discarded digit has weight at most \(\exp(-\pi^2G)\). There are at most \(d^5\) terms even in a fourth-power expansion, so the omission is below \(2^{-t-5}\). Evaluate retained cosine powers by binary powering with \(O(L+\log(2m))\) guard bits, then sum the row powers. The normalizer lower bounds above price the quotients. Conditional on reaching the public interval, \(t=O(L+j)\) bits suffice except with probability \(O(2^{-j})\) for the finite set of cuts, since the rounded public interval can be kept at least \(n^{-10}\) wide. Its opening probability pays the factor \(A\) in this evaluator. Finally \(z_d\asymp H_d^{-2}\) and \(e_d\asymp H_d^{-1}\) by (2). Thus the proper output probability \(z_p e_q+e_p z_q\) is \(\Theta_R(A^{-3})\). For \(A\) polynomial in \(L\), the named split thus has inverse-polynomial probability. Repetition until a verified factor costs \(O_R(F(n))+A^3\operatorname{poly}_R(L)\) with this method.

## A corrected equality bit and a fine scalar reading

In the randomized all-low bit the retention probability is the product of local factors \(1/2\) at a nonzero-square collision and \(1\) at a zero-square collision. Its mean is
\[
 \prod_{d=p,q}(e_d/2+z_d)
     =\prod_{d=p,q}\frac{T_4(d)}{T_2(d)^2}.
\]
This is also the probability of equality of the two original lows. On \(A\ge64R\sqrt L\), (2) gives relative errors at most \(n^{-90}\) in replacing \(T_j(d)\) by \(t_j\). The resulting public approximation to the mean is \(v/4\), with absolute error less than \(n^{-80}\). Use an outward dyadic bracket of width \(O(n^{-40})\) and at least \(n^{-40}\). A threshold inside this bracket triggers complete factorization and finite enumeration of the two local sums, at most \(O(n^2\operatorname{poly}(L,t))\) work at precision \(t\). The same lazy comparison gives polynomial expected work overall. This bit uses only the two squares and public arithmetic for its defining postprocessing. It returns neither operand nor a divisor.

For the **unmodified all-low equality** under the same stronger width bound, (2) instead gives absolute error at most \(n^{-80}\) in the public-coefficient formula
\[
 \Pr(Y_1=Y_2)
 =\frac{4b_4^2n^2-2b_4(p^2+q^2)+1}{b_2^4 n^4}+O(n^{-80}).       \tag{3}
\]
Indeed \(Z_d(0)^4\) contributes a single subtraction in \(2T_4(d)-Z_d(0)^4\) at each prime. Under (1) the local numerator is comparable to \(t_4\), so multiplication and division preserve the stated absolute accuracy. The absolute slope in the unknown integer \(p^2+q^2\) is \(2b_4/(b_2^4 n^4)\ge2m^{3/2}/n^4\ge 2/n^4\). A supplied reading to absolute error \(2^{-6L}\) therefore identifies this integer by rounding after inversion. Evaluate the known coefficients with \(O(L)\) guard bits, using \(m\le n^2\) and the central binomial bounds. Then obtain \(p+q=\sqrt{p^2+q^2+2n}\) and solve the integer quadratic. At \(m=\lceil256RnL\rceil\) both (1) and the stronger width condition hold for all sufficiently large inputs; the finitely many remaining sizes have a fixed trial bound. Equation (3) uses a fine reading of a probability. An exact sample of its bit is a different output.

The public product approximation, the gcd record and the fine-reading reduction were developed in discussion with ROOT.
