# Exact cold all-low replica triples from the largest prime power

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(b\ge1\) a binary integer, and \(m=256n^2(L+b)\). Supply the largest whole prime power \(D\parallel n\), leaving \(N=n/D\) unfactored. In the all-low law on \(u,J_1,J_2\bmod n\) the weights are \(\lvert F_n(u+nJ_1)F_n(u+nJ_2)\rvert^{2m}\), where \(F_n(t)=\sum_{\sigma^2=1\bmod n^2}\exp(2\pi i\sigma t/n^2)\). Put \(W=2(J_1-J_2)\bmod n\).

**Given \(n,D,b\), the full triple can be sampled exactly in expected bit time polynomial in \(L,\log(2b)\)** for the ordinary law, the law conditioned on \(W\ne0\), and the law tilted by \(\ell(W)=|1-\exp(2\pi i W/n)|^2\). The largest-component promise is part of the input. Its prime base can be recovered by perfect-power and primality tests on \(D\). The final section explains why outputting just \(u\) has a different consequence if only unit lows are allowed.

## Concentration of the residual triples

For each whole power \(d\parallel n\), put \(P_d=n/d\) and use centered coordinates
\[
 r_d=[2P_d^{-2}u]_d,\qquad
 r_d+dx_{d,i}\equiv 2P_d^{-2}(u+nJ_i)\pmod{d^2}.
\]
Write \(x,y\) for the two digits at a component. Before a tilt the local triples are independent with raw weight \(w_d(r,x)w_d(r,y)\), where \(w_d(r,x)=\cos^{2m}(\pi(r+dx)/d^2)\). Also \(W=\sum_d P_d(x_{d,1}-x_{d,2})\bmod n\). For the all-low law every row is allowed. The unit-low law retains \(p\nmid r\) at \(d=p^e\). [Replica coordinates and local normalization](heavy-cofactors-in-globally-normalized-same-low-replicas.md#exact-factorization-of-the-globally-tilted-law)

For either of the two changed laws and either low convention, the previous largest-component estimate gives
\[
 \Pr(\exists\,d\mid N,\ d\parallel n:\ x_{d,1}\ne x_{d,2})
 \ \le L n^5 e^{-2m n^{-3/2}}.                                    \tag{1}
\]
The estimate compares the largest distinct-digit weight at each component with the corresponding weight at \(D\). In particular it applies when \(D\) and a smaller whole power are close. Given that no residual digits disagree, all residual triples are independent diagonal triples with their ordinary weights restricted to \(x=y\). The disagreement condition or harmonic weight then depends only on the \(D\)-component and becomes respectively \({\bf1}_{x\ne y}\) or \(|1-\exp(2\pi i(x-y)/D)|^2\). [Largest-component gap and normalized probability bound](two-point-concentration-of-cold-normalized-replica-lags.md#separating-the-largest-component)

Let \(A\) mean that every residual triple equals \((0,0,0)\). For every \(d\parallel N\) one has \(d<D\), hence \(d^2\le n\). The centered integer \(z=r+dx\) is in \([-(d^2-1)/2,(d^2-1)/2]\) and is zero only at \(r=x=0\). In the all-low law \(w_d(r,x)\le\exp(-\pi^2m z^2/d^4)\). The ordinary local normalizer is at least one from the origin. Its probability of a nonzero triple is at most \(d^3e^{-\pi^2m/d^4}\). In the diagonal law the same argument gives at most \(d^2e^{-2\pi^2m/d^4}\). A union bound in the ordinary case, and (1) followed by the diagonal bound in the two changed cases, give in all three
\[
 q=\Pr(A^{\rm c})\ \le\ L n^5 e^{-2m n^{-3/2}}
                     +L n^3 e^{-\pi^2m/n^2}
                \ <\ 2^{-8L-b}.                                      \tag{2}
\]
Indeed \(Ln^5\le 2^{6L}\) and the two negative exponents have magnitude at least \(256(L+b)\). When \(N=1\), \(A^{\rm c}\) is empty.

## Drawing and correcting the dominant sector

Conditional on \(A\), draw the corresponding ordinary, off-diagonal or harmonic triple at the supplied \(D\). Each such local draw has an exact sampler of expected cost polynomial in \(\log D,\log(2m)\), including when the marked weight is extremely small. [Local row proposals and acceptance estimates](conditional-and-harmonic-tilts-of-global-replica-lags.md#proposing-two-digit-positions)

To recover canonical global coordinates, take \(u\in[0,n)\) satisfying \(2u\equiv N^2 r_D\bmod D\) and \(u=0\bmod N\). For digit \(x_{D,i}\) put \(H_i=N^2(r_D+D x_{D,i})\). This integer vanishes modulo \(N^2\) and specifies \(2(u+nJ_i)\) modulo \(D^2\). Since \(H_i=2u\bmod n\), return \(J_i=2^{-1}((H_i-2u)/n)\bmod n\). These equations implement all the residual zero constraints without their individual factors. They apply equally to negative values of \(H_i\).

Open a gate with probability \(\delta=2^{-6L}\). If closed, output a draw conditional on \(A\). On opening, factor \(N\) and enumerate the \(n^3\) global triples via the product of their local coordinate ranges, recording their requested weights and whether \(A\) holds. Compute a coin of probability \(q/\delta\). If it accepts, draw from the positive weights on \(A^{\rm c}\); otherwise draw conditional on \(A\). By (2) this is a valid coin and the probability of using the complementary law is exactly \(q\). An empty complementary list gives \(q=0\). For \(N=1\) use the local sampler directly.

Here are precision details for the enumeration. Each local cosine on the centered grid is positive and lies at distance at least \(\pi/(2d^2)\) in angle from a zero. The resulting lower bound on the cosine gives a \(j\)-bit absolute approximation to its logarithm in time polynomial in \(j,\log d\). Multiply by \(2m\) with \(\lceil\log_2(2m)\rceil\) guard bits. The positive harmonic weight is at least \(16/n^2\), and its zeros and the forbidden off-diagonal outcomes are recognized exactly by the residue \(W\). Thus the log of any positive requested weight is computable to absolute error \(2^{-j}\) in polynomial time in \(j,L,\log(2m)\). Its integer part needs only \(O(\log(2m)+\log(2L))\) bits.

For the full list, approximate the largest log weight within one and subtract a common integer within two of it before exponentiating. The resulting sum is between \(e^{-2}\) and \(e^2n^3\). Sum these same scaled weights over \(A^{\rm c}\) for the numerator of \(q\). Approximating terms to \(j+O(L)\) bits gives an enclosure of width \(2^{-j}\) for \(q/\delta\), absorbing both population and gate factors. For a categorical draw from the positive complementary list, use a fresh log shift on that list. Its scaled denominator has the same lower bound \(e^{-2}\). Exponentials below absolute tolerance can be bounded by that tolerance. Lazy uniform comparisons almost surely terminate. For at most \(n^3\) cumulative cuts the probability of requiring more than \(j+O(L)\) precision bits is \(O(2^{-j})\). Hence the enumeration and its coins have expected bit cost \(n^3\operatorname{poly}(L,\log(2m))\) conditional on the gate, including an elementary factor search on \(N\). The gate pays this cost. Since \(\log(2m)=O(L+\log(2b))\), both the sampler and the exact correction use only the written length of \(b\) in their expected polynomial bound.

## Unit-low signs and the information in a returned low

For the unit-low convention the modal ordinary triples at a residual \(d\) are \((1,0,0)\) and \((-1,0,0)\). In every other unit triple at least one of the two centered integers \(z=r+dx_i\) has \(|z|\ge2\): the residues \(1\) and \(-1\) are distinct modulo \(d\). Relative to the weight of a modal triple, such a term is at most \(e^{-3\pi^2m/d^4}\), by integrating \(\tan v\ge v\) in the log-cosine ratio. The corresponding relative bound on the diagonal is \(e^{-6\pi^2m/d^4}\). Both bounds are smaller than those used in (2). Using (1) when the law is changed, the chance that any residual triple is nonmodal is therefore below \(2^{-8L-b}\) for all three laws.

On the joint modal event the residual row signs are independent fair choices. Each sign combination has the same weight, and every residual difference vanishes. For exact sampling of \(W\) alone the same rare correction as above works from \(D\): on the modal event its law is \(N(x_{D,1}-x_{D,2})\bmod n\) from the corresponding unit-low local sampler. The signs do affect the physical low. Given two independent returned unit lows \(u_1,u_2\), at each \(d\parallel N\) their ratio is a fair sign conditional on both modal events; the identical factor \(P_d^2/2\) in their two low coordinates cancels. With \(h=\omega(N)\ge2\), the gcd of \(u_1-u_2\) with \(N\) gives a proper divisor with probability at least \((1-2^{-8L-b})^2(1-2^{1-h})\).

Consequently an efficient sampler that returns even the original unit low from any one of the three laws given just the largest component would factor arbitrary integers with polynomial expected overhead. Strip \(2,3\), handle primes and prime powers directly, and pad the remaining \(N\) by the first power \(D\) of three above \(N\). This is its known largest component, and the padded input has \(O(\log N)\) bits. Use two fresh draws with \(b=1\), verify the split and recurse. This readout uses the globally normalized row weights of the unit-low model.

The residual-triple concentration, rare correction and two-low sign readout were developed in discussion with ROOT, using the global normalization and largest-component estimates of the replica reviewers.
