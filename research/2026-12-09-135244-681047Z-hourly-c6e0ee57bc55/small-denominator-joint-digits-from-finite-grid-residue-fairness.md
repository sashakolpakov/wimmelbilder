# Small-denominator joint digits from finite-grid residue fairness

Let \(n=pq\) be an unknown product of two distinct odd primes, \(L=\lceil\log_2(2n)\rceil\), and \(u\bmod n\) a written unit. At conic low \((u,0)\), the normalized same-low equality-power law has normal digit \(i\) with weights \(|F_n(u+ni)|^{2m}\), and independent uniform tangent \(t\bmod n\), where \(F_n(U)=\sum_{z^2=1\ (n^2)}e_{n^2}(Uz)\). The power \(m\ge1\) is binary. The low is fixed; there is no global equality reweighting.

Supply \(2\le a\le n\), \((a,n)=1\), \(1\le B\le n\), and \(b\ge\lceil\log_2(8a)\rceil\), with
\[
                    m\ge b+6,\qquad n\ge3a^2m(b+6).                 \tag{1}
\]
Writing \(v=a^{-1}\bmod n\), an exact joint sampler returns
\[
                        (A=[2vi+t]_n,\operatorname{bin}_B(t))         \tag{2}
\]
for bins with endpoints \(\lfloor rn/B\rfloor\), at expected bit cost
\[
 \left[1+\min\left\{K,\sqrt B+BK/\sqrt m+aK2^{-b}\right\}\right]
                       \operatorname{poly}(a,b,L,\log(2m)).          \tag{3}
\]
Here \(1\le K\le n^{1/4}\) is a public acquired full-factorization upper bound, with polynomial bit factors suppressed; \(K=n^{1/4}\) is unconditional. Numerical \(a,b\), not just their bit lengths, are charged. The original \(n\) may be factored on every branch. Outside (1), only the full-factorization fallback is asserted.

For \(a=2\), this is the undoubled record. A choice \(b\ge\lceil\log_2K\rceil+\lceil\log_2a\rceil+10\) makes the last term negligible. Subject to (1), powers of order \(n/(a^2(b+6))\) give cost
\[
 [1+\sqrt B+BaK\sqrt{b+6}/\sqrt n]\operatorname{poly}(a,b,L).         \tag{4}
\]
This extends an actual joint sampler, not two separate marginals. It uses [the intermediate undoubled source](undoubled-coarse-digits-at-intermediate-equality-powers.md), [the doubled warm source](warm-coarse-joint-digits-from-prime-bands.md), and [finite-grid residue fairness](finite-grid-residue-fairness-of-powered-cosine-windows.md). The residue-summation and finite-grid estimates were independently checked in the companion threads.

## The integer residue of the canonical lift

For \(D\in\{p,q\}\), put \(P=n/D\), \(r_D=[2P^{-2}u]_{\mathrm{signed},D}\). Independent centered variables \(x_D\) have weights
\[
 [\cos(\pi(x_D+r_D/D)/D)/\cos(\pi r_D/D^2)]^{2m},\quad |x_D|\le(D-1)/2.
                                                                    \tag{5}
\]
Define ordinary integers
\[
 H=\sum_D P^2(r_D+D x_D),\quad G=(H-2u)/n=G_0+\sum_D P x_D,
 \quad G_0=(\sum_D P^2r_D-2u)/n.                                    \tag{6}
\]
Integrality follows by CRT, and \(G\equiv2i\pmod n\). For \(\gamma=[G]_a\) and \(k_\gamma=[-n^{-1}\gamma]_a\),
\[
                           2vi\equiv(G+n k_\gamma)/a\pmod n.        \tag{7}
\]
The numerator is divisible by \(a\) as an ordinary integer. The residue selects one of \(a\) canonical possibilities; no modular inverse is applied to an uncertain real interval.

Every coefficient \(P\) is a unit modulo \(a\), and at least one unknown factor has \(D^2\ge n\). Conditions (1) give that local \(x_D\bmod a\) total variation distance at most \(2^{-b}\) from uniform. Unit multiplication, the unknown constant shift \(G_0\), and convolution with the other independent residue cannot increase it. Hence
\[
                            \operatorname{TV}(\gamma,U_a)\le2^{-b}. \tag{8}
\]
No independence of this residue from the real displacement is asserted. Finding either prime finishes the factorization; while factors remain hidden, (8) stays valid.

## Certify every residue's bin

Draw uniform \(A\bmod n\), independent of the normal word, and retain this same \(A\) on every branch. The prime-band method either finds a factor, ending the hidden-factor part, or excludes both factors through a threshold \(T\). Until discovery it gives
\[
 R_T=CnL/T+CnL^{3/2}/\sqrt m,\qquad
                    \Pr\{|G+2u/n|>R_T\}\le2^{-24L}.                 \tag{9}
\]
For all \(\gamma\in\{0,\ldots,a-1\}\), test the circular interval centered at
\[
                         A+2u/(an)-n k_\gamma/a                    \tag{10}
\]
with radius \(R_T/a\). Stop only if every such interval lies in one bin \(b_\gamma\). Closed endpoint intersections count as ambiguous. The residue has not yet been sampled. Thus (9) applies to the true joint residue and displacement, without a conditional independence claim.

The union over \(a\) possible residues cancels the radius's factor \(1/a\). At any threshold the probability of ambiguity is at most
\[
             \min(1,CBL/T+CBL^{3/2}/\sqrt m+CaB/n).                 \tag{11}
\]
No local normal coordinate has been sampled while factors are hidden. As in the warm source, prime bands cost \(\sqrt T\operatorname{poly}(L)\). Stop at \(T\asymp\min(K^2,\sqrt n)\), invoking full factorization if still ambiguous. Summing the unconditional ambiguity bounds gives
\[
             [1+\min\{K,\sqrt B+BK/\sqrt m\}]
                               \operatorname{poly}(a,L,\log(2m)).  \tag{12}
\]
The lattice endpoint contribution is at most \(CaBK/n\), absorbed here because \(B\le n\) and \(K\le n^{1/4}\) imply \(BK/n\le\sqrt B\). Reaching a later stage is contained in the prior ambiguous event; uniformity is never conditioned on an adaptive stopping decision. If a factor is found, sample the true normal law and output with the retained \(A\).

## Exact residue selection and conditional correction

Put \(\varepsilon=2^{-b}\). By (8), every class has probability at least \(1/a-\varepsilon\ge1/(2a)\), and every cumulative probability differs from its uniform counterpart by at most \(\varepsilon\). After all bin certificates succeed, draw a fresh uniform binary real \(V\). Outside the union of \(\varepsilon\)-neighborhoods of \(1/a,\ldots,(a-1)/a\), the exact residue is \(\gamma=\lfloor aV\rfloor\). The ambiguous set has measure at most \(2a\varepsilon\).

Only on that set acquire the full factors and numerically refine the actual residue CDF until \(V\)'s location is determined. With factors supplied, use the finite cosine summation lemma from the intermediate undoubled source on each progression \(x_D\equiv r\pmod a\). Its Chebyshev approximation and Faulhaber sums apply to arbitrary integer progressions, with the same polynomial guard cost. Normalize the \(a\) entries, multiply their indices by the known units \(P\), cyclically convolve the two vectors, then translate by \(G_0\). This costs \(\operatorname{poly}(a,s,L,\log(2m))\) for CDF error \(2^{-s}\), without a table of the \(D\) sites. Refinement on the ambiguous set needs initial precision \(O(b+\log a)\), followed by a geometrically decaying unresolved measure. Its expected bit overhead is polynomial in the parameters of (3).

After selecting a residue on the factored branch, draw independent locals until their residue matches, taking at most \(2a\) expected draws. Return the actual bin with the same \(A\). The conditional draw is independent of \(V\) once its residue is fixed. The extra expected factoring work is at most \(2a2^{-b}K\).

On an unambiguous residue branch, (9) gives conditional failure probability
\[
 q_\gamma=\Pr\{\operatorname{bin}(t)\ne b_\gamma\mid\gamma\}
                                      \le2a\,2^{-24L}.               \tag{13}
\]
Use the warm source's exact point-mass correction with \(\delta=2^{-20L}\). Because \(a\le n<2^L\), (13) is at most \(\delta/2\). The rare \(\delta\) branch factors, runs the fixed-margin linear Bernoulli factory for \(q_\gamma/\delta\), and on success samples the conditional-residue law until the bin differs. Conditional input draws cost at most \(2a\) mean local draws. The factory's inverse-\(\delta\) cost and the final inverse-\(q_\gamma\) rejection are paid by their respective entry probabilities. This restores the true conditional output exactly with polynomial expected overhead. It does not replace the displacement by an independent residue or treat a signed CDF perturbation as a rare-event factory.

Together these branches prove (3). All numerical local labels are retained on factored branches; none are removed by a synchronized-label assumption.

## Output comparison and the remaining temperature range

A public surrogate draws independent uniform \(A\bmod n\) and \(\Gamma\bmod a\), and bins the real circular point in (10) for \(\Gamma\). Couple \(\Gamma\) to the true residue using (8). The displacement has \(\mathbb E|x_D|\le C(1+D/\sqrt m)\), by the same shifted Gaussian bounds. Averaging bin crossings only over the independent \(A\) gives
\[
 \operatorname{TV}(\text{true record},\text{public record})
 \le 2^{-b}+\frac{CB}{a}(1/p+1/q+1/\sqrt m)+CB/n.                    \tag{14}
\]
This coupling preserves the true residue-displacement dependence. On balanced inputs, at powers \(m\asymp n/(a^2(b+6))\), the bound is
\[
                        2^{-b}+O(B\sqrt{b+6}/\sqrt n+B/n).          \tag{15}
\]
Uniformity in the written low permits the usual sum of these bounds for fresh adaptive calls, including input-dependent unit lows and allowed denominators. Parameters may be increased to make the displayed \(2^{-b}\) error small for the stated number of calls, while continuing to respect (1).

The finite-grid boundary term matters: the certificate uses both \(m\ge b+6\) and \(n/(a^2m)\ge3(b+6)\). It does not extend to \(m\asymp n/a^2\), still less to the cold modal regime, at the same precision. Neither (14) nor (15) is a lower bound on arbitrary factoring algorithms; these are comparisons for the specified output experiment. The result supplies a genuine interval of exact joint acquisitions, with their numerical denominator, bin count, precision and rare-factor expenses paid. It leaves the critical-temperature residue bias and cold canonical residue selection unresolved.
