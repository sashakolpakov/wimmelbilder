# Undoubled coarse digits at intermediate equality powers

Let \(n=pq\) be a product of two distinct odd primes, with neither factor supplied, and put \(L=\lceil\log_2(2n)\rceil\). Supply a unit \(u\bmod n\), a binary positive integer \(m\), and \(1\le B\le n\). At the written conic low \((u,0)\), the same-low \(m\)-copy equality law has normal digit \(i\) and independent uniform tangent \(t\bmod n\), with
\[
 \Pr(i)\propto |F_n(u+ni)|^{2m},\qquad F_n(U)=\sum_{z^2=1\ (n^2)}e_{n^2}(Uz).
\]
For bins with endpoints \(\lfloor an/B\rfloor\), there is an exact sampler returning
\[
                         (A=[i+t]_n,\operatorname{bin}_B(t))          \tag{1}
\]
at expected bit cost
\[
 \left[1+\min\left\{K,\sqrt B+\frac{BK}{\sqrt m}
                         +K\sqrt{\frac mn}\right\}\right]
                       \operatorname{poly}(L,\log(2m)).              \tag{2}
\]
Here \(1\le K\le n^{1/4}\) is a public, efficiently computable upper bound for an acquired expected full-factorization routine, after polynomial bit factors are suppressed. The unconditional choice is \(K=n^{1/4}\). That routine may factor the original \(n\) whenever invoked. For this choice, \(m\asymp B\sqrt n\) gives cost \((1+\sqrt B)\operatorname{poly}(L)\), capped by full factorization. Thus a fixed-bin undoubled record at \(m\asymp\sqrt n\) is acquired in polynomial expected time. This does not supply the much colder half-bin receiver.

We use the physical reduction, prime-band method and exact rare-event correction of [Warm coarse joint digits](warm-coarse-joint-digits-from-prime-bands.md). The factor-supplied parity summation lemma below was independently derived in the companion discussion.

## The retained parity

For \(D\in\{p,q\}\), put \(P=n/D\) and
\[
 r_D=[2P^{-2}u]_{\mathrm{signed},D},\quad
 w_D(x)=\left[\frac{\cos(\pi(x+r_D/D)/D)}{\cos(\pi r_D/D^2)}\right]^{2m},
 \quad |x|\le(D-1)/2.                                                \tag{3}
\]
The independent local variables \(x_D\) have weights \(w_D\). Define ordinary integers
\[
 H=\sum_D(n/D)^2(r_D+D x_D),\qquad G=(H-2u)/n.                        \tag{4}
\]
The quotient is integral and \(G\equiv2i\pmod n\). With \(\epsilon=[H]_2=[G]_2\),
\[
                         i\equiv(G+n\epsilon)/2\pmod n,             \tag{5}
\]
whose ordinary numerator is even. Approximating \(G\) leaves two antipodal possibilities; the bit \(\epsilon\) is retained.

The sequence \(w_D\) is unimodal with maximum one. Its alternating sum has absolute value at most two, by splitting on both sides of the maximum. The shifted Gaussian normalization bound gives
\[
 Z_D\ge c\max(1,D/\sqrt m),\qquad
 |\mathbb E(-1)^{x_D}|\le C\min(1,\sqrt m/D).                         \tag{6}
\]
This uses the actual odd finite grid, including its endpoints. Since the parity of \(H\) is the sum of \(r_D+x_D\) modulo two and \(\max(p,q)\ge\sqrt n\), independence implies
\[
 |\Pr(\epsilon=0)-1/2|\le C\min(1,\sqrt{m/n}),                       \tag{7}
\]
uniformly in every written unit \(u\). Finding either prime finishes the semiprime factorization. Otherwise the public bound on the larger prime remains available, without a promise about the smaller prime.

## Fine parity sums with supplied factors

For odd \(D\), \(|\eta|<1/2\), and binary \(m\ge1\), the even and odd sums of
\[
 [\cos(\pi(x+\eta)/D)/\cos(\pi\eta/D)]^{2m},\quad |x|\le(D-1)/2       \tag{8}
\]
are computable to absolute error \(2^{-b}\) in \(\operatorname{poly}(b,\log D,\log(2m),\operatorname{bits}(\eta))\) work, as are their normalized parity probabilities.

Put \(s=b+O(\log D+1)\). The local Gaussian ratio bound makes the omitted sum outside \(|x|\le2+CD\sqrt{s/m}\) less than \(2^{-s}\). If \(m>D^2\), retain and directly sum \(O(\sqrt s+1)\) sites. Otherwise the denominator in (8) is bounded below by an absolute constant. For \(m\le C_1s\), use the entire signed interval; on a fixed Bernstein ellipse after scaling by \(D\), the entire numerator is bounded by \(\exp(O(s))\). For \(m>C_1s\), choose \(C_1\) sufficiently large and retain the central interval above. A fixed dilation lies where \(|\log\cos z|\le C_2|z|^2\), giving the same bound on a fixed scaled ellipse. Integer cutoffs use rational upper bounds and integer square comparisons.

A degree \(O(s)\) polynomial approximates the retained normalized weight to \(2^{-(b+2\log_2D+O(1))}\). Compute coefficients from real Chebyshev samples with polynomially many guard bits, including \(\log(2m)\), then sum on the two integer progressions by Faulhaber formulas. Binary powers use guarded logarithms and exponentials. Coefficient sizes, evaluation guards and cancellation in those sums cost polynomially many bits in the stated parameters. The tail and at most \(D\) pointwise errors fit the budget. Since \(Z_D\ge1\), division has no small-normalizer loss. Multiplying local signed parity expectations and the known signs \((-1)^{r_D}\) evaluates (7) to arbitrary absolute precision. This is a numerical summation routine, not a Monte Carlo estimate or a unit-cost exact comparison.

## Certify both bins before selecting parity

Draw \(A\bmod n\) uniformly, independently of the normal law, and keep this same \(A\) through every later branch. Run the prime-band procedure from the warm source. Unless it finds a factor, excluding all primes through \(T\) leaves both factors greater than \(T\). Its Gaussian bounds imply, with a rationally enlarged radius,
\[
 R_T=CnL/T+CnL^{3/2}/\sqrt m,\qquad
                 \Pr\{|G+2u/n|>R_T\}\le2^{-24L}.                    \tag{9}
\]
This uses the ordinary representative (4) and is independent of \(A\). For both \(e=0,1\), test whether the circular interval centered at
\[
                              A+u/n-ne/2                            \tag{10}
\]
with radius \(R_T/2\) lies inside one bin \(b_e\). Continue if either is ambiguous, treating closed endpoint intersections as ambiguous. On finding a factor use the full factor-supplied local sampler. When both tests succeed, conditional on \(\epsilon=e\) the true record lies in \(b_e\) except on (9). No independence of parity and displacement is assumed; the two bins may coincide.

Two boundary sets change only a constant in the warm calculation. Ambiguity is at most \(\min(1,CBL/T+CBL^{3/2}/\sqrt m+CB/n)\); bands cost \(\sqrt T\operatorname{poly}(L)\). Stopping at \(T\asymp\min(K^2,\sqrt n)\), and factoring if still ambiguous, gives
\[
 [1+\min\{K,\sqrt B+BK/\sqrt m\}]\operatorname{poly}(L,\log(2m)).    \tag{11}
\]
Reaching a later stage is contained in its earlier ambiguity event; no conditional uniformity after stopping is asserted. No local coordinate has been sampled while factors remain hidden.

## Exact parity and exact residual output

Choose a rational \(\varepsilon\ge C\sqrt{m/n}\) within a constant factor by integer comparisons. If the bound is not below \(1/4\), factor and use the full sampler. This all-power fallback is covered by \(K\sqrt{m/n}\) and the minimum in (2). Otherwise \(p_0=\Pr(\epsilon=0)\) lies in \([1/2-\varepsilon,1/2+\varepsilon]\), with both parity probabilities at least \(1/4\).

At a successful two-bin certificate draw a fresh uniform binary real \(V\). If \(V<1/2-\varepsilon\), choose parity zero; if \(V>1/2+\varepsilon\), choose parity one. Only on the intervening event, of probability \(2\varepsilon\), acquire the full factors, evaluate \(p_0\), and refine until \(V<p_0\) is decided. This is the exact parity coin, with extra expected numerical cost \(O(K\sqrt{m/n})\). Precision refinement has polynomial expected overhead: the initial interval has width \(2\varepsilon\ge c/\sqrt n\), and each further binary refinement halves unresolved measure. Once factored on that branch, draw independent locals until their total parity matches, with mean at most four, and return the actual bin. The conditional normal draw is independent of \(V\) after its parity is fixed.

On an unambiguous parity branch restore the Gaussian tail. By (9) and the parity probability at least \(1/4\),
\[
 q_e=\Pr\{\operatorname{bin}(t)\ne b_e\mid\epsilon=e\}
                                  \le4\cdot2^{-24L}.                 \tag{12}
\]
Apply the exact point-mass correction from the warm source with \(\delta=2^{-20L}\). On its rare \(\delta\) branch factor, simulate \(q_e/\delta\) with the fixed-margin linear Bernoulli factory, and on success draw the true conditional-parity law until its output differs from \(b_e\). That loop is paid by its overall probability \(q_e\); the factory's \(O(1/\delta)\) expected input flips are paid by the \(\delta\) branch. Each conditional-parity input draw uses at most four expected full local draws. The correction is therefore exact with polynomial expected overhead and negligible extra expected factoring work. It is not an affine factory amplifying a signed perturbation of a fair coin: that perturbation was handled by the rare direct numerical comparison after factoring.

This proves (2), retaining the same written low throughout retries. It does not replace same-low conditioning by global equality conditioning.

## A scoped public comparison

Draw uniform \(A\) and an independent fair bit \(E\), and bin the real circular point \(A+u/n-nE/2\). This public process approximates these outputs in the intermediate range. The local Gaussian bounds imply \(\mathbb E|x_D|\le C(1+D/\sqrt m)\). Couple true parity to a fair bit by (7), then use the same uniform \(A\). Bin crossings, including integer endpoints, bound total variation by
\[
 C\min\left(1,\sqrt{m/n}
       +B(1/p+1/q+1/\sqrt m+1/n)\right).                             \tag{13}
\]
This keeps the true correlation of parity and displacement; only \(A\) is independently averaged. For balanced semiprimes and \(m\asymp B\sqrt n\), it is \(O(\sqrt B\,n^{-1/4}+B n^{-1/2})\). Fresh adaptive calls satisfy the sum of the same uniform bounds, including choices of written unit lows from earlier outputs. A target-sized number of these intermediate records with target-sized \(B\) therefore remains close to a public output process. This concerns specified output laws, not other arithmetic computations or private execution states. It is not a general factoring lower bound and does not price the critical range \(m\asymp n\) or cold modal parity.
