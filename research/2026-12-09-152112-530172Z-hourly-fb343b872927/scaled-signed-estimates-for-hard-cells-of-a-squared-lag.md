# Scaled signed estimates for hard cells of a squared replica lag

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m\ge1\). Write \(e_N(t)=\exp(2\pi i t/N)\) and \(F(z)=\sum_{r^2=1\bmod n^2}e_{n^2}(rz)\). Give a common unit low \(0\le u<n\) and two digits \(J_1,J_2\bmod n\) global weights \(|F(u+nJ_1)F(u+nJ_2)|^{2m}\). The normalized law induces the word \([2(J_1-J_2)]^2\bmod n\). A depth-\(d\) decision tree tests membership of an affine image of this word in a cyclic interval. Integer strides, offsets and endpoints may depend on earlier answers. The dimension \(d\) is fixed.

For every fixed rational \(0<\gamma<1/2\), the following algorithm estimates the mass of a leaf on the remaining modulus after the known-component preprocessing below. Write \(b\) for its uniform mass there, \(t_E\) for its true conditional mass and \(A=(1+2L)^d\). For \(b>0\) it generates a real signed score with
\[
 \mathbb E T_E=t_E,\qquad |T_E|\le8A^{1-\gamma}b^\gamma,\qquad
 \mathbb E[{\rm work}]\le (A/b)^\gamma\operatorname{poly}_{d,\gamma}(m,L,\text{test lengths}).
\]
Work includes evaluation to any fixed absolute precision, with polynomial dependence on the number of bits requested. A leaf proposal matched to these bounds gives a bounded unbiased estimate of **any bounded statistic of the original transcript** in polynomial expected work, uniformly in the number of prime bases of \(n\). It also gives an exact mixture of the true transcript with an explicitly sampleable proposal and a sampling algorithm to any prescribed total variation error.

## The remaining law and the cell

Use the known-component and valuation preprocessing of [Arbitrary intervals of a squared replica lag](arbitrary-intervals-of-a-squared-replica-lag.md). Increase its trial-division cutoff to \((16(m+L+2))^C\), with a fixed \(C\) chosen below. Sample the actual local residues at the removed whole powers. On the remaining modulus draw the gcd of the physical lag with that modulus, factor the gcd in polynomial expected work, and sample the hit components at their indicated valuations. After this step the untouched whole powers \(D=p^e\parallel R\) have independent local variables \(x_D\), conditioned to be units. On the resulting affine fiber the word has form
\[
 V=c+sX_R^2\bmod R,\qquad X_R=\sum_{D\parallel R}(R/D)x_D\bmod R
\]
with known offset \(c\) and unit \(s\). The original tests pull back to affine interval tests on \(V\), including when their strides have a common factor with \(R\). When \(R=1\) the transcript is determined. All subsequent constructions apply at each realized fiber.

For an address \(a\), set \(Q=R/(a,R)\) and \(\Phi(a)=\mathbb E e_R(aV)\). The unit-restricted quadratic Gauss formula gives
\[
 |\Phi(a)|\le (4C_m)^{\omega(Q)}Q^{-1/2},\qquad C_m\le 1+\sqrt{\pi m}.
\]
Only the primes dividing \(Q\) contribute local factors different from one, apart from the known offset phase. Given the factorization of \(Q\), recover their whole powers in \(R\) by division and evaluate the local Gauss sums with polynomial bit cost in \(m,L\) and the absolute precision. Counting a leaf \(E\) uses one residue variable and one integral quotient per test, splitting each wrapped interval into at most two pieces. The quotients are unique for a given residue. Barvinok counting in dimension at most \(d+1\) gives \(b=|E|/R\) exactly. Counts with one added residue upper bound allow a uniform site of \(E\) to be drawn by bisection, even for a singleton. Empty leaves have \(t_E=0\). [Affine pullback, fixed-dimensional counts and active conductors](fixed-depth-joint-interval-decisions-of-a-squared-replica-lag.md)

Put \(0<\epsilon,\eta<1/16\) rational, \(\alpha=1/2-\epsilon,\ \beta=1/2+\epsilon+\eta\). Choose them small enough that \(\gamma\le\alpha/(\beta+1/2)\). The fixed trial cutoff ensures \(4C_m\le p^\epsilon\) and \(p^{-\eta}\le1/(8L)\) on every remaining base. Consequently \(|\Phi(a)|\le Q^{-\alpha}\). For \(U=A/b\), choose
\[
 \lambda=\gamma/\alpha,\quad \nu=\lambda/2-\gamma,\quad
 X=2^{\lceil\lambda\log_2 U\rceil},\quad
 \theta_0=2^{-\lfloor\nu\log_2 U\rfloor}.
\]
Here \(\nu\ge0,\ \lambda\beta+\nu\le1-\gamma,\ \lambda/4\le\gamma\). The rounded powers and all similar dyadic choices below are computed by integer comparisons after clearing fixed exponent denominators.

## Small conductors

Write \(\widehat E(a)=R^{-1}\sum_{z\in E}e_R(-az)\), so \(t_E=\sum_a\Phi(a)\widehat E(a)\). To estimate the terms with \(1<Q\le X\), open a gate of probability \(\theta_0\). On closure give score zero. On opening find all prime bases of \(R\) up to \(X\) using repeated Pollard–Strassen searches, removing each discovered whole power. Searching a range through \(\min(X,\sqrt R)\) costs \(O((1+\sqrt X)\operatorname{poly}(L))\), including an empty range. When the square-root limit of a remainder is reached, its final prime is tested against \(X\) as well. At most \(L+1\) searches suffice. [Prime-range search and its bit cost](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

On the product \(P\) of the discovered whole powers choose a divisor \(Q\) by independent exponents. At \(p^e\parallel P\) use weights \(w_p(j)=2^{-\lfloor\log_2(p^{\eta j})\rfloor}\) for \(0\le j\le e\). The product weight \(w(Q)\ge Q^{-\eta}\) has normalizer
\[
 Z=\prod_{p^e\parallel P}\sum_{j=0}^e w_p(j)
 \le \prod_{p\mid P}(1+4p^{-\eta})<2.
\]
The empty product is one. This samples from short rational tables without listing all divisors. If \(1<Q\le X\), draw \(v\) uniformly in \((\mathbb Z/Q)^\times\) and \(z\) independently uniformly in \(E\). Return the low score
\[
 T_{\rm lo}=\frac{bZ\varphi(Q)}{\theta_0 w(Q)}
          \operatorname{Re}\!\left[\Phi((R/Q)v)e_Q(-vz)\right].
\]
Return zero for the other divisors. Every required conductor divides \(P\), and its primitive addresses are indexed once by \(v\). The expectation is the desired low sum. Uniform rejection for \(v\) has polynomial expected work, since \(Q/\varphi(Q)\le1+\log_2 Q\) by ordering its distinct prime factors. Before division by the gate the magnitude is bounded by \(2bX^\beta\). Thus
\[
 |T_{\rm lo}|\le 2^{1+\beta}A U^{-\gamma},\qquad
 \theta_0(1+\sqrt X)=O(U^{\lambda/2-\nu})=O(U^\gamma).
\]

## Large conductors

For each of the leaf's tests write \(I_i\) for its cyclic interval, using the complement for a negative decision, and \(a_i,\beta_i\) for its stride and offset. Set \(K_i(k)=R^{-1}\sum_{x\in I_i}e_R(-kx)\). For centered addresses put \(v(0)=1\) and \(v(k)=2^{-\lfloor\log_2|k|\rfloor}\) otherwise. The geometric sum bounds \(|K_i(k)|\le v(k)\), and \(V_0=\sum_k v(k)\le1+2L\). Independently draw \(k_i\) with probability \(v(k_i)/V_0\) by signed dyadic shells. Put
\[
 a=\sum_i a_i k_i\bmod R,\qquad
 H=\prod_i\left(K_i(k_i)e_R(k_i\beta_i)V_0/v(k_i)\right).
\]
Then \(|H|\le A\), and Fourier expansion gives \(\mathbb E[H\mathbf1_{\{a=a'\}}]=\widehat E(a')\) at every address \(a'\).

Return \(T_{\rm hi}=0\) if \(Q=R/(a,R)\le X\). Otherwise open with probability \(\theta_Q=2^{-\lfloor\frac14\log_2(Q/X)\rfloor}\). On opening factor **only \(Q\)** by the factorial method at cost \(Q^{1/4}\operatorname{poly}(L)\), then return \(T_{\rm hi}=\operatorname{Re}[H\Phi(a)]/\theta_Q\). On closure return zero. Its expectation is the high-conductor sum, and at every proposed address
\[
 |T_{\rm hi}|\le A Q^{-\alpha}(Q/X)^{1/4}\le A X^{-\alpha}
 \le A U^{-\gamma},\qquad
 \theta_Q Q^{1/4}\le2X^{1/4}=O(U^\gamma).
\]
Taking \(T_E=b+T_{\rm lo}+T_{\rm hi}\) proves the score and cost bounds, including the case \(X\ge R\). The baseline counts all cancelling Fourier tuples at zero exactly.

The two gates, local weight tables and their finite products have polynomial bit length. Since \(b\ge1/R\), the inverses of both nonzero gates, address probabilities, and the powers used to rescale outputs have logarithms \(O_d(L+\log A)\). Finite geometric sums \(K_i\) use the value at zero directly and otherwise divide by \(1-e_R(-k)\), of magnitude at least \(4/R\). The cited Gauss computations and these guards allow every realized score to be enclosed to \(s_0\) absolute bits in polynomial work in \(m,L,s_0\) after the stated searches. A score specifies such an evaluable real. Comparing its normalized affine function with an independent uniform tape gives an exact coin in polynomial expected precision.

## Whole-transcript estimates and an exact mixture

Enumerate the at most \(J=2^d\) leaves in a prepared fiber, counting each once. For the nonempty leaves put
\[
 w_E=2^{-\lfloor\gamma\log_2(1/b_E)\rfloor},\qquad
 Z_b=\sum_{b_E>0}w_E,\qquad q_E=w_E/Z_b .
\]
Empty leaves receive weight zero. Since \(b_E^\gamma\le w_E<2b_E^\gamma\), \(1\le Z_b\le2J^{1-\gamma}\). Draw \(E\sim q\). For any supplied leaf statistic \(|f|\le1\), the signed reading \(f(E)T_E/q_E\) has conditional mean \(\sum_E f(E)t_E\) and magnitude at most \(8A^{1-\gamma}Z_b\). Its averaged search cost is bounded by \(\operatorname{poly}_{d,\gamma}(m,L) (2J/Z_b)A^\gamma\), with test lengths charged throughout. Both bounds hold on every realized fiber, so fresh preprocessing gives the unconditional estimate too.

For an exact mixture choose a deterministic integer \(M=16J\cdot2^{\lceil(1-\gamma)\log_2 A\rceil}\). At a proposed nonempty leaf \(E\) accept with probability
\[
                  \tfrac12\left(1+T_E/(M q_E)\right).
\]
The score bound makes this a coin and its mean acceptance is \((1+1/M)/2\). Repeat independently until acceptance. The conditional output mass is \((M q_E+t_E)/(M+1)\). Since \(M\) is the same in every fiber, the unconditional law has true-transcript weight \(1/(M+1)\). Its other component is exactly sampled by preprocessing and drawing the public leaf proposal \(q\). A proposal independent of preprocessing is also possible. Choose \(I\) uniformly among the \(J_0\) nonempty original leaves, counted on \(\mathbb Z/n\). Independently generate the joint signed reading above and accept \(I\) with probability \((1+\mathbf1_{E=I}T_E/(M q_E))/2\). Repeating until acceptance gives mass \((M+\Pr_{\rm true}(I))/(J_0 M+1)\) at \(I\).

Bounded independent readings also give a sampler within any prescribed \(0<\delta<1\) in \(\operatorname{poly}_{d,\gamma}(m,L,1/\delta)\) expected work. Estimate all leaf indicators to absolute error \(\delta/(8J)\) with joint failure probability at most \(\delta/2\) by Hoeffding's inequality, including numerical rounding in that error. Clip estimates below zero and normalize, using any leaf if their sum vanishes. On the simultaneous accuracy event the clipped vector has \(\ell_1\) error at most \(\delta/8\), and normalization adds at most that error again. The failure event contributes at most \(\delta/2\) to total variation.

For a **specified leaf on a prepared fiber** suppose a supplied \(0<\tau\le1\) satisfies \(t_E\ge\tau A^{1-\gamma}b^\gamma\). Averaging \(O((\tau\xi)^{-2}\log(2/\zeta))\) independent scores gives relative error \(\xi\in(0,1)\) with failure probability at most \(\zeta\in(0,1)\), allowing sufficient rounding bits. To price even a single specified leaf polynomially in \(1/\tau\), fix a rational \(\gamma'\in(\gamma,1/2)\) in advance and choose the initial peeling cutoff to support both exponents. The stronger bound on this same fiber implies \((A/b)^{\gamma'-\gamma}\le8/\tau\). Thus the per-reading search cost is polynomial in \(1/\tau,m,L\). Without a promise the per-leaf work retains its displayed \(b\)-dependence. The signed estimate supplies an exact coin after adding the specified public noise. Exact simulation of an undiluted leaf indicator for unbounded \(\omega(n)\) remains a separate question.

The conductor split, the two gated searches and the matching leaf proposal were developed in discussion with ROOT.
