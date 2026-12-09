# Coherent interval banks of a ramified quartic carry

This extends the [quadratic carry supplier](coherent-interval-banks-of-a-ramified-quadratic-carry.md) to a genuine second-order cancellation involving three independent generators on the same critical line. Let \(M\) be odd and squarefree, supply \(h=\omega(M)\) and \(0\le r\le h\), and put \(n=M^3\). Use the [ramified bank](ramified-quadratic-banks-on-an-unfactored-critical-line.md) with coefficients \(c_1=0,c_2=1,c_3=2\), conditioned on unit outputs and exactly \(r\) depth-zero prime bases. Its initial outputs \(Q_1,Q_2,Q_3\) are three independent uniform square units modulo \(n\). Coefficients need not themselves be units; their displayed pairwise differences are units because \(M\) is odd.

On the unit-first-coordinate chart of the actual line, write the generators as \(U_i(1,t)^t\). Thus \(Q_i=U_i^2(1+Mc_i t^2)\). Let \(R_i=Q_i/Q_1\) and let \(T_i=(U_i/U_1)^2\pmod n\) be the actual relative scales. Define
\[
 Y_i=\left[(c_1-c_i)^{-1}
       \frac{[T_i/R_i]_n-1}{M}\right]_{M^2},\qquad i=2,3.
                                                               \tag{1}
\]
The integer division by \(M\) is exact; the inverse is taken modulo \(M^2\). Expanding the unit denominator modulo \(M^3\) gives
\[
 Y_i=t^2-Mc_i t^4\pmod{M^2},\qquad
 W=\left[\frac{Y_2-Y_3}{M}\right]_M=t^4\pmod M.              \tag{2}
\]
The second division is exact because the two representatives agree modulo \(M\). In particular the cancellation leaves a pure fourth-power phase. No formula for a mixed phase \(a x^4+b x^2\) is used.

There is an exact sampler of the initial triple and a written coherent interval bank of one common unit-affine image of \(W\), with polynomial expected bit work in the written data and bank size. The intervals may depend on the initial triple. The source does not return \(W\), \(Y_i\), or \(T_i\). In a proper nonempty outside sector, a full value of \(W\) would reveal the proper divisor \(\gcd(W,M)=M/D\), where \(D\) is the outside prime product.

## A chosen quartic Gauss sum at square-root cost

Let \(p\equiv1\pmod4\) be a supplied prime, and use \(e_p(x)=\exp(2\pi i x/p)\). The following preparation deterministically acquires the quartic Gauss sums in their actual complex embedding in \(\sqrt p\,\operatorname{poly}(\log p)\) bit work. Subsequent evaluations at any requested absolute precision cost polynomial work in that precision and \(\log p\).

First compute \(F=((p-1)/2)!\pmod p\). For \(m=\lceil\sqrt{(p-1)/2}\rceil\), form the monic block polynomial \(\prod_{j=1}^m(X+j)\), evaluate it at consecutive multiples of \(m\) by a product/remainder tree, and multiply its complete-block values and the remaining individual factors. Both the polynomial degree and the number of blocks are \(O(\sqrt p)\). Fast polynomial arithmetic over \(\mathbb F_p\) therefore has the stated bit cost. Wilson's theorem gives \(F^2=-1\pmod p\), so set \(\iota=F\).

Compute the Gaussian gcd of \(p\) and \(\iota-i\), using nearest-integer Euclidean division. Its ideal is the kernel of \(i\mapsto\iota\), and has index \(p\), so its generator has norm \(p\). Normalize its associate to the primary prime
\[
 \pi=a+bi\equiv1\pmod{(1+i)^3},\qquad
 a\text{ odd},\quad b\text{ even},\quad a+b\equiv1\pmod4.
\]
Thus \(a+b\iota=0\pmod p\). All Gaussian Euclidean steps have polynomial bit cost. Put \(m=(p-1)/4\), and define the quartic character by \(\chi(x)\equiv x^m\pmod\pi\), with values in \(\{1,i,-1,-i\}\). The choice \(i\mapsto\iota=F\) fixes the normalizing unit \(\beta=i\), since \(\beta\equiv F\pmod\pi\).

In exactly this primary-prime convention, Matthews' Theorem 2 is
\[
 G(\chi)=-\beta\,\chi(2i)
       \left(\frac{2|b|}{a}\right)_2
       \sqrt{(-1)^m\pi}\,p^{1/4},
 \qquad \Re\sqrt{(-1)^m\pi}>0.                             \tag{3}
\]
The symbol is the rational Jacobi symbol modulo \((a)\), computed using \(|a|\); \(\chi(2i)\) is computed by raising \(2\iota\) to \(m\) modulo \(p\). Both the character and the radical branch are therefore explicit. Also \(G(\chi^2)=\sqrt p\) and \(G(\bar\chi)=\chi(-1)\overline{G(\chi)}\). Radical evaluation has polynomial absolute-precision cost with \(O(\log p)\) guards. The finite modular preparation, rather than an unresolved radical sign, accounts for the numerical square-root work.

The source for (3) is C. R. Matthews, *Gauss Sums and Elliptic Functions II. The Quartic Sum* (1979), [DOI 10.1007/BF01391175](https://doi.org/10.1007/BF01391175), Theorem 2 on p. 25. Its definitions (1.2)–(1.4) on pp. 23–24 and (2.6) on p. 27 use the primary prime and the positive additive character above. This is the original formula, not a conversion through a differently normalized Jacobi-sum radical. The block-factorial invoice here replaces a termwise factorial product; it does not assert polynomial-bit preparation independent of \(p\).

## An interval score after one cached preparation

For \(a\not\equiv0\pmod p\), put \(K_p(a)=(p-1)^{-1}\sum_{x\ne0}e_p(a x^4)\). When \(p\equiv1\pmod4\), the exact formula is
\[
 K_p(a)=\frac{-1+\sum_{\ell=1}^{3}
                    \chi(a)^{-\ell}G(\chi^\ell)}{p-1}.     \tag{4}
\]
The character values require only modular exponentiation and comparison with \(1,\iota,-1,-\iota\). For \(p\equiv3\pmod4\), fourth powers have exactly the same multiplicities as squares, so
\[
 K_p(a)=\frac{\epsilon_p\left(\frac ap\right)\sqrt p-1}{p-1},
                       \qquad \epsilon_p=i.               \tag{5}
\]
Consequently \(|K_p(a)|\le5/\sqrt p\) for every odd prime \(p\ge5\). The prime 3 is included in the initial small-prime search. After (3) is cached for one prime, (4) at arbitrary \(a\) and requested absolute precision has polynomial bit cost; no further factorial is computed.

Generate the latent outside subset exactly as in the quadratic source. Its cardinality is \(r\), and its weights are \(\prod_{p\mid D}(p-1)/(3p-2)\). Fix a selected prime \(q\) after all selected labels have become known. Sample the outside slope coordinates at every other selected prime directly, and set planted coordinates to zero. Conditional on these values, a common unit-affine image of \(W\) runs on a canonical \(q\)-point full-grid progression with index
\[
                         j=a x^4+b\pmod q,\qquad
                   x\ \text{uniform in }\mathbb F_q^*,
                   \quad a\ne0.                            \tag{6}
\]
A requested interval induces a cyclic index interval \(J\) of size \(k\), with \(|k/q-|I|/M|\le1/q\). Its characteristic value is \(e_q(vb)K_q(va)\). Use the same dyadic importance distribution as the quadratic source:
\[
 \rho_v=2^{-\lfloor\log_2\min(v,q-v)\rfloor},\quad
 B_q=\sum_{v=1}^{q-1}\rho_v\le2\lceil\log_2q\rceil,\quad
                 \Pr(V=v)=\rho_v/B_q.
\]
With \(\widehat{1_J}(v)=q^{-1}\sum_{j\in J}e_q(-vj)\), the score
\[
 S_I=\frac{k}{q}-\frac{|I|}{M}
       +B_q\Re\left(
          \frac{\widehat{1_J}(V)e_q(Vb)K_q(Va)}{\rho_V}
                \right)                                  \tag{7}
\]
has mean \(F_D(I)-|I|/M\), including the independent draws of the other coordinates. Since \(|\widehat{1_J}(v)|\le\rho_v\), it obeys
\[
              |S_I|\le11L/\sqrt q,\qquad
                         L=\lceil\log_2(2M)\rceil.         \tag{8}
\]
Sampling \(V\), computing its geometric coefficient and evaluating the cached radicals all have polynomial bit work. Bounds (7)–(8) hold pointwise, so they provide valid positive-channel coin parameters, not only variance estimates.

## Paying the preparation before the conditional race

Use the exact deferred outside subset, complete small-prime searches and nested comparison strips from the quadratic source, with the larger constants
\[
       X_0=(512L)^2,\qquad X_j=4^jX_0,\qquad
       g_j=16L/\sqrt{X_j}=2^{-j}/32.                        \tag{9}
\]
Whenever a selected prime remains unidentified after search through \(X_j\), it exceeds \(X_j\). Equations (7)–(8) imply \(|F_D(I)-|I|/M|\le g_j\) for every completion of the remaining assignments. This is a proof of the certificate; it does not evaluate an unidentified prime's Gauss sum.

If the full outside product is known before the first comparison tape, sample a uniform unit modulo \(D\), set the slope zero modulo \(M/D\), and compute its fourth power directly. This includes the sectors \(r=0,h\) and any initial-ticket disclosure. No quartic preparation is required in that branch.

Otherwise retain one uniform tape and the union of radius-\(2g_j\) strips around the uniform cumulative centers. A bank with \(b\) cuts reaches the next complete search with probability at most \(4bg_j\). At the first search completing the named selected labels, choose a newly exposed selected prime
\[
                              X_j<q\le X_{j+1}=4X_j.      \tag{10}
\]
As in the quadratic source, an inferred but unnamed selected product does not trigger this completion inside an old strip. Continue naming selected labels until (10) holds. The last search can be capped at \(M\); it still has this upper bound.

Now prepare and cache (3) for this one \(q\), before starting any positive-channel race. Its cost is at most \(2\sqrt{X_j}\operatorname{poly}(L)\). The old reach probability \(4bg_j\) pays this preparation just as it pays the complete search. No setup is performed at a larger complementary prime: every other selected coordinate is sampled physically in each score call. This works for arbitrary prime sizes and arbitrary supplied \(r\), without a balanced-semiprime promise.

The cached score satisfies \(|S_I|\le g_j\). The old unresolved strip or connected union component is therefore completed by exactly the quadratic source's three positive channels: a direct conditional fourth-power draw supplies the internal bins, and fresh score coins \(2g_j+S_l\) and \(2g_j-S_r\) supply the two nonclipped edge bins. For a component of width \(w\), one trial has success probability \(w/3\); its mean cost is polynomial after caching. Its \(3/w\) retry factor is paid by the outer probability at most \(w\) of reaching that component. The expensive factorial preparation is outside this retry loop.

There are \(O(L)\) search stages. At each one, the reach bound times either the next complete-search work or the single local preparation is polynomial in \(L+b\). Summing the component races gives polynomial expected work as in the quadratic source. All real coins use absolute enclosures and fresh tapes; radical and phase refinement costs are polynomial in the requested precision. Lazy exact comparisons have the usual geometric precision tail. Thus the construction is an exact joint sampler, not an approximation inferred solely from a Weil bound.

## Scope of the observation

The result is coherent for a written interval bank of one unit-affine image of the actual common-slope quantity (2). It does not return the two relative scales from which that quantity was defined, their intermediate carries, or a second unrelated marked master. In particular, separately acquired quadratic and quartic observations are not asserted to use the same retained slope.

The latent outside subset may be retained across fresh independent physical records, with the same deferred-posterior proof as the quadratic source. If it is already disclosed, subsequent fresh fourth-power records are sampled directly at polynomial cost. Otherwise the new tape and newly exposed selected-prime bound pay the current call. This does not acquire adaptive continuation of an old record.

The polynomial expected cost uses a supplied squarefree \(M\), its prime count and the chosen outside count. It is an actual new source for a same-line nonlinear cancellation; it is not an acquisition of the full factor-revealing carry or the all-input \(L_M[1/4,O(1)]\) factoring goal. The selected-prime cache, Matthews orientation and conditional-race invoice were checked in discussion with ROOT and the independent source reviewer.
