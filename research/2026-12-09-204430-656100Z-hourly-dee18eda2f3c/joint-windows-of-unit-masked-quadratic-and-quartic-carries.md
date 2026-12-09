# Joint windows of unit-masked quadratic and quartic carries

Let \(M\ge3\) be odd and squarefree, supply \(h=\omega(M)\) and \(0\le r\le h\), and put \(n=M^3\). Use the ramified critical-line bank with three independent primitive generators, coefficients \(c_1=0,c_2=1,c_3=2\), unit outputs, and exactly \(r\) depth-zero prime bases. The initial outputs \(Q_1,Q_2,Q_3\) are directly three independent uniform square units modulo \(n\).

The physical normalized carries defined in the [quartic-carry source](coherent-interval-banks-of-a-ramified-quartic-carry.md) give, on the actual common slope \(t\),
\[
                         Z_2=t^2\pmod M,\qquad
                         Z_4=t^4\pmod M.                    \tag{1}
\]
They arise from the same record and are not independently sampled marginals. Introduce one independent uniform unit \(H\bmod M\), and define
\[
                    X=HZ_2\pmod M,\qquad
                    Y=H^2Z_4\pmod M=[X^2]_M.               \tag{2}
\]
The multiplier \(H\) is withheld. No mark may depend on its value. It is an ordinary factor-free random unit; its introduction is part of the joint physical law.

After seeing the initial triple, supply one unit-affine master of \(X\), one of \(Y\), and finite written lists of cyclic intervals on these two axes. There is an exact sampler of all their membership bits on the **same pair (2)**, with polynomial expected bit work in the written data and list sizes. Equivalently it returns the pair of cells in the two endpoint partitions. It does not return \(H,X,Y\), the line slope, or a relative generator scale.

The proof uses ordinary linear and quadratic Gauss sums. It does not acquire a mixed quartic phase \(a t^2+b t^4\), and it does not obtain (2) by synchronizing separate carry samplers.

## The withheld multiplier removes the square restriction

Let \(D\mid M\) be the product of outside, depth-zero primes, and put \(C=M/D\). Its exact posterior given the initial outputs is
\[
 \Pr(D)\propto\prod_{p\mid D}\frac{p-1}{3p-2},
                              \qquad \omega(D)=r.          \tag{3}
\]
The [any-count source](interval-banks-at-any-supplied-depth-count-of-a-ramified-line.md) acquires this subset through sparse flags, binomial rejection, and deferred prime-membership assignments. No prime-label list is supplied. The likelihood of the initial unit-square outputs is constant on every eligible line, so it does not modify the slope or subset posterior.

At a planted prime, \(t=0\bmod p\); at an outside prime it is a unit. Conditional on any such slope, multiplication by the independent uniform unit \(H\) makes \(X\) uniform among all residues that are zero modulo \(C\) and units modulo \(D\). This law is independent of the actual slope and of the initial output values, conditional on \(D\). Equation (2) still holds exactly. Thus
\[
             \gcd(X,M)=\gcd(Y,M)=C.                         \tag{4}
\]
For \(0<r<h\), a full value would give a proper divisor. Withholding \(H\) removes the local square-class restriction without removing this factor support.

When \(D\) is known, a direct conditional draw of the pair is cheap: choose a uniform unit modulo \(D\), set \(X=0\bmod C\) by CRT, and compute \(Y=X^2\bmod M\). No factorization of \(C\) is needed, and even a known integer \(D\) suffices for this direct draw. Uniform-unit rejection has polynomial expected cost. For \(r=0\) the pair is \((0,0)\); for \(r=h\), choose \(X\) uniformly among units modulo \(M\) and square it directly.

A contractor for the marked law may use this equivalent posterior construction without first materializing the unacquired carries (1). It is the distribution of the actual common multiplier in (2), not a new independent mask for each axis.

## One exposed prime gives a paid bivariate coefficient

Write the two supplied masters as
\[
                     U=[a_1X+b_1]_M,\qquad
                     V=[a_2Y+b_2]_M,\qquad (a_1a_2,M)=1.
\]
Suppose all selected labels have become known, and choose one outside prime \(q\mid D\). Sample the other outside coordinates of \(X\) directly and keep planted coordinates zero. The corresponding coordinates of \(Y\) are their actual squares. These choices use CRT with the known outside factors and the unfactored planted complement.

Conditional on them, the remaining coordinate \(x=X\bmod q\) is uniform on \(\mathbb F_q^*\). Each master lies on a canonical \(q\)-point coset of spacing \(M/q\). In its ordered index, the pair has the form
\[
                   j_1=\alpha_1x+\beta_1,\qquad
                   j_2=\alpha_2x^2+\beta_2\pmod q,
                       \qquad \alpha_1\alpha_2\ne0.         \tag{5}
\]
The coefficients, offsets, and cosets are computed by modular inversion and CRT. Unit-affine wrapping does not require a list of physical wraps.

For frequencies \(v,w\bmod q\), its exact characteristic value is
\[
 \Phi(v,w)=
 \frac{e_q(v\beta_1+w\beta_2)}{q-1}
       \left(\sum_{x\bmod q}e_q(w\alpha_2x^2+v\alpha_1x)-1\right).
                                                                    \tag{6}
\]
The subtracted one is the forbidden coordinate \(x=0\). In particular \(\Phi(0,0)=1\). If \(w=0,v\ne0\), the complete linear sum is zero. If \(w\ne0\), the sum in parentheses before subtracting one is
\[
 \epsilon_q\left(\frac{w\alpha_2}{q}\right)\sqrt q\,
             e_q\!\left(-\frac{(v\alpha_1)^2}{4w\alpha_2}\right),
 \qquad
 \epsilon_q=\begin{cases}1,&q\equiv1\pmod4,\\i,&q\equiv3\pmod4.\end{cases}
                                                                    \tag{7}
\]
All divisions in the phase are in \(\mathbb F_q\). Hence every nonzero frequency pair satisfies
\[
                              |\Phi(v,w)|\le3/\sqrt q.     \tag{8}
\]
A nonzero pair cannot cancel both the quadratic and the linear coefficient, because the two coefficients \(\alpha_i\) are units. Equations (6)--(7) are evaluated in polynomial bit work; no quartic Gauss preparation or prime Kloosterman oracle appears.

## A literal bounded rectangle score

A rectangle \(I_1\times I_2\) in the two master coordinates induces cyclic intervals \(J_1,J_2\) in the two \(q\)-indices. Let their lengths be \(k_1,k_2\), and put \(s_i=|I_i|/M\). The coset counts give
\[
                  |k_i/q-s_i|\le1/q,\qquad
                 |k_1k_2/q^2-s_1s_2|\le2/q.                \tag{9}
\]
The product \(s_1s_2\) is a comparison center, not a claim of physical independence.

For \(v\ne0\), let \(d(v)=\min(v,q-v)\) and \(\rho(v)=2^{-\lfloor\log_2d(v)\rfloor}\); set \(\rho(0)=1\). Its exact mass satisfies
\[
                Z_q=\sum_{v\bmod q}\rho(v)
                         \le1+2\lceil\log_2q\rceil\le3L,
                      \qquad L=\lceil\log_2(2M)\rceil .
\]
Use \(\widehat{1_J}(v)=q^{-1}\sum_{j\in J}e_q(-vj)\). Each normalized interval Fourier coefficient obeys
 \(|\widehat{1_{J_i}}(v)|\le\rho(v)\). Draw \(V_1,V_2\) independently with probabilities \(\rho(v)/Z_q\), using dyadic blocks. The score
\[
 S_{I_1,I_2}=\frac{k_1k_2}{q^2}-s_1s_2+
 Z_q^2\operatorname{Re}\!\left[
 \frac{\widehat{1_{J_1}}(V_1)\widehat{1_{J_2}}(V_2)
                     \Phi(V_1,V_2)}
      {\rho(V_1)\rho(V_2)}
               \mathbf1_{(V_1,V_2)\ne(0,0)}\right]          \tag{10}
\]
has mean equal to the true conditional rectangle probability minus \(s_1s_2\), also averaging the sampled other outside coordinates. By (8)--(9),
\[
                         |S_{I_1,I_2}|
                                      \le32L^2/\sqrt q.     \tag{11}
\]
This is a pointwise bound, not a variance estimate. The proposal uses two frequency draws, not a \(q^2\)-term inventory.

Geometric interval sums, Legendre symbols, square roots and phases have polynomial absolute-precision cost. The nonzero geometric denominators are separated from zero by an inverse polynomial in \(q\), so \(O(\log q)\) extra guard bits suffice. The dyadic normalizer is exact rational data of polynomial bit length. Absolute interval refinement against fresh tapes prices the final real coins as in the [quadratic-carry source](coherent-interval-banks-of-a-ramified-quadratic-carry.md).

## The whole two-axis bank is coherent

Sort all interval endpoints on each master axis and add zero and \(M\). Let the two nonempty endpoint partitions have \(b_1,b_2\) cells, and write \(B=b_1b_2\). Their rectangular products are an explicit categorical partition. Return its one cell label and then every requested interval bit.

Order cells first by the \(U\)-cell and then by the \(V\)-cell. A cumulative union in this order is the disjoint union of at most two rectangles: all completed \(U\)-rows with the full \(V\)-range, followed by the current \(U\)-row with a prefix of the \(V\)-range. Thus its baseline is the corresponding product-grid cumulative mass \(s_j\), and summing at most two scores (10) gives
\[
       \mathbb E S_j=F_{D,j}-s_j,\qquad
                           |S_j|\le64L^2/\sqrt q.          \tag{12}
\]
Here \(F_{D,j}\) is the actual conditional cumulative probability. An arbitrary cell order would instead require summing up to \(B\) rectangle scores; that factor would be charged. The chosen order avoids it. There are still up to \(B-1\) cuts, and their number is charged in the unresolved set and the work below.

Initialize the exact latent subset (3), and use complete prime searches through
\[
 H_0=(4096L^2)^2,\qquad H_j=4^jH_0,\qquad
                       g_j=128L^2/\sqrt{H_j}=2^{-j}/32.    \tag{13}
\]
Cap a search at \(M\) when appropriate. Listing all prime divisors up to a cutoff \(H_j\), with a certificate that none was missed, costs \(\sqrt{H_j}\operatorname{poly}(L)\) by the factorial-block procedure. Deferred membership choices retain the originally sampled outside subset. [Complete bounded-prime discovery](sampling-product-congruences-by-prime-size.md)

Perform the initial search before drawing the comparison tape. If the selected product is already known, a direct draw of (2) returns the bank. Otherwise a selected prime remains above \(H_0\). More generally, after a failed completion at \(H_j\), some selected prime \(q>H_j\) exists. Conditioning on all its other coordinates and applying (12) proves
\[
                         |F_{D,j'}-s_{j'}|\le g_j          \tag{14}
\]
for every categorical cut and every completion of the unknown subset. This certificate does not evaluate an unidentified prime's score.

Use one uniform tape and the union of strips of radius \(2g_j\) around the product-grid cumulative centers. Outside the union every true CDF comparison is settled; return that cell. Otherwise refine the complete search with the same tape and subset. Its reach probability is at most \(4Bg_j\), which pays the next \(\sqrt{H_{j+1}}\operatorname{poly}(L)\) search, since their product is polynomial in \(B,L\). There are \(O(L)\) stages.

At the first search completing the list of selected labels, choose a newly exposed selected prime \(q>H_j\), where \(j\) was the previous unresolved stage. All scores (12) are now available and bounded by \(g_j\). An inferred but unnamed product during an old strip does not trigger this completion; continue naming selected primes until this particular \(q\) is available. A product known before the initial tape may of course be sampled directly.

Preserve the old unresolved component \([a,d]\), of width \(w\), containing consecutive cuts \(l,\ldots,s\). Complete its categorical law with three positive channels:

* A direct physical draw of the pair (2) supplies its category when it lies in the internal category range. Include the left edge if \(a=0\), and the right edge if \(d=1\).
* When \(a>0\), a fresh score for cut \(l\) supplies a coin of probability \(2g_j+S_l\), returning the left-edge category on success.
* When \(d<1\), a fresh score for cut \(s\) supplies a coin of probability \(2g_j-S_s\), returning the right-edge category on success.

Missing edge channels reject. The score coins lie in \([g_j,3g_j]\). Their means are the two required nonclipped edge masses; the direct channel supplies all remaining bin masses in the component. The total is \(w\). Choosing the three channels uniformly and retrying therefore takes \(3/w\) trials on average and returns exactly the true conditional inverse-CDF category. The component was reached with probability at most \(w\), so this cost is paid. This is the [positive completion for listed thresholds](listed-threshold-banks-for-an-original-critical-quadratic-value.md), applied to the actual row-major categorical order, not to independent marginal bits.

Each trial costs polynomial bit work once the selected labels are known. There is no local preparation of numerical size \(q\). Summing over at most \(B\) components and \(O(L)\) levels proves polynomial expected work in the written input and \(B\). The component endpoints are rational, and all exact real coins use fresh uniform tapes with geometrically decaying precision ambiguity. The displayed pointwise score bounds make their parameters valid, including cells of true probability zero.

## What the joint output retains

This supplies two correlated axes, with the exact algebraic relation \(Y=X^2\), on one record. It goes beyond adjoining separately drawn quadratic and quartic interval bits. The withheld unit is essential to the proof: returning it, or selecting the marks from it, changes the conditional local law back to a mixed quadratic--quartic phase. The theorem also does not supply arbitrary additional affine axes or an uncharged list of all fine cells.

The written bank is fixed after the initial triple. Its exact categorical output does not leave an unobserved \(X\) available for subsequent adaptive refinement. The outside subset may be retained across fresh independent records using the inherited deferred-membership state, but the physical record, multiplier, and comparison tape are fresh. Such reuse is different from querying the old pair again.

For a union of returned cells having probability \(\pi>0\), rejection gives a normalized conditional draw at expected cost bounded by the unconditioned expected cost divided by \(\pi\). Here each attempt restarts the latent flags, subset, physical record, multiplier, and tape independently while holding the initial triple and the written marks fixed. If the outside subset is retained instead, the corresponding probability is \(\pi_D\), and the conditional law is a different fixed-subset law. Neither interpretation removes a small event probability.

For example, let \(M=pq\) with comparable primes and \(r=1\). Conditional on the planted prime \(p\), \(X\) is uniform among the \(q-1\) nonzero multiples of \(p\). An \(X\)-interval of length \(O(\sqrt M)\) therefore has probability \(O(M^{-1/2})\); adjoining a \(Y\)-window can only decrease that mass. A supplier that normalized such a region and then answered fine conditional \(X\)-thresholds could reveal its divisor-bearing atom. That additional normalization is not obtained here, and it would already be a useful receiver using \(X\) alone.

The acquired operation is the exact finite joint-window law, including its retained same-record correlation and its polynomial expected invoice. It supplies neither a full carry nor an all-input \(L[1/4,O(1)]\) factoring algorithm.
