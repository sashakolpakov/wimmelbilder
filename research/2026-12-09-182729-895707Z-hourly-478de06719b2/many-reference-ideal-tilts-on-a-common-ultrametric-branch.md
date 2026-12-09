# Many-reference ideal tilts on a common ultrametric branch

Let \(b\ge3\) be odd and let \(I_1,\ldots,I_r\), \(r\ge2\), be an explicitly written list of cyclic integral left ideals of norm \(b\) in the Hurwitz order. Repetition is allowed. Put
\[
 D_i(I)=\operatorname N(I+I_i),\qquad
 D_*=\gcd_{i<j}\operatorname N(I_i+I_j),\qquad
 L=\lceil\log_2 b\rceil .
 \tag{1}
\]
All mutual norms are acquired by HNF. This note acquires the actual ideal law
\[
                   \Pr(I)\ \propto\ \prod_{i=1}^r D_i(I)^\theta
 \tag{2}
\]
for a written rational \(0<\theta<1/(r-1)\), excluding \(\theta=1/r\). Define
\[
 \varepsilon=
 \begin{cases}
  1-r\theta,&0<\theta<1/r,\\
  \min(r\theta-1,\ 1-(r-1)\theta),&1/r<\theta<1/(r-1).
 \end{cases}
 \tag{3}
\]
If \(S\ge2\) is the total written input length, including all \(r\) ideals, the expected bit cost is
\[
       \exp\!\bigl(O(\varepsilon^{-2}\log(2/\varepsilon))\bigr)
                       \operatorname{poly}(S).
 \tag{4}
\]
This is uniform in the numerical \(r\) appearing in the list. In particular it is polynomial expected work for fixed \(r,\theta\) in either open interval. The construction uses the [prime-selection theorem](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md), the [prescribed-depth ideal terminal](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md), and the two-reference local geometry proved in [the coupled source](two-reference-fractional-tilts-of-cyclic-ideal-depths.md). No normalizer of (2) is supplied.

## 1. A finite local tree at each discovered prime

For \(p^a\Vert b\), cyclic ideals form \(\mathbf P^1(\mathbb Z/p^a)\). Write
\[
 t_{ij}=v_p\operatorname N(I_i+I_j),\qquad
 t_*=\min_{i<j}t_{ij}.
 \tag{5}
\]
At level \(d\ge1\), reference lines belong to the same residue ball precisely when \(t_{ij}\ge d\). These equivalence relations form a rooted tree, acquired from the pair depths once \(p\) is known. Use all levels \(0,\ldots,a\); there are at most \(r(a+1)\) occupied nodes, so no numerical \(p^a\) inventory occurs.

A node at depth \(d<a\) contains a nonempty reference cluster \(C\). Suppose its occupied children contain \(\kappa\) clusters. The category of points that leave the reference tree at this node has count
\[
 \begin{cases}
 (p+1-\kappa)p^{a-1},&d=0,\\
 (p-\kappa)p^{a-d-1},&1\le d<a.
 \end{cases}
 \tag{6}
\]
Omit a category of count zero. Every reference in \(C\) has depth \(d\) from such a point; a reference outside \(C\) has the known depth \(t_{ij}<d\), with any \(i\in C\). Each distinct leaf at level \(a\) is one actual point. These exit categories and leaves partition the entire projective line and give constant depth vectors on each category. Their tilted weights in (2) are consequently explicit positive numbers.

Uniform physical draws within a category are also acquired. Choose a reference \(i\in C\), draw at exact depth \(d\) relative to it, and reject unless the depths to all references in \(C\) are \(d\). The depths outside \(C\) are automatic. At the root the acceptance is \((p+1-\kappa)/p\); at a positive depth it is \((p-\kappa)/(p-1)\). For a nonempty category this is at least \(1/p\), and for \(p>2r\) it is at least \(1/2\). A leaf returns its supplied reference reduced modulo \(p^a\). The depth terminal uses HNF and returns the ideal, not merely the depth vector.

Factor and remove all prime powers with base at most
\[
                              Y=\lceil8rL\rceil .
 \tag{7}
\]
Trial division or a prime sieve to this numerical bound has polynomial cost in \(S\), since the \(r\) ideals are explicitly written. All these small-prime components use the preceding local tree directly; even its \(1/p\) rejection cost is polynomial in \(S\). The rest of the proof concerns only primes \(p>Y\).

## 2. The unfactored baseline

For \(\theta<1/r\), the baseline has local depths \(d_i=0\) for every reference. On an unfactored residual modulus \(B\), draw at integer depth \(1\) relative to \(I_1+B\mathcal O\), and reject unless every other integer depth is also \(1\).

For \(\theta>1/r\), the references have a common path through depth \(t_*\). If \(t_*<a\), their first split has \(\kappa\ge2\) occupied children, with \(\kappa\le r\). Choose the baseline exit category there, so all local depths equal \(t_*\). If \(t_*=a\), every reference is the same local point, which is the baseline. Globally, draw at integer depth \(\gcd(D_*,B)\) relative to \(I_1+B\mathcal O\), and reject unless all other integer depths equal this same known divisor.

These are factor-free operations on \(B\). At a prime, each extra exclusion removes one of at most \(r-1\) other occupied directions. In both regimes the acceptance is at least \(1-2r/p\), with the common full-depth point accepted automatically. Since \(B\) has at most \(L\) prime bases and all exceed \(Y\), total acceptance is at least
\[
       \prod_{p\mid B}(1-2r/p)
            \ \ge\ 1-\sum_{p\mid B}2r/p\ \ge\ 3/4.
 \tag{8}
\]
The accepted ideal is uniform on the product of local baseline categories. Its tilted weight is constant there. No local cluster partition on the unselected primes has been acquired or needed. The modulus \(B=1\) has the unique trivial component. These statements remain valid after any full selected prime powers are removed from \(B\).

## 3. Rare departures and exact reconstruction

Let \(B_p\) be the locally tilted count of the baseline and \(Z_p\) the total locally tilted count. Define
\[
                         u_p=(Z_p-B_p)/B_p,\qquad
                         q_p=u_p/(1+u_p).
 \tag{9}
\]
Both numbers are computable from the local tree at a supplied prime label.

First take \(\theta<1/r\). A nonbaseline point has maximum reference depth \(h\ge1\). Its sum of depths is at most \(rh\). For a fixed \(h\), it lies in an exact-depth-\(h\) shell of at least one reference, so the number of such points is at most \(r p^{a-h}\), including \(h=a\). The zero-depth baseline count is at least \(p^a/2\), by \(p>2r\). Therefore
\[
                    u_p\le2r\sum_{h\ge1}p^{-(1-r\theta)h}.
 \tag{10}
\]

Now take \(\theta>1/r\). If \(t_*<a\), the baseline count is at least \(p^{a-t_*}/2\) and its tilted weight per point is \(p^{r\theta t_*}\). Leaving the common path at depth \(t_*-h<t_*\) gives equal reference depths, with relative tilted count at most \(2p^{-(r\theta-1)h}\).

A point that continues past the common branch belongs to one proper first-child cluster of references. At maximum depth \(t_*+h\), the total increase in reference depths is at most \((r-1)h\). Its possible points are covered by at most \(r\) exact-depth shells, totaling at most \(r p^{a-t_*-h}\). Thus their relative tilted count is at most \(2r p^{-[1-(r-1)\theta]h}\). If \(t_*=a\), only the downward common-path shells occur, with the same or smaller bound. In both regimes, with \(z=p^{-\varepsilon}\),
\[
 u_p\le\frac{2(r+1)z}{1-z},\qquad
 q_p\le\min(1,2(r+1)p^{-\varepsilon}),\qquad
 1-q_p\ge\frac{1-p^{-\varepsilon}}{2(r+1)}.
 \tag{11}
\]
These bounds include repeated reference ideals.

Apply the prime-selection theorem to the independent departures \(q_p\) on the residual modulus. It supplies the actual selected prime labels. At each one, select a nonbaseline category with probability proportional to its tilted count and draw the physical ideal within that category. On the remaining component use Section 2. Combine the known small-prime components, the selected components and the baseline component by CRT/HNF. At every prime this is exactly the baseline/nonbaseline mixture with probabilities \(B_p/Z_p\) and \(1-B_p/Z_p\); local categories then have their required relative weights. Consequently the final ideal has law (2).

All category counts have polynomial bit length. Moreover \(\theta r<r/(r-1)\le2\), so every local log-weight has magnitude \(O(L)\). Rational powers are evaluated by elementary-function absolute enclosures in lazy comparisons. Formula (11) supplies a polynomial-bit guard for every complement product: its negative logarithm is at most
\[
                   O\!\left(L(\log(r+1)+\log(2/\varepsilon))\right).
 \tag{12}
\]
The rational \(\varepsilon\) has polynomial written length in the original \(\theta,r\).

The prime-tree invoice sums discovery cost \(E(P)=\exp(O((\log P)^{2/3}(1+\log\log P)^{1/3}))\) against band envelopes at most \(\min(1,C r L P^{-\varepsilon})\). The same maximum and geometric-tail estimate as in the two-reference source gives (4), with the numerical multiplier \(rL\), the finite local trees, small-prime processing and baseline rejection absorbed in \(\operatorname{poly}(S)\). There is no \(S^r\) baseline inventory or hidden factorization of the common-depth divisor.

## 4. What occurs at the first critical sum

Set \(\theta=1/r\), and let \(C\) be the full prime-power support of \(D_*\) in \(b\), acquired by repeated gcd saturation. The known small-prime components from (7) can first be processed directly.

On \(b/C\), the references split already modulo every prime, so every first-child cluster is proper. The upper-shell argument still applies with exponent \(1/r\), while the zero-depth baseline is acquired as before. Thus this component is sampled in expected cost \(\exp(O(r^2\log(2r)))\operatorname{poly}(S)\). If the factors of \(C\) are supplied, explicit local trees complete the entire critical law at this same invoice.

Conversely, a normalized critical joint sampler reveals factors of the unknown common component. For \(p^a\Vert C\) with \(p>Y\), all references agree through depth \(t_*\ge1\). When \(t_*<a\), the common-branch exit category, divided by the zero-depth weight \(p^a\), has relative weight \(1-\kappa/p\ge1/2\). Every point outside the zero-depth category has positive depth relative to \(I_1\), so \(\Pr(d_1>0)\ge1/3\). When \(t_*=a\), the zero and full-depth weights are equal, giving the stronger lower bound \(1/2\).

In every case the single point \(d_1=a\) has tilted weight at most \(p^a\), since each of its \(r\) reference depths is at most \(a\) and \(\theta=1/r\). The zero-depth category already has weight \(p^a\). Hence \(\Pr(d_1=a)\le1/2\). Independent local choices at two distinct primes of \(C\) therefore give a proper nontrivial \(\gcd(D_1(I),C)\) with probability at least \(1/6\). Primality and integer perfect-power tests handle single-prime-base components; after a split, project the references to each smaller modulus and repeat.

For fixed \(r\), this is a polynomial relative equivalence between sampling the critical law and factoring its common-support component, in the supplied-reference interface. For growing \(r\), the stated \(\exp(O(r^2\log(2r)))\) cost on the transverse component must also be retained. No critical sampler follows by taking a limit of (4).

## 5. Growing the list does not supply depth visibility for free

The upper parameter interval has raw width \(1/[r(r-1)]\). The cost uses the weighted slopes in (3), whose largest possible minimum is
\[
           \varepsilon_{\max}=\frac1{2r-1},
           \qquad \theta=\frac2{2r-1}.
 \tag{13}
\]
Writing \(\ell=\log b\) and \(Q=\ell^{1/4}(\log\ell)^{3/4}\), a sufficient quarter-budget condition is \(\varepsilon\gtrsim(\log\ell/\ell)^{1/8}\), together with \(\operatorname{poly}(S)\le\exp(O(Q))\). In the upper interval this requires \(r=O((\ell/\log\ell)^{1/8})\) under the displayed uniform invoice. The lower interval can have a constant margin even for longer written lists.

There is a precise limitation on the depth-based receiver, separate from acquisition. Let \(b=pq\) be squarefree and balanced. Compute every mutual depth of the written reference pool. Any value strictly between \(1\) and \(b\) is already a factor. Until that happens, the references partition into globally identical groups, and different groups are transverse at both primes. Let their multiplicities be \(m_1,\ldots,m_g\), summing to \(r\).

At a prime \(p\), the local law then has weight \(p^{m_j\theta}\) on the reference line of group \(j\), and weight one on the other \(p+1-g\) lines. In the lower interval, \(m_j\theta\le r\theta=1-\varepsilon\). In the upper interval with \(g\ge2\), \(m_j\le r-1\), so \(m_j\theta\le(r-1)\theta\le1-\varepsilon\). Provided \(p>2r\), the chance of hitting any reference line is at most \(2r p^{-\varepsilon}\). With \(g=1\) in the upper interval, the chance of departing from the common reference line is \(1/(1+p^{r\theta-1})\le p^{-\varepsilon}\).

Accordingly, a draw exposes a proper factor through one of its depths \(D_i\) with probability at most
\[
                         O\!\left(r(p^{-\varepsilon}+q^{-\varepsilon})\right).
 \tag{14}
\]
The bound is uniform over the supplied references satisfying the no-prior-exposure condition. It remains valid conditionally on an adaptive history for a fresh draw whose listed references have passed those same checks. It concerns these depth outputs; it is not a lower bound for arbitrary arithmetic applied to the ideal coordinates.

For the sufficient quarter-budget margins above and quarter-sized written lists, (14) is exponentially smaller than \(\exp(-O(Q))\) on balanced inputs. A quarter-sized number of such depth tests therefore does not close the factoring target by this probability estimate. More elaborate scalar contractions or other uses of the physical ideal are outside this statement. The positive result is the exact jointly tilted ideal law with its explicit uniform cost, not an all-input factoring algorithm.

This extension uses the paired discussion's common-branch baseline and the independently reviewed two-reference and prime-tree sources. It uses no numerical experiment.
