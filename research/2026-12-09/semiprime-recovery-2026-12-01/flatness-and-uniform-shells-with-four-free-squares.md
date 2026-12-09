# Flatness and exact uniform shells with four free squares

Let \(G_0\) be a written positive-definite integral Gram matrix of rank \(r\), let \(N\ge0\) be binary, and put \(L=\lceil\log_2(N+1)\rceil+1\). There is an exact uniform sampler on
\[
 \mathcal S=\{(z,x)\in\mathbb Z^r\times\mathbb Z^4:
                       z^TG_0z+\|x\|^2=N\}                       \tag{1}
\]
with expected bit work \((r+1)^{O(r)}\operatorname{poly}(H,L)\), where \(H\) includes the written matrix and its ordinary entry bit heights. The output uses the supplied lattice coordinates. The rank and all output coordinates are charged. No factorization, shell count, or mixing premise is supplied.

The four free, orthogonal, unit-coordinate squares in (1) are an explicit hypothesis. This theorem does not sample arbitrary lattice shells without that summand or infer a useful factor-readout probability. For \(N=0\), output zero; for \(r=0\), use the published [exact full four-square source](primitive-seeds-and-uniform-four-square-conditionals.md), 11557 bytes / SHA256 75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053. That source also gives the final completion below. The [integer-sphere source](uniform-integer-sphere-sampling-in-variable-dimension.md), 11158 bytes / SHA256 9726a03973ed647340925a2f457cb2026370237c6392becfac12e5b8198df6ee, gives a stronger polynomial-rank cost for \(G_0=I\); we reuse its exact random-bit ball construction.

## 1. Paid geometry and a disjoint tree

We use exact shortest and closest vectors and the complete Voronoi relevant-vector list in \(2^{O(s)}\operatorname{poly}(\text{input height})\) bit work at rank \(s\). [Micciancio--Voulgaris, revision 1](https://eccc.weizmann.ac.il/report/2010/014/revision/1/download/), Theorem 5.4 and Corollaries 5.5--5.6, printed pages 20--21, give these operations; page 7 states the bit model and page 5 the ellipsoidal extension. Rational Gram inputs use the same exact inner products and comparisons. There are at most \(2(2^s-1)\) relevant vectors. We also use
\[
                  \mu(\Lambda)\lambda_1(\Lambda^*)\le s/2,       \tag{2}
\]
where \(\mu\) is covering radius: [Banaszczyk, Theorem (2.2), printed page 632](https://paperzz.com/doc/7332762/new-bounds-in-some-transference-theorems-in-the-geometry-of), with the dual lattice substituted; rank one is immediate. No covering radius is computed.

A node is an injective affine parameterization
\[
 z=a+Bu,\quad u\in\mathbb Z^s,\qquad
 m(u)=N-(a+Bu)^TG_0(a+Bu)
     =R^2-(u-c)^TG(u-c),                                       \tag{3}
\]
with integral \(a,B\), \(G=B^TG_0B\), and rational \(c,R^2\) found by completing the square. Initially \(a=0,B=I,s=r\). Always \(R^2\le N\), and \(m\) is integer-valued at every integer \(u\).

At dimension zero retain the point if its integer residual \(m\ge0\), and otherwise discard it. At positive dimension discard \(R^2<0\). If \(R^2=0\), check exactly whether \(c\in\mathbb Z^s\); retain that single point if so, otherwise discard. Zero-radius balls are never sent to a continuous sampler.

For \(s>0,R^2>0\), find a shortest nonzero dual vector, represented by a primitive \(v\in\mathbb Z^s\), with squared length \(\lambda_*^2=v^TG^{-1}v\). If
\[
                         R\lambda_*\le64s^2,                   \tag{4}
\]
branch over all integers \(j\) satisfying \(|j-v^Tc|\le R\lambda_*\). There are at most \(128s^2+1\) such integers; exact square comparisons acquire the endpoints. A unimodular completion or Smith form parameterizes \(v^Tu=j\) by an affine copy of \(\mathbb Z^{s-1}\). Substitute into (3) and continue. These branches are disjoint, cover every integer point of the node, and leave no additional inequality to be imposed on a later ball.

If (4) fails, stop with a thick leaf. Equation (2) gives
\[
 \mu<R/(128s),\qquad R_+=R(1+1/(128s)),\qquad
 E=\frac{\operatorname{vol}_s B(R_+)}{\sqrt{\det G}}.            \tag{5}
\]
The tree has \((r+1)^{O(r)}\) nodes and depth at most \(r\). All branch decisions use rational squared lengths; no numerical whitening accuracy enters them.

The invoice includes affine transformations. At a node of bit height \(h\), a shortest dual vector has coordinate bit length polynomial in \(s,h\), by comparing its length with a basis vector and bounding the inverse Gram. Integer kernel bases, affine solutions, Gram products, centers and radii have height at most \(s^{O(1)}(h+L+1)\). Through at most \(r\) levels this gives \((r+1)^{O(r)}(H+L+1)\) bits, still within the stated work. The same bound covers output coordinates and subsequent scalar guards.

## 2. Affine 2-adic content and a thick-leaf count

At a thick leaf write the integer-valued quadratic in its Mahler basis:
\[
 m(u)=C+\sum_i A_i u_i+\sum_i D_i\binom{u_i}{2}
                                  +\sum_{i<j}D_{ij}u_i u_j.    \tag{6}
\]
Here \(C=m(0)\), \(A_i=\Delta_i m(0)\), \(D_i=\Delta_i^2m(0)\), and \(D_{ij}=\Delta_i\Delta_jm(0)\). The coefficient of \(\binom{u_i}{2}\) is the full second difference, not half of it. Let \(a_2\) be the minimum 2-adic valuation of these coefficients, with zero assigned infinite valuation, and put
\[
                              W=R^2/2^{a_2}.                   \tag{7}
\]
At positive dimension some quadratic coefficient is nonzero, so \(a_2\) is finite. Every integer residual is divisible by \(2^{a_2}\).

Write \(u_i=\epsilon_i+2\eta_i\pmod4\) with binary digits. Then \(u_i\bmod2=\epsilon_i\) and \(\binom{u_i}{2}\bmod2=\eta_i\). Consequently \(m(u)/2^{a_2}\bmod2\) is a nonzero multilinear Boolean polynomial of degree at most two in these \(2s\) bits. Its distinct constant, linear, second-bit and mixed coefficients cannot cancel. A present mixed coefficient gives an odd sum over the four assignments to its two bits, for every assignment of the remaining bits; an affine nonconstant function is one on half the inputs. Thus at least one quarter of the \(4^s\) classes have exact residual valuation \(a_2\). No classes are enumerated.

Each such coset of \(4\Lambda\) has covolume \(4^s\sqrt{\det G}\) and covering radius at most \(4\mu\). Put \(R_0=R\sqrt{1-1/(2s)}\). Voronoi volume comparison, summed over the good classes, gives at least
\[
 \frac{\operatorname{vol}B(R_0-4\mu)}{4\sqrt{\det G}}
 \ge\frac E4\left(1-\frac{69}{128s}\right)^s
 \ge\frac{59E}{512}>\frac E{16}                                \tag{8}
\]
good inner points. Use \(R_0/R\ge1-1/(2s)\), \(4\mu/R\le1/(32s)\), \(R_+/R=1+1/(128s)\), and Bernoulli's inequality. This includes \(s=1\). These points satisfy
\[
                 m(u)\ge R^2/(2s)>0,\qquad v_2(m(u))=a_2.       \tag{9}
\]
The positive count forces an integer residual at least \(2^{a_2}\), so \(R^2\ge2^{a_2}\) and \(W\ge1\). There is no unverified small-\(W\) branch.

For a supplied affine lattice ball with a certified centered basis-cell radius at most \(R/(128s)\), the same lemma and the proposal below work with basis-cell rounding. The general algorithm obtains its cover from the tree.

## 3. A Jacobi ticket without a divisor sum

For any candidate with residual \(m>0\), write \(m=2^v o\), \(o\) odd, and set \(c_v=1\) if \(v=0\), \(c_v=3\) otherwise. Jacobi's formula is
\[
                            r_4(m)=8c_v\sigma(o).              \tag{10}
\]
Choose \(j\) uniformly from \(0,\ldots,L-1\) and an integer \(D\) uniformly in \([2^j,2^{j+1})\). Reject unless \(D\mid o\), then accept with rational probability
\[
                         \frac{c_vo}{3W}\frac{2^j}{D}.         \tag{11}
\]
At a thick leaf \(v\ge a_2\) and \(o\le R^2/2^{a_2}=W\), so this probability is at most one. All divisors of \(o\le N\) occur in the bands. The ticket's mean acceptance is exactly
\[
 \frac{c_vo}{3LW}\sum_{D\mid o}\frac1D
                      =\frac{r_4(m)}{24LW}.                    \tag{12}
\]
For \(m=0\), use the rational coin \(1/(24LW)\), consistent with \(r_4(0)=1\). Each ticket uses only divisibility, valuation, and rational arithmetic of charged bit height. Neither \(\sigma(o)\) nor a factorization is evaluated.

On the good inner points in (9), \(o\ge W/(2s)\), so (12) is at least \(1/(6Ls)\). For a retained point leaf set \(E=\widehat E=1\), and set \(W=o\) if its residual is positive, \(W=1\) if it is zero. Apply the same ticket. Its acceptance is at least \(1/(3L)\) in the positive case and exactly \(1/(24L)\) in the zero case.

## 4. One proposal per chosen leaf and the exact law

At every thick leaf acquire a positive dyadic rational
\[
                            E\le\widehat E\le4E.               \tag{13}
\]
Section 5 prices this computation and the exact real coin of probability \(E/\widehat E\). Give each leaf the rational weight \(W\widehat E\); let \(A\) be the sum of these weights. Choose a leaf with probability \(W\widehat E/A\), by exact integer/rational sampling.

For a thick leaf, first make the \(E/\widehat E\) coin. If it rejects, restart globally. If it accepts, draw exactly one continuous uniform point \(X\) from the radius-\(R_+\) ball centered at \(c\) in the \(G\) metric. Round \(X\) to its nearest point \(u\in\mathbb Z^s\) in that metric. If \(m(u)<0\), restart globally. Otherwise make ticket (11)--(12), with its \(m=0\) convention. There is no internal retry to turn this proposal into a uniform lattice-ball sample. For a point leaf simply use its unique point and ticket.

Every Voronoi cell whose center lies in the radius-\(R\) ball lies wholly inside the expanded ball, because its radius is at most \(\mu<R_+-R\). Its volume is \(\sqrt{\det G}\). Hence each such point has exactly probability \(1/E\) under the single continuous proposal. Combining leaf selection, its real coin, and its ticket gives each prefix probability
\[
 \frac{W\widehat E}{A}\frac E{\widehat E}\frac1E
                    \frac{r_4(m)}{24LW}
                      =\frac{r_4(m)}{24LA}.                    \tag{14}
\]
The same formula holds at a point leaf. After acceptance, independently draw a uniform signed, ordered four-square representation of \(m\), using the frozen terminal. Thus every full vector in (1) has probability \(1/(24LA)\) in one attempt. The disjoint tree gives each prefix exactly one owner, so eventual output is exactly uniform.

For a thick leaf, (8), (12), and (13) give conditional acceptance at least
\[
                \frac14\frac1{16}\frac1{6Ls}
                              =\frac1{384Ls}.                  \tag{15}
\]
Point leaves accept with probability at least \(1/(24L)\). Therefore any rational mixture of the leaf weights has acceptance at least \(1/(384L\max(1,r))\). A thick leaf is nonempty by (8); the other surviving leaves are explicit points. The original problem has a surviving leaf because \(z=0\) is feasible. The construction would also detect emptiness for an integral affine starting coset by the absence of surviving leaves.

## 5. Exact random-bit rounding, scalar guards, and total cost

Only the rounded prefix is output; an ideal exact-real sampling oracle is unnecessary. The sphere source's paired Box--Muller construction gives independent standard normals \(Z_1,\ldots,Z_{s+2}\) from fair-bit streams and the uniform Euclidean ball point
\[
 Y=R_+\frac{(Z_1,\ldots,Z_s)}
                   {\sqrt{Z_1^2+\cdots+Z_{s+2}^2}}.
\]
If \(C^TC=G\), put \(X=c+C^{-1}Y\). A rational \(LDL^T\) factorization followed by scalar square roots provides certified enclosures for this map. Input and inverse-matrix heights bound the conditioning by \(2^{\operatorname{poly}(s,h)}\), with the node height \(h\) already charged. As in the sphere source, at refinement stage \(t\) guard each logarithmic input away from 0 and 1 by \(2^{-t}\), and use \(\operatorname{poly}(s,h,L)+O(t)\) fractional guard bits, with a sufficiently large fixed coefficient on \(t\). Failed stream guards have probability \(O(s2^{-t})\); outside them the resulting physical error can be made at most \(2^{-\operatorname{poly}(s,h,L)}2^{-t}\). Certified log, trigonometric, and square-root evaluations have polynomial bit cost at this precision. The paired normal construction supplies a lower bound on its normalizing denominator on each guarded stage.

Precompute all Voronoi relevant vectors \(w\in\mathbb Z^s\). At a stage, choose a rational point \(q\) in the enclosure for \(X\), run exact rational-input CVP to get \(u\), and certify, for every relevant \(w\), the strict inequalities
\[
                    2w^TG(X-u)<w^TGw.                         \tag{16}
\]
If every inequality holds throughout the enclosure, return \(u\); otherwise refine. The complete relevant list makes this a correct certificate for the exact nearest point. Ties are a null event.

Here is a quantitative termination guard without enumerating translated cells. Let
\[
 h_w=\gcd_{\mathbb Q}((Gw)_1,\ldots,(Gw)_s)>0,\qquad
 \delta_w=h_w/\sqrt{w^TGw}.
\]
For integral \(G\) the first quantity is just the positive integer gcd. Translated facets with normal \(w\) lie in parallel hyperplanes with physical spacing \(\delta_w\), since \(w^TGu\in h_w\mathbb Z\). A projection of a uniform radius-\(R_+\) ball has density at most \(C\sqrt{s}/R_+\). Counting these parallel planes inside its projection interval therefore gives, for \(0<\epsilon\le R_+\),
\[
 \Pr\{\operatorname{dist}(X,\text{Voronoi boundaries})\le\epsilon\}
 \le C\sqrt{s}\,\epsilon
                      \sum_w(1/R_++1/\delta_w).                 \tag{17}
\]
Using whole hyperplanes only enlarges the event. The list has \(2^{O(s)}\) members. A relevant vector has length at most \(2\mu\), and its coordinate heights are polynomial in the Gram height; thus the logarithm of the prefactor in (17) is polynomial in \(s,h,L\). At physical enclosure error \(\epsilon\), failure of (16) can only persist within a constant multiple of \(\epsilon\) of a boundary. Choose the fixed height guard to absorb this prefactor. The unresolved probability after stage \(t\) is then \(O((s+1)2^{-t})\), including failed stream guards. Summing polynomial stage costs against this tail proves \(2^{O(s)}\operatorname{poly}(s,h,L)\) expected bit work for one exact rounded proposal.

The scalar \(E\) is also paid:
\[
 E=\frac{\pi^{s/2}R_+^s}
              {\Gamma(s/2+1)\sqrt{\det G}}.                    \tag{18}
\]
The gamma factor at an integer or half-integer is a factorial expression and a power of \(\sqrt\pi\). Its logarithmic scale, \(\log E\), has polynomial bit height in \(s,h,L\). Range reduction and certified elementary arithmetic give a constant relative enclosure, from which a dyadic upper bound satisfying (13) is found. Further relative refinement evaluates \(E/\widehat E\in[1/4,1]\) to absolute error \(2^{-t}\) in polynomial work in \(s,h,L,t\). Compare these enclosures with successive bits of an independent uniform stream. The unresolved probability is \(O(2^{-t})\), so this real coin has polynomial expected bit cost. No enormous unscaled volume is written as an ordinary integer. The chosen dyadic exponent and all rational weights \(W\widehat E\) have the charged ordinary bit length.

There are \((r+1)^{O(r)}\) rational leaf weights; a common denominator and integer prefix sums acquire exact leaf selection within the same budget. Equation (15) bounds the expected number of attempts by a polynomial in \(L,r\). Attempt work can correlate with acceptance: the renewal identity still divides the mean one-attempt work by its success probability. The full four-square terminal is invoked only after a prefix accepts and has input at most \(N\). Combining the tree, guards, rejection bound and terminal proves the advertised \((r+1)^{O(r)}\operatorname{poly}(H,L)\) expected bit invoice and exact uniformity.

## 6. Scope of adding four unit directions

Adding the summand does not automatically enlarge a lattice's discriminant-action image. In a positive integral lattice, distinct norm-one directions are mutually orthogonal. They split off as \(K=\mathbb Z^a\perp K_0\), where \(K_0\) has no norm-one vector. Every automorphism of \(K\perp\mathbb Z^4\) preserves the span of all norm-one vectors and restricts to an automorphism of \(K_0\). Its action on the discriminant group is therefore already an action of \(\operatorname{Aut}(K)\), and the reverse inclusion is immediate. Thus (1) is a new shell source with an explicit summand, not a mixed-discriminant-action or frame-success theorem.

ROOT proposed the flatness tree, covering-radius threshold, and rationally dominated leaf mixture. The convex-integer reviewer assembled the geometric and sampling proof; the beta support reviewer checked the affine Mahler content, tickets and leaf normalization, and the analytic reviewer supplied the translated-facet exact-bit guard. The earlier sphere source and full four-square terminal remain unchanged. No arithmetic target, simulation, or lattice experiment was run.
