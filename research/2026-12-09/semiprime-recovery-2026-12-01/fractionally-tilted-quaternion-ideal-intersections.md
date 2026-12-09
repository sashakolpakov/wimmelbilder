# Prescribed and fractionally tilted quaternion-ideal intersections

Let \(b\ge3\) be odd, and let \(\mathcal O\) be the Hurwitz quaternion order. An integral left ideal has norm \(\operatorname N(I)=\sqrt{[\mathcal O:I]}\). Call a norm-\(b\) ideal **cyclic** when, at each \(p^a\Vert b\), its reduction in \(M_2(\mathbb Z/p^a)\) is the left ideal whose rows lie in one primitive rank-one direct summand. Equivalently its additive quotient has invariant factors \(1,1,b,b\). The ideal is supplied by a rank-four integer basis in a fixed Hurwitz basis. All costs charge its written bit length. No factorization of \(b\) is supplied.

There are two acquired operations. Given a cyclic \(I_0\) and **any supplied divisor** \(D\mid b\), one can sample uniformly among cyclic norm-\(b\) ideals \(I\) satisfying \(\operatorname N(I+I_0)=D\), in polynomial expected bit work. One can also sample the law
\[
 \Pr(I)=\frac{\sqrt{\operatorname N(I+I_0)}}{\sum_{\operatorname N(J)=b,\ J\ {\rm cyclic}}\sqrt{\operatorname N(J+I_0)}}. \tag{1}
\]
Its expected bit cost is polynomial as well, but some rare paths perform a long verified factor search. This does not acquire a cheap draw conditioned on revealing a proper factor. Both laws hold for every supplied current \(I_0\), including an ideal chosen from earlier history.

## 1. An unfactored prescribed-depth terminal

Compute \(K_D=I_0+D\mathcal O\) and the additive lattice
\[
 \Lambda_D=\{g\in\mathcal O:I_0g\subseteq K_D\}. \tag{2}
\]
It contains \(b\mathcal O\). Membership of each of the four products of an \(I_0\)-basis element with a variable quaternion gives four integral congruences. Thus a fixed-size integer kernel/Hermite-normal-form computation constructs \(\Lambda_D\). Smith normal form of the inclusion \(b\mathcal O\subseteq\Lambda_D\) then samples a uniform class \(g\in\Lambda_D/b\mathcal O\), using four independent bounded uniform integers. These are additive lattice computations; neither step factors \(b\) or \(D\).

Reject unless \((\operatorname{Nm}(g),b)=1\). For a passing class form
\[
 I=I_0g+b\mathcal O
\]
by Hermite normal form, and reject unless \([\mathcal O:I+I_0]=D^2\). Keep **the same \(D\)** throughout these retries. The second test uses an exact determinant/index, not an approximate square root. The output is a cyclic norm-\(b\) ideal.

Here is the local law and its acceptance proof. Put \(R=\mathbb Z/p^a\) and \(j=v_p(D)\). In coordinates sending the distinguished row of \(I_0\) to \((1,0)\), (2) says precisely
\[
                         g_{12}\equiv0\pmod{p^j}. \tag{3}
\]
For an invertible \(g\), the sum-ideal depth equals \(\min(v_p(g_{12}),a)\). For \(j=0\), acceptance requires \(g_{12}\) to be a unit and the second row to be independent of the first modulo \(p\), of probability \((1-1/p)^2\). For \(0<j<a\), the quotient \(g_{12}/p^j\), \(g_{11}\), and \(g_{22}\) must be units, of probability \((1-1/p)^3\). For \(j=a\), only \(g_{11},g_{22}\) must be units, again giving \((1-1/p)^2\). The uniform additive quotient in (2) has independent local laws by the Chinese remainder theorem, so total acceptance is at least
\[
 \prod_{p\mid b}(1-1/p)^3\ge(1+\log_2 b)^{-3}. \tag{4}
\]
For the last bound, the \(i\)-th smallest distinct prime is at least \(i+1\); consequently \(\prod p/(p-1)\le\omega(b)+1\le1+\log_2 b\).

Every invertible local matrix leading to a specified projective row has the same number of preimages, the size of its stabilizer. Restriction (3) and the exact-depth test depend only on that row. Therefore the retained row is uniform among those of depth \(j\). The independent local conclusion proves the asserted global conditional uniformity. This argument uses local coordinates only in the proof: the algorithm implements (2) without constructing a splitting or knowing a prime divisor. In particular, \(D=1\) and \(D=b\) are included.

## 2. The exact local counts and fractional law

Over \(\mathbb Z/p^a\), there are \(p^{a-1}(p+1)\) primitive projective rows. Relative to \((1,0)\), the numbers at depth \(j\) are
\[
 c_{p,a}(0)=p^a,\qquad
 c_{p,a}(j)=(p-1)p^{a-j-1}\quad(1\le j<a),\qquad
 c_{p,a}(a)=1. \tag{5}
\]
Indeed depth zero has a unit second coordinate and can be written uniquely as \((u,1)\); positive depth has the form \((1,p^j u)\) with \(u\) a unit modulo \(p^{a-j}\); the terminal row is \((1,0)\). Write \(C_b(D)=\prod_{p^a\Vert b}c_{p,a}(v_p(D))\).

To obtain (1), independently choose each local depth with unnormalized weights
\[
 w_{p,a}(0)=1,\qquad
 w_{p,a}(j)=(1-1/p)p^{-j/2}\quad(1\le j<a),\qquad
 w_{p,a}(a)=p^{-a/2}. \tag{6}
\]
These are \(c_{p,a}(j)p^{j/2}/p^a\). If \(S_{p,a}=\sum_{j=0}^a w_{p,a}(j)\), the resulting pattern law is
\[
 \Pr(D)=\frac{C_b(D)\sqrt D}{b\prod_{p^a\Vert b}S_{p,a}}. \tag{7}
\]
Draw this pattern by the factor-free-in-input algorithm of the next section, then apply Section 1 with that fixed \(D\). Dividing (7) by the \(C_b(D)\) equally likely outputs proves (1), with normalizer \(b\prod S_{p,a}\). Neither the product nor its prime factors must be evaluated to execute the sampler.

For squarefree \(b\), (6) is simply \((1,p^{-1/2})\), so
\[
 \Pr(D=d)=\frac{d^{-1/2}}{\sigma_{-1/2}(b)},\qquad
 \Pr(I)=\frac{\sqrt{\operatorname N(I+I_0)}}{b\sigma_{-1/2}(b)}. \tag{8}
\]
At prime powers, the intrinsic ideal tilt uses (6), not the bare \(d^{-1/2}\) divisor law. The latter can also be sampled by replacing (6) with \(p^{-j/2}\), using the same gates and terminal, but then its ideal weights are \(d^{-1/2}/C_b(d)\); these coincide with a square-root ideal tilt only in the squarefree case. Sampling any of these laws does not supply its normalizer as a scalar reading.

## 3. Revealing factors only on rare opened ranges

This is the prime-range construction of [the product-congruence sampler](../sampling-product-congruences-by-prime-size.md), specialized to (6). Its short proof is included because the expensive paths are essential to the contract. Let \(L=\lceil\log_2(2b)\rceil\). If \(\theta_p\) is the probability of a positive depth at \(p\), then for every odd prime
\[
 \theta_p\le\sum_{j\ge1}p^{-j/2}
       =\frac{p^{-1/2}}{1-p^{-1/2}}<3p^{-1/2}. \tag{9}
\]
For each dyadic prime range \([R,2R)\), \(R=2^v\le b\), open an independent gate with rational probability
\[
 h_R=\min\{1,\,3L\,2^{-\lfloor v/2\rfloor}\}.
\]
The true probability \(u_R\) of at least one active prime in that range is at most \(\min(1,3L/\sqrt R)\le h_R\). A closed gate sets all its depths to zero. On an open gate, find all prime factors of \(b\) in the range and their complete exponents, then compute the finite local probabilities (6). With probability \(u_R/h_R\) sample these independent depths conditional on at least one being positive; otherwise return the empty pattern. One implements the conditional choice by selecting the first active prime and then drawing the later local depths independently. Thus each range has exactly its required law, and the ranges remain independent. The selected prime powers give a factored \(D\).

The verified factorial-tree search finds all prime factors up to \(Y\) in \(O(\sqrt Y\operatorname{poly}(L))\) bit work. Explicitly, form \(\prod_{i=1}^{A}(z+i)\) modulo the remaining cofactor with \(A=\lceil\sqrt Y\rceil\), evaluate at \(0,A,\ldots,(A-1)A\) by product/remainder trees, and scan the first nonunit block. The first nonunit positive integer is a prime factor. Remove its entire power and restart; there are at most \(L\) restarts. Alternatively, running through \(\sqrt b\) factors \(b\), with any remaining cofactor prime. An opened range can therefore be priced by
\[
       \min(\sqrt R,b^{1/4})\operatorname{poly}(L). \tag{10}
\]
It opens with probability at most \(6L/\sqrt R\). The product of this probability and (10) is polynomial in \(L\), both below and above \(R=\sqrt b\). Summing the \(O(L)\) ranges proves polynomial **expected** work, including opened ranges with no retained prime.

All local sums have at most \(L+1\) positive terms. Their square roots and finite products have certified real enclosures in polynomial bit work. Nonzero local incidences are at least a fixed constant times \(b^{-1/2}\), and first-success probabilities have polynomial logarithmic height. Positive-sum categorical choices and exact coins use successive enclosures and independent fair bits; ambiguity probabilities decay geometrically with requested precision. This prices their expected bit work without an oracle for a real comparison. The output divisor and each ideal basis have polynomial written size. The rare factor searches, rather than precision or output size, are the long paths.

## 4. Initial ideals and squarefree specialization

The main theorem accepts a verified cyclic \(I_0\). Its additive invariant factors and left-ideal closure can be checked with fixed-size exact arithmetic. If an initial ideal is needed, the unconditional [Pollack–Treviño four-square algorithm](https://campus.lakeforest.edu/trevino/finding4squares.pdf), Section 4, supplies an integral quaternion \(\alpha\) of norm \(b\) in expected polynomial bit work. If its four-coordinate gcd exceeds one, it is a verified proper divisor of \(b\). Otherwise \(\alpha\) is primitive, and locally its matrix has Smith form \((1,p^a)\); hence \(I_0=\mathcal O\alpha\) is cyclic. Thus one obtains a factor or a valid initial ideal. For squarefree \(b\), every norm-\(b\) representation is primitive and every norm-\(b\) ideal is cyclic.

A uniform cyclic norm-\(B\) ideal is also acquired from any supplied one \(K\): draw \(g\) uniformly modulo \(B\), reject nonunits, and return \(Kg+B\mathcal O\). The modular-unit acceptance is
\[
 \prod_{p\mid B}(1-1/p)(1-1/p^2)
 \ge\frac{1}{2(1+\log_2 B)}.
\]
Here \(\prod_{p\mid B}(1-p^{-2})\ge\prod_{n\ge2}(1-n^{-2})=1/2\). This extends the ideal part of the [uniform squarefree-semiprime shell source](uniform-four-square-and-orthogonal-twins.md); it does not assert uniformity over all norm-\(B\) ideals at prime powers. The supplied-\(D\) terminal already avoids needing a new seed or a factorization at \(B\).

For squarefree \(b\), an equivalent implementation sets \(I_D=I_0+D\mathcal O\), \(B=b/D\), and \(K_B=I_0+B\mathcal O\). Draw a uniform norm-\(B\) ideal \(J\), keeping \(D\) fixed while rejecting until \(\operatorname N(J+K_B)=1\), then output \(I_D\cap J\). Its acceptance is \(\prod_{p\mid B}p/(p+1)\ge(1+\log B)^{-1}\). This is the same conditional law as Section 1; it is not used to extend squarefree sum/intersection formulas silently to higher powers.

## 5. Useful-output scope

If \(b=pq\) is a balanced product of distinct odd primes, (8) gives
\[
 \Pr(1<D<b)=\frac{\sqrt p+\sqrt q}{(1+\sqrt p)(1+\sqrt q)}
                  =\Theta(b^{-1/4}). \tag{11}
\]
Thus repeated independent tilted draws followed by the norm-sum gcd provide a numerical \(b^{1/4}\operatorname{poly}(\log b)\) expected invoice, not \(L_b[1/4,O(1)]\). The work of a draw is allowed to depend on its output: its rare active-prime paths can already reveal the factor. Dividing unconditional expected trial work by (11) is valid for fresh repetitions, but conditioning on that rare event cannot retain the unconditional work bound. No useful orthogonal-twin law or small-known-norm rotation closure is inferred.

ROOT and the companion proposed the prescribed-depth and fractional-mixture refinements. The convex-integer reviewer independently checked the local counts, lattice terminal and acceptance constants before this draft. The rare-range source supplies the new arithmetic operation; the older independent-rotation bounds are not applied to an adaptively supplied current ideal. No target instance, numerical experiment, or factoring run was used.
