# Shifted-frequency prefix vectors and ternary sampling

Arbitrary rational additive carriers do not retain the sparse-prefix conclusion of the zero-centered Fourier theorem. They do retain a compact representation by sparse entries and a few explicitly evaluable inverse-phase functions on ternary residue classes. Complete sums of these functions over any further ternary prefix are acquired without enumerating that class. This gives an approximate prefix sampler when the actual vector is nonnegative and its total has a supplied positive lower bound. The inner-product reduction incorporates the companion's observation that products of supported inverse phases remain one supported inverse phase; the one-high-mode inventory below is the joint refinement developed with the root review.

## Shared source and representation

Let \(M=3^m\), \(m\ge1\), \((N,M)=1\), and \(J=3^j\), \(0\le j\le\lceil m/2\rceil\). Supply a compact weight \(F\) under the [balanced-window Fourier source](../fine-balanced-windows-on-the-modular-product-graph.md), and a written list of \(R\) rational additive carriers with complex rational coefficients \(c_\ell\):
\[
 S_a=\sum_{\substack{x,y\in\mathbb Z\\xy\equiv N\ (M)\\x\equiv a\ (J)}}
 F(x,y)\sum_{\ell=1}^{R}c_\ell e(\alpha_\ell x+\beta_\ell y).
                                                                    \tag{1}
\]
Numerical degrees, grid length, seam orders, transition-width ratios and analytic-compilation prices are charged exactly as in that source. The rational frequencies cost their written bit lengths, through [the shifted compact Fourier compiler](../rational-additive-operand-marks-in-a-divisor-heat-bump.md#compact-windows-at-arbitrary-frequencies). We do not invoke that note's unrestricted-operand or small-axis conclusions here.

With \(\widehat F(\xi,\eta)=\int F(x,y)e(-\xi x-\eta y)\,dx\,dy\), the contribution of one carrier has the expansion
\[
 M^{-2}\sum_{u,v\in\mathbb Z} C_a(u,v)
   \widehat F(u/M-\alpha_\ell,v/M-\beta_\ell),\quad
 C_a(u,v)=\sum_{\substack{x\bmod M\\3\nmid x\\x\equiv a\ (J)}}
                    e_M(ux+Nv x^{-1}).                              \tag{2}
\]
For a requested joint error, acquire one retained integer rectangle for each carrier, centered near \((M\alpha_\ell,M\beta_\ell)\), with at most \(2F_0+1\) consecutive integers in either direction. Here \(F_0\ge1\) is a common numerically charged cutoff. The translated Fourier-tail bounds are uniform in the centers' fractional offsets. Assign the tails and any uniform physical-weight approximation a joint budget after charging \(\log(1+\sum_\ell|c_\ell|)\). The inequality
\[
                  \sum_{a\bmod J}|C_a(u,v)|\le\varphi(M)\le M          \tag{3}
\]
proves this joint \(\ell^1\) budget, exactly as in the [zero-centered vector source](compact-vectors-of-operand-prefix-masses.md). Fourier indices can be reduced modulo \(M\) when evaluating \(C_a\), but their actual values are retained in the shifted integrals.

For \(J\ge3\), an atom means the following exact function on prefixes:
\[
 \Phi_{q,A,B;r,L}(a)=
 {\bf1}_{3\nmid a}\,{\bf1}_{a\equiv r\ (L)}
              e_q(Aa+B a^{-1}).                                    \tag{4}
\]
Here \(q\mid M\), \(L\mid J\), and \(L=1\) means no additional residue restriction. The phase at \(q=1\) is defined to be one. Each atom we acquire is invariant under replacing the integer representative \(a\) by \(a+J\) on its support. This invariance is part of the atom contract; it is not true for arbitrary independent data in (4). The output is a list of such atoms with dyadic coefficients, together with sparse point corrections. It approximates (1) in joint \(\ell^1\) error \(\delta\). No positivity is asserted for an arbitrary complex carrier list.

## At most one dense mode per translated box

The case \(J=1\) is one scalar reading. Otherwise first check whether \(6F_0\ge M/J\). Since \(J^2\le3M\), this branch has \(J\le18F_0\) and \(M\le108F_0^2\); direct enumeration of the unit residues modulo \(M\) and the retained Fourier modes is already polynomial in the charged parameters. Below assume \(6F_0<M/J\).

Let \(T=3^s\) be the smallest power of three strictly exceeding \(2F_0\). Then \(T\le6F_0\). Each retained interval contains at most one multiple of \(T\), so each retained rectangle contains at most one pair divisible by \(T\) in both coordinates. Call it the high-valuation mode, when present. Every other pair has \(t=\min(v_3(u),v_3(v))<s\), with \(v_3(0)=+\infty\). In particular \(3^t<M/J\). The exact valuation reduction and stationary formulas of the zero-centered proof apply: each such pair emits at most \(6\cdot3^t\) prefixes, acquired by at most six stationary phase representatives in the shallow-prefix case or by explicit root lifts in the deep-prefix case.

In a translated box, the number of pairs divisible by \(3^t\) in both coordinates is at most \((2F_0/3^t+1)^2\). Therefore the low-valuation incidences per carrier are bounded by
\[
 6\sum_{t=0}^{s-1}3^t(2F_0/3^t+1)^2
 \le36F_0^2+24F_0s+18F_0\le128F_0^2.                              \tag{5}
\]
The last inequality uses \(s\le2F_0\) and \(F_0\ge1\). This estimate is independent of the centers' numerical size.

For the possible high mode set \(t=\min(v_3(u),v_3(v),m)\). If \(t=m\), its coefficient is \(M/J\) on every unit prefix. Otherwise put \(q=M/3^t\), \(A=u/3^t\), \(B=Nv/3^t\). There are three branches.

* If \(q>J^2\), ordinary stationary phase gives at most two prefix values; compute their coefficients from at most six representatives and add them to the sparse corrections.
* If \(J<q\le J^2\), put \(L=q/J\). Mixed unit/nonunit reduced coefficients give zero. Otherwise solve \(Ar^2=B\pmod L\), obtaining zero or two unit roots. The exact coefficient function is
\[
                  C_a(u,v)=(M/J)\sum_{r}\Phi_{q,A,B;r,L}(a).          \tag{6}
\]
Indeed \(x=a+Jz\) makes the inverse linear modulo \(q\), and its inner geometric sum survives precisely on these residue classes. On the support, \(A-Ba^{-2}\) is divisible by \(L\), while \(J^2\) is divisible by \(q\); hence the phase is invariant under \(a\mapsto a+J\).
* If \(q\le J\), the prefix fixes the phase modulo \(q\), and
\[
                 C_a(u,v)=(M/J)\Phi_{q,A,B;0,1}(a).                 \tag{7}
\]
This branch includes mixed valuations and small reduced moduli; no false vanishing assertion is used there.

Thus each carrier adds at most two dense atoms, along with \(O(F_0^2)\) sparse entries. The \(t=m\) branch is a constant atom. Coefficients such as \(c_\ell\widehat F/(MJ)\) are acquired with the ordinary shared integral compiler. This is a compressed formula for the vector, not a list of all its nonzero coordinates.

## Complete ball sums and atom Grams

An additional ternary prefix is a condition \(a\equiv a_0\pmod{3^v}\), \(0\le v\le j\). Its intersection with an atom's support is empty or one residue class modulo \(L'=\max(L,3^v)\); compatibility is checked modulo the smaller period. A class forcing \(3\mid a\) is empty. Let \(Q=\operatorname{lcm}(J,q)\), and put \(A'=AQ/q\), \(B'=BQ/q\). The lift invariance gives the exact identity
\[
 \frac1J\sum_{\substack{a\bmod J\\a\equiv a_0\ (3^v)}}\Phi_{q,A,B;r,L}(a)
 =\frac1Q\sum_{\substack{x\bmod Q\\3\nmid x\\x\equiv r'\ (L')}}
                  e_Q(A'x+B'x^{-1}).                               \tag{8}
\]
There are \(Q/J\) lifts of each allowed prefix on the right. This accounts for the normalization even when \(q>J\). Taking \(Q\ge J\ge3\) also retains the density of units for a constant atom; one must not replace it by modulus one with unit density one.

The restricted complete sum on the right of (8) is acquired in polynomial bit work in \(\log Q\), the numerator lengths and the requested absolute accuracy. Here is a full terminal including degenerate branches. First reduce the two numerators modulo \(Q\). If both vanish, the normalized answer is \(2/3\) when \(L'=1\), or \(1/L'\) for a compatible unit class when \(L'\ge3\). Otherwise divide their common three-power, leaving reduced modulus \(q'\) and at least one unit numerator. If \(q'\le L'\), the phase is constant on the class and its normalized value is \(L'^{-1}\) times that phase. If \(q'>L'\), the common-valuation lifting factor cancels in normalization and the answer is the restricted sum at \(q'\), divided by \(q'\). For \(L'\le\sqrt{q'}\), the thin-prefix stationary formula uses at most six labels. For \(L'>\sqrt{q'}\), linear expansion along this single class returns zero or one phase times \(1/L'\). The remaining prime-modulus case \(q'=3,L'=1\) is evaluated on its two units directly. It is not assigned the mixed-valuation vanishing rule. Hensel roots at three have unit derivative and are acquired with polynomial bit work.

For two atoms, intersect their supports and set \(Q=\operatorname{lcm}(J,q_1,q_2)\). Their normalized inner product is again one right-hand side of (8), with numerators
\[
       A=A_1Q/q_1-A_2Q/q_2,\qquad B=B_1Q/q_1-B_2Q/q_2.               \tag{9}
\]
The same holds after restricting the inner product to any additional ternary prefix. Products remain lift-invariant because each factor is. Sparse point indicators may also be treated as atoms with \(L=J\) and constant phase. Consequently the entire atom Gram matrix and its ball restrictions are acquired entrywise to absolute accuracy, with at most quadratic dependence on the number of atoms. Normalized entries have magnitude at most one. This statement supplies neither spectral relative accuracy nor a well-conditioned change of basis. Ordinary interval restrictions in the numerical order of residues are not used.

## Fixed global error and deterministic query precision

Let \(h_a\) denote the acquired compact vector, with its root-of-unity atom phases retained as exact symbolic descriptors and its scalar coefficients rounded to complex dyadics. Compile it once so that
\[
                          \sum_{a\bmod J}|h_a-S_a|\le\delta.          \tag{10}
\]
This is an absolute guarantee. It follows from (3), the shared Fourier and physical-compilation budgets, and coefficient rounding. For example, if there are \(U\) stored atoms and sparse entries, bounding the effect of each coefficient error by \(J\) times that error shows that coefficient error \(\delta/[16J(1+U)]\) suffices for its allocated part of (10). This adds only \(O(\log J+\log(1+U))\) working bits. The actual coefficient norm, input supremum bounds and carrier coefficients are included in the usual summation guards. Root-of-unity values are not rounded into a separate array of \(J\) entries.

Equations (8) and the sparse list acquire \(\sum_{a\in B}h_a\) for any ternary prefix ball \(B\) to absolute error \(\nu\), at polynomial bit cost in the representation size, \(m\), \(\log(1/\nu)\), and the written coefficient heights. For example, evaluate the normalized complete sums sufficiently finely to absorb multiplication by \(J\), the number of terms and their scalar absolute norms. Thus the needed guard contains \(\log J\), not a numerical \(J\) inventory. The same deterministic rounding rule and accuracy are defined for every possible ball, whether or not it will be queried.

All formulas in this section continue to apply to a real vector by taking real parts. For the sampling theorem assume the actual vector satisfies \(S_a\ge0\), and use \(h_a:=\Re h_a\). This preserves (10). Positivity of a general complex carrier list is not inferred from its compact representation.

## Approximate sampling by low ternary digits

Suppose a positive rational \(Z_*\le Z:=\sum_aS_a\) is supplied. For total variation target \(\epsilon\in(0,1)\), choose
\[
 \delta\le\frac{\epsilon\min(1,Z_*)}{8(j+1)},\qquad \nu=\delta/J.      \tag{11}
\]
Build the fixed vector (10). At each stage of a ternary digit tree, query the sums of \(h\) on the current ball's three child balls to deterministic absolute error \(\nu\). Take real parts, replace negative child estimates by zero, and choose a child in proportion to the resulting numbers. If all three clipped numbers vanish, choose a child arbitrarily. Nonunit balls are known empty and may be returned as exact zeros. After \(j\) stages the output is one residue modulo \(J\). All rounded child masses may be chosen dyadic, so each of these choices is an exact rational coin with polynomial expected bit work.

Here is a global error proof that does not assume an approximate parent mass equals the sum of the clipped children. Fix the deterministic hypothetical query result for every possible child ball. At a node whose true mass is \(s>0\), let its true child masses be \(s_i\), and its queried estimates be \(a_i\). Clipping and normalization give conditional total variation distance at most
\[
                          \frac{\sum_i|a_i-s_i|}{s}.                \tag{12}
\]
If all clipped estimates vanish, the numerator is at least \(s\), so (12) also covers the arbitrary fallback. Nodes of zero true mass do not contribute under the true path law.

At any fixed depth, the child balls form a partition of all prefixes. Their errors from the single fixed vector (10) sum to at most \(\delta\). Their numerical query errors sum to at most \(J\nu=\delta\), since there are at most \(J\) balls. Weighting (12) by the true probability \(s/Z\) of each parent therefore gives a total conditional error at that depth at most \(2\delta/Z\). Telescope the exact and approximate transition kernels, using the true path law up to the replaced transition and the approximate kernels afterwards. The resulting output error is at most
\[
                              2j\delta/Z<\epsilon.                  \tag{13}
\]
Only the \(O(j)\) queries on the sampled path are actually performed. The counterfactual precision specification is used for the bound, not for an enumeration. In particular no claim is made that every visited child has a uniformly large mass. The additional numerical precision is polynomial in \(\log(1/\epsilon)+\log^+(1/Z_*)+m\) and the written coefficient heights.

## Positive carrier banks and conditional factor completion

One explicit positive input family is
\[
 F(x,y)\left|\sum_{i=1}^k a_i e(\alpha_i x+\beta_i y)\right|^2,
 \qquad F\ge0,                                                     \tag{14}
\]
with written rational frequencies and complex rational coefficients. Its expansion has at most \(k^2\) carriers and is exactly of the form (1). Charge their coefficient norms and shared source precision as above. With a supplied lower bound on its actual total, (11)–(13) acquire the prefix law even when its carriers have large common three-adic valuations. No relative Gram-conditioning theorem or lower bound on a nonzero bank is presumed.

For \(M\in[\sqrt N,3\sqrt N)\) and \(J=3^{\lceil m/2\rceil}\), every sampled prefix can be completed by the [unfactored-period divisor receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md) on \(x=a+Jz,\ y=w\). Its cost is \((1+N^{1/4}/J)\operatorname{poly}(\log N)\), hence polynomial here, and it covers every proper divisor-size band. If the actual prefix law has promised mass at least \(\eta>0\) on residues containing a proper divisor, use sampling error at most \(\eta/4\). Each independent sample then yields a factor with probability at least \(3\eta/4\), so the expected number of samples and completions is \(O(1/\eta)\). A proper gcd with three is handled first. Mass on actual proper words is sufficient for this label-mass promise, but no such promise is supplied by the source.

Deterministically completing a dense support ball \(a\equiv r\pmod L\) instead costs \((1+N^{1/4}/L)\operatorname{poly}(\log N)\). When \(J\asymp N^{1/4}\), this is generally the numerical ratio \(J/L\); compact storage alone does not remove it. The sampler avoids enumerating that ball under the expressly stated positivity, total-mass and visibility hypotheses. A useful all-input choice of a weight or carrier bank, and a suitably priced normalization bound for it, remain separate tasks. No arbitrary bilinear phase, sharp physical cutoff, exact physical-word sampler or unconditional factoring algorithm is asserted.
