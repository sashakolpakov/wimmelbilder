# Parity of inverse rectangles near multiplicative translates

Let \(R=2^L\), \(L\ge1\), and let \(T\) be supplied as a canonical odd residue. For canonical intervals \(I,J\subseteq[0,R-1]\), write \(A,B\) for their sets of odd addresses. Let \(C\) count pairs \((x,y)\in A\times B\) with \(xy\equiv T\bmod R\). Define
\[
 d_*=\min_{g\ {\rm odd}\bmod R}|B\mathbin{\triangle}gA|.
\]
There is a deterministic algorithm using \((1+d_*)\operatorname{poly}(L)\) bit work that returns \(C\bmod2\) and, whenever \(C\) is odd, a verified pair. The algorithm acquires its multiplier from the interval endpoints. A small interval or its small complement also gives a direct scan. All cardinalities and products of sets below refer to canonical residues modulo \(R\).

## The parity and the witness

Fix an odd \(g\). On the reference solutions in \(A\times gA\), the involution
\[
 (x,y)\longmapsto (g^{-1}y,gx)
\]
preserves the product. Its fixed points are \((x,gx)\) where \(x\in A\) and \(x^2\equiv T/g\bmod R\). Each exceptional output \(y\in B\triangle gA\) changes the count by one in parity precisely when \(x=[T/y]_R\in A\). Hence
\[
 C\bmod2=\left(\#\{x\in A:x^2=T/g\bmod R\}+
 \sum_{y\in B\triangle gA}\mathbf1_A([T/y]_R)\right)\bmod2 .
\]
To list the roots, start with the odd residue modulo two and test both lifts of each root at each successive precision. There are at most four roots at each precision. For \(L\ge3\), division by a given root takes any other root into the square roots of one. Of the even numbers \(u-1,u+1\) for odd \(u\), one has valuation exactly one, so \(u^2=1\bmod 2^L\) requires \(u=\pm1\bmod 2^{L-1}\). The two smaller precisions are direct.

For a witness, test the fixed points for membership in the actual rectangle. For each \(y\in B\setminus gA\), test its inverse partner. For each \(y\in gA\setminus B\) whose partner \(x=[T/y]_R\) belongs to \(A\), test the mate \((g^{-1}y,gx)\) against the actual rectangle. The added points, surviving fixed points, and surviving halves of broken two-cycles are all tested. Every remaining actual solution belongs to a complete two-cycle. An odd count therefore yields a witness during this calculation, including when further subdivisions of \(I\) would have large discrepancies. For example, with \(R=8,T=3,g=1,I=J=[1,3]\), both solutions form one complete two-cycle. A zero parity on this input is correct.

## Discovering the multiplier and listing the exceptions

Put \(P=R/2\), handling \(P=1\) directly. The odd-address coordinate \(x=2i+1\) makes \(A,B\) ordinary integer intervals \(A',B'\) on the cycle modulo \(P\). Multiplication by \(g\) becomes
\[
 i\longmapsto gi+(g-1)/2\bmod P.
\]
The intercept uses a lift modulo \(R\). The two odd lifts of an odd slope modulo \(P\) differ in intercept by \(P/2\).

For a target interval \(K'=[v,w]\) and \(i\) ranging over \(A'\), write \(t_i=gi+(g-1)/2\). The count of \(i\) with \([t_i]_P\in K'\) is
\[
 \sum_{i\in A'}\left(\left\lfloor\frac{w-t_i}{P}\right\rfloor
       -\left\lfloor\frac{v-1-t_i}{P}\right\rfloor\right).
\]
Both sums use the Euclidean floor-sum algorithm in polynomial bit work in \(L\). The output coefficient in the underlying congruence is one. A cyclic target interval can first be split at the canonical boundary. This is the exact affine interval operation from the sibling repository. [Paired stride windows](../morerumor/PAIRED_STRIDE_STATE.md#counting-a-pair-of-windows) · [Composite-modulus rectangle counts](../morerumor/research-audits/global-unconditional-audit-2026-12-06/NORM_RECTANGLE_AGGREGATION.md#rectangle-counts)

For one \(g\), a single intersection count gives \(d_g=|B|+|A|-2|B\cap gA|\). Once a suitable \(g\) is found, list the exceptions by bisecting the odd-address cycle at canonical midpoints. In a node \(K\), the number of exceptions is
\[
 |B\cap K|+|gA\cap K|-2|gA\cap B\cap K|.
\]
Only positive nodes need children. All \(d_g\) addresses and the side on which each occurs are available in \(O((1+d_g)L)\) polynomial-cost interval and membership operations.

For discovery, try budgets \(D=0,1,2,4,\ldots\). If \(h=|B|\) or \(P-h\) is at most \(D+1\), scan the shorter side. For the complement scan, the full output domain supplies one solution per \(x\in A\). Subtract the distinct excluded partners in \(A\). Sorting them and finding a gap in the interval of odd input coordinates gives a witness whenever any survives. The same scan is available with the input and output interchanged.

In the remaining case let \(S\) be the image of \(A'\) under the affine map. Translation by \(g\bmod P\) moves \(S\) by one progression step, changing at most two elements. If \(d_g\le D\), the triangle inequality for symmetric difference gives
\[
 2\min(\|g\|_P,h,P-h)=|B'\triangle(B'+g)|\le 2D+2 ,
\]
where \(\|g\|_P\) is the distance to zero on the cycle. The equality follows by intersecting a consecutive cyclic interval with its translate. Thus \(\|g\|_P\le D+1\). Test the odd centered slopes of that size and both of their lifts modulo \(R\), paying for one complete discrepancy count per lift. When a lift passes, list its exceptions once. By the first budget at least \(d_*\), either the direct scan or a qualifying lift succeeds. The geometric sum of the tested budgets proves the stated total bound. Empty sets and the full cycle are included in the scan cases.

## Affine maps that preserve the reciprocal graph

Take \(F(x)=gx+b\bmod R\), with \(g\) odd and \(b\) even. The swap \((x,y)\mapsto(F^{-1}(y),F(x))\) preserves the full odd reciprocal graph exactly when
\[
 b\,(gx^2+b x-T)=0\bmod R\quad\text{for every odd }x .
\]
Indeed, substitute \(y=T/x\) in the product after the swap and clear the unit \(gx\). Put \(K=R/\gcd(b,R)\), including \(K=1\) for \(b=0\). The quadratic must vanish modulo \(K\). Its second difference at \(1,3,5\) is \(8g\), so \(K\mid 8\). For \(L\ge6\), this forces \(b\) to be a multiple of \(R/8\), hence a multiple of eight. All odd squares are one modulo eight. The complete test is therefore \(b\in (R/8)\mathbb Z\bmod R\) and \(g\equiv T\bmod K\). The finitely many smaller moduli can be checked directly.

Use \(d_{\rm aff}=\min_F |B\triangle F(A)|\) over these graph-preserving maps. The same algorithm costs \((1+d_{\rm aff})\operatorname{poly}(L)\). For each candidate slope, test the at most eight allowed offsets using intercept \((g+b-1)/2\). The progression step and the centered-slope discovery proof stay the same. For the reference rectangle \(A\times F(A)\), surviving fixed points solve \(gx^2+bx=T\). Completing the square gives \((gx+b/2)^2=gT+(b/2)^2\bmod R\), with odd right-hand side when \(L\ge6\). The exceptional-point test uses the mate \((F^{-1}(y),F(x))\).

These additional offsets can matter. Take large \(L\), \(h=2^{\lfloor L/3\rfloor}\), and let \(A\) contain the first \(h\) odd addresses. Put \(b=R/8\), \(B=A+b\), and \(T=[3(3+b)]_R\). The map \(F(x)=x+b\) has zero discrepancy. Its fixed points have \(x\equiv3\) or \(x\equiv-3-b\bmod R/2\), by the square-root description above. Only \(3\) lies in \(A\), so the actual count is odd. For large \(L\), the centered-slope bound below with a budget at most \(h/4\) excludes all slopes of absolute value at least three if the discrepancy is strictly below \(h/4\). The four remaining multiplicative images are \(A,-A,P+A,P-A\), all disjoint from \(B\). Hence the multiplicative discrepancy is at least \(h/4\) on this family.

## Affine tests on a supplied low-bit cell

Let \(H=2^s\) for \(1\le s\le L\), and restrict the input to \(x\equiv u\bmod H\) and output to \(y\equiv v\bmod H\), with odd \(u,v\). A mismatch \(uv\ne T\bmod H\) gives an empty rectangle. Otherwise write \(A,B\) for the addresses remaining in their respective intervals and cells. Consider odd \(g\) and even \(b\) with \(gu+b=v\bmod H\). To preserve the reciprocal graph on this whole pair of cells it suffices and is necessary that
\[
 K\mid gu^2+bu-T,\quad K\mid g(u+H)^2+b(u+H)-T,\quad K\mid 2H^2,
 \qquad K=R/\gcd(b,R).
\]
The last condition follows from the constant second difference \(2gH^2\), and the first two values then propagate to every index by the difference recurrence. The map sends the entire input cell bijectively to the output cell. Thus on reference solutions both the original point and its swapped mate remain in the specified cells. If a proposed map passes on all but \(k\) addresses of a consecutive cell interval containing more than \(3k+2\) addresses, three successive passing addresses give the same whole-cell compatibility. This last assertion counts every input address where the algebraic compatibility test fails.

The number of candidate \(b\)'s is at most \(\min(R,2H^2)\). In compressed coordinates \(x=u+Hi\), \(y=v+Hj\), the affine map has slope \(g\), intercept \((gu+b-v)/H\), and modulus \(R/H\). At a discrepancy budget \(D\), test the \(O(D+1)\) centered slopes and their at most \(H\) lifts each in the long-interval case. Use the same short-side scan within the whole matched cell otherwise. This pays \(2^{O(s)}(1+d_{\rm cell})\operatorname{poly}(L)\) bit work for the parity and an odd-count witness, where \(d_{\rm cell}\) minimizes the discrepancy over the compatible maps just specified. At least one multiplier \(b=0\) maps the input cell to the output cell. If \(R/H=1\), both cells have a single possible address and can be tested immediately.

For completeness, fixed points can be counted without listing a long square-root fiber. Put \(w=gx+b/2\), \(\beta=[gT+(b/2)^2]_R\). For \(\beta=0\) the condition is \(w=0\bmod 2^{\lceil L/2\rceil}\). A nonzero \(\beta\) of odd valuation has no square roots. For valuation \(2j<L\), take the at most four odd roots \(z_i\) of \(\beta/2^{2j}\bmod 2^{L-2j}\). Then \(w\equiv2^j z_i\bmod 2^{L-j}\). These disjoint classes pull back to classes of \(x\) by inversion of \(g\), and intersecting each with \(x=u\bmod H\) is elementary. Count their elements in the input interval for the parity. For a witness additionally impose \(F(x)\in B\) by the same affine floor sums on each progression, then bisect a progression with positive count. This handles even values of \(\beta\) at polynomial cost in \(L\).

## Which factor rectangles this covers

Every multiplier satisfies \(d_g\ge\big||A|-|B|\big|\). For an untruncated band \([a,2a-1]\) with its matching factor interval \([\lceil N/(2a-1)\rceil,\lfloor N/a\rfloor]\), the respective odd lengths are \(a/2+O(1)\) and \(N(a-1)/(2a(2a-1))+O(1)\). Their difference alone can exceed the quarter budget when \(a\) lies well below \(\sqrt N\). [Factor rectangle construction](semiprime-recovery-2026-12-01/inverse-coordinate-ranges-and-boolean-degree.md#rectangles-suffice-for-the-integer-lift)

The same size obstruction applies to every bijective affine map. For a tight band \([a,b]\) with \(2\le a\le b\le\sqrt N/2\), subtracting its two odd lengths gives
\[
 |B|-|A|=\tfrac12(b-a)\big(N/(ab)-1\big)+O(1)\ge\tfrac32(b-a)-O(1).
\]
Summing the discrepancy budgets \(1+d_{\rm aff}\) over a partition covering these possible inputs gives \(\Omega(\sqrt N)\) even with arbitrary band widths. To see this uniformly, sufficiently wide intervals contribute proportionally to their width; a bounded-width interval contributes at least one. This bounds the sum of these parameters for a full direct cover. It leaves adaptive search, alternative representations and other ways to compute the same count open.

There is a second restriction even at comparable lengths. Write \(a'=|A|\). Suppose \(D+1<\min(h,P-h)\) and \((D+1)(a'-1)<P\). Any qualifying centered slope \(s\) has \(|s|\le D+1\). Its progression wraps at most once on \(A'\). For \(|s|\ge3\), each of the at most two pieces intersects a canonical interval of length \(h\) in at most \(\lceil h/|s|\rceil\) points, so
\[
 d_g\ge |B\setminus gA|\ge h-2\lceil h/3\rceil\ge (h-4)/3.
\]
In particular, \(D<(h-4)/3\) under these hypotheses leaves only the two slopes \(\pm1\bmod P\) and their lifts. These bounds describe the cost parameter of this particular calculation.

For the full factoring reduction, a usable odd rectangle must be obtained at the required total cost on every input. The deterministic isolation reduction produces shifted rectangles and targets. It has no established discrepancy bound on those rectangles. The original small-odd-residue receiver asks for different data, namely the two canonical moments on coarse congruence pairs. The present theorem gives a computable class of full-resolution parity queries; the all-input quarter-exponent bound remains open. [Parity receiver](parity-readings-of-clipped-inverse-graphs.md#one-parity-bit-with-shifted-rectangles) · [Coarse moment receiver](semiprime-recovery-2026-12-01/small-residue-moments-for-exact-factor-rectangles.md)
