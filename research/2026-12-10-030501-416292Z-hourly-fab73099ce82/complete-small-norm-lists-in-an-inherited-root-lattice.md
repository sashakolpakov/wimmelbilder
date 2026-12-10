# Complete small-norm lists in an inherited root lattice

Let \(F(X,Y)=\sum_{i=0}^d f_iX^iY^{d-i}\) be a written integral binary form, with \(d\ge8\), \(f_0f_d\ne0\), and squarefree \(f(X)=F(X,1)\). Let \(U,V\ge1\) be binary integers. There is a deterministic algorithm listing **every** primitive signed pair
\[
 \mathcal A(F;U,V)=\{(a,b)\in\mathbb Z^2:
       \gcd(a,b)=1,\ \max(|a|,|b|)\le U,\ 0<|F(a,b)|\le V\}.       \tag{1}
\]
It may additionally return the primitive zero-norm pairs within the same height bound. Writing \(\mathcal M\) for the Mahler measure of \(f\), its bit cost is
\[
 \exp\!\left(O\!\left(1+\frac{\log\mathcal M+\log V}{d}\right)\right)
       +\operatorname{poly}(S),                                      \tag{2}
\]
where \(S\) is the full written input length, including the degree and coefficient list. Output construction and storage are included. For any supplied integers \(q\ge2,r\), the list may be filtered by \(a\equiv rb\pmod q\), and by non-collinearity with written old vectors, at the same bound after their input lengths are included. An empty filtered list is certified; a nonempty one has an exact uniform sampler.

The polynomial \(F\) remains fixed. No ambient integer is factored, and the algorithm does not change the old number field or identify different roots above the same prime. No independent surviving row is promised. The construction turns the elementary [small-binary-norm counting proof](semiprime-recovery-2026-12-01/first-descent-from-preselected-binary-norms.md#how-many-primitive-rows-have-small-binary-norm) into a complete list. The rational-approximation implementation and inherited-root scope were developed with the parent and norm-one agents.

## A computable cutoff and the small box

Put
\[
 C=\sum_{i=0}^d|f_i|,\quad h=\operatorname{bits}(CV),\quad
 H_0=2^{1024+\lceil512h/d\rceil}.                                    \tag{3}
\]
Here \(\operatorname{bits}(z)=1+\lfloor\log_2z\rfloor\) for positive integers. Compute (3) by integer arithmetic, with no Mahler-measure oracle. If \(\alpha_i\) are the complex roots of \(f\), the coefficient expansion gives
\[
 \mathcal M\le C\le |f_d|\prod_i(1+|\alpha_i|)\le2^d\mathcal M.
                                                                    \tag{4}
\]
The first inequality follows also from Jensen's formula and the bound \(|f(e^{it})|\le C\). In particular
\[
 \log H_0\ge512\left(1+\frac{\log\mathcal M+\log V}{d}\right),
 \qquad
 \log H_0=O\left(1+\frac{\log\mathcal M+\log V}{d}\right).             \tag{5}
\]
Enumerate all integer pairs of height at most \(\min(U,2H_0)\). Test primitivity and evaluate \(F\) exactly. This includes the primitive axis pairs \((\pm1,0),(0,\pm1)\). Its cost is \((1+\min(U,2H_0)^2)\operatorname{poly}(S)\); the bit length of \(H_0\) itself is polynomial in \(S\).

## Large small-norm rows are good rational approximations

For completeness, the discriminant argument is recalled here. Suppose
\[
 H\le |b|<2H,\quad |a|<2H,\quad |F(a,b)|\le V,\quad H\ge H_0,
 \qquad x=a/b.                                                       \tag{6}
\]
Let \(k\) roots of \(f\) be within \(H^{-1/2}\) of \(x\). The discriminant is a nonzero integer. Bounding every root-pair distance by twice the product of its two root heights, and improving by \(H^{-1/2}\) for each close pair, gives
\[
 1\le |\operatorname{disc}f|
 \le 2^{d(d-1)}\mathcal M^{2d-2}H^{-k(k-1)/2}.                       \tag{7}
\]
For \(d\ge8\), \(k>d/4\) implies \(k(k-1)\ge d^2/32\). Equations (5) and (7) then contradict each other, so \(k\le d/4\). If every root were at distance at least \(1/(16H^2)\) from \(x\), multiplication of the \(k\) close-root lower bounds and the other \(H^{-1/2}\) bounds would give
\[
 |F(a,b)|
 \ge16^{-k}H^{d/2-3k/2}
 \ge16^{-d}H^{d/8}>V.                                                \tag{8}
\]
Consequently some complex root \(\alpha\) satisfies
\[
             |a/b-\alpha|<1/(16H^2).                                \tag{9}
\]
The same conclusion applies to \(b/a\) and the reciprocal polynomial \(F(1,X)\) when \(H\le|a|<2H\) and \(|b|<2H\). Its degree, squarefreeness and Mahler measure are unchanged by the nonzero-end-coefficient assumption. Thus every unlisted row in (1) satisfies one of these two conclusions, by taking \(H\) to be the largest power of two not exceeding its height. Zeros of \(F\) satisfy the same implication; they can be retained in a separate list instead of being discarded.

## A real-root superlist and rational continued fractions

For each of \(g(X)=F(X,1)\) and \(g(X)=F(1,X)\), form
\[
             R_g(T)=\operatorname{Res}_Z(g(Z),g(2T-Z)).               \tag{10}
\]
This is a nonzero integer polynomial of degree \(d^2\). Its roots, with multiplicity, are the averages \((\alpha_i+\alpha_j)/2\). Since \(g\) has real coefficients, the real part of every complex root is a real root of (10). No decision about which real resultant roots arise from conjugate pairs is required. Extra roots only create candidates that will be tested exactly.

Take the squarefree part of \(R_g\), isolate its real roots, and approximate each one by a rational \(\beta\) to error at most \(1/(100U^2)\). Now compute the finite ordinary continued fraction of this **rational** \(\beta\), retaining its convergents with positive denominator at most \(U\). Both finite representations may be included; they add only one extra candidate. For the first orientation a convergent \(p/t\) contributes \((p,t)\) and its negative; for the reciprocal orientation it contributes \((t,p)\) and its negative. Remove duplicates, then perform the exact height, gcd and norm tests in (1).

This list is complete. In (9), replace \(\alpha\) by its real part and then by the chosen rational \(\beta\). With a positive denominator \(t=|b|\le U\) after an overall sign change, \(t<2H\) gives
\[
 |a/b-\beta|<\frac1{4t^2}+\frac1{100U^2}
             \le\frac{13}{50t^2}<\frac1{2t^2}.                       \tag{11}
\]
Legendre's continued-fraction criterion makes this reduced fraction a convergent of \(\beta\). The same argument applies in the reciprocal orientation. This margin avoids exact continued-fraction extraction from an algebraic irrational: a single rational approximation of each root suffices, including when that root is rational or a desired fraction is exactly equal to it. [Legendre criterion, Lemma 48](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/ContinuedFractionsOujda2015.pdf#page=44)

## Bit cost and the exact conditional draw

Let \(B=\operatorname{bits}C\). The Sylvester determinant in (10) has degree \(d^2\) and coefficient bit length \(O(d(B+d+\log(2d)))\). Exact resultant and polynomial-gcd algorithms have polynomial bit cost in these quantities. The squarefree real-root isolation and refinement to \(O(\log U)\) extra bits also have polynomial bit cost. This uses ordinary rational root isolation, not an oracle for factoring integers or polynomials over number fields. A standard explicit reference is [Du--Sharma--Yap, Corollary 8](https://cs.nyu.edu/~exact/doc/sturmcomplexity.pdf#page=10); its Sturm-isolation bound is polynomial in degree and coefficient bits. Further bisection of an isolated root to the displayed accuracy preserves that polynomial bound.

Each rational approximation has polynomial bit length in \(S\). The Euclidean algorithm computes its continued fraction exactly. There are \(O(1+\log U)\) convergents with denominators at most \(U\), apart from the harmless initial repeated denominator one; later denominators grow at least as fast as Fibonacci numbers. Thus the large-height stage produces only \(O(d^2(1+\log U))\) raw candidates. Evaluating \(F(a,b)\) uses integers of at most \(O(B+d\log(2U)+\log d)\) bits. The axes, all signs, possible zero values, and duplicates are explicitly included or removed as specified above.

Altogether a more direct invoice is
\[
 [1+\min(U,2H_0)^2]\operatorname{poly}(S).                            \tag{12}
\]
This implies (2): by (5), the exponential factor has the stated exponent, and a product of that factor with a polynomial is bounded by the sum of its square and the square of that polynomial. The potentially large explicit output inventory is charged; it is not hidden behind a sampling oracle.

For a written root class \((q,r)\), test \(q\mid a-rb\) by integer arithmetic. To exclude an old direction \(v=(a_0,b_0)\), test \(ab_0-ba_0\ne0\); any finite written bank of old directions is handled in the same way. These tests retain the exact fixed-\(F\) list and require no factorization of \(q\) or any ambient \(N\). If the resulting list is nonempty, choose a uniform index by fair-bit rejection. The conditional sampler is exact and adds polynomial expected work; emptiness is already decided by the complete list. Written nonnegative rational weights of positive total weight and polynomial evaluation and output length can likewise be normalized on this explicit list, with their entire arithmetic work charged.

If \(\log\mathcal M+\log V=O(\log N)\), \(d\gg\log N/Q\), and the written lengths are polynomial in \(\log N\), (2) is \(\exp(O(Q))\), where \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). This is a quarter-cost **bounded-height list**, not a promise that an inherited root class has a new independent member. It does not factor the returned norms within that bound, prove their required smoothness, or prove that enough relations exist for a descent. Those are separate arithmetic requirements. The fixed field is preserved throughout the acquired operation.
