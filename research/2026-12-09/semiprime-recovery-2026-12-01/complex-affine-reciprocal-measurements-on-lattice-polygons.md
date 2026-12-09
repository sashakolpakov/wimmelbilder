# Acquiring complex affine reciprocal measurements on lattice polygons

This note supplies approximate same-pair sums for written rational features on a two-dimensional lattice domain. It permits complex poles close to the real domain, coherent signed sums, and arbitrarily many written affine denominator factors. Numerical polynomial degrees and positive integer powers are charged. Together with the existing finite-precision product-Gram decoder, it gives deterministic verified factor search whenever a supplied bank has the stated relative visibility. It does not establish such visibility on every input.

## Written input and output

Let \(\mathcal P\subset\mathbb R^2\) be a bounded rational convex polygon, possibly lower dimensional, supplied by rational inequalities. Sum once over \(\mathcal P\cap\mathbb Z^2\). A supplied injective affine lattice parametrization \((X,Y)=Tz+c\) is also allowed: substitute it first, keeping dimension two. An explicitly disjoint list of such domains costs the sum of its invoices. An overlapping cover does not represent its union without a separately paid multiplicity correction.

Supply complex-rational features as finite written sums
\[
 f_i(X,Y)=\sum_\alpha P_{i\alpha}(X,Y)
       \prod_{j\in J_{i\alpha}}L_j(X,Y)^{-m_{i\alpha j}},
 \qquad L_j=a_jX+b_jY+c_j\in\mathbb Q(i)[X,Y],            \tag{1}
\]
with explicitly written ordinary polynomial numerators and positive integer exponents. Each displayed denominator must be nonzero at every admitted lattice point. This is checkable: clear its real and imaginary coefficients, then test two integer affine equations inside the polygon by fixed-dimensional integer feasibility. A removable pole in the expression requires a paid rewrite first.

For a requested integer precision \(b\ge0\), the algorithm computes \(\sum f_i\), \(\sum f_i\overline{f_j}\), and their restrictions to further rational polygonal cuts to absolute error at most \(2^{-b}\). Its bit cost is polynomial in the written input and bank size, \(b\), numerical numerator degrees, and sums of numerical exponents in the evaluated terms. The number of lattice points enters only through a logarithmic coordinate/count bound. Exact rational sums are not claimed.

The summation terminal is classical: [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1, printed p.149](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=3) computes polynomial-weighted lattice generating functions in fixed dimension in time polynomial in numerical degree and input size; the proof of Lemma 3.3 on [p.150](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=4) prices specialization at one. The authors credit Barvinok for variable degree; their included elementary proof of Lemma 3.1 only covers fixed degree. Rational signed and complex weights follow by clearing coefficients and linearity. The existing [lattice-moment note](vanishing-forms-from-lattice-point-moments-2026-12-05.md) already uses this terminal. The new operation is the common subdivision and reciprocal approximation below.

## A common subdivision, including zero readings

Choose a positive integer scale \(Q_j\) for each distinct denominator so that \(L_j=(A_j+iB_j)/Q_j\), with \(A_j,B_j\) integer affine forms. Bound their magnitudes on the polygon by \(2^{H_j}\), using rational vertex evaluation or linear optimization. The bounds have polynomial written length.

Partition each integer reading into zero, signed dyadic ranges, and at most eight consecutive subbins of each range. For \([2^h,2^{h+1}-1]\), \(h\ge3\), use eight equal integer subbins; for smaller ranges use singletons. Reflect for negative bins. Put cuts halfway between consecutive integers and choose the midpoint of the integers in each bin as its center. For a nonzero bin, \(|v-v_c|\le|v_c|/16\); a zero-bin reading is exactly zero at lattice points.

All cuts are rational lines in the same two variables. There are \(K=O(\sum_j(H_j+1))\) lines, so only \(O((K+1)^2)\) cells inside the polygon. Incremental rational half-plane splitting constructs them in polynomial bit work. No integer point lies on a cut. For weighted counting, replace each cell's bin inequalities by the equivalent integer bounds \(l\le A_j\le u\), \(l'\le B_j\le u'\). The resulting closed rational polytopes partition the admitted lattice points, even if their real boundaries differ from the arrangement cells. Empty and lower-dimensional cases are included.

Let \(z_j\) be the complex pair of bin centers on a cell. At its lattice points,
\[
             |A_j+iB_j-z_j|\le |z_j|/16.                 \tag{2}
\]
This is a lattice-point assertion: a zero strip has real width one but integer reading zero. If both centers vanish, the cell has no admitted lattice points under the pole condition; its emptiness can be certified by the lattice routine. Otherwise \(|z_j|\ge1\). The cell count is polynomial in total coefficient heights, not exponential in the number of factors.

## Polynomial approximation and absolute precision

For one term on one cell set
\[
 w_j=(A_j+iB_j-z_j)/z_j,\quad M=\sum_jm_j,
 \quad H(t)=\prod_j(1+t w_j)^{-m_j}.
\]
At every admitted lattice point, \(|w_j|\le1/16\). On \(|t|=2\), \(|H(t)|\le(8/7)^M\le2^M\). Cauchy's coefficient estimate gives, on truncating after degree \(D\),
\[
                   |H(1)-H_{\le D}(1)|\le2^{M-D}.        \tag{3}
\]
Approximate the term by
\[
           P(X,Y)\prod_j(Q_j/z_j)^{m_j}H_{\le D}(1).     \tag{4}
\]
Compute a truncated series in \(t\) with bivariate polynomial coefficients. Its degree-\(a\) coefficient has ordinary degree at most \(a\). The final degree is at most \(\deg P+D\), with quadratically many possible monomials. No separate variable per denominator is expanded.

Let \(W\ge1\) bound the total point count, \(T_0\ge1\) count the expanded terms in the requested sum, and \(R\ge1\) bound coordinate magnitudes. For each term put
\[
 A_0=\max(1,\|P\|_1R^{\deg P})\prod_jQ_j^{m_j},\qquad
 D\ge M+b+\lceil\log_2W\rceil+\lceil\log_2T_0\rceil
                         +\lceil\log_2A_0\rceil+2.      \tag{5}
\]
The coefficient norm may use \(|\Re c|+|\Im c|\). Since \(|z_j|\ge1\), (3) makes the total absolute error less than \(2^{-b}\). Each integer point is in one cell. A coordinate box supplies a polynomial-length \(\log W\).

All quantities in (5), centers, powers, binomial coefficients and truncated-series coefficients have polynomial bit length in the stated numerical parameters and input heights. The approximating polynomial has a written common denominator of polynomial bit length; exact weighted summation of it does not inherit the original sum's potentially huge reduced denominator. Tiny imaginary coefficients increase their clearing scale's bit length, not a numerical scan at the reciprocal imaginary scale. Products and conjugates of features have the same form, with their degrees, powers, heights and term counts added.

## Actual masks and interval prefixes

For a supplied prime \(p\), compute the same sums with the literal mask \(1\{XY\equiv N\pmod p\}\). Enumerate at most \(p^2\) residue pairs satisfying the congruence, substitute \(X=r+pu,Y=s+pv\), and apply the supplier. Request each residue sum to accuracy \(2^{-b}/p^2\) before adding them. With an earlier lattice parametrization, instead enumerate the two parameter residues and test their induced physical operands. This is polynomial work in numerical \(p\); heights and the extra accuracy guard increase polynomially in \(\log p\). It is the actual same-pair test, not a product of separately averaged tests. A prime list costs the sum of its residue invoices; a large joint CRT filter is not free. This is the existing [small-prime lattice-mask construction](prime-bank-masks-for-lattice-witness-moments-2026-12-05.md) applied to the acquired approximate weights.

Physical interval bisection is priced too. In a fixed-width most-significant-bit order for each nonnegative operand, any interleaving of the two orders gives rectangle cuts at prefixes. Intersect them with the polygon and rerun the supplier. An arbitrary binary-affine pin is not asserted to have a short polygonal description. Every domain, residue, and child query is charged.

## A factor-bank receiver with an acquired source

Assume \(N<2^L\) and that the legal domain imposes \(2\le X,Y<2^L\). Replace the complex features by their real and imaginary parts, giving \(s\) rational coordinates \(f_w\) for each admitted pair. The formulas give an explicit bound \(B\) on each coordinate's numerator and denominator bit lengths at every pair: evaluate the numerators, clear affine coefficients, and charge all powers and term denominators. This is polynomial in numerical degrees and powers, input heights, and \(L\). No small common denominator over all pairs is required.

Put \(A=\sum_w f_wf_w^\top\), \(T=\sum_{XY=N}f_wf_w^\top\). Suppose the bank has relative visibility at least a supplied rational \(0<\eta\le1\):
\[
       \sup_{a^\top A a>0}\frac{a^\top T a}{a^\top A a}\ge\eta.
                                                               \tag{6}
\]
Take \(t\ge8L/\eta\) distinct small primes and average their actual masked Grams to get \(C\). Each false nonzero \(XY-N\), of magnitude below \(2^{2L}\), is divisible by at most \(2L\) panel primes. Therefore \(T\preceq C\preceq T+(\eta/4)(A-T)\). The signed matrix \(C-\eta A/2\) has a positive direction under (6), whereas every false singleton has a negative multiplier. Its entries and every interval child are acquired above.

The [finite-precision product-Gram decoder](../product-gram-decoding-at-finite-precision.md) supplies the remaining numerical details. Its word-height bound gives \(\lambda_{\min}^+(A)\ge2^{-O(s^2B+s\log(2s))}\), including unknown rank. Thus (6) gives a positive Euclidean margin. Dyadic matrix approximation, exact rational elimination with a strict error guard, and additive interval descent find a true singleton using
\[
        O\big(L+s^2B+s\log(2s)+\log(1/\eta)\big)
\]
absolute accuracy bits and polynomially many small-matrix operations and prefix queries. The threshold \(\eta/2\) uses the same slack proof as that note's \(3\eta/4\). Verify multiplication, division, and the original polygon/lattice/properness guards. Without (6), the bounded procedure may report that the bank did not certify a factor; any reported factor remains verified.

This costs \(\exp(O(Q_N))\) when the bank size, written data, numerical degrees and powers, and \(1/\eta\) have that bound, where \(L=\lceil\log_2(N+1)\rceil\) and \(Q_N=L^{1/4}(\log(L+2))^{3/4}\). Panel construction by a sieve and \(\sum p^2\) residue work are polynomial in its numerical size. The decoder is existing; the contribution is an actual source for its approximate measurements on the displayed class.

## Concrete coordinates and the remaining arithmetic input

For any written integer lines \(\ell_j=u_jX+v_jY-w_j\) and integer \(C\ge2\), the bank
\[
                         f_j=\frac1{1+iC\ell_j}           \tag{7}
\]
is covered with polynomial dependence on \(\log C\). It equals one on its line and has magnitude at most \(1/C\) at off-line integer points. Products, ordinary polynomial numerators and coherent linear combinations keep the paid source. Its signed certification test, with the stated visibility slack, is acquired without enumerating the narrow strips or assuming a Gram oracle; this is not exact evaluation of the true Gram or its visibility threshold. If a supplied line already contains a factor pair, substituting \(Y=N/X\) gives \(uX^2-wX+vN=0\), so that case is already directly solvable and is not a new speedup. For a general bank, a sufficiently visible direction remains a substantive condition.

Ordinary fractional-linear coordinates fit as well. If \(Z=A(X,Y)/B(X,Y)\) for real-rational affine \(A,B\), with \(B\ne0\) on the domain, a rational profile in \(Z\) with written complex-rational poles pulls back to factors \(A-\zeta B\), along with powers of affine numerators or \(B\). All clearing, degrees and powers are charged. Such a profile may have interior complex poles and need not be monotone. Its actual joint measurements are supplied in physical operands, in contrast to merely lifting an already supplied label list by the [row-dependent coordinate receiver](../cofactor-orders-in-row-dependent-modular-coordinates.md).

The bilinear denominators \(XY-N+i\varepsilon\) and \(1+C(XY-N)\) are outside this affine class. Their magnitude cells have nonlinear boundaries, so the line arrangement and polynomial-weighted polygon terminal do not apply. Canonical modular wraps with row-dependent bilinear coefficients likewise need a separately paid decomposition into actual cells. The [exact-height obstruction for residual weights](rational-product-weights-and-exact-source-height.md) concerns a different representation and does not invalidate this approximate affine supplier. An all-input quarter-exponent theorem still needs construction of a covered, affordable, visible bank for every relevant \(N\), or an actual supplier for the bilinear/modular family. No such coverage theorem is established here.
