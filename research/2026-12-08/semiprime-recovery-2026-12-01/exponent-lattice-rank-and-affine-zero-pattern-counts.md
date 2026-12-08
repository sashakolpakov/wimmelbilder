# Exponent lattice rank and affine zero-pattern counts

An explicit Laurent polynomial can be counted on a torus in its rational exponent rank, without extracting field roots. For an ordinary polynomial, its affine zero patterns can also be grouped by at most that many rows of the exponent matrix. This gives an exact classical count with a paid rank, exponent-height and field-size budget. Constructing the factoring statistic inside that budget remains unresolved.

Let \(K=\mathbb F_q\), \(q=p^a\), be given by an irreducible field presentation, and write
\[
f(x)=\sum_{j=1}^s c_j x^{A_j},\qquad
A\in\mathbb Z^{n\times s},\qquad |A_{ij}|\le C,\quad C\ge1.
\]
All coefficients, matrix entries and exponents are written inputs. Combine equal monomials and delete zero coefficients. Put \(r=\operatorname{rank}_{\mathbb Q}A\). Rank zero, zero polynomials and constant restrictions are handled directly. The constructions below assume \(r\ge1\). Negative exponents are used only on the torus.

## An onto monomial map with bounded reduced exponents

There are integer matrices \(B\in\mathbb Z^{n\times r}\) and \(V\in\mathbb Z^{r\times s}\), computable in polynomial bit time from \(A\), such that
\[
A=BV,\qquad |V_{ij}|\le2^{r-i}C\le2^{r-1}C,
\tag{1}
\]
and the columns of \(B\) extend to a unimodular basis of \(\mathbb Z^n\).

To construct them, use the saturated column lattice
\[
L=\operatorname{span}_{\mathbb Q}\{A_j\}\cap\mathbb Z^n.
\]
If \(UAW\) is a Smith form with rank \(r\), the first \(r\) columns of \(U^{-1}\) form a basis \(B_0\) of \(L\). Choose \(r\) row positions \(I\) for which the corresponding rows of \(A\) are independent. Projection \(\pi\) to those positions is injective on the rational column space. Thus \(\Lambda=\pi(L)\) is a full-rank sublattice of \(\mathbb Z^r\), with basis matrix \(\pi(B_0)\).

Choose its upper triangular column Hermite basis \(H=\pi(B_0)T\), \(T\in\operatorname{GL}_r(\mathbb Z)\), with positive diagonal and
\[
0\le H_{it}<H_{ii}\qquad(i<t).
\]
This convention reduces each entry above a pivot using the earlier basis column; descending row order preserves reductions already made below it. Set \(B=B_0T\) and \(V=H^{-1}A_I\). Each column of \(A_I\) belongs to \(\Lambda\), so \(V\) is integral, and injectivity of \(\pi\) gives \(A=BV\). Back substitution in \(Hv=A_{I,j}\) yields
\[
|v_i|\le C+\sum_{t>i}|v_t|\le2^{r-i}C,
\]
proving (1). The extension of \(B\) is \(U^{-1}\operatorname{diag}(T,I_{n-r})\). Smith and Hermite forms with their transformation matrices have polynomial bit cost in the binary matrix input. [Kannan–Bachem, polynomial normal-form algorithms](https://doi.org/10.1137/0208040)

Set \(y_i=x^{B_i}\), using the columns of \(B\). The unimodular extension makes this map from \((K^\times)^n\) onto \((K^\times)^r\), with every fiber of size \((q-1)^{n-r}\). Indeed the full unimodular monomial map is an automorphism, with inverse given by its integer inverse matrix, and the first \(r\) coordinates are a projection. This works for every finite field without a generator, factorization of \(q-1\), or root extraction. With
\[
F(y)=\sum_j c_j y^{V_j},
\]
one therefore has
\[
\#\{x\in(K^\times)^n:f(x)=0\}
=(q-1)^{n-r}\#\{y\in(K^\times)^r:F(y)=0\}.
\tag{2}
\]
Put \(C'=2^{r-1}C\). Multiplication by \(\prod_i y_i^{C'}\) clears all negative exponents and preserves torus zeros. The resulting ordinary polynomial has total degree at most \(D=2rC'\). Its written sparse size is polynomial in the original size and the binary length of this degree; an explicit dense expansion is charged separately in the counting cost.

## Affine patterns from at most \(r\) zero rows

Now assume \(A_{ij}\ge0\). For the set \(S\subseteq\{1,\ldots,n\}\) of zero coordinates of a point, the surviving monomial indices are
\[
T(S)=\{j:A_{ij}=0\text{ for every }i\in S\}.
\]
Choose a basis among the rows indexed by \(S\). It uses at most \(r\) rows and has exactly the same set of jointly zero columns, because every other row of \(S\) is their rational linear combination. Consequently all distinct realized patterns belong to the family obtained by enumerating subsets of at most \(r\) row positions. Let \(\mathcal T\) be the deduplicated family. Then
\[
\ell=|\mathcal T|\le\sum_{j=0}^r\binom nj\le(n+1)^r.
\tag{3}
\]
Every enumerated pattern is realized by setting exactly its chosen row coordinates to zero and all other coordinates to one. Constant monomials, if present, belong to every pattern. The empty surviving pattern is allowed when there is no constant monomial.

For \(T\in\mathcal T\), put
\[
I(T)=\{i:A_{ij}=0\text{ for every }j\in T\},\qquad b_T=n-|I(T)|.
\]
The number of all affine points on which every monomial in \(T\) survives is
\[
G_T=q^{|I(T)|}(q-1)^{b_T}.
\]
Let \(W_T\) count points with surviving pattern exactly \(T\), without imposing a condition on \(f\). Then
\[
G_T=\sum_{T'\in\mathcal T:T'\supseteq T}W_{T'}.
\]
Descending by pattern size computes every \(W_T\) by subtraction in \(O(\ell^2)\) comparisons and additions, apart from polynomial costs for written bitsets and integer arithmetic. The integers have \(O(n\log q+1)\) bits.

For an exact pattern \(T\), all coordinates outside \(I(T)\) are forced to be nonzero. The monomials indexed by \(T\) do not depend on coordinates inside \(I(T)\). For any fixed nonzero values outside \(I(T)\), the number of inside assignments giving exactly pattern \(T\) is the same integer
\[
w_T=\frac{W_T}{(q-1)^{b_T}}.
\tag{4}
\]
This equality also proves exact divisibility: vanishing and survival depend only on zero status, not on the chosen nonzero values. Let \(F_T\) retain just the columns indexed by \(T\), now as a polynomial on the \(b_T\) outside coordinates. Thus the desired affine count is exactly
\[
\#\{x\in K^n:f(x)=0\}
=\sum_{T\in\mathcal T}w_T\,
\#\{z\in(K^\times)^{b_T}:F_T(z)=0\}.
\tag{5}
\]
Each restricted exponent matrix has rank at most \(r\) and entries at most \(C\), so (1)--(2) apply to each nonconstant term of (5). Empty or rank-zero restrictions are direct constants. This avoids enumerating all \(2^n\) coordinate tori even when the number of distinct original exponent rows is large.

## The paid single-count algorithm

For supplied fields, Lauder–Wan's single torus-count bound in rank \(v\), degree \(d\), and extension index one is
\[
\widetilde O\!\left(a^{3v+7}v^{3v+5}d^{3v}p^{2v+4}\right),
\]
with dimension-dependent constants absorbed by an extra \(2^{O(v)}\) envelope. No smoothness promise is needed. [Lauder–Wan, Proposition 36 and §6.4](https://arxiv.org/pdf/math/0612147)

Apply this to (2), or to the \(\ell\) compressed torus counts in (5). A common affine bound is
\[
\operatorname{poly}(\text{written input size},n,a,\log p)\,(n+1)^{2r}
+(n+1)^r\widetilde O\!\left(
2^{O(r)}a^{3r+7}r^{3r+5}(2rC')^{3r}p^{2r+4}\right).
\tag{6}
\]
Expanding a polynomial of degree at most \(D\) in at most \(r\) variables costs at most \((D+1)^r\) field entries and is absorbed by (6). All normal-form construction, pattern enumeration, weights and exact divisions in (4) are included. For a torus input the pattern factor is unnecessary.

Apart from the polynomial written-input term, the exponential part of (6) is
\[
\exp O\!\left(
r\log(n+1)+r^2+r\log(a+1)+r\log(C+1)+r\log(p+1)
\right).
\tag{7}
\]
Here \(r\le n\) absorbs the additional \(r\log(r+1)\) factor. This bound uses the exponent rank, in contrast to the [equal-row compression](exponent-row-compression-for-finite-field-counts.md), which uses the number of distinct exponent rows.

## Binary additive sums and the required factoring input

When \(p=2\), every fiber and pattern identity also holds with the zero indicator replaced by \(\psi(t)=(-1)^{\operatorname{Tr}(t)}\). For a compressed torus polynomial \(F\) in \(v\le r\) variables, count
\[
Z^2+Z=F(y),\qquad y\in(K^\times)^v,\quad Z\in K.
\]
Subtracting \((q-1)^v\) gives \(\sum_y\psi(F(y))\). Split \(Z=0\) and \(Z\ne0\) into two torus counts. Clearing only the \(y\) denominators gives degree at most \(2rC'+2\) in at most \(r+1\) variables. This retains the budget (7), with harmless changes to its absolute constants and polynomial factors. The output is an exact integer, and any later normalization must be supplied and paid.

For a family built from an integer \(N\), set \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Equations (6)--(7) meet the desired budget if their displayed exponent is \(O(Q_N)\), the written-input polynomial costs fit that budget, and the construction, number of calls, field presentation and recovery of a sufficient factoring statistic do too. These are sufficient conditions on an actual input construction.

## Rank and height of an unchanged Boolean gate phase

The new count bound does not remove the cost of the standard packed gate phase. Let \(F\) be the [acyclic Boolean gate-multiplier phase](boolean-gate-periods-and-the-finite-index-count-budget.md), with \(g\) gates and at least one nonaffine gate. Pack its bits and any padding by an invertible binary affine map into \(\mathbb F_{2^h}^b\). If an ordinary polynomial \(P\) has \(\operatorname{Tr}P=F\), and its original integer exponent matrix has rational rank \(r\) and maximum entry at most \(C\ge1\), then
\[
r\log_2(C+1)\ge g/9.
\tag{8}
\]

Reduce exponents canonically and omit the group whose canonical binary weight exceeds three, as in the gate-phase support proof. For this argument retain the original monomials corresponding to the surviving group. Their trace still represents \(F\). Canonical reduction preserves whether a coordinate exponent is positive, so each retained original monomial uses at most three coordinates. Its exponent magnitude remains at most \(C\), and the retained original exponent matrix is a column submatrix of the original one, of rank at most \(r\). A basis of at most \(r\) columns covers every nonzero row of that submatrix: a row zero on all basis columns is zero on their span. Thus the retained polynomial \(P'\) uses at most \(3r\) field coordinates and has ordinary degree at most \(3C\).

Translation in all unused coordinates is a period, so the binary period codimension is at most \(3hr\). The gate-period theorem bounds it below by \(2g\). Toggling the multiplier of the nonaffine gate has a rank-two polar form. The [degree argument for a rank-two derivative](artin-schreier-packing-of-integer-multiplication.md#degree-of-the-packed-phase) uses only this property and gives \(\deg P'\ge2^{(h-2)/2}\) for \(h\ge3\). Consequently
\[
2g\le3hr,\qquad h\le2\log_2(3C)+2.
\]
The latter inequality also holds directly for \(h=1,2\). Combining them and using \(\log_2(6C)\le3\log_2(C+1)\) for \(C\ge1\) proves (8).

For a circuit for \(xy=N\), the gate theorem gives \(g\ge2n-1\), \(n=\lceil\log_2(N+1)\rceil\). Thus the \(r\log(C+1)\) term alone prevents this unchanged phase from satisfying (7) at the quarter budget. The argument does not apply merely because a different phase was obtained by eliminating circuit variables, and it does not bound every algorithm for the scalar count. The positive compression theorem remains available for a different exact encoding with smaller rank and height. No all-input quarter-cost factorization algorithm or numerical fixture is supplied here.
