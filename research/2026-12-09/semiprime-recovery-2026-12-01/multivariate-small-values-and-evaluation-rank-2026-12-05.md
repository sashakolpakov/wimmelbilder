# A rank bound for simultaneous small values of homogeneous forms

Let \(k\ge2\), and let \(F_1,\ldots,F_k\) be integral homogeneous forms in \(k\) variables of positive degrees \(d_1,\ldots,d_k\). Assume they have no common nonzero zero over \(\overline{\mathbb Q}\). Suppose an integer vector \(a\) with coprime coordinates satisfies \(F_i(a)\equiv0\pmod q\) for each \(i\), where \(q\ge2\) is an integer.

Take \(H\ge1\) and positive \(A_i\), and let \(\mathcal P\) be any set of integer points such that
\[
               \|p\|_\infty\le H,\qquad |F_i(p)|\le A_i
               \quad (p\in\mathcal P,\ 1\le i\le k).
\]
The theorem bounds the rank of degree-\(D\) homogeneous evaluation on the actual set \(\mathcal P\). It uses the individual small values and remains valid when the defining coefficients of the forms are large. The [binary projective theorem](projective-resultant-count-and-complete-listing-2026-12-05.md) counts distinct slopes. In more variables the corresponding conclusion here is a family of homogeneous equations holding on all the qualifying points.

## The inequality

Let \(t\ge1\) be an integer and use
\[
 \delta=1+\sum_{i=1}^k(d_i-1),\quad d_* =\max_i d_i,\quad
 D=\delta+(t-1)d_*,\quad m=\binom{D+k-1}{k-1},\quad
 C=H^D\left(\max_i\frac{A_i}{H^{d_i}}\right)^t.
\]
For each degree-\(D\) monomial in \(k\) variables, let \(j\) be its total degree in the last \(k-1\) variables, and attach weight \((t-j)_+=\max(t-j,0)\). The weight for a given \(j\) occurs \(\binom{j+k-2}{k-2}\) times. Write \(W_r\) for the sum of the smallest \(r\) of the \(m\) weights.

Let \(r\) be the rational rank of the matrix that evaluates all degree-\(D\) monomials on \(\mathcal P\). If \(r>0\), then
\[
                       q^{W_r}\ \le\ (\sqrt r\, C)^r .             \tag{1}
\]
In particular, if \(r=0\) or \((\sqrt r\,C)^r<q\), the space of degree-\(D\) forms vanishing on \(\mathcal P\) has dimension at least \(\binom{t+k-2}{k-1}\). The sufficient condition \((\max(1,\sqrt m\,C))^m<q\) implies this without knowing \(r\).

## Why the minors have large divisors

Write \(S_j=\mathbb Q[X_1,\ldots,X_k]_j\) and \(I=(F_1,\ldots,F_k)\) over \(\mathbb Q\). There is no nonzero common zero, so the degree-\(\delta\) Macaulay multiplication map \(\bigoplus_i S_{\delta-d_i}\to S_\delta\) is onto. Multiplying by monomials shows the same in every degree at least \(\delta\). Equivalently the complete intersection has quotient Hilbert series \(\prod_i(1+z+\cdots+z^{d_i-1})\), which ends in degree \(\delta-1\). [Macaulay’s resultant, degree-\(\delta\) multiplication criterion](https://www.mimuw.edu.pl/~oskar/lecture_14.pdf#page=194)

Inductively every form of degree at least \(\delta+(t-1)d_*\) belongs to \(I^t\). For such a degree \(j\), first express it as \(\sum_i F_i G_i\) with \(G_i\in S_{j-d_i}\). For \(t\ge2\), the degrees satisfy \(j-d_i\ge\delta+(t-2)d_*\), which applies the preceding inductive assertion. The induction begins with the Macaulay criterion. Therefore the coefficient matrix \(M_t\) whose columns are
\[
     X^\gamma\prod_{i=1}^k F_i^{u_i},\qquad
     u_i\ge0,\quad\sum_i u_i=t,\quad
     |\gamma|=D-\sum_i u_i d_i
\]
has full row rank \(m\) over \(\mathbb Q\). The monomial degrees in these columns are nonnegative because \(\delta\ge d_*\).

Complete \(a\) to an integral unimodular matrix \(T\), with first column \(a\), and substitute \(X=TY\) in the columns. By homogeneity, the coefficient of \(Y_1^{d_i}\) in \(F_i(TY)\) is \(F_i(a)\), which is divisible by \(q\). Thus each transformed \(F_i\) belongs to \((q,Y_2,\ldots,Y_k)\) in the integral polynomial ring. Each transformed column belongs to its \(t\)-th power, even though the monomial multiplier from the original coordinates is now a homogeneous integral polynomial. The coefficient of a monomial of transverse degree \(j<t\) is therefore divisible by \(q^{t-j}\). This follows by inspecting the generators of the ideal power: a product of \(t\) generators can use at most \(j\) of the variable generators in such a coefficient.

In the transformed coefficient matrix, any \(r\)-minor uses \(r\) distinct rows. Factoring the row divisors proves divisibility of the minor by \(q^{W_r}\). Evaluate the transformed columns at the integer points \(T^{-1}p\). By Cauchy–Binet, each \(r\)-minor of the evaluation matrix of those columns is an integral linear combination of their coefficient minors, and retains the same divisibility. The evaluated matrix is precisely the evaluation of the original columns at the original points. No coordinate-height increase enters the bound.

## The size bound and the vanishing space

Because the columns span the degree-\(D\) space over \(\mathbb Q\), their evaluation has exactly rank \(r\). For \(r>0\), some \(r\)-minor is nonzero. Each of its entries has absolute value at most
\[
 H^{D-\sum_i u_i d_i}\prod_i A_i^{u_i}\le C.
\]
Hadamard’s inequality gives absolute determinant at most \((\sqrt r\,C)^r\). Since the determinant is a nonzero multiple of \(q^{W_r}\), this proves (1).

There are \(P_t=\binom{t+k-2}{k-1}\) positive weights, from summing the multiplicities for \(0\le j<t\). The total of all weights is \(\binom{t+k-1}{k}\). For nullity \(\nu=m-r\), at most \(\nu\) positive weights are omitted when taking the \(r\) smallest. Also each omitted weight is at most \(t\). Hence
\[
         W_r\ge (P_t-\nu)_+,
         \qquad W_r\ge \binom{t+k-1}{k}-t\nu .
\]
If the right side of (1) is less than \(q\), then \(W_r=0\) and \(\nu\ge P_t\). Rank zero also satisfies this conclusion, since \(D\ge t\) and \(m\ge P_t\). The same reasoning gives an intermediate nullity bound when the right side of (1) is larger than \(q\), by using either lower bound on \(W_r\).

For a supplied finite list of qualifying points, its vanishing space can be written by rational nullspace computation on the degree-\(D\) evaluation matrix. This costs polynomial bit work in the matrix dimensions and written point sizes, and uses no expansion of the form powers. The result does not require access to all the points inside the height box in order to state their common rank bound.

## A ternary example at the small-value scale

Let \(k=3\), \(n=\log q\), and suppose \(0<\epsilon<1/4\) is fixed. Assume
\[
 d_*\le n^{1/4-\epsilon},\quad
 \log H=O(n^{1/4}(\log n)^{3/4}),\quad
 \max_i\log_+ A_i=O(\sqrt{n\log n}) .
\]
Taking \(t=\lfloor n^\gamma\rfloor\) with fixed \(0<\gamma<2\epsilon/3\) gives \(D=O(td_*)\) and \(m=O(t^2d_*^2)\). The upper bound on the logarithm of the determinant with \(m\) in place of \(r\) is
\[
        m\log\bigl(\max(1,\sqrt m\,C)\bigr)
            = O(n^{1-2\epsilon+3\gamma}\sqrt{\log n})=o(n).
\]
Here \(\log_+ C=O(t\sqrt{n\log n})\) by the stated bounds. For sufficiently large \(q\), there are consequently at least \(\binom{t+1}{2}\) independent degree-\(D\) equations through the entire qualifying set. These are independent as polynomials. They need not cut out a locus of that codimension and do not give a bound on the number of points on individual components.

The theorem concerns supplied forms and actual values in a height box. It establishes a rank restriction for that type of small-value relation source. It gives neither an algorithm to acquire a new source nor a lower bound for the joint matching and saved-root probability, so the all-input quarter-exponent goal remains open.
