# Integral carry polynomials and proper divisors

A candidate ordinary multiplication carry sequence determines an integer polynomial with value \(N\) at two. If the sequence belongs to a proper factor pair, factoring that polynomial over the integers exposes a proper divisor by evaluating a single irreducible factor. This avoids enumerating polynomial divisors or reconstructing the two factors as binary digit polynomials. It gives a target-cost splitter under an explicit carry promise.

## The exact lift and receiver

Let \(N>1\), \(n=\lceil\log_2(N+1)\rceil\), and \(B=2^n\). Use \(2n\) digit positions \(0\le j\le 2n-1\), with output digits \(N_j=0\) at \(j\ge n\). For \(0<x,y<B\), write

\[
X(U)=\sum_{i=0}^{n-1}x_iU^i,\qquad
Y(U)=\sum_{i=0}^{n-1}y_iU^i,\qquad
D(U)=\sum_{j=0}^{2n-1}N_jU^j.
\]

The raw convolution digits \(t_j=[U^j]X(U)Y(U)\) satisfy \(0\le t_j\le n\) and \(t_{2n-1}=0\). If \(xy=N\), the ordinary column addition has carries \(c_0,\ldots,c_{2n}\) with \(c_0=c_{2n}=0\). They satisfy

\[
t_j+c_j=N_j+2c_{j+1},\qquad 0\le j\le 2n-1.
\tag{1}
\]

Equation (1) follows by taking the least bit of the column total and carrying its integer half. The final carry is zero because \(xy<B^2\). From \(c_0=0\) and \(t_j\le n\), induction gives \(0\le c_j\le n\). Set \(C(U)=\sum_{j=0}^{2n-1}c_{j+1}U^j\). Multiplying (1) by \(U^j\) and using the endpoint carries gives

\[
X(U)Y(U)=D(U)+(2-U)C(U).
\tag{2}
\]

For any candidate carries with these endpoints and bounds, form \(P(U)=D(U)+(2-U)C(U)\). It has \(P(2)=N\), degree at most \(2n-1\), and coefficients of magnitude at most \(2n+1\). Its dense input uses \(O(n\log(n+1))\) bits. Factor its primitive part into irreducible polynomials over \(\mathbb Z\) with multiplicities, separating its signed content by a coefficient gcd. The polynomial factorization and evaluation of each factor at two take polynomial bit work in \(n\). Constants need only the content test. [Lenstra, Lenstra and Lovász, Theorem 3.6](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Lovasz/LovaszLenstraLenstrafactor.pdf).

Test the content and the absolute value at two of each irreducible factor for proper divisibility of \(N\). Every such integer divides \(N\) up to sign because \(P(2)=N\), so no factor evaluates to zero. Values \(1\) and \(-1\) do not supply a divisor. For the actual carries of a pair \(1<x,y<N\), the two binary digit polynomials are monic and (2) is exactly their product. At least one irreducible factor of \(X(U)\) evaluates to an integer of absolute value greater than one, since the product of those values is \(x>1\). This absolute value divides \(x<N\) and hence is a proper divisor of \(N\). The argument does not require identifying which irreducible factors compose \(X\) or \(Y\).

The lift uses the integer values of the carries. Replacing (2) by its reduction modulo two yields only the carryless product and its factorization over \(\mathbb F_2[U]\); those irreducible factors do not generally specialize to divisors of \(N\). [Carryless coefficient calculation](antidiagonal-carries-and-binary-rank-aggregates.md#the-carryless-variant).

## Carry promises with a priced search

For a bound \(\kappa\), enumerate candidates \(c_j\in\{0,\ldots,n\}\) with at most \(\kappa\) nonzero internal positions and endpoints \(c_0=c_{2n}=0\). This gives at most \(\sum_{i\le\kappa}\binom{2n-1}{i}n^i\) candidates. Alternatively, enumerate at most \(\kappa\) change locations between adjacent carries, including the two boundary transitions, and the new value at each selected location. The number of candidates is at most \(\sum_{i\le\kappa}\binom{2n}{i}(n+1)^i\). This second promise allows arbitrarily long nonzero constant runs. In either search, discard sequences not satisfying the endpoints and stop at the first verified proper divisor.

There are \(n^{O(\kappa+1)}\) bit operations including all failed candidates and polynomial factorizations. A sufficient promise for success is that some proper factor pair has the searched carry property. In particular, if \(\kappa=O(Q_N/\log(n+1))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), this is a deterministic \(L_N[1/4,O(1)]\) splitter on that promise.

A related sufficient condition follows by summing (1). Write \(\operatorname{wt}_2\) for binary Hamming weight. Then

\[
\sum_j c_j
=\operatorname{wt}_2(x)\operatorname{wt}_2(y)-\operatorname{wt}_2(N).
\]

A bound on this defect bounds the number of nonzero internal carries, since they are nonnegative integers. No estimate here ensures such a split for every composite input. Complete factorization by repeated calls requires the promise, or another paid splitter, on each composite residual.
