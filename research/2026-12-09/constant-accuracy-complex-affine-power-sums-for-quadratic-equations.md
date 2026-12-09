# Constant-accuracy complex affine power sums for quadratic equations

Consider a binary-encoded integer rectangle and at most 60 affine forms \(F_j(X,Y)\) with complex dyadic coefficients. Each has a positive integer exponent \(e_j\) written in binary. Even when every \(|F_j|\) lies between \(3/4\) and \(5/4\) on the real rectangle and the product below is positive real there, approximating the unnormalized sum

\[
 S=\sum_{(X,Y)\ \mathrm{in\ the\ integer\ rectangle}}\!
       |\Phi(X,Y)|^2,\qquad \Phi=\prod_j F_j^{-e_j},
\]

to absolute error \(1/4\) is NP-hard. The same holds for a factor-two approximation or an estimate of \(\log S\) with absolute error \(\log 2\). A single call suffices in each case. On these instances \(|\Phi|^2=\Phi^2\), so doubling the written exponents also gives the result for the sum of the unsquared reciprocal product.

## The public rectangle and a fixed basis

Manders and Adleman's Theorem 1 gives NP-completeness of deciding whether \(aX^2+bY=c\) has a solution in nonnegative integers for binary \(a,b,c\in\{0,1,\ldots\}\). We use their domain, including zero. The rectangle \(0\le X,Y\le c\) contains a witness whenever one exists. Each variable with positive coefficient is bounded by \(c\) in any solution, and a variable with zero coefficient may be set to zero. This also covers \(c=0\). [Manders and Adleman, Theorem 1 in the authors' report](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1976/Archive/ERL-m-615.pdf) · [Journal publication](https://doi.org/10.1016/0022-0000(78)90044-2)

Put \(Q=aX^2+bY-c\), and let \(\ell_{ij}=1+iX+jY\) for nonnegative indices \(i+j\le4\). These 15 fourth powers form a rational basis for polynomials of total degree at most four in \(X,Y\). Indeed, their monomial coefficient matrix, up to transposition and nonzero multinomial column factors, evaluates \(i^u j^v\), \(u+v\le4\), on the triangular index set. In the basis \(\binom{i}{u}\binom{j}{v}\), ordering by total degree gives a triangular evaluation matrix with unit diagonal. The change to monomials is invertible. Let \(D\ge1\) be the absolute determinant of the fixed integer coefficient matrix. Its adjugate computes integers \(q_{ij}\) satisfying

\[
           DQ^2=\sum_{i+j\le4}q_{ij}\ell_{ij}^4 .
\]

The basis and \(D\) are independent of the input. For input bit length \(s\ge1\), the \(q_{ij}\) have \(O(s)\) bits, since the coefficients of \(Q^2\) do and the adjugate is fixed.

## Positive reciprocal product and uniform error

Let \(T=(c+1)^2\), \(\kappa=\operatorname{bitlen}(T)+8\), \(U=1+4c\), \(A=1+\sum|q_{ij}|\), and choose

\[
 m=s+4+\operatorname{bitlen}(32\kappa A U^8),\qquad \delta=2^{-m}.
\]

Writing \(q,\ell\) for each coefficient and its form, set

\[
 \Phi=\prod_{q>0}(1+4\delta^4\ell^4)^{-\kappa 2^{4m} q}
      \prod_{q<0}(1-\delta^4\ell^4)^{-4\kappa 2^{4m}|q|}.
\]

Omit zero coefficients, with the empty product equal to one. For \(t=\delta\ell\) and \(\iota^2=-1\), the quartic \(1-t^4\) equals \(\prod_{r=0}^3(1+\iota^r t)\), while \(1+4t^4=\prod_{r=0}^3(1+\iota^r(1+\iota)t)\). Thus the displayed product uses at most 60 affine reciprocal factors with the required exponents. Throughout the real box, \(|\ell|\le U\) and \(\sqrt2\,\delta U<1/4\), so every affine factor satisfies \(|F_j-1|<1/4\). The two quartic bases are positive.

For \(0\le v\le1/2\) the errors \(v-\log(1+v)\) and \(-v-\log(1-v)\) both lie in \([0,v^2]\). Applying these bounds to the quartic bases and adding their first-order terms gives, throughout the real box,

\[
 \log\Phi=-4\kappa DQ^2+e,\qquad
 0\le e\le16\kappa A\delta^4 U^8<2^{-s}.
\]

All parameters can be constructed in polynomial bit time. In particular \(m=O(s)\), the dyadic coefficients and exponents each have \(O(s)\) bits, and the number of factors is fixed. The sum uses the counting measure on the stated rectangle.

## Reading the gap

A solution contributes at least one to \(S\). In a no instance every integer point has \(|Q|\ge1\), and hence

\[
              0<S\le T\exp(-8\kappa D+2^{1-s})<1/100 .
\]

Here \(\log T\le\operatorname{bitlen}(T)\), \(D\ge1\), and \(2^{1-s}\le1\). An additive \(1/4\) estimate can be compared with \(1/2\). A factor-two estimate can be compared with \(1/4\), and a \(\log S\) estimate of the stated accuracy can be compared with \(-2\). The origin contributes at least \(\exp(-8\kappa D c^2)\), and \(S\le T\exp(2^{1-s})\). A factor-two answer therefore admits a compact mantissa and an \(O(s)\)-bit binary exponent even when the sum is very small. All constants are independent of the coefficients of the input equation.

The reduction concerns deterministic polynomial bit time in the written input length. It gives no quantitative exponential-time lower bound and imposes no hardness conclusion on the special \(XY-N\) bank. The earlier local construction supplies the quartic-to-affine identity and logarithmic estimate for that bank. An existing general polygon evaluator charges the numerical powers, and a separate short-window algorithm exploits divisors of nearby products. [Binary powers and product concentration](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md) · [Complex affine reciprocal measurements](semiprime-recovery-2026-12-01/complex-affine-reciprocal-measurements-on-lattice-polygons.md) · [Short factor windows](summing-binary-affine-powers-on-short-factor-windows.md)
