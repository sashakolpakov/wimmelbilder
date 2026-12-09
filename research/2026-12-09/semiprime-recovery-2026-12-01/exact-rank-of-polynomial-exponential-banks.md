# Exact rank of polynomial-exponential banks on a Cartesian integer box

This note gives a polynomial-size set of physical words that tests every exact linear dependency in a written polynomial-exponential bank, followed by a randomized polynomial-bit procedure that selects genuinely independent words. It acquires exact rank with high probability; it does not acquire a well-conditioned frame, a fine Gram, useful factor visibility, or an unknown continuous parameter menu. The operation is separate from the normalized energy and parameter-selection sources in [residual-ideal concave parameter selection](residual-ideal-concave-parameter-selection.md).

## Finite statement

Let \(\mathcal D=X\times Y\), where \(X,Y\) are finite nonempty integer arithmetic progressions with nonzero step, specified by their first sites, steps, and binary lengths. Reversing a progression if necessary makes its step positive. The written bank is
\[
 f_i(x,y)=P_i(x,y)\exp[-q_i(x,y)/2],\qquad 1\le i\le k,                 \tag{1}
\]
where the \(q_i\) have real rational coefficients and total degree at most \(D\), and the \(P_i\) have rational, or Gaussian-rational, coefficients and total degree at most \(d\). Numerical \(k,d,D\) are charged; large numerical polynomial degree is not free merely because a sparse exponent is written in binary. No convexity of the \(q_i\) is needed. The rows to be spanned are the evaluation vectors \((f_1(w),\ldots,f_k(w))\), \(w\in\mathcal D\), over \(\mathbb R\) in the real case and \(\mathbb C\) in the complex case.

Put \(s=k\) for real numerators and \(s=2k\) for complex numerators, and define
\[
 R=s(s+1)d/2+(D-1)_+s(s+1)(s-1)/6,\qquad K=s(R+1).                \tag{2}
\]
For \(k\ge1\), take any \(\min(K,|X|)\) distinct sites of \(X\), and similarly for \(Y\); the first sites are one explicit choice. Their Cartesian grid \(\mathcal T\) has at most \(K^2\) words. **Every evaluation row on \(\mathcal D\) lies in the span of the rows on \(\mathcal T\).** Empty domains and \(k=0\) return rank zero directly.

For rational \(0<\delta<1\), a randomized algorithm of expected work polynomial in the written input, numerical \(k,d,D\), endpoint/step bit lengths, and \(\log(1/\delta)\), returns words in \(\mathcal T\) and a number \(r_0\) such that:

* the returned \(r_0\) evaluation rows are always genuinely independent;
* \(r_0\) never exceeds the actual bank rank;
* with probability at least \(1-\delta\), \(r_0\) is the full rank and the returned words span all evaluation rows on \(\mathcal D\).

This is one-sided randomized completeness, not a deterministic certificate that a reported deficient rank is the full rank. In particular, a nonzero modular minor is a sound independence witness, whereas an observed modular zero is not a sound dependence witness.

## A uniform line-zero bound

Consider at most \(s\) real functions \(u_i(t)=p_i(t)e^{a_i(t)}\), with real polynomial \(p_i,a_i\) of degrees at most \(d,D\). Every nonzero real linear combination has at most \(K-1\) distinct real zeros. To prove this, choose an independent analytic subfamily of size \(r\le s\); every prefix of that subfamily is independent. Its \(j\)-prefix Wronskian is
\[
 \mathcal W_j(t)=e^{a_1(t)+\cdots+a_j(t)}A_j(t),\qquad
 \deg A_j\le jd+(D-1)_+j(j-1)/2.                                 \tag{3}
\]
Each \(A_j\) is nonzero: linearly independent real analytic functions have a nonidentically-zero Wronskian. One elementary justification is Gaussian elimination on their Taylor series at a point, producing distinct initial orders; the leading coefficient of the resulting Wronskian is a nonzero Vandermonde in those orders. The derivative formula \((p e^a)'=(p'+a'p)e^a\) gives the degree bound in (3).

There are at most \(R\) distinct real roots among the prefix polynomials. Between consecutive roots, all prefix Wronskians are nonzero. Successive division by the first function and differentiation, followed by Rolle's theorem, then bounds a nonzero combination's zeros on that interval by \(r-1\). Equivalently, the nonvanishing prefix Wronskians supply the usual iterated weighted-derivative factorization; at every step the new first weight is nonzero and Rolle reduces the zero count by one. Including the cut points themselves gives at most
\[
 (R+1)(r-1)+R=r(R+1)-1\le K-1.                                  \tag{4}
\]
The bound is deliberately conservative. Repeated phases, zero numerators, and special parameter values causing dependencies are handled by taking the independent subfamily; no algorithm for that subfamily is assumed in this proof. A complex combination has a nonzero real or imaginary component in the span of the real/imaginary numerator parts, hence the choice \(s=2k\) covers complex numerators. Complex coefficients multiplying a real bank do not require doubling.

Now suppose a linear combination of (1) vanishes on \(\mathcal T\). At each selected \(y\), if \(X\) is long, the line-zero bound makes the combination identically zero in real \(x\); if \(X\) is short, the selected sites already contain all of \(X\). Thus it vanishes at every physical \(x\in X\) and every selected \(y\). Apply the same argument in \(y\), for each such physical \(x\). The combination vanishes on \(\mathcal D\). Equality of the two annihilators proves the asserted row-span equality. Affine substitution handles nonunit progression steps without changing polynomial degrees.

## Formal monomial rank, without evaluating the exponentials

Choose a positive integer \(H\) such that every coefficient of \(Hq_i/2\) is an integer; a product of the written denominators, including the factor 2, suffices and has polynomial bit length. At every integer grid word,
\[
 e^{-q_i(w)/2}=\xi^{n_i(w)},\qquad n_i(w)=Hq_i(w)/2\in\mathbb Z,
 \qquad \xi=e^{-1/H}.                                             \tag{5}
\]
The only transcendence input is the classical transcendence of \(e\): if \(\xi\) were algebraic, then \(e=\xi^{-H}\) would be algebraic. Thus a rational polynomial in \(\xi\) vanishes exactly when it is the zero polynomial. The same holds over \(\mathbb Q(i)\), since algebraicity over that number field would imply algebraicity over \(\mathbb Q\).

Clear numerator coefficient denominators by nonzero rational column scalings. In each column subtract the least exponent on \(\mathcal T\). These nonzero monomial column scalings leave rank unchanged. The resulting formal matrix has entries
\[
 \mathcal A_{wi}(X)=c_{wi}X^{e_{wi}},\qquad
 c_{wi}\in\mathbb Z\ \text{or}\ \mathbb Z[i],\quad 0\le e_{wi}\le\Delta. \tag{6}
\]
Its rank over \(\mathbb Q(X)\), or \(\mathbb Q(i)(X)\), equals the actual rank at \(X=\xi\). Every exponent is computed by rational polynomial evaluation on a polynomial-size grid. The numerical exponents can be enormous, but their bit lengths, and \(\log(\Delta+1)\), are polynomial in the stated input and numerical degrees.

Let \(A\ge1\) bound the absolute values of the real and imaginary parts of all \(c_{wi}\). Every minor has degree at most \(k\Delta\), and every one of its coefficients has complex absolute value at most
\[
 C=k!(2A)^k.                                                     \tag{7}
\]
Indeed, its determinant has at most \(k!\) monomial products, including all products that collide at a common exponent. These bounds have polynomial bit length and require no determinant expansion.

Choose an odd prime \(p>\max\{C^2+1,\,1+k\Delta/\delta\}\). Random search in a sufficiently large dyadic interval, with exact polynomial-time primality tests, takes expected polynomial bit work. Reduction modulo \(p\) cannot kill a nonzero integer minor coefficient. For Gaussian integers it cannot do so under any map \(i\mapsto\iota\), \(\iota^2=-1\), in a field of size \(p\) or \(p^2\): otherwise \(p\) would divide the positive integer norm of that coefficient, which is at most \(C^2<p\). A field of degree at most two and such a root are acquired by ordinary randomized polynomial-time finite-field arithmetic; real banks use \(\mathbb F_p\) directly.

Choose a uniform nonzero field element \(a\), evaluate every monomial in (6) by binary modular exponentiation, and perform exact Gaussian elimination. Every nonzero evaluated minor is a nonzero formal minor and hence a genuinely nonzero actual minor. If the formal rank is \(r>0\), fix any one of its nonzero \(r\)-minors for the probability argument. It remains a nonzero polynomial after reduction and has degree at most \(k\Delta\), so the chance that it vanishes at \(a\) is at most
\[
 \frac{k\Delta}{|\mathbb F|-1}<\delta.                            \tag{8}
\]
No algorithm is required to find that witness minor before sampling. Pivot rows from elimination give the promised physical words. Rank zero is automatically handled. The algorithm neither expands the \(k!\) terms nor scans a numerical exponent range; the exponent work is polynomial in their binary lengths.

## Scope for physical product banks

For any **supplied rational** finite menu of convex cubic residual-ideal profiles, (1) has \(D=3\), so the full Cartesian raw box admits this exact-rank acquisition. Ordinary polynomial masks can be included in \(P_i\), paying their degree. This does not acquire the profile parameters themselves. A finite union of supplied Cartesian/AP boxes can be handled box by box and its test grids concatenated, charging the number of boxes. Arbitrary product caps, modular inverse masks, clipped polygons, and other non-Cartesian guards do not automatically inherit the grid theorem: the grid must consist of admitted words, or an additional guard-specific span theorem must be supplied. In more than two coordinates the same proof uses \(K^n\) words, with the dimension dependence explicitly retained.

Exact rank also gives no numerical conditioning promise. Already the two real profiles \(e^{-Bx}\) and \(e^{-2Bx}\) on \(x\in\{0,1\}\) have full rank, while their normalized Gram's smallest eigenvalue is of order \(e^{-2B}\). The integer \(B\) may have a short binary encoding. This example does not preclude a separate positive-integral or stable-frame construction; it shows why the modular rank certificate itself cannot be used as such a construction. No factorization success or all-input quarter-scale source follows from exact rank alone.
