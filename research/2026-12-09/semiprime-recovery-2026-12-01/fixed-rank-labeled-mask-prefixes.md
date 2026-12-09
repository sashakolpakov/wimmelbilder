# Sampling numerical Fourier addresses from a fixed sequence of labeled masks

The two period-eight windows used in the balanced-factor experiment have an efficiently summable product spectrum when the dilations in the sequence have a fixed number of generators and small integer coordinates. This includes a logarithmic number of readings at dilations in an arithmetic progression, even when its starting point and step have the size of the input modulus. The output is the numerical address. Its gcd with the modulus can be tested immediately. [Original windows](constant-contrast-factor-bit-masks.md) · [Repeated labeled experiment](repeated-labeled-fourier-scans.md)

## Numerical address and cost

Let \(N\ge3\) be odd, \(8\mid D\), and \(e_N(v)=\exp(2\pi i v/N)\). Take positive exponents \(h_i\), labels \(s_i\in\{-1,1\}\), and public integers \(a_i=\sum_{j=1}^d c_{ij}b_j\bmod N\). Write \(H=\sum_i h_i\), \(C=\max(1,\max |c_{ij}|)\). Fix \(d\). All inputs, including the representation of the dilations, are supplied. With \(A,B\) the original window polynomials at \(m=8,r=1\), define
\[
   T(k)=\prod_i |A(e_N(a_i k))+s_iB(e_N(a_i k))|^{2h_i}.
\]
For any \(0\le z<N\) we can compute \(\sum_{k=0}^z T(k)\) with certified absolute error \(2^{-b}\) in bit work polynomial in \(C,H,\log(D+1),\log N,b+1\). The polynomial depends on \(d\). On a nonzero spectrum this yields an exact random numerical address with probabilities proportional to \(T(k)\) in expected polynomial bit work. A zero spectrum can be detected. Thus \(C,H\le \exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), is compatible with quarter-exponent work for fixed \(d\) and ordinary input-size \(D\). For \(a_i=u+iv\), \(i<t\), one can take \(d=2,C\le t+1\).

### Approximate each geometric denominator on its own interval

Writing \(X=e_N(a_i k)\), summing the two windows by their eight residue classes gives exactly
\[
 A(X)+s_iB(X)=\frac{(1-X^D)+s_i X^{5D+1}(1-X^2)(1-X^{8D})}{1+X^4}.
\]
No denominator vanishes on the odd grid. Put \(x_j=[b_jk]_N/N\), \(r_i=[4a_i k]_N\), and \(\delta_i=2r_i-N\). Here \([\,]_N\) denotes the least nonnegative residue. The odd integer \(|\delta_i|\) lies between 1 and \(N\). Partition these magnitudes into consecutive integer intervals \([l,u]\) with \(u=\min(N,\lfloor 11l/10\rfloor)\), starting the next at \(u+1\). There are \(O(1+\log N)\) intervals. Record the side of zero as well. On one such interval and side set \(D_0=1-\exp(\pi i\,\operatorname{sgn}(\delta_i)l/N)\). Then
\[
 |D_0|\ge2l/N,\qquad
 \left|1-\frac{1+X^4}{D_0}\right|\le \frac{\pi(u-l)}{2l}\le\pi/20<1/4 .
\]
Replace \(1/(1+X^4)\) by \(D_0^{-1}\sum_{\nu=0}^{J}(1-(1+X^4)/D_0)^\nu\). Relative error per reciprocal is at most \(4^{-J-1}\) by the finite geometric identity. The formula is exact at the center. Every exact window has absolute value at most \(17D/4\) by the sum of its absolute coefficients. Across a product and its conjugate the multiplicative error is at most \((1+4^{-J-1})^{2H}-1\). This absolute-error estimate also applies at zeros because the numerator is retained. Choose \(J=O(1+b+\log N+H\log(D+1)+\log(H+1))\) with truncation error at most \(2^{-b-2}\) after summing \(N\) addresses.

The required cells can be listed in polynomial time at fixed \(d\). In the cube of the \(x_j\), draw the hyperplanes where \(4\sum_j c_{ij}x_j\) crosses an integer, a half-integer, or a translated shell boundary on either side of that half-integer. Use both endpoints of the scaled integer shells so boundary grid points are assigned their exact side and interval. The range has length \(O(dC)\) per row. An arrangement of \(L\) such hyperplanes has \(O_d((1+L)^d)\) relatively open faces including lower-dimensional ones. Incrementally intersect faces with the new halfspaces and their boundaries, discarding empty intersections by rational linear programming. Record equality and strict inequalities on each face, so each grid point appears exactly once. Faces between adjacent integer shells that contain no relevant residue can be discarded.

### Sum over the addresses in each cell

Use \(2d\) formal variables \(X_j=e_N(b_jk)\), \(Y_j=e_N(Db_jk)\). Each approximated factor and its conjugate is a Laurent polynomial in these variables. After collecting terms the exponents in every coordinate have absolute size \(O(CH(J+1))\). The factor \(D\) occurs only in the substitution for \(Y_j\). Thus expansion by ordinary polynomial multiplication takes polynomial work at fixed \(d\). Each resulting monomial evaluates to \(e_N(\omega k)\) for a known \(\omega\).

For a cell and prefix, introduce integer variables \(k,t_1,\ldots,t_d\) with \(0\le k\le z\), \(0\le b_j k-Nt_j<N\), using \(0\le b_j<N\). Substitute \(x_j=(b_j k-Nt_j)/N\) in the cell constraints. Clearing rational denominators turns strict inequalities on integer expressions into weak inequalities with shifted endpoints. The resulting bounded rational polytope in dimension \(d+1\) has exactly one lattice point per selected address. Its short rational lattice-point generating function can be computed in fixed-dimensional polynomial time. This is the external algorithm used in this step. [Barvinok–Woods, Section 3](https://arxiv.org/pdf/math/0211146)

To obtain \(\sum e_N(\omega k)\) specialize this generating function at \((e_N(\omega),1,\ldots,1)\). Individual denominators of the short formula may vanish. Deform all coordinates by multiplying coordinate \(j\) by \(\exp(\lambda_j u)\). Take an integer vector \(\lambda=(1,L,\ldots,L^d)\) with nonzero inner product against every denominator direction. Testing \(L\) up to one plus \(d\) times the total number of directions suffices. On this line each vanishing binomial has a simple zero. Take the constant Laurent coefficient termwise, calculating series through the maximum number of denominator factors in a term, bounded in fixed dimension. The whole generating function is a finite sum regular at \(u=0\), so the constant coefficient is the desired value. Poles are detected by exact modular arithmetic. A nonvanishing binomial at the specialization has magnitude at least \(2\sin(\pi/N)\); the derivative of a vanishing one has nonzero integer magnitude. This permits certified absolute-error evaluation.

For the bit estimate, all exponent vectors of the short generating function have polynomial bit length. In the cell approximation a reciprocal center has size at most \(N/2\), and polynomial coefficient \(1\)-norms before collecting terms are at most \(\exp(O(H(J+1)\log(2N)))\) times elementary numerator constants to power \(O(H)\). Series differentiation to fixed order uses only powers of integers of polynomial bit length. Computing the short-form sums and polynomial coefficients by interval arithmetic therefore needs only polynomially many additional bits beyond \(b\). Equivalently, the expanded geometric polynomials can be built by binomial formulas and convolution layer by layer, bounding the sums of absolute coefficients at each layer by the product of the individual norms. Allocate the remaining absolute error across the polynomial number of cells, monomials and rational terms. This controls cancellation as well as the error from approximating the roots of unity.

The exact total is \(N\) times an integer. Indeed the product before taking the absolute square has integer coefficients, and Parseval on the \(N\)-grid sums the squared integer coefficients folded modulo \(N\). Absolute error \(1/4\) detects total zero. Otherwise total at least \(N\) makes arbitrary-precision normalized prefix masses available with polynomial bit cost. Binary search the cumulative probabilities against a single uniform real represented by random bits. With precision \(b'\), the probability of a still-ambiguous comparison anywhere is \(O(N2^{-b'})\) by the union bound over all CDF boundaries. Beginning at \(O(\log N)\) bits and refining gives exact sampling at the stated expected cost.

## Factor incidence of random generators when powers are averaged

Suppose \(N=pq\) with \(p<q<2p\). Retain the fixed coordinate rows, exponents and labels, and choose each \(b_j\) independently uniformly modulo \(N\). Consider the address law proportional to \(\mathbb E_b T(k)\). This is the order of averaging used to amplify odds with independent readings in the earlier experiment.

In \(d\) indeterminates let \(P\) be the product of the actual spatial window polynomials after substituting \(\prod_j Z_j^{c_{ij}}\) for the variable of the \(i\)-th window. Its Laurent coefficients \(\alpha_v\) have support in a box of coordinate widths
\[
       W_j=1+13D\sum_i h_i |c_{ij}|.
\]
Assume \(W_j\le N\) and \(P\ne0\). At an address of order \(m\) the expected power equals the \(m^d\)-grid mean \(E_m\) of \(|P|^2\), because the \(d\) generator phases are independent and uniform on that grid. Thus \(E_N=\sum_v|\alpha_v|^2>0\). Folding modulo \(m\) and Cauchy–Schwarz give \(E_m\le E_N\prod_j\lceil W_j/m\rceil\). The ratio of total proper-gcd weight to unit weight consequently satisfies
\[
 \frac{(p-1)E_p+(q-1)E_q}{\varphi(N)E_N}
 \le\frac{\sum_{m=p,q}(m-1)\prod_j\lceil W_j/m\rceil}{(p-1)(q-1)} .
\]
At balanced width \(D=O(\sqrt N)\) and fixed \(d\), \(CH\le\exp(O(Q_N))\) gives at most \(N^{-1/2}\exp(O(Q_N))\). This is far below the inverse-quarter success needed for direct gcd hits. Conditioning on one chosen generator tuple and then normalizing gives a different law. Determining which publicly selectable tuples have large proper-gcd power remains an incidence question. The independently averaged experiment with one fresh dilation per reading achieves its success bias by letting the number of independent generator coordinates grow. The fixed-dimensional running-time guarantee above applies to the prescribed tuple and representation.

The same estimate gives a constraint when considering larger \(d\). If \(D\le c\sqrt N\) and \(W_j\le N\), achieving averaged proper-gcd probability at least \(\exp(-KQ_N)\) for comparable primes requires
\[
       d\log(2+20cCH)\ \ge\ \tfrac12\log N-O_K(Q_N+1).
\]
Indeed \(\lceil W_j/m\rceil\le2+20cCH\) at either prime and the prefactor is \(O(1/\sqrt N)\). This prices the previous averaging scheme at variable dimension; the algorithm for fixed \(d\) has no uniform variable-dimensional cost bound.

Direct summation of the signed spatial windows verified the rational mask identity at 3,450 grid addresses, spanning seven odd moduli, three widths and both signs. The largest error relative to \(\max(1,|A+s_iB|)\) was below \(2.0\times10^{-14}\). The largest observed center ratio was below \(0.136\). These finite checks tested the mask identity and local approximation. The complexity result for prefix sums uses the fixed-dimensional generating-function theorem.
