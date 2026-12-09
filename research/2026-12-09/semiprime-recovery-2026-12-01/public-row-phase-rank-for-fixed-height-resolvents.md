# A public-row rank bound for fixed-height product-resolvent phase lists

This records the public-row refinement suggested in companion discussion of the [fixed-height product-resolvent receiver](../factor-recovery-from-fixed-height-product-resolvents.md). It strengthens the arbitrary-complex-node section of the [phase-quadrature audit](fixed-height-resolvents-and-phase-quadrature.md) without changing that frozen source. The claim is about one common uniformly accurate WORDWISE exponential list. It is not a lower bound for acquiring the scalar sum, for a nonlinear algorithm, or for jointly evaluating a structured list by another method.

Let N≥2, let s be real with |s|≤1/64, and define
\[
 K_s(r)=\frac1{1+(r-s)^2},\qquad m=\lfloor N/2\rfloor,
 \qquad r_0=2m-N\in\{0,-1\}.                              \tag{1}
\]
Suppose a list with arbitrary complex coefficients and arbitrary finite complex nodes satisfies
\[
 \widetilde K(r)=\sum_{\nu=1}^J c_\nu e^{z_\nu r},
 \qquad |\widetilde K(xy-N)-K_s(xy-N)|\le\delta            \tag{2}
\]
at every word of the full box 1≤x,y≤N. It is enough to assume this only on the public row x=2. If
\[
                  \delta\le\frac1{16\sqrt m},             \tag{3}
\]
then
\[
                    J\ge\frac m{32}\ge\frac N{96}.        \tag{4}
\]
There is no primality, compositeness, balance or unknown-factor premise. In the marked scalar H_N(s), the mark on this row is the known constant 2, so a wordwise guarantee for the marked summand gives the same result after dividing its error by 2. The point-query supplier is not asserted to accept arbitrary complex nodes; allowing them only strengthens this representation bound.

## The matrix uses only actual public words

For 0≤i,j<m put
\[
 A_{ij}=K_s(r_0+2(i-j)),\qquad
 B_{ij}=\widetilde K(r_0+2(i-j)).                           \tag{5}
\]
Every entry corresponds to x=2 and y=m+i−j. The latter lies between 1 and 2m−1≤N. Thus the error hypothesis gives |A_ij−B_ij|≤δ for every entry. Expanding (2) gives
\[
 B_{ij}=\sum_{\nu=1}^J
        (c_\nu e^{z_\nu r_0})e^{2z_\nu i}e^{-2z_\nu j}.
\]
Each summand is an outer product, even when coefficients and nodes are complex and B is nonnormal. Consequently rank(B)≤J.

The diagonal is constant and positive. Since |r_0−s|≤65/64,
\[
 A_{ii}\ge\frac{4096}{8321}>\frac{49}{100}.                \tag{6}
\]
To bound the squared row sums, extend the difference index to all integers. For any real a, choose an integer k so that a+2k∈[−1,1]. Then
\[
 \sum_{n\in\mathbb Z}\frac1{[1+(2n+a)^2]^2}
 \le1+2\sum_{j\ge1}\frac1{[1+(2j-1)^2]^2}
 \le1+2\sum_{j\ge1}j^{-4}<4.                              \tag{7}
\]
The last inequality follows already from Σj^−4≤1+∫_1^∞u^−4du=4/3. Apply this with a=r_0−s. It gives ||A||_F²<4m, uniformly in N and s.

## Perturbation and rank without a normality assumption

Set E=B−A. From the entrywise bound and (3),
\[
 \|E\|_F\le m\delta\le\sqrt m/16,
 \qquad \|B\|_F\le(2+1/16)\sqrt m<\sqrt{5m}.              \tag{8}
\]
Also δ≤1/16 and (6) give
\[
 \Re\operatorname{tr}B
 \ge m(49/100-\delta)>2m/5.                               \tag{9}
\]
For EVERY complex square matrix B, the nuclear-norm and singular-value inequalities imply
\[
 |\operatorname{tr}B|\le\|B\|_*
 \le\sqrt{\operatorname{rank}B}\,\|B\|_F.                 \tag{10}
\]
For clarity, if B=UΣV* is a singular-value decomposition, then tr B=tr(ΣV*U); each diagonal entry of the unitary V*U has modulus at most one. This proves the first inequality, and Cauchy–Schwarz on the nonzero singular values proves the second. No Hermitian or normality hypothesis is used.

Equations (8)–(10) yield rank(B)>4m/125≥m/32, hence (4); m≥N/3 for every integer N≥2. The stricter absolute wordwise accuracy used to certify the fixed-height interpolation receiver satisfies (3) with ample slack.

The proof uses a supplied uniform approximation on an explicit public row, not a hidden true pair. It permits signed and complex coefficients, off-real nodes and arbitrary dependence of the list on N. It does not constrain scalar-specific cancellation among physical words, a representation whose weights depend separately on x or y, nonlinear postprocessing, or a separate priced contraction of many nodes. No arithmetic target experiment or all-input factoring lower bound is claimed.
