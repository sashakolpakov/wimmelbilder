# A signed complement test for periodic choices of Gaussian cusp windows

Use the [periodized Gaussian cusp readings](gaussian-windows-on-the-permuted-cusps-of-the-heat-coefficient.md), with \(m=\log_2 q,\ W=8\sqrt m,\ 8m\le V\le16m,\ t=2\pi V/q\). The native choice is \(V=2\pi m/\log 2\). Fix \(q,V\) on a common input-length band \(U<N\le2U\), where \(U\asymp q/m\) and \(2U\le q/(64m)\). Such bands include the full canonical length classes in the [single-coefficient construction](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md) as \(m\) grows.

For a given band, let \(P\) be a positive integer. Allow complex coefficients of modulus at most one on any subset of the denominators \(c\le\sqrt q/(512m)\) dividing \(P\). The choices and weights may be arbitrary functions of \(N\bmod P\). At input \(N\), let \(F_{\rm win}(N)\) be their weighted sum of Gaussian rows multiplied by \(2e^{tN}/q\). A calibration affine in \(N\), with coefficients allowed to vary by residue modulo \(P\), may be added to \(F_{\rm win}\).

For all sufficiently large bands and even \(P\le\sqrt q/m\), this reading has absolute error at least \(1/2-o(1)\) against the full normalized Fourier coefficient on at least one of three odd nonsquares in the band. If \(1\le P\le q^{1/3}\), at least \(q^{1/2-o(1)}\) distinct inputs in the band have such an error. These latter inputs are composite, have no prime divisor at most \(B=\exp(\sqrt{\log q})\), and are not perfect powers. Here the comparison concerns the signed value of the complete coefficient on each input; its modulus is taken only after subtraction. The common-period hypothesis constrains both the denominator support and how its weights are selected.

## Curvature with fixed residue data

The full reading in this normalization is
\[
 F_{\rm all}(N)=\frac{2e^{tN}}q\sum_{a\bmod q}^{*}
         e(-Na/q) A((a+iV)/q)
   =\sum_{j\ge0}(-1)^j\sigma_1(N+jq/2)e^{-tjq/2}.
\]
The finite Ramanujan projection proves the equality, since \(0<N<q/2\). The tail is \(O(q^2e^{-\pi V})=o(1)\) uniformly. Thus a second difference of three full readings approximates the corresponding integer second difference of divisor sums to \(o(1)\).

Fix one input residue modulo \(P\). Freeze the coefficients, their list, and the numbers \(c_c(N)\) at that residue. The leading term in the Gaussian row formula then gives a smooth extension \(F(v)\) to real \(v\) in the band, with the same affine calibration. At sites of that residue,
\[
 F_{\rm win}(N)=F(N)+O(e^{tN}q^{-11}).
\]
In the normalized integral for a single row, the dependence on \(v\) is \(q^{-1}e^{tv}e(-vs/q)\), times the frozen Ramanujan multiplier, the Gaussian, and \(B_c(s)\) from the companion formula. Two derivatives give the factor \((t-2\pi i s/q)^2\). On the band \(e^{tv}=O(1)\) and Gaussian integration bounds the absolute second derivative by
\[
 \sup_v |F''(v)|
 \ \ll\ \frac{W(m^2+W^2)}{q^3}
 \left((1+q/V)C_0^2+
        \frac{q^2}{V^2}\log(2+C_0)\right)
 \ \ll\ m^{3/2}/q ,
 \qquad C_0=\left\lfloor\frac{\sqrt q}{512m}\right\rfloor .
\]
Indeed \(|c_c(N)|\le c\), and the rational amplitude is bounded by \(O(1+q/V+q^2/(c^2V^2))\). The affine part has zero second derivative. The same bound allows windowing the constant term of the original inverse-cusp entries before modular permutation: after division by \(V^2\), its magnitude is \(O(1+q/V)\) and it has the same Gaussian factor. The error from its nonzero harmonics obeys the same contour estimate.

For an integer step \(D\) divisible by \(P\), write \(\Delta_D^2 f(n)=f(n+2D)-2f(n+D)+f(n)\). Integrating \(F''\) over the two steps bounds \(|\Delta_D^2 F|\) by \(O(D^2m^{3/2}/q)\). The \(O(q^{-11})\) approximation adds negligible error. An actual triple with \(|\Delta_D^2\sigma_1|\ge2\) and \(D^2m^{3/2}/q=o(1)\) therefore has at least one member where \(|F_{\rm all}-F_{\rm win}|\ge1/2-o(1)\), since the absolute coefficient sum of the difference operator is four.

## An explicit nonsquare triple

For even \(P\le\sqrt q/m\), take \(D=P\) if \(v_3(P)\) is odd and \(D=3P\) otherwise, so \(e=v_3(D)\) is odd. Choose an odd \(z\) coprime to five and divisible by \(3^{(e+1)/2}\), with \(N_0=5z^2\) in the middle third of the band. The admissible \(z\)'s have gaps \(O(\sqrt P)\), since \(3^{e+1}\le3D\le9P\). The available interval in \(z\) has length comparable to \(\sqrt U\), and \(2D=o(U)\). This yields \(N_0,N_0+D,N_0+2D\) in the band for large \(q\).

All three are odd nonsquares. The first has \(\sigma_1(N_0)=6\sigma_1(z^2)\equiv2\pmod4\), since the divisors of an odd square pair off apart from its odd square root. Each successor has exact 3-adic valuation \(e\). As \(e\) is odd, \(1+3+\cdots+3^e\) is divisible by four, so both successor divisor sums are zero modulo four. The second difference is \(2\bmod4\), whereas \(D^2m^{3/2}/q=O(m^{-1/2})\). This version names small prime divisors explicitly.

## Many inputs surviving trial division and perfect-power tests

Now suppose \(P\le q^{1/3}\). Choose primes \(B<p,r<2B\) with \(p\equiv1\bmod4,\ r\equiv3\bmod4,\ r\nmid30P\). For sufficiently large \(q\) the fixed-modulus prime number theorem gives \(\gg B/\log B\) choices in each class; at most \(O(\log q/\log B)\) primes of this size divide \(30P\). Set \(D=30Pr\). Then \(v_r(D)=1\) and \(D^2m^{3/2}/q\le q^{-1/3+o(1)}\). [Prime number theorem in fixed arithmetic progressions](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf)

Take \(N_0=p r^2 u^2\) in the middle third of the band. The interval of eligible integers \(u\) has length \(Y\asymp\sqrt{U/p}/r=q^{1/2-o(1)}\). All \(N_j=N_0+jD\) for \(0\le j\le2\) remain in the band. We sieve this interval of \(u\)'s to avoid the prime divisors up to \(B\) of
\[
 f(u)=u(pr^2u^2+D)(pr^2u^2+2D).
\]
For a prime \(\ell\le B\) let \(\rho_\ell\) count its forbidden residues. At \(2,3,5\) the only forbidden residue is zero. For larger primes the two quadratics and the linear factor exclude at most five residues. Thus \(a_\ell=\rho_\ell/\ell\le5/7\). We have \(A=\sum_{\ell\le B}a_\ell\ll\log\log B\); for instance \(\sum_{\ell\le B}1/\ell\le e\log\zeta(1+1/\log B)\ll\log\log B\) by the Euler product and the integral bound on \(\zeta\). Consequently \(\prod(1-a_\ell)\ge e^{-4A}\).

Use the odd Bonferroni cutoff \(J\), the first odd integer above a sufficiently large fixed multiple of \(1+\log\log B\). The truncated independent inclusion-exclusion sum is at least \(\prod(1-a_\ell)-A^{J+1}/(J+1)!\ge\tfrac12\prod(1-a_\ell)\). Indeed its error is bounded by the elementary symmetric sum of degree \(J+1\), by the upper and lower Bonferroni inequalities. For the actual integer interval the CRT gives count \(Y\prod_{\ell\in T}a_\ell+O(\prod_{\ell\in T}\rho_\ell)\) on an intersection indexed by \(T\). The total endpoint error through \(J\) is at most \(O((6B)^{J+1})=q^{o(1)}\). Removing multiples of \(p\) costs at most \(Y/p+1\). Hence \(\gg Y/(\log B)^{C_1}=q^{1/2-o(1)}\) values of \(u\) remain for an absolute \(C_1\).

For each survivor \(N_0\) has exact \(p\)-valuation one and \(\sigma_1(N_0)=(p+1)\sigma_1((ru)^2)\equiv2\bmod4\). Both successors have exact \(r\)-valuation one, hence divisor sums divisible by \(r+1\equiv0\bmod4\). All three are composite, free of prime divisors through \(B\), and have a prime of exponent one, excluding every proper perfect power. Their positions are respectively \(0,D,2D\bmod r^2\), three distinct residues. Each fixed position strictly increases with positive \(u\), so the triples are disjoint. Applying the second-difference estimate gives the claimed count of failures. The counting argument proves existence and does not require a cheap search for the witnesses.

For the native heat multiplier an error \(qm^2\) on the unscaled coefficient creates less than \(1/12\) normalized error. Thus these complementary contributions exceed the native tolerance even after the indicated arithmetic preprocessing. The result applies to the specified periodic Gaussian choices and affine calibrations. It leaves unrestricted full-input choices, hard cusp boundaries, nonlinear postprocessing and joint evaluation of the omitted terms open.
