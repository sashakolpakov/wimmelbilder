# Fourier sampling for a soft Jacobi factor panel

Let \(H_1,\ldots,H_t\) be positive, explicitly factored integers. Suppose each row \(H_i\) contains two distinct odd primes \(b_i,c_i>T\), both to the first power, and neither divides another row. Write
\[
 P=8\prod_{\substack{\ell\ {\rm odd\ prime}\\\ell\mid\prod_iH_i}}\ell,
 \qquad w(r)=\mathbf1_{\,r\ {\rm odd}}\;2^{-t}
                \prod_{i=1}^t(1+\eta_i(H_i/r)),\quad \eta_i\in\{-1,1\}.
 \tag{1}
\]
Use the ordinary Jacobi symbols on positive odd representatives, extended periodically; every even residue has weight zero. The normalized Fourier coefficient is \(\widehat w(k)=P^{-1}\sum_{r\bmod P}w(r)e(-kr/P)\), with \(e(x)=\exp(2\pi i x)\).

**Result.** Any requested coefficient has an exact expression computable in polynomial bit time. A frequency drawn with probability proportional to \(|\widehat w(k)|^2\) can be sampled exactly in expected polynomial bit time. One may also prescribe which rows have zero or nonzero private frequency coordinates. No table of \(P\) frequencies or \(2^t\) sign products is required. These polynomial costs are in the written panel and frequency lengths. For a Gaussian physical window whose width is comparable to a private prime, one can also sum over all frequencies at that prime to any requested absolute precision while fixing every other coordinate.

The disjointness argument, the spectral mass test for sharp intervals and the Poisson summation over one private prime arose in the collaborative research discussion.

## One coefficient chooses at most one row subset

Expand (1) over subsets \(S\subseteq\{1,\ldots,t\}\), with coefficient \(2^{-t}\eta_S\), where \(\eta_S=\prod_{i\in S}\eta_i\). Write \(H_S=\prod_{i\in S}H_i\). The corresponding unsigned function \(f_S\) is \((H_S/r)\) at odd \(r\), zero elsewhere. Use the CRT moduli \(m=8\) and all odd \(\ell\mid P\). At global frequency \(k\) the local frequency is
\[
                    \nu_m=k(P/m)^{-1}\pmod m .
\]
With normalized transforms, \(\widehat f_S(k)\) is the product of the local transforms. At odd \(\ell\) put \(v=v_\ell(H_S)\). For the three possible types these transforms are
\[
\begin{array}{c|cc}
 &\nu=0&\nu\ne0\\ \hline
 v=0                         &1&0\\
 v>0\text{ even}             &1-1/\ell&-1/\ell\\
 v\text{ odd}                &0&(\frac{-\nu}{\ell})\,\tau_\ell/\ell ,
\end{array}                                                    \tag{2}
\]
where \(\tau_\ell=\sqrt\ell\) for \(\ell\equiv1\bmod4\) and \(i\sqrt\ell\) for \(\ell\equiv3\bmod4\). These follow from the transforms of the constant, the unit indicator and the Legendre character, respectively, with the classical quadratic Gauss sum evaluated using \(e(+x/\ell)\). In particular an even positive exponent retains its Jacobi zero. [Murty and Pathak, Theorem 1.1](https://www.cmi.ac.in/~siddhi/Quadratic_Gauss_Sum.pdf)

Write \(H_S=2^v u\) with \(u\) odd. The dyadic factor is the eight-point transform of
\[
 g_S(x)=\mathbf1_{x\ {\rm odd}}(2/x)^v(-1/x)^{(u-1)/2}.
\]
This accounts for both the numerator's two-part and the reciprocity sign. The empty subset has the unit value on every odd coordinate and the indicator of oddness at 8.

For each private prime of row \(i\), (2) requires local frequency zero if \(i\notin S\), and nonzero if \(i\in S\). The two private primes must give the same decision. These tests either return zero or identify the sole possible subset \(S\). Evaluate its remaining factors and multiply by \(2^{-t}\eta_S\); they may still give zero. Hence the supports of all \(2^t\) constituent transforms are pairwise disjoint. The computation uses CRT inverses, Legendre symbols and the rational factors in (2). The square roots can be stored as one square root of a product of distinct written primes; the dyadic sum uses eighth roots of unity. This is a polynomial-size exact representation, and ordinary guarded arithmetic also gives requested absolute bits. One private prime per row suffices for disjointness. Two give the quantitative pointwise bound below.

## Exact sampling of Fourier power

Put \(\rho_S=\prod_{\ell\mid H_S,\ \ell\ {\rm odd}}(1-1/\ell)\). Parseval and disjointness give
\[
  E=\sum_{k\bmod P}|\widehat w(k)|^2
      =\frac{4^{-t}}{2}\sum_S\rho_S.                            \tag{3}
\]
The factor \(1/2\) is the proportion of odd physical residues. Select a uniform subset \(S\) and an independent uniform **odd** residue \(R\bmod P\). Accept if \((R,H_S)=1\); the empty subset always passes. Equivalently test the gcd with the odd part of \(H_S\) using an unrestricted uniform residue. The accepted subset has probability proportional to \(\rho_S\). Each \(\rho_S\) is at least \(1/(1+\log_2 P)\), since the product of \(\ell/(\ell-1)\) over any \(n\) distinct primes is at most \(n+1\). The acceptance probability, times \(2^{-t-1}\), is \(E\). Thus the normalizing constant also has a randomized relative approximation in polynomial time with the usual inverse-square accuracy cost.

Conditional on this \(S\), draw its local frequencies independently with probabilities proportional to their squared Fourier magnitudes.

* An absent odd prime has frequency zero. An odd-exponent prime has uniform nonzero frequency.
* For an even positive exponent choose zero with probability \(1-1/\ell\), and otherwise choose a uniform nonzero frequency.
* At 8 the table is finite. For the trivial character on odd residues the choices are 0 and 4; for its conductor-four character they are 2 and 6; for either primitive conductor-eight character they are the four odd frequencies. Each displayed choice is uniform on its set.

Recover \(k\) by imposing \(k\equiv(P/m)\nu_m\bmod m\) at every coordinate. These rational choices and CRT produce the exact normalized power law in (3). If selected rows are prescribed to be included or excluded through their private frequency types, start with a uniform completion of those bits and use the same gcd test. This gives the conditioned power law directly; its expected cost has the same bound. Conflicting prescriptions at the two private primes have zero mass.

## Why a short interval can carry a unit-sized signal

For the factor application let \(N\) be odd composite and coprime to six, \(X=\lfloor\sqrt N\rfloor,\ T=\lfloor\sqrt N/8\rfloor\). The public factored probe sampler, at a held uniform unit \(u\bmod N\), supplies independent accepted \(H_i=R_i b_i c_i\), each congruent to \(u\) times a unit square modulo \(N\). The pool of primes in \((T,2T]\) congruent to 5 modulo 24 has size \(\gg T/\log N\), every ordered endpoint pair has probability \(O((\log N/T)^2)\), and conditional on its pair \(R_i\) is uniform in a cell of size \(N^{1/2-o(1)}\) in \([T,2T]\). Hence for \(t=O(\log N)\) the probability of any shared endpoint is \(N^{-1/2+o(1)}\). A factor \(R_i\) can only contain a listed endpoint by equaling it, with failure probability at most \(2t^2 N^{-1/2+o(1)}\) across the list. These events can be checked from the supplied factorizations. [Public factored-probe construction and character bound](https://github.com/sashakolpakov/wimmelbilder/blob/29644aeb5a35716f75c2ee02941664cf4bd61400/research/2026-12-12-062503-771777Z-hourly-8b5b08ed4ac1/independent-review-of-the-least-prime-jacobi-probe.md)

Use all-negative signs. For an odd \(r\le X\) whose squarefree core contains a prime outside \(N\), the cited result gives \(\Pr((H_i/r)=-1)\le1/2+o(1)\), uniformly in \(u,r\). Counting zero as a half in a soft factor gives
\[
  \mathbb E\big[(1-(H_i/r))/2\big]
      \le [1+\Pr((H_i/r)=-1)]/2 \le 3/4+o(1).
\]
Independence and positivity bound the expected **entire** external-core mass up to \(X\) by \(X(3/4+o(1))^t\). Taking \(t=\lceil C\log N\rceil\) with a sufficiently large fixed \(C\) and using Markov bounds this mass by \(1/8\) with high probability. This calculation precedes the private-prime collision test; the two good events can then be intersected. Odd squares, and more generally native cores with positive sign under \(u\), contribute at most \(2^{-t}\) per integer: each row then has symbol 0 or \(+1\). A native core of negative sign has a prime factor at which \(u\) is negative.

The least prime divisor \(p\) has \((u/p)=-1\) with probability \(1/2\). On this event \(w(p)=1\), while the total weight strictly below \(p\) is at most \(1/8+X2^{-t}\) on the good panel. For a dyadic width \(Y<p\le2Y\), every window \([y-Y+1,y]\) with \(Y<y\le\min(2Y,X)\) begins at or below \(p\). Weights are nonnegative, so accuracy \(1/4\) in the unnormalized interval sum distinguishes \(y<p\) from \(y\ge p\) for large \(N\). Trying the widths, bisecting the endpoints and checking divisibility are polynomial in \(\log N\) apart from the cost of those interval sums.

## What direct Fourier inversion costs

Let \(I=[a,a+W-1]\subseteq[1,X]\) be an interval of positive integers and let \(D_I(k)=\sum_{x\in I}e(kx/P)\). The exact sharp reading is \(\sum_k\widehat w(k)D_I(k)\). Grouping all frequencies of a **specified** subset \(S\) gives exactly \(2^{-t}\eta_S\sum_{x\in I,\ x\ {\rm odd}}(H_S/x)\), an incomplete Jacobi sum. The empty subset gives the explicit background \(2^{-t}\#\{x\in I:x\ {\rm odd}\}\), supported at frequencies 0 and \(P/2\).

Every other frequency belongs to at most one subset with \(|S|\ge1\). Its private prime pair contributes a factor at most \(1/T\) per selected row, all other odd factors have magnitude at most one, and the dyadic transform has magnitude at most \(1/2\). Thus
\[
       |\widehat w(k)D_I(k)|\le 2^{-t-1}W/T
              \qquad (k\notin\{0,P/2\}).                         \tag{4}
\]
Here \(W/T=O(1)\). On a nonnegative soft window containing \(p\) with \(w(p)=1\), and for \(X2^{-t}\le1/4\), any direct partial inversion retaining the explicit background needs \(\Omega(2^t)\) further frequencies for absolute accuracy \(1/4\). This estimate permits arbitrary choices of the retained frequencies, each with its original coefficient.

There is also a variance bound for independent single-frequency importance sampling. Take the constituent selecting **all** rows. On a private prime \(\ell\) its Fourier \(\ell^1\)-norm is \((\ell-1)/\sqrt\ell\). Every other local factor has Fourier \(\ell^1\)-norm at least one, by inversion at a point where its physical magnitude is one. Consequently its contribution to \(\sum_k|\widehat w(k)|\) is at least \(2^{-t}(T-1)^t\). The disjoint supports make these the actual coefficients of \(w\).

For \(t\ge2\) and sufficiently large \(N\), choose a private prime \(\ell\nmid W(2a+W-1)\). Such a prime exists since the positive product is at most \(2X^2\), while even three distinct private primes have product greater than \(T^3>2X^2\). With all other frequency coordinates fixed, varying \(\nu_\ell\) gives all but one point on a shifted mesh of spacing \(1/\ell\) for \(z=k/P\bmod1\), with equal coefficient magnitudes. Each of the conditions
\[
              |\sin(\pi Wz)|\ge1/4,\qquad
              |\cos(\pi(2a+W-1)z)|\ge1/4
\]
holds on more than two thirds of these points for large \(\ell\), uniformly in the shift. Indeed multiplication by either integer permutes a translated full mesh modulo one; for the absolute values, the excluded arcs have total length \(2\arcsin(1/4)/\pi<1/3\), with a bounded endpoint error. A positive fraction satisfies both. For positive \(H_i\) the functions in (1) are even on the residue ring, by reciprocity, so \(\widehat w\) is real. On the intersection, the geometric series for \(D_I\) gives \(|\Re D_I(k)|\ge1/16\), since its denominator has magnitude \(|\sin(\pi z)|\le1\). Therefore
\[
     \sum_k|\Re(\widehat w(k)D_I(k))|\gg 2^{-t}(T-1)^t.        \tag{5}
\]

For a single frequency drawn with any proposal, return its signed real term divided by its proposal probability, covering every nonzero real term. Cauchy–Schwarz bounds the second moment below by the square of (5); the squared true mean is at most \(W^2\). The same lower bound applies if conjugate frequencies are combined into one real term before proposing pairs, since each two-element orbit has equal real contributions. For an independent average of \(n\) such unbiased readings, the mean squared error is the single-draw variance divided by \(n\). This concerns the ordinary importance estimator even when the proposal is chosen optimally. A joint computation of incomplete sums, a tail correction, or an operation using the arithmetic of \(N\) need not evaluate this estimator.

## Summing a whole prime coordinate for a smooth physical window

Use normalized local Fourier coefficients with negative exponent and inversion with positive exponent. The physical weight is extended by zero on even labels. Write \(e(x)=\exp(2\pi i x)\), take one private prime \(\ell\), and fix every Fourier coordinate outside \(\ell\). Write their total additive phase as \(\beta=h/(P/\ell)\), modulo one. Each row still has a fixed private prime, including the twin of \(\ell\) in its own row. Thus the fixed coordinates either exclude the entire family or determine its one possible Walsh subset. Compute the product \(c\) of its other local coefficients, with its Walsh sign and factor \(2^{-t}\). The remaining coefficients are \(c\widehat\psi(j)\), \(j\bmod\ell\), where \(\psi\) is identically one if the row is absent and the Legendre character modulo \(\ell\) otherwise.

For a center \(a\) and positive width \(W\), let \(g(n)=\exp(-\pi((n-a)/W)^2)\). The family's entire contribution to \(\sum_{n\in\mathbb Z} w(n)g(n)\) is
\[
 \begin{aligned}
 c\sum_{j\bmod\ell}\widehat\psi(j)
       \sum_n g(n)e\big((\beta+j/\ell)n\big)
 &=cW\sum_{m\in\mathbb Z}\widehat\psi(-m\bmod\ell)\,
        e^{-\pi W^2(m/\ell-\beta)^2}e\big(a(\beta-m/\ell)\big).
 \end{aligned}
\]
Poisson summation for the Gaussian proves the formula by setting \(m=z\ell-j\) in the dual sum over \(z\in\mathbb Z\). Absolute convergence permits the rearrangement. In the absent case only multiples of \(\ell\) remain; in the present case the displayed Gauss factor is the usual explicit Legendre symbol times a root of unity divided by \(\sqrt\ell\).

For rational inputs \(a,W\), truncate to \(|m-\ell\beta|\le(\ell/W)R+1\), where \(R\ge2\) is a sufficiently large constant times \(\sqrt{b+\log(2+W+\ell)}\). Since \(|c|,|\widehat\psi|\le1\), the absolute tail is bounded by \(C(W+\ell)\exp(-\pi R^2/2)\), by comparison of the two decreasing Gaussian tails with integrals. Each retained term can be evaluated to the required absolute precision by integer modular arithmetic and ordinary elementary functions with an additional logarithmic summation guard. Thus the number of terms is \(O(1+(\ell/W)\sqrt{b+\log(2+W+\ell)})\), with polynomial bit work per term in the written inputs, \(b\), and \(\log P\). At width \(W\) comparable to a private prime, this sums the complete family of \(\ell\) distinct Fourier addresses to fine absolute accuracy. The other Fourier coordinates are fixed for this operation; an estimate for the sum across their joint values is still needed for a physical reading. A direct comparison on 144 families in the finite fixtures below had maximum absolute discrepancy \(2.57\cdot10^{-16}\).

## Finite checks

The numerical protocol used the row pairs \((105,1001)\) and \((630,429)\), both of period 120,120. The first pair shares the prime 7. The second shares the prime 3 with exponents two and one and includes an even numerator. For each pair and each of the four sign choices, a full FFT of the physical Jacobi weights was compared with the product of the independently assembled local transforms at every frequency. Across 960,960 coefficient comparisons the maximum absolute discrepancy was below \(1.42\cdot10^{-17}\).

At Gaussian widths 2.75 and 9.5, the same protocol compared direct frequency summation and the Poisson expression on 144 fixed families. Both checks were below the prespecified absolute tolerance \(10^{-10}\). They test the arithmetic and normalization in floating-point computations on the two written examples.
