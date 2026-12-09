# Matching two computable modular-hyperbola readings

For every balanced odd semiprime \(N=pq,\ 3<p<q<2p\), two explicit arrays of Fourier readings have the following properties. An individual entry of either array can be evaluated to the required precision in polynomial bit time. The correlation between the two arrays at a prescribed shift is exactly the sum of the two factor cosines, with known constant amplitudes. Only **one shared cyclic label** is required to express this correlation. The direct random-label estimator has variance \(\Omega(N)\) at shift zero and on average over the shifts. Affordable evaluation of the correlation remains open.

This builds on the [two real windows and single-slope sum](two-factor-windows-and-computable-fourier-orbits.md). There the full resolving modulus is comparable to \(N\). Here the balanced partial moduli are comparable to \(\sqrt N\). A smooth window makes each partial reading individually affordable, including at frequencies between the natural grid points. Unequal windows also give a two-array reduction for arbitrary composites, described below. The arithmetic ingredients are Fourier completion of a modular hyperbola and prime-power stationary phase. [Shparlinski, *Modular Hyperbolas*, §§1.2 and 2](https://arxiv.org/pdf/1103.2879)

## Two affordable arrays

Set \(X=\lceil\sqrt N\rceil\). Take \(V_2\) and \(V_3\) to be the least powers of 2 and 3, respectively, at least \(3X\). Thus \(3X\le V_2<6X\), \(3X\le V_3<9X\). Choose the least power of four \(U>64X^2\), and use \(e_m(t)=\exp(2\pi i t/m)\). Screen the finite small cases and factors 2 and 3 directly.

For a requested positive precision parameter \(b\), take \(J=b+10\lceil\log_2(2U)\rceil+10\), \(m=\lfloor X/(4J)\rfloor\). Let \(w\) be the convolution on the integers of the indicator of \([-2X,2X]\) with \(J\) copies of the uniform probability on \([-m,m]\). Then \(0\le w\le1\); it is even, equals one for \(|x|\le7X/4\), vanishes for \(|x|>9X/4\), and has total mass \(4X+1\). Define, for \(V=V_2,V_3\),
\[
 A_V(\alpha,\beta)=\sum_{\substack{x,y\in\mathbb Z\\xy\equiv N\pmod V}}
      w(x)w(y)e_U(\alpha x+\beta y).
\]
The summation uses both signed coordinates. Every value is real by simultaneous sign reversal. The smoothing can depend on the requested precision; both arrays in a comparison use the same window, and the final factor signal is independent of this choice.

Here is a deterministic evaluator for every pair of labels. Periodizing the first window on the \(V\)-grid gives coefficients
\[
 c_\alpha(t)=V^{-1}D_{2X}(\theta)
       \left(\frac{D_m(\theta)}{2m+1}\right)^J,\quad
 \theta=\alpha/U-t/V,\quad D_s(\theta)=\sum_{k=-s}^s e^{2\pi i k\theta}.
\]
Consequently \(A_V=\sum_{t,l\bmod V}c_\alpha(t)c_\beta(l)K_V(t,Nl)\), where \(K_V(t,Nl)=\sum_{z\bmod V,\ (z,V)=1}e_V(tz+Nl/z)\). If \(X<8J\), the integer windows and the convolutions can simply be tabulated in polynomial time in \(J\). Otherwise \(m\ge X/(8J)\). The geometric-sum bound \(|D_m(\theta)|\le1/(2\|\theta\|)\) away from integral \(\theta\) shows that when the circular distance from \(t\) to \(\alpha V/U\) exceeds \(8VJ/X\), the normalized factor raised to the \(J\)-th power has modulus at most \(2^{-J}\). The coefficient one-norm is at most \(4X+1\), and its tail one-norm is at most \((4X+1)2^{-J}\). Truncating both coordinates incurs total error at most \(2V(4X+1)^2 2^{-J}\). Only \(O((1+VJ/X)^2)\) pairs of coefficients remain.

For completeness each retained complete sum is priced independently. For \(V=\ell^j\), remove the common \(\ell\)-power \(g=\gcd(t,Nl,V)\). If \(g=V\) the sum is \(\varphi(V)\), and otherwise reduction to modulus \(V/g\) contributes a factor \(g\). At a primitive pair one coefficient is a unit; inversion interchanges the two coefficients. For the reduced modulus \(\ell^s\), write \(z=z_0+\ell^{\lceil s/2\rceil}h\). The linear sum over \(h\) vanishes unless \(t z_0^2=Nl\pmod{\ell^{\lfloor s/2\rfloor}}\), using the reduced coefficients here. For \(s\ge2\) and a unit first coefficient, there are at most four unit roots at the smaller modulus, and at most \(\ell\) lifts of each in \(z_0\); if the other coefficient is a nonunit there are none. The case \(s=1\) has at most three terms. Binary or ternary lifting finds the short list. The resulting phases and geometric sums use rational angles of polynomial bit length. For a nonzero denominator angle in \(D_s\), its distance from an integer is at least \(1/(UV)\); at zero use the exact length. Absolute precision \(b+O(\log U+\log(J+1))\), with a sufficiently large constant, covers the polynomial factors from the terms, divisions, products and rounding. This gives error at most \(2^{-b}\) in \(\operatorname{poly}(\log N,b)\) bit operations at our two moduli. More generally the displayed pair count prices intermediate powers \(V\le X\exp(O(Q_N))\) at quarter cost for polynomial-bit precision, with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## One shared label matches both coordinates

Take \(K\) to be the least power of two at least \(5X\), and encode a point in the windows by \(z=x+Ky\bmod U\). Distinct points have distinct encodings: differences in \(x\) are smaller than \(K\), and the absolute difference of two encodings before reduction is at most \((9X/2)(1+K)<U\). For uniform \(h\bmod U\) put
\[
 Z_a(h)=A_{V_2}(h+a,Kh)\,\overline{A_{V_3}(h,Kh)} .
\]
Orthogonality in \(h\) requires equality of the encoded points. Each surviving point satisfies \(xy=N\pmod{V_2V_3}\). Since \(V_2V_3\ge9X^2>N+(9X/4)^2\), it satisfies \(xy=N\) in the integers. The trivial factorizations lie outside the windows, and all four signed ordered proper-factor pairs have weight one. Therefore, exactly,
\[
 \mathbb E_h Z_a(h)=2\cos(2\pi ap/U)+2\cos(2\pi aq/U).
\]
For any target average accuracy the numerical errors of the two arrays can be made small enough by adding \(O(\log U)\) precision bits, since each array has modulus at most \((4X+1)^2\). In particular an individual product to constant additive error costs polynomial bit time. Computing its mean to small constant average absolute error over \(a\) would allow recovery of a factor using the [cyclic prefix-energy decoder](two-factor-windows-and-computable-fourier-orbits.md). One needs to pay for the mean calculation in addition to evaluating individual products.

## Two arrays also suffice at arbitrary factor ratios

In this paragraph let \(w_B\) denote the same smooth plateau with spatial width parameter \(B\) in place of \(X\). Start by handling primality, perfect powers and factors 2 and 3. On each remaining \(N\), try the powers of two \(8\le P\le2\lceil\sqrt N\rceil\), and set
\[
 S=\max(P,\lceil2N/P\rceil),\qquad
 V_2=\min\{2^j:2^j\ge4P\},\qquad V_3=\min\{3^j:3^j\ge4S\}.
\]
Use weights \(w_P(x)w_S(y)\) on the binary congruence and \(w_S(x)w_S(y)\) on the ternary congruence. Widening the ternary \(x\)-window is important: it keeps its two Fourier expansions affordable even when \(S/P\) is large. In the common support the binary window still enforces \(|x|\le9P/4\). Choose the least power of two \(K\ge5S\) and least power of four \(U>64S^2\); the preceding encoding is injective on the union of the two supports.

Indeed \(V_2<8P\) and \(V_3<12S\). At each congruence every spatial width is at least a fixed fraction of its modulus, so the truncation proof gives only \(O(J)\) modes per coordinate, uniformly in the width ratio. If a width is smaller than \(8J\), its associated modulus here is \(O(J)\) and one can keep every mode and use the displayed geometric formula, including \(m=0\). The larger coordinate need not be explicitly tabulated. Use the same \(J\) on both arrays and the same \(w_S\) wherever specified. All bit lengths are polynomial in \(\log N+b\) since \(U=O(N^2)\). Thus every requested entry of either array costs \(\operatorname{poly}(\log N,b)\) bit operations on **every** attempted width.

In the common support \(|xy-N|\le (9/4)^2PS+N<16PS\le V_2V_3\), since \(PS\ge2N\). The same single-label correlation therefore sees only integer factorizations. On the trial \(p\le P<2p\) for the least prime factor \(p\ge5\), write \(q=N/p\). Then \(q\le S\le2q+1\) and all window weights at \((p,q)\) are one. Also \(9P/4<4.5p<p^2\) and \(9S/4<N\) (as \(q\ge5\)); the trivial factorizations are absent. Every surviving positive first coordinate is prime, and there are at most \(n=\lceil\log_2 N\rceil\) of them. The correlation at shift \(a\) is \(2\sum_d c_d\cos(2\pi ad/U)\) with each \(0<c_d\le1\) and \(c_p=1\). Dividing by \(2n\) gives a bounded function with cyclic Fourier coefficient \(1/(2n)\) at \(p\).

Consequently a bounded routine generating the normalized correlation to average absolute mean error at most \(1/(4n)\) on a good width would suffice. There are only \(O(n)\) widths; the previous capped prefix decoder and verified recursion apply. The all-input reduction uses precisely two arrays at each width, including on inputs with many prime factors. It assumes an affordable correlation routine, a stronger operation than either of the two evaluators proved here.

## The cost left in uniform averaging on balanced semiprimes

Return to the balanced construction with the common window of width parameter \(X\). Write \(b_i(x,y)=w(x)w(y)\mathbf1_{xy=N\bmod V_i}\) and use the injective encoding above for its support. For fixed constant precision (or \(b=O(\log U)\)), each array has \(\sum b_i^2\gg X\) uniformly in \(N\). To verify this, a box of positive coordinates \([0.8X,0.9X]^2\) has weights one and contains
\[
 \frac{\varphi(V_i)}{V_i^2}|I|^2 + O(\sqrt{V_i}\log^2(2V_i))
\]
modular solutions, where \(I\) consists of the integers in the displayed interval. Indeed the completed interval coefficient satisfies \(|\widehat{\mathbf1_I}(t)|\ll1/\min(t,V_i-t)\) for \(0<t<V_i\) and the zero mode is at most one. The stationary-phase calculation gives \(|K_V(t,Nl)|\ll\sqrt{V\gcd(t,l,V)}\) away from the origin at these fixed primes. For each \(\ell\)-power \(g\mid V\), the total absolute coefficient on nonzero multiples of \(g\) is \(O(\log(2V)/g)\). Summing the nonzero pairs and the two axes against \(\sqrt g\) gives the error stated. The main term is \(\asymp X\); these points have \(xy<N\) for sufficiently large \(N\).

At \(a=0\), expanding \(\mathbb E_h |Z_0(h)|^2\) gives a sum of nonnegative weights over equal encoding differences. The diagonal alone gives \((\sum b_2^2)(\sum b_3^2)\gg X^2\). The same lower bound holds after averaging the second moment over uniform \(a\); that extra average imposes equality of the two first-array \(x\)-coordinates and preserves the diagonal and nonnegativity. Since the exact mean at every \(a\) is bounded by four and the products are real, the variance at zero and its average over \(a\) are \(\Omega(X^2)=\Omega(N)\). This is a mean-square result for direct uniform-label sampling. It places no general lower bound on estimating the correlation by structured summation, nor does it identify a necessary sample count for an arbitrary fixed-confidence estimator.

Using only one physical coordinate in the match would retain pairs with different modular partners. Using two nested powers of the same prime would only impose their larger modulus. In the coprime construction the individual arrays and the shared-label identity are fully priced and proved respectively; the affordable contraction needed for classical \(L_N[1/4,O(1)]\) factoring is unresolved.
