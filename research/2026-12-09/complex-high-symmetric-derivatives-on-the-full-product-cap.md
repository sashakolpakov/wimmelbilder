# Complex high symmetric derivatives on the full product cap

Let \(N\ge4,\ L=\operatorname{bitlen}(N)\). For integers \(2\le x,y<N\) with \(xy\ge N\), put \(s=x+y,\ d=|y-x|,\ q_z=s^2-zd^2\). Given binary integers \(j\ge E\ge N\), rational \(t,v\) and \(z=t+iv\) with \(t<((N+1)/(N-3))^2\), and \(b\ge1\), one can compute a complex binary scientific value \(\widehat G\) satisfying
\[
 \big|\widehat G-G^{(j)}(z)\big|\le 2^{-b}G^{(j)}(t),\qquad
 G^{(j)}(z)=(4N)^E(E)_j\sum_{x,y} d^{2j}q_z^{-(E+j)} .
\]
Here \((E)_j\) is the rising factorial. The deterministic bit cost is polynomial in \(b,L,\log(E+1),\log(j+1)\) and the **encoding lengths** of \(t,v\). The bound covers arbitrary rational imaginary parts, up to the first pole in the **real part** as specified above. The comparison scale is the positive real derivative, including when complex terms cancel. The algorithm computes one prescribed node and derivative order.

## Real lines, damping, and integer midpoints

Work on \(x<y\) and double, since \(j>0\). Set \(K=E+j,\ W=d^{2j}q_t^{-K},\ A=d^2/q_t\). Then the complex summand is \(W(1-ivA)^{-K}\), of modulus at most \(W\). Let \(M\) be the integer maximum of \(W\) on the ordered half. The real source constructs a convex proxy cap within the legal real domain by using a constant-accuracy approximation to the log weight. Its missed integer sites have combined weight below \(2^{-b-9}M\), and every integer site in it satisfies
\[
                 M e^{-T}\le W\le M,\qquad T=b+2L+24.
\]
Use the real construction with six extra precision bits. Its threshold \(T_0=b+6+2L+12\) and the two-bit allowance for the approximate maximum fit the displayed \(T\). Outside \(x=2\), the cap's integer sites are covered disjointly by polynomially many parallel primitive line segments, obtained by exact support and lattice reduction. On \(x=2\) keep the intersection with **the same cap**, using exact support to obtain its endpoints. Removing other sites of this row charges the same missing-site bound, which follows from the threshold on every site outside the proxy. This extra intersection ensures the displayed weight range everywhere. [Real cap, line discovery, and first-pole condition](fine-relative-high-symmetric-jets-on-the-full-product-cap.md)

For \(K\le2^{24}T\) just enumerate the box, since \(N^2\le K^2\). Each powered term uses a compact modulus and its argument multiplied by the binary power, with guard bits as described below. Otherwise put \(B=16T\). Discard sites with \(K(vA)^2>B\). At each removed site the ratio of complex modulus to real weight is \((1+(vA)^2)^{-K/2}\le e^{-B/4}\). For \(v=0\) use the real theorem directly.

On each line separate even and odd values of the primitive integer parameter, then use dyadic bins \([2^e,2^{e+1})\) separately for \(d\) and \(A\). Compute all disjoint resulting integer parameter intervals. The logarithmic range of both quantities at legal positive integer sites is polynomial in \(L\) and the written height of \(t\): \(d,q_t\) are positive there, and a common denominator of \(t\) also clears \(q_t\). The bin and damping tests are signs of univariate rational polynomials of bounded degree after clearing positive denominators. The discrete sign-interval algorithm prices these tests, including ties and constants. This takes polynomially many intervals even with a different primitive parametrization on each line. In any one interval, two sites have an integer midpoint by parity; convexity of the legal domain makes it a legal site. Its weight is bounded above by \(M\). It need not remain in the interval's bins. [Discrete sign intervals](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md#sign-intervals-on-the-integer-grid)

## Curvature paid by the integer midpoint

Write \(h=W^{-1/(2E)}=d f(u)\), \(h_I=M^{-1/(2E)}\), \(u=s/d>0\), and \(f(u)=(u^2-t)^{K/(2E)}\). At the two sites \(p_1,p_2\) in an interval, \(h_I\le h_i\le h_I e^{T/(2E)}\). The real-source branch \(T/(2E)>1/16\) may be handled directly since \(N\le E<8T\); use this direct alternative irrespective of \(j\). Otherwise \(e^{T/(2E)}-1\le T/E\). Define \(\beta=j/E-1\ge0\). Since \(A=1/(u^2-t)\) and \(t/u^2<1\),
\[
 \frac{f''(u)}{f(u)}
 =\frac{K}{E}\frac{(j/E)u^2-t}{(u^2-t)^2}
 \ \ge\ \frac{K\beta}{4E}\,\big|(\log A)'(u)\big|^2 .
\]
For equal \(u\) the desired difference of logs is zero. For distinct \(u\), order them and rescale their interval to \([0,1]\). The perspective gap at the physical midpoint is \(\bar d\) times the Jensen gap for \(f\) at \(\theta=d_2/(d_1+d_2)\), where \(\bar d=(d_1+d_2)/2\). The \(d\)-bin gives \(1/3\le\theta\le2/3\). In the integral of the second derivative on the rescaled interval, the Jensen kernel is \((1-\theta)r\) for \(r\le\theta\) and \(\theta(1-r)\) otherwise. It is at least \(1/12\) on the central half. Throughout the interval \(\bar d f(u)\ge h_I/2\), by monotonicity of \(f\) and comparability of \(d_1,d_2\). Also \(u^2-t\) varies by at most a factor of two, by the \(A\)-bin and monotonicity. On the central half, \(u\ge\max(u_1,u_2)/4\). There \(|(\log A)'|=2u/(u^2-t)\) is at least one eighth of its supremum on the full interval.

After restoring the squared interval length in the second derivative, these bounds lower-bound the midpoint gap by \(h_I K\beta|\log(A_1/A_2)|^2/(12288E)\). Its upper bound is \(h_I(e^{T/(2E)}-1)\), since the integer midpoint has \(h\ge h_I\). Hence
\[
                       \beta K |\log(A_1/A_2)|^2\le 2^{14}T .       \tag{1}
\]
At \(j=E\), the left side vanishes. The next step treats this endpoint with a linear phase.

## A real affine function of \(d\) for the rapidly varying phase

Choose any actual anchor from the retained interval and write its data as \(A_0,d_0,W_0\). If \(\beta\ge1\), choose the constant \(\ell(d)=A_0\). By (1) and \(|A-A_0|\le\max(A,A_0)|\log(A/A_0)|\), damping gives \(K|v(A-\ell)|\le 128\sqrt{BT}\).

For \(0\le\beta\le1\), put \(\alpha=2E/K=2/(2+\beta)\) and choose the rational affine function
\[
            \ell(d)=A_0[1+\alpha(d/d_0-1)] .
\]
The exact identity \(A=d^\alpha W^{1/K}\) gives \(A/A_0=(d/d_0)^\alpha\exp(e)\) with \(|e|\le T/K\). For \(\lambda=\log(d/d_0)\), (1) gives
\(\beta\alpha^2\lambda^2\le 2\beta|\log(A/A_0)|^2+2\beta(T/K)^2\le2^{16}T/K\).
On \(1/2\le D=d/d_0\le2\), Taylor's theorem yields
\[
 |D^\alpha-1-\alpha(D-1)|\le 2\alpha(1-\alpha)(D-1)^2
 \le 8\alpha(1-\alpha)\lambda^2 .
\]
As \((1-\alpha)/\alpha=\beta/2\), the final quantity is at most \(2^{18}T/K\). The extra factor \(\exp(e)\) changes \(D^\alpha\) by at most \(4T/K\). Thus \(|A-\ell|\le 2^{19}A_0T/K\). This includes \(\beta=0\), where \(D^\alpha=D\) exactly. With \(|vA_0|\le\sqrt{B/K}<1\) this proves, in both ranges,
\[
                           |V|=|Kv(A-\ell)|\le 2^{20} T .           \tag{2}
\]
The possibly much larger phase \(Kv\ell(d)\) is affine in the integer parameter. No value of \(M\) or \(W_0^{1/K}\) is needed to construct it.

## Two Taylor factors and signed line sums

Choose a rational dyadic \(\rho\) between \(\sqrt{B/K}\) and \(2\sqrt{B/K}\) by comparing squares. Write \(U=vA/\rho\), so \(|U|\le1\). Factor the complex multiplier exactly as
\[
 (1-ivA)^{-K}
 =e^{iKv\ell(d)} P(U)\,e^{iV},\qquad
 P(U)=(1-i\rho U)^{-K}e^{-iK\rho U}.
\]
On \(|U|\le2\) the logarithm of \(P\) vanishing at zero starts at quadratic order. Its modulus is bounded by \(4K\rho^2/(1-2\rho)\le32B\). Thus the Taylor coefficients of \(P\) obey \(|p_l|\le e^{32B}2^{-l}\), and are rational complex numbers computed by finite binomial and exponential series. Their bit lengths through degree \(m\) are polynomial in \(m,\log K\) and the height of \(\rho\), by clearing a power of its denominator and \(m!\). Truncate at \(m=64B+b+12\) for pointwise absolute error below \(2^{-b-10}\). On real sites \(|P|\le1\). Truncate \(e^{iV}\) at degree \(m'=8(2^{20}T+b+12)\). The real-parameter Taylor remainder is at most \(|V|^{m'+1}/(m'+1)!\le 2^{-(m'+1)}\). Multiplying these two approximants incurs less than \(2^{-b-8}\) absolute error per site before multiplying by \(W\). These deliberately loose constants give polynomial bit bounds.

The \((m+1)(m'+1)\) terms have coefficients from \(p_l i^h/h!\) and the rational scales in \(U^l V^h\). They multiply the common linear phase by a real signed weight proportional to
\[
         W\,d^{2l}(d^2-\ell q_t)^h q_t^{-(l+h)} .
\]
Split at changes of sign of the degree-at-most-three polynomial \(d^2-\ell q_t\). Its zeros cost zero for \(h>0\); for \(h=0\) omit the reading. On the resulting intervals the absolute weight is a product of powers of rational univariate polynomials with signed binary exponents. At every site, the sum of absolute values of all scaled Taylor terms before multiplication by \(W\) is at most
\[
                    2e^{32B}\exp(|V|)\le2\exp(32B+2^{20}T).
\]
This bounds cancellation when the signed sums are combined. For instance, request \(b'=b+100B+2^{22}T+24\) bits of absolute accuracy relative to the positive weight of each term. Summing these errors over terms and intervals then costs less than \(2^{-b-8}\) times the real sum.

For clarity, a positive univariate weight \(w\) from the signed-power theorem also gives \(\sum_n w(n)e^{i(c+an)}\) to absolute error \(2^{-b'}\sum_n w(n)\) for written rational \(a,c\). Use that theorem's grid panels, log approximation, maximum log scale, and clipping at \(b'+O(1)\) precision bits. The discarded and pointwise log errors retain their positive-mass bounds since the phase has modulus one. Its clipped exponential approximant is an ordinary rational polynomial on each retained interval, with the theorem's uniform per-site error. Replace each polynomial summation by the corresponding polynomial times the affine phase. Shift an interval to \(k=0,\ldots,n\) and write the mark in powers of \(k/n\), handling a singleton directly. Hiary's normalized moment algorithm with zero quadratic coefficient has bit cost polynomial in numerical degree, \(\log(n+1)\) and accuracy bits. Pay extra precision for the logarithm of the mark's coefficient one-norm, the site and panel counts, and the written affine phase coefficients when converting radians to turns and reducing modulo one. In the normalized coordinates these coefficient and count bit lengths are polynomial as in the univariate proof. Restoring that term's compact scale gives the asserted error relative to its own positive mass. Any sign from the original polynomial is constant on the corresponding interval. [Univariate log and exponential construction](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) · [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

All terms can use local scientific scales. For the final addition use the real maximum scale \(2^{i_*}\) supplied within a constant factor of \(M\) by the real algorithm. Align the terms with guards for their count, the site count and the preceding absolute-mass bound; negligible scaled terms can be rounded at this common scale. Direct word evaluation similarly uses \(K\) times the argument of \(q_z\) with \(O(\log(K+1))\) additional argument-precision bits, and the log modulus. The positive real part \(q_t\) fixes a continuous choice of argument. Finally double the ordered result and restore \((4N)^E(E)_j\) in scientific notation with the binary log-Gamma bounds of the real proof. The complex sum has modulus at most its positive real envelope, which controls the error of this final prefactor. Rounding with a further constant number of guard bits covers these operations within the claimed budget. The lower-derivative strip construction has a different real line inventory and charges numerical \(j\). [Lower derivatives on a complex strip](complex-symmetric-product-jets-by-operand-sum.md)
