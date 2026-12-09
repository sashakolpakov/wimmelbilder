# Unreduced square peaks and resolving-band power

A fixed quadratic naming table keeps its selected Gauss coefficient at the exact rational center of an unreduced square sum. Equalizing the physical square extent across arms also gives a common band profile near each such center. At resolving width \(1/s^2\), the union of all bands centered at multiples of \(1/s\) has relative energy \(O(2^k/s)\), even for arbitrary weights and window lengths on the unreduced squares. [Fixed-conductor naming table](isolating-one-divisor-in-the-ordered-fourier-bit-test.md)

Write \(e(z)=\exp(2\pi i z)\). Let \(N\) be odd with \(k=\omega(N)\ge2\), and fix a good \(k\)-column naming table, meaning its \(k\times k\) matrix of local Legendre sign bits is invertible. Write \(u_b\) for the least positive representative of the product named by \(b\in\{0,1\}^k\). Let \(\sigma_b=(-1)^{v\cdot b}\) for the fixed nonzero tag \(v\). The hidden proper squarefree conductor \(s\mid N\) satisfies \(\sigma_b=(u_b/s)\) for every \(b\). The original unreduced window is
\[
 F_L(\xi)=2^{-k}\sum_b\sigma_b\frac1L\sum_{y=0}^{L-1}e(\xi u_b y^2).
\]
This uses the ordinary integers \(u_b y^2\) in the phase.

## Which phase the theta algorithm evaluates

The modular address and the unreduced integer give different phases off the base Fourier grid:
\[
 e(\xi[u_by^2]_N)=e(\xi u_by^2)\,
       e\!\left(-\xi N\left\lfloor u_by^2/N\right\rfloor\right).
\]
The extra factor is identically one when \(N\xi\) is an integer. For example, at \(N=15,u_b=1,y=4,\xi=1/4\), the reduced phase is \(i\) and the unreduced phase is one. Actual CRT padding does not introduce this off-grid difficulty: writing a padded frequency as \(k=t\ell+Nj\pmod{tN}\), its phase factors as \(e_N(\ell x)e_t(jz)\). In the first factor a modular square can be replaced by its integer representative before reduction. Thus individual true-grid amplitudes are available on the specified pure-square arms.

Their power aggregation is a separate operation. On a squarefree input, put \(g=\gcd(k,N)\) and \(m=N/g\). Each complete arm has squared normalized amplitude \(g/N\), independently of \(b\). Its signed average over the nonzero tag is therefore zero. In contrast, the squared signed amplitude in (1) has value \(1/s\) when \(m=s\). Squaring the arms before combining them has removed the cross terms that carry the selected signal. The public-scale statistic requires a weighted frequency sum of the combined powers. Fast evaluation of a single theta sum does not supply this aggregate. [Earlier distinction between the two interval averages](interval-gauss-readings-and-the-first-divisor.md)

## Exact rational centers

For \(m\mid N\) odd and \(a\) coprime to \(m\), write \(G_m(a)=\sum_{y\bmod m}e(ay^2/m)\). The complete Gauss sum has magnitude \(\sqrt m\), and \(G_m(au)=G_m(a)(u/m)\) for a unit \(u\). At an odd prime, the ratio follows by expressing the number of square roots of \(z\) as \(1+(z/p)\). At prime powers with exponent \(d\ge2\), the identity \(G_{p^d}(a)=pG_{p^{d-2}}(a)\) follows by writing \(y=x+p^{d-1}t\) and summing over \(t\bmod p\) first. Chinese remaindering gives the ratio for \(m\), and the change \(x,y\mapsto x-y,x+y\) gives the magnitude. [Unrestricted Gauss-ratio calculation](unrestricted-square-fourier-power-all-inputs-2026-12-05.md#the-square-source-and-its-power)

Define \(m_{\rm odd}=\prod_{p^d\parallel m,\ d\ {\rm odd}}p\). When \(m\mid L\), the exact signed average is
\[
 F_L(a/m)=\frac{G_m(a)}m\,\mathbf1_{\{m_{\rm odd}=s\}}.                 \tag{1}
\]
Indeed the sign multiplying \(G_m(a)/m\) is the average over \(b\) of \(\sigma_b(u_b/m)\). The full-rank sign matrix makes the average one on the matching character and zero on every other character. The DC term vanishes. On the \(N\)-grid with \(N\mid L\), a squarefree input has just the selected layer \(m=s\), with power \(1/s\) at each primitive \(a/s\). For general \(N\), the layers are the divisors \(m=s h^2\) of \(N\). Each has power \(1/m\) per primitive numerator and total power \(\varphi(m)/m\). Thus unreduced squaring can add layers when a prime exponent is repeated, even on a good table.

Without the divisibility condition on \(L\), (1) holds with absolute complex error \(O(\sqrt m\log(2m)/L)\). For each \(b\), complete the periodic sequence \(e(au_b y^2/m)\) into its \(m\) additive Fourier modes. All coefficients have magnitude \(1/\sqrt m\), by completing the square. After removing the constant coefficient, a nonzero mode \(h\bmod m\) has an interval sum of magnitude \(O(m/\min(h,m-h))\), by the geometric sum. Adding these bounds proves the claimed discrepancy for every interval of integers. The same argument gives integrated band estimates below.

## A common profile near a prescribed center

For the original single length \(L\), put \(U=\max_b u_b\) and \(X=UL^2\). On a band \(\xi=a/m+z/X\) with \(|z|\le C\) for a fixed \(C\), define the Fresnel factor \(J(z)=\int_0^1e(zt^2)\,dt\). Then
\[
 F_L(a/m+z/X)=\frac{G_m(a)}m\,2^{-k}\sum_b\sigma_b(u_b/m) J(zu_b/U)
             +O_C\left(\frac{\sqrt m\log(2m)}{L}\right).          \tag{2}
\]
To prove this, apply partial summation to the interval discrepancy above with weight \(e(zu_b y^2/X)\), whose total variation is \(O_C(1)\) on \(0\le y\le L\). The average of that weight is \(J(zu_b/U)+O_C(1/L)\) by a Riemann-sum bound.

At \(m=s\), the sign in every main-term summand of (2) is one. Since \(|J(w)-1|\le 2\pi|w|/3\), each primitive \(a/s\) has band mass of order \(1/(sX)\) on \(|z|\le 1/20\), provided \(L\ge C_0 s\log(2s)\) for a sufficiently large absolute \(C_0\). These bands are disjoint. The common length does not implement the same cancellation at a nonselected denominator off the exact center, because the profiles \(J(zu_b/U)\) can differ.

A public variant with a single physical cutoff \(X\ge\max_b u_b\) uses \(L_b=\lfloor\sqrt{X/u_b}\rfloor\), the positive range \(1\le y\le L_b\), and the separate normalizer \(L_b^{-1}\) in each arm. Write \(\widetilde F_X\) for the resulting signed mixture and \(L_{\min}=\min_b L_b\). Then, uniformly for \(|z|\le C\),
\[
 \widetilde F_X(a/m+z/X)=
  \frac{G_m(a)}m\,\mathbf1_{\{m_{\rm odd}=s\}} J(z)
  +O_C\left(\frac{\sqrt m\log(2m)}{L_{\min}}\right).           \tag{3}
\]
The same partial summation applies. The Riemann-sum factor before equalization is \(J(zu_bL_b^2/X)\). Its argument differs from \(z\) by at most \(2|z|/L_b\), since \(u_b L_b^2\le X<u_b(L_b+1)^2\), and \(J\) has bounded derivative.

For fixed \(C>0\), the scaled integrated statistic on a prescribed center is
\[
 mX\int_{-C/X}^{C/X}|\widetilde F_X(a/m+\theta)|^2\,d\theta
 =
 \mathbf1_{\{m_{\rm odd}=s\}}\int_{-C}^C|J(z)|^2\,dz
 +O_C(\eta_m+\eta_m^2),\qquad
 \eta_m=\frac{m\log(2m)}{L_{\min}}.                           \tag{4}
\]
All widths, square-root cutoffs, and integrations in (3) and (4) can be specified with public data once the center \(a/m\) is given. For example, \(X\) of order \(N^3\log^2(2N)\) with a sufficiently large constant makes every \(\eta_m\) small. The binary lengths of the cutoffs are polynomial in \(\log N\). A specified value of each truncated chirp can be computed to absolute error \(O(\epsilon/\sqrt m)\) in bit time polynomial in \(\log X+\log N+\log(1/\epsilon)\) and the written length of its rational arguments. Rounding the frequency itself to error \(O(\epsilon/(X\sqrt m))\) suffices, since every exponent is at most \(X\). Apply the same partial-summation estimate to the derivative in \(z\), whose weight introduces \(2\pi i u_b y^2/X\). If \(\eta_m\) is bounded, the scaled integrand \(m|\widetilde F_X|^2\) has bounded derivative on \([-C,C]\). A uniform mesh of \(O_C(1/\epsilon)\) points estimates (4) to additive error \(\epsilon\), including chirp evaluation error, in total work \(2^k\operatorname{poly}(\log X+\log N,1/\epsilon)\) for fixed rational \(C\). The enumeration of the naming table is charged. It fits quarter cost when \(2^k\) does, including for semiprimes. This is a specified-center calculation. Indeed, with \(m\mid N\) supplied, the exact center test already uses the quotients and Jacobi symbols in (1). [Hiary's truncated-theta evaluation, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

## Total energy in resolving bands

Consider any finite trigonometric polynomial
\[
 T(\xi)=\sum_b\sum_{y\ge1}c_{b,y}e(\xi u_b y^2)
\]
on the same good table. The coefficients can depend arbitrarily on the arm and on \(y\). Distinct \((b,y)\) give distinct integer exponents. An equality \(u_b y^2=u_{b'}y'^2\) would make the ratio \(u_b/u_{b'}\) a rational square. As both units are coprime to \(N\), its local Legendre signs would all be positive. The sign matrix forces \(b=b'\), and positivity of \(y,y'\) then forces \(y=y'\). In particular the total power is
\[
 E=\int_0^1|T(\xi)|^2\,d\xi=\sum_{b,y}|c_{b,y}|^2.
\]
For the original window \(F_L\), the zero term cancels exactly because the tag is nonzero. Its total power is \(E=2^{-k}(L-1)/L^2\).

Let \(\mathcal U_H\) be the union, taken on the circle, of radius \(H\) intervals centered at \(j/s\), \(0\le j<s\), with \(0<H\le1/(2s)\). Then
\[
 \int_{\mathcal U_H} |T(\xi)|^2\,d\xi
 \ \le\ \frac{\pi^2}{4}\,2^k s\max(2H,s^{-2})\,E.             \tag{5}
\]
To prove this, let \(T_r\) consist of the terms whose integer exponents are \(r\bmod s\). Orthogonality across the \(s\) centers gives
\[
 \int_{\mathcal U_H}|T(\xi)|^2\,d\xi
   =s\sum_{r\bmod s}\int_{-H}^H|T_r(\theta)|^2\,d\theta .
\]
For each \(r\), partition \(T_r\) by pairs \((b,y\bmod s)\) satisfying \(u_b y^2\equiv r\pmod s\). There are exactly \(2^k\) such pairs before restricting to the finite supports. At each prime \(p\mid s\) with \(p\nmid r\), the sign of \(u_b\bmod p\) is forced and there are two roots. At each \(p\mid r\) there is one root and no restriction on \(b\). The sign restrictions are independent linear equations on \(b\) by full rank, so the factors of two from the roots and the signs cancel. Within any one pair's progression, two positive integers \(y\) differ by at least \(s\), hence their squared exponents differ by at least \(s^2\).

Set \(V=\max(2H,s^{-2})\). The nonnegative function \(\psi(\theta)=(\sin(\pi\theta/V)/(\pi\theta/V))^2\) is at least \(4/\pi^2\) on \([-H,H]\). Its Fourier transform in the \(e(z)\) convention is \(V(1-V|f|)_+\), by convolving two rectangular Fourier transforms. Against the squared modulus of a single progression, integration with this weight on the real line kills every off-diagonal pair, since \(V s^2\ge1\). Thus the interval integral of the squared modulus of that progression is at most \((\pi^2/4)V\) times its coefficient energy. Cauchy–Schwarz over the at most \(2^k\) progressions in each \(T_r\), followed by the sum over \(r\), proves (5).

When \(E>0\), the right side of (5) divided by \(E\) bounds the probability of a band hit for an exact normalized-power draw. The bound is uniform in the finite coefficients and lengths. Consequently these may be chosen adaptively within the same fixed square-ray family before each fresh draw. Put \(b_H=\min(1,(\pi^2/4)2^k s\max(2H,s^{-2}))\). If \(\tau\) counts predictably started draws, conditioning before each start and summing the hit indicators gives
\[
 \Pr(\text{at least one band hit})\le b_H\,\mathbb E\tau.
\]
This includes stopping after the first hit, without independence between the final count and the observations. It does not include proposals with a different distribution from the chosen normalized power.

For a balanced semiprime, \(k=2\) and \(s\asymp\sqrt N\). Even an exact draw from the normalized circle power has probability \(O(1/s)\) of lying within \(O(1/s^2)\) of any \(j/s\). At width \(H=1/(s\exp(c\sqrt{\log N}))\) for fixed \(c>0\), the probability is \(O(\exp(-c\sqrt{\log N}))\). In either case, taking \(L_N[1/4,O(1)]\) such draws has vanishing probability of a direct band hit. This conclusion holds for the common-extent variant and for the original window, regardless of the lengths. For the thin bands in (2) with \(L\ge C_0s\log(2s)\), the mass relative to the original circle power is specifically of order
\[
             \frac{2^k}{UL}\frac{\varphi(s)}s .
\]
Equation (5) concerns the normalized power of the unreduced integer phases and methods that need a hit in the indicated bands from this law. It gives no bound for proposals outside the stated family, arithmetic transformations of the returned frequencies outside those bands, or alternative statistics. The original fixed-conductor discrete power is preserved at its exact centers by (1) on squarefree inputs. Selection of an unknown center at quarter cost remains open.
