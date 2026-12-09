# Optimal controls on rational product-frequency bands

Let \(N=pq\), with primes \(3<p<q<2p\), and \(X=\lceil\sqrt N\rceil\). Use the smooth window \(w\), the dyadic \(5X\le V<10X\), and the power of four \(64X^2<U\le256X^2\) from the [affine-coset reading](affine-cosets-of-product-phase-readings.md). Thus \(w=1\) on \([-7X/4,7X/4]\), its support is contained in \([-9X/4,9X/4]\), and \(0\le w\le1\). Set \(R=U/V\), \(e(t)=\exp(2\pi i t)\). On the congruence \(xy=N\bmod V\) write
\[
 z=(xy-N)/V,\qquad u=z/R .
\]
There is at most one supported \(y\) per \(x\). The four signed ordered proper factor pairs have \(z=u=0\), and their unweighted signal at modulation \(a\) is \(2\cos(2\pi ap/U)+2\cos(2\pi aq/U)\).

Let \(\mathcal D\) be a nonempty divisor-closed set of odd integers at most \(L\). Take all distinct reduced frequencies \(\lambda=c/d\bmod 1\) of denominators \(d\in\mathcal D\), including zero, and call this set \(\Lambda\), of size \(h=\sum_{d\in\mathcal D}\varphi(d)\). Use offsets \(|j|\le T\). Assume \(L,T\ge1\) are integers at most \(\exp(C Q_N)\) for fixed \(C\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). All estimates are for sufficiently large \(N\), so the bank moduli are coprime to \(N\).

A fixed linear combination of coset readings, with a separate coefficient for every \((\lambda,j)\), puts the following multiplier on each spatial point:
\[
 F(z,u)=\sum_{\lambda\in\Lambda} e(\lambda z)e(\epsilon_\lambda u)p_\lambda(u),
 \qquad p_\lambda(u)=\sum_{|j|\le T}c_{\lambda,j}e(ju).
\]
For rational **extended** starts \(R\lambda+j\) take \(\epsilon_\lambda=0\); the starts can be fractional. For actual integer starts take \(\epsilon_\lambda=\operatorname{round}(R\lambda)-R\lambda\). Require \(F(0,0)=1\). Coefficients may depend on \(N\), with arbitrary signs, magnitudes and coupling between the two frequency indices. The same coefficients are used at every modulation \(a\). Parseval for uniform \(a\bmod U\) gives the mean squared error from the factor signal exactly as
\[
 \mathcal E(F)=\sum_{\substack{xy=N\bmod V\\xy\ne N}}
                   w(x)^2w(y)^2|F(z,u)|^2 .                     \tag{1}
\]
Indeed the supported first coordinates are distinct modulo \(U\).

Define a multiplicative weight by
\[
 \kappa(1)=1,\qquad \kappa(\ell)=\ell+\frac1{\ell-1},\qquad
 \kappa(\ell^k)=\ell^k\quad(k\ge2),\qquad
 K=\sum_{d\in\mathcal D}\kappa(d).
\]
For rational extended starts the minimum of (1) is \(\asymp X/(TK)\). The same sharp order holds on the integer grid when \(T\ge C_0\log(2L)\) for an absolute constant \(C_0\). At all integer-grid widths the lower bound is \(\gg X/((T+\log(2L))K)\). The lower bounds allow complex coefficients; the upper bounds have real signed coefficients and can give a real multiplier. Since \(\kappa(d)\asymp d\), \(K=O(L^2)\). In particular these controls still have more than constant mean squared error at quarter-sized \(L,T\).

## The finite arithmetic projector

Put \(M=\operatorname{lcm}(\mathcal D)\). Use the comparison law \(\mu\) of \(V^{-1}(AB-N)\bmod M\) for two independent uniform residues \(A,B\bmod M\). This is an analytic device; no operation below needs a table modulo \(M\). The law factors across primes. On \(\ell^k\) it gives the zero class mass \(\mu_k(0)=\varphi(\ell^k)/\ell^{2k}\), since \(N\) is a unit. Every class has density relative to uniform at least \(\varphi(\ell^k)/\ell^k\), by counting the pairs with first coordinate a unit. Consequently \(\mu\ge L^{-1}\,\mathrm{uniform}\): even the product of \(1-1/j\) over *all* integers \(2\le j\le L\) equals \(1/L\).

In \(L^2(\mu)\) the functions of one prime-power residue form nested spaces. The representing function for evaluation at zero at level \(k\) is \(\mathbf1_{\ell^k\mid z}/\mu_k(0)\); at level zero it is 1. Subtracting two successive representing functions gives the representer on their orthogonal difference. Its squared norm is its value at zero, \(1/\mu_k(0)-1/\mu_{k-1}(0)=\kappa(\ell^k)\). Tensor these orthogonal differences across the primes, using the constant coordinate for exponent zero. For a full residue space modulo \(d\), the resulting decomposition uses precisely the levels indexed by divisors of \(d\). Divisor closure therefore identifies the span of \(e(\lambda z)\), \(\lambda\in\Lambda\), with the orthogonal sum indexed by \(\mathcal D\). Its evaluation representer has squared norm \(K\). Dividing it by \(K\) gives an explicit real even function \(B(z)\) with
\[
 B(0)=1,\qquad \|B\|_\mu^2=1/K,\qquad |v(0)|^2\le K\|v\|_\mu^2
\]
for every function \(v\) in the span. In particular \(K\) cannot in general be replaced by \(h\) up to absolute constants: for all divisors of an odd \(M\) it is \(M^2/\varphi(M)\), while \(h=M\). The comparison \(\kappa(d)\asymp d\) follows from convergence of \(\prod_{\ell}(1+1/(\ell(\ell-1)))\).

For \(v=\sum b_\lambda e(\lambda z)\), uniform Parseval and the density bound give \(\sum|b_\lambda|\le\sqrt{Lh}\|v\|_\mu\). The cross-frequency Gram entries use small moduli: if \(\lambda-\lambda'=s/m\) in reduced form, then \(m\le L^2\) and
\[
 \mathbb E_\mu e((\lambda-\lambda')z)=m^{-1}e(-sV^{-1}N/m),
\]
where the inverse is modulo \(m\); the diagonal entry is 1. This follows by summing \(e(sV^{-1}AB/m)\) first over \(B\).

## Transfer on a fixed central arc

Fix the arc \(I_0=[-10^{-4},10^{-4}]\), and write \(A^2=\int_{I_0}\|F(\cdot,u)\|_\mu^2\,du\). We prove the uniform lower bound \(cXA^2\) for the supported sum *including* factor pairs.

First, on any integer rectangle \(I\times J\) of side lengths at most \(V\), the sum of \(e(sz/m)\) over \(xy=N\bmod V\) equals
\[
 \rho |I||J|\,\mathbb E_\mu e(sz/m)
       +O(m^2\sqrt X\log^2(2X)),\qquad \rho=\varphi(V)/V^2,      \tag{2}
\]
for the reduced differences above; lengths denote numbers of integers. Split the two coordinates into classes modulo \(m\). In any such cell dyadic completion has zero-frequency main term \(\rho n_I n_J\) for the two progression lengths. The error is \(O(\sqrt V\log^2(2V))\) uniformly. Indeed the interval coefficient bound on nonzero multiples of \(g\mid V\) is still \(O(\log(2V)/g)\): multiplication of the Fourier index by the odd step \(m\) permutes these multiples. The zero coefficient is at most one. Summing against \(O(\sqrt{V\gcd(t,l,V)})\), including both nonzero axes, gives the claimed error. This is the [interval completion calculation](matching-two-computable-modular-hyperbola-readings.md). Replacing the progression lengths by \(|I|/m,|J|/m\) in the main terms costs \(O(m+m^2/V)\) overall. Summation over the cells proves (2). In particular the rectangle sum of \(|v(z)|^2\) for a frozen arithmetic function differs from \(\rho |I||J|\|v\|_\mu^2\) by at most \(E\|v\|_\mu^2\), with \(E=O(L^4 Lh\sqrt X\log^2(2X))\).

We need smoothness in \(u\) relative to the **arc norm**, without a bound on the original signed coefficients. For a trigonometric polynomial of degree \(T\) on a fixed symmetric arc \([-a_0,a_0]=I_0\), put \(v=\sin(\pi u)/\sin(\pi a_0)\). Its even part is an algebraic polynomial of degree at most \(2T\) in \(v\). Its odd part is one of degree at most \(2T-1\) times \(\sqrt{1-v^2\sin^2(\pi a_0)}\), by the formulas for \(\cos(2\pi ju)\) and \(\sin(2\pi ju)\). This multiplier and its inverse have bounded size and derivative; \(du/dv\) is bounded above and below by positive constants. On \([-1,1]\), Legendre expansion gives \(\|P\|_\infty\le C(1+\deg P)\|P\|_2\), and Markov's polynomial inequality gives \(\|P'\|_\infty\le(\deg P)^2\|P\|_\infty\). The same bounds hold for Hilbert-valued coefficients by duality. Apply them to the vector \((p_\lambda)_\lambda\) in ordinary Euclidean norm. Its squared arc norm is at most \(LA^2\) by uniform arithmetic Parseval at each \(u\), also with the detunings. Cauchy–Schwarz in \(\lambda\) and \(|\epsilon_\lambda|\le1/2\) give
\[
 \sup_{z,\,u\in I_0}(|F(z,u)|+|\partial_u F(z,u)|)
       \le C\sqrt{Lh}(1+T)^3 A .                                \tag{3}
\]

Divide the arc into \(P\) equal bins with centers \(u_j\), taking \(P\) a sufficiently large absolute constant times \(\lceil\sqrt{Lh}(1+T)^3\rceil\). Divide \(1.05X\le x\le1.1X\) into \(C_1P\) columns, with \(C_1\) a sufficiently large fixed constant. In each column and bin use the common inner interval of \(y\)'s for which \((xy-N)/U\) stays in that bin throughout the column. It has length \(\asymp X/P\): at fixed \(x\) its length is \(U|I_0|/(Px)\), while the endpoint functions \((N+Uu)/x\) have bounded derivative and the column width is \(O(X/(C_1P))\). Use half-open boundaries. These disjoint rectangles stay on the plateau; both coordinates are positive and less than \(7X/4\). Integer rounding preserves the length estimates since \(P=X^{o(1)}\).

For the frozen function \(F(\cdot,u_j)\), (2) on these rectangles gives squared norm in the \(j\)-th bin at least \(c(X/P)\|F(\cdot,u_j)\|_\mu^2\): its main coefficient is \(\asymp X/P\) and the error coefficient \(O(PE)\) is \(o(X/P)\). By (3) the step approximation in the ideal arc \(L^2\) norm costs at most \(C\sqrt{Lh}(1+T)^3 A/P\). In the physical rectangle union the corresponding norm error is at most \(C\sqrt X\sqrt{Lh}(1+T)^3 A/P\), since the whole graph has \(O(X)\) supported points. Choosing the constant in \(P\) sufficiently large and applying the triangle inequality proves the asserted \(cXA^2\) lower bound.

## Evaluation at the center and the matching upper bound

For an exact trigonometric polynomial \(f\) of degree \(t\), \(|f(0)|^2\le C(1+t)\int_{I_0}|f(u)|^2du\). Only the even part is needed. After the preceding change of variable its value at zero is bounded using the Legendre kernel at the interior point 0: the odd Legendre polynomials vanish there and \(P_{2k}(0)=(-1)^k\binom{2k}{k}/4^k=O((1+k)^{-1/2})\). Hence the sum of squared orthonormal values through degree \(2t\) is \(O(1+t)\). Apply this inequality at each arithmetic residue, integrate against \(\mu\), then apply the arithmetic evaluation bound. For exact rational starts it follows that \(A^2\ge c/(TK)\).

For rounded starts use \(|e(u)-1|\le 2\sin(\pi/8)<1\) on the entire physical range \(|u|<1/8\). For \(|\epsilon|\le1/2\), truncating the binomial series for \((1+(e(u)-1))^\epsilon=e(\epsilon u)\) through degree \(J_0\) gives an ordinary trigonometric polynomial equal to 1 at zero and with uniform error \(O(\xi^{J_0})\) for an absolute \(\xi<1\). Choose \(J_0=\lceil C_2\log(2L)\rceil\) to make this error \(\delta\le1/(4\sqrt{Lh})\). Replacing the detunings in \(F\) changes its arithmetic norm of the difference at each \(u\in I_0\) by at most \(\delta\sum_\lambda |p_\lambda(u)|\le\delta\sqrt{Lh}\|F(\cdot,u)\|_\mu\). The new function still evaluates to 1 at \((0,0)\) and has degree at most \(T+J_0\). The exact center bound now yields \(A^2\gg1/((T+J_0)K)\). In either lower bound removing the four factor pairs subtracts exactly 4, negligible since \(TK\) and \((T+J_0)K\) are \(X^{o(1)}\).

For the upper bound take the explicit \(B(z)\) above times the normalized Fejér multiplier \(F_t(u)=t^{-2}|\sum_{j=0}^{t-1}e(ju)|^2\), with \(t=T+1\) on exact starts. For \(1/t\le\Delta\le1/4\) the weighted graph count in \(|xy-N|\le\Delta X^2\), using \(|B(z)|^2\), is \(O(X\Delta/K)\). Indeed \(|x|\asymp X\) there, so \(O(1/\Delta)\) covering rectangles of side lengths \(O(\Delta X)\) suffice, as in the [central strip estimate](affine-cosets-of-product-phase-readings.md). Applying (2) gives \(O((X\Delta+E/\Delta)/K)=O(X\Delta/K)\). The full support rectangle gives \(O(X/K)\). Since \(U\asymp X^2\), \(|u|<1/8\), and \(F_t(u)^2\ll\min(1,(t|u|)^{-4})\), dyadic shells give squared physical norm \(O(X/(tK))\). The same calculation with the constant arithmetic function gives \(O(X/t)\).

For integer starts and \(T\ge 2J_0+2\), use \(t=\lfloor T/2\rfloor\). In each arithmetic mode of \(B F_t\) insert the binomial approximation to the *inverse* detuning into \(p_\lambda\). The degrees fit inside \([-T,T]\) and normalization at zero is exact. On the graph the pointwise difference is bounded by \(\delta\sqrt{Lh/K}|F_t(u)|\), since \(\sum|\widehat B(\lambda)|\le\sqrt{Lh/K}\). The preceding scalar bound absorbs its squared norm into \(O(X/(TK))\). The constructed coefficients are real; if a real-valued multiplier is wanted, average it with its complex conjugate using the reversed frequencies and offsets. Rounding at opposite centers is compatible because the denominators are odd.

The upper bounds are implementable. Expand the finite local representers using \(\mathbf1_{m\mid z}=m^{-1}\sum_{k\bmod m}e(kz/m)\). Each tensor term for \(d\) has at most \(2^{\omega(d)}\le d\) indicator products before expansion; all resulting denominators of frequencies divide \(d\). Rational coefficient sizes and exact combination costs are polynomial in \(L\) and \(\log N\). The rounded-start correction has coefficient one-norm at most \(2^{O(J_0)}\), with rational exponents \(\epsilon_\lambda\) of denominator at most \(L\) in the binomial coefficients. Individual coset sums therefore need only the desired output precision plus polynomially many guard bits. The [rational-neighborhood evaluator](affine-cosets-of-product-phase-readings.md) applies verbatim to the extended rational starts: the \(V\)-translate average still imposes \(xy=N\bmod V\), and its remaining detuning is \(j/R\). On the original grid the detuning is \((j+\epsilon_\lambda)/R\). The number of readings and their total bit cost are polynomial in \(L,T,\log N\) and the requested precision, using a common sufficiently smooth window. The lower bounds apply even to unbounded coefficients and concern this fixed linear readout; they give no general bound on other ways of using the available coset values.
