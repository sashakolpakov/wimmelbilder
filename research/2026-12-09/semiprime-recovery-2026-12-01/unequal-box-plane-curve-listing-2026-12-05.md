# Complete plane-curve listing in boxes with unequal sides

Let \(F\in\mathbb Z[X_1,X_2,X_3]\) be a homogeneous form, irreducible over \(\mathbb Q\), of degree \(d\ge1\). Supply positive integer bounds \(B_1,B_2,B_3\). The target points have primitive integer representatives \(P\) with \(|P_i|\le B_i\) for each \(i\). Let \(a\) be an exponent vector of a monomial occurring in \(F\) that maximizes \(\prod_i B_i^{a_i}\), and put
\[
    V=B_1B_2B_3,\qquad T=\prod_i B_i^{a_i},\qquad
    \mathcal P=(V^d/T)^{1/d^2}=\prod_i B_i^{(d-a_i)/d^2}.
\]
The Las Vegas algorithm below lists all target directions in expected bit work
\[
       \mathcal P\operatorname{poly}\!left(d,\ell(F),\sum_i\log(B_i+1)\right),       \tag{1}
\]
where \(\ell(F)\) is the written coefficient length. The scale \(\mathcal P\) occurs in Heath-Brown's counting theorem with an additional \(V^\varepsilon\) loss there. Browning and Heath-Brown prove a further counting refinement for sufficiently lopsided boxes. The work bound (1) uses the first scale and constructs the points and auxiliary equations. [Heath-Brown, equation (1.8)](https://arxiv.org/pdf/math/0405392#page=3) · [Browning–Heath-Brown, equations (1)–(3) and Theorem 1](https://arxiv.org/pdf/math/0506497#page=2)

## Scaling the coefficient lattice

Use the monomial order that compares total degree, then the integer weight \(\prod_i B_i^{u_i}\) of an exponent vector \(u\), then a fixed lexicographic tie order. It is a monomial order because weight is multiplicative and each total degree has finitely many monomials. Choose \(a\) as the leading exponent in this order. Let \(D\ge d\), and let \(\mathcal S\) be the degree-\(D\) exponent vectors whose monomials are not divisible by \(X^a\). Write
\[
     A=\binom{D-d+2}2,\qquad r=|\mathcal S|=\binom{D+2}2-A,
     \qquad S_i=\sum_{u\in\mathcal S} u_i,\qquad
     W=\prod_i B_i^{S_i}.
\]
For a smooth residue class modulo a prime \(p\), use the same chart, series and coefficient congruences as in the smooth-class theorem. Let \(t=r-1\). The resulting lattice \(L\subseteq\mathbb Z^r\) guarantees that \(G(P)\) is divisible by \(p^t\) throughout the residue class, where \(G=\sum_{u\in\mathcal S} c_u X^u\) and \(c\in L\). Its index is at most \(p^{t(t+1)/2}\). The divisibility statement applies to representatives in the original coordinates. [Local coefficient lattice](listing-plane-curve-points-in-a-smooth-residue-class-2026-12-05.md#local-series-and-a-coefficient-lattice)

Multiply its coordinate at \(u\) by \(w_u=\prod_i B_i^{u_i}\). The scaled lattice is integral and has determinant at most \(W p^{t(t+1)/2}\). Run LLL on this scaled basis, then divide the returned vector coordinatewise by the known \(w_u\) to recover its integral coefficient vector \(c\). Since \(|P^u|\le w_u\) for every target point,
\[
       |G(P)|\le\sum_{u\in\mathcal S}|c_u|w_u
           \le \sqrt r\,2^{(r-1)/4}\, W^{1/r}p^{t(t+1)/(2r)} .
\]
For \(t=r-1\), this is less than \(p^t\) whenever
\[
        p>\sqrt 2\,r^{1/(r-1)}\prod_i B_i^{2S_i/[r(r-1)]}.        \tag{2}
\]
Under (2) the integer values \(G(P)\) vanish. The vector is nonzero. The leading-monomial rule for \(\mathcal S\) ensures that \(G\) is outside \((F)\). As in the smooth-class theorem, the rational projective intersections of \(F,G\) in the required class are a complete candidate list. All accepted candidates pass the original box. The extra lattice scaling has polynomial bit cost because each \(w_u\) has bit length at most \(1+D\sum_i\log_2(B_i+1)\). It leaves the numerical lattice rank and the local congruences unchanged. [LLL and exact readout](listing-plane-curve-points-in-a-smooth-residue-class-2026-12-05.md#a-short-auxiliary-and-the-complete-list)

## A finite cutoff at the unequal-box scale

The sum of the \(i\)-th exponents in all degree-\(D\) monomials is \(\binom{D+2}2D/3\) by symmetry. The removed monomials are exactly \(X^a\) times all degree-\((D-d)\) monomials. Hence
\[
             S_i = \frac{rD}{3}+A\left(\frac d3-a_i\right).       \tag{3}
\]
For an explicit error bound put \(g=(d-1)(d-2)/2\) and \(c=1-g\). Then
\[
   r=dD+c,\qquad r-1=dD-g,\qquad
   A=\frac{D^2}{2}+\frac{3-2d}{2}D+g.
\]
Since \(D\ge d\), one has \(|c|,g\le d^2\), \(r(r-1)\ge d^2D^2/4\), and
\[
  |r(r-1)-d^2D^2|\le 2d^3D+d^4\le3d^3D.
\]
By (3), the coefficient of \(D^2\) in \(S_i\) is \((d-a_i)/2\). The remaining terms have total absolute value at most \(3d^2D\), since \(|d/3-a_i|\le d\), \(|3-2d|/2\le d\), \(g\le d^2/2\) and \(D\ge d\). This gives
\[
   \left|\frac{2S_i}{r(r-1)}-\frac{d-a_i}{d^2}\right|
       \le \frac{6d^2D+(1/d)3d^3D}{d^2D^2/4}
       =\frac{36}{D} .
\]
Choose \(D=\max\{d,36\lceil\log_2(V+1)\rceil\}\). The right-hand side of (2) is at most \(4\sqrt2\,\mathcal P<8\mathcal P\), since \(V^{36/D}\le2\) and \(r^{1/(r-1)}\le2\). The exact value of \(\lceil\mathcal P\rceil\) is computable by integer \(d^2\)-th power comparisons with \(V^d/T\), which is the integer \(\prod_i B_i^{d-a_i}\). The chosen \(D\) and every integer comparison have polynomial written cost. This also covers \(V=1\) and \(d=1\).

## Complete enumeration

Normalize \(F\) to be primitive for the modular enumeration, and use \(H=\max_i B_i\) when bounding gradient entries. With \(K=1+\lceil\log_2(1+d\|F\|_1H^{d-1})\rceil\), use the bank of \(K\) distinct primes in \((M,2M]\), with \(M\) the smallest power of two at least \(\max\{64,8\lceil\mathcal P\rceil,64(K+1)^2\}\). The derivative-product argument covers every smooth rational point in the box. Every prime clears (2). Enumerate all smooth projective classes at each prime in expected \(p\) times polynomial work and run the scaled routine above. Obtain all characteristic-zero singular directions by the rational derivative intersection. Apply the exact coordinate bounds and deduplicate the resulting list. These are the same enumeration and coverage steps as for equal side bounds, with the new scale in the prime size and the exact unequal bounds in the local and final tests. Since \(M=O(\mathcal P+(K+1)^2)\) and \(\mathcal P\ge1\), the total cost is (1). [Prime coverage, class enumeration, and singular directions](complete-bounded-plane-curve-listing-by-auxiliary-primes-2026-12-05.md#prime-size-and-coverage)

When \(B_1=B_2=B_3=H\), the scale is \(H^{2/d}\). For example, if \(B_2=B_3=B\le B_1\) and the coefficient of \(X_1^d\) is nonzero, it is \(B^{2/d}\), with dependence on the largest range only through its written length. For supplied lattice-cover data one can use (1) separately on each rationally irreducible factor and retain the original support tests. This bounds the work for the supplied geometry. The original source's probability of producing useful data and satisfying the matching and saved-root conditions jointly remains open. [Lattice-cover use](complete-bounded-plane-curve-listing-by-auxiliary-primes-2026-12-05.md#use-with-a-supplied-lattice-cover) · [Outstanding joint probability](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
