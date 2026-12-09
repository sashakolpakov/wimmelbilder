# Two half-divisor readings when one prime valuation is even

Write \(D(n)=\sigma_{-1/2}(n)=\sum_{d\mid n}d^{-1/2}\). Suppose the composite integer \(b\ge4\) has exactly one prime \(p\) whose valuation \(a=v_p(b)\) is positive and even; every other prime valuation in \(b\) is odd. The prime and its valuation are not supplied.

Two certified scalar readings, \(D(b)\) and \(D(b^3)\), each to absolute error at most \(b^{-520}\), suffice to return a verified proper factor of \(b\) with polynomial additional bit work. The queried indices have at most three times the input length, and the requested precision is \(O(\log b)\). This is a receiver on the stated promise, not an evaluator for \(D\), and does not assert complete factorization on arbitrary exponent patterns. It is separate from the [fixed-order cyclotomic receiver](../fixed-order-angle-grids-and-cyclotomic-factor-recovery.md).

## The quadratic value and its height

Let \(R=D(b^3)/D(b)\). For \(q^c\Vert b\), its local factor is
\[
 R_{q,c}=\frac{1-q^{-(3c+1)/2}}{1-q^{-(c+1)/2}}.             \tag{1}
\]
When \(c\) is odd this is rational:
\[
 R_{q,c}=\frac{q^{(3c+1)/2}-1}
 {q^c(q^{(c+1)/2}-1)}.
\]
Thus, writing \(b=p^a m\), the product of these other local factors is \(A/B\), for positive integers \(A,B\le m^2\). These quantities are proof data and are not computed.

Put
\[
 U=p^{2a+1}-1,\qquad
 V=p^{3a/2}-p^{a/2}>0,\qquad
 W=p^a(p^{a+1}-1).
\]
Rationalizing the exceptional factor gives
\[
 R=\frac{A}{B}\frac{U+V\sqrt p}{W}
   =\frac{U_0+V_0\sqrt p}{W_0},\quad
 (U_0,V_0,W_0)=(AU,AV,BW).                                \tag{2}
\]
Here \(U_0,W_0\le b^{5/2}\), \(V_0\le b^2\). In particular \(R\) is irrational. Its conjugate \(R'\) is positive and smaller than \(R\): in (1), replacing \(z=p^{-1/2}\) by \(-z\), with \(a\) even, changes the local factor to
\[
 \frac{1+z^{3a+1}}{1+z^{a+1}}
 <\frac{1-z^{3a+1}}{1-z^{a+1}}.
\]
Both factors are positive. Also
\[
 0<R'<R\le D(b^3)<2b^{3/2}\le b^2.
\]
The primitive integer minimal polynomial \(F=f_0+f_1X+f_2X^2\) is the primitive part, up to sign, of
\[
 (W_0X-U_0)^2-pV_0^2.
\]
Its coefficient height is at most
\[
                         H=4b^6.                         \tag{3}
\]
All the asserted bounds are valid also when \(m=1\).

## An explicit fixed-rank reconstruction

Let the two supplied rational approximations have error at most \(b^{-520}\), and form their exact rational quotient \(\rho\). Since \(D(b)\ge1\) and \(D(b^3)\le b^2\),
\[
                         |\rho-R|\le b^{-512}.             \tag{4}
\]
Indeed the quotient error is at most \(2(1+b^2)b^{-520}\). Both approximations can be dyadic with \(O(\log b)\) bits, so forming the quotient has polynomial bit cost.

Set \(Q=b^{128}\). Apply exact LLL reduction to the rank-three integer lattice in \(\mathbb Z^4\) with rows
\[
 (1,0,0,Q),\qquad
 (0,1,0,\operatorname{nint}(Q\rho)),\qquad
 (0,0,1,\operatorname{nint}(Q\rho^2)),                     \tag{5}
\]
where ties in nearest-integer rounding are resolved deterministically. The integer-relation argument below uses only the rank-three first-vector guarantee \(\|v_1\|\le2\lambda_1\) and polynomial bit complexity. These are the LLL bound and algorithm of [Lenstra–Lenstra–Lovász, Proposition 1.11 and Proposition 1.26](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=4); the same Gram–Schmidt proof applies to a rank-three basis in four-dimensional Euclidean space.

The coefficient vector of \(F\) gives a nonzero lattice vector of norm below \(3H\). To see this, the last coordinate differs from \(QF(\rho)\) by at most \(H\), while (4) gives
\[
 |QF(\rho)|\le4Hb^2Qb^{-512}\le H.
\]
Hence LLL returns a vector of norm at most \(6H\). Let \(G=g_0+g_1X+g_2X^2\) be its first three coordinates. This polynomial is nonzero, has height at most \(6H\), and its last coordinate and the rounding errors imply
\[
 |G(R)|\le 12H/Q+24Hb^2b^{-512}<16H/Q.                    \tag{6}
\]

If \(G\) were not a rational multiple of \(F\), irreducibility of \(F\) would make their resultant a nonzero integer. Writing \(d=\deg G\le2\),
\[
 1\le|\operatorname{Res}(F,G)|
   =|f_2|^d\,|G(R)G(R')|.
\]
The bound \(0<R'<b^2\) gives \(|G(R')|\le18Hb^4\), including degrees zero and one. Therefore
\[
 |G(R)|\ge\frac1{18H^3b^4}.                               \tag{7}
\]
But (6) contradicts (7), since
\[
 b^{128}>288H^4b^4=73728b^{28}\qquad(b\ge4).
\]
Thus the primitive part of \(G\), normalized to have positive leading coefficient, is exactly \(F\). This specifies a deterministic reconstruction rather than assuming an algebraic-number recognition oracle. Every integer in (5), and every intermediate required by fixed-rank exact LLL, has polynomial bit length in \(\log b\).

## A discriminant and division loop gives a factor

Compute the positive integer discriminant
\[
                         \Delta=f_1^2-4f_0f_2.
\]
Equation (2) shows
\[
                         \Delta=p c^2                    \tag{8}
\]
for a positive integer \(c\). Initially the square multiplier is rational: the raw discriminant is \(4pW_0^2V_0^2\), divided by the square of the polynomial content. An integral value \(p(r/s)^2\), with \(r,s\) coprime and \(p\) prime, forces \(s^2\mid p\), hence \(s=1\). This proves (8) without factoring \(\Delta\). Also \(0<\Delta\le5H^2\).

Set \(T=\Delta\). While \(b\mid T\), replace \(T\) by \(T/b\). Then output \(g=\gcd(b,T)\). The loop terminates, and at termination \(g<b\). The prime \(p\) still divides \(T\): its initial valuation in \(\Delta\) is odd by (8), and every division subtracts the even number \(a=v_p(b)\). A nonnegative odd valuation cannot become zero. Thus
\[
                             1<g<b.
\]
The loop and gcd require polynomial bit work; its integers never exceed \(5H^2\). The final divisibility test certifies the output. No factorization of the discriminant, radical extraction, or supplied prime is used.

The algorithm may be run with the same fixed budgets outside the promise: reject a zero supplied quotient denominator, reject unless the recovered primitive polynomial has degree two and its discriminant satisfies \(0<\Delta\le5H^2\), and accept only a verified proper gcd; otherwise report failure. Its success proof is limited to exactly one even prime valuation. A constant rescaling of the queried index length and \(O(\log b)\) scalar precision preserve an assumed \(L_b[1/4,O(1)]\) evaluator cost. Such an evaluator, and an all-input receiver for arbitrary mixtures of even valuations, remain unacquired here.
