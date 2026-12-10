# Quartic group operations and their marked principal powers

On the fixed quartic \(b^2=4a^4+D\), rational elliptic-curve operations do provide new written points on the same curve. At an odd modulus dividing \(D\), however, their good-reduction principal-power marks are governed by one explicit additive residue. After checking the supplied points for a factor, every eligible output of a multiscalar operation has a global sign. A proper gcd of the additive residue already gives a factor before any large rational point is computed. The statement concerns this marked principal-power readout, not the entire ideal-class subgroup of the points.

The quartic and its class-power interpretation were proposed in the paired discussion. ROOT identified the cuspidal reduction, and the independent audit below keeps the full modulus, rational denominators and output heights explicit.

## 1. The supplied quartic and its written fourth power

Fix an odd \(N>1\) and a nonzero nonsquare integer \(D\) with \(N\mid D\). When ideals are discussed, suppose \(D\equiv0,1\pmod4\), and use the quadratic equation order of discriminant \(D\). For rational \(a\ne0,b\) satisfying
\[
                         b^2=4a^4+D,                         \tag{1}
\]
put
\[
       \alpha=(b+\sqrt D)/2,\qquad
       \gamma=\alpha/a^2,\qquad
                         \gamma\bar\gamma=1.                \tag{2}
\]
A rational number is called eligible modulo \(N\) when its reduced denominator is coprime to \(N\). Require \(a,b\) eligible and \(a\) a unit modulo \(N\). The order marking sends \(\sqrt D\) to zero, so (2) has the written scalar mark
\[
                    r(a,b)=\frac{b}{2a^2}\pmod N,\qquad
                                      r(a,b)^2=1.            \tag{3}
\]
If \(r(a,b)\) is not a single global \(1\) or \(-1\), the gcd of its numerator minus its denominator with \(N\) is a proper factor. This works for all prime powers in \(N\), since the two factors of \(r^2-1\) are coprime at every odd prime.

For positive integral \(a\), integral \(b\), and \(\gcd(a,b)=1\), the familiar actual ideal is
\[
                         J=(a,\alpha),\qquad J^4=(\alpha).
                                                               \tag{4}
\]
Its norm is \(a\), and it is invertible because \(\gcd(a,D)=1\). At a prime dividing \(a\), the two roots \(0,b\) of the defining polynomial are distinct; \(\alpha\) has four times the valuation of the chosen \(a\)-branch and zero at the other. This proves (4) also for composite \(a\). The same statement with exponent \(q\) holds for \(D=b^2-4a^q\). For even \(q=2r\), its displayed norm-one element \(\alpha/a^r\) has mark \(b/(2a^r)\), so a mixed mark is already visible in the input gcd. The rest of this note treats \(q=4\) and the proposed same-\(D\) group operations.

Equation (3), not an assumption that every rational point supplies (4) in the same order, is the main interface. For rational points, integrality, invertibility and denominator normalization of an ideal must be checked separately.

## 2. Exact elliptic coordinates and the global branch flip

Use the elliptic curve and birational maps
\[
 E_D:\quad Y^2=X^3-DX,\qquad
 X=b+2a^2,\quad Y=2aX;
 \qquad
 a=\frac{Y}{2X},\quad b=\frac{X^2+D}{2X}.                    \tag{5}
\]
Here \(D\ne0\), so the cubic is nonsingular over \(\mathbb Q\). The finite quartic points have \(X\ne0\), since \(X(b-2a^2)=D\).

The rational point \(T=(0,0)\) has order two. Its translation is
\[
 X(P+T)=-D/X(P),\quad Y(P+T)=D\,Y(P)/X(P)^2,
 \qquad (a,b)\longmapsto(-a,-b).                            \tag{6}
\]
Thus \(T\) changes the mark (3) by a global sign. After the input gcd checks, normalize each negative-mark point by this known translation. Write the resulting points as \(P_1,\ldots,P_s\); all now satisfy
\[
                      b_i\equiv2a_i^2\pmod N,\qquad
                                 a_i\in R^\times,\quad
                              R=\mathbb Z/N\mathbb Z.        \tag{7}
\]
Keep one bit recording each translation. Any multiscalar combination of the original points differs from the corresponding normalized combination by a known multiple of \(T\).

## 3. The cuspidal law over the entire residue ring

Modulo \(N\), the projective cubic in (5) is exactly
\[
                               Y^2Z=X^3.                    \tag{8}
\]
Its smooth locus is the chart \(Y\ne0\). Indeed every geometric fiber has the unique singular point \((0:0:1)\), and in the \(Y\)-chart the equation solves \(Z=X^3\). Therefore, over \(R\) itself, including its nilpotents, the smooth locus is
\[
             t\longmapsto(t:1:t^3),\qquad t=X/Y.             \tag{9}
\]
Its group law is addition in \(t\), with identity \((0:1:0)\). One direct check is the chord determinant: three generic parameters are collinear exactly when their sum is zero, and reflection sends \(t\) to \(-t\). This yields the addition identity over the universal integer coefficient ring; hence it remains valid in characteristic three and over nonreduced \(R\). No division by a parameter difference is used to define the final law.

Reduction commutes with this law on the smooth locus. The needed integral statement is that the smooth locus of a pointed geometrically integral Weierstrass family is a commutative group scheme, compatible with base change; see [Landesman, Lemma 5.10](https://www.numdam.org/item/JTNB_2023__35_3_947_0.pdf#page=17). Apply it to the displayed integral model localized at the primes dividing \(N\), rather than assuming good elliptic reduction. Its reduction here is cuspidal, and (9) computes that special-fiber group explicitly. The normalized input sections lie in its smooth locus because their affine \(Y_i\equiv8a_i^3\) are units.

Let signed integers \(n_1,\ldots,n_s\) be supplied in binary, and form
\[
                    Q=\sum_i n_iP_i,\qquad
                    \tau=\sum_i\frac{n_i}{2a_i}\pmod N.     \tag{10}
\]
The smooth projective reduction of \(Q\) has parameter exactly \(\tau\). Computing \(\tau\) uses only modular inverses and binary modular arithmetic on the written inputs. It does not require computing the rational coordinates of \(Q\).

If \(\tau\) is a unit, the point is also in the affine \(Z\)-chart. Equations (9) and (5) give
\[
    X_Q=\tau^{-2},\quad Y_Q=\tau^{-3},\qquad
    a_Q=(2\tau)^{-1},\quad b_Q=(2\tau^2)^{-1}
                  =2a_Q^2\pmod N.                          \tag{11}
\]
Thus the marked fourth-power readout (3) is globally \(+1\). Restoring the known multiple of \(T\) changes it only to a global \(-1\).

If \(1<\gcd(\tau,N)<N\), that gcd is already a factor computed from (10). If \(\gcd(\tau,N)=N\), then \(\tau=0\) in \(R\), and \(Q\) reduces to the global point at infinity. It has no eligible finite quartic chart with \(a_Q\) a unit: the function \(a=Y/(2X)=1/(2t)\) has a pole there. Translating by \(T\) exchanges the two points at infinity on the quartic and does not create an eligible finite chart.

These alternatives cover every odd \(N\). In particular, for one initial point and a scalar \(n\) coprime to \(N\),
\[
             a(nP)\equiv a(P)/n,\qquad
             b(nP)\equiv2(a(P)/n)^2\pmod N.                 \tag{12}
\]
A proper \(\gcd(n,N)\) is an immediate factor; if \(N\mid n\), the normalized multiple has the global infinite reduction. For several points, it is the explicit linear combination \(\tau\), not an unknown local elliptic order, which determines the alternatives.

## 4. Rational coordinates, class scope, and the invoice

The modular calculation (10) and its gcd cost polynomial bit work in the supplied points, \(N\), and the binary \(n_i\). This supplies a useful early test before rational point expansion. It does not promise that the coordinates of \(Q\) have polynomial length in \(\sum_i\log(2+|n_i|)\). Any computation that outputs or uses those coordinates must charge their actual written lengths. The conclusion applies to the exact rational group operation and its smooth projective reduction, including exceptional chord or tangent charts.

Input denominator tests are likewise explicit. A proper gcd with \(N\) is a factor. A denominator divisible at every input prime is not silently inverted; such an input is outside the eligible finite-chart hypothesis. Section 3 proves that eligible normalized inputs remain smooth under every group operation. A chosen affine representation may have bad denominators when the result approaches infinity; (10) detects that case without treating a cancelled or undefined affine formula as a valid reduction.

This result does not say that all ideal classes from the generated rational points are powers of one class. Stable two-torsion corrections can occur in ideal descent, and nonmaximal-order membership must be checked. For example, the elementary identities
\[
              \alpha=\frac{(X+\sqrt D)^2}{4X}
\]
and the line-intersection relations show that for \(Q=nP\), away from the special coordinate zeros,
\[
 X_Q=X_P^n s^2,\quad
 X_Q+\sqrt D=(X_P+\sqrt D)^n t^2,\quad
 \frac{\alpha_Q}{\alpha_P^n}
                    =\left(\frac{2^{n-1}t^2}{s}\right)^2,   \tag{13}
\]
for rational \(s\) and \(t\in\mathbb Q(\sqrt D)\). The square factors are obtained from the chord relations. Cancelling ideal squares is justified in the maximal-order fractional ideal group; it must not be imported without checking into a nonmaximal order. Equation (13) is only optional bookkeeping here. The full-modulus proof of (11) does not use ideal cancellation, a maximal-order oracle, or a conductor factorization.

The acquired conclusion is exact and limited: same-\(D\) rational multiscalar closure of the supplied good points does not turn their global marked fourth powers into a new mixed one. Either the written modular linear combination already exposes a factor, or an eligible resulting mark is a global sign, or the finite chart is unavailable. This does not bound other principalizers, an entire class-group image, independent point acquisition, or arithmetic constructions outside this fixed quartic.
