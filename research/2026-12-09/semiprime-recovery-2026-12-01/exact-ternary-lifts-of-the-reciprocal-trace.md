# Exact ternary lifts of the reciprocal inverse-graph trace

The [fixed bivariate rational trace](fixed-bivariate-rational-trace-and-factorization.md) admits an exact one-step modulus recurrence. One term is the lower-modulus trace, and two mixed marked sums remain. Their marks are the common child phase of a stationary linear feature, selected by the canonical product carry. Averaging the three child target keys removes those terms; it does not evaluate one prescribed key. This note records the exact operation and the state retained by further lifting, without a complexity lower bound.

## Definitions and one-step lifts

Write \(e_Q(t)=\exp(2\pi it/Q)\), \(C(z)=(1-z)^{-1}\), and \(\theta_z=z\,d/dz\). The fixed kernel is
\[
 {\cal R}(X,Y)=-\frac{32}{3}
             [\theta_X^3C(X)][\theta_YC(Y)]
 =-\frac{32XY(1+4X+X^2)}{3(1-X)^4(1-Y)^2}.                     \tag{1}
\]
For \(Q=3^j\), \(j\ge1\), and \(3\nmid N\), let
\[
 T_{Q,N}=\sum_{x\in U(Q)}
       {\cal R}\bigl(e_Q(x),e_Q(y)\bigr),\qquad y=[N/x]_Q.
\]
The key \(N\) may be any integer unit; the trace depends only on \(N\bmod Q\). All representatives \(x,y\) in this definition lie in \(\{1,\ldots,Q-1\}\).

Fix one such parent word and put
\[
 xy=N+Q\ell,\quad
 s\in\{-1,1\},\ s\equiv-N\pmod3,\quad
 b_0=[-\ell x^{-1}]_3 .
                                                                    \tag{2}
\]
Its compatible children modulo \(3Q\) have the exact form
\[
 x_a=x+Qa,\qquad y_a=y+Qb_a,\qquad
 a=0,1,2,\quad b_a=[b_0+s a]_3.                                  \tag{3}
\]
Indeed the product condition is
\(\ell+ay+bx+Qab\equiv0\pmod3\). The last term vanishes and
\(-y/x\equiv-N\pmod3\), since \(x^2\equiv1\pmod3\). The carry \(\ell\), rather than just the parent's residue class of the product, determines the intercept.

Let
\[
 \omega=e_3(1),\quad X=e_{3Q}(x),\quad
 Y'=\omega^{b_0}e_{3Q}(y),\quad U=X^3=e_Q(x),\quad V=(Y')^3=e_Q(y).
\]
For \(h=0,1,2\), put \(r_h=[-sh]_3\). The elementary root-of-unity projector is
\[
 \sum_{a=0}^2 C(\omega^aX)C(\omega^{sa}Y')
       =\frac{3\sum_{h=0}^2X^{r_h}(Y')^h}{(1-X^3)(1-(Y')^3)}.
                                                                    \tag{4}
\]
For \(|X|,|Y'|<1\), expand both geometric series: only exponents with \(r+sh\equiv0\pmod3\) survive. The identity then extends rationally to every point where its denominators are nonzero, including all present grid words.

Applying the Euler derivatives in (1) to (4) gives
\[
 \sum_{a=0}^2{\cal R}(e_{3Q}(x_a),e_{3Q}(y_a))
 =-32\sum_{h=0}^2X^{r_h}(Y')^h
       [(r_h+3\theta_U)^3C(U)]
       [(h+3\theta_V)C(V)].                                    \tag{5}
\]
These derivatives are formal derivatives of the rational functions before evaluation. The \(h=0\) term is precisely \(3^5{\cal R}(U,V)\).

## The marked phase and the exact remaining sums

Define
\[
 Z=Y'X^{-s}
   =e_{3Q}(y-sx+Qb_0),\qquad Z^3=VU^{-s},\qquad
 k_h=(r_h+sh)/3 .
                                                                    \tag{6}
\]
Thus \(X^{r_h}(Y')^h=U^{k_h}Z^h\). For \(s=-1\), \(k_1=k_2=0\); for \(s=1\), \(k_1=k_2=1\). Summing (5) over all parent words gives the exact recurrence
\[
 \boxed{\quad
 T_{3Q,N}=3^5T_{Q,N}
  -32\sum_{h=1}^2\sum_{x\in U(Q)}
       U^{k_h}Z_{Q,N}(x)^h
       [(r_h+3\theta_U)^3C(U)]
       [(h+3\theta_V)C(V)] .
 \quad}                                                        \tag{7}
\]
All factors are explicit and individually have polynomial-bit evaluation cost at any requested absolute accuracy. The two rational factors have pole orders at most four and two. Their correlations with \(Z\) are retained in (7); the formula does not replace the two marked sums by their separate marginal sums.

The phase \(Z\) is not an unexplained branch choice. By (3),
\[
             e_{3Q}(y_a-sx_a)=Z
\]
for every compatible child. It is the same linear feature on all three children. Equivalently, let \(\varepsilon\in\{-1,1\}\) represent \(x\bmod3\). Then
\[
 Z=e_{3Q}\bigl(y-sx-\varepsilon xy+\varepsilon N\bigr).          \tag{8}
\]
This is a quadratic physical phase on each of the two low unit classes. The all-slope histogram can acquire its unweighted distribution. That fact alone does not acquire its correlation with the two coarse reciprocal pole factors in (7). A complete quadratic-phase terminal without these rational weights does not supply that correlation either. These distinctions concern the written operations, not a lower bound for other possible methods.

## The exact child-key average and the base

Replace \(N\) by \(N+tQ\), \(t=0,1,2\). The parent graph and \(s\) stay fixed, while \(\ell\) becomes \(\ell-t\). Hence \(b_0\) increases by \(x^{-1}t\bmod3\), and \(Z\) ranges over its three cube-root choices. The \(h=1,2\) sums in (7) cancel exactly. Therefore
\[
                  \boxed{\ \sum_{t=0}^2T_{3Q,N+tQ}
                                   =3^6T_{Q,N}.\ }             \tag{9}
\]
One can also obtain (9) by summing all nine independent operand lifts and applying the two separate periodization identities.

At \(Q=3\), the scaled second- and fourth-power periodizations in the fixed-kernel source equal \(4/3\) and \(8/9\). Each of the two unit words contributes \(32/27\), so
\[
                       T_{3,N}=64/27\qquad(3\nmid N).          \tag{10}
\]
Equations (9)–(10) give an exact average across target keys at every level. They do not recover an individual child from that average.

## What the iterated blocked state contains

There is a direct expression for several lift levels at once. Let \(Q=3^j\), \(B=3^k\), \(j,k\ge1\), and use the same canonical parent \(x,y\) with \(xy=N+Q\ell\). Every compatible child modulo \(QB\) has
\[
 x_a=x+Qa,\qquad y_a=y+Qb(a),\qquad 0\le a<B,
 \qquad
 b(a)\equiv-\frac{\ell+ay}{x+Qa}\pmod B,\quad 0\le b(a)<B .
                                                                    \tag{11}
\]
The denominator is a unit. In particular
\[
 b(a)\equiv-\ell x^{-1}
   -Nx^{-2}a
      \sum_{\nu=0}^{\lceil k/j\rceil-1}
                    (-Qx^{-1}a)^\nu\pmod B.                    \tag{12}
\]
To verify (12), subtract \(-\ell/x\) from (11), use \(Q\ell-xy=-N\), and truncate the unit geometric series once its coefficient is divisible by \(B\). The degree in \(a\) is at most \(\lceil k/j\rceil\). If \(j\ge k\), this is affine; below that split additional terms remain.

The full blocked contribution is exactly
\[
 \sum_{a=0}^{B-1}
 {\cal R}\!\left(e_{QB}(x)e_B(a),
                e_{QB}(y)e_B(b(a))\right).                    \tag{13}
\]
Thus a literal blocked recursion retains the inverse residue \(x^{-1}\bmod B\), the intercept \(\ell\bmod B\), and the two canonical angular origins. Only their bit lengths are small automatically. Directly maintaining one state per canonical parent uses \(\varphi(Q)\) states; directly summing its children uses \(B\) terms. These are numerical inventories, not target-budget acquisitions.

The one-step pole orders remain bounded, but that is not a proof of a bounded family of jointly contracted states: (11)–(13) retain higher-conductor phases and carry information. In the affine case, substituting the second phase as a large power of the first also introduces its actual numerical exponent into a generic one-variable rational degree. A separate affine-lattice or special reciprocity contractor may avoid that particular encoding cost; it must be supplied explicitly. In the nonaffine case, a complete polynomial-phase estimate likewise does not automatically sum the rational kernel (13). No fixed-size closure or all-input target-cost evaluation of (7) has been established here. The remaining concrete task is the joint marked-sheet sum, not another point evaluator.

## Optional exact algebraic degree

The trace is real and belongs to \(\mathbb Q(\zeta_M)^+\). For \(M=3^m\ge9\), it in fact generates that real cyclotomic field, of degree \(M/3\). This is the ternary analogue of the companion's [earlier dyadic exact-degree calculation](../divisor-sums-on-the-complete-dyadic-inverse-permutation.md); it is not a circuit-size or approximation lower bound.

The Galois automorphism \(\zeta_M\mapsto\zeta_M^a\) sends \(T_{M,N}\) to \(T_{M,a^2N}\), by reindexing the operands. Also \(T_{M,r}=T_{M,-r}\). The group \(U(M)/\{\pm1\}\) has odd order \(M/3\), so squaring is bijective and this action is transitive on the signed unit keys.

For completeness, normalize \(A_r=(\pi/M)^6T_{M,r}\), and choose the least positive signed representative \(a\) of \(r\bmod M\). The periodized identity in the fixed-kernel source gives
\[
 \frac{A_r}{2}=\frac{\sigma_2(a)}{a^4}+E_r,\qquad
                         0\le E_r<32/M^2.
\]
The tail follows by bounding every other positive product \(hM\pm a\) below by \(hM/2\) and using \(\sigma_2(v)<2v^2\). Thus \(A_1/2\ge1\), whereas for every other signed key \(a\ge2\),
\[
                A_r/2<2/a^2+32/M^2\le1/2+32/81<1 .
\]
The value at signed key one is uniquely maximal. Its Galois stabilizer is therefore trivial, and transitivity gives the asserted degree for every unit key. Large exact algebraic degree does not rule out a compact evaluation circuit or fine approximation.

All identities here are symbolic. No target evaluation is used, and the all-input \(L[1/4,O(1)]\) factorization target remains unacquired.
