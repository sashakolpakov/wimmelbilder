# Complete square-parameter searches on reciprocal padding lines

A numerical padding interval can be searched without testing every parameter. Starting from one acquired monic reciprocal field, this note constructs a certified affine line of monic reciprocal fields. It then lists every parameter in a supplied interval for which the distinguished field unit is a global square. The work is \(J_{\max}^{1/2^k}\exp(O(k))\) times polynomial written overhead, after expected-polynomial selection of a certified line. At the small-degree parameters and \(J_{\max}\le m\), this is within the quarter bound. The line is genuinely acquired, but existence or sufficient probability of a useful point on it is not asserted.

The construction combines the [reciprocal radix source](reciprocal-radix-fields-and-global-square-factor-tests.md) with the [complete unequal-box curve contractor](semiprime-recovery-2026-12-01/unequal-box-plane-curve-listing-2026-12-05.md). The latter charges numerical degree and written coefficient length and lists all bounded rational projective points, so it also lists the affine integer points used here. The line certificate and its independent squareclass proof were developed jointly with ROOT and the independent source auditor. No arithmetic experiments are used.

## 1. The actual expanding line

Retain the monic branch of the reciprocal source. Thus \(k\ge2\), \(A=m^2+1\), \(N\le A^k\), and
\[
 F_0(X)=X^kP_0(X+X^{-1}),\quad
 P_0\in\mathbb Z[T]\text{ monic of degree }k,\quad
 F_0(m)=\kappa_0N,\quad 0<\kappa_0<2m.
\]
The reduction \(F_0\bmod2=h\) is irreducible of degree \(2k\), and the source gives \(\|P_0\|_\infty\le4A\). Any factor already found while constructing this input may be returned.

Use the same centered rational-radix recurrence to compute \(S\in\mathbb Z[T]\), \(\deg S\le k-1\), with
\[
 N=\sum_{i=0}^{k-1}s_iA^i m^{k-1-i},\qquad
 \|S\|_\infty\le2A.                                      \tag{1}
\]
Set \(u=A/m\). For an integer polynomial \(H\), \(\deg H\le k-2\), define
\[
 B(T)=2S(T)+2(mT-A)H(T),\qquad
 P_J(T)=P_0(T)+JB(T),
\]
\[
                     F_J(X)=X^kP_J(X+X^{-1}).             \tag{2}
\]
These are actual integer polynomials. For every integer \(J\),
\[
 \deg B\le k-1,\quad B(u)=b_0:=2N/m^{k-1}\ne0,\qquad
 F_J(m)=(\kappa_0+2mJ)N.                                 \tag{3}
\]
All \(F_J\) remain monic, reciprocal and irreducible modulo two. In particular they are irreducible over \(\mathbb Q\), and \(P_J\) is irreducible of degree \(k\). The base field changes with \(J\); this does not transfer any previously acquired ideal or unit relation across fields.

The term \(2S\) is essential to the expanding-value contract. A line using only \(2(mT-A)H\) would retain the fixed value \(\kappa_0N\).

## 2. A certified short slope is acquired

For each \(t\in\{-2,2\}\), put
\[
 E_t(T)=B(t)P_0(T)-P_0(t)B(T),\qquad
 \Gamma_t(H)=B(t)\operatorname{Disc}_T(E_t).
\]
We require
\[
                         \Gamma_{-2}(H)\Gamma_2(H)\ne0.  \tag{4}
\]
The test is an exact determinant/discriminant calculation of polynomial bit cost. It certifies that
\[
 J_t=-P_0(t)/B(t),\qquad P_{J_t}=E_t/B(t)
\]
is squarefree and has \(t\) as a simple root. The value \(P_0(t)\) is nonzero because \(P_0\) is irreducible of degree at least two.

Here is a proof that the test has actual short witnesses on the required affine slice. Fix one \(t\). Choose a rational \(c\) avoiding
\[
                 0,\qquad -(t-u)^{k-1},\qquad P_0(u)/(u-t).
\]
Since \(u=m+m^{-1}>2\), all displayed expressions are defined. The monic polynomial
\[
                    C(T)=(T-t)((T-u)^{k-1}+c)             \tag{5}
\]
is squarefree, vanishes at \(t\), and has \(C(u)\ne P_0(u)\). Define
\[
 \widehat B(T)=b_0\,\frac{P_0(T)-C(T)}{P_0(u)-C(u)}.
\]
It has degree at most \(k-1\), value \(b_0\) at \(u\), and nonzero value at \(t\); its exceptional fiber is exactly \(C\). Every rational polynomial of degree at most \(k-1\) with value \(b_0\) at \(u\) lies on the affine slice in (2), with rational \(H\). Thus \(\Gamma_t\) is not the zero polynomial in the coefficients of \(H\). The two nonzero polynomials have nonzero product.

The degree of \(\Gamma_t\) in those coefficients is at most \(2k-1\): the coefficients of \(E_t\) are affine in \(H\), and the degree-\(k\) discriminant has coefficient degree \(2k-2\). Consequently
\[
                  \deg_H(\Gamma_{-2}\Gamma_2)\le4k-2.    \tag{6}
\]
Drawing the \(k-1\) coefficients of \(H\) independently and uniformly from
\(\{0,\ldots,8k-4\}\), and rejecting exactly the failures of (4), succeeds with probability greater than one half by the elementary polynomial grid bound. This gives expected-polynomial bit work and an exact uniform-grid conditional law. Alternatively, the complete grid \(\{0,\ldots,4k-2\}^{k-1}\) contains a witness and can be searched deterministically in \(\exp(O(k\log k))\) work.

The acquired random slope satisfies
\[
 \|B\|_\infty\le40kA,\qquad
 \max_{0\le J\le J_{\max}}\|P_J\|_\infty
          \le C_*:=64kA(J_{\max}+1).                     \tag{7}
\]
These coarse integer bounds follow directly from (1) and the bounded coefficients of \(H\). They include the particular expanding term \(2S\). For \(J_{\max}\le m\), the field polynomials have height \(O(km^3 2^k)\), not the \(m^2\) bound of the fixed base field.

## 3. The certificate gives every independent sign change

Work first over \(\mathbb C(J)\), and let \(\theta_1,\ldots,\theta_k\) be the roots of \(P_J\). Since \(P_0\) is irreducible over \(\mathbb Q\), \(\deg B<k\), and \(B\ne0\), the polynomials \(P_0,B\) are coprime even over \(\mathbb C\). Their linear pencil \(P_0(T)+JB(T)\) is irreducible over \(\mathbb C(J)\): as a polynomial linear in \(J\), it is primitive and irreducible over \(\mathbb C(T)\), and Gauss's lemma applies in both polynomial rings. Hence the root action in its splitting field is transitive.

Fix \(t=-2\) or \(2\). At \(J_t\), the certificate gives \(k\) distinct roots. Writing \(z=J-J_t\), they lift to power series in \(\mathbb C[[z]]\). Exactly one root has constant term \(t\); its linear coefficient is
\[
                         -B(t)/P_{J_t}'(t)\ne0.
\]
Thus at the resulting valuation of the splitting field, exactly one of the elements \(\theta_i-t\) has valuation one, and all the others have valuation zero. Transitivity gives such a valuation with each prescribed index in that position. Any nonempty product of distinct \(\theta_i-t\) therefore has odd valuation somewhere and is not a square.

Their \(k\) squareclasses in the splitting field are independent. Adjoining
\[
                         \beta_i^2=\theta_i-t
\]
accordingly has degree \(2^k\), and every separate sign change of a \(\beta_i\) is an automorphism. This is the elementary multiquadratic degree criterion; it needs no assumption that the root permutation group is the full symmetric group.

The signed sums
\[
                      y_{\varepsilon}=\sum_{i=1}^k
                              \varepsilon_i\beta_i,\qquad
                      \varepsilon_i\in\{-1,1\},
\]
are pairwise distinct. If two were equal, applying a single sign change at an index where they differ and subtracting would give a nonzero multiple of \(\beta_i\) equal to zero. Independent sign changes also act transitively on these \(D=2^k\) sums. Their polynomial
\[
                    R_t(J,Y)=\prod_{\varepsilon}
                                  (Y-y_{\varepsilon})   \tag{8}
\]
is therefore absolutely irreducible, monic of \(Y\)-degree \(D\). The simple-fiber guards are what provide this actual irreducibility; irreducibility of the original pencil alone would not suffice.

## 4. The resolvent is constructed without a splitting field

All coefficients of (8) can be computed in \(\exp(O(k))\) times polynomial written work. Put
\[
 a_j(J)=\sum_{i=1}^k(\theta_i-t)^j.
\]
Newton sums of the supplied monic \(P_J\), followed by a binomial shift, give \(a_j\in\mathbb Z[J]\), with \(J\)-degree at most \(j\). The formal identity
\[
 \frac1D\sum_{\varepsilon}\exp(z y_{\varepsilon})
 =\prod_{i=1}^k\cosh(\beta_i z)
 =\exp\left(\sum_{j\ge1}\ell_j a_j(J)z^{2j}\right),\qquad
 \log\cosh z=\sum_{j\ge1}\ell_jz^{2j},                   \tag{9}
\]
provides the signed-sum power sums through order \(D\) by ordinary rational power-series operations. More precisely, multiply the coefficient of \(z^r\) on the right by \(D\,r!\). Newton identities then give every coefficient of the monic polynomial (8).

This is a finite dense calculation through degree \(D\), not a traversal of the roots or of a factorial-size splitting field. Rational factorial and series denominators have polynomial bit length in \(D\); polynomial multiplication in \(J\), rational arithmetic, and the Newton identities all have polynomial cost in \(D\) and the input lengths. The coefficients ultimately lie in \(\mathbb Z[J]\): the calculation is rational and polynomial in \(J\), while the signed sums are integral over \(\mathbb Z[J]\), which is integrally closed.

The power sum of order \(r\) has \(J\)-degree at most \(\lfloor r/2\rfloor\), and Newton identities preserve that estimate. Therefore
\[
 \deg_J [Y^{D-r}]R_t\le\lfloor r/2\rfloor,\qquad
                  \deg R_t=D,\quad\deg_YR_t=D.          \tag{10}
\]
The coefficient bit bound is also explicit. On \(|J|=1\), the coefficients of \(P_J\) are bounded by \(4A+40kA\). Cauchy's root bound gives \(|\theta_i|\le1+44kA\), hence
\(|y_\varepsilon|\le k\sqrt{44kA+3}\). Elementary symmetric bounds for (8), followed by Cauchy's coefficient bound in \(J\), show that its integer coefficients have
\[
                          O(D(\log(k+1)+\log(A+1)))       \tag{11}
\]
bits. Its full dense description has size polynomial in \(D,k,\log(A+1)\). The same estimates bound all intermediate formal computations by \(\exp(O(k))\operatorname{poly}\) work, including divisions in Newton's identities.

## 5. Coverage of every square parameter

Fix an integer \(0\le J\le J_{\max}\), and let \(\alpha_J\) be a root of \(F_J\). The fixed field is \(E_J=\mathbb Q(\theta_J)\), \(\theta_J=\alpha_J+\alpha_J^{-1}\). The reciprocal source proves
\[
 \alpha_J\text{ square in }\mathbb Q(\alpha_J)
 \quad\Longleftrightarrow\quad
 \theta_J+2\text{ square in }E_J
 \ \text{or}\ \theta_J-2\text{ square in }E_J.             \tag{12}
\]
If \(\beta^2=\theta_J-t\) in \(E_J\), then \(\beta\) is integral, generates \(E_J\), and its trace is an integer equal to one of the signed sums in (8). By (7) and Cauchy's bound,
\[
                 |\operatorname{Tr}_{E_J/\mathbb Q}\beta|
                    \le k\sqrt{C_*+3}\le Y_*:=k(C_*+3).  \tag{13}
\]
Thus every square parameter occurs in the projection of the integer points of one of the two explicitly acquired curves
\[
 R_{-2}(J,Y)=0\quad\text{or}\quad R_2(J,Y)=0,\qquad
               0\le J\le J_{\max},\quad |Y|\le Y_*.
\]
The converse is not presumed. A specialized trace can be integral without supplying the desired field square. After listing, deduplicate the parameters and test each by factoring \(F_J(Z^2)\) over \(\mathbb Q\), exactly as in the reciprocal source. Keep exactly the reducible cases, with their polynomial square witnesses. This verifies the original field condition and removes all spurious trace points. Collisions or singular specializations of the resolvent are included by the complete curve algorithm; no generic-specialization exception is discarded.

## 6. The complete listing invoice

Homogenize \(R_t\) to total degree \(D\). It is irreducible, and its \(Y^D\) coefficient is one. In the projective box
\[
                  (B_1,B_2,B_3)
                 =(\max(2,J_{\max}),\,Y_*,\,1),
\]
the unequal-box listing scale is
\[
 \left(\frac{(B_1B_2)^D}
                {\max_{\text{occurring }J^iY^jZ^\ell}
                                  B_1^iB_2^j}\right)^{1/D^2}
                              \le B_1^{1/D}.            \tag{14}
\]
The inequality uses the actual monomial \(Y^D\). The theorem lists primitive projective representatives; retain directions with \(|Z|=1\), normalize their simultaneous sign so that \(Z=1\), and apply the original signed box. The affine unequal-box theorem gives the same bound. In both versions numerical degree, dense coefficient length, and binary height lengths have polynomial overhead. The complete output is charged; singular points are included.

Combining (7), (10)–(14), the two lists, deduplication and exact field-square tests gives expected bit work
\[
        \max(2,J_{\max})^{1/2^k}\,
        \exp(O(k))\operatorname{poly}
             (\log N,\log m,\log(J_{\max}+1)).            \tag{15}
\]
The expectation includes the exact conditional-grid slope selection and any Las Vegas routines used by the cited complete listing contractor. There is no numerical \(J_{\max}\) scan. Deterministic slope selection by the smaller complete grid replaces the \(\exp(O(k))\) factor by \(\exp(O(k\log k))\).

For \(k\asymp(\log N/\log\log N)^{1/4}\), \(\log m=(\log N)/(2k)+O(1)\), and \(J_{\max}\le m\), both invoices lie within \(L_N[1/4,O(1)]\). Applying the construction to every binary target in the earlier finite bank multiplies the work only by \(2^k\). This acquires a complete search of the written certified lines, not merely pointwise access to their square predicates.

## 7. Verified factor readout and the remaining existence issue

If \(m=s^2\), each listed square gives
\[
 G(Z)G(-Z)=F_J(Z^2),\qquad
              G(s)G(-s)=(\kappa_0+2mJ)N.
\]
The reciprocal-source height guard remains applicable. A uniform sufficient check for the entire parameter interval is
\[
 (2k+1)\bigl(2^{k+1}C_*\bigr)^2(s+1)^{8k}<N^4.          \tag{16}
\]
This is an exact integer comparison. It holds for all sufficiently large inputs at the preceding small-degree scale with \(J_{\max}\le m\). Under it both factors have absolute value less than \(N\), and \(\gcd(G(s),N)\) is proper. No assumption that the padding multiplier is coprime to \(N\), and no private saved-root law, is required for this implication.

The algorithm may return an empty complete list. The slope certificate proves only the independence needed to price that list; it does not prove that a square parameter occurs or occurs with useful probability under the exact conditional-grid source. The sparse-support bound for the earlier two-multiplier bank cannot simply be transferred to these longer lines, and the larger padding range cannot itself be treated as a proof of nonempty support. Establishing such support, or constructing a different factor-bearing line with a paid existence guarantee, remains the all-input task.

