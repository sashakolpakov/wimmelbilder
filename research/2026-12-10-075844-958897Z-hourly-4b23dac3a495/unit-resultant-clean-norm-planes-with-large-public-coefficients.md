# Unit-resultant clean norm planes with large public coefficients

An actual clean rank-two chart can have a unit norm for its entire local residue inventory while its defining coefficients depend on the input and have polynomially many bits. The local irreducible register is acquired for every eligible endpoint pair, using a certified rational-function pencil and a finite-field Chebotarev bound with its degree dependence charged. No binary irreducibility register is needed. The bank retains all compatible planted factorizations and supports target-cost factor recovery whenever an off-quartic split exists. Neither such existence nor a useful density is asserted. This construction combines ROOT's unit-resultant proposal with the author's pencil calculation and the parameter reviewer's register and lift audit.

## 1. The unit remainder and the finite-field register

Let \(k\ge9\) be odd, \(d=2k\), \(h=k-2\), and
\[
 P(\xi)=\xi(\xi-1)=Z,\quad w=2\xi-1,\quad
 \ell=1+4Z=w^2,\quad \delta=-1/4,\quad \eta=2^{-d}.
\]
Use a prime \(q\) satisfying
\[
 q\ge64d^2(d!)^2,                                                     \tag{1}
\]
and distinct \(r,t\in\mathbb F_q\setminus\{0,1,-1\}\) with \(rt=N\bmod q\). All constants in the next two sections are in \(\mathbb F_q\). Put
\[
 S_{\rm b}=Z^h+\ell,\qquad
 S_V=S_{\rm b}+Z\ell V(Z),\qquad \deg V\le h-3.                       \tag{2}
\]
These polynomials are monic of degree \(h\), with \(S_V(0)=1\), \(S_V(\delta)=\delta^h\).

Choose a monic quartic
\[
 Q_4(\xi)=a(Z)+w b(Z),\qquad
 a=Z^2+a_1Z+a_0,\quad b=b_0+b_1Z,
\]
subject to
\[
 Q_4(0)=r-1,\quad Q_4(1)=t-1,\quad
 Q_4(1/2)=\kappa:=\frac{\eta-1}{\delta^h}=4^h-\frac1{16}.             \tag{3}
\]
The first two equations fix \(a_0=(r+t-2)/2\), \(b_0=(t-r)/2\); the third fixes \(a_1\). Fix the free \(b_1\) to any nonzero value, for example one. Define
\[
 J_V(\xi)=1+S_V(P(\xi))Q_4(\xi).                                    \tag{4}
\]
It is monic of degree \(d\), with endpoint values \(r,t\) and midpoint \(\eta\). We will acquire \(V\) such that \(J_V\) is irreducible, \(S_V\) is squarefree, and \(S_V(1)S_V(-1)\ne0\).

## 2. A certified Morse pencil for every endpoint pair

Write \(V=R+j\), where \(R(0)=0\). In the variable \(\xi\), (4) is
\[
 J_{R,j}=A_R+jB,\qquad
 A_R=1+Q_4[S_{\rm b}(P)+P\ell(P)R(P)],\quad
 B=Q_4P\ell(P).                                                     \tag{5}
\]
Here \(\deg A_R=d\), \(A_R\) is monic, and \(\deg B=8<d\). They are coprime for every \(R\): at a zero of \(Q_4\), the numerator is one; at \(\xi=0,1,1/2\), it is respectively \(r,t,\eta\). Thus the rational map \(-A_R/B\) has degree \(d\) and gives a geometrically irreducible root cover over \(\overline{\mathbb F}_q(j)\).

A nonempty open set of \(R\)'s makes all finite critical points simple and their critical values distinct. Indeed
\[
 -A_R/B=-\frac{1+Q_4S_{\rm b}(P)}{Q_4P\ell(P)}-R(P).                 \tag{6}
\]
Away from the poles, \(P'=w\ne0\), since \(1/2\) is a pole. The first and second derivatives at a site vary independently with the jets of \(R\). A nonsimple critical point therefore gives two independent conditions with one moving site. At two sites with different \(P\)-values, two critical-point equations and equality of critical values give three independent conditions with two moving sites. Cubics realize the required jets. Constants do not affect those conditions, so \(Z,Z^2,Z^3\) suffice; they are available because \(h-3\ge4\).

The remaining pair is \(\xi,1-\xi\). In (6) their value difference is a nonzero rational multiple of
\[
 \frac{w b(P)}{P\ell(P)Q_4(\xi)Q_4(1-\xi)}.
\]
At nonpoles, equality forces \(b(P)=0\). If both sites were critical, differentiating this difference with respect to \(\xi\) would also force \(b'(P)=0\), impossible because \(b_1\ne0\). Hence reflected sites cannot supply equal critical values. The incidence counts exclude every bad case. These Hermite ranks remain valid in characteristic \(q>d\).

For an exact bounded certificate compute the squarefree part \(B_{\rm sf}=B/\gcd(B,B')\), up to a nonzero scalar, and
\[
 W_R=\frac{A_R'B-A_RB'}{B/B_{\rm sf}},\qquad
 \mathcal V_R(j)=\operatorname{Res}_{\xi}(W_R,A_R+jB).                \tag{7}
\]
If \(m\) is the number of distinct geometric roots of \(B\), then \(\deg W_R=e=d+m-1\le d+7\). At a root of \(B\) of multiplicity \(s\), the numerator has exact multiplicity \(s-1\), since \(A_R\) is a unit and \(q>d\). Thus \(W_R\) has no pole-root zero. Its leading coefficient is nonzero, being proportional before division to \(d-8\). The resultant has degree exactly \(e\) in \(j\); its discriminant is nonzero exactly when the finite critical points and their values have the stated simplicity.

This discriminant is a nonzero polynomial of degree at most \(16d^2\) in the coefficients of \(R\). The resultant has total coefficient degree at most \(d+e\), and its discriminant has degree \(2e-2\). Draw the nonconstant coefficients of \(R\) independently from \(\{0,\ldots,64d^2-1\}\), with zero constant term, until the certificate passes. This grid embeds in \(\mathbb F_q\) by (1). The polynomial grid bound gives acceptance at least \(3/4\). Each actual certificate uses only univariate gcds, resultants and discriminants, with polynomial bit work in \(d,\log q\); the multivariate guard is not expanded.

A passing pencil has geometric root group \(S_d\). Its finite inertia groups are generated by transpositions. The quotient by the subgroup normally generated by them is ramified at most over infinity. It is tame, since \(q>d\) and the root group lies in \(S_d\). Riemann–Hurwitz excludes a nontrivial tame cover of the projective line ramified at only one point. Thus the finite transpositions generate the transitive root group, which is \(S_d\). Repeated poles of \(B\) are allowed; their ramification lies over infinity.

## 3. The charged irreducible-specialization bound

The arithmetic root group is also \(S_d\), as it contains the geometric \(S_d\) and acts in the same degree. The Galois closure has constant field \(\mathbb F_q\), degree \(d!\), and at most \(2d-1\) branch values. Its tameness and Riemann–Hurwitz give \(g\le d\,d!\).

Kosters' twist count and the Weil bound give at least
\[
 \frac{q+1-2g\sqrt q}{d}-(2d-1)                                    \tag{8}
\]
unramified specializations with a degree-\(d\) Frobenius cycle, hence irreducible \(J_{R,j}\). The factor \(1/d\) is the proportion of \(d\)-cycles; the last term removes all branch values. Under (1), (8) is at least \(q/(2d)\). [Kosters, *A short proof of a Chebotarev density theorem for function fields*, version 2, Theorem 1.2 and Corollary 1.3, page 3](https://arxiv.org/pdf/1404.6345v2#page=3)

At most \(h+1\) values of \(j\) make \(S_{R+j}\) nonsquarefree. A repeated root determines a zero of the nonzero polynomial
\[
 (S_{\rm b}+Z\ell R)'Z\ell-(S_{\rm b}+Z\ell R)(Z\ell)',
\]
of degree at most \(h+1\). Coprimality with \(Z\ell\) follows from the fixed values at \(0,\delta\). At most two more values make \(S_{R+j}(1)S_{R+j}(-1)=0\). Deleting these values leaves at least \(q/(4d)\) good specializations under (1). Sample \(j\) uniformly in \(\mathbb F_q\), test all conditions, and retry. The expected trial count is at most \(4d\), with polynomial bit work per trial. This acquires a register for **every** eligible \(r,t\). The exact law is uniform over good \(j\)'s on the held certified pencil, not an asserted uniform law over all irreducible polynomials.

## 4. Integral lifts and large public directions

Choose odd integer lifts \(U_0,V_0\) of \(r,t\), of magnitude \(O(q)\). A monic integer quartic
\[
 \widehat Q_4=\xi^4+c_3\xi^3+c_2\xi^2+c_1\xi+(U_0-1)
\]
has the required endpoints and midpoint if
\[
 c_3+c_2+c_1=V_0-U_0-1=:K,\qquad
 c_3+2c_2+4c_1=2^{2h+3}+7-8U_0=:T.                                 \tag{9}
\]
Choose \(c_1\) matching the acquired quartic modulo \(q\), then set
\[
 c_2=T-K-3c_1,\qquad c_3=2K-T+2c_1.
\]
This realizes the entire quartic modulo \(q\), since (9) has the same one-dimensional solution space there. Its coefficient bits are \(O(h+\log q)\), \(c_3\) is odd, and its exact midpoint is \(4^h-1/16\).

Lift the acquired \(V\) to an integer polynomial \(\widehat V\) of degree at most \(h-3\), and put
\[
 \widehat S=Z^h+\ell+Z\ell\widehat V,\qquad
 S_N=\widehat S+2qN\,Z\ell\,T_N(Z),\qquad \deg T_N\le h-3.            \tag{10}
\]
Here \(T_N\) is any supplied or deterministically chosen **public** polynomial with a charged coefficient-bit bound; it may depend on \(N\). These polynomials remain monic of degree \(h\), with values one at zero and \(\delta^h\) at \(\delta\). Their acquired squarefree reduction modulo \(q\) proves squarefreeness over \(\mathbb Q\). Their values at \(1,-1\) are nonzero modulo \(q\). Monic integer polynomials of constant one have no other possible rational roots, so they have no rational roots.

Use \(S=S_N\) and define
\[
 G_{\rm ref}=1+S(P)\widehat Q_4=A_{\rm ref}+wB_{\rm ref}.             \tag{11}
\]
It is monic integral, with endpoints \(U_0,V_0\), midpoint \(\eta\), and reduction \(J\). Normalize
\[
 E=A_{\rm ref}-A_{\rm ref}(0)S\ell,\qquad
 B_{\rm ref}-B_{\rm ref}(0)S=z_0ZS .
\]
The last identity holds because the antisymmetric part of the quartic is affine in \(Z\). Its slope \(z_0\) is nonzero, since it reduces to \(b_1\ne0\). The original traces \(A_{\rm ref}-B_{\rm ref},2B_{\rm ref}\) are integral. The subtractions use the integers \((U_0+V_0)/2,(V_0-U_0)/2\), preserving that integrality. We have
\[
 E(0)=0,\qquad E(\delta)=\eta,\qquad E\bmod S=1.                      \tag{12}
\]

For every compatible pair of odd integers \(U,V\) with \(UV=N\), put \(u=(U+V)/2,v=(V-U)/2\). Then
\[
 G=(E+uS\ell)+wS(v+z_0Z)
\]
is monic integral, has endpoints \(U,V\), midpoint \(\eta\), and reduction \(J\). Its norm belongs to the rank-two plane
\[
 \begin{split}
 F_{u,H}&=E^2+NS^2\ell-z_0^2S^2\ell Z^2+2uS\ell E+HS^2\ell Z,\\
 H&=4u^2-2z_0v,\qquad
 (4u^2-H)^2=4z_0^2(u^2-N).                                         \tag{13}
 \end{split}
\]
Thus every successful local draw and every permitted perturbation (10) retain the designated factor support. At the reference \(u_0,v_0\), the same formula with \(N\) retained is a public integral center: it differs from the reference norm by \((N-U_0V_0)S^2\ell\), so retains its field reduction modulo \(q\).

The irreducibles \(J(\xi)\) and \(J(1-\xi)\) are distinct because \(r\ne t\). Their product is the pullback of an irreducible degree-\(d\) polynomial in \(Z\). For a root \(\alpha\) of \(J\), a degree-two loss in \(\mathbb F_q(\alpha(\alpha-1))\) would make \(J\) reflection-invariant, contrary to distinctness. Consequently every integral field in the plane with this reduction is irreducible over \(\mathbb Q\). Any monic rational split factor is integral and reduces to \(J\) or its reflection. Its signed integer endpoints are proper factors because their residues avoid \(0,1,-1\). Its midpoint is \(+\eta\): the norm fixes its square, and the odd-prime register excludes the negative sign. No binary register is invoked.

## 5. Total work and the remaining support obligation

For the local algebra \(\mathbb Z[\xi]/S(\xi(\xi-1))\), every actual remainder \(g\) of a global factor has relative norm one, since the entire plane (13) is congruent to one modulo \(S\). Therefore
\[
                         |\operatorname N(g)|=1.                    \tag{14}
\]
The squarefree-order contractor lists every bounded-bit such remainder in
\(\exp(O(d\log(dB)))\operatorname{poly}(\text{written input})\) work, with \(B\) polynomial in the coefficient-bit bounds. It does not charge a numerical power of the coefficients of \(S_N\). [Complete integral norm residues](listing-integral-norm-residues-on-clean-field-planes.md)

Let \(L=\log(2N)\), \(Q=(L(\log(2L))^3)^{1/4}\), and choose odd \(k\) of order \((L/\log(2L))^{1/4}\), with \(d=2k\). Suppose (10) and the field-height cap have polynomially many bits in \(L\). Take primes in
\[
 [Y,2Y],\qquad Y=\max\{L^4,\ 64d^2d^{2d}\},
\]
rounding the endpoint up. Then \(\log Y=O(Q)\); numerical prime enumeration itself costs \(\exp(O(Q))\). For sufficiently large inputs this interval supplies a sufficiently large constant times \(L\) primes. A proper gcd with \(N\) is a verified factor; otherwise discard primes dividing \(N\). At each retained prime enumerate the \(O(q)\) eligible endpoint pairs and run §§1–3, choosing one orientation per unordered pair. Each register has expected polynomial cost in \(d,\log q\). No \(q^{O(d)}\) coefficient enumeration occurs.

Every positive nontrivial factorization \(UV=N\) with \(U\ne V\) fits a register: only prime divisors of
\[
                   N(U-V)(U^2-1)(V^2-1)
\]
can exclude it, and this nonzero integer has \(O(L)\) bits. The usual even-input, primality and perfect-power branches handle the elementary omitted cases. The complete bank, all written charts and their residue lists therefore have total expected cost \(\exp(O(Q))\). Multiplying the charged exponential inventories adds constants in \(O(Q)\). A field-height cutoff covering all plants follows from (10)–(13) and \(|U|,|V|\le N\); its logarithm is polynomial in \(L\).

For a held chart, the endpoint-line contractor uses squarefreeness, unit residues, polynomial-bit linear algebra and the complete residue list. It therefore recovers a factor in the same budget if an off-quartic split exists, including for the large coefficients in (10). The cross-input rarity census in that source assumes an input-independent short chart family; that premise is not asserted here. [Endpoint classification and factor readout](balanced-semiprimes-with-splits-outside-the-planted-quartic.md#recovering-a-proper-factor-on-an-individual-input)

No all-horizontal perturbation of \(E\) is imported: it could destroy (12) and enlarge the residue norm. The endpoint-line readout needs no vertical certificate. The guaranteed useful support remains on the designated factor quartic in (13). Acquiring this bank and its complete unit-residue inventory does not prove a useful off-quartic point, a success probability, or the all-input \(L_N[1/4,O(1)]\) factorization target.

