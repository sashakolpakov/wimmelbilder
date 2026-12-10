# Local norm jets and global completions on rank-two planes

On an integral rank-two norm plane one can expose an exact norm witness on a polynomial modulus with multiplicity \(m\asymp d\), including an arbitrarily chosen polynomial-bit range of nilpotent coefficients. Once one actual integral residue on that primary component is supplied, every global split outside the designated quartic with that residue can be listed in \(\exp(O(Q))\) bit work. With one additional fixed prime register, a verified factor can be recovered from the existence of any off-quartic split without being given that primary residue. Even with a fixed non-symmetric witness on the complementary reduced component, the set of possible local witnesses can already have \(2^L\) members. The sampled field and witness satisfy the local norm identity on the whole modulus. A global factor realizing the selected witness is an additional requirement. The repeated quadratic and the conditional search arose in discussion with ROOT and the independent quadratic reviewer. [Rank-two equations, field law and complete lift](input-dependent-moduli-with-a-fixed-small-norm-in-rank-two-planes.md) · [Earlier integral Hermite norm witnesses](integral-hermite-norm-witnesses-in-totally-real-unit-fields.md)

## Preparing the two components

Let \(N\) be an odd nonsquare composite, \(L=\lceil\log_2(2N)\rceil\), \(Q=(L\log^3(2L))^{1/4}\). Write \(Z=\xi(\xi-1),\ w=2\xi-1,\ l=w^2=1+4Z,\ \delta=-1/4\). Take the native \(d=2k,\ k=3^i\asymp(L/\log(2L))^{1/4}\), \(h=k-2,\ \eta=2^{-d}\). Set
\[
 f=Z^2-4Z-1=Z^2-l,\quad m=2\lfloor d/80\rfloor,\quad h_1=h-2m .
\]
Use the following construction for sufficiently large degrees, with \(m\ge2\). The monic modulus will be \(S=f^m S_1\) with \(\deg S_1=h_1\). At \(p=2\) and at a clean prime \(p=q>5\) use the two local interpolants \(J_p=A_p(Z)+\xi B_p(Z)\) of the cited rank-two source, with precisely its leading blocks of length \(s=2\lfloor d/12\rfloor+4\), finite endpoint slots, and positive signed midpoint at \(q\). Fix the same clean endpoint labels \(u_q,v_q\), put \(e=v_q-u_q\), and set \(\beta_2=Z,\ \beta_q=e(1-Z/2)\). Impose the extra residue
\[
        J_p\equiv 1+\xi\beta_p f^m Z^{h_1}\pmod{f(Z)^{m+1}}.             \tag{1}
\]
This is a unit class even in characteristic two, where \(f\) is itself a square. The additional finite modulus in \(\xi\) has degree \(4(m+1)\). It is coprime to all earlier slots since \(f(0)=-1,\ f(2)=-5,\ 16f(\delta)=1\); at two only \(Z=0\) occurs in the earlier finite slots. Comparing the two free trace coordinates in (1) gives \(A_p\equiv1\bmod f^m\) and
\[
        S_{1,p}=B_p/(\beta_p f^m),\qquad S_{1,p}\equiv Z^{h_1}\pmod f .
\]
Here \(\beta_p\) divides \(B_p\) by the original constraints and is prime to \(f\). The quotients are monic and \(S_{1,p}(0)=1\), since \(m\) is even. At \(q\) they also satisfy \(S_{1,q}(\delta)=\delta^{h_1}\) because \(f(\delta)=\delta^2\).

Draw uniformly in each specified affine class, retaining irreducibility and, at \(q\), squarefreeness of \(S_{1,q}\). With \(b_p=4\) or 6 the old finite degree, the Hayes bound gives irreducibility probability at least \(1/(2d)\) if \(p^{d/2-s-b_p-4(m+1)}\ge2(s+b_p+4(m+1)+3)\). The guard holds eventually even at two. For the second test use translations of \(J_q\) by \(t\xi\beta_q f^{m+1}Zl\); the added term satisfies the leading guard when \(4(m+1)+7\le 2(h-\lfloor d/12\rfloor-1)+1\). These translate \(S_{1,q}\) by \(t fZl\). Its values at the roots of \(fZl\) are nonzero, so the derivative numerator of \(S_{1,q}/(fZl)\), of degree \(h_1+3\) and nonzero leading coefficient for \(q>h_1>4\), excludes at most \(h_1+3\) choices on each orbit. For \(q\ge4d(h_1+3)\) both tests therefore succeed with probability at least \(1/(4d)\). All guards hold for the usual \(q\asymp L^4\) clean bank. [Uniform leading and finite residue classes](https://arxiv.org/pdf/1810.00483#page=8)

Construct the short monic lift \(S_1=Z^{h_1}+lfV\). Choose \(V(0)=-1\) and use centered coefficient CRT for the local quotients \((S_{1,p}-Z^{h_1})/(lf)\), interpreting \(l=1\) at two. Their constant terms are \(-1\). At two the second-leading coefficient of \(S_{1,2}\) vanishes: the top guard makes this coefficient zero in \(B_2/Z\), and \(f^m\) also has zero second-leading coefficient modulo two. Thus both local quotients have degree at most \(h_1-4\). In particular \(S_1\) is monic, squarefree by its clean reduction, has height \(O(q)\) and satisfies \(S_1(0)=1,\ S_1(\delta)=\delta^{h_1}\). The integral CRT works without an index loss since \(\operatorname{Res}(f,S_1)=\operatorname{Res}(f,Z^{h_1})=\pm1\). Consequently \(S(0)=1,\ S(\delta)=\delta^h\) and reduction modulo \(S\) is the direct product of reduction modulo \(f^m\) and modulo \(S_1\), over the integers. The same follows after substituting \(Z=\xi(\xi-1)\) by substituting in the Bézout identity.

Let \(a_1\) be the short coefficient CRT lift of \(A_p\bmod S_{1,p}\) in degree \(<h_1\). It is a unit modulo \(S_1\) over \(\mathbb Q\), since a common factor modulo \(q\) would divide the two trace coordinates of \(J_q\). For a construction that exposes non-symmetric reduced witnesses, take
\[
 t=2q Z^j,\qquad 2\le j,\quad 2j+1<h_1,\qquad
 a_{\rm red}=a_1(1-lt^2)\bmod S_1 .
\]
One may instead take \(a_{\rm red}=a_1\) for the symmetric case. Use integral CRT to form the degree-\(<h\) representative \(a\equiv1\bmod f^m,\ a\equiv a_{\rm red}\bmod S_1\). It coincides locally with \(A_p\bmod S_p\), where \(S_p=f^m S_{1,p}\), since \(2q\mid t\) coefficientwise. The small norm follows from multiplicativity **before** reducing coefficients:
\[
  1\le |\operatorname{Res}(S_1,a_{\rm red})|^2
       =|\operatorname{Res}(S_1,a_1)\operatorname{Res}(S_1,1-lt^2)|^2
       \le \exp(O(d\log(2dq))).
\]
The extra factor is one modulo \(q\) at the level of its resultant and both Sylvester bounds use only short inputs. All CRT lifts, although potentially longer in coefficient height, have polynomial bit length by integer polynomial arithmetic and the unit resultant.

## The actual field and witness

Apply the general clean rank-two formulas to these \(S,a\). In this application use the full linear coefficient correction in the reference. Namely let \(c_1\) be the coefficientwise CRT of the *linear* coefficients of the local quadratics \((A_p-a)/S_p\), and set
\[
 E=a+S(Z^2+cZ-a(0)),\quad
 c=4(a(\delta)/\delta^h+\delta^2-a(0)-\eta/\delta^h),\quad
 z_0\equiv c+2(U_0+V_0)-c_1\pmod{2q},\quad |z_0|\le q .
\]
Here \(U_0,V_0\) are odd integer lifts of the clean endpoint labels. The local trace-quotient check depends only on the evaluations of \(S\) and its reductions. It still gives the monic integral plant \(G=E+uSl+wS(v+z_0Z)\) for each compatible factorization \(U V=N\), \(u=(U+V)/2,\ v=(V-U)/2\). Its norm belongs to the plane
\[
 X_u=E+uSl,\quad
 F=X_u^2-S^2l D,\qquad
 D=(u^2-N)+(4u^2-H)Z+z_0^2Z^2 .                                     \tag{2}
\]
Every such \(F\) reduces to \(a^2\) in \(\mathbb Z[Z]/S\) whenever its coefficients are integral. In the same sufficiently large polynomial-bit box, the saturated rank-two sampler returns a uniform integral field with the required binary and clean reductions in expected polynomial work. This sampler needs no squarefreeness of \(S\). Binary irreducibility and proper divisor readout still follow from the two irreducible factors at each prime. The usual polynomial-size bank covers every nontrivial factorization of the original \(N\). [General coefficient correction, public center and coverage](clean-rank-two-planes-for-fixed-critical-norm-fields.md#two-independent-field-directions)

To construct the second output, over the primary component choose
\[
 V=2q w f P,\qquad
 \gamma_f=(1+V)\sum_{i=0}^{m-1}V^i\pmod{f^m},\qquad
 P=\sum_{i=0}^{m-2}(u_i+v_i Z)f^i .
\]
Here \(u_i,v_i\) range independently over a written finite integer box, or can be supplied. Reflection takes \(V\) to \(-V\), and \(V^m=0\), so the relative norm is exactly one. The orientation modulo \(2q\) is the prescribed one. This map is injective on the \(2(m-1)\) integer parameters: over \(\mathbb Q\) the inverse is \((\gamma_f-1)/(\gamma_f+1)=V\), and \(w\) is a unit since \(l\) is prime to \(f\). Thus independent uniform parameter draws are uniform over their image. Truncating the same parameters gives compatible witnesses at lower orders.

In the reduced component one option is \(\gamma_1=a_{\rm red}\). In the modified construction an explicit second option is \(\gamma_1=a_1(1+wt)^2\). Its norm is also \(a_{\rm red}^2\), and both choices have the same finite orientations. Its antisymmetric part \(2a_1t\) is a unit over \(\mathbb Q[Z]/S_1\). In fact the four first-order columns for this second option span \(a_1\{1,lt^2,t,Zt\}\), which are independent by their degrees below \(h_1\). Integral CRT joins \(\gamma_f,\gamma_1\) into one actual integral witness \(\gamma\bmod S(\xi(\xi-1))\) for (2). The field and the chosen component values can be drawn independently conditional on the chart, since the norm of every resulting \(\gamma\) equals the reduction of every resulting \(F\). Uniform sampling in the parameter box, CRT and truncated multiplication all use polynomial bit work in the written parameters. One coordinate ranging from 0 through \(2^L-1\) gives \(2^L\) distinct polynomial-bit witnesses even with the non-symmetric reduced value fixed. Giving the zero parameter vector and the symmetric reduced choice positive probability retains the original planted field–witness pairs in the support.

## Completing a supplied primary residue

Given an integral primary residue \(g_f\bmod f(\xi(\xi-1))^m\), first test its relative norm is one. It may be given directly and need not come from the displayed parameter box. Independently list all possible reduced global-factor residues modulo \(T_1=S_1(\xi(\xi-1))\), a monic squarefree polynomial of degree \(2h_1\). Their relative norm is \(a_{\rm red}^2\) and their absolute norm has the small bound above. With field height \(H_F\), a monic global factor has height at most \(4^d\sqrt{(d+1)H_F}\). Monic reduction to degree \(<2h_1\) uses at most \(d-2h_1+1\) cancellations, each growing the one-norm by at most \(1+2^{h_1}\|S_1\|_1\). This gives a polynomial-bit coefficient cap. Apply the squarefree norm listing theorem, test the prescribed relative norm and glue each retained residue to the held \(g_f\) by integral CRT. Orientation tests may be omitted until the full lift. For any written polynomial-bit input the total work is \(\exp(O(Q))\). [Squarefree norm listing algorithm](listing-integral-norm-residues-on-clean-field-planes.md#a-listing-theorem-for-squarefree-monic-quotients)

For each glued residue use the linear system and full identity (2) of the preceding completion theorem, now in \(R=\mathbb Q[Z]/S\). The quotient may have nilpotents. The symmetric residue \(a\) and \(l\) are units, and \(S\) has no rational root since \(S(0)=1\) and \(4^h S(\delta)=(-1)^h\). Thus for any nonzero antisymmetric column \(b\) the two columns \(b,Zb\) are independent. In rank at most two, writing the symmetric column and \(a\) as affine-linear multiples of \(b\) makes \(b\) a unit because \(a\) is one. The same degree-two polynomial identity and rational linear-fractional substitution then force the designated quartic. For \(b=0\), a square root of one in each local Artin factor is literally \(+1\) or \(-1\): one of its two linear factors is a unit since the residue characteristic is zero. A common sign forces the quartic by the lift modulo \(S^2\); mixed signs give independent columns and the finite completion. The rank-three and rank-four arguments are ordinary rational linear algebra followed by the endpoint conic and the full quadratic coefficient test. Exact integer checks yield all off-quartic splits with the supplied primary residue; including its reflection allows either orientation. [Normalized lift and all rank cases](input-dependent-moduli-with-a-fixed-small-norm-in-rank-two-planes.md#complete-search-outside-the-quartic-on-the-held-input)

There is a useful exclusion even before solving that system. If a proposed residue is symmetric and equals one common sign times \(a\) modulo a divisor \(S'\mid S\) with \(2\deg S'>k\), write an actual factor as \(A+wB\). Then \(B=0\bmod S'\) and \(A=\pm X_u\bmod S'\). Equation (2) forces \(A^2=X_u^2\bmod (S')^2\); the opposite factor is a unit modulo \(S'\), giving literal equality \(A=\pm X_u\) by degree. Hence \(D=(B/S)^2\) and \((4u^2-H)^2=4z_0^2(u^2-N)\). In particular a symmetric designated value on all of \(S_1\) forces this quartic regardless of the primary jet, since \(2h_1>k\). The explicit non-symmetric reduced choice above exhibits large local ambiguity even after this exclusion. For a held input an exhaustive search over all primary jets would still have to account for their number. For a fixed, input-independent primary residue of polynomial bit length, the common endpoint-line count applies to the polynomial-size register setup just as in the squarefree case, giving off-quartic support probability at most \(X^{-1/2+o(1)}\) on uniform balanced semiprimes in \([X,2X]\). [Fixed-register endpoint count](input-dependent-moduli-with-a-fixed-small-norm-in-rank-two-planes.md)

## Recovering endpoints from the reduced component alone

One additional local choice removes the need for a primary residue in the **factor readout**. For the native bank take \(q>7\). Over \(\mathbb F_7\) draw a monic irreducible polynomial of degree \(g=h_1\) satisfying \(S_{1,7}(0)=1,\ S_{1,7}(\delta)=\delta^g,\ S_{1,7}\equiv Z^g\bmod f\). The modulus \(Zlf\) has degree four and these values give a unit class. The same prime count with leading-block length zero gives acceptance at least \(1/(2g)\) for sufficiently large \(g\). Add \((S_{1,7}-Z^g)/(lf)\) to the coefficient CRT for \(V\). It has the same constant \(-1\) and degree bound. The integer \(S_1\) still has height \(O(q)\) and is now irreducible over \(\mathbb Q\). One may use the same register at seven throughout the bank.

Set \(n_0=k-g=2m+2\) and require \(g>4n_0\), as holds in the stated native regime. In the field \(K_1=\mathbb Q[Z]/S_1\), write an enumerated reduced residue as \(a'+wb'\), and \(e'=E\bmod S_1\). Its relative norm is \((e')^2\ne0\). The case \(b'=0\) forces the quartic by the preceding degree test. Fix \(b'\ne0\), so it is a unit. Take polynomial representatives \(a',b'\) of degree \(<g\). Choose \(A_*\) monic of degree \(k\) with remainder \(a'\) and value \(\eta\) at \(\delta\), and \(B_*\) of degree at most \(k-1\) with remainder \(b'\). For example add \(S_1(Z^{n_0}+c_*)\) to \(a'\) and choose \(c_*\) by its midpoint. Every candidate factor is
\[
 A_*+S_1lX+w(B_*+S_1Y),\qquad \deg X\le n_0-2,\quad \deg Y\le n_0-1 .
\]
Equating its norm with (2) modulo \(S_1^2\) gives an affine rational linear system in \(X,Y,u\):
\[
 a'X-b'Y=e'f^m u -
       \frac{A_*^2-l B_*^2-E^2}{2 S_1 l}\pmod {S_1}.
 \tag{3}
\]
In the quotient on the right one divides by \(S_1\) as polynomials and by the unit \(2l\) in \(K_1\). All data in (3) are independent of the integer product after the finite registers are fixed. Discard an inconsistent system. If its kernel has dimension at most one, the endpoints lie on a computable affine point or line. This also holds if every kernel element has \(u=0\), regardless of dimension. Indeed every nonzero such element has \(X\ne0\); take one and divide its two polynomials by their common divisor, a unit modulo \(S_1\), to get a coprime pair \(X_1,Y_1\). For every other kernel vector \(Y X_1-X Y_1=0\) modulo \(S_1\), hence identically by degree. Therefore its pair \((X,Y)\) is a polynomial multiple of \((X_1,Y_1)\). The change in the two actual endpoints depends only on the value of that multiplier at zero.

In the remaining case take a nonzero kernel element with \(u=0\), yielding the same coprime pair, and one with \(u=1\), yielding \(X_2,Y_2\). Put \(C=Y_1X_2-X_1Y_2,\ U_1=f^mY_1,\ V_1=f^m X_1\). Equation (3) for these differences gives \(b'C=e' f^m X_1\) in \(K_1\), whence \(C\) is a unit and
\[
 a'+wb'=e'(U_1+wV_1)/C,\qquad
               U_1^2-l V_1^2=C^2 .
\]
The second identity follows in \(K_1\) by taking the norm. Both sides have degree at most \(4n_0-6<g\), so it is a polynomial identity. Multiply any proposed global factor by \(U_1-wV_1\) and write the result as \(A'+wB'\). Its norm is \(C^2F\), its reduction modulo \(S_1\) is \(Ce'\), and \(B'\equiv0\bmod S_1\). Thus \((A')^2\equiv C^2 X_u^2\bmod S_1^2\). Since \(Ce'\) is a unit and the two sides agree with the same sign modulo \(S_1\), \(A'\equiv CX_u\bmod S_1^2\). Their degrees are at most \(k+2n_0-3<2g\), giving literal equality. Substitution into the norm gives \(D=(B'/(CS))^2\), forcing the quartic. This case contributes no off-quartic endpoints.

It follows that the complete reduced list gives \(\exp(O(Q))\) points or lines in the two signed endpoints. Intersect each with \(UV=N\) by a quadratic equation and test exact divisibility and properness. If an off-quartic split exists, the procedure returns a verified factor within the same bound, without a jet oracle. An endpoint candidate can verify a divisor even without a lift to a field. Counting the lines across the small local registers, as above, gives the same \(X^{-1/2+o(1)}\) upper bound on balanced-semiprime support even when all primary jets are allowed. Listing the actual fields conditional on a specified primary residue remains the earlier, separate operation.

## Squarefree reduced components suffice

The extra register at seven can be omitted with the same \(g>4n_0\) guard. Work in the product of fields \(K_1=\mathbb Q[Z]/S_1\). The pair \((a',b')\) generates the unit ideal since \((a')^2-l(b')^2=(e')^2\) is a unit. Thus on **each** component the kernel of the homogeneous row \((a',-b')\) is one-dimensional. Any two polynomial pairs of kernel vectors with \(u=0\) have zero cross determinant modulo \(S_1\), and hence identically because its degree is below \(g\). The coprime-pair parametrization of all such directions follows in \(\mathbb Q[Z]\) even if one of the two coordinates is identically zero. This proves the previous line assertion in the all-\(u=0\) case.

In the mixed case, let a nonzero \(u=0\) vector have pair \(D_0(X_1,Y_1)\), with \(X_1,Y_1\) coprime and \(t_0=\deg D_0\le n_0-1\). Drop only the factors dividing \(D_0\), putting \(S'=S_1/\gcd(S_1,D_0)\) and \(d'=g-\deg S'\le t_0\). Modulo \(S'\) both pairs are unimodular, so \((a',b')=\lambda(Y_1,X_1)\) for a unit \(\lambda\). This follows directly from Bézout for \(X_1,Y_1\) and \(a'X_1=b'Y_1\). For the vector with \(u=1\), define \(C,U_1,V_1\) as before. Now \(\lambda C=e'f^m\) is a unit modulo \(S'\), giving the same norm identity there. The degrees of \(C,U_1,V_1\) are at most \(2n_0-3-t_0,2n_0-3-t_0,2n_0-4-t_0\), respectively, with the usual interpretation for a zero polynomial. Thus the squared identity has degree at most \(4n_0-6-2t_0<g-d'\), and the final symmetric lift has degree at most \(k+2n_0-3-t_0<2(g-d')\). Both are again identities of polynomials. This forces the quartic using the original whole \(S\) in (2), and proves the reduced-only factor readout and count for the original two-prime setup. ROOT proposed removing the irreducibility register, and the abundance reviewer observed that the degree saved by the common divisor retains the previous guard.

## Listing the fields from reduced data alone

In fact one can return **all the off-quartic fields** in the height box in \(\exp(O(Q))\) work, over the squarefree \(S_1\) just considered. This avoids enumerating primary jets even after two endpoints have been found. Use the same reduced lists and discard the cases already proved to force the quartic. In a zero-dimensional affine solution of (3) the proposed factor is explicit. There are two further cases.

First suppose the kernel has a nonzero pair with \(u=0\) and every kernel vector has \(u=0\). Write the common coprime pair as \(c,d_1\). All variations in the full symmetric and antisymmetric polynomials are \(S_1(lc,d_1)P\) for a polynomial \(P\). Thus the coordinate \(u\) and the polynomial \(B'=lcB-d_1A\) can be computed from any one affine solution. Put \(J=lc^2-d_1^2\ne0\) since \(l\) is nonsquare in \(\mathbb Q(Z)\). The norm identity implies
\[
   (cA-d_1B)^2=R_0+H R_1,\qquad
   R_0=((B')^2+J F_{u,0})/l,\qquad R_1=J S^2 Z .                      \tag{4}
\]
Indeed \(l(cA-d_1B)^2-(lcB-d_1A)^2=J(A^2-lB^2)\). The numerator defining \(R_0\) vanishes at \(\delta\) because \(A(\delta)=\eta,\ F_{u,0}(\delta)=\eta^2\). These are polynomial identities, with \(R_1\ne0\).

When \(R_0,R_1\) are linearly independent, divide both by their monic gcd \(D_0\), obtaining relatively prime \(P_0,P_1\). The Wronskian \(W=P_0'P_1-P_0P_1'\) is nonzero in characteristic zero. Include the possible value of \(H\) at which \(P_0+H P_1\) drops below its generic degree, and the rational roots of the resultant in \(Z\) of \(P_0+H P_1\) with \(D_0 W\). The latter is a nonzero polynomial in \(H\): no root of the fixed nonzero \(D_0 W\) kills both \(P_0,P_1\). If \(D_0 W\) is constant, it contributes no candidates. For every unlisted \(H\) the residual polynomial has positive degree and a simple root outside \(D_0\), since a repeated root would kill \(W\). The right side of (4) then cannot be a square. This procedure lists at most \(O(d)\) rational values.

If \(R_0,R_1\) are dependent and \(J(0)\ne0\), every nonzero combination has a simple zero at \(Z=0\), so keep only the \(H\) giving the zero combination. If \(J(0)=0\), coprimality implies \(c(0)=\pm d_1(0)\ne0\). For a true factor \((cA-d_1B)(0)\) is then a nonzero multiple of one of its endpoints, whose product is \(N\); yet the right side of (4) vanishes at zero for every \(H\). This dependent case contributes none.

Finally suppose the affine solution is a line with varying \(u\), parametrized by \(t\); the higher-dimensional mixed case was already excluded. If its endpoint projection varies, intersect it with the irreducible conic \(UV=N\), which gives at most two \(t\)'s. Otherwise both endpoints of the nonzero polynomial direction \(\dot G\) vanish, so \(Z=\xi(\xi-1)\) divides \(\dot G\). In particular its norm, the quadratic coefficient of \(\operatorname{Norm}(G_t)\), is nonzero and divisible by \(Z^2\). But the horizontal coordinate \(u(t)\) is affine in \(t\), and the vertical direction \(S^2lZ\) has order exactly one at zero. Projecting \(\operatorname{Norm}(G_t)-F_{u(t),0}\) modulo the one-dimensional rational span of \(S^2lZ\) leaves at least one nonzero quadratic coefficient. Solve a nonzero scalar quadratic from this projection, and for each surviving \(t\) compute the norm and test membership in the plane.

For fixed \(u,H\) retained from (4), factor the actual candidate \(F(\xi(\xi-1))\) over \(\mathbb Q\). Across both cases test the reductions, heights, excluded quartic and reduced residue by exact arithmetic, then remove duplicates. All polynomials used for candidate extraction have degree \(O(d)\) and polynomial bit length. Rational univariate factorization, resultants and the final identity tests cost polynomial work per reduced candidate. This proves the full-field bound. If a primary residue was also supplied, its occurrence in an oriented global factor can now be checked directly on the outputs. An exponentially large family of legitimate local certificates and a complete search of the global off-quartic fields therefore have different enumeration costs on the very same plane.
