# Ramified midpoints for complete residue search on squarefree inputs

Let \(N>1\) be odd, squarefree and composite. For any \(A=N^e\), \(e\ge1\), there is a bank of rank-two planes of monic integer polynomials with a complete inventory of bounded relative-norm-\(A^2\) residues on **every** chart. Every nontrivial positive factorization of \(N\) occurs on a designated quartic in some chart. The inventory also lists every field outside that quartic in a given coefficient box whose quadratic pullback splits over \(\mathbb Q\), with its actual factors. Every such split gives a verified proper divisor of \(N\). For native degrees and polynomial-bit input heights the whole bank takes expected \(\exp(O((L\log^3(2L))^{1/4}))\) bit work, \(L=\lceil\log_2(2N)\rceil\).

The signed value of a planted factor at the midpoint is \(A+N\). This choice permits total ramification at every prime of the squarefree input: a unit midpoint would contradict reduction of the factor's scalar residue \(A\) at any of those primes. The full residue lists are deterministic given the completed charts. The randomized step chooses certified irreducibles at publicly known auxiliary primes. There is no lower bound here on the occurrence of a split outside the quartic. ROOT proposed the ramified chart and its integral coordinate. The earlier principal-residue source gives the norm-one listing algorithm and a probabilistic completeness result for its different midpoint condition. [Principal-residue search](principal-residue-generators-and-simultaneous-clean-bank-completeness.md) · [Clean scalar-register construction](unit-resultant-clean-norm-planes-with-large-public-coefficients.md)

## A modulus which forces divisibility in the actual order

Use \(w=x-1,\ Z=P(w)=w^2-1,\ \ell=Z+1=w^2\). Reflection is \(w\mapsto-w\). The sites \(w=-1,1\) are over \(Z=0\), and the midpoint \(w=0\) is over \(Z=-1\). Take \(h=k-2\ge7,\ d=2k\) and any \(V\in\mathbb Z[Z]\) of degree at most \(h-3\). Set
\[
 S(Z)=\ell^h-NZ+NZ\ell V(Z),\qquad T(w)=S(P(w)),\qquad
 O=\mathbb Z[w]/T.
\]
Then \(S\) is monic of degree \(h\), \(S(0)=1,\ S(-1)=N\), and \(T(w)=w^{2h}+N[1-w^2+(w^4-w^2)V(w^2-1)]\). Thus \(T\) is Eisenstein at every \(p\mid N\). Both \(T\) and \(S\) are irreducible over \(\mathbb Q\).

For any \(p\mid N\), in the degree-\(2h\) extension of \(\mathbb Q_p\) defined by \(T\), normalize the valuation by \(v(w)=1,\ v(p)=2h\). The valuations of the nonzero terms in \(\sum_{i<2h}c_iw^i\), \(c_i\in\mathbb Q_p\), are distinct modulo \(2h\). In particular the integral local elements are exactly \(\mathbb Z_p[w]\). The automorphism \(\iota:w\mapsto-w\) preserves this valuation. Hence if \(g\in O\) satisfies \(g g^\iota=A^2\), then \(v(g)=2he\). Each coefficient in its integral power-basis representative is divisible by \(p^e\). Applying this at each \(p\mid N\) gives the equivalence
\[
 \{g\in O:\ gg^\iota=A^2\}
   =\{A v:\ v\in O,\ vv^\iota=1\}.                              \tag{1}
\]
The algorithm divides by the single written integer \(A\). The proof uses the unknown primes only to establish completeness.

For nonsquarefree odd \(N\), the same coefficient conclusion holds at each \(p\parallel N\). More generally, write \(a=v_p(N)\). All roots of \(T\) have \(p\)-valuation \(a/(2h)\) with \(v_p(p)=1\): they reduce to zero, and the bracket in \(T\) is a unit there. If \(\gcd(a,2h)=1\), the denominator forces ramification index \(2h\), hence a single local field. The term valuations again have distinct fractional parts. For every norm-\(N^{2e}\) residue this gives \(v_p(c_i)\ge ea-\lfloor ia/(2h)\rfloor\). These local bounds alone do not imply (1) for a general repeated prime.

## Acquiring the odd-prime register

Take a prime \(q\nmid 2N(A+N)\) with \(q\ge64d^2(d!)^2\). Let \(r,t\in\mathbb F_q\setminus\{0,1,-1\}\) be distinct with \(rt=N\bmod q\). All formulas in this section are over \(\mathbb F_q\). Set \(u_0=(r+t)/2,\ v_0=(t-r)/2\), choose \(z_0=1\), and use the monic quartic
\[
 Q_4(w)=Z^2-AZ-A+u_0\ell+w(v_0+z_0 Z),\qquad Z=P(w).
\]
Its values at \(-1,1,0\) are \(r-A,t-A,1\). Let \(S_b=\ell^h-NZ\). Draw \(R\) with zero constant and degree at most \(h-3\), and specialize \(j\in\mathbb F_q\), so the local modulus is \(S_j=S_b+Z\ell(R+j)\). The desired factor is \(J=A+S_j(P)Q_4\). Its values at the three sites are \(r,t,A+N\). Because \(N\) is invertible modulo \(q\), lifting \(V\equiv N^{-1}(R+j)\bmod q\) realizes this exact \(S_j\) in the preceding integral family.

Here are the certificate and its cost. Put \(B=Q_4 P(P+1)\), \(C_R=A+Q_4[S_b(P)+P(P+1)R(P)]\). At a root of \(Q_4\) the numerator is \(A\ne0\), and at the three other possible poles it is one of the prescribed nonzero values. Thus \(-C_R/B\) has degree \(d\), yielding a transitive geometric root cover for \(J=C_R+jB\). Varying \(R\) adds \(-R(P)\) to this rational function. Away from the poles, \(P'=2w\ne0\). At a moving site the first and second derivative conditions on \(R\) are independent; their simultaneous vanishing has codimension two before allowing one site variable. At two sites with distinct \(P\)-values, the two first-derivative equations and equality of values have rank three by cubic Hermite interpolation, against two site variables. In both counts constants in \(R\) cancel, and \(Z,Z^2,Z^3\) are available. At distinct reflected sites \(w,-w\) the difference of the two rational values is a nonzero constant times
\[
       \frac{w(v_0+z_0 P)}{P(P+1)Q_4(w)Q_4(-w)} .
\]
Only nonpoles enter this test. There \(v_0+z_0P=0\) gives a simple zero since \(z_0\ne0\) and \(2w\ne0\). If both sites were critical the difference would have zero derivative. These cases prove that simple finite critical points with distinct critical values occur on a nonempty open set.

Write \(B_s=B/\gcd(B,B')\) up to a nonzero scalar and
\[
 W_R=(C_R'B-C_R B')/(B/B_s),\qquad
 D_R(j)=\operatorname{Res}_w(W_R,C_R+jB).
\]
After removal of the prescribed multiplicities at poles, \(W_R\) has no pole root; its degree is \(m=d+\deg B_s-1\le d+7\), since \(\deg B=8<d<q\). Therefore \(D_R\) has \(j\)-degree \(m\), and a nonzero discriminant certifies the required finite branching. Its discriminant is a nonzero polynomial of degree at most \((d+m)(2m-2)\le16d^2\) in the coefficients of \(R\). Drawing those nonconstant coefficients independently from \(0,\ldots,64d^2-1\) passes with probability at least \(3/4\); each test uses univariate polynomial arithmetic. Repeated poles of \(B\) are allowed.

The finite inertia transpositions generate the geometric group: their normal closure has a quotient giving a tame cover unramified away from infinity, which is trivial by Riemann–Hurwitz. Transitivity now gives \(S_d\); the arithmetic group is the same. The Galois closure has at most \(2d-1\) branch values, degree \(d!\), and genus at most \(d\,d!\). The twist count and Weil bound give at least \((q+1-2d\,d!\sqrt q)/d-(2d-1)\ge q/(2d)\) unramified \(j\)'s with irreducible \(J\). Uniform \(j\) trials with a polynomial irreducibility test take at most \(2d\) trials in expectation. Global squarefreeness of \(S,T\) already follows from Eisenstein. [Certified rational-function pencil and degree bounds](unit-resultant-clean-norm-planes-with-large-public-coefficients.md#2-a-certified-morse-pencil-for-every-endpoint-pair) · [Kosters, Theorem 1.2 and Corollary 1.3](https://arxiv.org/pdf/1404.6345v2#page=3)

## The integral plane and its endpoint factors

Use the lifted \(S\) and set \(E=A+S(Z)(Z^2-A Z-A)\). Then \(E(0)=0,\ E(-1)=A+N=:\mu\). For any compatible odd integer operands \(UV=N,\ U\equiv r,\ V\equiv t\bmod q\), set \(u=(U+V)/2,\ v=(V-U)/2\). The monic integral polynomial
\[
       G(w)=E+uS\ell+w S(v+z_0 Z)
\]
has endpoints \(U,V\), midpoint \(\mu\), and the acquired reduction \(J\). Here and below the integral lift of \(z_0\) is 1. Its norm is a point of the plane
\[
 \begin{split}
 F_{u,H}&=E^2+NS^2\ell-z_0^2S^2\ell Z^2+2uS\ell E+HS^2\ell Z,\\
 H&=u^2-2z_0v,\qquad (u^2-H)^2=4z_0^2(u^2-N).                       \tag{2}
 \end{split}
\]
The last equation defines the designated quartic. The field search ranges over all rational \((u,H)\) making \(F_{u,H}\) integral, within a written coefficient cap and with \(F_{u,H}(P)\equiv J(w)J(-w)\bmod q\). The two independent directions have respective degrees \(d-1,d-2\). Every field on the plane has \(F(0)=N,\ F(-1)=\mu^2\). A public admissible center is given by two arbitrary odd lifts of \(r,t\) and their associated parameters, retaining the true \(N\) in the constant plane term. Its difference from the reference norm is \((N-UV)S^2\ell\), zero modulo \(q\). Coefficientwise interval arithmetic on the displayed formulas with \(|U|,|V|\le N\) gives a common height for all plants; its bit length is polynomial in the data.

The two local factors \(J(w),J(-w)\) are distinct because the two endpoint labels differ. For a root \(\alpha\) of \(J\), the subfield generated by \(P(\alpha)\) has index at most two. Index two would conjugate \(\alpha\) to \(-\alpha\) over that subfield, making \(J\) reflection-invariant. Thus \(F\bmod q\), and therefore \(F\), is irreducible of degree \(d\). If \(F(P)\) splits rationally, its monic factors are integral of degree \(d\), paired by reflection, and reduce to the two local factors. Their midpoint values are both \(\mu\): their square there is \(\mu^2\), and \(q\nmid 2\mu\) distinguishes the sign. Either factor has signed integer endpoints of product \(N\) avoiding \(0,1,-1\bmod q\). Taking an absolute endpoint yields a verified proper divisor.

## Complete listing on every chart

Let \(H_F\ge1\) bound the field coefficients. All roots of \(F(P(w))\) satisfy \(|w|\le\sqrt{H_F+2}\). Each monic factor \(G\) of degree \(d\) therefore has coefficient height at most \((1+\sqrt{H_F+2})^d\). Reduction modulo the monic degree-\((d-4)\) polynomial \(T\) takes at most five leading cancellations, increasing the one-norm at each step by at most \(1+\|T\|_1\). Round the resulting bound upwards to \(H_g\). Since \(F\equiv A^2\bmod S\), every such remainder \(g\) satisfies (1). List all integral \(v\in O\) of absolute norm one and coefficient height at most \(H_g\), keep \(vv^\iota=1\), form \(g=Av\), and check its actual height. This includes every possible factor remainder in either orientation. The squarefree monic quotient listing theorem costs \(s^{O(d)}\) for dense input bit length \(s\), including \(\log H_g\); it uses neither a numerical loop up to \(A\) nor the input prime divisors. [Bounded-norm listing theorem](listing-integral-norm-residues-on-clean-field-planes.md#a-listing-theorem-for-squarefree-monic-quotients)

For completeness the plane lift can be carried out in the new coordinates as follows. Represent \(g=b_0+w b_1\) in the quadratic algebra over the field \(K=\mathbb Q[Z]/S\), with \(\deg b_i<h\). Define \(O_g=b_1-b_1(0)S\); choose \(c_g\in\mathbb Q\) so \(E_g=b_0+S(Z^2+c_gZ-b_0(0))\) has \(E_g(-1)=\mu\), possible since \(S(-1)=N\ne0\). Both polynomials vanish at \(Z=0\). Subtracting the fixed remainders and using the degrees and midpoint shows that every actual factor has the form
\[
 G=E_g+S\ell X+w[O_g+S(Y+z Z)],\qquad X^2-Y^2=N.
\]
Its endpoints are \(X\mp Y\). Put \(C_g=(E_g^2-\ell O_g^2-E^2)/(2S\ell)\), a polynomial by the norm identity modulo \(S\), the midpoint, and \(\gcd(S,\ell)=1\). Expanding and using the endpoint equation leaves the full test
\[
 C_g+E_gX-O_gY-ZO_g z+\tfrac12 SZ^2(z_0^2-z^2)
           \ \in\ \operatorname{span}_{\mathbb Q}\{E,SZ\}.            \tag{3}
\]
The coefficient of \(E\) must be \(u\). Thus modulo \(S\) there is a linear system on \(X,Y,z,u\) with columns \(b_0,b_1,Zb_1,A\), up to signs. Rank at least three leaves a point or line. A line whose endpoints vary intersects the nonsingular conic \(X^2-Y^2=N\) in at most two points. If its endpoints are fixed, \(A\ne0\) fixes \(u\) given \(z\), and the quadratic coefficient in (3) is genuine since \(SZ^2\notin\operatorname{span}\{E,SZ\}\) by reduction modulo \(S\). Recover \(H\) by comparing (2) with the full norm.

For rank below three it suffices to establish that every actual field is on the quartic. Write \(X_u=E+uS\ell\), so
\[
 X_u^2-F_{u,H}=S^2\ell D_2,\qquad
 D_2=(u^2-N)+(u^2-H)Z+z_0^2Z^2.                                    \tag{4}
\]
If \(b_1=0\), the field \(K\) gives \(b_0=\pm A\). After multiplying \(G\) by that sign, its symmetric part is \(X_u\bmod S\) and its antisymmetric coefficient vanishes modulo \(S\). Squaring the symmetric part thus gives \(X_u^2\bmod S^2\). Since \(2A\) is a unit in \(K\), the symmetric part equals \(X_u\bmod S^2\), hence equals it as a polynomial by degree \(k<2h\). Equation (4) makes \(D_2\) a square in \(\mathbb Q(Z)\).

If \(b_1\ne0\), the two columns \(b_1,Zb_1\) are independent since \(K\) is a field of degree \(h>2\). Rank two gives affine polynomials \(D,C\) with \(b_0=D b_1,\ A=C b_1\) in \(K\). The norm yields \(D^2-\ell=C^2\) as a polynomial identity, by degree \(<h\); \(C\) is a unit modulo \(S\). The polynomial \((D-w)G\) now has pure symmetric residue \(CA\) modulo \(S\), and norm \(C^2F_{u,H}\). The same lifting argument gives its symmetric part exactly \(CX_u\), since both have degree at most \(k+1<2h\). Equation (4) again makes \(D_2\) a rational-function square. As \(D_2\) is quadratic with nonzero leading coefficient \(z_0^2\), this forces its discriminant to vanish, exactly the quartic equation (2). This proves completeness of the higher-rank search outside (2). All candidates are finally checked for the actual norm, integrality, height, reduction and exclusion of the quartic. [Earlier rank-two lift](input-dependent-moduli-with-a-fixed-small-norm-in-rank-two-planes.md#complete-search-outside-the-quartic-on-the-held-input)

## Bank coverage and work

Choose \(k\asymp(L/\log(2L))^{1/4}\) with \(h\ge7\), and require \(eL\) and the bit lengths of all field height caps and optional coefficients in \(V\) to be polynomial in \(L\). Set \(Q=(L\log^3(2L))^{1/4}\). Enumerate auxiliary primes in \([Y,2Y]\) with \(Y\ge64d^2d^{2d}\) and \(Y\ge (2+L+\log(2A))^4\), taking the least integer satisfying both. Thus \(\log Y=O(Q)\) for large inputs. For every positive proper pair \(UV=N\), distinct by squarefreeness, only prime divisors of
\[
                 2N(A+N)(U-V)(U^2-1)(V^2-1)
\]
can exclude its chart. This nonzero integer has \(O(L+\log(2A))\) bits, so the interval contains an eligible prime by the prime number theorem. Small inputs can use an enlarged absolute lower bound on \(Y\). At each prime \(q\nmid2N(A+N)\), take one orientation per distinct unordered eligible residue pair and acquire its certified register. Any compatible ordered integer pair is then planted in that chart, after interchanging its operands when necessary. Arbitrary polynomial-bit lifts of \(V\) preserving its coefficient residues modulo \(q\) preserve both the local register and (1).

The \(O(Y^2)\) charts and all their clean irreducible draws cost expected \(\exp(O(Q))\) in total. The complete residue contractor on each held chart also has cost \(s^{O(d)}=\exp(O(Q))\); linear algebra, rational quadratic roots and final tests cost polynomially per returned residue. The coverage argument concerns every factor pair on the designated quartic. Using the list as a factor receiver requires a split **outside** it on a searched chart, a condition the endpoint plants alone do not supply.

## A divisor test on the listed units

The abundance reviewer observed a readout before the field lift. Since \(T(0)=N\), evaluation at \(w=0\) identifies \(O/(w)\) with \(\mathbb Z/N\mathbb Z\). Reflection acts trivially there. Thus each actually listed unit \(v\) with \(vv^\iota=1\) gives \(v(0)^2=1\bmod N\). Test \(\gcd(v(0)-1,N)\) directly. A bounded listed unit taking both signs modulo the prime divisors of \(N\) yields a proper divisor even if its residue admits no global field lift. This adds polynomial work per listed unit.

For odd \(h\) there is also a restriction on this test. Write \(K_0=\mathbb Q(w)\) for the field defined by \(T\), and \(F_0=\mathbb Q(w^2)\) for its degree-\(h\) fixed field. If \(K_0\) contains a quadratic field \(\mathbb Q(\sqrt D)\), it is unique because \(4\nmid 2h\). It cannot lie in \(F_0\), so \(\iota\) negates \(\sqrt D\) and \(w/\sqrt D\in F_0\). Consequently \(\operatorname N_{F_0/\mathbb Q}(w^2)=(-1)^hS(-1)=-N\) equals \(D^h\) times a rational square. This identifies the quadratic field as \(\mathbb Q(\sqrt{-N})\). For an order unit \(v\), its norm from \(K_0\) to this imaginary quadratic field is an algebraic integer unit and hence a single sign \(\pm1\), since \(N\) is odd, squarefree and composite. At every \(p\mid N\) all conjugates of \(w\) reduce to zero by total ramification. Each of the \(h\) factors of that relative norm therefore reduces to the same integer \(v(0)\). For a listed norm-one unit, \(v(0)^h=v(0)\bmod p\) as \(h\) is odd. Thus every prime gives the same sign, and an odd-\(h\) chart containing a quadratic subfield yields only trivial gcds in this unit test.
