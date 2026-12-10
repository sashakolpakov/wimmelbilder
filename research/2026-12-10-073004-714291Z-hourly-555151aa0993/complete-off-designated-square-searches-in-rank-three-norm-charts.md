# Complete off-designated square searches in rank-three norm charts

On a screened version of each clean rank-three chart, every rational split in a written field-height box can be accounted for in two parts. One part is the explicit family parametrized by signed integer operands \(UV=N\). All splits outside that family can be **listed completely**, with their fields and factors, in \(\exp(O(Q))\) expected bit work at the native degree, where \(L=\log(2N)\) and \(Q=(L(\log(2L))^3)^{1/4}\). The screen uses at most 25 small choices and retains every compatible planted factorization. The list can be empty. ROOT supplied the low-rank classification below; the deterministic screening bound and the full-lift calculation were checked with the independent quadratic reviewer. [Rank-three chart construction](rank-three-unit-charts-with-a-fixed-integral-norm-witness.md) · [Complete bounded norm-residue listing](listing-integral-norm-residues-on-clean-field-planes.md)

## A screen on the reference remainders

Use \(P(\xi)=\xi(\xi-1)=Z,\ w=2\xi-1,\ l=w^2=1+4Z,\ \delta=-1/4,\ d=2k,\ h=k-2\ge12,\ k=3^j\), and \(\eta=2^{-d}\). The register consists of the binary factor and an eligible oriented irreducible at a prime \(q>3\) from the rank-three source, for an odd nonsquare composite \(N\). Use
\[
                    S=Z^h+4Z+1,\qquad R=\mathbb Q[Z]/S .
\]
The polynomial \(S\) has no rational root: its only possible rational roots are \(\pm1\), and neither vanishes. It is squarefree, since a common zero with its derivative would have to be \(-h/[4(h-1)]\). Moreover \(S(\delta)=\delta^h\ne0\). We use the symmetric representation \(G=A(Z)+wB(Z)\). Its norm is \(A^2-lB^2\); integrality of \(G\) corresponds to \(A-B,2B\) integral. The residues \(a,b\) of \(A,B\) in \(R\) are always written with their representatives of degree \(<h\).

Choose short compatible residues \(e,f\) for the public reference, initially by centered coefficient CRT on \(e-f,2f\). Independent shifts of \(e,f\) by multiples of \(2q\) preserve the original reductions. First arrange \(e(1)=f(1)=1\bmod 3\) by constant shifts. Then try \(e_t=e+6qt,\ f_t=f+6qtZ^4\) for \(t=0,\ldots,24\) and require the following twelve elements to be linearly independent over \(\mathbb Q\) in \(R\):
\[
              Z^j e_t^2,\quad Z^j e_tf_t,\quad Z^j f_t^2
                              \qquad(0\le j\le3).                         \tag{1}
\]
The minor using coefficient rows \(0,\dots,11\) is a polynomial of degree 24 in \(t\). Its leading coefficient is nonzero because the leading pair is proportional to \(1,Z^4\), for which the columns have distinct degrees \(0,\dots,11<h\). Retain a passing pair and denote it by \(e,f\). The coefficients remain \(O(q)\). By the integral remainder repair in the rank-three chart, these choices are realized by a reference with both original reductions, integer endpoints and signed midpoint \(\eta\). That repair uses the unit \(Zl=-Z^{h+1}\) in \(R\) and applies in the integral basis \(1,\xi\).

Normalize this reference to polynomials \(E,C\) with remainders \(e,f\), respectively, \(E(0)=C(0)=0,\ E(\delta)=\eta\), \(E\) monic of degree \(k\), \(\deg C\le k-1\). Explicitly subtract \(A_{\rm ref}(0)Sl\) and \(B_{\rm ref}(0)S\) from the two reference polynomials. Its planted factors are
\[
            G=(E+Slx)+w(C+Sy),\qquad x^2-y^2=N,                         \tag{2}
\]
with endpoints \(U=x-y,\ V=x+y\) and the appropriate local congruences. The same rational affine field section as in the source is
\[
     F_*+Sl\,\operatorname{span}_{\mathbb Q}\{E,C,SZ\},\qquad
                         F_*=E^2-lC^2+NS^2l .                           \tag{3}
\]
Indeed expansion of (2) gives \(F_*+2Sl(Ex-Cy)+4S^2l Zx^2\). Substituting the two reference subtractions in the original directions changes them only by the span in (3); evaluating the expansion at the reference endpoints shifts the old center by an element of that span. The integral height and binary/clean field tests are those of the original chart.

## Listing the residues and classifying their first-order rank

A monic factor \(G=A+wB\) of a split pullback of an eligible field has residues \(a,b\) with
\[
                         a^2-lb^2=e^2-lf^2\quad\text{in }R.             \tag{4}
\]
All eligible bounded remainders are listable at the stated cost. Apply the squarefree-order listing theorem to \(T(\xi)=S(P(\xi))\) and absolute norm \(\left|\operatorname{Res}(S,e^2-lf^2)\right|\), testing (4) on each candidate. The input norm polynomial is integral because \(e-f,2f\) are integral. Its resultant is odd: it agrees modulo \(S\) with the reference field norm, whose binary reduction is irreducible of degree \(d>h\). Its logarithmic size is \(O(d\log(2dq))\) by Hadamard's bound using the short \(e,f\). The degree and coefficient bounds for \(T\), the five-step monic division bound on the remainder of a height-eligible factor, and the cost of enumerating and verifying all candidates are those of the listing theorem. This works at \(d\asymp(L/\log(2L))^{1/4},\ q=\operatorname{poly}(L),\ \log(2H_F)=\operatorname{poly}(L)\) for the field-height cap \(H_F\). The full list allows both orientations at the clean and binary primes. Each actual monic factor has \(G(1/2)=\eta\): squaring gives \(4^dG(1/2)^2=1\), and \(2^dG(1/2)\equiv1\bmod4\) since both possible binary factors have zero next-to-leading coefficient.

For every listed integral solution of (4), \(b\ne0\) in \(R\). Otherwise reduction at \(3,\ Z=1\), allowed because \(S(1)=6\) and the only coefficient denominator is two, gives \(a(1)^2=1-5=2\bmod3\). The vectors \(b,Zb\) are independent: every nonzero rational polynomial of degree at most one is a unit in \(R\). Define the rank
\[
                  r(a,b)=\dim_{\mathbb Q}\langle a,b,Zb,e,f\rangle .
\]
We claim \(r(a,b)\le3\) occurs exactly at \(a=\pm e,\ b=\pm f\). The implication from these signs follows from (1). For the converse, suppose first \(\dim\langle a,b,Zb\rangle=2\). Then \(a=bP\) for an affine polynomial \(P\), and the intersection of this space with \(\langle e,f\rangle\) contains a nonzero \(bD=te+sf\) with \(\deg D\le1\). Equation (4) gives
\[
                 (te+sf)^2(P^2-l)=D^2(e^2-lf^2).
\]
The coefficients of \(e^2,ef,f^2\) have degrees at most three. By (1) this is an identity of binary quadratic forms over \(\mathbb Q(Z)\) when \(e,f\) are replaced by indeterminates. The left side has rank at most one and the right side rank two.

If \(\dim\langle a,b,Zb\rangle=3\), write \(e=\alpha a+Lb,\ f=\beta a+Kb\), with \(\alpha,\beta\in\mathbb Q\) and \(L,K\) affine. Their determinant \(D=\alpha K-\beta L\) is nonzero. Indeed (1) excludes even an affine-coefficient linear dependence of \(e,f\), by multiplying it by \(e\). If \(\alpha=\beta=0\) the two equations give \(Ke-Lf=0\); otherwise \(D=0\) would give \(\alpha f-\beta e=0\). Multiplying (4) by \(D^2\) gives
\[
        (Ke-Lf)^2-l(\alpha f-\beta e)^2=D^2(e^2-lf^2).
\]
Once again (1) makes this an identity of forms over \(\mathbb Q(Z)\). Thus the matrix with rows \((\alpha,L),(\beta,K)\) preserves \(\operatorname{diag}(1,-l)\). Its first column gives \(\alpha^2-l\beta^2=1\), hence \(\beta=0,\ \alpha=\pm1\); the other column then gives \(L=0,\ K=\pm1\). The original equations give the asserted signs, without a field assumption on \(R\).

## The entire lift and the off-designated list

For a given \(a,b\), define \(E_g=a+S(Z^2+cZ-a(0))\) with the unique rational \(c\) giving \(E_g(\delta)=\eta\), and \(C_g=b-b(0)S\). All possible monic factors with this signed midpoint and residue are uniquely of the form
\[
       A=E_g+Slx,\qquad B=C_g+S(y+zZ).
\]
Indeed the difference of the two monic degree-\(k\) symmetric traces is divisible by \(S\) with affine quotient that vanishes at \(\delta\); the anti-trace quotient is affine by degree. At the endpoints, the equation is \(x^2-y^2=N\). Define the polynomial
\[
   c_g=\frac{E_g^2-lC_g^2-E^2+lC^2}{2Sl}.
\]
Divisibility by \(S\) follows from (4), and divisibility by \(l\) follows from the common signed midpoint. Subject to the endpoint conic, the **full** field-space equation is
\[
 c_g+E_gx-C_gy-ZC_gz-\tfrac12 SZ^2z^2
                   \ \in\ \operatorname{span}_{\mathbb Q}\{E,C,SZ\}.    \tag{5}
\]
To verify it, expand \(A^2-lB^2-F_*\) and divide by \(2Sl\). The discarded term \(\tfrac12 SZ(4x^2-2yz)\) already belongs to the displayed span. Reduction of (5) modulo \(S\) gives an affine linear system with columns \(a,-b,-Zb,-e,-f\) in \(x,y,z\) and two field parameters. All calculations take place over \(\mathbb Q\).

For \(r(a,b)\ge4\) this system is empty, a point, or an affine line. If the projection of a line on \(x,y\) is nonconstant, it has at most two points on \(x^2-y^2=N\), since the nonsingular conic contains no affine line. If \(x,y\) are constant, then \(z\) must vary on the line by independence of \(e,f\). In that case (5) cuts it at most twice: \(SZ^2\) is outside \(\operatorname{span}\{E,C,SZ\}\), since reducing an alleged relation modulo \(S\) first forces the \(E,C\) coefficients to vanish. A rational linear functional annihilating this span and nonzero on \(SZ^2\) supplies the explicit nonzero quadratic. Solve the respective linear or quadratic equation for its rational roots, keep all coordinates satisfying (5) and the conic, then form \(G,F\). Enforce integrality, height, both original field reductions and the polynomial norm identity exactly, and deduplicate. There are at most two candidate lifts per such listed residue. The additional work is polynomial in the written coefficient lengths per residue.

Finally let \(a=s e,\ b=t f,\ s,t\in\{\pm1\}\). Compare a putative lift to \(sE,tC\): write \(A=sE+SP_2,\ B=tC+SP_1\), with \(\deg P_2\le2,\ \deg P_1\le1\). Field membership modulo \(S^2\) implies in \(R\)
\[
                 e(2sP_2-lX)=lf(2tP_1-Y)
\]
for two rational constants \(X,Y\), with signs absorbed in their definitions. Multiplying by \(e\) and using (1) forces both low-degree coefficient polynomials to vanish identically. Thus \(P_2\) is a constant multiple of \(l\), \(P_1\) is constant, and monicity forces \(s=+1\). This is (2) or its reflection. An arbitrary global factor can give two negative integer endpoints; the designated algebraic family in this statement includes those signed operands, with the same product \(N\). Its members must still pass the actual congruences and height cap.

The algorithm returns every split outside this explicitly identified family on each screened chart, including an empty-list certificate when appropriate. Every returned field yields a proper divisor by the clean-prime endpoint test. The same work bound holds over the polynomial-size bank, with the original cost of setting up the local registers. For bounded smaller native degrees one can handle the finitely many small inputs directly. The guaranteed split support lies in (2); finding an operand pair there or guaranteeing a nonempty complementary list remains a separate factor-recovery problem.
