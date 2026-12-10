# Input-dependent polynomial moduli with a fixed small norm on rank-two planes

Given an odd nonsquare composite \(N\), one can prepare a polynomial-size bank of integral norm charts and subsequently choose a polynomial \(K\) from the actual input or from earlier answers. Each choice changes the polynomial modulus \(S\) in which a norm witness is prescribed. Within each chart every choice preserves one computed nonzero integer \(|\operatorname{Res}(S,a)|^2\), the local factor orientations, and all compatible planted factorizations of \(N\). The coefficients of \(K\) may have polynomially many **bits**. One can sample the resulting fields in a coefficient box, or list every rational split in that box outside the designated quartic. The construction uses leading coefficients at two primes to leave room for \(K\). A squarefreeness test at just one of them works simultaneously for every future choice. ROOT proposed the variable modulus and the use of prime-polynomial counts. [Clean rank-two planes](clean-rank-two-planes-for-fixed-critical-norm-fields.md) · [Listing bounded norm residues](listing-integral-norm-residues-on-clean-field-planes.md)

## Two finite-field draws

Write \(Z=\xi(\xi-1)\), \(w=2\xi-1\), \(l=1+4Z=w^2\), \(\delta=-1/4\). Put \(k=3^j\), \(d=2k\), \(h=k-2\), \(r=\lfloor d/12\rfloor\), \(\eta=2^{-d}\). Write \(L=\lceil\log_2(2N)\rceil\), \(Q=(L\log^3(2L))^{1/4}\). At native degrees \(k\asymp(L/\log(2L))^{1/4}\), the conditions below hold for sufficiently large inputs. We require \(r\ge3,\ h-r-1\ge3\). Every monic degree-\(d\) polynomial has a unique expression \(J=A(Z)+\xi B(Z)\) with \(A\) monic of degree \(k\) and \(\deg B\le k-1\). Given a monic template, require its difference from \(J\) to have \(\xi\)-degree at most \(2(h-r-1)+1\). This fixes \(s=2r+4\) coefficients below the leading term and forces both trace differences to have degree at most \(h-r-1\), since their top \(\xi\)-degrees have opposite parity.

Over \(\mathbb F_2\) take template \(Z^k+\xi Z^{h+1}\) and prescribe \(J(0)=J(1)=1,\ J'(0)=0,\ J'(1)=1\). Draw a uniform monic interpolant with this leading block and retain it when irreducible. The four conditions specify a unit class modulo \(\xi^2(\xi-1)^2\). Since \(Z'=1\) in this field, \(B_2(0)=0\) and \(B'_2(0)=1\). Thus \(S_2=B_2/Z\) is monic of degree \(h\), has constant one, and \(\deg(S_2-Z^h)\le h-r-2\). Its factor \(J_2\) differs from \(J_2(1-\xi)\) since \(B_2\ne0\). Both have zero coefficient in degree \(d-1\), as \(-k+1=0\) in characteristic two and \(d\) is even.

At a prime \(q>3\), prime to \(N\), take an ordered pair \(u_q,v_q\notin\{0,1,-1\}\) of distinct residues of product \(N\). Set \(e=v_q-u_q\), \(j_1=-e/2\). Use template \(Z^k+\xi(e+j_1 Z)Z^h\) and prescribe
\[
 J(0)=u_q,\quad J(1)=v_q,\quad J(-1)=J(2)=1,\quad
 J(1/2)=\eta,\quad J'(1/2)=(e+j_1\delta)\delta^h .
\]
These give a unit residue modulo a degree-six polynomial, with multiplicity two at the midpoint. In every interpolant \(B_q(0)=e,\ B_q(2)=0,\ B_q(\delta)=J'(1/2)\). Here \(e+j_1\delta=9e/8\ne0\). Consequently \(S_q=B_q/(e+j_1Z)\) is monic of degree \(h\) with \(S_q(0)=1,\ S_q(\delta)=\delta^h,\ \deg(S_q-Z^h)\le h-r-2\). Retain a uniform interpolant when \(J_q\) is irreducible and \(S_q\) squarefree.

For either field of size \(p\), let \(D\) denote the finite modulus of degree \(f=4\) or \(6\). The affine space has \(p^{d-s-f}\) elements, accessible by linear algebra. The Hayes character group has order \(p^s\phi(D)\). For every nonprincipal character the degree-\(d\) monic irreducible sum has absolute value at most \((s+f+1)p^{d/2}/d\). The principal sum is the full irreducible count since \(d>f\), and is at least \((p^d-2p^{d/2})/d\) by the finite-field prime count. Orthogonality therefore gives irreducibility probability at least \(1/(2d)\) under \(p^{d/2-s-f}\ge 2(s+f+3)\). This includes the binary modulus with its repeated roots. [Gorodetsky, Lemmas 3.1 and 3.2](https://arxiv.org/pdf/1810.00483#page=8)

On the odd-prime affine space, translation by \(t\xi(e+j_1Z)Zl\), \(t\in\mathbb F_q\), preserves every constraint and translates \(S_q\) by \(tZl\). Each orbit contains at most \(h+1\) singular choices. Indeed \(S_q\) is coprime to \(Zl\) by its two evaluations. Any repeated root kills \(S_q'Zl-S_q(Zl)'\), a degree-\(h+1\) polynomial with leading coefficient \(4(h-2)\ne0\) for \(q>h\), and each such root determines at most one \(t\). Thus the two tests together accept with probability at least \(1/(4d)\) if \(q\ge4d(h+1)\). This estimate is over the original affine draws and requires no independence between the tests.

## One local setup for all subsequent choices

At either prime put \(a_p=A_p-Z^2 S_p\). The top-block guard gives \(\deg a_p\le h-r\), so centered CRT representatives give \(a\in\mathbb Z[Z]\) of that degree at most, \(\|a\|_\infty\le q\). Take \(S_0=Z^h+l R_0\), where \(R_0(0)=1\) and the remaining short coefficients lift those of \(S_2-Z^h\) and \((S_q-Z^h)/l\) at the respective primes. Then \(S_0(0)=1,\ S_0(\delta)=\delta^h\), \(\|S_0\|_\infty\le 10(q+1)\). The clean irreducible \(J_q\) ensures \(\gcd(S_q,a_q)=1\): a common factor composed with \(\xi(\xi-1)\) would be a proper divisor of \(J_q\). In particular \(a\ne0\), and Hadamard's determinant bound gives \(1\le A_*:=|\operatorname{Res}(S_0,a)|^2\le\exp(O(d\log(2dq)))\).

For **every** supplied integral \(K\) of degree at most \(r-3\), set
\[
                       S=S_0+2q Zl\, aK .
\]
The added term has degree at most \(h-1\). The two fixed evaluations and reductions are intact. The monic \(S\) is squarefree by its reduction at \(q\). The resultant with \(a\) is exactly unchanged: in the product formula over the roots of \(a\), all evaluations are unchanged and the monic polynomials have the same degree. The same identity holds for constant \(a\). The \(r-2\) coefficients of \(K\) are freely chosen integers and give distinct \(S\)'s.

Reconstruct the public monic \(E\) and the nonzero half-integer \(z_0\) explicitly:
\[
 E=a+S(Z^2+cZ-a(0)),\qquad
 c=4\big(a(\delta)/\delta^h+\delta^2-a(0)-\eta/\delta^h\big),\qquad
 z_0\equiv c+2(U_0+V_0)\pmod {2q},\quad |z_0|\le q ,
\]
where \(U_0,V_0\) are odd lifts of \(u_q,v_q\). Here \(E(0)=0,\ E(\delta)=\eta\), and \(2c\) is odd since \(\delta^2-\eta/\delta^h=1/8\). For compatible positive \(U,V\) with \(UV=N\), let \(x=(U+V)/2,\ y=(V-U)/2\). The planted monic integer polynomial
\[
       G=E+xSl+wS(y+z_0 Z)
\]
has trace coordinates \(a+S[Z^2+(c+4x-z_0)Z+U-a(0)]\) and \(S[V-U+2z_0 Z]\) on the basis \(1,\xi\). The first reduces to \(A_p\) at both primes because the quotient of \(A_p-a_p\) by \(S_p\) is exactly \(Z^2\). The second reduces to \(B_2\) by parity and to \(B_q\) by its constant coefficient and the signed midpoint equality \(G(1/2)=\eta\), since \(\delta S_q(\delta)\ne0\). Its values at \(0,1\) are \(U,V\).

In rational coordinates \(u,H\) the public plane is
\[
 X_u=E+uSl,\qquad
 F=X_u^2-S^2l[(u^2-N)+(4u^2-H)Z+z_0^2Z^2].
 \tag{1}
\]
Its varying directions \(2SlE,S^2lZ\) have distinct degrees. Every field has \(F(0)=N,\ 4^d F(\delta)=1\). The plant corresponds to \(u=x, H=4x^2-2z_0y\), on the quartic \((4u^2-H)^2=4z_0^2(u^2-N)\). Use all integral fields in (1) with the prescribed binary and clean norm reductions in a written coefficient box. A public integral center comes from the lifted endpoints \(U_0,V_0\), keeping \(N\) in (1). The discrepancy from their actual norm is \((N-U_0V_0)S^2l\), a multiple of \(2q\). Choose a height at least twice the center height, and for coverage bound the two displayed trace polynomials coefficientwise with \(|U|,|V|\le N\) and take their norm \(A^2+AB-ZB^2\). This computes a sufficient height with polynomially many bits for polynomial-bit \(K\). Saturating the rank-two lattice and sampling its coefficient-box intersection gives the exact uniform law in expected polynomial bit work. Each field is irreducible since its binary pullback has exactly the two distinct conjugate irreducible factors. A rational split gives the two clean degree-\(d\) factors modulo \(q\), hence a verified proper divisor from their endpoint values. [Rank-two sampling and factor readout](clean-rank-two-planes-for-fixed-critical-norm-fields.md#two-independent-field-directions)

Take \(10L\) distinct primes \(q\asymp L^4\) prime to \(2N\), with the above guards, and all eligible endpoint pairs. For each nontrivial factorization some prime avoids \((U-V)(U^2-1)(V^2-1)\), nonzero of magnitude below \(N^5\). Enumeration and all local draws take expected polynomial work. The retained registers work simultaneously for every compatible factorization and every later choice of \(K\).

## Complete search outside the quartic on the held input

Let \(T=S(\xi(\xi-1))\). It is monic squarefree of degree \(2h\) since \(S(\delta)\ne0\). For any split \(F(Z)=G(\xi)G(1-\xi)\), its integral remainder \(g=G\bmod T\) has relative norm \(a^2\) and absolute norm \(A_*\). For field height \(H_F\), the previously proved coefficient cap \((d+1)4^d\sqrt{(d+1)H_F}(1+2^h\|S\|_1)^5\), rounded up, still has polynomially many bits. Apply the squarefree-quotient listing theorem with this cap, outputting every possible remainder in \(A_*\,s_{\rm in}^{O(d)}=\exp(O(Q))\) bit work for dense input length \(s_{\rm in}=\operatorname{poly}(L)\). Keep both local orientations. Every actual monic factor has signed midpoint \(+\eta\): the integer \(2^dG(1/2)\) is \(\pm1\) and is \(1\bmod4\) by its even next coefficient. [Absolute norm and coefficient cap](listing-integral-norm-residues-on-clean-field-planes.md#the-small-norm-and-height-on-the-whole-plane)

For clarity, one can recover the fields themselves above the finite endpoint list. Write \(g=b_0+w b_1\) in \(R[w]/(w^2-l)\), \(R=\mathbb Q[Z]/S\), with representatives of degree below \(h\). Choose a monic \(E_g=b_0+S(Z^2+c_g Z-b_0(0))\) with \(E_g(\delta)=\eta\), and \(O_g=b_1-b_1(0)S\). Both vanish at zero. An actual factor has the unique form
\[
 G=E_g+SlX+w[O_g+S(Y+zZ)],\qquad X^2-Y^2=N .
\]
Indeed the symmetric component minus \(E_g\) is divisible by \(S\) and vanishes at \(\delta\), and its degree is at most \(k-1\). The endpoints are \(X\mp Y\). Put \(C_g=(E_g^2-lO_g^2-E^2)/(2Sl)\), a polynomial by the relative norm and the midpoint. Comparing the full norm with (1), after using the endpoint equation and discarding free coefficients of \(E,SZ\), gives exactly
\[
 C_g+E_g X-O_g Y-ZO_g z+\tfrac12 S Z^2(z_0^2-z^2)
                   \in\operatorname{span}_{\mathbb Q}\{E,SZ\}. \tag{2}
\]
The coefficient of \(E\) is \(u\). Reduction modulo \(S\) gives a linear system in \(X,Y,z,u\) with columns \(b_0,b_1,Zb_1,a\) up to signs. In rank at least three the solution is a point or a line. If its endpoint projection varies, intersect that line with \(X^2-Y^2=N\) to obtain at most two parameter values. If the endpoints are fixed, (2) gives a genuine quadratic in any free \(z\), since \(SZ^2\) lies outside the displayed span by reduction modulo \(S\). The nonzero \(a\) also fixes \(u\) for fixed \(X,Y,z\).

In lower rank the existing classification applies over the squarefree algebra \(R\). If \(b_1=0\), the component signs of \(b_0/a\) either all agree, forcing the quartic by lifting modulo \(S^2\), or \(b_0,a\) are independent. In the latter case the linear system fixes \(X,u\), then the endpoint conic fixes at most two \(Y\)'s, and (2) fixes at most two \(z\)'s per choice. If \(b_1\ne0\), the other low-rank solutions force the quartic. In fact \(S\) has no rational root: such a root would be \(\pm1\), forcing \(4^h S(\delta)=(-1)^h\) divisible by 3 or 5. Thus \(b_1,Zb_1\) are independent; rank two expresses \(b_0,a\) as affine-linear multiples of \(b_1\), and the relative norm gives the linear-fractional sign case of the cited proof. All survivors of (2) are tested by the full polynomial identity, congruences, integrality, box, and exclusion of the quartic. This gives the exact off-quartic list in the same work bound. [Low-rank classification and modulo-\(S^2\) lift](balanced-semiprimes-with-splits-outside-the-planted-quartic.md#the-remaining-ranks)

A fresh \(K\) may be selected after each earlier result. With fixed polynomial bit bounds, each selected plane has the stated setup, sampling and listing costs, which add over the actual queries. The polynomially many prepared local registers give simultaneous support. A count over different integer inputs would also need to account for all the input-dependent choices of \(K\). The designated quartic still contains the original factor-pair equation.

There is a cross-input consequence for a **fixed** external \(K\). In a dyadic range \([X_0,2X_0]\) put \(L\asymp\log(2X_0)\) and keep fixed constants in the bit caps. Enumerate all binary and odd-prime registers over the range, including endpoint residues. There are at most \(\exp(O(Q))\) since \(q\le L^{O(1)}\), and the short CRT lifts and the written \(K\) determine each chart's \(S,E,z_0\) before the integer product is fixed. Use a common upper coefficient cap and perform the residue listing and the first-order linear equations above. Those equations are independent of \(N\); outside the quartic their endpoint projections lie on a common list of \(\exp(O(Q))\) rational points and lines, including the fixed-\(X\) line for mixed signs. For a fixed balance constant \(C>1\), each line supports \(O_C(\sqrt{X_0})\) signed factor pairs of semiprimes \(N=pp'\) with \(p<p'\le Cp\). Dividing by the \(\gg_C X_0/(\log X_0)^2\) such inputs gives an off-quartic support probability at most \(\delta_0=X_0^{-1/2+o(1)}\), uniformly over these fixed \(K\)'s. Here and in the information bound below, the input is uniform among these balanced semiprimes in the dyadic range. The same bound holds for a random \(K\) independent of the input, by averaging. For a joint choice with support-event probability \(s_0\), binary data processing for relative entropy against the product of its marginals gives \(I(N;K)\ge s_0\log(1/\delta_0)-h_{\rm bin}(s_0)\) in natural units. This measures dependence of the chosen register on the public input. [Common endpoint lines and balanced-semiprime count](balanced-semiprimes-with-splits-outside-the-planted-quartic.md#counting-the-inputs)
