# Integral norm witnesses at enough sites to determine the field polynomial

For each odd nonsquare composite \(n\) there is an expected polynomial-bit sampler of a totally real unit field together with an explicit integral norm witness modulo a monic polynomial \(T\) of degree \(d-2\). The witness certifies the norm value and its first derivative at \(k-2\) Chebyshev sites and the norm value at two further integer sites. The resulting remainder, the two prescribed evaluations and monicity determine the **entire** degree-\(d=2k\) field polynomial. Every draw has a clean reduction giving a proper divisor of \(n\) on any rational split. Each nontrivial input factorization occurs in the support over almost every selected prime. The law is specified on the field and its labeled witness; its marginal on fields need not be uniform. The ring construction was developed with ROOT and the independent quadratic auditor, who proposed using the squared Chebyshev modulus to keep the derivatives. [Norm-one unit construction](norm-one-units-in-consecutive-evaluation-fields.md) · [Public totally real sign constraints](totally-real-consecutive-evaluation-fields-in-a-public-parallelepiped.md)

## The integral algebra and its two endpoint ideals

Use the unpadded parameters \(d=2k,\ k=3^j\ge9\), \(C=2s+1,\ b=s(s+1)\ge6,\ c=C^2=4b+1\), \(b^k\ge n\) and \(P(X)=X^2-CX\). Use the native growing radix or the stated radix-six choice, so \(k\log(2b)=O(\log n)\). Put \(m=k-2\) and
\[
 D=U_m((Y-1)/2),\qquad T=D^2(Y+3)(Y-5),\qquad r=\deg T=d-2,
 \qquad W=(Y+b)(4Y+c),\qquad \mathcal R=\mathbb Z[Y]/(T).
\]
Here \(U_j\) is the Chebyshev polynomial of the second kind. The translated monic sequence has initial terms \(1,Y-1\) and recurrence \(D_i=(Y-1)D_{i-1}-D_{i-2}\). The simple roots of \(D\) lie in \((-1,3)\), disjoint from \(-3,5\). Use coefficient vectors in the monomial basis of \(\mathcal R\) through degree \(r-1\). The two quotient rings are
\[
 \mathcal R/(Y+b)=\mathbb Z/N_0,\quad N_0=|T(-b)|,\qquad
 \mathcal R/(4Y+c)=\mathbb Z/N_*,\quad N_*=|4^r T(-c/4)| .               \tag{1}
\]
For the second identity, \(4(-Y-b)=1\) in that quotient ring, so it is obtained by substituting \(-c/4\) in \(\mathbb Z[1/4]\); the numerator is odd. Both integers in (1) are nonzero. Also \(N_0\) is odd: at even \(-b\) the binary recurrence at \(Y-1=1\bmod2\) has sequence \(1,1,0\) repeated, with \(m\equiv1\pmod3\). The two extra linear factors are odd there. The two endpoint ideals are comaximal since \((4Y+c)-4(Y+b)=1\). Their product is \(W\mathcal R\), and \(|\det M_W|=N_0N_*\) for the integer multiplication matrix of \(W\), by the index and the two quotient identities. The integers \(N_0,N_*\) themselves may share primes.

Choose the clean prime \(q\) uniformly in the prescribed interval \([Y_0,2Y_0]\), \(Y_0\asymp(\log n)^4\), omitting divisors of \(2nN_0N_*\). Since \(T\) has roots of absolute value at most 5, \(\log(N_0N_*)=O(k\log(2b))\). Enumeration is polynomial, the exclusions remove \(O(\log n/\log Y_0)\) primes, and the good-prime fraction for each nontrivial split is still \(1-O(\log n/Y_0)\). Draw a clean monic irreducible \(J_q\) using the three-site source with the **positive** signed value \(2^dJ_q(C/2)=1\) and denote its norm polynomial by \(F_q\). The local count there is uniform in the sign, so using only this sign takes expected \(O(d)\) trials. This is part of the present joint law. The binary factor is the prescribed cyclotomic \(h\), for which the global support construction has positive signed value. Decompose \(h,J_q\) uniquely as \(A(P)+XB(P)\) in their respective characteristics. These specify the residues of the two trace coefficients modulo \(2q\) in \(\mathcal R\) by ordinary coefficient CRT.

## Sampling trace coefficients with integral completion

At the first endpoint draw \(u\) uniformly modulo \(N_0\), retrying until \(e=\gcd(u,N_0)\) divides \(n\). Choose \(v\) uniformly among the \(e\) lifts of \((n/e)(u/e)^{-1}\bmod N_0/e\). If the smaller modulus is one all lifts are allowed. This gives positive probability to **every** ordered pair with \(uv=n\bmod N_0\), including nonunits. The expected number of first-endpoint attempts is at most \(1+\log_2 N_0\): each unit passes, and for the successive distinct prime divisors \(p_i\ge i+1\) the product of \(1-1/p_i\) is at least \(1/(1+\omega(N_0))\). Set
\[
                a_0=(s+1)u-sv,\qquad b_0=v-u\pmod{N_0}.
\]
At the other endpoint draw \(b_*\) uniformly modulo \(N_*\), and set \(a_*=2^{-d}-Cb_*/2\bmod N_*\). Thus the norm \(a^2+Cab'-Y(b')^2\) has the desired respective values \(n,4^{-d}\) at the two ideals. For either trace coordinate, lift its endpoint pair \(x_0,x_*\) to \(x_W=(4Y+c)x_0-4(Y+b)x_*\) in \(\mathcal R\). These polynomial multipliers are the complementary CRT idempotents modulo \(W\). Combine with the prescribed residue \(x_{2q}\) by taking \(\widetilde x=x_W+Wv_0\) where \(v_0=M_W^{-1}(x_{2q}-x_W)\bmod 2q\). The determinant in (1) is a unit modulo \(2q\), so this last operation uses integral modular arithmetic.

Let \(F_1\) be the public binary particular field with \(F_1(-b)=n,\ 4^dF_1(-c/4)=1\). Choose a public \(M=(bqk)^{O(1)}\) bounding its height and the heights of the unit source's trace polynomials \(A_0,B_0\) for planted witnesses. Their degrees are at most \(k<r\). Independently for each of the two trace coordinates, first take the centered representative
\[
 x_c=\widetilde x-2qM_W\operatorname{round}((2qM_W)^{-1}\widetilde x)
\]
with fixed tie breaking. Then draw \(x=x_c+2qM_W l\), independently uniform in each integer coordinate of \(l\) through the centered radius \(L_0=\lceil 1+M\|M_W^{-1}\|_\infty/(2q)\rceil\). Matrix norms here are induced maximum row sums. Call the two resulting elements \(a,b'\). Every planted trace of height at most \(M\) in the chosen congruence class occurs: its required integer vector \(l\) has norm at most \(M\|M_W^{-1}\|_\infty/(2q)+1/2\). The rounded fundamental representative also gives a public upper bound \(H_a=q\|M_W\|_\infty(1+2L_0)\) on both sampled heights.

In \(\mathcal R\) compute \(N_a=a^2+Cab'-Y(b')^2\). The difference \(N_a-F_1\) vanishes modulo 2 by the binary factor, and vanishes at both endpoint ideals by (1). It therefore lies in \(2W\mathcal R\), since 2 and \(W\) are comaximal. Compute the **integral** class \(Z_0=(2M_W)^{-1}(N_a-F_1)\). This division is in the quotient algebra using its multiplication matrix. Polynomial division of arbitrary chosen representatives would not in general give that class.

## A determined field with a witnessed norm

Write \([A]_T\) for the unique degree-\(<r\) representative of a class. Choose positive integers \(\sigma,\Lambda\) by the size estimates below and put
\[
 S=2q\sigma W,\qquad A=2q\Lambda(Y+b)D,\qquad F_{\rm cen}=F_1+S^2-(c+4Y)A^2,
\]
\[
 Z=[Z_0+q\sigma(2a+Cb')-q\Lambda D b']_T,\qquad F=F_{\rm cen}+2WZ .        \tag{2}
\]
This is monic of degree \(d\), with the required binary reduction and exact integer evaluations. In \(\mathcal S=\mathcal R[X]/(X^2-CX-Y)\) return the actual witness
\[
                   g=a+Xb'+S+(2X-C)A .                                  \tag{3}
\]
Expanding with the involution \(X\mapsto C-X\) gives \(F=g\,g^\iota\) in \(\mathcal R\). This equality includes first derivatives of the norm polynomial at every root of \(D\), since its error is divisible by \(D^2\), and includes its values at \(-3,5\). In particular it holds simultaneously across every irreducible component, including the nilpotents of the doubled sites. The prescribed remainder and values at \(-b,-c/4\) determine the monic field uniquely over \(\mathbb Q\): the difference of two candidates has degree less than \(d\) and is divisible by \(WT\), of degree \(d\). The explicit integral division is what shows existence in the integer fiber. A representative of (3) may have degree above \(d\) after substituting \(Y=P(X)\). Its norm identity holds modulo \(T(P(X))\); rational factorization of the full \(F(P(X))\) is a further condition.

Modulo \(q\), the sampled traces agree on \(T\) with those of \(J_q\), and the two perturbations vanish. Hence \(F-F_q\) vanishes modulo \(T\) there. The two exact evaluations also force \(W\mid F-F_q\) modulo \(q\). The prime exclusions make \(W,T\) coprime in that polynomial ring, so their product divides the difference. Monicity now gives \(F\bmod q=F_q\) as entire polynomials. Thus any rational split yields proper factors of the original \(n\).

## Real roots, support and bit costs

We give the bounds needed to apply the public sign construction without a search for a split. All monomial matrix operators used above have adequate bit size even for the nonreduced \(T\). Its roots have modulus at most 5, so \(\|T\|_1\le6^r\). For a dividend of degree at most \(2r+2\), reduction modulo \(T\), and the ordinary quotient and remainder upon division by \(D\), increase coefficient height by at most \(\exp(O(d))\). Reverse the monic divisor and expand its reciprocal. For \(a\le2r+2\) the coefficient is bounded by \(5^a\binom{r+a-1}{a}\); multiplying back costs at most its one-norm. In particular \(\|M_W\|_\infty\le b^{O(1)}\exp(O(d))\). For \(h=-b,-c/4\) the inverse of \(Y-h\), applied to a degree-\(<r\) input \(f\), has representative
\[
                 \frac{f(Y)-f(h)T(Y)/T(h)}{Y-h} .                         \tag{4}
\]
The numerator vanishes at \(h\); reduction modulo \(T\) verifies the identity. Since \(|h|\ge6\), \(|T(h)|\ge(|h|-5)^r\) and \(|f(h)|\le r\|f\|_\infty |h|^{r-1}\). The ratio loses at most \(r6^r\|f\|_\infty\). Dividing exactly by \(Y-h\) costs at most \(1/(|h|-1)\) in coefficient height by the maximum-coefficient inequality. Applying (4) twice, with the scalar 4 for the second factor, gives \(\|M_W^{-1}\|_\infty\le\exp(O(d))\). These estimates are independent of the separability of \(T\).

Decompose the actual \(Z\) by ordinary monic division as \(Z=R+DQ\), \(\deg R<m,\ \deg Q\le k-1\). A single computable bound \(E=(bqk)^{O(1)}\exp(O(d))\) gives, uniformly over all draws,
\[
       \|R\|_\infty\le E(1+q\sigma),\qquad
       \|Q\|_\infty\le E(1+q\sigma+q\Lambda).                            \tag{5}
\]
Indeed the \(\Lambda\)-term of (2) has remainder zero modulo \(D\) because \(D\mid T\). For an explicit way to calculate \(E\), bound the height of a representative product in \(\mathcal R\) by \(r^2\max_{0\le j<2r}\|[Y^j]_T\|_\infty\) times the two input heights. Apply that rule, the matrix norms above, and \(H_a\) to bound the three coefficient vectors \(Z_0,2a+Cb',[Db']_T\) separately. For each use the maximal row-sum norms of the two ordinary division maps by \(D\) and take one plus the sum of the resulting upper bounds, rounded up. All these rational matrices can be computed by polynomial arithmetic and linear algebra of dimension \(O(d)\); determinants, intermediate rationals, ceilings and final field coefficients have polynomial binary length.

The zeros \(1+2\cos(j\pi/(m+1))\) of \(D\) are positive-sign test sites. Choose \(\sigma\) by doubling until \(4q^2\sigma^2>4^{2d}(\|F_1\|_\infty+E(1+q\sigma)+1)\). At these sites \(W\ge1\), and geometric-series bounds for \(|Y|\le3\) make \(S^2\) dominate \(|F_1|+2W|R|\). Negative-sign sites are the \(m+1\) interlacing points \(1+2\cos((j+1/2)\pi/(m+1))\), where \(|D|\ge1\), and the two points \(-b\pm1/8\). Take \(\Lambda\) by doubling until
\[
  4q^2\Lambda^2>2^{10d}(b+1)^4\{\|F_1\|_\infty+q^2\sigma^2+
                         E(1+q\sigma)+E(1+q\sigma+q\Lambda)\}.            \tag{6}
\]
To check (6), divide (2) by \((c+4Y)(Y+b)^2D^2\). On the compact interlacing sites, \(Y+b\ge b-1\), \(c-4\le c+4Y\le c+12\), and (5) bounds the evaluations by their heights times \((d+1)3^d\). At \(-b\pm1/8\) one has \(|Y+b|=1/8,\ c+4Y\ge1/2,\ |Y|\le2b\) and \(|D|\ge(b-9/8)^m\ge(b/2)^m\). After division the terms from \(F_1,R,Q\) have at most \(b^4,1,b\) left, respectively, because \(d-2m=4\) and \(k-1-m=1\). Each fits the right side of (6), as does the \(S^2\) contribution. Thus the output is negative at every indicated negative site. The three sign changes from \(-c/4\) through \(-b-1/8,-b,-b+1/8\), the \(2m\) on interlacing sites, and the final crossing toward positive infinity give \(d\) distinct roots, all greater than \(-c/4\). This argument applies to the actual dependent trace law (2).

For support, take any factorization \(UV=n\) with \(U,V>1\) and a prime good for this split. The unit source has a planted \(G_0=A_0(P)+XB_0(P)\) with endpoints \(U,V\), positive signed critical value, and an eligible reduction \(J_q\) matching its orientation. All its endpoint, binary and clean residues have positive probability above. Its two trace polynomials occur as the actual sampled \(a,b'\), by the lift radius. For that draw \(Z_0\) is the residue of the integer polynomial \((F_{\rm plant}-F_1)/(2W)\). The three terms in (2) then already have degree at most \(d-3<r\) before taking their common remainder. Consequently the output field is the genuine global norm of \(G_0+S(P)+(2X-C)A(P)\), with the original integer factor values still exactly \(U,V\). The algorithm never uses those hidden operands to generate its observations.

Both doublings terminate at \((bqk)^{O(1)}\exp(O(d))\) and depend only on public bounds. The height is of this same order by coefficient convolution. The algorithm has expected polynomial bit cost at both radices, including all endpoint retries, the local irreducibility trial, and the returned integral witness. It supplies no global-split rate for the new joint law.
