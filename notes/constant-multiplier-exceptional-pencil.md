# Enumerating degree-seven certificates with constant multiplier

Let \(a_1,\ldots,a_4\) be distinct integer nodes, \(L=\prod_i(x-a_i)\), and let \(f_0\) be monic of degree 18 with \(f_0(a_i)=N^2\ne0\). Put \(\kappa=288N\) and \(f_C=f_0+\kappa C L^2\). The coefficients and nodes are public. On the pencils satisfying the critical-value test below, one can compute a nonzero polynomial \(D\in\mathbb Q[C]\) of degree at most **65,536** containing among its roots every parameter with a certificate

\[
 H^2-cLG^2=f_C,\qquad H,G\in\mathbb Q[x],\quad
 c\in\mathbb Q^\times,\quad \deg H\le9,\quad \deg G\le7.
\]

Factoring \(D\) and checking its integer roots costs polynomially many bit operations in the written input with all displayed degrees fixed. The test can always be enforced by a bounded public change to the initial polynomial preserving the original node values, derivatives and coefficient congruences. Neither result gives a lower bound on the fraction of independent tag draws for which an admissible integer is found. The certificate uses the constant multiplier \(q=1\) in the original coordinate. [Original anchor calibration](simultaneous-original-anchors.md) · [Polynomial norm identity](elliptic-global-admission.md)

## Rational normalization

If the identity initially has a nonzero scalar times \(f_C\) on the right, evaluation at a node makes the scalar a rational square, which can be absorbed. In exact degree seven, let \(b=[x^7]G\ne0\) and \(a=[x^9]H\), allowing \(a=0\). Then \(a^2-cb^2=1\). For fixed \(c\ne0\), all points except \((-1,0)\) have the parametrization

\[
 t=b/(a+1),\qquad a=(1+ct^2)/(1-ct^2),\qquad b=2t/(1-ct^2).
\]

Here \(1-ct^2\ne0\) and \(t=0\) gives \((1,0)\). The two points with \(b=0\) belong to lower degrees when interpreting this leading-coefficient equation. With variable twist, dividing \(G\) by \(b\) instead gives monic \(G\) and twist \(a^2-1\). This normalization imposes no restriction to predetermined squareclasses.

For each pattern of signs choose the cubic interpolant \(R(a_i)=\pm N\) and put \(H=R+LW\), \(\deg W\le5\). Writing \(J=(H^2-f_0)/L\), the remaining exact equation is \(J-cG^2=\kappa C L\). Equivalently its remainder modulo \(L\) vanishes and its quotient by \(L\) is constant. These are simultaneous conditions on the lower coefficients and the four derivative tags. The leading conic alone does not solve them.

## The trace polynomial

Take the smooth completion \(E:v^2=L(x)\) with identity \(O=(a_1,0)\). The involution \(v\mapsto-v\) is elliptic negation, and the two points \(I_+,I_-\) over infinity are inverses. For a simple fiber, a geometric certificate, with coefficients in an algebraic closure, exists exactly when some choices of points \(P_i\) above the eighteen roots of \(f_C\) satisfy

\[
                         P_1+\cdots+P_{18}=O.
\]

Indeed, after absorbing \(\sqrt c\) into the second coefficient, the function \(H+vB\) has poles of order at most nine at each infinity. Its norm is \(f_C\), so it has precisely one zero above every root and poles of order exactly nine at both infinities. Its principal divisor gives the claimed sum. Conversely, a vanishing sum makes \(\sum_i(P_i)-9(I_+)-9(I_-)\) principal. A function with this divisor is regular on the smooth affine quartic and hence is \(H+vB\) with polynomial coefficients. Taking its invariant and anti-invariant parts preserves the pole bounds, giving \(\deg H\le9\) and \(\deg B\le7\). The norm has exactly the required roots, and scaling the function over the algebraic closure makes the norm monic.

Write \(d_j=a_1-a_j\) for \(j=2,3,4\) and expand \(\prod_{j=2}^4(1+d_j u)=A u^3+B u^2+D_1u+1\), with \(A\ne0\). The substitution \(u=1/(x-a_1),\ w=vu^2\) gives this cubic as \(w^2\). Therefore \(U=Au+B/3,\ V=Aw\) gives a short Weierstrass model over \(\mathbb Q\). The finite root coordinates \(u_i\) of a fiber have monic polynomial

\[
                  N^{-2}u^{18}f_C(a_1+1/u).
\]

Its coefficients are affine in \(C\). The transformed coordinates \(U_i\) have the same property, since the affine transformation is fixed and invertible. Write \(e_j(C)\) for their elementary symmetric functions, read directly from this second monic polynomial.

On the short Weierstrass model compute the eighteenth summation polynomial \(S_{18}\) by successive resultants. It is symmetric, has degree \(d=2^{16}\) in each coordinate, and vanishes exactly when some points at the specified finite coordinates have sum zero. Write \(S_{18}=\Psi(e_1,\ldots,e_{18})\). Then \(\deg\Psi\le d\). Indeed, to remove a leading monomial of partition \(\lambda\), subtract a scalar multiple of \(\prod_j e_j^{\lambda_j-\lambda_{j+1}}\). This product has ordinary degree \(\lambda_1\le d\) in the elementary functions, and its expansion has each coordinate degree at most \(d\), preserving the bound throughout the symmetric reduction. Thus

\[
                      D(C)=\Psi(e_1(C),\ldots,e_{18}(C))
\]

has degree at most 65,536. It can be computed using only rational arithmetic and no roots of \(f_C\) or of private tags. All resultants, symmetric polynomial reductions, and coefficient arrays have sizes bounded solely in terms of 18. The number of arithmetic operations is bounded independently of coefficient heights, so the bit work is polynomial in the written input. The fixed symbolic costs can be very large. [Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*, §2, Theorem 1](https://eprint.iacr.org/2004/031.pdf)

## When is the eliminant nonzero?

The rational function \(\phi=-f_0/(\kappa L^2)\) has poles of orders two at the four nodes and ten at infinity. Its finite critical points are the roots of

\[
             P=f_0'L-2f_0L',\qquad \deg P=21.
\]

None of them is a node. The polynomial \(R(z)=\operatorname{Res}_x(P,f_0+\kappa zL^2)\) has degree 21 in \(z\). Its leading coefficient is nonzero because \(P\) and \(L\) are coprime. Test whether \(R\) is squarefree. This holds precisely when all 21 finite critical points are simple and have distinct images.

Assume the test passes and work over \(\mathbb C(C)\). The branch permutation around a finite critical value is a transposition. Loops around all finite critical values generate the fundamental group of the punctured affine line, and the inverse of their product winds around infinity. The degree-18 root cover is connected since its source is the projective line with finitely many points removed. Consequently the group on the eighteen roots is a transitive group generated by transpositions, hence is \(S_{18}\).

Consider the composite \(E\to\mathbb P_x^1\to\mathbb P_C^1\). Over a generic point its monodromy is a group of signed permutations of the eighteen inverse pairs. Its projection to their indices is the full group already computed. Above infinity in the \(C\)-line the local cycles on the 36 points have lengths four at the four nodes and ten at each of \(I_+,I_-\). The tenth power of a loop around infinity fixes all eighteen indices and exchanges the two points on precisely eight of them. Conjugating gives flips on every eight-element subset. Taking the product of two such flips with seven shared indices gives the simultaneous flip on any chosen pair.

If some lifts satisfied \(\sum_iP_i=O\) over the algebraic closure of \(\mathbb C(C)\), applying the flip on each pair of indices \(i,j\) would yield \(2P_i+2P_j=O\) for every distinct pair. Considering three distinct indices implies \(4P_i=O\) for all of them. The coordinates of every point in \(E[4]\) are constant, whereas \(C=\phi(x_i)\) is transcendental. This proves \(D\ne0\).

## Enforcing the critical-value condition

If desired, first change the base polynomial to \(f_{0,k}=f_0+\kappa kxL^2\) for a public integer \(0\le k\le1560\). This changes the rational map to \(\phi_k=\phi-kx\) and its derivative numerator to \(P_k=P+\kappa kL^3\). A repeated finite critical point requires \(\phi''=0\) and \(k=\phi'\) there. Only finitely many \(k\) occur, since \(\phi''\) has poles. For collisions of distinct finite critical values consider \(u=\phi'(x),\ v=\phi(x)-x\phi'(x)\). The parametrization \(x\mapsto(u,v)\) is birational onto its image. Indeed, \(u\) is nonconstant and \(v\) is separable algebraic over \(\mathbb C(u)\), so its derivative \(dv/du\) belongs to \(\mathbb C(u,v)\). The chain rule gives \(dv/du=-x\). The resulting rational inverse exists away from finitely many points, so only finitely many slopes \(k\) arise from coinciding pairs.

Now \(R_k(z)=\operatorname{Res}_x(P_k,f_{0,k}+\kappa zL^2)\) has total degree at most \(18+21=39\) in \((k,z)\) by its Sylvester determinant. Its leading coefficient in \(z\) is independent of \(k\) and nonzero since \(P_k\equiv P\pmod L\) and its leading coefficient in \(x\) is fixed. The nonzero discriminant in \(z\) is therefore a polynomial of degree at most \(40\cdot39=1560\) in \(k\). At least one of the stated 1,561 integers passes. Testing them in order, starting with zero, costs polynomial bit work.

The change preserves the leading coefficient, the exact values and first derivatives at all nodes, and the source coefficient congruences modulo \(N,32,9\). In particular shifted Eisenstein irreducibility persists for every integer \(C\). Testing a tilted pencil explores its own exceptional coefficients. The original pencil is covered whenever its critical-value test passes, or directly whenever its computed \(D\) is nonzero.

## Checking integer roots

Compute the rational linear factors of \(D\) and retain their integer roots. At each candidate check the source's real positivity by exact real-root counting. Apply the rational-squareclass reader to \(L(\alpha)\) in \(\mathbb Q[x]/(f_C)\). Every rational certificate in this bounded sector passes that reader. Acceptance gives the actual global square root required by the source, including when some other polynomial representation is returned. All candidate selection and checks use public values. If several candidates pass, selecting the first by a public rule preserves the full conditional private-root fibers. Each such admitted trial splits with probability \(1/2\). The polynomial root list can be empty. [Rational-squareclass test and specialization](rational-twist-admission.md)

For an exact test of this bounded representation itself, enumerate the admissible twist squareclasses. On the nonsquare branch the cited reader's quadratic subfields outside \(K\) give all of them. Indeed any \(c\) with \(y^2=cL(\alpha)\) has \(\sqrt c=y/\sqrt{L(\alpha)}\) in the quadratic extension, outside \(K\). If \(L(\alpha)\) is already a square in \(K\), take the trivial class and the quadratic subfields of \(K\). For each resulting \(y\), solve the eighteen rational linear equations \(H(\alpha)=yG(\alpha)\) in the ten coefficients of \(H\) and the eight of \(G\). A nonzero solution has \(G\ne0\). Its polynomial norm is nonzero because \(L\) has simple roots, has degree at most eighteen, and is divisible by the irreducible \(f_C\). The scalar quotient is a nonzero rational square by evaluation at any node. Scaling gives the normalized norm identity. Exact degree seven can be required by checking that the kernel contains a vector with nonzero \([x^7]G\).

## Independent tags in the canonical reduction

For the original high-coefficient law, at each prime \(s\mid N\) one has \(\bar f_C=\bar L Q_T\), where \(Q_T=x^{14}+T(x)\) for a cubic \(T\). This holds for every integer \(C\), including after the tilt above. The four independent unit-square tags determine \(T\) injectively by interpolation at the nodes. Conditional on the nodes, the two prime components are independent. Assume \(s>14\) and distinct reduced nodes. A smaller prime divides a fixed trial-division bound. [Source reduction and Gauss normalization](degree-six-anchor-obstruction.md)

For any rational norm witness with \(q=1\), the Gauss valuation of \(H\) is nonnegative, and \(cG^2\) is integral. Indeed, negative leading valuations would have to cancel since \(f_C\) is monic integral, forcing the residue of \(L\) to be a scalar times a square in \(\mathbb F_s(x)\). Its simple roots rule this out. The reduction of \(cG^2\) is a scalar times a polynomial square, nonzero since \(\bar f_C\) has simple zeros at the nodes. Absorb a square root of this scalar over \(\overline{\mathbb F}_s\). The norm now has the form \(h^2-\bar L b^2=\bar L Q_T\). On the separable locus, the four node zeros give exactly all of \(E[2]\), summing to \(O\). The remaining fourteen points must sum to \(O\), since the pole divisor is \(9(I_+)+9(I_-)\).

For these fourteen roots form the transformed elementary functions as above and evaluate \(S_{14}\). The normalizing coefficient is \(Q_T(a_1)\). Multiplying by \(Q_T(a_1)^{4096}\) gives a polynomial of degree at most 4096 in the four coefficients of \(T\), since the numerator and denominator of each elementary function are affine in those coefficients. The omitted locus \(Q_T(a_1)=0\) is impossible for the unit tags. The discriminant of the monic degree-fourteen \(Q_T\) has degree at most 26 in those coefficients. The summation polynomial criterion also holds on short Weierstrass models in characteristic greater than fourteen. [Diem, *On the discrete logarithm problem in elliptic curves*, §§2–3](https://doi.org/10.1112/S0010437X10005075)

To show the summation polynomial is nonzero after substitution, work over the rational function field of the four coefficients with algebraically closed constants of characteristic \(s\). At the generic point of the hyperplane \(Q_T(a_2)=0\), exactly one root meets a node, and that root is simple. Indeed, on this hyperplane \(Q_T/(x-a_2)\) has a freely variable constant term, contributed by the coefficient of \(x\) in \(T\) with the other nonconstant coefficients fixed. Its derivative has leading coefficient 13, so the generic quotient is separable. It generically avoids each of the four nodes. The polynomial root cover is consequently unramified at this hyperplane. In a strict henselization its fourteen roots are integral and pairwise distinct modulo the uniformizer. The identity \(Q_T(a_2)=\prod_i(a_2-x_i)\) shows that \(L(x_i)\) has valuation one for the root meeting \(a_2\), and valuation zero for every other root. The lifts of these other roots are unramified because the residue characteristic is odd. Inertia for the lifted cover flips exactly the one meeting root. Any generic signed sum equal to a fixed constant point would therefore force that moving point to have order two. Its coordinate is transcendental, a contradiction.

Including the discriminant locus, at most \((4096+26)s^3\) cubic coefficient vectors can pass. Divide by \(((s-1)/2)^4\) possible equiprobable tag vectors. The two necessary conditions involve only their respective prime components. Consequently the probability of finding any adaptive integer \(C\) with a rational degree-seven constant-multiplier witness is \(O(1/N)\) for each fixed input satisfying the source hypotheses.

The full constant-multiplier bounds \(\deg H\le10,\deg G\le8\) have the same rate. At each infinity the reduced function has order of pole at most ten, and the orders sum to eighteen because its norm is monic of degree eighteen. The possible signed traces are now \(O,2I_+,-2I_+\). When \(2I_+\ne O\), append its single fixed Weierstrass coordinate to the fourteen variable ones in \(S_{15}\) and clear denominators as before. This additional polynomial of degree at most 8192 detects either sign of the nonzero target and is nonzero by the same single flip. When \(2I_+=O\), the preceding degree-4096 test suffices. This corollary concerns the source probability. The 65,536-candidate compiler above concerns the bounded degrees nine and seven.
