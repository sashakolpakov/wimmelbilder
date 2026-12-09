# The joint splitting field of two halving quartics and the public \(N\)-power test

Use the one-parameter elliptic curve with \(D=(r-1)(r^2+1)\) and the marked points with abscissas \(0,D\). Over the geometric parameter field the splitting field of their two halving quartics has group \((\mathbb F_2^2)^2\rtimes S_3\), of order 96. Its abelianization records just the sign of the permutation of the three nonzero points of order two. At a prime with exactly one rational nonzero point of order two, the split and nonsplit halving cases have the same sign.

At a *known* prime \(\ell\) the cases are distinguished by the degree of a polynomial gcd using the \(\ell\)-power map. The public \(N\)-power map at \(N=pq\) can be evaluated at comparable bit cost. For every fixed \(p\in[X,2X)\), averaged over the other prime \(q\ne p\) in the whole dyad and the uniform local parameter, the probability on good reductions that the \(N\)-power of even one root is a root of either designated quartic is at most \(X^{-1+o(1)}\). This estimates the specified power tests for the actual parameter law.

## Equations of the two covers

In the public integral model \(V^2-rDV=U(U-D)(U+r)\), the original points are \(P=(0,0)\) and \(Q=(D,0)\). Complete the square with \(y=V-rD/2\), giving
\[
 y^2=f(U)=U^3+aU^2+bU+c,\qquad
       a=r-D,\quad b=-rD,\quad c=r^2D^2/4.
\]
For an affine point \(R\) of abscissa \(Z\) with nonzero ordinate, the tangent formula gives
\[
 x(2R)=\frac{\phi(Z)}{4f(Z)},\qquad
 \phi=f'^2-4(a+2Z)f=Z^4-2bZ^2-8cZ+b^2-4ac.
\]
The monic quartics for the two targets are therefore
\[
 \begin{aligned}
 H_P(Z)&=Z^4+2rDZ^2-2r^2D^2Z+r^4D^2(r-1),\\
 H_Q(Z)&=H_P(Z)-4D f(Z).
 \end{aligned}
\]
Here \(b^2-4ac=r^2D^2(1-r+D)=r^4D^2(r-1)\), whereas \(H_Q(0)=-r^2D^2(r-1)\). On the good open set \(2rD\ne0\) and \(f\) is separable. No root of \(f\) is a root of either quartic, by the formula for \(\phi\). Neither target is a point of order two. The four halves of either target have distinct abscissas since two points with the same abscissa are equal or negatives. For each abscissa exactly one of the two signs doubles to the given target, so the coordinates of its half and its abscissa have the same field of definition. [Original family and source gates](two-horizontal-lines-on-one-elliptic-curve.md)

## Joint geometric monodromy

Let \(k\) be algebraically closed of characteristic zero or sufficiently large positive characteristic, \(K_0=k(r)\), \(V_2=E[2]\simeq\mathbb F_2^2\), and \(K_2=K_0(E[2])\). Take a root \(\alpha\) of \(f\), put \(K_1=K_0(\alpha)\), and let \(w\) be the discriminant of \(4f\). The preceding cubic calculation proves geometric irreducibility of \(f\) and independence in \(K_1^\times/K_1^{\times2}\) of
\[
                          u=-\alpha,\qquad v=D-\alpha,\qquad w.
\]
Thus \(K_2=K_1(\sqrt w)\) has Galois group \(S_3\) over \(K_0\), acting as \({\rm GL}_2(\mathbb F_2)\) on \(V_2\). Each of \(u,v,uv\) remains nonsquare over \(K_2\): the only classes of \(K_1\) that become squares in the quadratic extension are \(1,w\). [Cubic irreducibility and the three distinguishing places](two-horizontal-lines-local-two-characters.md)

Let \(L\) split both quartics over \(K_0\). It contains the coordinates of all halves and hence all \(V_2\), by taking differences. Choose one half \(R\) of \(P\) and one half \(S\) of \(Q\). Every element of \({\rm Gal}(L/K_0)\) acts on the two fibers by translations with the same linear part in \(S_3\). This action embeds the group in \((V_2\oplus V_2)\rtimes S_3\), surjecting onto \(S_3\). Its translation kernel \(W={\rm Gal}(L/K_2)\subset V_2\oplus V_2\) is an \(\mathbb F_2\)-subspace stable under diagonal \(S_3\).

If \(T\) is \(P,Q\), or \(P+Q\), then \(x(T)-\alpha\) is nonsquare in \(K_2\). For \(P,Q\) these are \(u,v\). The third point on \(V=0\) has abscissa \(-r\), giving \(x(P+Q)=-r\); the equation \(f(\alpha)=0\) yields \(uv(-r-\alpha)=r^2D^2/4\). None of these targets can be doubled from a point of \(E(K_2)\). Indeed after translation by \(\alpha\) the elliptic equation is \(y^2=X(X^2+AX+B)\), and \(X(2R)=(X(R)^2-B)^2/(4y(R)^2)\) for a finite double at such a target.

Both projections of \(W\) are nonzero, since a zero projection would make a half of that target rational over \(K_2\). Both are therefore surjective by irreducibility of \(V_2\). If \(W\) contains the full second summand, surjectivity onto the first gives \(W=V_2^2\). Otherwise its intersection with the second summand is zero, again by irreducibility. In that case \(W\) is the graph of an \(S_3\)-equivariant automorphism of \(V_2\). Such an automorphism is the identity: it commutes with all permutations of the three nonzero vectors. Then \(W\) fixes \(R+S\), which would give a \(K_2\)-rational half of \(P+Q\), already excluded. It follows that \(W=V_2^2\). Counting the quotient and kernel gives \(16\cdot6=96\), the full affine group displayed above.

The commutators with a three-cycle generate each translation summand since a three-cycle has no nonzero fixed vector in \(V_2\). Abelianizing leaves \(S_3^{\rm ab}\simeq\mathbb Z/2\). In particular the only nontrivial abelian subextension of \(L/K_0\) is the quadratic discriminant field.

## Known-prime and composite-power calculations

When the cubic has exactly one root modulo a good prime \(\ell\), Frobenius acts on \(V_2\) by a transposition of its three nonzero vectors. On the four halves it acts by an affine map with that linear part. If this map has a fixed point, it has exactly two, and its cycle type is \((1,1,2)\). If it has no fixed point, it is a four-cycle: the other possible fixed-point-free type is a double transposition, which has trivial linear part in the action on the four-element affine plane. Thus for either target \(T\)
\[
  \deg\gcd(H_T,Z^\ell-Z)=
  \begin{cases}
   2,&T\in2E(\mathbb F_\ell),\\
   0,&T\notin2E(\mathbb F_\ell).
  \end{cases}
\]
This calculation takes \(O(\log\ell)\) field multiplications by repeated squaring in the quartic algebra. For unknown primes \(p,q\mid N\), one can compute \(Z^N\) modulo the monic \(H_T\) over \(\mathbb Z/N\) in \(O(\log N)\) ring multiplications. The determinant of multiplication by \(Z^N-Z\), or by \(H_{T'}(Z^N)\) for \(T'\in\{P,Q\}\), computes the corresponding resultant with bounded additional work. At local \(p\) its vanishing means exactly that \(z^N=z\), or \(z^N=z'\) for some root of the designated target quartic and some root \(z\) of \(H_T\).

To count these coincidences, fix \(p\in[X,2X)\). All roots of either good quartic lie in \(\mathbb F_{p^{12}}^\times\), since the possible irreducible degrees are \(1,2,3,4\) and both constant terms are nonzero. Fix any \(z\) in this group. As polynomials in the parameter \(r\), \(H_P(z)\) has degree eleven with leading coefficient \(1\), and \(H_Q(z)\) has degree nine with leading coefficient \(-1\). For \(H_Q\) use its constant term above; its other coefficients in \(Z\) have \(r\)-degree at most eight. Hence there are at most eleven possible parameters for this particular root in either specified quartic. Under a uniform raw \(r\bmod p\),
\[
 \mathbb E_r\!\left[{\bf1}_{\rm good}
       \sum_{H_T(z)=0}\frac1{\operatorname{ord}(z)}\right]
 \le \frac{11}{p}\sum_{d\mid p^{12}-1}\frac{\varphi(d)}d
 \le \frac{11}{p}\tau(p^{12}-1)=X^{-1+o(1)}.
\]
This uses the cyclic multiplicative group of the finite field and the elementary divisor bound.

Freeze the good local parameter, a root \(z\) of \(H_T\) of order \(d\), and one target root \(z'\). Since \(p\nmid d\), the condition \(z^{pq}=z'\) selects at most one residue class of \(q\bmod d\), including the case \(d=1\). Its probability over primes \(q\ne p\) in \([X,2X)\) is \(O((\log X)(1/X+1/d))\), by counting all integers in that class and dividing by the number of partner primes. There are at most four candidates for \(z'\). Summing over \(z,z'\) and applying the displayed mean proves the \(X^{-1+o(1)}\) estimate; the test \(z'=z\) is included. The estimate uses raw CRT sampling, so requiring a good reduction also at the partner prime only shrinks the event. Symmetry gives the same bound for a hit at either prime averaged over distinct prime pairs. The order-96 theorem and the positive density of halving patterns concern the geometric source. This last estimate concerns only the declared public power comparisons.
