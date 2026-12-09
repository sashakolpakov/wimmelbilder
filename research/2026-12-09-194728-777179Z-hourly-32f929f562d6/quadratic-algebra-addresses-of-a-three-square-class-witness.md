# Quadratic-algebra addresses of a three-square-class witness

Let \(R=\mathbb Z/n\) for odd \(n>1\). Supply units \(c_0,c_1,c_2\) and an address \(x_0\) for which \((x_0+s)/c_s\) is a unit square for \(s=0,1,2\). Put \(A=R[i]=R[T]/(T^2+1)\), with conjugation \(i\mapsto-i\). From this input we sample a point on an elliptic curve over \(A\), uniformly on an explicit finite coset conditioned on good reduction. Its address \(\xi=u+iv\) satisfies \((\xi+s)/c_s\in(A^\times)^2\). The algorithm returns \(u,v\) and three actual units \(z_s\in R\) satisfying
\[
             (u+s)^2+v^2=z_s^2\pmod n,\qquad 0\le s\le2.
\]
The expected bit work is polynomial in \(\log n\). Only \(x_0\) and the classes are needed, including when \(-1\) is a nonsquare at some prime of \(n\). A second sampler attains the least possible \(\gcd(v,n)\) with the same expected-work guarantee. The probability law on addresses in each construction is the projection of the stated conditional point law. [Elliptic construction over the base ring](exact-elliptic-orbits-of-a-three-square-class-witness.md) · [Gaussian orbit with a supplied root of minus one](gaussian-elliptic-orbits-of-a-three-square-class-witness.md)

## The coset and its sampling cost

Write \(t=x_0+1\), \(d=t^3-t\), and
\[
 E:\ Y^2=X(X-d)(X+d),\qquad P=(dt,d^2),\qquad I(X,Y)=(-X,iY).
\]
The unit \(d\) makes \(E\) smooth over both rings. The automorphism \(I\) fixes the origin and satisfies \(I^2=[-1]\). For every \(p^e\parallel n\), the algebra \((\mathbb Z/p^e)[i]\) is either the product of two copies of \(\mathbb Z/p^e\), or its unramified quadratic extension. This follows by reducing \(T^2+1\) at \(p\) and lifting its distinct roots in the split case. Call a point good when it reduces to a finite point with nonzero ordinate in every residue field of \(A\). The point \(P\) is good.

Take independent indices \(j,k\) uniform modulo \(H=\#E(R)\) and set
\[
              a=1+2j,\qquad b=2k,\qquad Q=[a]P+[b]IP.
\]
The integer \(H\) kills \(P\) and \(IP\), so \(Q\) is uniform on \(P+\langle 2P,2IP\rangle\) by constant fibers. The written indices can be drawn exactly without first computing \(H\). The bound \(H\le B=n^3\) follows from smooth reduction and \(\#E(\mathbb F_p)\le2p+1\). For each index take a power of two \(16B^4\le T<32B^4\) and put \(g=B^{-2}\). With probability \(1-g\) use a uniform integer in \([0,T)\). On the other branch factor \(n\) by trial division, compute \(H=\prod_{p^e\parallel n}p^{e-1}\#E(\mathbb F_p)\) by counting points at each prime, and use mass \((1/H-(1-g)q_h)/g\) at \(0\le h<H\), where \(q_h=(\lfloor T/H\rfloor+\mathbf 1_{h<T\bmod H})/T\). There are two constant blocks and \(|q_h-1/H|\le1/T\) ensures nonnegativity. Computing the fallback costs \(O(n\,\operatorname{poly}(\log n))\) bit work and the ordinary indices have \(O(\log n)\) bits. [Unknown-period index construction](exact-elliptic-orbits-of-a-three-square-class-witness.md#odd-multiples-including-nongenerators)

Retain \(Q\) when good. The sufficient condition \(\gcd(a^2+b^2,H)=1\) works in every residue field, since \(([a]-[b]I)([a]+[b]I)=[a^2+b^2]\) and \(2P\) has nonzero reduction everywhere. The norm is already odd. At every odd \(\ell\mid H\), the independent uniform pair \((a,b)\bmod\ell\) has nonzero norm with probability \((1-1/\ell)^2\) for \(\ell\equiv1\pmod4\), and \(1-1/\ell^2\) for \(\ell\equiv3\pmod4\). These events are independent over \(\ell\). The success probability is at least \((1+\log_2 H)^{-2}\), as \(\prod_{\ell\mid H}(1-1/\ell)\ge1/(1+\log_2 H)\) by ordering the distinct primes.

For retained \(Q\) put \(\xi=X(Q)/d-1\). The three square-class maps \(X-e\), \(e=d,0,-d\), on the elliptic group over each residue field take the same values on good \(Q\) and \(P\), since their difference is a double. Indeed these maps, extended at the two-torsion and at infinity, are homomorphisms to the square-class group by the chord identity. Unit squares lift over each local ring because 2 is invertible. Dividing by \(d\) gives the three asserted classes. At a split prime the two components thus give two admissible addresses over \(\mathbb Z/p^e\). At an inert prime the address lies in the unramified quadratic extension, and the base ring receives its three norms. [Base-ring square-class argument](exact-elliptic-orbits-of-a-three-square-class-witness.md#an-explicit-point-from-the-address) · [Bekker and Zarhin, divisibility by two over a field](https://arxiv.org/abs/1702.02255)

## A real-denominator addition formula and three square roots

Use the four rational two-torsion points \(\mathcal T=\{O,(0,0),(d,0),(-d,0)\}\). On a working coprime component of \(n\), store a point as \(T+C\) with \(T\in\mathcal T\) and \(C\) affine everywhere on that component. This includes the identity, represented by \(T+T\) for any nonzero \(T\in\mathcal T\). For a root \(e\) write \(\kappa_e=(e-f)(e-h)\), where \(f,h\) are the other two roots. Translating an affine point by \((e,0)\), whenever \(x-e\) is a unit, has the formula
\[
       x'=e+\frac{\kappa_e}{x-e},\qquad y'=-\frac{\kappa_e y}{(x-e)^2}.
\]
To add two stored base points, translate their first affine summand by some \(S\in\mathcal T\) so it stays finite and its abscissa differs from the second abscissa at every residue prime of the working component. At any one prime at most one choice sends it to infinity and at most two choices send it to either sign of the second point. The four translations have distinct reductions. Try the four choices, taking each on the prime powers where the two required denominators are units. For any real denominator \(w\) on modulus \(m\mid n\), the saturated gcd \(\gcd(m,w^L)\), \(L=\lceil\log_2(2n)\rceil\), separates the full prime powers on which \(w\) is a nonunit. Modular powering suffices. Evaluate the second test after the first succeeds. The ordinary chord is then defined over that component and gives a new affine summand. Update the torsion offset by adding the old offsets and subtracting \(S\). Retaining the refinements for subsequent operations leaves at most \(\log_2 n\) coprime components. Thus signed binary multiplication computes \([a]P=T_1+C_1\) and \([b]P=T_2+C_2\) over \(R\) in polynomial bit work.

For the final addition use the same procedure on \(C_1\) and \(IC_2\). The second abscissa is now \(-X(C_2)\in R\), so both unit tests are real and valid simultaneously on both branches of a split prime. The bound of three forbidden translations holds over an algebraic closure of the residue field. We obtain
\[
 U=C_1+S,\qquad V=IC_2,\qquad C=U+V,\qquad Q=T+C,\quad T=T_1+IT_2-S\in\mathcal T.
\]
Here \(U,V\) have real abscissae \(x_1,x_2\) with unit difference, \(\bar U=U\), and \(\bar V=-V\). The chord produces \(C\) affine over \(A\). As \(2Q=2C\), goodness is exactly the real test \(\gcd(\operatorname{Norm}(Y(C)),m)=1\) on every component. On success, all \(X(C)-e\) are units of \(A\). The translation formula above recovers \(Q\) even with its stored offset. Inverting an \(A\)-unit uses its conjugate and a real unit norm.

For each root \(e\) compute in the base ring
\[
       w_e=\frac{(x_1-e)(x_2-e)-\kappa_e}{x_1-x_2}.
\]
Then \(w_e^2=\operatorname{Norm}(X(C)-e)\). Indeed the conjugate pair of points is \(U+V,U-V\). In abscissae \(s_j=x_j-e\) the equation is \(y^2=s(s^2+3es+\kappa_e)\). Multiplying the chord-abscissa formulas gives \((X(U+V)-e)(X(U-V)-e)=(s_1s_2-\kappa_e)^2/(s_1-s_2)^2\). This polynomial identity after clearing the unit denominator holds also at \(s_1s_2=0\). If \(T=O\), retain the \(w_e\). If \(T=(f,0)\), replace them simultaneously by \(w'_f=\kappa_f/w_f\) and \(w'_e=(f-e)w_h/w_f\) for \(e\ne f\), with \(h\) the third root. The translation formula gives \(X(Q)-e=(f-e)(X(C)-h)/(X(C)-f)\) for those two roots. Hence the updated values square to \(\operatorname{Norm}(X(Q)-e)\). All three are units. For each \(s=0,1,2\), divide the updated value at \(e=(1-s)d\) by \(d\), and join the working components by CRT to obtain \(z_s\). These operations need no square-root oracle. A fixed chart-selection order makes the returned choices of square roots unambiguous for each run.

The root signs in this construction satisfy the exact identity
\[
          \prod_{s=0}^2(dz_s)=-\operatorname{Norm}(Y(Q)).
\]
To see the sign before translating by \(T\), take generic \(U,V\) on the elliptic curve in characteristic zero. The product of the three differential formulas shows that \(\prod_e w_e/(Y(U+V)Y(U-V))\) has square one in the function field of \(E\times E\). Let \(V\) tend to the origin. Each \(w_e\) tends to \(-(X(U)-e)\) and \(Y(U\pm V)\) tends to \(Y(U)\), giving the constant \(-1\). The cleared identity specializes everywhere the chord chart is defined. Indeed the polynomial ring in the two abscissae and \(d\), over \(\mathbb Z\), adjoined the two ordinates subject to their monic curve equations, is torsion-free and embeds in its characteristic-zero function field. Translating by \((f,0)\) multiplies both the product and the ordinate norm by \(\kappa_f^2/w_f^4\). Thus the sign survives all CRT choices. For conjugate coefficients one may negate the stored \([b]P\) with the same torsion offset, giving the same abscissae, chart choices, and three roots.

## Prescribing the least possible gcd of the imaginary coordinate

The ordinate \(Y(2P)\) is computed by one tangent, since \(2Y(P)\) is a unit. Define the public integer \(g_0=\gcd(Y(2P),n)\). For any good draw and \(p^j\mid n\), \(j\ge1\), let \(h_{p,j}\) be the order of \(P\) in \(E(\mathbb Z/p^j)\). It exceeds two and divides \(H\). We claim
\[
       p^j\mid v\quad\Longleftrightarrow\quad h_{p,j}\mid 2a\ \text{ or }\ h_{p,j}\mid 2b. \tag{1}
\]
Vanishing is equivalent to equality of the abscissae of \(Q\) and \(\bar Q\) over the local quadratic algebra. In the inert case that algebra is local. Two finite points of the same abscissa and with unit ordinates there are equal up to sign, because their ordinate ratio has square one and 2 is invertible. In the split case comparing in either component suffices, since conjugation interchanges the components. In both cases \(Q-\bar Q=2bIP\) and \(Q+\bar Q=2aP\). The order of \(P\) in the chosen component remains \(h_{p,j}\), by injectivity of base extension, and \(I\) is an automorphism. This proves (1). The alternatives are disjoint on a good draw because together they give \(2Q=O\) modulo \(p\).

As \(2P\) is finite, \(p^j\mid g_0\) precisely when \(2P=-2P\) modulo \(p^j\), or \(h_{p,j}\mid4\). Because \(b\) is even, (1) shows \(g_0\mid\gcd(v,n)\) for every good draw. To attain equality, consider the sufficient event that \(k\) is odd and \(ak(a^2+4k^2)\) is a unit modulo the odd part of \(H\). This gives good reduction by the norm test. No \(h_{p,j}\) with an odd prime factor can divide \(2a\) or \(2b\), and a power of two greater than two divides one of them exactly when it divides four. Thus (1) gives the *integer equality* \(\gcd(v,n)=g_0\), including its exponents.

The sufficient event has probability at least \((1+\log_2 H)^{-6}/2\). Indeed \(H\) is even, so \(k\) is odd with probability \(1/2\), independently of the residues at its odd primes. At an odd inert prime \(\ell\mid H\), requiring \(a,k\ne0\) already gives nonzero norm. At a split \(\ell\ge5\) the local fraction is \((1-1/\ell)(1-3/\ell)\), at least \((1-1/\ell)^6\) since \(1-3x\ge(1-x)^5\) for \(0\le x\le1/5\) by concavity of the difference. Multiplication over \(\ell\) gives the stated bound. The algorithm tests only goodness and the actual gcd equality. Rejection yields exactly the corresponding conditional coset law, with polynomial expected bit work. In particular it gives a unit imaginary coordinate whenever \(g_0=1\).

There is a deterministic check for the single coefficient \(1+2i\). If the reductions of \(P\) at every prime have order dividing neither \(4\) nor \(10\), this coefficient gives good \(Q\) and a unit \(v\). Failure of goodness would imply \(2(1+2I)P=O\) on one residue-field factor and hence \(10P=O\) there after applying \(1-2I\). Failure of \(v\) to be a unit on a good draw would imply order dividing four by (1). The two order exclusions can be checked with the same addition charts, using that a stored \(T+C\) reduces to the origin just when \(C\) reduces to \(T\). Alternatively the two constant-index division polynomials can be tested for coprimality to \(n\).

For a fixed-coefficient example take \(x_0=1\), classes \(1,2,3\), and \(P=(12,36)\) on \(E_6\). Over the rationals \(2P=(25/4,-35/8)\), and the chord for \(Q=P+I(2P)\) gives \(\xi=(-7031+840i)/5329\). The direct chart \(U=P,\ V=I(2P),\ T=O\) returns the three norm square roots \(-7081/5329,-1898/5329,-3723/5329\). Reduction gives these identities on every modulus coprime to \(6\cdot5329\). All four returned coordinates \(v,z_0,z_1,z_2\) are units when the modulus is also coprime to their numerators. For mixed coefficients in general, taking the point trace gives \(Q+\bar Q=[2a]P\). A choice of one split address in the base ring requires additional information. For example, if a written \(\xi=u+iv\) with \(v\) a unit is specialized to a base-ring value \(w\) by choosing a root of \(-1\) at every component, then \((w-u)/v\) recovers that root. The extension-valued sampler returns its two real coefficients and the three norm certificates directly.
