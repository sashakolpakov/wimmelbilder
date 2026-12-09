# A rational conic point from the two three-square representations

Let \(N=pq\), with distinct primes \(p,q\ge5\). Use the successful parent record in the [unconditional half-height source](unconditional-half-height-three-square-root-source.md). It has \(s\in\{2N,6N\}\), \((Lh,s)=1\), \(L\equiv-h^2\pmod s\), and an integral positive binary Gram matrix
\[
 G=\begin{pmatrix}L&T\\T&D\end{pmatrix},\qquad LD-T^2=s.
\]
Its reduced primitive vector \(v=(i,j)\) has squared length \(A\le\sqrt{8N}\), with \((A,N)=1\). The private scalar is \(R=(Li+Tj)/h\bmod N\), with \(R^2=-A\bmod N\). The record also gives a public primitive \(t\in\mathbb Z^3\) of squared length exactly \(A\). Let \(\beta\) be a shortest nonzero vector of \(K_t=t^\perp\cap\mathbb Z^3\), of squared length \(B\le2\sqrt{A/3}<N\). If \((B,N)>1\), this gcd is a proper factor. Assume henceforth \((B,N)=1\).

The nested congruences do pay for two local roots. Extend \(v\) to a basis of the parent binary form. Its Gram matrix has off-diagonal entry \(g\) with \(g^2=-s\bmod A\). Extend \(\beta\) to a basis of \(K_t\). Its Gram determinant is \(A\), so its off-diagonal entry \(b\) satisfies \(b^2=-A\bmod B\). The child scalar \(c\) satisfies \(c^2=-B\bmod A\) by the parent source. Consequently \((gc)^2=sB\bmod A\). These identities apply even when the child coefficients have common factors. They describe the child moduli in the conic below. The argument that follows also computes a rational point and its exact scalar at the original modulus.

## Constructing an oriented point

Let \(K\) have basis \(e_1,e_2\) of Gram matrix \(G\), and let \(e_3\) be perpendicular to \(K\) with squared length \(s\). Adjoin \((-Te_1+Le_2+he_3)/s\) to \(K\perp\mathbb Ze_3\). Its inner products with the three basis vectors are \(0,1,h\), and its squared length is \((L+h^2)/s\). Its order modulo the original lattice is \(s\) because \(h\) is a unit modulo \(s\). The resulting integral positive ternary lattice has determinant one. Compute a basis by integer Hermite normal form after clearing denominators. Integral ternary reduction identifies this lattice with \(\mathbb Z^3\) in polynomial bit time, as in [Pollack–Schorn, Proposition 2](https://www.pollack-math.net/finding3squares-6.pdf). Choose the orientation of the identification so that \(e_1\times e_2=e_3\). Both \(e_1\times e_2\) and \(e_3\) lie on the normal line and have length \(\sqrt s\). Write \(W_0=e_3\) and \(t_0=ie_1+je_2\) in these integral coordinates.

In the ambient integral lattice the gluing gives \(Le_2\equiv Te_1-hW_0\pmod s\). Set \(U=Li+Tj\). The vector identity
\[
             W_0\times t_0=Ue_2-(Ti+Dj)e_1
\]
and the determinant identity give \(L(W_0\times t_0)\equiv-hU W_0\pmod s\). In particular \(W_0\times t_0\equiv R W_0\pmod N\).

Construct a rational orthogonal transformation \(O\) taking \(t_0\) to \(t\). For nonzero \(z\) put \(H_z=I-2zz^{\mathsf T}/(z\cdot z)\). Both \(H_{t_0-t}\) and \(-H_{t_0+t}\) have the required action when defined. Their candidate denominators \(D_\pm=\|t_0\pm t\|^2\) satisfy \(D_++D_-=4A\). If \((D_-,N)=1\) use the first transformation. A proper gcd returns a factor. If \(N\mid D_-\), including \(D_-=0\), then \((D_+,N)=1\) and the second transformation applies. This covers \(t_0=\pm t\) as well. The chosen matrix has denominators prime to \(N\). Put \(W=OW_0\) and \(\varepsilon=\det O\).

Compute the rational coordinates in polynomial bit time from the private record and the public vectors.
\[
 X_0=W\cdot\beta,\qquad Y_0=W\cdot(t\times\beta)/A,
 \qquad X_0^2+A Y_0^2=sB.
\]
Indeed, \(W\in t^\perp\) has squared length \(s\), and the perpendicular basis \(\beta,t\times\beta\) of this rational plane has squared lengths \(B,AB\). The coordinates \(X_0,Y_0\) have denominators prime to \(N\). Modulo either input prime, one vanishes if and only if both vanish, by the conic equation and \((A,N)=1\). Their simultaneous vanishing would force \(p^2\mid sB\) or \(q^2\mid sB\), impossible on the unit branch. Define \(a_0=X_0/Y_0\bmod N\). The transformation rule for cross products gives \(W\times t=\varepsilon R W\bmod N\). Dotting with \(\beta\) yields \(A Y_0=\varepsilon R X_0\bmod N\), so
\[
                               a_0=-\varepsilon R\pmod N .
\]
Consequently this constructed point carries the private orientation. The four-root guarantee in the source conditions on its original public record.

## Every rational parameter and its two local signs

Write \(j_A=\sqrt{-A}\), and choose coprime integers \(u,v\), up to an overall sign. In the convention used here the rational point with this parameter is
\[
  X+Yj_A=(X_0+Y_0j_A)\frac{u+v j_A}{u-v j_A}.
\]
This gives every rational point of \(X^2+AY^2=sB\) because the quotient of two elements of this norm has norm one. If \(z\bar z=1\) with \(z\ne-1\), then \(z=(1+z)/(1+\bar z)\). The ratio \(j_A/\bar j_A=-1\) supplies the remaining value. Clearing rational coordinates gives primitive integral projective coordinates \((X':Y':Z')\) on \(X'^2+AY'^2=sB Z'^2\). Every rational projective point has \(Z'\ne0\) by positivity.

Fix \(\ell\in\{p,q\}\). Hensel lifting gives a unit \(\rho\in\mathbb Z_\ell\) with \(\rho^2=-A\) and \(\rho=a_0\bmod\ell\). This lift is used only to prove the sign formula. At the two embeddings \(j_A\mapsto+\rho,-\rho\), the valuations of \(X_0+Y_0j_A\) are \((0,1)\). The first component is \(2a_0Y_0\bmod\ell\), the second vanishes, and their product \(sB\) has valuation one. Put
\[
 k= v_\ell(u+\rho v)-v_\ell(u-\rho v).
\]
The two parameter entries cannot both vanish modulo \(\ell\), by primitivity of \((u,v)\) and invertibility of \(2\rho\). Neither is zero in \(\mathbb Q_\ell\) because \(u^2+Av^2>0\). The parameterized point now has component valuations \((k,1-k)\). They differ, and their minimum is at most zero. In primitive projective coordinates a common shift of the two valuations makes this minimum zero. This follows since the change from \((X,Y)\) to \((X+\rho Y,X-\rho Y)\) is invertible over \(\mathbb Z_\ell\), and the affine third coordinate is one. Exactly one component then vanishes modulo \(\ell\), so \(Y'\) is a unit even when \(Z'\) is divisible by \(\ell\). If \(k\le0\) the second vanishes, giving \(X'/Y'=a_0\bmod\ell\). If \(k\ge1\) the first vanishes, giving \(X'/Y'=-a_0\bmod\ell\). The latter occurs precisely when \(\ell\mid u+a_0v\).

Thus a mixed sign between the two input primes occurs exactly when
\[
                          1<\gcd(N,u+a_0 v)<N .
\]
The gcd is independent of the choice of integer representative of \(a_0\). It can be evaluated before computing the new rational point. This equivalence includes projective points requiring a nonunit affine denominator at one or both primes. It gives no frequency estimate for a procedure choosing useful parameters and no bound on other factor exits.
