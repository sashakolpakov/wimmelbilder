# Rational unit vectors with prescribed residues at ramified primes

Local research discussion. Let \(n>0\), let \(M>1\) be an odd divisor of \(n\) coprime to 15, and let \(a,b>0\) be rationals whose numerators and denominators are units modulo \(M\). Put \(K=\mathbb Q(\theta)\), \(\theta^2=-n\), and use the written order \(\mathbb Z[\theta]\), including at primes whose square divides \(n\). From these data there is an expected polynomial bit time construction of \(x,y\in K\), integral in the written order localized away from denominators sharing a prime with \(M\), satisfying
\[
a x\bar x+b y\bar y=1.
\]
If an affine solution modulo \(M\) in the written order is supplied, the algorithm attains that very residue for each of the four rational coordinates. Only elementary local quadratic algebra, a unit modular norm algorithm and one unrestricted five-variable rational point are needed. This gives a determinant-one change of basis preserving the written lattice at each prime dividing \(M\). [Five-variable point algorithm](/tmp/five-variable-isotropy-from-a-two-prime-border-and-a-binary-discriminant-form-discussion.md), [unit modular norm algorithm](/tmp/mixed-and-ramified-quadratic-stability-in-hurwitz-lattices-discussion.md).

## Repairing an arbitrary rational point

Choose a positive common denominator \(s\) of \(a,b\) prime to \(M\), and set \(Q=s\operatorname{diag}(a,na,b,nb,-1)\). The coordinate order is \(x_0,x_1,y_0,y_1,t\). Use the five-variable algorithm to obtain a primitive integral zero \(P\) of \(Q\). Neither primitivity nor isotropy alone makes its last coordinate a unit. Write \(D\) for the entire part of \(\gcd((QP)_i)\) supported on the primes of \(M\). It is obtained without identifying them by successively dividing out the gcd with \(M\) until the remaining gcd equals one. The integral functional \(L=(QP)/D\) is nonzero modulo every prime of \(M\). Set \(B=MD\).

We sample an affine point \(w=(u,v,z,h,1)\) modulo \(B\). Choose \(v,h\) independently uniformly and solve
\[
 u^2+(b/a)z^2=(1-na v^2-nb h^2)/a\pmod B .
\]
Every denominator here is a unit, as is the right hand side since all primes of \(B\) divide \(n\). The modular norm algorithm returns a point. Multiply \(u+\omega z\), \(\omega^2=-b/a\), by \(U/\bar U\) for an independently uniform unit \(U\) of this quadratic algebra over \(\mathbb Z/B\). Sampling by rejection costs polynomial expected time. Indeed at odd \(p\) the unit density is at least \((1-1/p)^2\), and the product of these lower bounds is inverse polynomial in the bit length. The map \(U\mapsto U/\bar U\) is onto the norm-one group. Locally, for a norm-one element \(H\), \(1+H\) serves as \(U\) if it is a unit. Otherwise \(H=-1\) modulo the maximal residue prime in the inert case or in both residue factors in the split case. Then use \(1-H\) to represent \(-H\) and use \(\omega/\bar\omega=-1\). CRT gives the global assertion. The norm fiber is a torsor for this group, so the resulting law is exactly uniform conditional on \(v,h\). This argument applies at every power of a prime. The reduction of this uniform fiber to its fiber modulo \(p\) is uniform as each nonsingular binary norm point has exactly \(p\) lifts per power with fixed right side.

For each \(p\mid M\) the two free coordinates are uniform and the pair \(u,z\) is uniform on the nonsingular affine conic \(a u^2+b z^2=1\) of size \(p\pm1\). These choices are independent at distinct primes. Any nonzero homogeneous linear functional on the five coordinates vanishes on the sampled affine chart with probability at most \(2/(p-1)\). A nonzero free-coordinate coefficient gives \(1/p\); otherwise a nonconstant line cuts this nonsingular conic in at most two points. A nonzero constant has no zeros.

Require \(L^tw\) to be a unit modulo \(M\). When the supplied affine target is \(T\), take any integral lift with last coordinate one, and require also \((QT)^tw\) to be a unit. The latter functional is nonzero at every prime of \(M\) because its last coefficient is \(-s\). The probability of meeting both tests is at least \(\prod_{p\mid M}(1-4/(p-1))\). Listing the distinct primes in increasing order, \(p_i\ge 2i+5\); the bound is consequently at least \(2/((k+1)(k+2))\) when \(k=\omega(M)\). Both unit tests are ordinary gcds. Redraw \(w\) until they pass.

Use any integral lift of the accepted \(w\) with last coordinate one. With \(q(w)=w^tQw\), form
\[
 P_1=\big(q(w)P-2(P^tQw)w\big)/D.
\]
The numerator is divisible by \(D\) since \(B\mid q(w)\) and \(D\mid(QP)_i\). The quadratic identity \(q(q(w)P-2(P^tQw)w)=q(w)^2q(P)\) gives exact isotropy, also when \(q(w)=0\). Modulo \(M\) we have \(P_1=-2(L^tw)w\). Its last coordinate is a unit, giving the first assertion after affine normalization. For the supplied-target version put
\[
 P_2=q(T)P_1-2(P_1^tQT)T .
\]
Here \(M\mid q(T)\) and \(P_1^tQT\) is a unit. Thus \(P_2\) is isotropic and is a unit multiple of \(T\) modulo \(M\), with unit last coordinate. Dividing by that coordinate achieves the four prescribed residues exactly.

The input has fixed rank. \(D\) is bounded by the size of the coordinates of \(QP\), sampling occurs modulo \(MD\), and the two reflections take polynomially bounded integer products. Output bit lengths are linear in the fixed-rank input bit lengths when compact residue lifts are used. The restriction on the small primes gives the stated simultaneous avoidance estimate; in a factor search those primes can be tested directly.

## Integral local changes of basis

The two columns \((x,y)^t\) and \((-b\bar y,a\bar x)^t\) have determinant one and transform the original diagonal to \((1,ab)\). The transformation and its inverse are integral in the written local orders at the primes of \(M\). Applying the construction at each node of a product tree achieves \((1,\ldots,1,\prod a_i)\) for any number of positive unit coefficients. Prescribed local first columns at a node can depend on the previous public outputs. Node coefficients are products of subsets of the original coefficients, and the larger matrices are assembled through logarithmically many product-tree levels, giving polynomial total bit cost. The last scalar retains the determinant norm class.

There is a difference between these local targets and a binary isotropy constraint such as \(u^2+a z^2=0\) at the input primes. The affine chart above has a unit right hand side and is smooth and connected over the algebraic closure. In the binary isotropic fiber a nonzero point already supplies a square root of \(-a\) at its prime. This construction does not supply the separate root choices in that fiber.

## Arbitrary smooth targets and a sufficient precision for singular targets

There is a second construction which also works over any nonsingular integral quadratic space of rank \(r\ge3\) with a supplied nonzero integral zero \(P\). Let \(m>1\) be any integer and let \(T_0\) be an integral vector primitive at all its primes, with a named coordinate a unit modulo \(m\) when affine normalization is wanted. For any nonzero integer \(j\) write \(j_{(m)}\) for the positive part of \(|j|\) supported on the primes of \(m\). It can be computed by repeated gcds. Put
\[
 g=\gcd((2QT_0)_i)_{(m)} .
\]
It suffices that \(m g^2\mid q(T_0)\). In particular this asks exactly for isotropy modulo \(m\) at every odd prime where the supplied point is smooth. The output is integral, exactly isotropic, and congruent to a unit multiple of \(T_0\) modulo \(m\). The expected work is polynomial in the matrix, point, rank and modulus bit lengths. An arbitrary singular residue need not lift, so for such residues the stated precision is part of the input guarantee.

Write \((S,T)=S^tQT\). For a variable vector \(U\) put
\[
 P(U)=q(U)P-2(P,U)U,\qquad F_T(U)=(P(U),T).
\]
The coefficients of the homogeneous quadratic \(F_T\) are integral linear forms in \(T\). This coefficient matrix has column rank \(r\). If \(F_T=0\) identically and \((P,T)\ne0\), the matrix of \((P,T)q(U)=2(P,U)(T,U)\) has rank \(r\) on the left and at most two on the right. If \((P,T)=0\), the nonzero polynomial \((P,U)\) forces \((T,U)=0\) identically, so \(T=0\). Select any nonsingular \(r\)-row minor of the matrix, of determinant \(c\ne0\). Whenever \(T\) is primitive at the primes of \(m\), the \(m\)-part of the content of \(F_T\) divides \(c_{(m)}\), by multiplying those \(r\) coefficient equations by the adjugate of the minor. This bound is independent of the height or precision of the lift \(T\).

Set \(b=m(2c)_{(m)}\). Find \(T=T_0+mgX\) with \(b\mid q(T)\) by solving the stronger integral polynomial congruence
\[
 f(X)=q(T_0)/(m g^2)+(2QT_0/g)^tX+m q(X)=0\pmod b.
\]
Its gradient has coordinates generating the unit ideal at every prime of \(m\), everywhere on this affine chart. Begin with a solution modulo \(m\) of the displayed linear congruence there, using Bezout. Given a solution modulo \(d\mid b\) with \(m\mid d\), increase to \(d'=\gcd(d^2,b)\) by putting \(X'=X+dV\). The linear correction modulo \(d'/d\) is solvable by Bezout with that gradient. Iteration reaches \(b\) because every prime of \(b\) divides \(m\). Now \(q(T)=m g^2 f(X)\) is divisible by \(b\) and \(T=T_0\bmod m\).

Let \(h\) be the positive content of \(F_T\). Choose \(U\) uniformly modulo \(m\) until \(\gcd(F_T(U)/h,m)=1\). For odd \(p\mid m\), the primitive polynomial modulo \(p\) passes with probability at least \(1-2/p\). At two a nonzero homogeneous quadratic modulo two remains nonzero as a Boolean multilinear polynomial: squares become distinct linear monomials and the cross terms are distinct. A nonzero Boolean polynomial of degree at most two is one on at least a quarter of the cube. This follows by differencing in a variable of a highest-degree monomial, using that a nonconstant linear polynomial is one on half the cube. CRT and the product over the ordered distinct odd primes give inverse-polynomial acceptance. Put \(D=(2h)_{(m)}\). By the minor bound, \(D\mid (2c)_{(m)}\). The vector
\[
 Z=\big(q(T)P(U)-2F_T(U)T\big)/D
\]
is integral and isotropic, and it reduces to a unit multiple of \(T_0\) modulo \(m\). Indeed the first term after division vanishes there and \(2F_T(U)/D\) is a unit there. This permits even moduli as soon as the stated input precision holds. Every matrix, iterate and sampled point has polynomially bounded bit length. In fixed rank with compact input lifts, determinant estimates give a linear bit bound in the original input height and \(\log m\).

For the binary Hermitian unit problem one can omit any divisibility assumption \(m\mid n\) when only avoidance of an odd denominator modulus is required. Assume \(a,b\) and their denominators are units at \(m\). Solve the unit modular norm \(a u^2+b z^2=1\bmod m\), and supply \(T_0=(u,0,z,0,1)\) to this construction. Smoothness holds since the last coordinate pairs with \(-s\). In particular one can avoid any written finite collection of earlier denominators prime to \(2ab\), using their lcm; the new denominator is then coprime to them. Where a random modular target has already been sampled, keep that target fixed throughout the lifting and reflection trials, preserving its original law.
