# Halving an imaginary quadratic ideal class with a supplied modular root

Let \(D<0\) be an odd quadratic order discriminant, put \(\delta=|D|\), and write \(\mathcal O=\mathbb Z[(1+\sqrt D)/2]\). Take the primitive positive form \((A,B,c)\), with \(B^2-4Ac=D\) and \(\gcd(A,\delta)=1\). Our ideal convention is \(C=(A,(B+\sqrt D)/2)\), of norm \(A\). Given one integer \(r\) with \(r^2\equiv A\pmod\delta\), there is a deterministic polynomial-bit algorithm that returns the unique half of \([C]\) with marking \(\{\pm r\}\). The algorithm uses integer arithmetic, ternary reduction and ideal arithmetic in the given order. Its input can include a nonfundamental \(D\).

## What the marking records

On the order localized by rational integers coprime to \(\delta\), let \(\phi\) be reduction modulo \(\delta\) with \(\sqrt D\mapsto0\). Thus \(\phi(\bar z)=\phi(z)\) and \(\phi(\mathrm N z)=\phi(z)^2\). For a half represented by an invertible integral ideal \(I\) prime to \(D\), write \(I^2=(\alpha)C\) and \(n=\mathrm N I\). Both ideals in the quotient are locally trivial at primes dividing \(D\), so \(\alpha\) is a local unit there. Its **marking** is
\[
                  r_C(I)=n/\phi(\alpha)\pmod\delta
                         \quad\text{up to common sign}.
\]
Indeed \(n^2=A\mathrm N\alpha\). Replacing \(I\) by another prime-to-\(D\) representative \(\beta I\) multiplies the numerator by \(\mathrm N\beta\) and the denominator by \(\phi(\beta)^2\). For \(D<-4\) the two generators of \((\alpha)\) give the common sign. The exceptional odd discriminant \(-3\) has trivial class group and a single root pair whenever the given congruence has a unit solution. For a known half the principalizer can be retained during reduction, or recovered up to a unit as a shortest nonzero element of the principal fractional ideal \(I^2C^{-1}\). Binary lattice reduction is polynomial in the input lengths.

For a unitary divisor \(d\mid\delta\), meaning \(\gcd(d,\delta/d)=1\), let \(J_d=(d,\sqrt D)\). It has norm \(d\) and \(J_d^2=(d)\). At \(p^e\parallel d\) its localization is \(\sqrt D\,\mathcal O_p\), since \(d/\sqrt D=(d/D)\sqrt D\) is locally integral. At primes outside \(d\) it is the unit ideal. Choose \(\beta\) making \(I'=\beta I J_d\) prime to \(D\). Its principalizer is \(\beta^2d\alpha\), so the quotient of markings is locally the image of \(\bar\beta/\beta\). At \(p^e\parallel d\), write \(\beta=\eta/\sqrt D\) with \(\eta\in\mathcal O_p^\times\). The quotient then reduces to \(-1\bmod p^e\). At every other \(p^e\parallel\delta\), \(\beta\) is already a unit and the quotient reduces to \(+1\bmod p^e\). This computation takes place in the given local order and includes primes dividing its conductor.

The classes \([J_d]\) comprise the 2-torsion for odd negative discriminants, with complementary divisors giving the same class. Consequently the map from halves of \([C]\) to roots of \(A\bmod\delta\) modulo common sign is injective. The construction below produces a half for each supplied root. For two different markings \(r,r'\), the divisor \(\gcd(r-r',\delta)\) is the product of the full prime powers on which their signs agree. Flipping either representative exchanges this divisor with its complement. For example, at \(D=-15\) the markings of halves of the identity are \(\{\pm1\}\) and \(\{\pm4\}\), with \(4\equiv1\bmod3\) and \(4\equiv-1\bmod5\). [Lenstra–Pomerance, §2.4 and Theorem 2.5](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf#page=6)

## From the given root to a ternary form

First take \(A\) odd. Choose \(\ell\equiv B/r\pmod\delta\) and put
\[
 Q(x,y)=Ax^2+2Bxy+4cy^2,\qquad
 \lambda(x,y)=rx+\ell y,\qquad z=\lambda(x,y)+\delta t .
\]
The form \(H(x,y,t)=(Q(x,y)-z^2)/\delta\) has an integral symmetric matrix. Indeed \(r^2\equiv A,\ r\ell\equiv B,\ \ell^2\equiv4c\pmod\delta\). The determinant of the binary matrix of \(Q\) is \(\delta\). Changing from \((x,y,z)\) to \((x,y,t)\) multiplies the determinant of the ternary matrix by \(\delta^2\), and division of all its entries by \(\delta\) multiplies the determinant by \(\delta^{-3}\). Thus \(H\) has determinant \(-1\) and signature \((2,1)\).

Construct a unimodular change of basis taking \(H\) to \(Y^2-2XZ\). Bosma and Stevenhagen's Lemma 5.8 proves the equivalence for an indefinite integral ternary form of determinant \(-1\). The paragraph following the lemma gives constructive reduction and cites Lagarias for its polynomial complexity. Their full class-group algorithm uses a factorization to obtain roots at the different prime powers. Here the single supplied root constructs \(H\), and the output marking will follow from the linear congruence defining \(z\). [Bosma–Stevenhagen, Lemma 5.8 and §6, pp. 305–309](https://www.numdam.org/item/JTNB_1996__8_2_283_0.pdf#page=24)

## A primitive nullvector with \(z\) coprime to \(2D\)

Keep \(z\) as an integer linear functional under the change of basis. Modulo two, the functional represented by \(H\) is \(x+z\) in the original coordinates, and \(Y\) in model coordinates. Since \(x\) is a free coordinate, \(z\) differs from that functional. Also \(z\) is nonzero mod two since its coefficient of \(t\) is odd. Thus \(z\) takes an odd value on at least one of the axes \((1,0,0)\), \((0,0,1)\). In the first case use model nullvectors \((1,2j,2j^2)\), and in the second use \((2j^2,2j,1)\). Every such vector is primitive and has odd \(z=P(j)\).

For every odd \(p\mid\delta\) the functional \(z\) is nonzero modulo \(p\), since its original \(x\)-coefficient is the unit \(r\). On either family \(P(j)\) is then a nonzero polynomial modulo \(p\) of degree at most two. Some \(j\in\{0,1,2\}\) has \(P(j)\ne0\bmod p\), including when \(p=3\). To choose one integer working simultaneously, initialize \(T=\delta\) and use \(b=\lceil\log_2(2\delta)\rceil\). At \(j=0,1,2\) set \(V=\gcd(T,P(j)^b)\), assign the congruence \(j_*\equiv j\pmod{T/V}\), and replace \(T\) by \(V\). The assigned moduli are pairwise coprime full primary blocks. The final \(T\) is one, so ordinary CRT gives \(0\le j_*<\delta\) and \(\gcd(P(j_*),2D)=1\).

Return to original coordinates. This gives a primitive \((x,y,t)\) with \(Q(x,y)=z^2\). If any prime divides \(x,y\), it also divides \(z\), hence is prime to \(\delta\). It must then divide \(t=(z-\lambda)/\delta\), contradicting primitivity. Also \(x\) is odd since \(Q\equiv x\bmod2\) and \(z\) is odd. Thus the coordinates \(x,2y\) are relatively prime.

## Extracting the ideal and checking its mark

Put \(\theta=Ax+(B+\sqrt D)y\) and \(L=(\theta)C^{-1}\). This is an integral invertible ideal of norm \(z^2\), because \(\mathrm N\theta=AQ(x,y)\). It is primitive since \(x,2y\) are the coordinates of \(\theta\) in the displayed integral basis of \(C\). At each prime dividing \(z\), the order is maximal and unramified. An inert prime cannot divide \(L\) and the two ideals of a split pair cannot both divide \(L\), by primitivity. Therefore \(L=J^2\) with \(J=(z)\!+\!L\), obtained by one lattice sum. Indeed at each rational prime exactly dividing \(z\) to exponent \(e\), this sum retains exponent \(e\) on the side occurring in \(L\). No factorization of \(z\) enters this computation.

The desired ideal is \(\bar J\). Its square equals \((\bar\theta/A)C\) since \(C\bar C=(A)\), and its norm is \(|z|\). Its marking, up to common sign, is
\[
        \frac{Az}{Ax+By}\equiv r\pmod\delta .
\]
The defining congruence for \(z\) gives \(rz\equiv Ax+By\), a unit. This verifies the sign orientation for the stated ideal convention. In particular, supplying the marking calculated from a held half returns its class; an independently obtained different half corresponds to a different modular root pair.

If \(A\) is even, take \(y=1,\ x=2j+\varepsilon\) in the original form \(q(x,y)=Ax^2+Bxy+cy^2\), choosing \(\varepsilon\) to make \(A'=q(x,1)\) odd. For each odd \(p\mid\delta\), \(q(2j+\varepsilon,1)\) is a nonzero quadratic polynomial since \(A\) is a unit at \(p\). The same three-value CRT selection gives \(A'\) prime to \(2D\). Complete \((x,1)\) to an oriented integer basis and apply the preceding construction to the equivalent form with leading coefficient \(A'\) and supplied root \(r'=(2Ax+B)/(2r)\bmod\delta\). To see the marking transport, set \(\tau=Ax+(B+\sqrt D)/2\). The new ideal representative is \((\bar\tau/A)C\), with norm \(A'\), and its marking is \(\phi(\bar\tau/A)r=r'\). All exponents, CRT products, basis transformations and ideal operations above have polynomial bit cost in the written form and root.
