# An opposite short square ray after a small-divisor test

Let \(N=pq\) with distinct primes \(5\le p<q\), let \(s=cN\) with \(c=2\) or \(6\), and put \(M=\lfloor2\sqrt{s/3}\rfloor\). The ordinary sampler publishes the integral binary form \(F\) of a squared ideal class. Its Gram pairing \(B\) has determinant \(s\). A short ray is a primitive vector \(v\), up to sign, with \(F(v)=m^2\) and \(0<m\le M\). The saved half class supplies one such ray \((v_0,m_0)\) in polynomial time. Every primitive square height is coprime to \(s\). [Sampler and ideal correspondence](primitive-square-points-in-all-class-halves.md) · [Short-ray construction](constant-height-square-points-and-residue-line-decisions.md)

Trial-divide \(N\) through \(K=\lfloor 2\sqrt{s/3}/m_0\rfloor\). The expected bit cost of this test is polynomial in \(\log N\) on the ordinary sampler. Every trial that survives has a **second short ray with opposite factor outcome** to the first. Thus a complete short list would yield a proper factor on every surviving record. The proof constructs the second ray using the unknown diagonal coefficients \(2p\) and \(cq/2\). The test certifies its existence. The [prime-labelled source](learning-a-prime-height-from-a-public-squared-class.md) has both outcomes on every record even before trial division.

## The sign of a pair of rays

Use the orientation of the published integral basis and write \(d=\det(v_0,v)\), \(X=B(v_0,v)\). The Gram determinant gives
\[
                     (m_0m-X)(m_0m+X)=s d^2.                 \tag{1}
\]
For each \(\ell=p,q\) the saved half determines a linear evaluation \(\phi_\ell\) with \(F(v)\equiv\phi_\ell(v)^2\bmod\ell\). Indeed the saved normalization identifies \(v\) with \(v/\mu\) of norm \(F(v)\) in the lattice \(J/\bar J\) of the saved ideal \(J\), chosen prime to \(s\). Locally this lattice equals the maximal order at \(\ell\). Reducing at the ramified prime identifies conjugates, so the norm reduces to the square of the linear evaluation. Polarizing at the odd prime gives \(B(v_0,v)\equiv\phi_\ell(v_0)\phi_\ell(v)\). The comparison sign of a ray at \(\ell\) is \(\phi_\ell(v)/m\). Consequently \(X/(m_0m)\bmod\ell\) is the product of the two comparison signs at \(\ell\). Call the pair *mixed* if these products have different signs at \(p,q\). Exactly one member of a mixed pair gives a proper factor under the saved comparison. Reversing either representative changes both local products by the same sign. [Saved normalization and ramified signs](primitive-square-points-in-all-class-halves.md)

## A diagonal construction for every surviving record

Complete \(v_0\) to an integral basis \((v_0,w_1)\) with determinant one. With \(b=B(v_0,w_1)\), the determinant identity reads \(b^2+s=m_0^2F(w_1)\). Set
\[
 A=2p,\quad C=(c/2)q,\quad AC=s,\qquad
 \Lambda=\{(u,v)\in\mathbb Z^2: Au\equiv b v\pmod{m_0}\}.
\]
The index is \(m_0\) because \(\gcd(A,m_0)=1\). Gauss reduction for \(Au^2+Cv^2\) on \(\Lambda\) supplies a nonzero vector with
\[
                       Au^2+Cv^2\le 2m_0\sqrt{s/3}.          \tag{2}
\]
Indeed the lattice has metric covolume \(m_0\sqrt s\), and a reduced two-dimensional basis bounds its first squared length by \(2/\sqrt3\) times that covolume.

Both coordinates are nonzero when \(\min(A,C)m_0>2\sqrt{s/3}\). On either axis the nonzero coordinate must be a multiple of \(m_0\), since \(b^2\equiv-s\bmod m_0\) makes \(b\) a unit there. This rules out an axial vector in (2). The strict inequality holds after the trial-division test, since both input primes then exceed \(K\). It also holds directly on the prime-labelled band \(\lfloor\sqrt N\rfloor/2<m_0\le\lfloor\sqrt N\rfloor\). Integrality gives \(2m_0>\sqrt N\), while \(\min(A,C)\ge7\) for \(c=2\) and \(\min(A,C)\ge10\) for \(c=6\). In either case \(\min(A,C)>4\sqrt{c/3}\).

For these nonzero coordinates (2) and \(m_0\le M\) give \(u^2\le4C/3\le4q<q^2\) and \(v^2\le4A/3=8p/3<p^2\). In particular \(q\nmid u\) and \(p\nmid v\). Define
\[
 m=(Au^2+Cv^2)/m_0,\qquad X=Au^2-Cv^2,\qquad d=2uv .
\]
The height is integral because \(A(Au^2+Cv^2)\equiv (b^2+s)v^2\equiv0\bmod m_0\). The full lift to a point uses the stronger identity
\[
                 A(X-bd)=(Au-bv)^2-(b^2+s)v^2
                               \equiv0\pmod{m_0^2}.
\]
Thus \(w=((X-bd)/m_0^2)v_0+d w_1\) is integral, \(B(v_0,w)=X\), and \(\det(v_0,w)=d\ne0\). Since \(X^2+s d^2=(Au^2+Cv^2)^2\), the Gram identity gives \(F(w)=m^2\) with \(m\le M\). Modulo \(p\) one has \(X\equiv-m_0m\ne0\); modulo \(q\) one has \(X\equiv m_0m\ne0\). Divide \(w\) by its positive coordinate content and \(m\) by the same integer. This leaves a primitive point of positive height and preserves both local signs, since the content divides \(m\), a unit at \(p,q\).

## Expected cost of the test

Put \(n=\lceil\log_2(24N)\rceil\). At fixed helper the raw weight of each public squared class, including the helper coin, is \(g_s/(2T_s)\), where \(g_s\le8\), \(T_s\asymp n\sqrt s\). The combined acceptance probability is \(\gg n^{-2}\). A ray of height \(j\) supplies an ideal \(L\) of norm \(j\) with \([I]=[L]^{-2}\). There are at most \(\tau(j)\) ideals of norm \(j\) in a maximal quadratic order, by counting choices at each prime power. The bound \(\sum_{j\le R}\tau(j)\le R(1+\log R)\) now gives, on the combined accepted law,
\[
   \Pr(\text{some ray has height }\le R)\ll n^2 R/\sqrt N
                       \qquad(1\le R\le 3\sqrt N).
\]
This counts every possible choice of the starting ray, including choices made with the saved half. For \(j\ge1\), the event \(K\ge j\) requires a ray of height \(\le 3\sqrt N/j\). Summing \(\min(1,O(n^2/j))\) through \(j\le3\sqrt N\) gives \(\mathbb E K=O(n^3)\). Each division has polynomial bit cost. The cutoff itself can be calculated by integer comparison of \(3m_0^2K^2\) with \(4s\). These bounds concern expectation over ordinary setup. They also explain the occasional large test on a form with only a very small starting height. [Canonical weights and acceptance](learning-a-prime-height-from-a-public-squared-class.md) · [Previous exceptional-set estimate](short-height-coverage-and-represented-value-estimates.md)

## What the determinant of a mixed pair reveals

Start now with a labelled prime height \(r=m_0\) in the stated band, and consider any distinct unsigned short ray \((w,m)\). Let \(X=B(v_0,w)\), \(d=\det(v_0,w)\), and \(U_\pm=rm\pm X\). Both \(U_\pm\) are positive by (1). We claim \(\gcd(U_+,U_-)=2\). Modulo two the Gram pairing has rank one since its determinant \(s\) has 2-adic valuation one. A symmetric rank-one form over \(\mathbb F_2\) is a product of one linear functional with itself. Both heights are odd, so \(X\) is odd. Now \(U_\pm\) are even and their sum \(2rm\) has 2-adic valuation one. Equation (1) implies \(d\) is even. Moreover
\[
                       0<|d|\le rm/\sqrt s\le 2r/\sqrt3<2r ,
\]
so the odd prime \(r\) does not divide \(d\).

Any odd common prime \(\ell\) of \(U_+,U_-\) divides \(rm\) and \(X\). It cannot divide \(s\), since \(r,m\) are coprime to \(s\). From (1), \(\ell\mid d\). Modulo \(\ell\) the two primitive vectors are therefore nonzero and proportional. Their form values vanish together, so \(\ell\mid r\) and \(\ell\mid m\). This contradicts \(r\nmid d\) and proves the claim, even when \(m\) is composite.

Put \(k=|d|/2<r/\sqrt3\). The coprime positive integers \(U_+/2,U_-/2\) have product \(s k^2\). Unique factorization writes them \(D_+ a^2,D_-b'^2\) with \(D_+D_-=s\), \(a b'=k\), and \(D_+,D_-\) squarefree. For each \(\ell=p,q\), the unique factor divisible by \(\ell\) contains it to odd exponent, because \(s\) is squarefree and the product is \(s k^2\). The mixed signs put \(p,q\) in different factors. Exchange the two terms if necessary so that \(D_+=hp\) with \(h\mid c\), where \(p\) is the smaller input prime. Their sum gives
\[
                       rm=hp\,a^2+(s/(hp))\,b'^2.           \tag{3}
\]
For a root \(t^2\equiv-s\bmod r\), multiplying (3) by \(hp\) gives \(hp\,a\equiv\pm t b'\bmod r\). Both \(a,b'\) are positive and smaller than \(r\). Thus **the prime \(r\) and the factored integer \(k\) suffice to recover a proper factor** on this event. Test each divisor \(a\mid k\), its complement \(b'=k/a\), each \(h\mid c\), and both signs. For each residue \(\pm t b'/(ha)\bmod r\), check the at most two positive lifts \(\le\sqrt N\) by gcd. One lift is \(p\). A square root modulo the known odd prime costs expected polynomial bit work; the remaining work is \(O(\tau(k)\operatorname{poly}(n))\) given its factorization. Neither the second height nor its coordinates are required by this recovery. Finding its determinant or factoring an arbitrary supplied determinant is an additional cost.

## Frequency of prescribed determinants

On the prime-labelled source \(r\) is uniform among \(\asymp\sqrt N/\log N\) primes in its band and progression. Fix \(N\) and a set \(\mathcal D\subset[1,\sqrt N]\) of candidate \(k\)'s before drawing \(r\). For each \(k\in\mathcal D\), consider its \(\tau(k)\) ordered factorizations \(k=ab'\). For each of the two helpers and each \(h\mid c\), the positive right side of (3) is \(O(N^2)\). It therefore has only \(O(1)\) distinct prime divisors in the band. Counting all such possibilities gives
\[
  \Pr(\text{some mixed short ray has }|d|/2\in\mathcal D)
      \ll \frac{\log N}{\sqrt N}\sum_{k\in\mathcal D}\tau(k).
\]
This includes every allowed second ray for each orientation of the planted prime. In particular \(\mathcal D=[1,K']\) gives the upper bound \(O(K'(1+\log K')\log N/\sqrt N)\). For \(Q=n^{1/4}(\log n)^{3/4}\), a prescribed set of \(\exp(O(Q))\) determinants has mixed-pair probability at most \(N^{-1/2+o(1)}\) by the elementary bound \(\tau(k)=k^{o(1)}\). The all-record existence proof leaves the distribution of record-dependent determinant proposals open. A quarter-cost way to obtain a mixed pair, or enough information about its determinant with the stated verification costs, remains the missing step.
