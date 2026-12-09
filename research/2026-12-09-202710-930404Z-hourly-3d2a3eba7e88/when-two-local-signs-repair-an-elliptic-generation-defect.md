# When two local signs repair an elliptic generation defect

On a modulus with two distinct odd prime bases, an elliptic point with good reduction has two independent choices of ordinate sign. A sampler uniform on the good points of a proper subgroup coset can consequently give the uniform law on **all** admissible addresses. When the good fraction exceeds \(2/3\), the only possible defect is index two, and one subgroup membership condition decides whether the signs repair it.

Let \(n=p_1^{e_1}p_2^{e_2}\) and \(E_d:Y^2=X^3-d^2X\), with \(d\) a unit. Set \(G_i=E_d(\mathbb Z/p_i^{e_i})\), \(A_i=2G_i\), and \(A=A_1\times A_2\). Fix a good point \(P=(P_1,P_2)\), meaning that its reductions are affine with nonzero ordinate. The good points of \(P+A\) give exactly the admissible addresses \(X/d-1\) with the three unit square classes of \(P\). Each such address has four good point lifts, obtained by independently negating the two local points. Goodness and the ambient coset are products of their local conditions. [Three-class correspondence at prime powers](exact-elliptic-orbits-of-a-three-square-class-witness.md)

Take any \(K\le A\) with \(2P\in K\). Sample a uniform point of \(P+K\) conditional on goodness and report its address. The tests below describe this projected law from its subgroup data. In particular they apply to the two-section sampler with \(K=\langle2P,2S\rangle\). [Two-section sampler and generation bounds](two-elliptic-sections-generating-witness-addresses-at-inert-semiprimes.md)

## Exact test at any good fraction

Write \(L_i=\operatorname{pr}_iK\) and \(N_i=K\cap A_i\), identifying \(A_i\) with its coordinate axis. The two quotients \(L_i/N_i\) have a common identification \(C\) under which
\[
       K=\{(a_1,a_2)\in L_1\times L_2:\rho_1(a_1)=\rho_2(a_2)\},
\]
where \(\rho_i:L_i\to C\) are the quotient maps. Indeed pairing two local coordinates in \(K\) gives a bijection of the quotients, since the ambiguity on either side is precisely \(N_i\). Since \(2P\in K\), write \(c=\rho_1(2P_1)=\rho_2(2P_2)\).

First require that **every good point in \(P_i+A_i\) belongs to \(P_i+L_i\)** at both sites. This condition is necessary because each \(P_i+L_i\) is closed under negation, and the other site admits the good point \(P_{3-i}\). When it holds, let \(B_i\subset C\) be the set of \(\rho_i(a_i)\) for the good local points \(P_i+a_i\). Negating that point replaces \(a_i\) by \(-2P_i-a_i\), so both \(B_i\) are invariant under the same involution
\[
                         \tau(r)=-r-c.
\]

The remaining necessary and sufficient condition is that **\(B_1=B_2\) is a single orbit of \(\tau\)**. For given local points with quotient images \(r,s\), a pair of signs can lift their joint address to \(P+K\) exactly when \(r,s\) belong to the same orbit. Every local pair occurs in the parent by CRT, and each \(B_i\) is nonempty and invariant. This proves both directions. For a one-element orbit every address has all four lifts in \(P+K\). For a two-element orbit exactly two sign pairs yield equal quotient coordinates. The point lifts are distinct because their ordinates are units at odd bases. Thus whenever the sampler has full address support, it gives the exact uniform address law.

## The index test

Suppose a fraction \(\gamma>2/3\) of \(P+A\) is good. Write \(\sigma\) for negation at the first site only. Global negation preserves \(P+K\) because \(2P\in K\), so its four possible sign images reduce to \(P+K\) and \(\sigma(P+K)\). Their union has size at most \(2|K|\), even when the two subgroups underlying these cosets differ. Full projected coverage requires that the union contain all \(\gamma|A|\) good parent points. Hence \([A:K]\le2\).

Index one gives four lifts. At index two, \(2A\subset K\) and \(\sigma(a)-a=(-2a_1,0)\in K\) for every \(a\in A\). Thus \(\sigma(K)=K\) and \(\sigma(P+K)=P+K-(2P_1,0)\). Full coverage, with exactly two lifts per address, occurs precisely when
\[
                           (2P_1,0)\notin K.
\]
Indeed these cosets then partition the parent. If they coincide they contain only half of it. The condition is symmetric in the sites because \(2P\in K\). The density hypothesis holds, for example, for both prime bases at least 121. Each local reduced coset has size \(\#E_d(\mathbb F_{p_i})/4\ge(\sqrt{p_i}-1)^2/4\ge25\) by Hasse and full rational two-torsion. At most four points there are bad. Uniform reduction of a point in the parent coset is uniform on the reduced coset, by smoothness and the doubling homomorphism. Thus \(\gamma\ge(21/25)^2>2/3\) at arbitrary exponents.

## The binary rows at two bases \(7\bmod16\)

For the two-section inert family, suppose both bases are sufficiently large and \(7\bmod16\). Write \(K=\langle2P,2S\rangle\) and assume its odd part is the full odd part of \(A\). Each local doubles group has 2-primary part of order two, also at prime powers because the reduction kernel has odd order. At site \(i\) let \((b_i,c_i)\) be the row of binary coordinates of \(2P_i,2S_i\). The two columns span the 2-primary image of \(K\). Distinct nonzero rows give rank two and index one. A zero row prevents full projected coverage. With just one nonzero row the image is an axis containing \((b_1,0)\), while two zero rows give index four. Two equal nonzero rows give the diagonal and index two. Here \((b_1,0)\) lies outside the diagonal exactly when \(b_1=1\). Consequently full address coverage under the odd-part assumption holds exactly when the rows are both nonzero and are **not both \((0,1)\)**.

For the uniform eligible parameter \(s\), write \(t=(2s^2-1)/3\) and let \(a,b,c\) denote the quadratic character signs of \(t-1,t,t+1\) at one base \(p\). The genus-five count gives probability \(1/8+O(p^{-1/2})\) for each sign triple. The two row signs are \((-a,b)\) when \(abc=-1\) and \((ab,ab)\) when \(abc=+1\), with minus the nonzero bit. Thus the limiting row probabilities for \((0,0),(0,1),(1,0),(1,1)\) are \((3,1,1,3)/8\). The two sites have independent parameter residues. The limiting probability of binary rank two is \((25-11)/64=7/32\). Equal rows \((1,0)\) and equal rows \((1,1)\) add \((1+9)/64\), giving \(3/8\) for the binary projected-coverage condition. Both estimates have error \(O(p_1^{-1/2}+p_2^{-1/2})\). These are frequencies of the binary tests alone. Full address coverage in this row calculation also requires the odd part to be generated. [Class-pattern counts and binary rows](two-elliptic-sections-generating-witness-addresses-at-inert-semiprimes.md)

If a written eligible two-torsion point \(T\) is added by an independent fair translation, the same tests apply with \(K\) replaced by \(K+\langle T\rangle\) because goodness is invariant under this translation and the point law is uniform on the enlarged good coset. [Three explicit translations and their class tests](rational-two-torsion-translations-of-three-class-addresses.md)
