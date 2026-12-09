# Two rational sections and a fixed three-class address

On \(E:Y^2=X^3-34^2X\), fix
\[
 U=(-272/9,2312/27),\qquad V=(289/4,4335/8),\qquad W=U+2V .
\]
At each odd modulus \(n\) where \(U,W\) have good reduction in the sense below, \(W\) gives a deterministic witness for the three square classes of \(U\). An explicit positive-density set of primes \(p\equiv3\bmod4\) has the stronger property that \(W\)'s address is outside the entire integer-multiple address set of \(U\). One such prime divisor suffices at any exponent. Consequently this strict gain occurs at relative density one among the eligible integer moduli. The parameter, points and addition are fixed before \(n\) is given.

## The family and its specialization

Johnstone and Spearman give two independent rational sections over \(\mathbb Q(t)\) of \(E_f:Y^2=X^3-f^2X\). Put
\[
 l=t(t+1)(3t+1),\quad g=9t^4+24t^3+26t^2+8t+1,\quad
 h=3t^2+2t+1,\quad j=3t^2+6t+1,\quad f=lg .
\]
Their two sections are
\[
 U_t=(-4l^2g/h^2,\ 2l^2(3t^2-1)g^2/h^3),\qquad
 V_t=(g^2/4,\ g^2hj/8).
\]
At \(t=1\) one has \(f=544=4^2\cdot34\). Dividing \(X,Y\) by \(4^2,4^3\) gives the displayed \(U,V\). [Johnstone and Spearman, Lemma 1 and equations (2)–(5)](https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-86/issue-5/On-the-distribution-of-congruent-numbers/10.3792/pjaa.86.89.pdf#page=1)

There is an exact check of independence at this specialization. Use the two square-class homomorphisms \(\delta=(X,X-34)\) on \(E(\mathbb Q)\), assigning the product of the other two root differences at a vanishing coordinate and assigning 1 at infinity. This extension follows from the line-intersection rule for the rational two-torsion. At \(U,V\), respectively, the pairs of rational square classes are \((-17,-2),(1,17)\). At \(T_0=(0,0),T_+=(34,0)\) they are \((-1,-34),(34,2)\). All four rational two-torsion points have different first classes \(1,-1,34,-34\), so none of the three nonzero ones is a rational double. Thus there is no rational four-torsion, and every rational torsion point has the class of a two-torsion point, since multiplication by two is bijective on odd torsion. No sum using \(U\) once and \(V\) zero or one times has a torsion class, by the first coordinate. The class of \(V\) alone also fails by the second coordinate. Any rational dependence, after dividing the two integer coefficients by their common power of two, would yield such a class modulo torsion. This proves independence. [Square-class maps for full rational two-torsion](exact-elliptic-orbits-of-a-three-square-class-witness.md)

## Which input the construction initializes

For a point \(Q\) on \(E_f\), the address is \(X_Q/f-1\). At a good reduction, meaning \(f\) is a unit and \(Q\) reduces to an affine point with \(Y_Q\ne0\) at every residue prime, the three consecutive values are units. Taking an additive translate \(Q+2T\) preserves all three square classes at good endpoints. Indeed \(X-f,X,X+f\) have the same square classes throughout \(Q+2E\) at each reduction, and unit squares lift from odd residue fields to their prime powers. If the canonical witness model uses \(z=X_Q/f,\ d=z^3-z\), then \(d/f=(Y_Q/f^2)^2\). Scaling coordinates by \((\gamma^2,\gamma^3)\) with \(\gamma=Y_Q/f^2\) sends \(Q\) to \((dz,d^2)\) and transports the other section as well. [The witness coset and its address](exact-elliptic-orbits-of-a-three-square-class-witness.md)

In particular \(U\) supplies the specific triple represented by \((-17/9,-8/9,1/9)\) on every \(n\) coprime to 102. There \(V\) is defined even where it reduces to two-torsion. To state the additional test for \(W\) exactly, take a primitive integral ordinary projective triple \((X_W:Y_W:Z_W)\) of the fixed rational sum \(U+2V\). Set \(D_0=102|Y_WZ_W|\), a fixed nonzero integer by independence. Computing the fixed rational sum and testing \(\gcd(n,D_0)=1\) costs polynomial bit work. Its second address is \(X_W/(34Z_W)-1\bmod n\). This output involves no root extraction.

For a varying parameter one can produce initial data on every odd \(n\) coprime to 3. Draw \(t\bmod n\) uniformly and require \(f(t)h(t)(3t^2-1)\) to be a unit. This degree-11 polynomial is nonzero modulo every prime \(p\ge5\), as \(t=1\) works at 5, 7 and 11 and its leading coefficient has only prime factor 3. At \(p\ge13\) there are at most eleven forbidden residues. By CRT the primes up to 22 cost a fixed factor, and the larger ones contribute to acceptance at least \(\exp(-22\sum_{p\mid n}1/p)\), an inverse power of \(1+\log_2 n\) by ordering the distinct prime factors. The test makes \(U_t\) good and \(V_t\) defined. It initializes the classes of this selected \(U_t\). Prescribing an arbitrary input twist is a different condition. In particular the congruence trick \(f(\delta n^2s^2)/(ns)^2\equiv\delta\bmod n\) in the source's Theorem 1 does not produce these two good directions on the prescribed twist. For units \(\delta,s\) at an odd prime \(p\mid n\), after scaling \(X,Y\) by division by \((ns)^2,(ns)^3\), respectively, the first section reduces to \((0,0)\) and the second to infinity. This follows from the order-two zero of \(X_{U_t},Y_{U_t}\) at \(t=0\) and \(X_{V_0}=1/4\).

## An inert-prime certificate and its density

At \(p=23\) the normalized abscissas \(z=X/34\) of \(U,V\) are \(-6,5\), respectively. For a good point the fourth division polynomial divided by \(4Y\cdot34^6\) is
\[
                   (z^2+1)(z^4-6z^2+1).
\]
For \(U\), \(z^2=13\bmod23\) makes the second factor vanish. For \(V\) the two factors are 26 and 476, neither divisible by 23. Hence \(U\) has order four and \(4V\ne0\). At any good prime \(p\equiv3\bmod4\), pairing \(X,-X\) in the quadratic character sum gives \(\#E(\mathbb F_p)=p+1\). At 23 this is 24. Its four rational two-torsion points imply that its exponent divides 12, so \(V\) has nonzero 3-primary component. Thus \(W=U+2V\) is good and differs from every multiple of \(U\), even up to sign. The subgroup \(2E(\mathbb F_{23})\) has order six and is generated by \(2U,2V\). All six points of \(U+2E\) have a 2-primary component of order four, so all are good. They project to three distinct addresses, while the good odd multiples of \(U\) give one.

The same fixed \(W\) gives a strict enlargement on every \(n=7^v23^e\), \(v,e\ge1\). The displayed fractions give \(U=(4,5),V=(4,2)=-U\bmod7\). Hence \(W=-U\bmod7\) is good, and \(W\) is good modulo 23 by its nonzero 3-component. These tests imply goodness at every power of both primes. Equality of its address with that of an integer multiple of \(U\) would already imply equality modulo 23. Neither inert base admits a square root of \(-1\).

For the fixed output \(W\), form the finite Galois extension \(K\) by adjoining to \(\mathbb Q\) the 36th roots of unity, the coordinates of \(E[3]\), and all points in the two fibers \([3]^{-1}U,[3]^{-1}V\). Its degree is at most \(12\cdot48\cdot9^2=46656\): after adjoining \(E[3]\), with linear Galois image in \(\mathrm{GL}_2(\mathbb F_3)\), the action on each nine-point fiber is by translations. At good primes \(p\nmid 6\) multiplication by three extends to a finite étale map on the smooth proper elliptic curve over \(\mathbb Z_p\). The rational points extend by properness. The resulting fibers and the torsion are finite étale, hence unramified there. A reduced point is divisible by three over \(\mathbb F_p\) precisely when Frobenius fixes a member of its fiber.

In particular 23 is unramified. Take the primes with its Frobenius conjugacy class in \(K\). They have natural density at least \(1/46656\) among primes, and all are \(23\bmod36\). Up to finitely many exclusions the curve has order \(p+1\) with \(v_3(p+1)=1\). At 23, \(U\in3E(\mathbb F_{23})\) and \(V\notin3E(\mathbb F_{23})\), by the orders just computed. Both assertions persist across its conjugacy class by the two fiber tests. Thus \(U\) has zero 3-component at each such \(p\), whereas \(W\) has nonzero 3-component. No integer multiple of \(U\) can have \(W\)'s abscissa even modulo \(p\). [Lenstra, Chebotarev density theorem, Theorem 3.1](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

Delete the finitely many primes dividing \(D_0\) from this positive-density set. Its reciprocal prime sum still diverges by partial summation. Among integers coprime to \(D_0\), the relative density divisible by none of any fixed finite subset is exactly the product of the corresponding \(1-1/p\). These products tend to zero. This proves the claimed density-one strict enlargement by the fixed, computable address. The density refers to membership outside the integer-multiple orbit.

## Sampling with a bounded number of prime bases

For two supplied points on the same curve with good seed \(U\), take independent uniform indices \(s,t\bmod H=\#E(\mathbb Z/n)\) by the rare-correction index sampler, and form \(R=U+2sU+2tV\). This is uniform on its point coset. At an input prime \(p\), failure of goodness is exactly \(2R=0\bmod p\). Its preimage in \(A=(\mathbb Z/H)^2\) is empty or a coset of the kernel of \((s,t)\mapsto4sU+4tV\bmod p\), excluding the origin. For each nonempty bad coset choose a character \(\chi_p\) trivial on its kernel with constant value \(c_p\ne1\) on the bad coset. Such a character exists since the characters of the quotient separate points. The product \(F=\prod_p(\chi_p-c_p)\) is nonzero at the origin, vanishes on every bad coset, and has at most \(2^{\omega(n)}\) Fourier terms. The finite Fourier uncertainty inequality gives \(|\operatorname{supp}F|/|A|\ge2^{-\omega(n)}\), by Fourier inversion, Cauchy–Schwarz and Parseval. Hence simple rejection outputs the exact good-point law in \(2^{\omega(n)}\operatorname{poly}(\log n)\) expected work for the fixed sections. The implemented rejection step uses just the goodness test. The output address has its physical projected law, with masses determined by the numbers of good point lifts. [Exact index sampler](exact-elliptic-orbits-of-a-three-square-class-witness.md) · [Projective addition and the goodness test at prime powers](gaussian-elliptic-orbits-of-a-three-square-class-witness.md)
