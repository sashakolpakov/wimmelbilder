# Two simultaneous resonances at an input-dependent even modulus

On each sufficiently large band \(U<N\le2U\), one can construct two fixed, disjoint families of factored cusp denominators. For every integer input in the band the construction either returns a proper factor or chooses one even modulus \(q(N)\asymp U\log U\) giving opposite arithmetic resonances on the two families. On the same hard interval, the real part of the normalized sum in **each** family is \(\asymp \sqrt{U}\sqrt m/\log m\), where \(m=\lceil\log_2(2U)\rceil\). Both complete partial readings can be evaluated in polynomial bit work to absolute error \(2^{-10m}\). The input dependence of \(q\) is a reduction modulo a fixed product of two smooth integers. [Direct projection at an even modulus](signed-complements-on-plateaus-of-an-input-dependent-even-modulus.md#the-direct-projection-and-its-resonant-addresses)

## The common even modulus

Take \(U\) a positive integer, \(X=\sqrt U,\ \epsilon=2^{-10},\ k=\epsilon/1024\). Let \(\mathcal P_1,\mathcal P_2\) be the primes in \((\epsilon m,2\epsilon m]\) and \((3\epsilon m,4\epsilon m]\), respectively. Each set has \(\asymp m/\log m\) elements for large \(U\). The prime number theorem gives these estimates and \(\sum_{p\le 4\epsilon m}\log p\le 8\epsilon m\) for large \(m\), the latter also following by \(\pi(x)\log x\le2x\). Thus each \(P_i=\prod_{p\in\mathcal P_i}p\) is at most \(U^{1/5}\). Sieving through \(4\epsilon m\) constructs both sets. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

Set \(b_1=3,\ b_2=5\). Let \(M_i=P_i b_i^{e_i}\) with \(e_i\ge0\) the largest integer giving \(M_i\le kX\sqrt m\). This is well defined for large \(U\), with \(M_i> kX\sqrt m/b_i\). Comparisons use the rational square \(k^2Um\). The \(M_i\) are odd, coprime, fully factored, and independent of \(N\). With \(W=M_1M_2\) we have \(k^2Um/15<W\le k^2Um\). Fix the residue \(\alpha\bmod W\) equal to \(+1\bmod M_1\) and \(-1\bmod M_2\) by the Chinese remainder theorem. Put
\[
 K=\lceil1500/k^2\rceil,\qquad Q=KW+[\alpha N]_W,\qquad
 q=2Q,\qquad V=9m,\qquad \lambda=2\pi V/q ,
 \tag{1}
\]
where brackets denote the least nonnegative residue. Then \(200Um\le q\le3002Um\). All these operations have polynomial cost in \(m\). If \((N,W)>1\), testing the known prime divisors of \(W\) gives a proper factor of \(N\), since those primes are at most \(4\epsilon m<N\). In the rest of the argument take \((N,W)=1\).

For \(j_1=1,\ j_2=-1\), the congruences \(N\equiv j_i Q\bmod M_i\) hold simultaneously, and \(Q\) is a unit at every divisor of \(W\). The full odd-address projection at (1), with \(e(z)=e^{2\pi i z}\) and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\), is
\[
 \frac{2e^{\lambda N}}{q}
 \sum_{0\le a<q,\ a\ {\rm odd}}e(-Na/q)A((a+iV)/q)
 =\sum_{j\ge0}(-1)^j\sigma_1(N+jQ)e^{-\pi V j}
 =\sigma_1(N)+o(1).
\]
This follows by the finite geometric sum and \(0<N<Q\). The alias error is \(O(q^2 e^{-\pi V})\) since \(\sigma_1(n)\le n^2\). No factorization of \(q\) is used, and odd addresses that share a factor with \(q\) are included.

## Two disjoint sums with the same sign

Use \(\mathcal C_i=\{M_i/p:p\in\mathcal P_i\}\). All these denominators are distinct and
\[
 \frac{k}{20\epsilon}\frac{X}{\sqrt m}<c\le
 \frac{k}{\epsilon}\frac{X}{\sqrt m}.
 \tag{2}
\]
At \(c\in\mathcal C_i\) run through the reduced \(h\bmod c\) using \(0\le h<c\). Set \(y=[Qh]_c\). It runs once through the units \(1\le y<c\). For \(0<y/c\le1/8\) the odd integer \(a=2\lfloor Qh/c\rfloor+1\) gives \(s=a-qh/c=1-2y/c\in[3/4,1]\). This is exactly the hard interval on that row, with at most one address per numerator. Distinct reduced centers are separated modulo \(q\) by at least \(q/(cc')>2\) under (1)–(2). Hence the selected addresses of both families form a disjoint subset of the odd addresses.

The number of sites at \(c\) is \(\varphi(c)/8+O(2^{\omega(c)})\) by inclusion-exclusion. Here \(\omega(c)\) is the number of distinct prime divisors. We have \(\varphi(c)/c\gg1\), since the primes in \(\mathcal P_i\) have summed reciprocals \(O(1/\log m)\) and only the fixed base prime can also occur. Further, \(2^{\omega(c)}=\exp(O(m/\log m))=o(c)\) by (2). This gives \(\asymp c\) selected sites per row. The count estimate is used for the proof of size. Computing the sum does not require this enumeration.

At these sites \(e(-Na/q)=e(-j_i y/c)e(-Ns/q)\), with \(\Re e(-j_i y/c)\ge1/\sqrt2\) for both \(i\). The elementary modular term at \(h/c\) and its comparison scale are
\[
 B_c(s)=\frac1{24}\left(1-\frac{6iq}{\pi(s+iV)}
                          -\frac{q^2}{c^2(s+iV)^2}\right),\qquad
 B_*=\frac{q^2}{24c^2 V^2}.
\]
The double-pole ratio is \(-V^2/(s+iV)^2=1+O(1/m)\), the simple-pole ratio is \(O(c^2 V/q)=O(1/m)\), and the constant ratio is \(c^2 V^2/q^2=o(1/m)\). Hence \(B_c(s)/B_*=1+O(1/m)\) uniformly across (2). Also \(e(-Ns/q)=1+O(1/m)\).

The transformed height \(Y=qV/[c^2(s^2+V^2)]\) is at least \(q/(10mc^2)>100m\). The exact nonconstant modular part has absolute size at most \(q^2(c^2V^2)^{-1}\sum_{n\ge1} n^2 e^{-2\pi nY}\), which is \(O(e^{-2\pi Y})B_*\). Thus the real part of the **full** phased summand before normalization is at least \(B_*/3\) for large \(m\), and its modulus is \(O(B_*)\). The exact transformation holds at every reduced \(h/c\) for the present even \(q\). [Modular terms and height](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

The normalization \(2e^{\lambda N}/q\asymp1/q\) and the count \(\asymp c\) now give real part \(\asymp q/(cm^2)\asymp X/\sqrt m\) per row. Each family has \(\asymp m/\log m\) rows, all with unit weight, establishing the claimed real part in both families.

## Evaluation without listing the squarefree divisors

The elementary part on each supplied row has the two analytic weights from the pure-divisor calculation, with \(x=8y/c\in(0,1]\), \(s=1-x/4\), and phase \(e(-j_i x/8)e(-Ns/q)\). They are bounded by \(O(q^2)\) for complex \(|x|\le2\), since \(|j_i|=1,\ N/q=O(1/m)\), and \(s+iV\) stays away from zero. The derivation only needs \((Q,c)=1\) and \(N=j_i Q\bmod c\) at this even modulus. A Taylor polynomial of degree \(O(b+m)\) suffices for total error \(2^{-b-2}\) over at most \(q\) sites. Its coefficients, including the prefactor and \(c^{-2}\) for the second weight, can be obtained with \(O(b+m+\log(b+2))\) guard precision including the final summation. [Two analytic weights and exact rational moments](joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md#two-common-analytic-weights)

Concretely, for the monomial \(x^\ell\) use the moment
\[
   \sum_{f\mid c}\mu(f)\,(8/w)^\ell
         \sum_{r=1}^{\lfloor w/8\rfloor} r^\ell,\qquad w=c/f .
\]
At fixed \(w\bmod 8\) the summand after \(\mu(f)\) is a Laurent polynomial in \(w\) with exponents \(-\ell,\ldots,1\), by the power-sum polynomial and \(\lfloor w/8\rfloor=(w-[w]_8)/8\). For each power \(i\) compute \(\sum\mu(f) w^i\) at every residue modulo eight by a table over the known prime powers \(p^\nu\parallel c\). At \(p\) choose \(\delta=0,1\) for its exponent in the squarefree \(f\), multiply the old residue by \(p^{\nu-\delta}\), and multiply the stored signed weight by \((-1)^\delta p^{(\nu-\delta)i}\). Add at equal residues. The denominators in these exact rational tables divide \(c^\ell\), and numerators have polynomial bit length since the number of local paths is at most \(c\). The Laurent coefficients are computable by finite differences with polynomial bit lengths. The resulting moment is at most \(c\). This prices the signed cancellations before combining with rounded Taylor coefficients. There are only \(O(m/\log m)\) factored rows per family.

The full modular tail per site before normalization is at most \(2q^2e^{-2\pi Y}\). Summing over at most \(q\) disjoint sites and applying the normalization costs \(O(q^2e^{-200\pi m})<2^{-10m-3}\) for large \(m\). Together with the guarded elementary calculation this proves deterministic polynomial bit cost for any requested \(0\le b\le10m\), including the construction of (1). The result gives the actual two partial sums. The signed contribution from the other odd addresses remains to be evaluated to recover \(\sigma_1(N)\) by the full projection.

## Three fixed pairwise coprime moduli

There is a different counting constraint for three independent moduli on the same input band. Let \(M_1,M_2,M_3\) now be any fixed pairwise coprime positive integers, each \(U^{1/2+o(1)}\). Take fixed integers \(j_1,j_2,j_3\) with \(\max_i|j_i|\le J=U^{o(1)}\), at least two distinct. For at most \(U^{1/2+o(1)}\) integers \(n\in(U,2U]\) can one choose an integer \(0\le B\le CUm\), with \(C\) fixed, satisfying all three congruences \(n\equiv j_i B\bmod M_i\).

Indeed the lattice of \((n,B)\in\mathbb Z^2\) defined by these congruences has determinant \(M_1M_2M_3\). For each \(B\) the Chinese remainder theorem selects exactly one \(n\) modulo that product. A nonzero lattice vector has sup norm at least \(\min_i M_i/(1+J)\). Otherwise every congruence would force the exact equality \(n=j_i B\), and two distinct slopes would give the zero vector. If all the lattice points in the stated rectangle are collinear, spacing along that line therefore gives \(O(1+Um(1+J)/\min M_i)\) points. If they are noncollinear, triangulate their convex hull with every lattice point in the rectangle as a vertex. For example begin with the boundary polygon's extreme vertices and insert each additional point in a containing triangle or edge. At least \(s-2\) nondegenerate triangles result when there are \(s\) points. Each has area at least \(M_1M_2M_3/2\). The rectangle's area \(O(U^2m)\) bounds the count by \(O(1+U^2m/(M_1M_2M_3))\). Both cases give the stated exponent, even allowing \(B\) to depend arbitrarily on \(n\). A supplied collection of \(U^{o(1)}\) such triples obeys the same bound after a union, with uniform size exponents. The two-coprime-modulus construction above achieves simultaneous resonances on its entire band.
