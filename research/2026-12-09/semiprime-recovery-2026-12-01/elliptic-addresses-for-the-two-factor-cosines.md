# Elliptic addresses for the two factor cosines

Let \(N\ge2\), \(U,\ell\ge1\), \(0\le a<U\), \(0\le v<\ell\), \(z=v/\ell\), \(\tau=a/U+i/N\), and \(Q=e(\tau)\), where \(e(t)=\exp(2\pi i t)\). At any requested pair of labels \(a,v\), deterministic \(\operatorname{poly}(b+\log(2NU\ell))\) bit operations suffice to compute the complex value below to absolute error \(2^{-b}\).
\[
 R_N(a,v)=\frac1{\sqrt N}\sum_{h,d\ge2} d\cos(2\pi d z)\,Q^{hd}.
\]
For \(N=pq\) a product of distinct primes, the coefficient of \(Q^N\) is
\[
 m_N(v)=\frac{p\cos(2\pi pv/\ell)+q\cos(2\pi qv/\ell)}{\sqrt N}.
\]
When \(p<q<2p\), \(|m_N(v)|\le3/\sqrt2\). For an odd prime \(\ell\nmid N\), orthogonality on \(v\bmod\ell\) gives cosine scores \(p/(2\sqrt N)\) and \(q/(2\sqrt N)\) if the two folded residues are distinct. The scores add when \(p\equiv\pm q\bmod\ell\). The cost above is for a single address of the generating series. The last paragraph gives the separate Fourier average that extracts its marked coefficient. At \(v=0\) the coefficient is the ordinary factor sum divided by \(\sqrt N\). [Earlier divisor-sum readout](../wimmelbilder/notes/one-contraction-factor-moment.md)

## A rapidly convergent formula at each address

Start with both indices positive and omit the normalizing factor. The resulting series is \(L=\sum_{d\ge1}d\,Q^d\cos(2\pi dz)/(1-Q^d)\). Write \(\wp_\tau,\zeta_\tau\) for the Weierstrass functions of the lattice \(\mathbb Z+\mathbb Z\tau\) and \(H_\tau=2\zeta_\tau(1/2)/\pi^2\). For \(0<z<1\), the Fourier expansion with real period one gives \(8L=\csc^2(\pi z)-\wp_\tau(z)/\pi^2-H_\tau\). [DLMF 23.8.1](https://dlmf.nist.gov/23.8.E1)

Take \(\gamma=\left(\begin{smallmatrix}A&B\\ C&D\end{smallmatrix}\right)\in\mathrm{SL}_2(\mathbb Z)\) with \(\tau'=\gamma\tau\) in the usual closed fundamental domain, and set \(j=C\tau+D\). Since \(j^{-1}=A-C\tau'\), the reduced argument is \(w=u+r\tau'\), where \(u,r\) are the representatives in \([-1/2,1/2)\) of \(Az,-Cz\) modulo one. Homogeneity gives \(\wp_\tau(z)=j^{-2}\wp_{\tau'}(w)\). For the quasi-period correction put \(\eta'_1=\zeta_{\tau'}(1/2)\) and \(\eta'_3=\zeta_{\tau'}(\tau'/2)\). Translation by \(1\) in the old lattice corresponds to translation by \(A-C\tau'\) in the new one. The quasi-period formula and \(\eta'_1\tau'-\eta'_3=\pi i\) give \(\zeta_\tau(1/2)=j^{-1}(A\eta'_1-C\eta'_3)=j^{-2}\eta'_1+C\pi i/j\). The cosecant expansion of \(\wp_{\tau'}\) therefore gives
\[
 8L=\csc^2(\pi z)
    -j^{-2}\sum_{k\in\mathbb Z}\csc^2\!\big(\pi(w+k\tau')\big)
    +\frac{2C}{\pi i j}.
 \tag{1}
\]
[Cosecant expansion](https://dlmf.nist.gov/23.8.E3) · [Homogeneity](https://dlmf.nist.gov/23.10.iv) · [Quasi-periods](https://dlmf.nist.gov/23.2.E11) · [Legendre relation](https://dlmf.nist.gov/23.2.E14)

At \(z=0\), first take the limit with unreduced argument \(w=z/j\). The expansion \(\csc^2(\pi z)=1/(\pi z)^2+1/3+O(z^2)\) cancels the two poles exactly. Use
\[
 8L=\frac13-j^{-2}\left(\frac13+
       \sum_{k\ne0}\csc^2(\pi k\tau')\right)+\frac{2C}{\pi i j}.
 \tag{2}
\]

## Bit cost and removal of the two trivial divisors

Gauss reduction on the integer plane lattice with basis \((NU,0),(Na,U)\) produces the reduced basis and tracks its unimodular change of coordinates in polynomial bit time. Orient the basis positively and reduce the real part of its ratio to \([-1/2,1/2]\). The ratio is \(\tau'\), with \(\Im\tau'\ge\sqrt3/2\). All grid, basis and reduced argument coordinates are exact rationals of polynomial bit length. If \(C\ne0\), then \(|j|\ge |C|/N\). If \(C=0\), then \(|j|=1\). Consequently \(|j|^{-2}\le N^2\) and \(|C/j|\le N\).

For \(k\ne0\), \(|\Im(w+k\tau')|\ge (|k|-1/2)\sqrt3/2\). The cosecant squares decay exponentially there, so \(K=O(b+\log(2N))\) terms on each side suffice in (1) and (2), including the multiplier \(j^{-2}\). At \(k=0\) in (1), either \(|r|\ge1/\ell\), or \(r=0\) and the distance of \(u\) from an integer is at least \(1/\ell\). Otherwise the reduced denominator of \(z\) would divide both \(A\) and \(C\).

Compute each cosecant square as \(-4E/(1-E)^2\), where \(E=e(\pm t)\) for the argument \(t\) with sign chosen so \(\Im(\pm t)\ge0\). Reduce the real part modulo one exactly. The denominator \(|1-E|\) is \(\gg1/\ell\) at the possible near-pole terms, including the original \(z\), and is bounded below by a positive constant in the tails. For a large imaginary part the exponential can be rounded to zero once its contribution is below the working tolerance. These bounds give a polynomial in \(N,\ell,K+1\) for the amplification of absolute errors, including the sum, since the derivative of \(-4E/(1-E)^2\) is \(O(|1-E|^{-3})\). Standard series with range reduction evaluate \(\pi\) and the bounded exponentials to the required precision in polynomial bit time.

Put \(y=e(z)\) and \(P(t)=t/(1-t)^2\). From \(L\) subtract \((P(Qy)+P(Q/y))/2\) for \(h=1\) and \(\cos(2\pi z)Q/(1-Q)\) for \(d=1\). Add \(Q\cos(2\pi z)\) for their intersection and divide by \(\sqrt N\). The additional denominators have magnitude \(\ge1-e^{-2\pi/N}\gg1/N\) before squaring. Thus \(b+O(\log(2N\ell(K+1)))\) fractional bits, with a sufficiently large absolute constant, also pay for these subtractions and the final rounding. The remaining coefficient at \(N=pq\) has exactly the ordered terms \((h,d)=(q,p),(p,q)\).

For example, take \(U=N(b+3\lceil\log_2(2N)\rceil+10)\). Then \(e^{2\pi}U^{-1}\sum_{a=0}^{U-1}R_N(a,v)e(-aN/U)\) differs from \(m_N(v)\) by less than \(2^{-b}\). Address orthogonality leaves only the indices \(N+tU\), \(t\ge0\). The absolute unnormalized coefficient at \(n\) is at most \(\sum_{d\mid n}d\le n^2\). Writing \(s=U/N\), the total normalized tail is at most \(N^{3/2}\sum_{t\ge1}(1+ts)^2e^{-2\pi ts}\ll N^{3/2}e^{-\pi s}\), with constant at most two for \(s\ge1\). Direct summation of the displayed average uses \(U\) addresses. A quarter-cost procedure to obtain the coefficient remains open.
