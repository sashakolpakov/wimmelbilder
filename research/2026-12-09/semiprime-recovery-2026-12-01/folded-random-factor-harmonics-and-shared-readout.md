# Low bits of random factor harmonics

The fundamental frequencies \(p,q\) themselves are rare targets in the square-window experiments. There is also a sufficient source using *random multiples* of a factor. This note gives an exact transformation of their low bits to the input of the earlier simultaneous-approximation algorithm. It does not assume that ordinary draws of modular squares produce those bits. [Earlier common-denominator reduction](short-window-frequencies-and-common-denominators.md) · [Fourier law of the named prime](fixed-bin-factor-bit-readings.md#an-exact-arithmetic-signal)

## Exact change of variables

Let \(N=pq\), with distinct odd primes, and fix the same named prime \(p\) for a batch. A Fourier address of the ideal signal \(\chi_p\) is \(k=qj\) with \(j\) uniform on \(1,\ldots,p-1\). Given only \(m=k\bmod D\), where \(D\) is a power of two, set \(a=[N^{-1}m]_D\), using residues \(0,\ldots,D-1\). Then \(pa=j+Dh\). If \(D\ge p\), \(a\ne0\), \(1\le h<p\), and
\[
 a=\left\lceil Dh/p\right\rceil,\qquad h=-D^{-1}j\bmod p.
\]
Indeed \(1\le j<p\) and \(pa\ge p>j\), so \(h>0\), and \(a<D\) gives \(h<p\). Thus \(h\) is uniform. An independently chosen or data-dependent sign on \(m\) simply negates the corresponding lattice coordinate modulo \(D\). Representative choices differing by \(D\) never affect the lattice.

For completeness, use \(n=\lceil\log_2 N\rceil,\ b=\lceil\sqrt n\rceil,\ h_0=2\lceil\sqrt N\rceil\), and let \(D\) be the least power of four at least \(2^{4b}h_0\). Suppose \(p,q\) are balanced, so \(p<h_0\). With \(b\) independent samples \(a_i\), apply ordinary \(3/4\)-LLL to
\[
  (x,\;xa_1-Dz_1,\ldots,xa_b-Dz_b),\qquad x,z_i\in\mathbb Z .
\]
The vector with \(x=p\) and remaining coordinates equal to the signed \(j_i\) has length at most \(h_0\sqrt{b+1}\). The first reduced basis vector therefore has norm at most \(H=2^b h_0\), by the \(2^{b/2}\) approximation factor. Its first coordinate is nonzero because \(D>H\). For all sufficiently large inputs \(H<N\). [LLL bound used in the earlier reduction](short-window-frequencies-and-common-denominators.md#a-polynomial-decoder-for-the-ideal-mixture)

For a fixed \(0<|x|\le H\) with \(p\nmid x\), any coordinates \(|y_i|\le H\) would imply \(xj_i-py_i'=t_iD\), where the sign of \(y_i'\) may absorb the input sign. Here \(t_i\ne0\), since \(p\nmid xj_i\), and \(|t_i|\le2pH/D\). Each \(t_i\) admits at most one \(j_i\in[1,p-1]\), by reducing modulo \(p\). A union bound makes the probability that any such \(x\) occurs at most
\[
 2H\left(\frac{4pH}{(p-1)D}\right)^b=o(1).
\]
Conditioning every \(j_i\) to be odd costs at most a factor two inside the parentheses. Even with that factor the base is at most \(12\cdot2^{-3b}\), whereas \(\log_2(2H)\le n/2+b+O(1)\). Outside this event \(1<\gcd(x,N)<N\). The computation takes polynomial bit time. Joint total variation error \(\delta\) in the samples adds at most \(\delta\) to the failure bound; conditional per-sample error \(\delta/b\) suffices by coupling.

The balance assumption above is used only to ensure \(p<h_0\). For any distinct odd semiprime the uniformly chosen Jacobi-minus-one naming unit names its smaller prime with probability \(1/2\), by the Chinese remainder theorem. Keep the naming unit fixed for all samples within a batch. A provider respecting its work cap on either orientation and its stated sample guarantee on the smaller-prime orientation consequently suffices at all factor ratios, by fresh batches and verified gcds. This is a conditional transfer for semiprimes.

## A readout at this wider modulus

The earlier fixed-width jump proof uses \(D\asymp\sqrt N\). For the larger \(D\) just selected, take \(B=\lfloor N/D\rfloor\), \(S=4\lceil N/D\rceil\), and again \(V=1+2(U_1+U_2)\). Equations (1) and (2) of the readout are identities for every dyadic \(D\) coprime to \(N\). Choose the odd \(v\) uniformly in \([S+1,2S-1]\); its endpoint mass contributes at least \(N/(2DS)\ge1/16\) for \(D<N\). Here \(D=\sqrt N\,2^{O(\sqrt{\log N})}\), \(H_V=4S-3=O(N/D)\), and \(S=N^{1/2-o(1)}\). Only \(O(1)\) values of the lift index are possible when testing \((v')^2-v^2=DB-jN\). Their right sides are nonzero and of size \(O(N)\), so the same elementary divisor count makes the fraction of rejected \(v\)'s \(N^{-1/2+o(1)}\). The normalized two-impulse readout therefore still works at constant absolute precision, up to sign, for a retained odd label. [Real-mask decoding and exact jump normalization](common-frequency-readout-from-square-window-jumps.md)

This gives a precise sufficient operation: for each member of a batch, retain one fresh odd label distributed as \(qj\bmod D\) through its \(O(\log D)\) power readings. The displayed lattice proof then uses typical multiples, so it requires no probability of hitting \(p\) or \(q\) itself. Setting up the mask and programming its translations is affordable. The reference law for the retained labels remains an additional requirement. In particular the wide chart used for this readout has no asserted approximation to that law. The earlier exact \(\lceil Dh/p\rceil\) transformation also explains why this requirement differs from sampling a uniform bin at a shorter width.
