# One fresh rounded harmonic reading on a balanced input

Let \(N=pq\) with distinct odd primes of ratio less than two, either naming of \(p,q\) allowed. Let \(D\) be a public power of two with \(D\gg\sqrt N\) and \(D/\sqrt N=N^{o(1)}\); here \(\gg\) means bounded below by a fixed positive constant times \(\sqrt N\). This includes both the original chart modulus and the wider modulus used for simultaneous approximation. For public integer lag \(u\) and bin count \(A\ge1\), the reference observation chooses a fresh uniform odd \(j\in[1,p-1]\) and returns the integer
\[
       Y=\left\lfloor A [u qj]_D/D\right\rfloor,\qquad 0\le Y<A.
\]
For \(A,\delta^{-1}\le L_N[1/4,O(1)]\), \(0<\delta\le1/2\), there is a classical algorithm taking \(N,D,u,A,\delta\) which either returns a verified proper divisor or samples this one reading within total variation \(\delta\), for all sufficiently large balanced inputs. Its bit cost is polynomial in \(\log N,A,\delta^{-1}\) and the written input length. It uses the canonical signed angular coordinate shown in the formula; deterministic processing of the reported bin is also allowed. No factor or hidden frequency is supplied. [Folded harmonic and its connection to the factor decoder](folded-random-factor-harmonics-and-shared-readout.md)

## Finding a divisor when a phase mean is large

Put \(P=(p-1)/2\). For one integer \(h\),
\[
  \mathbb E\,e_D(huqj)=e_D(huq)\frac1P\sum_{i=0}^{P-1} e_D(2huqi).
\]
For \(a=[2hu]_D\ne0\), \(aq\ne0\bmod D\). The modulus of the right side is bounded by \(D/(2P\|aq\|_D)\), where \(\|y\|_D\) is distance to the nearest multiple of \(D\). This follows by summing a geometric progression and using \(|1-e_D(y)|\ge4\|y\|_D/D\).

Use the public bounds \(P_*=\lfloor\sqrt{N/2}/4\rfloor\le P\) and \(K=\lceil\sqrt{2N}\rceil\ge q\). For tolerance \(\eta>0\) put \(R=\lceil D/(2P_*\eta)\rceil\). In this application \(R=N^{o(1)}<\sqrt{N/2}\) for sufficiently large \(N\). To handle \(a\ne0\), consider pairs of integers with
\[
       y=ax\bmod D,\qquad |x|\le K,\quad |y|\le R .
\]
If the phase mean exceeds \(\eta\), one such pair has \(x=q\). The following procedure returns a verified divisor whenever that pair exists. It uses \(O(1+KR/D)\) candidate checks plus polynomial work in the bit lengths per check and for initialization.

Scale each pair to \((Rx,Ky)\), giving an integer lattice with basis \((R,Ka),(0,KD)\) and determinant \(\Delta=RKD\). The box lies in the ball of radius \(T=2RK\). Gauss-reduce the basis to \(b_1,b_2\), with \(|b_1|\le|b_2|\) and \(|\langle b_1,b_2\rangle|/|b_1|^2\le1/2\). The separation between lines parallel to \(b_1\) is \(s=\Delta/|b_1|\ge\sqrt3\,|b_1|/2\). This reduction and the squared comparisons take polynomial bit time. [Kannan, §2.5, Gauss reduction in two dimensions](https://cs-www.cs.yale.edu/homes/kannan/Papers/annualreviews.pdf#page=12)

* If \(s\le T\), all points in the ball occur among \(i b_1+h'b_2\) with \(|h'|\le T/s\) and \(|i+h'\langle b_1,b_2\rangle/|b_1|^2|\le T/|b_1|\). Both ratios are bounded below by an absolute positive constant. Thus at most \(O(T^2/\Delta)=O(KR/D)\) candidate pairs are checked. Round the index intervals outward, undo the scaling, and test \(\gcd(x,N)\).
* If \(s>T\), all box points lie on the line of \(b_1\), and each is an integer multiple of \(b_1\) because it belongs to the reduced lattice basis. Let its unscaled coordinates be \(x_1,y_1\). If a box point has first coordinate \(q\), then \(|x_1|=q\) or \(1\). The latter would force \(y_1\ne0\) since \(a\ne0\bmod D\), and the box point would have \(|y|\ge q>R\). Thus testing \(\gcd(x_1,N)\) suffices in this case.

Only gcds strictly between one and \(N\) are returned. With \(K/P_*=O(1)\) and \(D\gg K\), the count is \(O(1+\eta^{-1})\). The conclusion on any input satisfying the balance promise and the displayed size bounds is pointwise: if no factor is returned, the phase mean has modulus at most \(\eta\).

## From phase means to an angular bin

The proposed inexpensive sample picks a uniform odd \(z\bmod D\) and returns \(\lfloor A[uz]_D/D\rfloor\). Define \(G=D/\gcd(2u,D)\), \(\zeta=\delta/(4A)\), and \(M=\lceil512/\zeta^2\rceil\). Take \(\eta=\zeta/(16(1+\lceil\log_2 M\rceil))\). All parameters have polynomial written size; a smaller rational tolerance may be used.

If \(G\le M\), the reference traverses \(P\) consecutive steps on a \(G\)-point orbit. It is the same equally spaced coset as the baseline orbit, since \(q\) is odd and invertible modulo \(D\). A run of \(P\) steps differs in total variation from the uniform orbit by \(r(G-r)/(PG)\le G/(4P)\) with \(r=P\bmod G\). This is below \(\delta\) for sufficiently large \(N\) in the stated range. Emit the baseline sample.

If \(G>M\), apply the divisor procedure at every \(1\le h<M\). All have \(2hu\ne0\bmod D\). If it completes without a factor, all these Fourier coefficients of the target angular distribution \(\mu\) have modulus at most \(\eta\). The baseline angular distribution \(\beta\) is uniform on a \(G\)-point coset. Here is a uniform interval estimate with endpoint control.

The nonnegative Fejér kernel \(K_M(t)=M^{-1}|\sum_{j=0}^{M-1}e^{2\pi ijt}|^2\) integrates to one. At circle distance at least \(t_0=\zeta/16\) from zero its integrated tail is at most \(\tau=1/(2Mt_0)\le\zeta/64\), by the geometric-series bound. Enlarge a half-open arc \(I_0\) by \(t_0\) at both ends, using the full circle if necessary. Convolving its indicator with \(K_M\) gives a value at least \(1-\tau\) everywhere on \(I_0\). The nonzero Fourier coefficients of an arc have modulus at most \(1/|h|\), and those of the kernel are bounded by one and vanish at \(|h|\ge M\). Thus
\[
  (1-\tau)\mu(I_0)\le |I_0|+2t_0+2\eta(1+\log M).
\]
In particular \(\mu(I_0)-|I_0|\le\zeta\), while \(\big|\beta(I_0)-|I_0|\big|\le1/G\). Sum the positive probability differences over the \(A\) bins. The total variation is at most \(A(\zeta+1/G)\le\delta\). Emit the baseline sample. The whole procedure costs \(O(M(1+\eta^{-1})\,\mathrm{poly}(\log N,\log M,\log\eta^{-1}))\) bit operations, with ordinary input-reading costs added. The screening proof uses no finite instance or empirical distribution assumption.

## Repeating the operation

There is a same-address consequence even without independent resets. Write \(D=2^s\), \(A=2^b\). To read bits \(t,\ldots,t+b-1\) of a single folded label \(m=[qj]_D\) (least significant bit numbered zero), choose \(u=2^{s-t-b}\), with \(0\le t\le s-b\). Then the reported angular bin is exactly \(\lfloor m/2^t\rfloor\bmod 2^b\). Thus any chosen contiguous block of \(b=O((\log N)^{1/4}(\log\log N)^{3/4})\) bits of the ideal folded harmonic can be sampled jointly within the stated error, or the procedure returns a factor. This joint statement concerns all the bits in the one reported block.

One may also retain a second block consisting of the lowest bits of that very same address. Let \(L\mid D\) be a power of two, \(2\le L\le L_N[1/4,O(1)]\). In the reference law the residue \(m\bmod L\) has distance at most \(L/(8P)\) from uniform on the odd residues, by the orbit formula with \(G=L/2\). Draw a public uniform odd residue \(r_0\bmod L\). Conditional on this residue in the target, the possible \(j\)'s form one progression of step \(L\), with count at least \(\lfloor(p-1)/L\rfloor\). Its offset is unknown. The geometric bound above is independent of that offset. Use \(a=[hLu]_D\), \(P_*=\lfloor\sqrt{N/2}/(2L)\rfloor\), \(G=D/\gcd(Lu,D)\), and the baseline uniform on \(z=r_0\bmod L\). Both angular orbits are the same coset: multiplication by \(q\) sends the target's starting residue modulo \(L\) to \(r_0\), and \(q\) is a unit modulo \(D\). The geometric, small-orbit, and interval estimates all apply conditional on \(r_0\); the small-orbit error uses the new progression count. The lattice screen now costs \(O(1+L/\eta)\) candidate checks per harmonic, still within the quarter scale. The bound \(R<q\) still holds uniformly. The lag \(u\) can be selected after seeing \(r_0\). Using \(\delta/2\) for the conditional angular approximation leaves room for the \(L/(8P)=o(\delta)\) marginal error at sufficiently large \(N\).

If an early factor check depends on \(r_0\), couple the true and uniform \(r_0\)'s first and run the same test in both experiments. The joint claim is then for the stopped reference with this test, or for a verified factor in place of any further outputs. In particular one low block and one prescribed higher block can be sampled for a common ideal label. Repeating the operation on new random residues does not extend a previously returned sample by arbitrarily many bits.

## A longer low block on the same label

The low modulus \(L\) can be much larger if each of the same \(M-1\) individual harmonic tests uses the previously proved rectangular small-root algorithm. Let \(n=\lceil\log_2N\rceil\). In particular we can keep \((1/4)\log_2N-O(\log(A/\delta)+1)\) low bits together with the prescribed angular bin. The low bits alone can already be nearly uniform; the improvement concerns their joint distribution with the other reading. [Existing primitive-direction algorithm and proof](zero-bin-distance-and-rectangular-lag-search.md#a-polynomial-work-search-over-a-rectangle-of-lags) · [Cohn and Heninger, Theorem 1.1, for the underlying univariate method](https://arxiv.org/pdf/1008.1284#page=2)

Use \(P_*=\lfloor\sqrt{N/2}/(2L)\rfloor\) and its corresponding \(R\) as above. For one nondegenerate harmonic write \(g=\gcd(hLu,D)\), \(G_h=D/g>1\) and let \(b_h\) be a least-absolute inverse of \(hLu/g\bmod G_h\). In particular \(g\ge L\). A resonance \(\|hLu q\|_D\le R\) would imply
\[
 q=b_h e+G_h z,\quad 0<|e|\le E=\lfloor R/g\rfloor,
 \quad |z|\le K/G_h+E/2 .
\]
The integer \(e\) is nonzero because \(q\) is odd and \(G_h>1\) is a power of two. Skip the harmonic if \(E=0\). For \(E\ge1\) use strict integer coordinate bounds \(Y=E+1,\ X=1+\lfloor(K+|b_h|E)/G_h\rfloor\). Then
\[
 XY\le 2KE/G_h+3E^2
     \le 2KR/D+3(R/L)^2 .
\]
If the public final bound is at most \(N^{1/4}/16\), these bounds lie below either balanced prime. Set \(\beta=1/2-2/n\). Both primes are at least \(N^\beta\) for sufficiently large \(N\), and \(N^{1/4}/16\le N^{\beta^2}/4\). A qualifying \((z,e)\) is primitive: its content divides the prime \(q\) while \(0<|e|<q\). Apply the existing algorithm to the slope \(b_h G_h^{-1}\bmod N\) on this single rectangle. The lag \(z+(b_h G_h^{-1})e\) has gcd exactly \(q\) with \(N\), since its product with \(G_h\) equals \(q\bmod N\). The algorithm therefore either returns a verified factor or certifies the absence of the resonance, in polynomial bit work for this \(h\). All the previous interval and coupling estimates apply.

Indeed \(K/P_*=O(L)\), so the public area bound is \(O(L/\eta+(D/(K\eta))^2+1)\). In the stated range the second term is \(N^{o(1)}\). A sufficiently small fixed \(c>0\) allows every dyadic \(L\le c\eta N^{1/4}\) for sufficiently large \(N\). The construction can choose its largest \(L\) by the displayed public area test, trying powers of two downwards from \(N^{1/4}\). The marginal error \(L/(8P)\) and the conditional small-orbit error \(M/(4\lfloor(p-1)/L\rfloor)\) remain \(o(\delta)\). The algorithm draws an \(r_0\) with \(\log_2L\) bits and calls one polynomial-work rectangle routine per harmonic; its runtime has no multiplicative factor \(L\). The conditional angular estimate also applies at an individually prescribed odd \(r_0\), using its own public early factor check.

Public lags may depend on earlier outputs. For \(T\) fresh readings, use tolerance \(\delta/T\) per call. Couple one step at a time. Against the reference equipped with the same public factor test, the two stopped transcripts differ in total variation by at most \(\delta\). Against a reference without that early exit, the guarantee is that the simulator returns a verified factor or reproduces the reference transcript, except with probability at most \(\delta\). The work stays within the quarter scale when \(T,A,\delta^{-1}\) do.

The real-mask decoder uses enough displacements of the **same** harmonic to recover a label of length \(\Theta(\log N)\). Independently resampling the baseline across blocks does not supply that joint law. [Same-frequency readout](common-frequency-readout-from-square-window-jumps.md)
