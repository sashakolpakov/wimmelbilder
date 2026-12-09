# A repeated Fourier mask gives a factor bit at a labeled bin

Let \(N=pq\) be a product of two distinct odd primes. Use the named prime \(p\) and the signed spatial source in the [fixed-bin reduction](fixed-bin-factor-bit-readings.md). Let \(j\) be the ideal harmonic, uniform on \(1,\ldots,p-1\). Apply the same Fourier mask twice with fresh independent measurement randomness conditional on this **same** \(j\). A mask at unit stride \(a\bmod N\) and width \(U\) has bin probabilities \(|D_U(aj/p-h/U)|^2\), where \(D_U(x)=U^{-1}\sum_{s=0}^{U-1}e^{2\pi isx}\). Write \(H_1,H_2\) for the bins. The requested address \(0<h<U\), the width, the stride, and the persistent naming unit are public.

At \(p/2<U<p\), put \(L=2U-p\). Then
\[
 \Pr(H_2=h\mid H_1=h)
 =\frac{2U^2+1}{3U^2}
     +\frac{L^3-L}{3U^3}\cos(2\pi p h/U). \tag{1}
\]
Thus the only desired readout is a **yes or no** to whether the second mask returns the requested address. On a good large width \(3p/5\le U\le9p/10\), the coefficient of the cosine exceeds \(1/100\). Independent repetitions estimating (1) to additive error \(1/400\) suffice for a classical polynomial-work factor decoder. Obtaining that conditional estimate in classical quarter-exponent work from \(N\) remains open.

## Why the coefficient survives

Temporarily include \(j=0\). The coarse marginal is \(1/U\), and \(D_U(-h/U)=0\) at the stated bins, so deleting zero preserves the conditional law. The repeat probability is \(U\) times the average fourth power of the geometric sum \(D_U\) on the shifted grid. The stride permutes the grid; it can even be freshly chosen at random among units before the two readings and shared. Put \(t_k=(U-|k|)_+\). The Fourier coefficients of the fourth power are \((t*t)_s/U^4\). Only \(s=0,\pm p\) survive the grid average. At zero the convolution is \((2U^3+U)/3\). At \(p\) it is \(\sum_{x=1}^{L-1}x(L-x)=(L^3-L)/6\), and at \(-p\) it has the same value. Substituting proves (1), including the zero contrast at \(L=1\). At a good width \(L/U\ge1/3\), giving the claimed constant for all sufficiently large \(U\).

The choice of address matters. For the padded harmonic prior, every statistic depending only on \(H_2-H_1\bmod U\) has exactly its law on the public \(N\)-grid. Indeed, summing the probability of \((h,h+d)\) over \(h\bmod U\) retains only terms whose total Fourier frequency is divisible by \(U\). Grid averaging also requires divisibility by \(p\). In the range \(|s|\le2U-2\) their only common multiple is zero. The public grid gives the same zero-frequency contribution since \(N>2U-2\). Removing the zero harmonic changes the joint law by at most \(1/p\) in total variation. For the conditional means in (1), forgetting a uniformly selected *nonzero* address leaves a cosine average of \(-1/(U-1)\), since the sum over all addresses is zero. These are different ways of forgetting the address.

## Decoding and factor sizes

Subtract the public first term in (1). Choose \(P\) from \(\{p,-p\}\) with \(P\equiv1\bmod4\). For \(3\le j\le v_2(U)\) the addresses \(h_j=U/2^j\) and \(h'_j=h_j+U/4\) give the same positive amplitude times \((\cos(2\pi P/2^j),-\sin(2\pi P/2^j))\). The two possible lifts of \(P\bmod 2^{j-1}\) give opposite pairs, with at least one coordinate of magnitude \(>1/(100\sqrt2)\). Starting from the known residue modulo 4, error at most \(1/400\) on each probability gives its next bit. Try both signs of the resulting residue modulo \(2^{v_2(U)}\) and take gcds of the candidate integers in \((U,2U)\) with \(N\).

For \(p<q<2p\), one can try the single public width divisible by a power of two greater than \(\sqrt N/64\) in the [balanced reduction](balanced-period-fourier-reduction.md). It is a good width when the named prime is the smaller one. A uniform unit of Jacobi sign \(-1\) names the smaller prime with probability \(1/2\); keep the same naming unit throughout each bit decode. A fresh name can be tried if the resulting gcds fail. First trial-divide by primes below 20. For the remaining inputs at arbitrary factor ratios, use the earlier widths \(3\cdot2^k,4\cdot2^k\). At least one is good for the named prime and has \(2^{v_2(U)}\ge U/3\). There are only constantly many integer candidates on this try and \(O(\log N)\) widths overall. An acquisition algorithm with the required accuracy on a good width must have a time budget on every attempted width. Fresh conditional measurements, or estimates with an explicit joint error guarantee over the requested addresses, are needed for amplification. Drawing two independent coarse labels with fresh harmonics has no such guarantee.

## How far the public conditional sampler reaches

Allow the second width to be \(V<p\) and write \(f=\max(U+V-p,0)\). At any prescribed \(h\ne0\), the public posterior sampler gives a second-bin distribution \(\widetilde P_h\) with
\[
       d_{\rm TV}(P_h,\widetilde P_h)
          \le \frac{f(f-1)}{2UV}.
\]
The bound also applies after any public threshold or grouping of the second bins. Sampling the public posterior costs expected polynomial bit work. [Prescribed-bin sampler](postselected-fourier-readings-at-a-prescribed-bin.md)

To prove the bound, use the \(V\) aperture sites \(i=0,\ldots,V-1\). Conditional on the first bin, the second-bin law is the diagonal after a unitary Fourier transform of the matrix with entries \(V^{-1}\mathbb E[e^{2\pi i(i-j) aJ/p}\mid h]\), where \(J\) is the harmonic and \(j\) is now a site index. In the public comparison use the analogous matrix for modulus \(N\). For \(s=i-j>0\), the only extra coefficient on the \(p\)-grid is at \(k=p-s\) in the first mask's triangle, with magnitude \((U+s-p)_+/(UV)\). Its phase is constant times a product of unit row and column phases. The negative corner is its adjoint. In the positive corner put \(x=V-1-i,\ y=j\); the numerator is \((f-1-x-y)_+\). For \(f\ge2\) it equals
\[
       \sum_{\ell=0}^{f-2}1_{x\le\ell}\,1_{y\le f-2-\ell}.
\]
Each resulting rank-one rectangle has trace norm
\(\sqrt{(\ell+1)(f-1-\ell)}\le f/2\). Add both corners and divide by \(2UV\) to bound the total variation of the measured diagonals. For \(f\le1\) there is no corner. This argument needs neither the factor nor the value of \(f\) to run the simulator. When \(f=\exp(O(Q_N))\) and \(U\asymp p\asymp\sqrt N\), \(f\le V\) gives error at most \(f/(2U)\). Even \(\exp(O(Q_N))\) such draws have total error \(o(1)\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). At the good equal widths \(3p/5\le U\le9p/10\) in (1), \(f\) is instead a positive fraction of \(U\). That regime is precisely where a labeled repeat can have constant factor-dependent contrast.
