# Unequal Fejér apertures at a fixed first bin

A wide second aperture can retain just one bit and still carry a constant factor-dependent signal at a prescribed first bin. The bit is the parity of the second label. Its signal is the difference between the hidden period and a public half-aperture. A separate public simulation works at quarter cost for much shorter first apertures and coarse second output. Both calculations use the same hidden harmonic in the two masks.

## Exact joint and conditional laws

Let \(N=pq\) be an odd semiprime with distinct primes. Take a hidden \(J\) uniform on the nonzero residues modulo \(p\), and let \(\theta=aJ/p\bmod 1\) with \(a\) a public unit modulo \(N\). Put
\[
 e(x)=\exp(2\pi i x),\qquad D_W(x)=W^{-1}\sum_{j=0}^{W-1}e(jx),\qquad
 T_W(k)=(W-|k|)_+.
\]
The width-\(U\) first mask has likelihood \(|D_U(\theta-h/U)|^2\) at bin \(h\). The width-\(V\) second mask, with public unit relative stride \(c\) and public rational phase shift \(\zeta\), has likelihood \(|D_V(c\theta-b/V-\zeta)|^2\) at bin \(b\). The experiment draws the labels independently conditional on their common \(\theta\). Averaging over \(J\) generally makes the labels dependent.

First pad the harmonic prior with zero and let \(M\) be the grid order. The true padded order is \(p\) and the public comparison order is \(N\). Exact finite Fourier expansion gives joint mass
\[
 \frac{1}{U^2 V^2}
 \sum_{\substack{|k|<U,\ |\ell|<V\\M\mid k+c\ell}}
 T_U(k)T_V(\ell)e\bigl(-kh/U-\ell(b/V+\zeta)\bigr).             \tag{1}
\]
For the true nonzero prior, subtract the product of the two zero-harmonic likelihoods from \(p\) times this padded mass and divide by \(p-1\). When \(2\le U<p\) and \(0<h<U\), the first likelihood vanishes at harmonic zero. The padded first marginal is \(1/U\) on both grids by orthogonality. Hence the true conditional mass of \(b\) given this \(h\) is exactly \(U\) times (1) with \(M=p\). The public conditional comparison uses \(M=N\) and the same multiplier \(U\). This is valid for arbitrary \(V\). [Public posterior sampling](postselected-fourier-readings-at-a-prescribed-bin.md)

In the unshifted common-stride case \(c=1,\zeta=0\), let \(U,V<p\), \(\alpha=h/U\), \(\beta=b/V\), and \(f=(U+V-p)_+\). The only unshared grid frequencies are \(\pm p\) when \(f\ge2\). Setting \(j=U-k\) in the positive alias gives the exact conditional mass difference
\[
 P_p(b\mid h)-P_N(b\mid h)
 =\frac{2}{UV^2}\Re\left[e(f\beta)
         \sum_{j=1}^{f-1} j(f-j)e(j(\alpha-\beta))\right].       \tag{2}
\]
The sum is zero when \(f\le1\). If \(\alpha=\beta\), the difference simplifies to \((f^3-f)\cos(2\pi p\alpha)/(3UV^2)\), using that \(U\alpha\) and \(V\alpha\) are integers. Equal widths recover the existing repeated-mask contrast. [Equal-width repeat and total variation bound](repeating-the-same-fourier-mask-at-a-labeled-bin.md)

## A wide unequal pair with an informative parity

Choose \(c=1\), even second width \(V=2r<p\), and report \(S=(-1)^b\). For fixed \(\theta\) its mean is \(\cos(2\pi r(\theta-\zeta))\), since the parity-weighted sum over bins keeps only frequencies \(\ell=\pm r\) of the second triangle, each with coefficient \(1/2\). Equation (1) gives
\[
 \mathbb E_p[S\mid h]
 = (1-r/U)_+\cos(2\pi r(\alpha-\zeta))
   +(1-(p-r)/U)_+\cos(2\pi((p-r)\alpha+r\zeta)).              \tag{3}
\]
The first summand is the entire public posterior mean. In the second summand the mode \(+r\) uses the first-mask mode \(p-r\) for its \(+p\) alias. The mode \(-r\) gives the complex conjugate. With \(\zeta=0\), the residual reads \(p-r\). With \(\zeta=\alpha\), it reads \(p\) and the public first summand is constant in \(h\). With \(\zeta=\alpha-1/(4r)\), it reads the sine of \(2\pi p\alpha\) and the public first summand is zero.

One public pair works for balanced factors. Write \(H=\sqrt N\), assume the named prime is the smaller and \(H/\sqrt2<p\le H\), and take
\[
 D=2^{\lfloor\log_2(H/64)\rfloor},\qquad
 U=D\left\lceil\frac{11H}{16D}\right\rceil,\qquad
 r=2\lfloor H/6\rfloor,\qquad V=2r.
\]
Use integer comparisons for these choices and handle small bounded \(N\) directly. Then \(H/128<D\le H/64\), \(11H/16\le U<45H/64<p\), and \(V\le2H/3<p\). The alias margin \(U+r-p\) is at least \(H/48-2\). Thus the alias coefficient \(A=(U+r-p)/U\) is at least \(1/40\) for all sufficiently large \(N\).

For unshifted measurements put \(s=p-r\), which is odd. Take the sign \(s_*\in\{s,-s\}\) giving \(s_*\equiv1\pmod4\). For \(3\le j\le v_2(U)\), use first addresses \(h_j=U/2^j\) and \(h'_j=h_j+U/4\). After subtracting the public first summands in (3), the means are \(A\cos(2\pi s_*/2^j)\) and \(-A\sin(2\pi s_*/2^j)\). The two possible lifts from modulus \(2^{j-1}\) give opposite pairs, with one component of magnitude at least \(1/(40\sqrt2)\). Simultaneous absolute error at most \(1/160\) decides the next bit. Fresh conditional output signs and bounded-variable concentration give this accuracy with overhead polynomial in \(\log N\). The final classes \(p\equiv r\pm s_*\bmod 2^{v_2(U)}\) have a bounded number of representatives in the balanced band since \(2^{v_2(U)}\ge D>H/128\). Check them by gcd. A fresh arithmetic naming unit selects the smaller prime with probability one half. A proposed acquisition routine needs a charged cap on every trial. [Naming and binary residue decoder](fixed-bin-factor-bit-readings.md)

At one of the two quadratures per level the true parity law differs from the public comparison by at least \(A/(2\sqrt2)\) in total variation. Waiting for a specified first bin in raw ideal draws costs \((p-1)U/p=\Theta(\sqrt N)\) draws on this balanced pair. The separately acquired public posterior avoids the waiting time on its own grid, whose parity law lacks the alias. Equation (3) supplies a conditional decoder. Acquisition of that parity at the wide apertures remains open.

## Public simulation for a short first aperture and coarse second label

Keep the first bin prescribed with \(h\ne0\) and report the second bin modulo an integer \(B\) with \(1\le B\le V\). For \(B>V\) replace \(B\) by \(V\), preserving the reported label. Define \(L=2+\lceil\log_2(4V+4)\rceil\). Given rational \(0<\epsilon\le1/2\), take
\[
 K=\lceil 96UB^2/\epsilon\rceil,\qquad
 P_0=\lceil 96UBL/\epsilon\rceil.
\]
Trial-divide by integers up to \(\min(P_0,\lfloor\sqrt N\rfloor)\), returning any proper factor. Next test
\[
 \gcd(Bk+c mV+c v,N),\qquad |k|<U,\quad |m|\le B,\quad |v|\le K.  \tag{4}
\]
Ignore gcd equal to \(N\). If no test gives a factor, take the public \(N\)-grid posterior conditional on the first bin and produce an ordinary width-\(V\) second-mask draw at its sampled phase. Reduce the result modulo \(B\). This returns a factor or a reading within \(\epsilon\) in total variation of the ideal conditional coarse law. Its expected bit work is polynomial in the numerical values of \(U,B,\epsilon^{-1}\) and in \(\log N,\log(2V)\) and the input bit lengths.

For each residue \(b_0\bmod B\) write \(g_{b_0}(\ell)\) for the Fourier coefficient of the coarse likelihood before applying the relative stride. Its absolute value at \(|\ell|<V\) is at most
\[
 \frac{4}{B(1+|\ell-mV/B|)},                                    \tag{5}
\]
where \(m\) is a nearest integer to \(B\ell/V\), with \(|m|\le B\). The sum over fine bins in a residue has length at most \(2V/B\). The geometric-sum bound outside resonance is \(1/(2\operatorname{dist}(B\ell/V,\mathbb Z))\). Multiply the smaller applicable bound by the triangle coefficient, at most \(1/V\), to get (5). A rational phase shift leaves the coefficient modulus unchanged.

If \(p\mid k+c\ell\) but \(N\nmid k+c\ell\), then \(B(k+c\ell)\) still has a proper gcd with \(N\), since trial division made \(B\) a unit. Hence for every \(|m|\le B\) one has \(|B\ell-mV|>K\). Otherwise this gcd would be in (4) with \(v=B\ell-mV\). For fixed \(k,m\), the eligible \(\ell\) are in one progression modulo \(p\) because \(c\) is a unit. On each side of \(mV/B\) their distances start beyond \(K/B\) and increase by at least \(p\). The sum of \((1+|\ell-mV/B|)^{-1}\) over these sites is therefore at most \(2B/K+2L/p\). Conditional normalization gives first-mask coefficients of modulus at most one. Summing over at most \(2U\) first modes and \(2B+1\) centers gives per-residue error at most \(48U(B/K+L/p)\). Taking half the sum over the \(B\) residues yields
\[
 d_{\rm TV}\le 24UB^2/K+24UBL/p<\epsilon.                     \tag{6}
\]
The nonzero first bin removes the zero-harmonic error exactly. The bound and the screens hold uniformly in the choice of that bin. The trial-division screen gives \(p>P_0\) unless it has returned a proper factor. The public first posterior has expected work polynomial in \(\log N\). The public second-bin draw has expected work polynomial in the written phase and \(\log(2V)\), including widths larger than \(N\). Both costs include the dyadic-envelope rejection and certified random-bit comparisons. The tests (4) make \(O(UBK)\) gcd calls on integers of polynomial written length. [First posterior](postselected-fourier-readings-at-a-prescribed-bin.md) · [Public second bin](coarse-residues-of-two-passive-fourier-readings.md#producing-the-public-draw)

When \(B\mid V\), the coarse likelihood has exact support \(\ell=mV/B\) with \(|m|<B\), since its residue sum is a complete geometric progression. After trial division through \(\min(U,\lfloor\sqrt N\rfloor)\), it suffices to screen the exact integers \(k+cmV/B\) with \(|k|<U\). The grid comparison is then exact unless a factor is returned. This uses \(O(UB)\) gcds beyond the trial division.

## Larger first apertures covered by short divisor intervals

On a balanced semiprime suppose \(U\le N^{1/4}\exp(O(Q))\), \(V\le\sqrt N\exp(O(Q))\), \(B,\epsilon^{-1}\le\exp(O(Q))\), and \(c=1\), where \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). The written lengths of the rational phase \(\zeta\) and tolerance \(\epsilon\) must also be at most \(\exp(O(Q))\); a bound on the numerical value of \(\epsilon^{-1}\) alone does not bound its encoding length. Each bound has a fixed implied constant. The comparison still costs \(\exp(O(Q))\) even when numerical \(U\) exceeds that cost. Use the same \(K\), but enforce the exclusion needed for (6) by short-interval factor tests. For all sufficiently large \(N\) on this promise both primes exceed \(U,B\), and \(24UBL/p=o(\epsilon)\). Public guards can check \(U,B<H/\sqrt2\), \(24UBL/(H/\sqrt2)\le\epsilon/2\), and \(N^{1/4}\ge16\) by integer comparisons. On guard failure trial division covers the finite initial range of each promised family.

An unshared alias \(s=k+\ell\) that violates the exclusion is nonzero, is divisible by a prime factor of \(N\), and satisfies \(|s|<U+V\). For some \(|m|\le B\) it lies within \(W=U+K/B\) of \(mV/B\). Both primes exceed \(H/\sqrt2\) for \(H=\sqrt N\). Enumerate \(1\le j\le J_0=\lceil\sqrt2(U+V)/H\rceil\) and both signs \(\sigma\), giving \(s=\sigma jd\) for a possible prime factor \(d\). For each \((m,j,\sigma)\) its rational candidate interval is
\[
 \left[\frac{\sigma mV/B-W}{j},\frac{\sigma mV/B+W}{j}\right].
\]
Use exact ceiling and floor and intersect separately with the integer portions of \([H/\sqrt2,H]\) and \([H,\sqrt2 H]\). The square-root endpoints can be rounded by integer comparisons. Discard empty intervals. To check the larger-prime orientation, keep the integer interval in \([H,\sqrt2H]\). To check the smaller-prime orientation, replace its interval \([l,u]\) by \([\lceil N/u\rceil,\lfloor N/l\rfloor]\) for the larger prime. The reciprocal interval has real width \(N(u-l)/(lu)\le2(u-l)\le4W/j\). The integer roundings only narrow it. Interval lengths in the direct larger-prime orientation are at most \(2W/j\).

Use the existing divisor test with radius \(B_0=\lfloor N^{1/4}/16\rfloor\). In each larger-prime interval, partition the integer sites into consecutive blocks containing at most \(2B_0+1\) sites. The integer midpoint rounded down has maximum distance at most \(B_0\) from any site of the block. Thus every invocation meets the theorem's exact radius, centers are \(O(H)\), and the tested divisor is at least \(H\). The lemma uses lattice dimension \(O(\log N)\) with polynomial-length entries and verifies proposed roots by division. There are at most \(1+(4W/j+1)/(2B_0+1)\) invocations per interval. Over both prime orientations, both signs, and the \(2B+1\) centers, this is
\[
 O\bigl(B(J_0+(1+W/N^{1/4})\log(2J_0))\bigr)
 =\exp(O(Q))
\]
invocations, because \(J_0\le\exp(O(Q))\) and \(W\le N^{1/4}\exp(O(Q))\). Both endpoint construction and each invocation cost polynomial bit work in the written parameters. If every interval fails, the exclusion required for (6) follows. If a test succeeds, the returned factor comes from that explicit check. [Short-interval factor test for the larger divisor](factor-recovery-from-one-unmodulated-window-mass.md#converting-the-interval-to-exact-factors)

At these short widths the ideal conditional posterior retains width of order \(p/U\) in the integer phase numerator \([aJ]_p\). Each site has mass at most \(U/p\). For circular distance \(d\) from \(ph/U\), the likelihood bound \(|D_U|\le\min(1,p/(2Ud))\) gives posterior tail \(O(1/A)\) outside \(d\le A p/U\), for \(A\ge1\). Thus a constant-mass harmonic region contains at least a constant multiple of \(p/U\) labels, and an interval of that order can carry constant mass. This width is at least \(N^{1/4}\exp(-O(Q))\) in the stated range. The simulation concerns the coarse reported label and does not acquire this hidden posterior.

The wide parity decoder requires first widths outside the short-interval range. A quarter-cost generator of its informative parity from \(N\) remains open.
