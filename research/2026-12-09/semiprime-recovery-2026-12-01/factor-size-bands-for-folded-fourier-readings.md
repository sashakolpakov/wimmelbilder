# How prime size changes the cost of a folded Fourier reading

Let the input be a product of distinct odd primes \(N=pq\) with \(p<q\). A public dyadic band \(P\le p<2P\), with \(P\le\sqrt N\), specifies the size promise. The reference draws one odd \(j\) uniformly from \(1,\ldots,p-1\) and forms \(m=[qj]_D\) for a public power of two \(D\). The observations are \(m\bmod L\) and \(\lfloor A[um]_D/D\rfloor\), where \(2\le L\mid D\) is dyadic. The public choice of \(u\) can use the first observation. If \(A\) is dyadic, a power-of-two \(u\) selects any contiguous block of \(\log_2 A\) address bits. All logarithms below are natural except where a base is indicated.

Define
\[
 U(P)=\exp\big((\log P)^2/\log N\big).
\]
For a sufficiently small absolute \(c>0\), the public bound
\[
       LA+D^2/N\ \le\ c\,\delta^2 U(P),\qquad 0<\delta\le1/2,                 \tag{1}
\]
suffices for polynomial bit work to return a verified proper divisor or sample the two observations within total variation \(\delta\), for sufficiently large \(P\). A dyadic or rational input gives the desired precision. The actual algorithm uses the integer tests below, so it needs no transcendental comparison. It also works conditional on a prescribed odd low residue. The [balanced rotation argument](rotation-spacing-for-joint-folded-harmonic-bins.md) proves the finite circle discrepancy estimate and supplies the sampling procedure. The extension here uses the *larger* prime divisor in the lattice bound even when the smaller prime lies below a coordinate bound of the rectangle.

## Proof

Put \(n=\lceil\log_2N\rceil\), \(a=\log_N P\) and \(K=\lceil N/P\rceil\). Take \(b\) as the largest nonnegative integer for which \((2P)^n N^b\le N^n\), and put \(\beta=b/n\). For sufficiently large \(N\), \(0<\beta<1\). These tests use polynomially many bits. Since \(q>N/(2P)\), we have \(q\ge N^\beta\). Also
\[
 0\le 1-a-\beta < \log_N2+1/n\le2\log_N 2,
 \qquad N^{\beta^2}\ge N^{(1-a)^2}/16 .
\]
The identity \((P^2/N)N^{(1-a)^2}=U(P)\) accounts for the stated size dependence.

Use \(P_*=\lfloor P/(2L)\rfloor\), \(T=\lfloor\delta P_*/8\rfloor\) and \(H_0=\lceil32 A/\delta\rceil\). At any prescribed odd low residue the progression of possible \(j\)'s has at least \(P_*\) terms when \(P/L\ge2\). This follows by counting one ordinary residue class modulo \(L\) in \(1,\ldots,p-1\). The unconditioned low residue has distance at most \(L/(8P_{\rm all})\) from uniform on odd residues, where \(P_{\rm all}=(p-1)/2\).

The working checks are \(T\ge H_0\) and
\[
       2 K H_0/T+3(D/(LT))^2\le N^{\beta^2}/4.                               \tag{2}
\]
The latter comparison is exact after raising positive rationals to the \(n^2\)-th power. In addition one may check \(L/(4(P-1))\le\delta/2\) when emitting the low residue. To see why (1) suffices, use \(U(P)\le\sqrt P\). It gives \(T/H_0\gg\delta^2P/(LA)\gg\sqrt P\) and controls the marginal error. The left side of (2) multiplied by \(P^2/N\) is at most an absolute constant times \((LA+D^2/N)/\delta^2\), including the integer roundings for sufficiently large \(P\). Choose \(c\) to absorb this constant and the factor 64 in comparing (1) with (2).

For a chosen lag \(u\), let \(g=\gcd(Lu,D)\), \(G=D/g\), \(u'=Lu/g\). A rotation with \(G\le T\) is sampled by the full public grid with error at most \(\delta/32\). For \(G>T\), take a least absolute inverse \(b'=(u')^{-1}\bmod G\). The only remaining obstruction in the circle discrepancy proof is a short denominator \(1\le h<H_0\) for which
\[
     qh=b'e+Gz,\qquad 0<|e|\le E=\lfloor G/T\rfloor.
\]
Use \(Y=E+1\), \(X=1+\lfloor(KH_0+|b'|E)/G\rfloor\) and \(B=b'G^{-1}\bmod N\). The proof of the balanced estimate gives \(XY\le2KH_0/T+3(D/(LT))^2\). Then \(G(z+Be)\equiv qh\pmod N\) and \(h<p\), so \(\gcd(z+Be,N)=q\). The content of \((z,e)\) is coprime to \(p\) by this congruence. It is coprime to \(q\) because \(0<|e|<Y\le XY<N^\beta\le q\). Dividing out that content therefore produces a primitive rational direction of the same proper gcd.

In the [homogeneous rectangle proof](zero-bin-distance-and-rectangular-lag-search.md#a-polynomial-work-search-over-a-rectangle-of-lags), the evaluated polynomial is divisible by \(q^k\) at precisely the type of target direction under consideration. Its strict absolute value bound \(<N^{\beta k}\le q^k\) proves vanishing over the integers there. Rational-root listing and gcd verification then find a proper divisor. This proof needs the lower bound for this target prime alone. The content check above is the reason it still applies if an unnormalized coordinate bound exceeds \(p\).

One polynomial-work rectangle test covers all short denominators. If it returns no divisor, the circle estimate gives conditional total variation at most \(5\delta/16\). Sample \(z_0\) uniformly modulo \(D\) in the prescribed low class and emit \(\lfloor A[u z_0]_D/D\rfloor\). Coupling first the low residue and then this angular bin gives total error below \(\delta\) against a reference equipped with the same stopping test. Equivalently there is a coupling with the unstopped reference in which the answers agree or the algorithm has returned a verified divisor, except on mass at most \(\delta\).

## Consequences for the split

For a fixed \(0<\theta\le1/2\) and \(p=N^{\theta+o(1)}\), take \(D=P\exp(o(\log P))\) dyadic with \(D\ge p\). For fixed error one may take \(\log_2(LA)=(\theta^2+o(1))\log_2 N\), choosing an appropriate small constant in (1). The folded decoder at this band uses about \(\log_2 p+O(\sqrt{\log p})\) joint bits. In the [simultaneous approximation proof](folded-random-factor-harmonics-and-shared-readout.md#exact-change-of-variables), take \(b_0=\lceil\sqrt{\lceil\log_2(2P)\rceil}\rceil\), \(h_0=2P\) and the least power of four \(D\ge2^{4b_0}h_0\). The true denominator \(p\le h_0\) supplies the short vector. The same union bound is at most \(2^{\log_2(2P)+O(b_0)}(12\cdot2^{-3b_0})^{b_0}=o(1)\). The LLL output satisfies \(0<|x|\le 2^{b_0}h_0<N\) for large \(P\), so a nonzero multiple of \(p\) among such outputs gives a proper gcd. This decoder statement is conditional on independent full labels within each batch.

For \(D\ge p\) the full target label is uniform on exactly \((p-1)/2\) distinct odd residues. Hence its distance from uniform on all odd residues modulo \(D\) is exactly \(1-(p-1)/D\). A single baseline address that gives accurate two-block observations can still have nearly maximal full-address error at the decoder width. At fixed factor size exponent \(\theta\), the gap between the two-block budget and this decoder is \((\theta-\theta^2+o(1))\log_2 N\) bits per sample. This is a comparison between two proved interfaces. A different observation policy or decoder could change the gap.

There are \(O(\log N)\) dyadic bands. One can run capped factor attempts on all bands and verify outputs without first deciding the factor ratio. Selecting a band by this schedule alone does not select a sample with the correct hidden law. On the independent elementary branch \(p\le\exp(CQ_N)\), trial division to that threshold costs \(\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(C\) is fixed.

## How often a fresh random lag provably gives a divisor

The early exit in (2) has an explicit positive success event. Choose \(u\) uniformly on odd residues modulo \(D\), independently of the low reading. Then \(g=L\), \(G=D/L\), and \(v=uq\bmod G\) is uniform on the \(G/2\) odd residues. Let \(M=H_0-1\), \(E=\lfloor G/T\rfloor\) with \(G\ge2T\), \(1\le M<T\), and impose the same area check (2). Define the event
\[
     \text{there is an }h\in[1,M]\text{ such that }0<\|hv\|_G\le E.
\]
The rectangle search finds a verified proper divisor on every such lag. For this particular event the following bounds hold for each input in the band:
\[
 2(5/4-\pi^2/8)\frac{ME}{G}
      \ \le\ \Pr(\text{event})\ \le\ 4\frac{ME}{G}.                       \tag{3}
\]
For the lower bound take odd positive \(h\le M\), \(e\le E\) with \(\gcd(h,e)=1\). There are at least \(ME/4\) odd pairs before the gcd restriction. Discard at most \(ME\sum_{d\ge3,\ d\ {\rm odd}} d^{-2}=(\pi^2/8-1)ME\). Distinct coprime pairs give distinct odd residues \(e/h\bmod G\): their cross determinant has absolute value less than \(ME<G\), and equality of the rational ratios would give identical pairs. This is the same primitive-ratio counting principle used for [a fresh subgroup slope](zero-bin-distance-and-rectangular-lag-search.md#how-often-a-fresh-subgroup-slope-gives-a-divisor), now applied to the actual uniform rotation step. For the upper bound fix \(h=2^w h'\) with \(h'\) odd. There is no solution if \(E<2^w\). Otherwise divide the signed residual by \(2^w\); there are at most \(2E/2^w\) possible nonzero signed odd residuals. Each prescribes an odd residue modulo \(G/2^w\) with probability \(2^{w+1}/G\). Sum over \(h\).

Since \(G\ge2T\), we have \(E/G\asymp1/T\). At fixed error choose, for example, \(L=2\), \(D\) the least power of two at least \(2P\), and dyadic \(A\) of sufficiently small constant times \(U(P)\), rounded down. Then (1) and (2) hold for large \(P\) if \(U(P)\to\infty\), and the event has probability \(\asymp U(P)/P\). For \(p=N^{\theta+o(1)}\) at fixed \(0<\theta\le1/2\) this is \(N^{-\theta(1-\theta)+o(1)}\). On balanced inputs \(q<2p\) it is \(\Theta(N^{-1/4})\). Thus even verified-factor exits can be quantified for this measurement. Independent repetitions of this particular event would need order \(N^{1/4}\) trials in the balanced case, much larger than \(\exp(O(Q_N))\). Equation (3) puts no upper bound on other ways the lattice test, other lag choices, or another reader might find a divisor.
