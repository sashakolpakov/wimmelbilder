# A balanced-period, single-bin experiment for every semiprime ratio

Let \(N=pq\) have distinct odd prime factors. There is a public reduction to a classical Fourier measurement with a balanced hidden period. For each attempted signal, the first Fourier bin is always 1. The terminal reading uses one random labeled numerator on a small public grid. Both stages refer to the same harmonic. The experiment can reset that harmonic on every new reading.

Earlier work gave a padding reduction for full Fourier power and for a particular coarse-bin parity measurement. The single-bin decoder for unpadded inputs also uses random labeled numerators. Here a pointwise bound on the padded spectrum allows the first bin to be fixed at the **fine** label 1 on an individual dense binary-mask channel. Both possible channels can be tried independently. [Balanced-period modulation](balanced-period-fourier-reduction.md) · [Single-bin decoder and its source requirement](one-fixed-bin-at-random-rational-lags.md)

## Publicly specified signals

Use a Jacobi-negative unit \(d\bmod N\) to name \(p\) as the prime at which \(d\) is a square. The signed spatial source for the ideal signal \(s(x)=(x/p)\) costs polynomial expected bit work per record. Try each power of two \(t\le N\), and set \(M=tN,\ P=tp\). On the orientation naming the smaller prime, one of the tried powers satisfies \(P\le q<2P\). In particular \(\sqrt{M/2}<P\le\sqrt M\). A uniform Jacobi-negative unit chooses that orientation with probability one half. [Spatial source and CRT lifting](balanced-period-fourier-reduction.md#a-dense-sign-modulation-for-arbitrary-factor-ratios)

For \(t\ge2\) use the two complementary sign masks of length \(t\) in the earlier construction. Each is a length-\(t/2\) Rudin–Shapiro sequence followed by its negative, using the two members of the complementary pair. Multiply \(s(z\bmod N)\) by the chosen sign at \(z\bmod t\). A signed spatial record lifts by CRT after an independent uniform draw modulo \(t\). Each mask entry costs \(O(\log t)\) sign operations. For \(t=1\) there is a single unmodulated signal.

Write \(\pi_i(j)\) for the positive normalized spectral power of channel \(i\) at frequency \(qj\bmod M\), indexed by \(j\bmod P\). For \(t\ge2\) it is supported on the units modulo \(P\). The original harmonic modulo \(p\) is uniform nonzero. The sign reversal kills the even frequencies modulo \(t\), and complementarity makes the average of the two normalized mask spectra uniform over its odd frequencies. The channels have equal signal norms. CRT therefore gives
\[
 \frac{\pi_1(j)+\pi_2(j)}2=\frac{\mathbf1_{\gcd(j,P)=1}}{\phi(P)} .
\]
Both individual signals have fundamental period \(P\), since every nonzero spectral component has that reduced denominator. Choose for the proof a channel \(i_*\) with \(\pi_{i_*}(1)\ge1/\phi(P)\). Every atom on that channel has mass at most \(2/\phi(P)\). For \(t=1\) both inequalities hold for the single uniform law as well. The algorithm tries each channel without a test for \(i_*\). [Complementary-mask spectrum](balanced-period-fourier-reduction.md#a-single-binary-mask-preserves-the-resolving-sign)

## The fine bin selects the fundamental harmonic

For a width \(2\le W<P\), let \(D_W(x)=W^{-1}\sum_{u=0}^{W-1}\exp(2\pi iux)\) and \(f_j=|D_W(j/P-1/W)|^2\). This is the likelihood of bin 1 conditional on harmonic \(j\). On the full \(P\)-grid, \(\sum_j f_j=P/W\) by orthogonality. There is a public width with \(0.96\le\alpha=W/P\le0.99\). For example, after removing primes up to 400, the public widths starting at 2 and increasing by \(W\mapsto\max(W+1,\lfloor101W/100\rfloor)\) include such a width. Only widths in \([0.95\sqrt{M/2},\sqrt M]\) need to be tried on the balanced-period promise. Endpoints may be rounded outwards. There are a bounded number of retained widths for sufficiently large \(M\).

The mass at \(j=1\) for the full-grid posterior is \(a=\alpha f_1>0.9548\), by \(\sin x\ge x-x^3/6\) and the sine quotient for \(D_W\). On channel \(i_*\), the odds of any other harmonic conditional on bin 1 are bounded by
\[
 \frac{\sum_{j\ne1}\pi_{i_*}(j)f_j}{\pi_{i_*}(1) f_1}
 \le 2\,\frac{\sum_{j\ne1}f_j}{f_1}
 =\frac{2(1-a)}a .
\]
Hence \(\Pr_{i_*}(J=1\mid H=1)\ge a/(2-a)>0.913\). The marginal probability of bin 1 on this channel lies between \(f_1/\phi(P)\) and \(2/(\alpha\phi(P))\). It is of order \(1/P\), since \(P=2^k p\) with \(p>400\). On this experiment ordinary rejection to prescribe the bin would cost order \(P\) trials.

## A signed reading at a random lag

At each auxiliary odd prime \(B\nmid N\), take uniform \(v\bmod B\), release \(v\), and let \(c=\operatorname{round}(Mv/B)\) using \(0\le v<B\). The reference sign has conditional mean \(\mathbb E_{i_*}[\cos(2\pi cJ/P)\mid H=1]\). This definition samples from the spectral power posterior, and it allows a direct generator of the same mean. It does not supply an oracle for spatial signal values. At \(J=1\), rounding \(c\) changes the cosine by at most \(\pi/P\) from \(\cos(2\pi qv/B)\). The other harmonics cost at most two in absolute mean. At the chosen width and channel the pointwise difference is therefore at most \(2(1-0.913)+\pi/P<0.182\).

Suppose the implemented independent signed responses have mean absolute error at most \(1/100\), averaged over the uniform numerators, relative to this reference. At each grid the two cosine scores at frequencies \(\pm q\) then exceed \(1/2-0.192\), while each remaining score has absolute value less than \(0.192\). This follows from cosine orthogonality on the entire \(B\)-grid. An additional score error of \(1/32\), including numerical evaluation, leaves threshold \(1/4\) strictly between the two groups. Independent bounded samples give simultaneous accuracy on \(K\) grids at cost \(O(\log(2K B_{\max}/\eta))\) readings per grid for failure probability at most \(\eta\).

Square either retained residue at each grid. Consecutive odd primes with product greater than \(N^2\) recover \(q^2\) by ordinary CRT, with \(B_{\max}=O(\log N)\). A proper gcd encountered in building the grids can be returned immediately. Reject malformed pairs, nonsquares, and candidates that fail trial division into \(N\). The trial uses one fixed name, mask, and width across all auxiliary primes. For \(t=1\) the unpadded reduction gives the sharper error \(0.1\) before implementation bias. [Unpadded cosine scores and CRT](one-fixed-bin-at-random-rational-lags.md#bin-one-gives-a-direct-crt-decoder)

If the balanced-period experiment supplies these signed readings in \(L_M[1/4,O(1)]\) expected work per call, the reduction factors every such semiprime in \(L_N[1/4,O(1)]\) expected work. There are \(O(\log N)\) paddings and \(M\le N^2\). Keep a random name for a full batch and renew it on restarting. Use a common cap on each attempted channel and width equal to a sufficiently large multiple of a uniform expected good-trial budget. Markov's inequality keeps a constant success probability on the good trial and bounds work on unsuccessful guesses. A growing sequence of caps also works by repeating enough independent complete batches at each cap to keep failure probability below one half at and beyond the sufficient budget.

The sampling hypothesis concerns the specified padded signal, including its spectral conditioning at bin 1. A routine certified solely for ambient integers that are products of two comparable primes has a different promise, since \(tN\) has a known factor for \(t>1\). The public sign at a random lag from quadratic naming gives the same ideal cosine score to every frequency in one quadratic class. Supplying the separated scores above for a persistent factor remains the computational gap. [Public predictor and its class-only optimum](public-quadratic-random-lag-predictor.md)
