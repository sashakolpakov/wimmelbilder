# Conditional Fourier readings on the padded signal

The modulus-three test grid admits a direct constant-accuracy response at the prescribed Fourier bin. The response uses only the numerator on the grid. On larger grids, replacing the hidden harmonic by a uniform public harmonic while preserving the padding mask gives a quantitatively incorrect response. Both calculations concern the conditional mean that the [general-input reduction](one-balanced-fourier-reading-for-general-inputs.md) requests.

Write \(M=tN=PQ\) for the padded length, \(P\) for the hidden period, and \(Q\) for its cofactor. The favorable setup has \(t\) a power of two and \(P\le Q<2P\). The label \(v\) is uniform modulo an odd prime \(B\nmid N\), and the follow-up lag is \(c_v=\operatorname{round}(Mv/B)\). The requested response is the cosine mean at this lag conditional on the first Fejér bin being 1. The reduction allows grid mean absolute error \(1/100\). Its [channel and width bounds](balanced-one-bin-readings-for-all-semiprime-ratios.md) apply with \(0.96\le W/P\le0.99\).

## What the public harmonic grid returns

Take a uniform \(k\bmod N\) and let \(z\bmod t\) have any independent distribution, including the power law of the actual padding mask. The trial harmonic is \(\theta=k/N+z/t\bmod1\). Its likelihood for the prescribed bin is
\[
 f(\theta)=\left|W^{-1}\sum_{u=0}^{W-1}e^{2\pi i u(\theta-1/W)}\right|^2.
\]
For \(W<N\) its expectation over \(k\) is \(1/W\) for every \(z\). In the numerator for the conditional mean of \(e^{2\pi i c_v\theta}\), the same average keeps only terms with \(N\mid c_v+d\), \(|d|\le W-1\). For \(v\ne0\),
\[
 \operatorname{dist}(c_v,N\mathbb Z)\ \ge\ N/B-1/2.
\]
Indeed \(tv\not\equiv0\bmod B\). If \(N/B-1/2>W-1\), the conditional mean vanishes at every nonzero numerator, for each mask. It equals one at zero. In particular, this separation condition holds when the underlying odd conductor \(s=P/t\) exceeds \(B\), since \(W<P\le N/s\) on the balanced try.

The actual favorable-channel mean differs from \(\cos(2\pi Qv/B)\) by at most \(0.182\) at these widths for \(P>400\). For odd \(B\), the sum of the absolute values of the cosines is \(\csc(\pi/(2B))\). Multiplication by \(2Q\) permutes the residues, and summing \(\cos(\pi j/B)\) on centered representatives gives the identity by the geometric sum. Omitting \(v=0\), the public replacement therefore has grid mean absolute error at least
\[
 \frac{\csc(\pi/(2B))-1-0.182(B-1)}{B}
 >\frac2\pi-0.182-\frac{0.818}{B}>0.291
 \qquad(B\ge5).
\]
This calculation concerns the uniform public harmonic substitution, including its exact conditioning. It leaves estimators that use additional arithmetic information open.

## A direct response on the grid of size three

Suppose \(3\nmid N\), \(P\ge10^7\), and \(0.989\le\alpha=W/P\le0.99\). To ensure one such trial, add integer widths from the sequence starting at 2 with step \(W\mapsto\max(W+1,\lfloor1.0005W\rfloor)\), stopping after passing the public upper limit for the period. The first width at least \(0.989P\) is at most \(0.99P\) in this range. There are \(O(\log M)\) widths, and the choices use integer arithmetic. The earlier 1-percent mesh alone does not guarantee this narrower window.

Return mean 1 at \(v=0\) and mean \(-1/2\) at \(v=1,2\). If binary responses are needed, two fresh fair bits realize mean \(-1/2\) by returning \(+1\) with probability \(1/4\). This costs constant work per reading once \(v\) is supplied, with no rejected readings. The target cosine at the fundamental harmonic has that grid profile before lag rounding because \(Q\equiv\pm1\bmod3\). The following estimate also accounts for the other harmonics on the actual channel.

Use centered representatives \(j\bmod P\), set \(\lambda=1/\alpha\), and write \(\nu(j)=\alpha f(j/P)\). This is the full-grid posterior. Orthogonality gives total mass one. The favorable-channel posterior is pointwise at most \(2\nu(j)/a\), where \(a=\nu(1)>0.98\). Indeed before conditioning its probability at 1 is at least \(1/\phi(P)\) and every probability is at most \(2/\phi(P)\). For the displayed lower bound on \(a\), the sine quotient gives \(a\ge\alpha[1-\pi^2(1-\alpha)^2/6]^2\).

For \(|j|\ge3\), the circular distance from \(j\) to \(\lambda\) on the \(P\)-grid is at least \(|j|-\lambda\ge |j|/2\). The sine quotient then gives \(\nu(j)\le 2/j^2\). In particular \(L=\mathbb E_\nu |j|\le6+4\log P\).

To bound the mass of centered representatives divisible by three, take \(k=\operatorname{round}(P/3)\), \(g(x)=(1-x)\cos(2\pi x)\), and \(F(\lambda)=g(\lambda/3)+g(2\lambda/3)\). In the Fejér expansion, the two surviving differences for the cosine of frequency \(k\) have magnitudes \(k,P-k<W\). Thus
\[
 \mathbb E_\nu\cos(2\pi k j/P)=g(k/W)+g((P-k)/W).
\]
Rounding \(k\) changes the right side from \(F(\lambda)\) by less than \(8/P\), since \(|g'|\le1+2\pi\) on \([0,1]\). In the left side, replacing \(k/P\) by \(1/3\) costs at most \(\pi L/P\).

Here \(F(1)=-1/2\), \(F'(1)=1/2\), and \(|F''|\le20\pi/9+8\pi^2/9<16\) throughout the stated interval from 1 to \(1/0.989\). With \(x=\lambda-1\), this gives \((1+2F(\lambda))/3\le(x+16x^2)/3<0.0044\). The identity \(1_{3\mid j}=(1+2\cos(2\pi j/3))/3\) yields
\[
 \nu(3\mid j)\le 0.0044+\frac{2(8+\pi L)}{3P}.
\]
At a nonzero \(v\bmod3\), the unrounded harmonic cosine differs from \(-1/2\) by exactly \(3/2\) on this event and by zero elsewhere. Lag rounding costs at most \(\pi |j|/P\). At zero the response is exact. Averaging over the three numerators and applying the favorable-channel density bound gives total mean absolute error at most
\[
 \frac{2}{a}\left[0.0044+\frac{16/3+4\pi(6+4\log P)/3}{P}\right]<0.0091.
\]
The method works on one grid for the specified favorable width and channel, and those trials can be included without knowing \(P\). On the grid of size three every unit residue is in the same pair under sign. On the grid of size five there are already two possible pairs. This response supplies no distinction between them and no all-input factoring bound.
