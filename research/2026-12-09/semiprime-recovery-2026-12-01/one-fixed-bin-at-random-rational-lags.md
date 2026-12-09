# One fixed Fourier bin at random rational lags

Let \(N=pq\) for distinct odd primes, with the same prime \(p\) named throughout a trial. A single prescribed nonzero Fourier bin suffices for the following conditional decoder. At each call it uses a fresh harmonic conditioned on that bin, one uniform numerator on a small public grid, and one signed reading. The lag can be of order \(N\). The cost of producing the signed readings from \(N\) is an additional hypothesis. Earlier decoders use two bin labels per bit level, two independent harmonics at a random common bin, or random numerators to score the spectrum of a window-parity word. [Fixed-bin readings](fixed-bin-factor-bit-readings.md) · [Two-harmonic readings](difference-of-two-harmonics-at-a-random-bin.md) · [Random numerators and bounded-list CRT](rational-width-parity-and-factor-residues.md#a-version-with-constant-mean-accuracy)

## The reading and its posterior

Write \(e(x)=\exp(2\pi i x)\), \(D_U(x)=U^{-1}\sum_{b=0}^{U-1}e(bx)\), and \(\alpha=U/p\). Take \(2\le U<p\), a public unit \(a\bmod N\), and \(1\le h<U\). Keep \(a,U,h\) fixed across all samples and auxiliary primes for this trial. The first reading on a uniform nonzero harmonic \(J\bmod p\) gives bin \(h\) with likelihood \(|D_U(aJ/p-h/U)|^2\). Its posterior is
\[
 \pi_h(j)=\alpha |D_U(aj/p-h/U)|^2 .
\]
Indeed, summing the squared sum on the full \(p\)-grid leaves only equal indices because \(U<p\) and \(p\nmid a\). The likelihood sum is \(p/U\), and the term at \(j=0\) vanishes for the prescribed \(h\). Thus padding the prior with zero gives the same conditional law. The bin itself has probability \(p/((p-1)U)\) under the nonzero prior. [Prescribed-bin normalization and public-grid sampler](postselected-fourier-readings-at-a-prescribed-bin.md)

For each auxiliary odd prime \(B\nmid N\), draw \(t\) uniformly on **all** of \(\mathbb Z/B\) and retain its label. With \(0\le t<B\), put \(c_t=\operatorname{round}(Nt/B)\). The reference response \(S\in[-1,1]\) has conditional mean
\[
 m_B(t)=\sum_j\pi_h(j)\cos(2\pi c_tj/p).
\]
In particular \(t=0\) can return \(+1\) publicly. Each observation uses fresh randomness. It suffices on a good width that independently generated labeled responses at uniform \(t\) have mean function \(\widetilde m_B\) with \(\mathbb E_t|\widetilde m_B(t)-m_B(t)|\le1/1024\) on every grid. This tolerates a mean error over numerators, even though the statistic is conditional on a fixed first bin.

## A nonnegative spectrum after rounding

For \(t\bmod B\) let \(r_t=Bc_t-Nt\), \(L=(B+1)/2\), and \(w_t=1-|r_t|/L\). There are no rounding ties. The residues \(r_t\equiv-Nt\bmod B\) run exactly once over the signed integers \(-L+1,\ldots,L-1\). Estimate the coefficient at \(k\bmod B\) by averaging \(w_t S\cos(2\pi kt/B)\). Its ideal expectation is the real Fourier coefficient of \(w_t m_B(t)\) normalized by \(1/B\).

To compute the full coefficient, first replace the terminal cosine for \(j\) by its positive exponential and use the DFT sign \(e(-kt/B)\). Represent \(j\bmod p\) by its signed integer, so \(|j|\le(p-1)/2\). For an integer \(s\equiv(k-qj)N^{-1}\bmod B\) the coefficient becomes
\[
 \begin{aligned}
 \frac1B\sum_t w_t e(c_tj/p-kt/B)
 &=\frac1B\sum_{r=-L+1}^{L-1}(1-|r|/L)e((j/p+s)r/B)\\
 &=\frac LB\,|D_L((j/p+s)/B)|^2 .
 \end{aligned}                                                    \tag{1}
\]
The first equality uses \(c_tj/p=(qjt+(j/p)r_t)/B\) and \(t\equiv-N^{-1}r_t\bmod B\). The second follows by counting differences of two indices in \([0,L)\). The negative exponential has the same formula with \(-j\). Every cosine coefficient is therefore real and nonnegative, even if several modes contribute to the same \(k\). The sum over all \(B\) coefficients is \(w_0m_B(0)=1\), by Fourier inversion.

Choose the nearest integer \(u_*\) to \(ph/U\), breaking ties arbitrarily. It lies in \([1,p-1]\) since \(p/U>1\). Let \(j_*\) be the signed representative of \(a^{-1}u_*\bmod p\). Writing \(d=u_*-ph/U\), we have
\[
 \pi_h(j_*)\ \ge\ \alpha\left(\frac{\sin(\pi\alpha d)}{\pi\alpha d}\right)^2
 \ \ge\ \frac{4\alpha}{\pi^2}.
\]
The first inequality uses the sine quotient and \(|\sin x|\le|x|\) in its denominator, with the continuous value at zero. The second uses \(|\alpha d|\le1/2\). At \(k=qj_*\bmod B\), the \(s=0\) term in (1) satisfies \(|D_L(j_* /(pB))|^2\ge4/\pi^2\), by the same estimate since \(L|j_*|/(pB)<1/2\). Taking the \(1/2\) from the cosine and \(L/B\ge1/2\), the ideal coefficient is at least
\[
                  \frac{4\alpha}{\pi^4}>\frac{5}{256}
                  \qquad(3/5\le\alpha<1).                         \tag{2}
\]
Cosine symmetry gives the same guarantee for the positive integer \(x=q|j_*|\) reduced modulo \(B\), including when that residue is zero. This one integer works on every grid. It satisfies \(0<x<N/2\) and \(\gcd(x,N)=q\).

## List sizes, confidence and widths

On each grid retain frequencies whose empirical scores are at least \(1/64\). Allow absolute errors of \(1/1024\) each for source bias and numerical scoring, and \(1/512\) for sampling. Simultaneous error at most \(1/256\) keeps \(x\bmod B\) by (2). Each retained frequency then has ideal mass at least \(3/256\), giving at most 85 entries. For \(K\) grids, \(O(\log(2K B_{\max}/\eta))\) independent draws per grid suffice by Hoeffding and a union bound. All \(B\) scores reuse those same draws. Rounding \(c_t\) and computing \(w_t\) take exact integer or rational arithmetic. Bounded-error evaluation of the scoring cosines costs polynomial bit work in \(\log N+\log B\).

Use the earlier bounded-list CRT decoder with fixed degree 85. Take consecutive odd primes with product \(M>(2N)^{170}\), returning a factor if a prime divides \(N\). On every attempted width, abort its trial on an empty list or one longer than 85. Multiply the linear factors for the listed residues modulo each prime and pad the monic polynomial to degree 85 by factors of \(X\). Coefficientwise CRT gives a monic \(F\) modulo \(M\). On the good event \(F(x)=0\bmod M\) with \(0<x<N/2<M^{1/170}\). The monic univariate small-root reader therefore lists \(x\) in polynomial bit work, with a fixed exponent margin below \(1/85\). Check the gcd of each returned integer with \(N\). Chebyshev's bound for the product of the primes gives \(B_{\max}=O(\log N)\) for large \(N\). [Bounded-list CRT construction and monic-root reference](rational-width-parity-and-factor-residues.md#a-version-with-constant-mean-accuracy)

After trial division through 400, the widths \(3\cdot2^i,4\cdot2^i\), \(i\ge0\), up to \(N\) include one in \([3p/5,9p/10]\). Their successive ratios are at most \(3/2\). Each width can use any public \(h=h(U)\in[1,U-1]\) and a fixed public unit stride. If a complete reading procedure has expected work at most \(C\) per call at the good width, including its internal attempts, a round with \(R\) required calls has expected work \(O(R(C+1)\operatorname{poly}(\log N))\) there. Give **every** width a round cap of four times a valid upper bound on that good-width expectation. Markov's inequality adds at most \(1/4\) to the good round's failure probability, without conditioning its answers on finishing early. With \(\eta=1/8\), independent rounds over the polynomial-size width schedule have constant success probability and verified output. A uniform \(C=\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), would preserve that expected-work scale on the stated semiprime inputs. For an unknown bound, double the common cap each round. From the first cap at least four times the good-width expectation, each fresh round fails with probability at most \(3/8\). The expected remaining costs sum as a geometric series with ratio at most \(3/4\).

## Bin one gives a direct CRT decoder

For \(a=h=1\) and \(0.96\le\alpha\le0.99\), the previous bin-one concentration inequality specializes to
\[
 \pi_1(1)\ge\alpha
 \left(\frac{\sin(\pi(1-\alpha))}{\pi(1-\alpha)}\right)^2
 \ge0.96\bigl(1-\pi^2(0.04)^2/6\bigr)^2>0.9548 .
\]
Thus for every \(t\), \(|m_B(t)-\cos(2\pi qt/B)|\le2(1-0.9548)+\pi/p<0.1\) once \(p>400\). The term \(\pi/p\) accounts for rounding on \(J=1\), and all other harmonics cost at most two. Under uniform \(t\bmod B\), the ideal cofactor cosine has unweighted cosine score \(1/2\) at both \(\pm q\) and zero elsewhere, because \(B\) is odd and \(B\nmid q\). Threshold \(1/4\) therefore recovers precisely \(\{\pm q\bmod B\}\) with the same error budget. Squaring removes the sign choice. Ordinary CRT with \(M>N^2\) gives the integer \(q^2\) and hence the factor. Abort a width on a malformed pair or failed verification. For this narrower width promise start at \(U=2\) and repeatedly take \(\max(U+1,\lfloor101U/100\rfloor)\) up to \(N\). For \(p>400\), the first width reaching \(0.96p\) is below \(0.99p\). The schedule has \(O(\log N)\) entries and the same round caps apply. [Earlier bin-one concentration bound](public-quadratic-random-lag-predictor.md#correlation-with-the-actual-bin-one-posterior)

For its eligible primes \(B\equiv1\bmod4\) with \((B/N)=-1\), the public Legendre-symbol predictor at a uniform nonzero numerator gives correlation \(\sqrt B/(B-1)\) with every frequency in its designated quadratic class, and its naming unit can change with \(B\). These facts supply neither the separation above nor readings for a common cofactor across all grids. The public \(N\)-grid posterior transfers selected short transcripts under explicit no-alias conditions. The long rational lags in this decoder still require accurate labeled responses for the hidden-period posterior. [Public single-class predictor](public-quadratic-random-lag-predictor.md) · [Public rational-grid transcript condition](public-rational-grid-correlated-harmonics.md)
