# Balancing the hidden Fourier period in semiprime factoring

For an odd semiprime \(N=pq\), a classical Fourier sampler that works whenever a hidden period and its cofactor have comparable sizes would suffice on **every** factor ratio, provided it accepts the explicit family of signals below. The transformation is public, uses real signs, and preserves the probability of obtaining a divisor. Producing the required Fourier draw in \(L_N[1/4,O(1)]\) classical time remains open, including on genuinely balanced semiprimes.

## What balance already supplies

Write \(p<q\), take \(q<2p\) as the balance convention, and put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Then \(\sqrt{N/2}<p\le\sqrt N\). In the existing fixed-bin experiment a width \(3p/5\le U\le9p/10\) gives, at \(0<h<U\), a terminal sign with conditional mean

\[
 (2-p/U)\cos(\pi p h/U).
\]

One public width with enough divisibility by 2 suffices throughout this balanced range. For sufficiently large \(N\), let \(D\) be the largest power of two at most \(\sqrt N/32\), and set \(U=D\lceil 3\sqrt N/(5D)\rceil\). Then \(0.6\sqrt N\le U<0.63125\sqrt N\), so \(3p/5\le U<9p/10\). Also \(D>\sqrt N/64\). All comparisons and ceilings can use integer arithmetic. For \(3\le j\le v_2(2U)\), the labels \(2U/2^j\) and \(2U/2^j+U/2\) expose two quadratures. The previous bit decoder recovers \(p\) up to sign modulo \(2^{v_2(2U)}\) from estimates accurate to \(1/8\). The interval containing \(p\) has only constantly many candidates in these two classes. The public source supplies the coarse bin. Independent terminal signs conditional on those prescribed bins are the outstanding acquisition. [Fixed-bin law and decoder](fixed-bin-factor-bit-readings.md)

Substituting an estimate for \(p\) in the cosine illustrates the distinction. For different odd integers \(p,P\in(U,2U)\), the two vectors \(\cos(\pi ph/U)\) and \(\cos(\pi Ph/U)\), summed over \(0\le h<U\), have inner product zero by the geometric sums at frequencies \(p\pm P\). On the admitted labels \(1\le h<U\) their mean product is exactly \(-1/(U-1)\). Proximity of the two integers can give the correct width while losing the correlation needed by this reader.

## A dense sign modulation for arbitrary factor ratios

Start with the ideal spatial feature \(s(x)=\chi_p(x)\) on \(\mathbb Z/N\), where \(\chi_p\) is the Legendre symbol extended by zero. There is an exact public signed sampler for this feature, with a random naming of the prime. For a unit \(d\) of Jacobi symbol \(-1\), name \(p\) as the prime at which \(d\) is a square. A fair bit \(b\) and a uniform residue \(r\) give \(d^b r^2\) with probability \((1+\chi_p(x))/N\) at \(x\), including nonunits. Subtracting a uniform spatial draw gives \(\chi_p(x)/N\) in expectation. A fair random choice between the two arms and an output weight \(+2\) or \(-2\) implements the subtraction with bounded weights. This gives signed spatial records. A separate positive draw from normalized Fourier power is the computational requirement. [Exact spatial acquisition](fixed-bin-factor-bit-readings.md#an-exact-arithmetic-signal)

Try \(t=1,2,4,\ldots\) up to \(N\), with ambient modulus \(M=tN\). Set \(B_1=1\). For \(t\ge2\), put \(B_t(u)=1\) for \(0\le u<t/2\) and \(-1\) on the other half. Use

\[
 F(z)=B_t(z\bmod t)\,s(z\bmod N).
\]

Lift each spatial record modulo \(N\) by drawing its coordinate modulo \(t\) uniformly and applying CRT. Multiply its weight by the public sign at that coordinate. The new record represents \(F(z)/M\) exactly, with the same weight bound. The mean square of the ideal feature is \(1-1/p\) at every \(t\). Its description and the cost per spatial record are polynomial in \(\log N\), without writing the \(M\) entries.

Use Fourier coefficients normalized by the length. Every frequency modulo \(M\) has a unique representation \(K=t\ell+Nc\bmod M\), with \(\ell\bmod N\) and \(c\bmod t\). CRT separates the two finite sums, giving, for any nonzero feature \(g\) in place of \(s\),

\[
       \widehat{B_tg}_M(K)=\widehat g_N(\ell)\widehat B_t(c).
\]

For \(t\ge2\), the second coefficient vanishes at even \(c\) by the sign reversal at \(u+t/2\). At odd \(c\) the geometric sum gives \(|\widehat B_t(c)|^2=4/(t^2\sin^2(\pi c/t))>0\). Thus on the support of the normalized power law,

\[
       \gcd(K,M)=\gcd(\ell,N).
\]

Indeed \(K\equiv t\ell\bmod N\) and \(K\) is coprime to \(t\). At \(t=1\) the same assertion holds with \(K=\ell\). Moreover the marginal law of \(\ell=t^{-1}K\bmod N\) is exactly the original normalized power law, since \(\sum_c|\widehat B_t(c)|^2=1\). This explains both divisor preservation and the need for a genuine spectral acquisition.

For \(s=\chi_p\), the original support is \(\ell=qj\) with \(1\le j<p\), with equal power there by the quadratic Gauss sum. Every padded frequency now has the form \(K=q(tj+pc)\bmod M\). Its reduced denominator as a fraction \(K/M\) is exactly \(tp\). Consequently the fundamental period is \(tp\), its cofactor is \(q\), and every ideal draw returns \(q\) by gcd. On the orientation naming the smaller prime, one of the tried spacings has \(tp\le q<2tp\). For example \(N=11\cdot103\) uses \(t=8\), giving period 88 and cofactor 103. Direct transforms confirmed all 40 supported bins have gcd 103 with 9064. The same check at \(13\cdot17,\ 17\cdot73,\ 7\cdot113\) gave 12, 32, and 48 supported bins, respectively.

The transformation also applies to the earlier compact multiplicative tables approximating this feature. Multiplication by the sign preserves their normalized mean-square error exactly. The Fourier identity preserves the probability of \(1<\gcd(K,N)<N\) exactly, including mass away from the ideal support. A gcd equal to the original \(N\) is discarded. An approximate table may have a larger fundamental period. A theorem stated for these tables must promise sampling when the **underlying ideal period** is balanced, or use the exact signed-source interface above. [Compact tables and their spectral mass](multiplicative-mask-tables-and-binary-frequency-sampling.md)

The number of spacings is \(O(\log N)\), and \(M\le N^2\), so \(\exp(O(Q_M))\) work per attempt stays within \(\exp(O(Q_N))\). A fresh random naming unit selects the smaller prime with probability \(1/2\). If a proposed sampler gives constant success and bounded expected time only on the good orientation and spacing, cap each attempted call at a sufficiently large constant multiple of its claimed time bound. Markov's inequality preserves constant success on the good call. Repeat complete batches with fresh names and verify every gcd. This scheduling uses neither the factors nor a preliminary balance test.

The balanced promise in this reduction is about **period \(tp\) and cofactor \(q\)**. The ambient integer \(2^kN\) has a known power-of-two factor. A routine promised only on balanced products of two primes does not thereby qualify. The resulting Fourier problem remains meaningful even when the signal is accessed only through the public signed draws.

## A single binary mask preserves the resolving sign

There is an exact version of the transfer for the specified-bin decoder itself. Take \(t\ge2\) and put \(m=t/2\). Construct two sign polynomials \(A,B\) of length \(m\), beginning at \(A=B=1\) and replacing a length-\(s\) pair by \(A+Z^sB,\ A-Z^sB\). On the unit circle the sum of squared moduli doubles at every step, so \(|A|^2+|B|^2=2m\). Extend each sequence by the negative of itself to obtain two length-\(t\) masks. Each requested entry uses \(O(\log t)\) branch and sign operations. This is the classical Rudin–Shapiro complementary-pair construction. [Benedetto and Sugar Moore, Section 2](https://msp.org/involve/2009/2-4/involve-v2-n4-p07-p.pdf#page=3)

Use a fair channel choice before pooling its output power with the other channel. At a \(t\)th root \(Z\) with odd frequency index \(c\), the multiplier \(1-Z^m\) has squared magnitude 4. At even \(c\) it vanishes. Each mask has normalized mean-square norm one, so the pooled power assigns probability \(2/t\) to each odd \(c\). On the ideal arithmetic feature, the harmonics \(j/P\), \(P=tp\), now have exactly the uniform law on \(\gcd(j,P)=1\). Each individual channel also has fundamental period \(P\), since its nonempty spectrum has only reduced denominators \(P\).

Choose one of the public widths \(U_0\) from the earlier bit decoder. Analyze \(p/2<U_0<p\); its useful subrange is \(3p/5\le U_0\le9p/10\). Use window length \(W=tU_0\), comparable to \(P\) and hence to \(\sqrt M\) on the balanced try. For a given harmonic \(j/P\), let the fine bin \(y\) have probabilities

\[
 \left|W^{-1}\sum_{a=0}^{W-1}e^{2\pi ia(j/P-y/W)}\right|^2,\qquad 0\le y<W.
\]

First average over **all odd** \(j\bmod P\). Ordinary index differences in the squared sum lie strictly between \(-P\) and \(P\). The average of \(e^{2\pi i j d/P}\) vanishes except at differences \(d=0,\pm P/2\), with values \(1,-1,-1\), respectively. The resulting bin law is

\[
 \frac{1}{W}\left[1-(2-p/U_0)\cos(\pi p y/U_0)\right].
\]

To pass to the actual primitive harmonics, remove the odd multiples \(j=pv\). Every removed harmonic is exactly on the fine grid at \(y=U_0v\bmod W\). Thus for \(h=y\bmod U_0\ne0\) the deletion only scales all fine-bin probabilities by \(p/(p-1)\). Write \(y=h+bU_0\). There are equally many even and odd \(b\) since \(t\) is even. Consequently

\[
  \Pr(h)=\frac{p}{(p-1)U_0},\qquad
  \mathbb E[-(-1)^b\mid h]=(2-p/U_0)\cos(\pi p h/U_0).
\]

This gives **exactly the original resolving mean**. In fact the single square-wave mask \(B_t\) already suffices. At \(W=tU_0\), adding a mask harmonic \(c/t\) shifts the fine bin by exactly \(cU_0\bmod W\) in the geometric-sum law. The coarse label is unchanged, and the quotient parity flips for every odd \(c\), including across a wrap since \(t\) is even. Consequently the joint law of the coarse label and quotient parity is identical for every odd \(c\), whatever the mask's relative powers there. The complementary pair above makes the full harmonic law uniform for the calculation. Each mask gives the same coarsened result separately. At \(t=1\) use the original sign experiment directly.

Averaging the unnormalized window power over public translates removes all cross terms between distinct harmonics. Equivalently one can weight the starting point by window energy and then draw its normalized power. Both masks have \(F(z)^2=\mathbf 1_{p\nmid z}\). Each window has mean-square norm \(1-1/p+O(1/W)\), uniformly over starts. Thus switching to uniform starts and normalizing each strip changes every positive joint event probability by a factor \(1+O(1/W)\), and changes a conditional sign mean by \(O(1/W)\) even at rare admitted bins. This window calculation uses the exact ideal signal. The full-spectrum approximation bound for the compact table alone does not guarantee accurate conditioning on a prescribed bin.

Given a classical operation returning these signs at the prescribed \(h\) on the balanced period/cofactor promise, try the polynomially many pairs \((t,U_0)\) and use the existing bit decoder on the returned signs. The conclusion uses \(O(1)\)-accurate independent conditional estimates and the preceding runtime caps. The arithmetic source above actually supplies the dense signed spatial records. Converting them to the specified conditional sign is still the open step. As finite checks, direct transforms of the two mask channels verified the odd-coordinate law, and direct sums of the squared window kernels verified all 122 nonzero-bin conditional means across seven choices of \(p,t,U_0\), with \(5\le p\le73\) and \(2\le t\le32\).

## Which input ranges are already covered

* A small factor \(p\le\exp(O(Q_N))\) can be found by trial division within that scale. Under the project's imported genus-two small-factor estimate the coverage extends to \(\log p=O(\sqrt{\log N\log\log N})\). This latter range uses the pinned preprint and the local implementation audit. [Cutoff derivation](curve-method-quarter-scale-scope-2026-12-05.md) · [Zhou's pinned manuscript](https://raw.githubusercontent.com/OctopusTide/hyperelliptic-curve-method/1bc6e25591a3465725a9bd8251af59bab1b9f73b/paper/tex/main.tex)
* Fermat scanning an odd semiprime takes exactly \(1+\lfloor(\sqrt q-\sqrt p)^2/2\rfloor\) square tests from \(\lceil\sqrt N\rceil\). For comparable factors it fits the quarter budget when \(q-p\le N^{1/4}\exp(O(Q_N))\). A ratio approaching \(3/2\) instead takes \(\Theta(\sqrt N)\) tests in this scan.
* Both general comparable factors and the intermediate unbalanced range remain in scope. For example \(p=N^{1/3+o(1)}\), \(q=N^{2/3+o(1)}\) lies above the cited small-factor cutoff. The modulation supplies a single balanced-period research target across these ranges. No quarter-cost terminal-sign or full-power sampler is proved here.
